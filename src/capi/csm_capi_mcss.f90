! C-callable interface to MCSS, for external verification tools (csm.jl: Julia/SciML).
!
! Every routine is bind(C) on plain arrays in the solver layouts:
!    props(MCSS_NPROPS)    PROPS layout (mcss_functions.f90, "PROPS / STATEV"), angles in degrees
!    statev(MCSS_NSTATEV)  STATEV layout, angles in radians
!    sig(6), deps(6)       internal Voigt order [11, 22, 33, 12, 13, 23], engineering shear strain
!    6x6 matrices          column-major, as Fortran stores them
!
! The pointwise routines wrap the pure functions in mod_mcss_functions and never touch the
! class layer. csm_mcss_integrate is the exception: it runs integrate_stress, which needs
! the class layer (mcss_model_t), so the integrators can be compared as they are used.
!
! Integration failure is still `error stop` inside the integrators, which ends the calling
! process (a Julia session included). Callers that fuzz the integrators should run them in a
! subprocess. Changing that to a returned status is open (decision log, 09-27).

module mod_csm_capi_mcss
   use, intrinsic :: iso_c_binding, only: c_double, c_int
   use mod_csm_kinds,         only: wp
   use mod_mcss_types,        only: mcss_state_t
   use mod_mcss_functions,    only: mcss_yield_fn, mcss_flow_rule, mcss_plastic_potential, &
                                    mcss_update_hardening, mcss_elastic_stiffness, &
                                    mcss_hardening_modulus, mcss_continuum_tangent, &
                                    mcss_params_from_props, mcss_state_from_statev, &
                                    mcss_statev_from_state, mcss_initial_statev, &
                                    MCSS_NPROPS, MCSS_NSTATEV
   use mod_mcss_model,        only: mcss_model_t, mcss_from_props, mcss_load_state, mcss_save_state
   use mod_integrate_stress,  only: integrate_stress, integrator_params_t, &
                                    INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE
   implicit none
   private

   public :: csm_mcss_nprops, csm_mcss_nstatev, csm_mcss_initial_statev
   public :: csm_mcss_yield_fn, csm_mcss_flow_rule, csm_mcss_plastic_potential
   public :: csm_mcss_hardening_modulus, csm_mcss_update_hardening
   public :: csm_mcss_elastic_stiffness, csm_mcss_continuum_tangent
   public :: csm_mcss_integrate
   public :: CSM_CAPI_EULER, CSM_CAPI_CUTTING_PLANE

   ! The kinds must agree, or every real(wp) dummy below is not interoperable. If they
   ! differ, the constant index below is out of bounds and compilation fails.
   integer, parameter :: KIND_GUARD(1) = [0]
   integer, parameter :: KIND_CHECK = KIND_GUARD(merge(1, 2, wp == c_double))

   integer(c_int), parameter :: CSM_CAPI_EULER         = 0  !! method code: INTEGRATION_EULER
   integer(c_int), parameter :: CSM_CAPI_CUTTING_PLANE = 1  !! method code: INTEGRATION_CUTTING_PLANE

contains

   ! ---------------------------------------------------------------------------
   ! Sizes and initial state
   ! ---------------------------------------------------------------------------

   pure function csm_mcss_nprops() result(n) bind(C, name="csm_mcss_nprops")
      integer(c_int) :: n
      n = MCSS_NPROPS
   end function csm_mcss_nprops

   pure function csm_mcss_nstatev() result(n) bind(C, name="csm_mcss_nstatev")
      integer(c_int) :: n
      n = MCSS_NSTATEV
   end function csm_mcss_nstatev

   pure subroutine csm_mcss_initial_statev(c_peak, phi_peak, psi_peak, statev) &
         bind(C, name="csm_mcss_initial_statev")
      !! Virgin STATEV from the peak values (angles in degrees, as in PROPS).
      real(wp), value       :: c_peak, phi_peak, psi_peak
      real(wp), intent(out) :: statev(MCSS_NSTATEV)
      statev = mcss_initial_statev(c_peak, phi_peak, psi_peak)
   end subroutine csm_mcss_initial_statev

   ! ---------------------------------------------------------------------------
   ! Pointwise model functions (pure layer)
   ! ---------------------------------------------------------------------------

   pure function csm_mcss_yield_fn(props, statev, sig) result(F) bind(C, name="csm_mcss_yield_fn")
      real(wp), intent(in) :: props(MCSS_NPROPS), statev(MCSS_NSTATEV), sig(6)
      real(wp) :: F
      F = mcss_yield_fn(mcss_params_from_props(props), mcss_state_from_statev(statev), sig)
   end function csm_mcss_yield_fn

   pure subroutine csm_mcss_flow_rule(props, statev, sig, dF_by_dsig) bind(C, name="csm_mcss_flow_rule")
      real(wp), intent(in)  :: props(MCSS_NPROPS), statev(MCSS_NSTATEV), sig(6)
      real(wp), intent(out) :: dF_by_dsig(6)
      dF_by_dsig = mcss_flow_rule(mcss_params_from_props(props), mcss_state_from_statev(statev), sig)
   end subroutine csm_mcss_flow_rule

   pure subroutine csm_mcss_plastic_potential(props, statev, sig, dG_by_dsig) &
         bind(C, name="csm_mcss_plastic_potential")
      real(wp), intent(in)  :: props(MCSS_NPROPS), statev(MCSS_NSTATEV), sig(6)
      real(wp), intent(out) :: dG_by_dsig(6)
      dG_by_dsig = mcss_plastic_potential(mcss_params_from_props(props), &
                                          mcss_state_from_statev(statev), sig)
   end subroutine csm_mcss_plastic_potential

   pure function csm_mcss_hardening_modulus(props, statev, sig, dg_by_dsig) result(H) &
         bind(C, name="csm_mcss_hardening_modulus")
      real(wp), intent(in) :: props(MCSS_NPROPS), statev(MCSS_NSTATEV), sig(6), dg_by_dsig(6)
      real(wp) :: H
      H = mcss_hardening_modulus(mcss_params_from_props(props), mcss_state_from_statev(statev), &
                                 sig, dg_by_dsig)
   end function csm_mcss_hardening_modulus

   pure subroutine csm_mcss_update_hardening(props, statev, deps_p) &
         bind(C, name="csm_mcss_update_hardening")
      !! Advance STATEV by a plastic strain increment (engineering shear), in place.
      real(wp), intent(in)    :: props(MCSS_NPROPS), deps_p(6)
      real(wp), intent(inout) :: statev(MCSS_NSTATEV)

      type(mcss_state_t) :: state

      state = mcss_state_from_statev(statev)
      call mcss_update_hardening(mcss_params_from_props(props), state, deps_p)
      statev = mcss_statev_from_state(state)
   end subroutine csm_mcss_update_hardening

   pure subroutine csm_mcss_elastic_stiffness(props, statev, stiff_e) &
         bind(C, name="csm_mcss_elastic_stiffness")
      real(wp), intent(in)  :: props(MCSS_NPROPS), statev(MCSS_NSTATEV)
      real(wp), intent(out) :: stiff_e(6,6)
      stiff_e = mcss_elastic_stiffness(mcss_params_from_props(props), mcss_state_from_statev(statev))
   end subroutine csm_mcss_elastic_stiffness

   pure subroutine csm_mcss_continuum_tangent(props, statev, sig, stiff_ep, is_singular) &
         bind(C, name="csm_mcss_continuum_tangent")
      !! Continuum D_ep on the surface; is_singular = 1 when D_e was returned instead.
      real(wp),       intent(in)  :: props(MCSS_NPROPS), statev(MCSS_NSTATEV), sig(6)
      real(wp),       intent(out) :: stiff_ep(6,6)
      integer(c_int), intent(out) :: is_singular

      logical :: singular

      call mcss_continuum_tangent(mcss_params_from_props(props), mcss_state_from_statev(statev), &
                                  sig, stiff_ep, singular)
      is_singular = merge(1_c_int, 0_c_int, singular)
   end subroutine csm_mcss_continuum_tangent

   ! ---------------------------------------------------------------------------
   ! One strain increment through integrate_stress (class layer)
   ! ---------------------------------------------------------------------------

   subroutine csm_mcss_integrate(props, statev, sig, deps, method, ftol, stol, dt_min, &
                                 max_substeps, status) bind(C, name="csm_mcss_integrate")
      !! Integrate one increment; sig and statev updated in place.
      !! method: CSM_CAPI_EULER (0) or CSM_CAPI_CUTTING_PLANE (1).
      !! ftol, stol, dt_min, max_substeps: integrator_params_t fields; max_substeps <= 0
      !! keeps the default. PROPS(10:12) are ignored here: the arguments set the integrator.
      !! status: 0 on success, 1 for an unknown method (nothing changed). Integrator
      !! failures are error stop (see the module header).
      real(wp),       intent(in)    :: props(MCSS_NPROPS), deps(6)
      real(wp),       intent(inout) :: statev(MCSS_NSTATEV), sig(6)
      integer(c_int), value         :: method, max_substeps
      real(wp),       value         :: ftol, stol, dt_min
      integer(c_int), intent(out)   :: status

      type(mcss_model_t)        :: model
      type(integrator_params_t) :: iparams

      status = 0
      iparams = integrator_params_t(ftol=ftol, stol=stol, dt_min=dt_min)
      if (max_substeps > 0) iparams%max_substeps = max_substeps

      model = mcss_from_props(props)
      call mcss_load_state(model, statev)

      select case (method)
      case (CSM_CAPI_EULER)
         call integrate_stress(model, sig, deps, INTEGRATION_EULER, iparams)
      case (CSM_CAPI_CUTTING_PLANE)
         call integrate_stress(model, sig, deps, INTEGRATION_CUTTING_PLANE, iparams)
      case default
         status = 1
         return
      end select

      call mcss_save_state(model, statev)
   end subroutine csm_mcss_integrate

end module mod_csm_capi_mcss
