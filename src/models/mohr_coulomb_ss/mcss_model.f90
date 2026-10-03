! Mohr-Coulomb Strain Softening — concrete implementation of csm_model_t.
!
! All constitutive math lives in mod_mcss_functions (pure, GPU-callable).
! The deferred procedure implementations here are thin wrappers only.
!
! PROPS and STATEV layouts, and the pure conversions between them and the plain-data
! params/state, are in mod_mcss_functions ("PROPS / STATEV"), so the functional (GPU)
! path uses them without this module. The routines here wrap them.
!
! ---------------------------------------------------------------------------
! DEPARTURES FROM LEGACY MCSS (legacy/mohr_coulomb_ss/umat_mcss_legacy.f90)
! Results will NOT match legacy except on monotonic, shear-free paths.
! Details and derivations: notes/theory_manual.typ, MCSS chapter, "Departures from legacy".
!
!   1. Softening is driven by the ACCUMULATED equivalent plastic strain
!      eps_p_eq += eps_q(deps_p) (STATEV(10)). Legacy uses eps_q of the TOTAL
!      plastic strain, so its strength recovers when plastic flow reverses or
!      turns. MCSS is damage-like: plastic flow must only ever weaken the soil.
!   2. eps_q uses engineering-shear weighting (1/2*gamma^2). Legacy weights the
!      shear slots as tensor shear (4/3*eps^2), over-counting shear by 4x.
!   3. The hardening modulus H is the exact one-sided derivative at a virgin
!      state. Legacy returns dEpsPEq/dEpsP = 0 when eps_q < 1e-11, so its first
!      plastic step from a virgin state has no softening in the consistency condition.
!   4. STATEV has 10 entries (legacy: 9). Input files must allocate the extra slot.
!   5. PROPS(11) is the TOTAL number of substep attempts per increment (accepted +
!      rejected). Legacy used it as the retry limit within a single substep, so
!      legacy values (e.g. 10) are far too small here; use 0 for the default.
!   6. UMAT arrays are in Abaqus Voigt order [11,22,33,12,13,23] (legacy: Anura3D
!      order [11,22,33,12,23,13]). Convert with to_internal/from_internal and
!      ANURA3D_ORDER (exported by critical_soil_models) if the solver differs.
!   7. PROPS has no integrator flag (legacy PROPS(10): 0 Euler, 1 Ortiz-Simo); the
!      integrator comes from the CMNAME suffix. Legacy PROPS(11:13) are PROPS(10:12)
!      here, and the Abbo-Sloan constants are PROPS(13:18).
! ---------------------------------------------------------------------------
!
module mod_mcss_model
   use mod_csm_kinds,      only: wp
   use mod_csm_model,      only: csm_model_t, STATE_NAME_LEN
   use mod_mcss_types,     only: mcss_params_t, mcss_state_t, abbo_sloan_params_t, MCSS_STATE_NAMES
   use mod_mcss_functions, only: mcss_yield_fn, mcss_flow_rule, mcss_plastic_potential, &
                                  mcss_update_hardening, mcss_elastic_stiffness, &
                                  mcss_hardening_modulus, &
                                  mcss_params_from_props, mcss_iparams_from_props, &
                                  mcss_state_from_statev, mcss_statev_from_state, MCSS_NSTATEV, &
                                  mcss_set_params, mcss_props_names, mcss_initial_statev, &
                                  mcss_params, mcss_initial_state, mcss_check_params
   use mod_integrator_params, only: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   implicit none
   private

   public :: mcss_model_t, mcss_model, mcss_from_props, mcss_load_state, mcss_save_state
   ! Pure, from mod_mcss_functions: re-exported so a class-layer user needs one module
   public :: mcss_initial_statev, mcss_set_params, mcss_props_names

   type, extends(csm_model_t) :: mcss_model_t
      type(mcss_params_t) :: params
      type(mcss_state_t)  :: state
      real(wp) :: yield_tol
      integer  :: max_substeps   !! Substep attempts per increment (0 = integrator default)
      real(wp) :: dt_min
   contains
      procedure :: yield_fn          => mcss_yield_fn_method
      procedure :: flow_rule         => mcss_flow_rule_method
      procedure :: plastic_potential => mcss_plastic_potential_method
      procedure :: update_hardening  => mcss_update_hardening_method
      procedure :: elastic_stiffness => mcss_elastic_stiffness_method
      procedure :: snapshot           => mcss_snapshot
      procedure :: restore            => mcss_restore
      procedure :: hardening_modulus  => mcss_hardening_modulus_method
      procedure :: state_names        => mcss_state_names_method
   end type mcss_model_t

contains

   ! ---------------------------------------------------------------------------
   ! PROPS / STATEV: thin wrappers around the pure conversions in mod_mcss_functions,
   ! where the index layout lives. mcss_set_params, mcss_props_names and
   ! mcss_initial_statev are re-exported from there unchanged.
   ! ---------------------------------------------------------------------------

   function mcss_model(G, nu, c_peak, c_res, phi_peak, phi_res, psi_peak, psi_res, &
                       factor, as_params) result(model)
      !! One-step initialisation: a virgin MCSS model from labelled inputs, e.g.
      !!    model = mcss_model(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
      !!                       phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, &
      !!                       psi_res=0.0_wp, factor=100.0_wp)
      !! Inputs in PROPS units (angles in degrees); the state is the peak state. Stops
      !! with a message if mcss_check_params rejects the parameters. Integrator settings
      !! are not inputs: pass integrator_params_t to integrate_stress (the model's
      !! yield_tol, max_substeps, dt_min, read only by umat_mcss, take the defaults).
      !! More than six arguments: a keyword builder, the labels are its purpose.
      real(wp), intent(in) :: G         !! Shear modulus [kPa]
      real(wp), intent(in) :: nu        !! Poisson's ratio [-]
      real(wp), intent(in) :: c_peak    !! Peak cohesion [kPa]
      real(wp), intent(in) :: c_res     !! Residual cohesion [kPa]
      real(wp), intent(in) :: phi_peak  !! Peak friction angle [degrees]
      real(wp), intent(in) :: phi_res   !! Residual friction angle [degrees]
      real(wp), intent(in) :: psi_peak  !! Peak dilation angle [degrees]
      real(wp), intent(in) :: psi_res   !! Residual dilation angle [degrees]
      real(wp), intent(in) :: factor    !! Softening rate [-]
      type(abbo_sloan_params_t), intent(in), optional :: as_params  !! Smoothing constants (lode_t in rad)
      type(mcss_model_t) :: model

      character(len=:), allocatable :: message

      model%params = mcss_params(G=G, nu=nu, c_peak=c_peak, c_res=c_res, phi_peak=phi_peak, &
                                 phi_res=phi_res, psi_peak=psi_peak, psi_res=psi_res, &
                                 factor=factor, as_params=as_params)
      message = mcss_check_params(model%params)
      if (len(message) > 0) error stop "mcss_model: " // message

      model%state        = mcss_initial_state(model%params)
      model%yield_tol    = DEFAULT_INTEGRATOR_PARAMS%ftol
      model%max_substeps = DEFAULT_INTEGRATOR_PARAMS%max_substeps
      model%dt_min       = DEFAULT_INTEGRATOR_PARAMS%dt_min
   end function mcss_model

   function mcss_from_props(props) result(model)
      !! Model from PROPS (layout: mcss_props_names); the state is set separately
      !! (mcss_load_state).
      real(wp), intent(in) :: props(:)
      type(mcss_model_t) :: model

      type(integrator_params_t) :: iparams

      model%params = mcss_params_from_props(props)
      iparams      = mcss_iparams_from_props(props)
      model%yield_tol    = iparams%ftol
      model%max_substeps = iparams%max_substeps
      model%dt_min       = iparams%dt_min
   end function mcss_from_props

   subroutine mcss_load_state(model, statev)
      type(mcss_model_t), intent(inout) :: model
      real(wp),           intent(in)    :: statev(:)
      model%state = mcss_state_from_statev(statev)
   end subroutine mcss_load_state

   subroutine mcss_save_state(model, statev)
      type(mcss_model_t), intent(in)    :: model
      real(wp),           intent(inout) :: statev(:)
      statev(1:MCSS_NSTATEV) = mcss_statev_from_state(model%state)
   end subroutine mcss_save_state

   ! ---------------------------------------------------------------------------
   ! Thin wrappers around pure functions
   ! ---------------------------------------------------------------------------

   function mcss_yield_fn_method(self, sig) result(F)
      class(mcss_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6)
      real(wp) :: F
      F = mcss_yield_fn(self%params, self%state, sig)
   end function mcss_yield_fn_method

   function mcss_flow_rule_method(self, sig) result(dF_by_dsig)
      class(mcss_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6)
      real(wp) :: dF_by_dsig(6)
      dF_by_dsig = mcss_flow_rule(self%params, self%state, sig)
   end function mcss_flow_rule_method

   function mcss_plastic_potential_method(self, sig) result(dG_by_dsig)
      class(mcss_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6)
      real(wp) :: dG_by_dsig(6)
      dG_by_dsig = mcss_plastic_potential(self%params, self%state, sig)
   end function mcss_plastic_potential_method

   subroutine mcss_update_hardening_method(self, deps_p)
      class(mcss_model_t), intent(inout) :: self
      real(wp), intent(in) :: deps_p(6)
      call mcss_update_hardening(self%params, self%state, deps_p)
   end subroutine mcss_update_hardening_method

   function mcss_elastic_stiffness_method(self) result(stiff_e)
      class(mcss_model_t), intent(in) :: self
      real(wp) :: stiff_e(6,6)
      stiff_e = mcss_elastic_stiffness(self%params, self%state)
   end function mcss_elastic_stiffness_method

   function mcss_hardening_modulus_method(self, sig, dg_by_dsig) result(H)
      class(mcss_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), dg_by_dsig(6)
      real(wp) :: H
      H = mcss_hardening_modulus(self%params, self%state, sig, dg_by_dsig)
   end function mcss_hardening_modulus_method

   ! ---------------------------------------------------------------------------
   ! snapshot / restore — for integrator rollback
   ! ---------------------------------------------------------------------------

   subroutine mcss_snapshot(self, saved)
      !! Same layout as STATEV (and MCSS_STATE_NAMES).
      class(mcss_model_t), intent(in)    :: self
      real(wp), allocatable, intent(out) :: saved(:)
      saved = mcss_statev_from_state(self%state)
   end subroutine mcss_snapshot

   function mcss_state_names_method(self) result(names)
      !! MCSS_STATE_NAMES: the STATEV / snapshot layout.
      class(mcss_model_t), intent(in) :: self
      character(len=STATE_NAME_LEN), allocatable :: names(:)
      names = MCSS_STATE_NAMES
   end function mcss_state_names_method

   subroutine mcss_restore(self, saved)
      class(mcss_model_t), intent(inout) :: self
      real(wp),            intent(in)    :: saved(:)
      self%state = mcss_state_from_statev(saved)
   end subroutine mcss_restore

end module mod_mcss_model
