! Implicit (backward Euler) return, src/integrators/implicit_return.f90, on MCSS.
!
! Oracles, none of them the implicit return itself:
!   - the yield condition at the end state (|F| < ftol);
!   - Euler substepping: a path split into more increments converges to the same
!     stress, with the error dropping at first order;
!   - the continuum tangent D_ep: the algorithmic tangent approaches it as the
!     increment shrinks;
!   - central differences of the integrator: the algorithmic tangent is dsig/ddeps
!     of the integrated step.
! Derivation and evidence: notes/theory_manual.typ, "Implicit return".

module mod_test_implicit_return_suite
   use mod_csm_kinds,         only: wp
   use mod_mcss_types,        only: DEFAULT_AS_PARAMS
   use mod_mcss_model,        only: mcss_model_t
   use mod_mcss_functions,    only: MCSS_NSTATEV
   use mod_implicit_return,   only: implicit_return
   use mod_integrate_stress,  only: integrate_stress, integrator_params_t, INTEGRATION_EULER, &
                                    INTEGRATION_IMPLICIT
   use testdrive,             only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_implicit_return_suite

   integer, parameter :: I_EPS_P_EQ = 10   !! Accumulated plastic strain in the state array (MCSS_STATE_NAMES)

   real(wp), parameter :: PI         = 4.0_wp * atan(1.0_wp)
   real(wp), parameter :: DEG_TO_RAD = PI / 180.0_wp

   ! Material: same values as the other MCSS suites
   real(wp), parameter :: G_TEST   = 10000.0_wp               !! [kPa]
   real(wp), parameter :: NU_TEST  = 0.3_wp
   real(wp), parameter :: C_PEAK   = 10.0_wp                  !! [kPa]
   real(wp), parameter :: C_RES    = 2.0_wp                   !! [kPa]
   real(wp), parameter :: PHI_PEAK = 30.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PHI_RES  = 20.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PSI_PEAK = 10.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PSI_RES  = 0.0_wp                   !! [rad]
   real(wp), parameter :: FACTOR   = 100.0_wp

   real(wp), parameter :: P0         = -100.0_wp   !! Initial isotropic stress [kPa]
   real(wp), parameter :: FTOL       = 1.0e-8_wp   !! Integrator yield tolerance [kPa]
   real(wp), parameter :: STRAIN_INC = 1.0e-4_wp   !! Strain per increment to reach yield [-]

   real(wp), parameter :: SHEAR(6)    = [0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: MIXED(6)    = [-0.3_wp, 0.1_wp, 0.1_wp, 1.0_wp, 0.2_wp, -0.1_wp]
   real(wp), parameter :: TRIAXIAL(6) = [-1.0_wp, 0.3_wp, 0.3_wp, 0.0_wp, 0.0_wp, 0.0_wp]

contains

   subroutine collect_implicit_return_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("elastic step: D_e deps, tangent D_e",              test_elastic),        &
         new_unittest("plastic step ends on the surface",                 test_on_surface),     &
         new_unittest("refined path converges to Euler substepping",      test_converges),      &
         new_unittest("tangent = central differences of the step (shear)", test_fd_shear),      &
         new_unittest("tangent = central differences of the step (mixed)", test_fd_mixed),      &
         new_unittest("tangent = central differences (triaxial corner)",  test_fd_corner),      &
         new_unittest("small increment: tangent -> continuum D_ep",       test_continuum_limit) &
      ]
   end subroutine collect_implicit_return_suite

   ! ---------------------------------------------------------------------------
   ! Helpers
   ! ---------------------------------------------------------------------------

   function make_model() result(model)
      !! MCSS parameters; model%initial_state gives the peak state, zero plastic strain.
      type(mcss_model_t) :: model

      model%params%G         = G_TEST
      model%params%nu        = NU_TEST
      model%params%c_peak    = C_PEAK
      model%params%c_res     = C_RES
      model%params%phi_peak  = PHI_PEAK
      model%params%phi_res   = PHI_RES
      model%params%psi_peak  = PSI_PEAK
      model%params%psi_res   = PSI_RES
      model%params%factor    = FACTOR
      model%params%as_params = DEFAULT_AS_PARAMS

      model%yield_tol    = FTOL
      model%max_substeps = 0
      model%dt_min       = 1.0e-9_wp
   end function make_model

   subroutine load_to_yield(model, sig, state, path)
      !! Strain along path from p = P0 (Euler) until plastic flow starts, then 10
      !! more increments: on the surface, slightly softened.
      type(mcss_model_t), intent(out) :: model
      real(wp),           intent(out) :: sig(6)
      real(wp),           intent(out) :: state(MCSS_NSTATEV)
      real(wp),           intent(in)  :: path(6)

      type(integrator_params_t) :: iparams
      integer :: k

      model   = make_model()
      iparams = integrator_params_t(ftol=FTOL)
      sig     = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      call model%initial_state(state)
      do while (state(I_EPS_P_EQ) <= 0.0_wp)
         call integrate_stress(model, sig, state, STRAIN_INC * path, INTEGRATION_EULER, iparams)
      end do
      do k = 1, 10
         call integrate_stress(model, sig, state, STRAIN_INC * path, INTEGRATION_EULER, iparams)
      end do
   end subroutine load_to_yield

   function relative_error(a, b) result(err)
      real(wp), intent(in) :: a(:,:), b(:,:)
      real(wp) :: err
      err = maxval(abs(a - b)) / maxval(abs(b))
   end function relative_error

   ! ---------------------------------------------------------------------------
   ! Tests
   ! ---------------------------------------------------------------------------

   subroutine test_elastic(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig0(6), sig(6), state(MCSS_NSTATEV), deps(6), stiff_alg(6,6)

      model = make_model()
      call model%initial_state(state)
      sig0  = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      sig   = sig0
      deps  = 1.0e-6_wp * SHEAR
      call implicit_return(model, sig, state, deps, integrator_params_t(ftol=FTOL), stiff_alg)
      call check(error, maxval(abs(sig - sig0 - matmul(model%elastic_stiffness(state), deps))) < 1.0e-12_wp, &
                 .true., more="elastic step: sig /= sig0 + D_e deps")
      if (allocated(error)) return
      call check(error, all(stiff_alg == model%elastic_stiffness(state)), .true., &
                 more="elastic step: tangent /= D_e")
   end subroutine test_elastic

   subroutine test_on_surface(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6), state(MCSS_NSTATEV), eps_p_eq0
      character(len=120) :: msg

      call load_to_yield(model, sig, state, SHEAR)
      eps_p_eq0 = state(I_EPS_P_EQ)
      call implicit_return(model, sig, state, 10.0_wp * STRAIN_INC * MIXED, integrator_params_t(ftol=FTOL))
      write(msg, '("|F| = ", es10.3)') abs(model%yield_fn(sig, state))
      call check(error, abs(model%yield_fn(sig, state)) < FTOL, .true., more=trim(msg))
      if (allocated(error)) return
      call check(error, state(I_EPS_P_EQ) > eps_p_eq0, .true., more="no plastic strain accumulated")
   end subroutine test_on_surface

   subroutine test_converges(error)
      !! Apply the same total strain in N = 1, 10, 100 implicit increments. The end
      !! stress approaches the Euler-substepping stress (stol = 1e-8) at first order:
      !! the error drops by at least 5x per decade of N.
      type(error_type), allocatable, intent(out) :: error

      integer,  parameter :: N_STEPS(3) = [1, 10, 100]
      real(wp), parameter :: TOTAL      = 20.0_wp * STRAIN_INC
      real(wp), parameter :: MIN_DROP   = 5.0_wp
      type(mcss_model_t)        :: model
      type(integrator_params_t) :: iparams
      real(wp) :: sig0(6), sig(6), sig_ref(6), state0(MCSS_NSTATEV), state(MCSS_NSTATEV), err(3)
      character(len=200) :: msg
      integer :: i, k

      call load_to_yield(model, sig0, state0, SHEAR)

      iparams = integrator_params_t(ftol=FTOL, stol=1.0e-8_wp)
      state   = state0
      sig_ref = sig0
      call integrate_stress(model, sig_ref, state, TOTAL * MIXED, INTEGRATION_EULER, iparams)

      do i = 1, size(N_STEPS)
         state = state0
         sig   = sig0
         do k = 1, N_STEPS(i)
            call integrate_stress(model, sig, state, TOTAL * MIXED / N_STEPS(i), INTEGRATION_IMPLICIT, iparams)
         end do
         err(i) = norm2(sig - sig_ref) / norm2(sig_ref)
      end do
      write(msg, '("relative error vs Euler for N = 1, 10, 100: ", 3es10.2)') err
      call check(error, err(2) * MIN_DROP < err(1) .and. err(3) * MIN_DROP < err(2), .true., more=trim(msg))
   end subroutine test_converges

   subroutine check_fd(error, path, direction)
      !! From a yielded state, one implicit step deps = STRAIN_INC * direction. Each
      !! column j of the algorithmic tangent against the central difference of the
      !! integrated stress in deps_j, step H_FD.
      type(error_type), allocatable, intent(out) :: error
      real(wp),                      intent(in)  :: path(6), direction(6)

      real(wp), parameter :: H_FD   = 1.0e-7_wp   !! Strain perturbation [-]
      real(wp), parameter :: FD_TOL = 1.0e-5_wp   !! Relative to max |D_alg| [-]
      type(mcss_model_t)        :: model
      type(integrator_params_t) :: iparams
      real(wp) :: sig0(6), sig(6), sig_p(6), sig_m(6), deps(6), dp(6)
      real(wp) :: state0(MCSS_NSTATEV), state(MCSS_NSTATEV)
      real(wp) :: stiff_alg(6,6), stiff_fd(6,6)
      character(len=120) :: msg
      integer :: j

      call load_to_yield(model, sig0, state0, path)
      iparams = integrator_params_t(ftol=FTOL)
      deps    = STRAIN_INC * direction

      state = state0
      sig   = sig0
      call implicit_return(model, sig, state, deps, iparams, stiff_alg)

      do j = 1, 6
         dp    = 0.0_wp
         dp(j) = H_FD
         state = state0
         sig_p = sig0
         call implicit_return(model, sig_p, state, deps + dp, iparams)
         state = state0
         sig_m = sig0
         call implicit_return(model, sig_m, state, deps - dp, iparams)
         stiff_fd(:, j) = (sig_p - sig_m) / (2.0_wp * H_FD)
      end do

      write(msg, '("max relative difference D_alg vs central differences: ", es10.3)') &
         relative_error(stiff_alg, stiff_fd)
      call check(error, relative_error(stiff_alg, stiff_fd) < FD_TOL, .true., more=trim(msg))
   end subroutine check_fd

   subroutine test_fd_shear(error)
      type(error_type), allocatable, intent(out) :: error
      call check_fd(error, SHEAR, SHEAR)
   end subroutine test_fd_shear

   subroutine test_fd_mixed(error)
      type(error_type), allocatable, intent(out) :: error
      call check_fd(error, SHEAR, MIXED)
   end subroutine test_fd_mixed

   subroutine test_fd_corner(error)
      !! Equal lateral strains: theta = +30 deg, in the rounded Abbo-Sloan corner.
      type(error_type), allocatable, intent(out) :: error
      call check_fd(error, TRIAXIAL, TRIAXIAL)
   end subroutine test_fd_corner

   subroutine test_continuum_limit(error)
      !! As deps -> 0 from a point on the surface, D_alg -> D_ep(sig0) at O(|deps|).
      type(error_type), allocatable, intent(out) :: error

      real(wp), parameter :: H_STEPS(3) = [1.0e-5_wp, 1.0e-6_wp, 1.0e-7_wp]
      real(wp), parameter :: LIMIT_TOL  = 1.0e-3_wp   !! Relative, at the smallest step [-]
      real(wp), parameter :: MIN_DROP   = 10.0_wp     !! err(1e-5) / err(1e-7) [-]
      type(mcss_model_t) :: model
      real(wp) :: sig0(6), sig(6), state0(MCSS_NSTATEV), state(MCSS_NSTATEV), stiff_alg(6,6), stiff_ep(6,6), err(3)
      character(len=160) :: msg
      integer :: k

      call load_to_yield(model, sig0, state0, SHEAR)
      call model%elastoplastic_tangent(sig0, state0, FTOL, stiff_ep)

      do k = 1, size(H_STEPS)
         state = state0
         sig   = sig0
         call implicit_return(model, sig, state, H_STEPS(k) * SHEAR, integrator_params_t(ftol=FTOL), stiff_alg)
         err(k) = relative_error(stiff_alg, stiff_ep)
      end do
      write(msg, '("relative |D_alg - D_ep| for |deps| = 1e-5, 1e-6, 1e-7: ", 3es10.2)') err
      call check(error, err(3) < LIMIT_TOL .and. MIN_DROP * err(3) < err(1), .true., more=trim(msg))
   end subroutine test_continuum_limit

end module mod_test_implicit_return_suite
