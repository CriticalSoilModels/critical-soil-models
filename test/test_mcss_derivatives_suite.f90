! Finite-difference verification of the MCSS analytical derivatives.
!
! flow_rule is checked against a central difference of yield_fn over σ.
! hardening_modulus is checked against ∂F/∂λ at fixed σ, obtained by driving
! update_hardening with ±h·m (see mod_fd_checks).
!
! Math and the expected outcome of each case: notes/theory_manual.typ, MCSS chapter.

module mod_test_mcss_derivatives_suite
   use mod_csm_kinds,         only: wp
   use mod_mcss_types,        only: mcss_params_t, mcss_state_t, DEFAULT_AS_PARAMS
   use mod_mcss_model,        only: mcss_model_t
   use mod_mcss_functions,    only: MCSS_NSTATEV
   use mod_stress_invariants, only: calc_sig_inv
   use mod_strain_invariants, only: calc_eps_vol_inv, calc_dev_strain, calc_eps_q_inv
   use mod_fd_checks,         only: fd_flow_rule, fd_hardening_modulus
   use ieee_arithmetic,       only: ieee_is_finite
   use testdrive,             only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_mcss_derivatives_suite

   real(wp), parameter :: PI         = 4.0_wp * atan(1.0_wp)
   real(wp), parameter :: DEG_TO_RAD = PI / 180.0_wp

   ! Material — same values as test_mcss_functions_suite
   real(wp), parameter :: G_TEST   = 10000.0_wp               !! [kPa]
   real(wp), parameter :: NU_TEST  = 0.3_wp
   real(wp), parameter :: C_PEAK   = 10.0_wp                  !! [kPa]
   real(wp), parameter :: C_RES    = 2.0_wp                   !! [kPa]
   real(wp), parameter :: PHI_PEAK = 30.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PHI_RES  = 20.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PSI_PEAK = 10.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PSI_RES  = 0.0_wp                   !! [rad]
   real(wp), parameter :: FACTOR   = 100.0_wp

   ! FD step sizes and tolerances (reasoning in notes, section "FD checks")
   real(wp), parameter :: H_SIG        = 1.0e-4_wp   !! Stress step [kPa]
   real(wp), parameter :: H_LAMBDA     = 1.0e-7_wp   !! Plastic-multiplier step, 2nd-order forward [-]
   real(wp), parameter :: TOL_FLOW     = 1.0e-6_wp   !! Relative, flow rule
   real(wp), parameter :: TOL_H        = 1.0e-5_wp   !! Relative, hardening modulus

   ! Test stresses [kPa], compression negative
   real(wp), parameter :: SIG_GENERAL(6) = &          !! Inner Abbo-Sloan region
      [-150.0_wp, -80.0_wp, -100.0_wp, 20.0_wp, 10.0_wp, -15.0_wp]
   real(wp), parameter :: SIG_NEAR_TXC(6) = &         !! Outer region, near triaxial compression
      [-200.0_wp, -100.0_wp, -100.5_wp, 0.2_wp, 0.0_wp, 0.0_wp]

   ! Pre-strain for the non-proportional case: pure γ13, not parallel to m at SIG_GENERAL
   real(wp), parameter :: EPS_P_SHEAR(6) = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.006_wp, 0.0_wp]
   real(wp), parameter :: EPS_Q_PRE      = 0.005_wp  !! Target eps_q for proportional pre-strain

contains

   subroutine collect_mcss_derivatives_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("flow_rule vs FD: inner region",            test_flow_rule_inner),         &
         new_unittest("flow_rule vs FD: outer region",            test_flow_rule_outer),         &
         new_unittest("H vs FD: virgin state",                    test_hmod_virgin),             &
         new_unittest("H vs FD: proportional pre-strain",         test_hmod_proportional),       &
         new_unittest("H vs FD: non-proportional pre-strain",     test_hmod_non_proportional),   &
         new_unittest("H vs FD: cohesionless (c = 0)",            test_hmod_cohesionless)        &
      ]
   end subroutine collect_mcss_derivatives_suite

   ! ---------------------------------------------------------------------------
   ! Helpers
   ! ---------------------------------------------------------------------------

   function make_model(c_peak, c_res) result(model)
      !! MCSS parameters; model%initial_state gives the peak state, zero plastic strain.
      real(wp), intent(in) :: c_peak, c_res
      type(mcss_model_t) :: model

      model%params%G         = G_TEST
      model%params%nu        = NU_TEST
      model%params%c_peak    = c_peak
      model%params%c_res     = c_res
      model%params%phi_peak  = PHI_PEAK
      model%params%phi_res   = PHI_RES
      model%params%psi_peak  = PSI_PEAK
      model%params%psi_res   = PSI_RES
      model%params%factor    = FACTOR
      model%params%as_params = DEFAULT_AS_PARAMS

      model%yield_tol = 1.0e-8_wp
      model%max_substeps = 0
      model%dt_min    = 1.0e-9_wp
   end function make_model

   pure function eps_q_of(eps) result(eps_q)
      real(wp), intent(in) :: eps(6)
      real(wp) :: eps_q
      eps_q = calc_eps_q_inv(calc_dev_strain(eps, calc_eps_vol_inv(eps)))
   end function eps_q_of

   subroutine check_rel(error, actual, expected, tol, label)
      !! Relative comparison that reports both values on failure.
      type(error_type), allocatable, intent(out) :: error
      real(wp),         intent(in) :: actual, expected, tol
      character(len=*), intent(in) :: label

      character(len=200) :: msg
      real(wp) :: rel_err

      rel_err = abs(actual - expected) / max(abs(expected), 1.0_wp)
      write(msg, '(a, ": analytic=", es16.8, " fd=", es16.8, " rel_err=", es9.2)') &
         label, actual, expected, rel_err
      call check(error, ieee_is_finite(actual) .and. rel_err < tol, .true., more=trim(msg))
   end subroutine check_rel

   subroutine check_rel_vec(error, actual, expected, tol, label)
      !! Max component error, relative to the norm of the reference vector.
      type(error_type), allocatable, intent(out) :: error
      real(wp),         intent(in) :: actual(6), expected(6), tol
      character(len=*), intent(in) :: label

      character(len=200) :: msg
      real(wp) :: rel_err
      integer  :: i_worst

      i_worst = maxloc(abs(actual - expected), dim=1)
      rel_err = abs(actual(i_worst) - expected(i_worst)) / max(norm2(expected), 1.0e-12_wp)
      write(msg, '(a, ": worst slot ", i0, " analytic=", es16.8, " fd=", es16.8, " rel_err=", es9.2)') &
         label, i_worst, actual(i_worst), expected(i_worst), rel_err
      call check(error, all(ieee_is_finite(actual)) .and. rel_err < tol, .true., more=trim(msg))
   end subroutine check_rel_vec

   ! ---------------------------------------------------------------------------
   ! Flow rule — positive control for the FD machinery and dF/dσ itself
   ! ---------------------------------------------------------------------------

   subroutine test_flow_rule_inner(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: p, q, lode, state(MCSS_NSTATEV)
      character(len=100) :: msg

      model = make_model(C_PEAK, C_RES)
      call model%initial_state(state)

      call calc_sig_inv(SIG_GENERAL, p, q, lode)
      write(msg, '("SIG_GENERAL must lie in the inner region, lode [deg] =", f8.3)') lode / DEG_TO_RAD
      call check(error, abs(lode) < model%params%as_params%lode_t, .true., more=trim(msg))
      if (allocated(error)) return

      call check_rel_vec(error, model%flow_rule(SIG_GENERAL, state), &
                         fd_flow_rule(model, SIG_GENERAL, state, H_SIG), TOL_FLOW, "inner")
   end subroutine test_flow_rule_inner

   subroutine test_flow_rule_outer(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: p, q, lode, state(MCSS_NSTATEV)
      character(len=100) :: msg

      model = make_model(C_PEAK, C_RES)
      call model%initial_state(state)

      call calc_sig_inv(SIG_NEAR_TXC, p, q, lode)
      write(msg, '("SIG_NEAR_TXC must lie in the outer region, lode [deg] =", f8.3)') lode / DEG_TO_RAD
      call check(error, abs(lode) > model%params%as_params%lode_t, .true., more=trim(msg))
      if (allocated(error)) return

      call check_rel_vec(error, model%flow_rule(SIG_NEAR_TXC, state), &
                         fd_flow_rule(model, SIG_NEAR_TXC, state, H_SIG), TOL_FLOW, "outer")
   end subroutine test_flow_rule_outer

   ! ---------------------------------------------------------------------------
   ! Hardening modulus
   ! ---------------------------------------------------------------------------

   subroutine test_hmod_virgin(error)
      !! eps_p = 0, peak strength.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: m(6), state(MCSS_NSTATEV)

      model = make_model(C_PEAK, C_RES)
      call model%initial_state(state)
      m     = model%plastic_potential(SIG_GENERAL, state)

      call check_rel(error, model%hardening_modulus(SIG_GENERAL, state, m), &
                     fd_hardening_modulus(model, SIG_GENERAL, state, m, H_LAMBDA), &
                     TOL_H, "virgin")
   end subroutine test_hmod_virgin

   subroutine test_hmod_proportional(error)
      !! Pre-strain parallel to m (proportional loading).
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: m(6), state(MCSS_NSTATEV)

      model = make_model(C_PEAK, C_RES)
      call model%initial_state(state)
      m     = model%plastic_potential(SIG_GENERAL, state)
      call model%update_hardening(state, (EPS_Q_PRE / eps_q_of(m)) * m)

      call check_rel(error, model%hardening_modulus(SIG_GENERAL, state, m), &
                     fd_hardening_modulus(model, SIG_GENERAL, state, m, H_LAMBDA), &
                     TOL_H, "proportional")
   end subroutine test_hmod_proportional

   subroutine test_hmod_non_proportional(error)
      !! Pre-strain not parallel to m. With eps_p_eq accumulated incrementally the
      !! rate is eps_q(dev m) regardless of history; with eps_q(total eps_p) it was not.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: m(6), state(MCSS_NSTATEV)

      model = make_model(C_PEAK, C_RES)
      call model%initial_state(state)
      call model%update_hardening(state, EPS_P_SHEAR)
      m     = model%plastic_potential(SIG_GENERAL, state)

      call check_rel(error, model%hardening_modulus(SIG_GENERAL, state, m), &
                     fd_hardening_modulus(model, SIG_GENERAL, state, m, H_LAMBDA), &
                     TOL_H, "non-proportional")
   end subroutine test_hmod_non_proportional

   subroutine test_hmod_cohesionless(error)
      !! c_peak = c_res = 0 (friction-only softening). Tip smoothing a = 0, so
      !! any a²/c term must be written without dividing by c.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: m(6), state(MCSS_NSTATEV)

      model = make_model(0.0_wp, 0.0_wp)
      call model%initial_state(state)
      m     = model%plastic_potential(SIG_GENERAL, state)

      call check_rel(error, model%hardening_modulus(SIG_GENERAL, state, m), &
                     fd_hardening_modulus(model, SIG_GENERAL, state, m, H_LAMBDA), &
                     TOL_H, "cohesionless")
   end subroutine test_hmod_cohesionless

end module mod_test_mcss_derivatives_suite
