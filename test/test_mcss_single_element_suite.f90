! Single-element MCSS tests through the full integrator (integrate_stress → euler_substep).
!
! Strain-controlled paths from an isotropic start. After every increment the
! driver checks the invariants the model must satisfy regardless of path:
!   - stress and state are finite
!   - eps_p_eq never decreases, and c, phi, psi never increase (damage-like softening)
!   - c, phi, psi stay within [residual, peak]
!   - an elastic increment ends inside the surface; a plastic one ends on it (|F| small)
! Algorithm and tolerances: notes/theory_manual.typ, chapter "Stress integration".

module mod_test_mcss_single_element_suite
   use mod_csm_kinds,         only: wp
   use mod_mcss_types,        only: DEFAULT_AS_PARAMS
   use mod_mcss_model,        only: mcss_model_t
   use mod_integrate_stress,  only: integrate_stress, integrator_params_t, INTEGRATION_EULER, &
                                    INTEGRATION_CUTTING_PLANE
   use mod_strain_invariants, only: calc_eps_vol_inv, calc_dev_strain, calc_eps_q_inv
   use ieee_arithmetic,       only: ieee_is_finite
   use testdrive,             only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_mcss_single_element_suite

   real(wp), parameter :: PI         = 4.0_wp * atan(1.0_wp)
   real(wp), parameter :: DEG_TO_RAD = PI / 180.0_wp

   ! Material — same values as the other MCSS suites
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
   real(wp), parameter :: F_ON_SURF  = 1.0e-6_wp   !! |F| accepted as "on the surface" [kPa]
   real(wp), parameter :: MONO_TOL   = 1.0e-12_wp  !! Round-off allowance on monotonicity
   real(wp), parameter :: STRAIN_INC = 1.0e-4_wp   !! Strain per increment [-]
   real(wp), parameter :: TOL_CP_FINE = 1.0e-3_wp  !! Cutting plane vs fine Euler, 3000 increments [-]

contains

   subroutine collect_mcss_single_element_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("simple shear: monotonic to residual",       test_simple_shear),     &
         new_unittest("isochoric compression: monotonic to residual", test_isochoric_comp), &
         new_unittest("cyclic simple shear: no strength recovery",  test_cyclic_shear),     &
         new_unittest("unload-reload in one increment matches fine path", test_unload_reload), &
         new_unittest("cutting plane: simple shear to residual",       test_cp_simple_shear), &
         new_unittest("cutting plane: isochoric compression to residual", test_cp_isochoric),  &
         new_unittest("cutting plane: cyclic shear, no strength recovery", test_cp_cyclic),    &
         new_unittest("cutting plane: converges to Euler as increments shrink", test_cp_convergence) &
      ]
   end subroutine collect_mcss_single_element_suite

   ! ---------------------------------------------------------------------------
   ! Helpers
   ! ---------------------------------------------------------------------------

   function make_model() result(model)
      !! MCSS at peak state, zero plastic strain.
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

      model%state%c        = C_PEAK
      model%state%phi      = PHI_PEAK
      model%state%psi      = PSI_PEAK
      model%state%eps_p    = 0.0_wp
      model%state%eps_p_eq = 0.0_wp

      model%yield_tol    = FTOL
      model%max_substeps = 0
      model%dt_min       = 1.0e-9_wp
   end function make_model

   subroutine drive(error, model, sig, deps_inc, n_inc, label, n_plastic, method)
      !! Apply n_inc equal strain increments, checking the invariants after each.
      !! method: integrator name (default INTEGRATION_EULER).
      type(error_type), allocatable, intent(out)   :: error
      type(mcss_model_t),            intent(inout) :: model
      real(wp),                      intent(inout) :: sig(6)
      real(wp),                      intent(in)    :: deps_inc(6)
      integer,                       intent(in)    :: n_inc
      character(len=*),              intent(in)    :: label
      integer,                       intent(inout) :: n_plastic  !! Count of plastic increments
      character(len=*), optional,    intent(in)    :: method

      type(integrator_params_t) :: iparams
      real(wp) :: eq_old, c_old, phi_old, psi_old, F
      character(len=200) :: msg
      integer :: k
      logical :: plastic

      character(len=:), allocatable :: integ

      iparams = integrator_params_t(ftol=FTOL)
      integ   = INTEGRATION_EULER
      if (present(method)) integ = method

      do k = 1, n_inc
         eq_old  = model%state%eps_p_eq
         c_old   = model%state%c
         phi_old = model%state%phi
         psi_old = model%state%psi

         call integrate_stress(model, sig, deps_inc, integ, iparams)

         F       = model%yield_fn(sig)
         plastic = model%state%eps_p_eq > eq_old
         if (plastic) n_plastic = n_plastic + 1

         write(msg, '(a, " increment ", i0, ": ")') label, k

         call check(error, all(ieee_is_finite(sig)) .and. ieee_is_finite(model%state%eps_p_eq) &
                    .and. ieee_is_finite(model%state%c), .true., more=trim(msg)//"non-finite stress or state")
         if (allocated(error)) return

         call check(error, model%state%eps_p_eq >= eq_old - MONO_TOL, .true., &
                    more=trim(msg)//"eps_p_eq decreased")
         if (allocated(error)) return

         call check(error, model%state%c   <= c_old   + MONO_TOL .and. &
                           model%state%phi <= phi_old + MONO_TOL .and. &
                           model%state%psi <= psi_old + MONO_TOL, .true., &
                    more=trim(msg)//"strength increased (c, phi or psi)")
         if (allocated(error)) return

         call check(error, model%state%c   >= C_RES   - MONO_TOL .and. &
                           model%state%phi >= PHI_RES - MONO_TOL, .true., &
                    more=trim(msg)//"strength below residual")
         if (allocated(error)) return

         if (plastic) then
            write(msg, '(a, " increment ", i0, ": plastic but off the surface, F = ", es12.4)') label, k, F
            call check(error, abs(F) < F_ON_SURF, .true., more=trim(msg))
         else
            write(msg, '(a, " increment ", i0, ": elastic but outside the surface, F = ", es12.4)') label, k, F
            call check(error, F < FTOL, .true., more=trim(msg))
         end if
         if (allocated(error)) return
      end do
   end subroutine drive

   pure function eps_q_of(eps) result(eps_q)
      real(wp), intent(in) :: eps(6)
      real(wp) :: eps_q
      eps_q = calc_eps_q_inv(calc_dev_strain(eps, calc_eps_vol_inv(eps)))
   end function eps_q_of

   subroutine check_near_residual(error, model, label)
      !! After a long monotonic path, eta*eps_p_eq is large, so c is within 1% of the
      !! peak-residual range from c_res.
      type(error_type), allocatable, intent(out) :: error
      type(mcss_model_t),            intent(in)  :: model
      character(len=*),              intent(in)  :: label

      character(len=200) :: msg

      write(msg, '(a, ": not near residual, c = ", f10.5, ", eps_p_eq = ", es12.4)') &
         label, model%state%c, model%state%eps_p_eq
      call check(error, model%state%c - C_RES < 0.01_wp * (C_PEAK - C_RES), .true., more=trim(msg))
   end subroutine check_near_residual

   ! ---------------------------------------------------------------------------
   ! Tests
   ! ---------------------------------------------------------------------------

   subroutine test_simple_shear(error)
      !! gamma_12 to 0.1 in 1000 increments, all other strains zero. Yield near
      !! gamma ~ 0.006; eta = 100 puts the material at residual well before the end.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6)
      integer  :: n_plastic

      model     = make_model()
      sig       = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      n_plastic = 0

      call drive(error, model, sig, [0.0_wp, 0.0_wp, 0.0_wp, STRAIN_INC, 0.0_wp, 0.0_wp], &
                 1000, "simple shear", n_plastic)
      if (allocated(error)) return

      call check(error, n_plastic > 0, .true., more="simple shear: never yielded")
      if (allocated(error)) return
      call check_near_residual(error, model, "simple shear")
   end subroutine test_simple_shear

   subroutine test_isochoric_comp(error)
      !! Axial compression with equal lateral extension, zero volume change:
      !! deps = [-1, 1/2, 1/2, 0, 0, 0] * 1e-4, 1000 increments.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6)
      integer  :: n_plastic

      model     = make_model()
      sig       = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      n_plastic = 0

      call drive(error, model, sig, &
                 [-STRAIN_INC, 0.5_wp*STRAIN_INC, 0.5_wp*STRAIN_INC, 0.0_wp, 0.0_wp, 0.0_wp], &
                 1000, "isochoric compression", n_plastic)
      if (allocated(error)) return

      call check(error, n_plastic > 0, .true., more="isochoric compression: never yielded")
      if (allocated(error)) return
      call check_near_residual(error, model, "isochoric compression")
   end subroutine test_isochoric_comp

   subroutine test_cyclic_shear(error)
      !! gamma_12: 0 -> +0.02 -> -0.02 -> +0.02. Reverse plastic flow must not recover
      !! strength (checked every increment by drive), and the accumulated eps_p_eq
      !! must end well above eps_q of the total plastic strain, which the reversals
      !! partly cancel.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6), dgam(6)
      integer  :: n_plastic, n_forward
      character(len=200) :: msg

      model     = make_model()
      sig       = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      n_plastic = 0
      dgam      = [0.0_wp, 0.0_wp, 0.0_wp, STRAIN_INC, 0.0_wp, 0.0_wp]

      call drive(error, model, sig,  dgam, 200, "cyclic shear, load",   n_plastic)
      if (allocated(error)) return
      n_forward = n_plastic

      call drive(error, model, sig, -dgam, 400, "cyclic shear, reverse", n_plastic)
      if (allocated(error)) return
      call check(error, n_plastic > n_forward, .true., more="cyclic shear: no reverse yielding")
      if (allocated(error)) return

      call drive(error, model, sig,  dgam, 400, "cyclic shear, reload",  n_plastic)
      if (allocated(error)) return

      write(msg, '("cyclic shear: eps_p_eq = ", es12.4, " not above eps_q(total eps_p) = ", es12.4)') &
         model%state%eps_p_eq, eps_q_of(model%state%eps_p)
      call check(error, model%state%eps_p_eq > 1.5_wp * eps_q_of(model%state%eps_p), .true., more=trim(msg))
   end subroutine test_cyclic_shear

   subroutine test_unload_reload(error)
      !! From a shear state on the yield surface, reverse gamma_12 by 0.02 in ONE
      !! increment. The path unloads elastically through the interior and yields
      !! on the opposite side (elastic range ~2*tau_y/G ~ 0.012 < 0.02). The result
      !! must match the same reversal in 200 small increments. Without the
      !! unloading check the split returns alpha = 0 and the whole step is
      !! integrated as plastic from the start point.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model, model_big, model_fine
      real(wp) :: sig(6), sig_big(6), sig_fine(6), dgam(6), F_start, rel_sig, rel_eq
      integer  :: n_plastic
      character(len=200) :: msg
      real(wp), parameter :: TOL_MATCH = 1.0e-3_wp

      model     = make_model()
      sig       = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      n_plastic = 0
      dgam      = [0.0_wp, 0.0_wp, 0.0_wp, STRAIN_INC, 0.0_wp, 0.0_wp]

      call drive(error, model, sig, dgam, 100, "unload-reload, load", n_plastic)
      if (allocated(error)) return
      F_start = model%yield_fn(sig)
      call check(error, n_plastic > 0 .and. abs(F_start) < F_ON_SURF, .true., &
                 more="unload-reload: load path did not end on the yield surface")
      if (allocated(error)) return

      model_big  = model;  sig_big  = sig
      model_fine = model;  sig_fine = sig

      call drive(error, model_big,  sig_big,  -200.0_wp * dgam,   1, "unload-reload, one increment", n_plastic)
      if (allocated(error)) return
      call drive(error, model_fine, sig_fine, -dgam,            200, "unload-reload, fine path",     n_plastic)
      if (allocated(error)) return

      call check(error, model_big%state%eps_p_eq > model%state%eps_p_eq, .true., &
                 more="unload-reload: one-increment path never yielded on the opposite side")
      if (allocated(error)) return

      rel_sig = norm2(sig_big - sig_fine) / norm2(sig_fine)
      rel_eq  = abs(model_big%state%eps_p_eq - model_fine%state%eps_p_eq) / model_fine%state%eps_p_eq
      write(msg, '("unload-reload: one increment vs fine path, rel. stress diff = ", es10.3, &
                 &", rel. eps_p_eq diff = ", es10.3)') rel_sig, rel_eq
      call check(error, rel_sig < TOL_MATCH .and. rel_eq < TOL_MATCH, .true., more=trim(msg))
   end subroutine test_unload_reload

   ! ---------------------------------------------------------------------------
   ! Cutting-plane return: same path invariants, plus convergence to Euler
   ! ---------------------------------------------------------------------------

   subroutine test_cp_simple_shear(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6)
      integer  :: n_plastic

      model     = make_model()
      sig       = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      n_plastic = 0

      call drive(error, model, sig, [0.0_wp, 0.0_wp, 0.0_wp, STRAIN_INC, 0.0_wp, 0.0_wp], &
                 1000, "cp simple shear", n_plastic, INTEGRATION_CUTTING_PLANE)
      if (allocated(error)) return
      call check(error, n_plastic > 0, .true., more="cp simple shear: never yielded")
      if (allocated(error)) return
      call check_near_residual(error, model, "cp simple shear")
   end subroutine test_cp_simple_shear

   subroutine test_cp_isochoric(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6)
      integer  :: n_plastic

      model     = make_model()
      sig       = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      n_plastic = 0

      call drive(error, model, sig, &
                 [-STRAIN_INC, 0.5_wp*STRAIN_INC, 0.5_wp*STRAIN_INC, 0.0_wp, 0.0_wp, 0.0_wp], &
                 1000, "cp isochoric compression", n_plastic, INTEGRATION_CUTTING_PLANE)
      if (allocated(error)) return
      call check(error, n_plastic > 0, .true., more="cp isochoric compression: never yielded")
      if (allocated(error)) return
      call check_near_residual(error, model, "cp isochoric compression")
   end subroutine test_cp_isochoric

   subroutine test_cp_cyclic(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6), dgam(6)
      integer  :: n_plastic, n_forward

      model     = make_model()
      sig       = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      n_plastic = 0
      dgam      = [0.0_wp, 0.0_wp, 0.0_wp, STRAIN_INC, 0.0_wp, 0.0_wp]

      call drive(error, model, sig,  dgam, 200, "cp cyclic, load",    n_plastic, INTEGRATION_CUTTING_PLANE)
      if (allocated(error)) return
      n_forward = n_plastic
      call drive(error, model, sig, -dgam, 400, "cp cyclic, reverse", n_plastic, INTEGRATION_CUTTING_PLANE)
      if (allocated(error)) return
      call check(error, n_plastic > n_forward, .true., more="cp cyclic: no reverse yielding")
      if (allocated(error)) return
      call drive(error, model, sig,  dgam, 400, "cp cyclic, reload",  n_plastic, INTEGRATION_CUTTING_PLANE)
   end subroutine test_cp_cyclic

   subroutine test_cp_convergence(error)
      !! Simple shear to gamma_12 = 0.03. Reference: Euler with 3000 increments.
      !! The cutting-plane error must shrink as the increment shrinks
      !! (30 -> 300 -> 3000 increments) and be small at the finest.
      type(error_type), allocatable, intent(out) :: error

      real(wp), parameter :: GAMMA_END = 0.03_wp
      integer,  parameter :: N_INC(3)  = [30, 300, 3000]
      real(wp), parameter :: TOL_FINE  = TOL_CP_FINE

      type(mcss_model_t) :: model
      real(wp) :: sig(6), sig_ref(6), eq_ref, err_sig(3), err_eq(3)
      integer  :: n_plastic, i
      character(len=250) :: msg

      ! Reference
      model = make_model();  sig_ref = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp];  n_plastic = 0
      call drive(error, model, sig_ref, &
                 [0.0_wp, 0.0_wp, 0.0_wp, GAMMA_END / 3000.0_wp, 0.0_wp, 0.0_wp], &
                 3000, "cp convergence, Euler reference", n_plastic)
      if (allocated(error)) return
      eq_ref = model%state%eps_p_eq

      do i = 1, 3
         model = make_model();  sig = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp];  n_plastic = 0
         call drive(error, model, sig, &
                    [0.0_wp, 0.0_wp, 0.0_wp, GAMMA_END / real(N_INC(i), wp), 0.0_wp, 0.0_wp], &
                    N_INC(i), "cp convergence", n_plastic, INTEGRATION_CUTTING_PLANE)
         if (allocated(error)) return
         err_sig(i) = norm2(sig - sig_ref) / norm2(sig_ref)
         err_eq(i)  = abs(model%state%eps_p_eq - eq_ref) / eq_ref
      end do

      write(msg, '("cp convergence: rel. stress error ", 3es10.2, "; rel. eps_p_eq error ", 3es10.2)') &
         err_sig, err_eq
      call check(error, err_sig(2) < err_sig(1) .and. err_sig(3) < err_sig(2) .and. &
                        err_eq(2)  < err_eq(1)  .and. err_eq(3)  < err_eq(2), .true., &
                 more=trim(msg)//" (not decreasing)")
      if (allocated(error)) return
      call check(error, err_sig(3) < TOL_FINE .and. err_eq(3) < TOL_FINE, .true., more=trim(msg))
   end subroutine test_cp_convergence

end module mod_test_mcss_single_element_suite
