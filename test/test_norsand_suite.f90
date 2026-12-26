! NorSand. Checks that do not repeat the model's own formulas:
!   - finite differences of F for the flow rule and for H, with every term active
!     (N, chi, psi and H_y nonzero);
!   - known strengths: M_tc in triaxial compression, 3 M_tc/(3 + M_tc) in extension;
!   - sheared far enough, any start ends at critical state: q/|p| = M and psi_i = 0;
!   - the three integrators converge to one answer as the increments shrink.

module mod_test_norsand_suite
   use mod_csm_kinds,         only: wp
   use mod_norsand_model,     only: norsand_model_t, norsand_from_props
   use mod_norsand_functions, only: NORSAND_NSTATEV
   use mod_integrate_stress,  only: integrate_stress, integrator_params_t, INTEGRATION_EULER, &
                                    INTEGRATION_CUTTING_PLANE, INTEGRATION_IMPLICIT
   use mod_stress_invariants, only: calc_sig_inv
   use mod_fd_checks,         only: fd_flow_rule, fd_hardening_modulus
   use testdrive,             only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_norsand_suite

   integer, parameter :: NS = NORSAND_NSTATEV
   integer, parameter :: I_G = 1, I_PSI = 6, I_PI = 7, I_EPS_P = 8   !! Places in the state array

   real(wp), parameter :: M_TC = 1.25_wp
   real(wp), parameter :: M_TE = 3.0_wp * M_TC / (3.0_wp + M_TC)

   real(wp), parameter :: ISO(6)         = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: K0_STRESS(6)   = [-100.0_wp, -50.0_wp, -50.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: GENERAL(6)     = [-150.0_wp, -80.0_wp, -100.0_wp, 20.0_wp, 10.0_wp, -15.0_wp]
   ! Constant-volume triaxial paths, per unit axial strain
   real(wp), parameter :: COMPRESSION(6) = [-1.0_wp, 0.5_wp, 0.5_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: MIXED(6)       = [-1.0_wp, 0.3_wp, 0.5_wp, 0.4_wp, 0.2_wp, -0.1_wp]

contains

   subroutine collect_norsand_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("first call puts the stress on the surface",       test_initial_image),   &
         new_unittest("flow rule = finite differences (dense, loose)",   test_fd_flow),         &
         new_unittest("H = finite differences (dense, loose)",           test_fd_hardening),    &
         new_unittest("shear modulus follows the pressure",              test_moduli),          &
         new_unittest("critical state in compression, dense and loose",  test_critical_comp),   &
         new_unittest("critical state in extension is weaker",           test_critical_ext),    &
         new_unittest("three integrators converge to one answer",        test_integrators)      &
      ]
   end subroutine collect_norsand_suite

   function make_model(e_o) result(model)
      !! e_o = 0.65 is dense, 0.85 loose: e_c is about 0.80 at 100 kPa
      real(wp), intent(in) :: e_o
      type(norsand_model_t) :: model
      model = norsand_from_props([20000.0_wp, 100.0_wp, 0.5_wp, 0.2_wp, e_o, 0.95_wp, 0.03_wp, 1.0_wp, &
                                  M_TC, 0.3_wp, 3.5_wp, 100.0_wp, 200.0_wp])
   end function make_model

   function stress_ratio(sig) result(eta)
      real(wp), intent(in) :: sig(6)
      real(wp) :: eta, p, q, lode
      call calc_sig_inv(sig, p, q, lode)
      eta = q / (-p)
   end function stress_ratio

   subroutine test_initial_image(error)
      type(error_type), allocatable, intent(out) :: error
      type(norsand_model_t) :: model
      real(wp) :: state(NS)

      model = make_model(0.65_wp)
      call model%initial_state(state)
      call model%pre_step(state, ISO)
      call check(error, state(I_PI), -100.0_wp * exp(-1.0_wp), thr=1.0e-10_wp, more="isotropic: p_i = p/e")
      if (allocated(error)) return

      call model%initial_state(state)
      call model%pre_step(state, K0_STRESS)
      call check(error, model%yield_fn(K0_STRESS, state), 0.0_wp, thr=1.0e-9_wp, more="K0: F = 0")
      if (allocated(error)) return

      ! A STATEV of zeros starts the same way
      state = 0.0_wp
      call model%pre_step(state, K0_STRESS)
      call check(error, model%yield_fn(K0_STRESS, state), 0.0_wp, thr=1.0e-9_wp, more="zeros: F = 0")
   end subroutine test_initial_image

   subroutine test_fd_flow(error)
      type(error_type), allocatable, intent(out) :: error
      type(norsand_model_t) :: model
      real(wp) :: state(NS), n(6), n_fd(6), e_o(2)
      integer  :: k

      e_o = [0.65_wp, 0.85_wp]
      do k = 1, 2
         model = make_model(e_o(k))
         call model%initial_state(state)
         call model%pre_step(state, ISO)      ! p_i set away from the stress tested
         n    = model%flow_rule(GENERAL, state)
         n_fd = fd_flow_rule(model, GENERAL, state, 1.0e-3_wp)
         call check(error, maxval(abs(n - n_fd)) < 1.0e-7_wp, .true., more="dF/dsig differs from finite differences")
         if (allocated(error)) return
      end do
   end subroutine test_fd_flow

   subroutine test_fd_hardening(error)
      type(error_type), allocatable, intent(out) :: error
      type(norsand_model_t) :: model
      real(wp) :: state(NS), m(6), H, H_fd, e_o(2)
      integer  :: k

      e_o = [0.65_wp, 0.85_wp]
      do k = 1, 2
         model = make_model(e_o(k))
         call model%initial_state(state)
         call model%pre_step(state, ISO)
         call model%pre_step(state, GENERAL)
         m    = model%plastic_potential(GENERAL, state)
         H    = model%hardening_modulus(GENERAL, state, m)
         H_fd = fd_hardening_modulus(model, GENERAL, state, m, 1.0e-7_wp)
         call check(error, abs(H - H_fd) < 1.0e-5_wp * abs(H), .true., more="H differs from finite differences")
         if (allocated(error)) return
      end do
   end subroutine test_fd_hardening

   subroutine test_moduli(error)
      type(error_type), allocatable, intent(out) :: error
      type(norsand_model_t) :: model
      real(wp) :: state(NS)

      model = make_model(0.65_wp)
      call model%initial_state(state)
      call model%pre_step(state, 4.0_wp * ISO)
      call check(error, state(I_G), 40000.0_wp, thr=1.0e-6_wp, more="four times the pressure, exponent 1/2: twice G")
   end subroutine test_moduli

   subroutine shear(model, sig, state, path, strain, n_inc, method)
      type(norsand_model_t), intent(in)    :: model
      real(wp),              intent(inout) :: sig(6), state(NS)
      real(wp),              intent(in)    :: path(6), strain
      integer,               intent(in)    :: n_inc
      character(len=*),      intent(in)    :: method
      integer :: k
      do k = 1, n_inc
         call integrate_stress(model, sig, state, path * strain / real(n_inc, wp), method, &
                               integrator_params_t(ftol=1.0e-8_wp, stol=1.0e-5_wp))
      end do
   end subroutine shear

   subroutine test_critical_comp(error)
      type(error_type), allocatable, intent(out) :: error
      type(norsand_model_t) :: model
      real(wp) :: state(NS), sig(6), e_o(2)
      character(len=160) :: msg
      integer  :: k

      e_o = [0.78_wp, 0.82_wp]
      do k = 1, 2
         model = make_model(e_o(k))
         call model%initial_state(state)
         sig = ISO
         call shear(model, sig, state, COMPRESSION, 1.0_wp, 4000, INTEGRATION_EULER)
         write(msg, '("e_o = ", f5.2, ": q/|p| = ", f8.5, ", psi_i = ", es10.2)') e_o(k), stress_ratio(sig), state(I_PSI)
         call check(error, abs(stress_ratio(sig) - M_TC) < 0.01_wp .and. abs(state(I_PSI)) < 0.002_wp, .true., &
                    more=trim(msg))
         if (allocated(error)) return
      end do
   end subroutine test_critical_comp

   subroutine test_critical_ext(error)
      type(error_type), allocatable, intent(out) :: error
      type(norsand_model_t) :: model
      real(wp) :: state(NS), sig(6)
      character(len=160) :: msg

      model = make_model(0.78_wp)
      call model%initial_state(state)
      sig = ISO
      call shear(model, sig, state, -COMPRESSION, 1.0_wp, 4000, INTEGRATION_EULER)
      write(msg, '("q/|p| = ", f8.5, ", expected ", f8.5)') stress_ratio(sig), M_TE
      call check(error, abs(stress_ratio(sig) - M_TE) < 0.01_wp, .true., more=trim(msg))
   end subroutine test_critical_ext

   subroutine test_integrators(error)
      !! Difference from a fine Euler path must fall with the increment: at first order,
      !! by about 4 for 4 times the increments.
      type(error_type), allocatable, intent(out) :: error
      type(norsand_model_t) :: model
      real(wp) :: state(NS), sig(6), sig_ref(6), err(2)
      character(len=16)  :: method(2)
      character(len=160) :: msg
      integer  :: i, k

      method = [character(len=16) :: INTEGRATION_CUTTING_PLANE, INTEGRATION_IMPLICIT]
      model  = make_model(0.70_wp)
      call model%initial_state(state)
      sig_ref = ISO
      call shear(model, sig_ref, state, MIXED, 0.02_wp, 4000, INTEGRATION_EULER)
      call check(error, maxval(abs(state(I_EPS_P:))) > 1.0e-3_wp, .true., more="path is not plastic")
      if (allocated(error)) return

      do i = 1, 2
         do k = 1, 2
            call model%initial_state(state)
            sig = ISO
            call shear(model, sig, state, MIXED, 0.02_wp, 100 * 4**(k - 1), trim(method(i)))
            err(k) = norm2(sig - sig_ref) / norm2(sig_ref)
         end do
         write(msg, '(a, ": relative differences ", 2es10.2)') trim(method(i)), err
         call check(error, err(2) < 0.01_wp .and. err(2) < 0.4_wp * err(1), .true., more=trim(msg))
         if (allocated(error)) return
      end do
   end subroutine test_integrators

end module mod_test_norsand_suite
