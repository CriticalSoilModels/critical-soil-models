! Status codes of the stress integrators: each kind of failure returns its code, and leaves stress and state
! exactly as they were. Limits of zero or one iteration and steep softening make the failures happen.

module mod_test_integrator_status_suite
   use critical_soil_models, only: wp, mcss_model_t, mcss_model, integrate_stress, euler_substep, cutting_plane, &
                                   implicit_return, integrator_params_t, INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE, &
                                   INTEGRATION_IMPLICIT, status_message, CSM_OK, CSM_MAX_SUBSTEPS, CSM_NO_RETURN, &
                                   CSM_SOFTENING_TOO_STEEP, CSM_NO_INTERSECTION, CSM_NOT_FINITE, CSM_NO_TANGENT
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_integrator_status_suite

   integer,  parameter :: N_STATE = 10
   real(wp), parameter :: SIG_START(6) = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]   !! [kPa]
   real(wp), parameter :: SHEAR(6)     = [0.0_wp, 0.0_wp, 0.0_wp, 0.02_wp, 0.0_wp, 0.0_wp]           !! well past yield

contains

   subroutine collect_integrator_status_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
         new_unittest("a good increment returns CSM_OK, same result as without status", test_ok), &
         new_unittest("each failure returns its code and restores stress and state", test_failures), &
         new_unittest("NaN strain is reported by every method", test_nan), &
         new_unittest("failed and good points together in do concurrent", test_mixed), &
         new_unittest("every code has its own message", test_messages)]
   end subroutine collect_integrator_status_suite

   function make_model(factor) result(model)
      real(wp), intent(in) :: factor   !! softening rate
      type(mcss_model_t) :: model

      model = mcss_model(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, phi_peak=30.0_wp, phi_res=20.0_wp, &
                         psi_peak=10.0_wp, psi_res=0.0_wp, factor=factor)
   end function make_model

   subroutine check_failure(error, model, method, iparams, deps, expected, name)
      !! The increment must fail with the expected code and change nothing.
      type(error_type), allocatable, intent(out) :: error
      type(mcss_model_t),        intent(in) :: model
      character(len=*),          intent(in) :: method, name
      type(integrator_params_t), intent(in) :: iparams
      real(wp),                  intent(in) :: deps(6)
      integer,                   intent(in) :: expected
      real(wp) :: sig(6), state(N_STATE), state_start(N_STATE)
      integer  :: status

      call model%initial_state(state)
      state_start = state
      sig = SIG_START
      call integrate_stress(model, sig, state, deps, method, iparams, status)
      call check(error, status, expected, more=name//": got '"//status_message(status)//"'")
      if (allocated(error)) return
      call check(error, all(sig == SIG_START) .and. all(state == state_start), .true., &
                 more=name//": stress and state must be put back")
   end subroutine check_failure

   subroutine test_ok(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=13), parameter :: METHODS(3) = [character(len=13) :: INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE, &
                                                    INTEGRATION_IMPLICIT]
      type(mcss_model_t) :: model
      real(wp) :: sig(6), sig_ref(6), state(N_STATE), state_ref(N_STATE)
      integer  :: i, status

      model = make_model(factor=10.0_wp)
      do i = 1, size(METHODS)
         sig_ref = SIG_START
         call model%initial_state(state_ref)
         call integrate_stress(model, sig_ref, state_ref, SHEAR, METHODS(i))
         sig = SIG_START
         call model%initial_state(state)
         status = -1
         call integrate_stress(model, sig, state, SHEAR, METHODS(i), status=status)
         call check(error, status, CSM_OK, more=trim(METHODS(i)))
         if (allocated(error)) return
         call check(error, all(sig == sig_ref) .and. all(state == state_ref) .and. state(10) > 0.0_wp, .true., &
                    more=trim(METHODS(i))//": status must not change the result, and the point must yield")
         if (allocated(error)) return
      end do
   end subroutine test_ok

   subroutine test_failures(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcss_model_t) :: model, steep
      real(wp) :: sig(6), state(N_STATE), state_start(N_STATE), stiff(6,6)
      integer  :: status

      model = make_model(factor=100.0_wp)
      steep = make_model(factor=1.0e4_wp)

      call check_failure(error, model, INTEGRATION_EULER, integrator_params_t(max_substeps=1), SHEAR, &
                         CSM_MAX_SUBSTEPS, "Euler, one substep")
      if (allocated(error)) return
      call check_failure(error, model, INTEGRATION_EULER, integrator_params_t(max_intersection_iters=0), SHEAR, &
                         CSM_NO_INTERSECTION, "Euler, no intersection iterations")
      if (allocated(error)) return
      call check_failure(error, model, INTEGRATION_EULER, integrator_params_t(max_drift_iters=0), SHEAR, &
                         CSM_NO_RETURN, "Euler, no drift correction")
      if (allocated(error)) return
      call check_failure(error, model, INTEGRATION_CUTTING_PLANE, integrator_params_t(max_return_iters=1), SHEAR, &
                         CSM_NO_RETURN, "cutting plane, one iteration")
      if (allocated(error)) return
      call check_failure(error, steep, INTEGRATION_CUTTING_PLANE, integrator_params_t(), SHEAR, &
                         CSM_SOFTENING_TOO_STEEP, "cutting plane, steep softening")
      if (allocated(error)) return
      call check_failure(error, model, INTEGRATION_IMPLICIT, integrator_params_t(max_return_iters=1), SHEAR, &
                         CSM_NO_RETURN, "implicit, one iteration")
      if (allocated(error)) return

      ! Called directly, with its tangent
      sig = SIG_START
      call model%initial_state(state)
      state_start = state
      call implicit_return(model, sig, state, SHEAR, integrator_params_t(max_return_iters=1), stiff, status)
      call check(error, status == CSM_NO_RETURN .and. all(stiff == 0.0_wp) .and. all(sig == SIG_START) .and. &
                        all(state == state_start), .true., more="implicit with tangent")
   end subroutine test_failures

   subroutine test_nan(error)
      !! NaN fails every comparison, so without an explicit check a step can look successful.
      type(error_type), allocatable, intent(out) :: error
      type(mcss_model_t) :: model
      real(wp) :: deps(6), sig(6), state(N_STATE)
      integer  :: status

      model = make_model(factor=100.0_wp)
      deps  = ieee_value(1.0_wp, ieee_quiet_nan)

      sig = SIG_START;  call model%initial_state(state)
      call integrate_stress(model, sig, state, deps, INTEGRATION_EULER, status=status)
      call check(error, status /= CSM_OK .and. all(sig == SIG_START), .true., more="Euler")
      if (allocated(error)) return
      call integrate_stress(model, sig, state, deps, INTEGRATION_CUTTING_PLANE, status=status)
      call check(error, status /= CSM_OK .and. all(sig == SIG_START), .true., more="cutting plane")
      if (allocated(error)) return
      call integrate_stress(model, sig, state, deps, INTEGRATION_IMPLICIT, status=status)
      call check(error, status /= CSM_OK .and. all(sig == SIG_START), .true., more="implicit")
   end subroutine test_nan

   subroutine test_mixed(error)
      !! Odd points get a tiny elastic strain, even points one that needs more substeps than allowed.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N = 40
      type(mcss_model_t) :: model
      type(integrator_params_t) :: iparams
      real(wp) :: sig(6, N), state(N_STATE, N), deps(6, N)
      integer  :: status(N), status_cp(N), i

      model   = make_model(factor=100.0_wp)
      iparams = integrator_params_t(max_substeps=1, max_return_iters=1)
      deps = 0.0_wp
      do i = 1, N
         sig(:, i) = SIG_START
         call model%initial_state(state(:, i))
         deps(4, i) = merge(1.0e-5_wp, 0.02_wp, modulo(i, 2) == 1)
      end do

      do concurrent (i = 1:N)
         call euler_substep(model, sig(:, i), state(:, i), deps(:, i), iparams, status(i))
         call cutting_plane(model, sig(:, i), state(:, i), deps(:, i), iparams, status=status_cp(i))
      end do

      call check(error, all(status(1:N:2) == CSM_OK) .and. all(status(2:N:2) == CSM_MAX_SUBSTEPS), .true., more="Euler")
      if (allocated(error)) return
      call check(error, all(status_cp(1:N:2) == CSM_OK) .and. all(status_cp(2:N:2) == CSM_NO_RETURN), .true., &
                 more="cutting plane")
      if (allocated(error)) return
      call check(error, all(sig(4, 2:N:2) == 0.0_wp) .and. all(sig(4, 1:N:2) > 0.0_wp), .true., &
                 more="only the good points may move")
   end subroutine test_mixed

   subroutine test_messages(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: i, j

      do i = CSM_OK, CSM_NO_TANGENT
         call check(error, status_message(i) /= "unknown status code", .true., more="a code has no message")
         if (allocated(error)) return
         do j = CSM_OK, i - 1
            call check(error, status_message(i) /= status_message(j), .true., more="two codes share a message")
            if (allocated(error)) return
         end do
      end do
      call check(error, status_message(99) == "unknown status code", .true., more="unknown code")
   end subroutine test_messages

end module mod_test_integrator_status_suite
