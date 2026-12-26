module mod_test_correlations_suite
   use critical_soil_models, only: wp, k0_jaky
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_correlations_suite

contains

   subroutine collect_correlations_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("K0 (Jaky) at 0, 30 and 90 degrees", test_k0_jaky)]
   end subroutine collect_correlations_suite

   subroutine test_k0_jaky(error)
      !! No friction: a fluid, K0 = 1. sin(30) = 1/2. The array call checks that it is elemental.
      type(error_type), allocatable, intent(out) :: error
      real(wp), parameter :: TOL = 1.0e-14_wp

      call check(error, all(abs(k0_jaky([0.0_wp, 30.0_wp, 90.0_wp]) - [1.0_wp, 0.5_wp, 0.0_wp]) < TOL), .true., &
                 more="K0 must be 1 - sin(phi), with phi in degrees")
   end subroutine test_k0_jaky

end module mod_test_correlations_suite
