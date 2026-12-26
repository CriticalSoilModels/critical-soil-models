! Bingham stress update (bingham_update on plain data). Expected values come
! from the equations in notes/theory_manual.typ (Bingham chapter), computed
! independently here. The same values pinned the legacy UMAT before its
! cleanup and removal (legacy/bingham/umat_bingham_legacy.f90).

module mod_test_bingham_suite
   use mod_csm_kinds,         only: wp
   use mod_bingham_types,     only: bingham_params_t
   use mod_bingham_functions, only: bingham_from_props, bingham_update, bingham_is_solid
   use testdrive,             only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_bingham_suite

   ! PROPS: E, nu, tau_y, mu, K_l, p_cav
   real(wp), parameter :: E_MOD  = 10000.0_wp   !! Young's modulus [kPa]
   real(wp), parameter :: NU     = 0.3_wp       !! Poisson's ratio [-]
   real(wp), parameter :: TAU_Y  = 20.0_wp      !! Yield stress in shear [kPa]
   real(wp), parameter :: MU     = 5.0_wp       !! Viscosity [kPa s]
   real(wp), parameter :: K_LIQ  = 2.0e6_wp     !! Liquid bulk modulus [kPa]
   real(wp), parameter :: P_CAV  = 0.0_wp       !! Cavitation pressure [kPa]
   real(wp), parameter :: MAT_PROPS(6) = [E_MOD, NU, TAU_Y, MU, K_LIQ, P_CAV]
   real(wp), parameter :: DTIME  = 0.01_wp      !! [s]
   real(wp), parameter :: TOL    = 1.0e-9_wp    !! Relative

   ! Solid start: hydrostatic, sqrt(J2) = 0 < tau_y. Fluid start: shear 50 > tau_y.
   real(wp), parameter :: SIG_SOLID(6) = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: SIG_FLUID(6) = [-100.0_wp, -100.0_wp, -100.0_wp, 50.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: DEPS(6)      = [-1.0e-4_wp, 2.0e-5_wp, 3.0e-5_wp, 4.0e-4_wp, -2.0e-4_wp, 1.0e-4_wp]

contains

   subroutine collect_bingham_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("solid: linear elastic step",                      test_solid),            &
         new_unittest("fluid: Newtonian stress from strain rate",        test_fluid),            &
         new_unittest("fluid: cavitation, start above p_cav",            test_cavitation_start), &
         new_unittest("fluid: cavitation, liquid pressure passes p_cav", test_cavitation_step),  &
         new_unittest("fluid: dt = 0 leaves the stress unchanged",       test_fluid_dt_zero),    &
         new_unittest("regime switch at sqrt(J2) = tau_y",               test_switch)            &
      ]
   end subroutine collect_bingham_suite

   ! ---------------------------------------------------------------------------
   ! Helpers
   ! ---------------------------------------------------------------------------

   pure function elastic_d() result(d)
      !! d1 = 2G(1-nu)/(1-2nu), d2 = 2G nu/(1-2nu), G = E/(2(1+nu))
      real(wp) :: d(6,6), g, d1, d2
      integer  :: i
      g  = E_MOD / (2.0_wp * (1.0_wp + NU))
      d1 = 2.0_wp * g * (1.0_wp - NU) / (1.0_wp - 2.0_wp * NU)
      d2 = 2.0_wp * g * NU / (1.0_wp - 2.0_wp * NU)
      d = 0.0_wp
      d(1:3,1:3) = d2
      do i = 1, 3
         d(i,i) = d1
         d(i+3,i+3) = g
      end do
   end function elastic_d

   pure function fluid_stress(sig0, deps, dt) result(sig)
      !! p_l = p0 + K_l*deps_v;  sig_ii = p_l + 2 mu edot_ii;  sig_ij = mu gammadot_ij
      real(wp), intent(in) :: sig0(6), deps(6), dt
      real(wp) :: sig(6), rate(6), p_l, rate_v
      p_l    = sum(sig0(1:3)) / 3.0_wp + K_LIQ * sum(deps(1:3))
      rate   = deps / dt
      rate_v = sum(rate(1:3))
      sig(1:3) = p_l + 2.0_wp * MU * (rate(1:3) - rate_v / 3.0_wp)
      sig(4:6) = MU * rate(4:6)
   end function fluid_stress

   subroutine check_close(error, actual, expected, label)
      type(error_type), allocatable, intent(out) :: error
      real(wp),         intent(in) :: actual(:), expected(:)
      character(len=*), intent(in) :: label
      character(len=200) :: msg
      real(wp) :: err
      err = maxval(abs(actual - expected)) / max(maxval(abs(expected)), 1.0_wp)
      write(msg, '(a, ": max rel. error ", es10.3)') label, err
      call check(error, err < TOL, .true., more=trim(msg))
   end subroutine check_close

   ! ---------------------------------------------------------------------------
   ! Tests
   ! ---------------------------------------------------------------------------

   subroutine test_solid(error)
      type(error_type), allocatable, intent(out) :: error
      type(bingham_params_t) :: params
      real(wp) :: sig(6)
      params = bingham_from_props(MAT_PROPS)
      sig    = SIG_SOLID
      call bingham_update(params, sig, DEPS, DTIME)
      call check_close(error, sig, SIG_SOLID + matmul(elastic_d(), DEPS), "solid")
   end subroutine test_solid

   subroutine test_fluid(error)
      type(error_type), allocatable, intent(out) :: error
      type(bingham_params_t) :: params
      real(wp) :: sig(6)
      params = bingham_from_props(MAT_PROPS)
      sig    = SIG_FLUID
      call bingham_update(params, sig, DEPS, DTIME)
      call check_close(error, sig, fluid_stress(SIG_FLUID, DEPS, DTIME), "fluid")
   end subroutine test_fluid

   subroutine test_cavitation_start(error)
      !! Start already at p = +5 kPa >= p_cav = 0 (and sheared past tau_y).
      type(error_type), allocatable, intent(out) :: error
      type(bingham_params_t) :: params
      real(wp) :: sig(6)
      params = bingham_from_props(MAT_PROPS)
      sig    = [5.0_wp, 5.0_wp, 5.0_wp, 50.0_wp, 0.0_wp, 0.0_wp]
      call bingham_update(params, sig, DEPS, DTIME)
      call check(error, all(sig == [P_CAV, P_CAV, P_CAV, 0.0_wp, 0.0_wp, 0.0_wp]), .true., &
                 more="cavitation (start): stress should be hydrostatic p_cav")
   end subroutine test_cavitation_start

   subroutine test_cavitation_step(error)
      !! p0 = -10 kPa plus an expansion K_l*deps_v = +20 kPa passes p_cav = 0.
      type(error_type), allocatable, intent(out) :: error
      type(bingham_params_t) :: params
      real(wp) :: sig(6)
      params = bingham_from_props(MAT_PROPS)
      sig    = [-10.0_wp, -10.0_wp, -10.0_wp, 50.0_wp, 0.0_wp, 0.0_wp]
      call bingham_update(params, sig, [1.0e-5_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], DTIME)
      call check(error, all(sig == [P_CAV, P_CAV, P_CAV, 0.0_wp, 0.0_wp, 0.0_wp]), .true., &
                 more="cavitation (step): stress should be hydrostatic p_cav")
   end subroutine test_cavitation_step

   subroutine test_fluid_dt_zero(error)
      !! dt = 0 in the fluid regime: no time elapsed, so the stress is returned
      !! unchanged (logged). In particular the shear stress is not wiped.
      type(error_type), allocatable, intent(out) :: error
      type(bingham_params_t) :: params
      real(wp) :: sig(6)
      params = bingham_from_props(MAT_PROPS)
      sig    = SIG_FLUID
      call bingham_update(params, sig, 0.0_wp * DEPS, 0.0_wp)
      call check(error, all(sig == SIG_FLUID), .true., more="fluid dt = 0: stress should be unchanged")
   end subroutine test_fluid_dt_zero

   subroutine test_switch(error)
      !! Pure shear tau_12: sqrt(J2) = |tau_12|. Exactly tau_y is solid; just above is fluid.
      type(error_type), allocatable, intent(out) :: error
      type(bingham_params_t) :: params
      params = bingham_from_props(MAT_PROPS)
      call check(error, bingham_is_solid(params, [-100.0_wp, -100.0_wp, -100.0_wp, TAU_Y, 0.0_wp, 0.0_wp]), &
                 .true., more="switch: sqrt(J2) = tau_y should be solid")
      if (allocated(error)) return
      call check(error, bingham_is_solid(params, [-100.0_wp, -100.0_wp, -100.0_wp, 1.001_wp*TAU_Y, 0.0_wp, 0.0_wp]), &
                 .false., more="switch: sqrt(J2) > tau_y should be fluid")
   end subroutine test_switch

end module mod_test_bingham_suite
