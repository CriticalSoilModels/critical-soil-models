! Bingham model behaviour, pinned before the cleanup of umat_bingham.f90 and
! re-run after it. Expected values come from the equations in
! notes/theory_manual.typ (Bingham chapter, "Legacy model as implemented"),
! computed independently here.

module mod_test_bingham_suite
   use mod_csm_kinds, only: wp
   use mod_bingham,   only: bingham_umat => umat_bingham
   use testdrive,     only: new_unittest, unittest_type, error_type, check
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
         new_unittest("solid 3D: linear elastic step and DDSDDE", test_solid_3d), &
         new_unittest("solid 2D (ntens = 4)",                     test_solid_2d), &
         new_unittest("fluid 3D: Newtonian stress from strain rate", test_fluid_3d), &
         new_unittest("fluid 2D (ntens = 4)",                     test_fluid_2d), &
         new_unittest("fluid: cavitation cap",                    test_cavitation) &
      ]
   end subroutine collect_bingham_suite

   ! ---------------------------------------------------------------------------
   ! Helpers
   ! ---------------------------------------------------------------------------

   subroutine call_umat(stress, dstran, ddsdde)
      !! Call the Bingham UMAT with dummy values for the arguments it ignores.
      real(wp), intent(inout) :: stress(:), dstran(:), ddsdde(:,:)

      real(wp) :: statev(1), props(6), sse, spd, scd, rpl, drpldt, temp, dtemp, pnewdt, celent
      real(wp), allocatable :: ddsddt(:), drplde(:), stran(:)
      real(wp) :: time(2), predef(1), dpred(1), coords(3), drot(3,3), dfgrd0(3,3), dfgrd1(3,3)
      character(len=80) :: cmname
      integer :: ntens

      ntens = size(stress)
      allocate(ddsddt(ntens), drplde(ntens), stran(ntens))
      statev = 0.0_wp; props = MAT_PROPS; sse = 0.0_wp; spd = 0.0_wp; scd = 0.0_wp; rpl = 0.0_wp
      drpldt = 0.0_wp; temp = 0.0_wp; dtemp = 0.0_wp; pnewdt = 1.0_wp; celent = 1.0_wp
      ddsddt = 0.0_wp; drplde = 0.0_wp; stran = 0.0_wp; time = 0.0_wp; predef = 0.0_wp
      dpred = 0.0_wp; coords = 0.0_wp; drot = 0.0_wp; dfgrd0 = 0.0_wp; dfgrd1 = 0.0_wp
      cmname = "BINGHAM"

      call bingham_umat(stress, statev, ddsdde, sse, spd, scd, rpl, ddsddt, drplde, drpldt, &
                        stran, dstran, time, DTIME, temp, dtemp, predef, dpred, cmname,    &
                        3, ntens - 3, ntens, 1, props, 6, coords, drot, pnewdt, celent,  &
                        dfgrd0, dfgrd1, 1, 1, 1, 1, 1, 1)
   end subroutine call_umat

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

   pure function fluid_stress(sig0, deps, n) result(sig)
      !! p_l = p0 + K_l*deps_v;  sig_ii = p_l + 2 mu edot_ii;  sig_ij = mu gammadot_ij
      real(wp), intent(in) :: sig0(:), deps(:)
      integer,  intent(in) :: n
      real(wp) :: sig(n), rate(n), p_l, rate_v
      p_l    = sum(sig0(1:3)) / 3.0_wp + K_LIQ * sum(deps(1:3))
      rate   = deps / DTIME
      rate_v = sum(rate(1:3))
      sig(1:3) = p_l + 2.0_wp * MU * (rate(1:3) - rate_v / 3.0_wp)
      sig(4:n) = MU * rate(4:n)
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

   subroutine test_solid_3d(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: stress(6), dstran(6), ddsdde(6,6), d(6,6)
      stress = SIG_SOLID;  dstran = DEPS;  ddsdde = 0.0_wp;  d = elastic_d()
      call call_umat(stress, dstran, ddsdde)
      call check_close(error, stress, SIG_SOLID + matmul(d, DEPS), "solid 3D stress")
      if (allocated(error)) return
      call check_close(error, reshape(ddsdde, [36]), reshape(d, [36]), "solid 3D DDSDDE")
   end subroutine test_solid_3d

   subroutine test_solid_2d(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: stress(4), dstran(4), ddsdde(4,4), d(6,6)
      stress = SIG_SOLID(1:4);  dstran = DEPS(1:4);  ddsdde = 0.0_wp;  d = elastic_d()
      call call_umat(stress, dstran, ddsdde)
      call check_close(error, stress, SIG_SOLID(1:4) + matmul(d(1:4,1:4), DEPS(1:4)), "solid 2D stress")
      if (allocated(error)) return
      call check_close(error, reshape(ddsdde, [16]), reshape(d(1:4,1:4), [16]), "solid 2D DDSDDE")
   end subroutine test_solid_2d

   subroutine test_fluid_3d(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: stress(6), dstran(6), ddsdde(6,6)
      stress = SIG_FLUID;  dstran = DEPS;  ddsdde = 0.0_wp
      call call_umat(stress, dstran, ddsdde)
      call check_close(error, stress, fluid_stress(SIG_FLUID, DEPS, 6), "fluid 3D stress")
   end subroutine test_fluid_3d

   subroutine test_fluid_2d(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: stress(4), dstran(4), ddsdde(4,4)
      stress = SIG_FLUID(1:4);  dstran = DEPS(1:4);  ddsdde = 0.0_wp
      call call_umat(stress, dstran, ddsdde)
      call check_close(error, stress, fluid_stress(SIG_FLUID(1:4), DEPS(1:4), 4), "fluid 2D stress")
   end subroutine test_fluid_2d

   subroutine test_cavitation(error)
      !! p0 = -10 kPa plus an expansion K_l*deps_v = +20 kPa passes p_cav = 0:
      !! the stress becomes hydrostatic p_cav with zero shear.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: stress(6), dstran(6), ddsdde(6,6)
      stress = [-10.0_wp, -10.0_wp, -10.0_wp, 50.0_wp, 0.0_wp, 0.0_wp]
      dstran = [1.0e-5_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      ddsdde = 0.0_wp
      call call_umat(stress, dstran, ddsdde)
      call check(error, all(stress(1:3) == P_CAV) .and. all(stress(4:6) == 0.0_wp), .true., &
                 more="cavitation: stress should be hydrostatic p_cav")
   end subroutine test_cavitation

end module mod_test_bingham_suite
