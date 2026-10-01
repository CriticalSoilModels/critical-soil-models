! Bingham viscoplastic fluid (from Anura3D), cleaned up 2026-09-30.
!
! Below yield (sqrt(J2) <= tau_y on the start-of-increment stress) the material
! is linear elastic. Above it the stress is replaced by a Newtonian fluid stress
! built from the strain rate, with a liquid bulk modulus and a cavitation cap.
! Equations, defects and the planned port: notes/theory_manual.typ, Bingham
! chapter. The pre-cleanup code is kept in legacy/bingham/umat_bingham_legacy.f90.
!
! Behaviour is unchanged by the cleanup (test/test_bingham_suite.f90), except
! that plane stress (ntens = 3), which read an uninitialised variable, now stops.
! Known defects kept until the port: DDSDDE is not set in the fluid regime, and
! dtime = 0 divides by zero.
!
! PROPS: 1 E [kPa], 2 nu [-], 3 tau_y [kPa], 4 mu [kPa s], 5 K_l [kPa], 6 p_cav [kPa]
! No state variables. Compression negative. Every shear component is treated
! identically, so the result does not depend on the 13/23 Voigt slot order.

module mod_bingham
   use mod_csm_kinds,         only: wp
   use mod_stress_invariants, only: calc_p_inv, calc_J2_inv
   use mod_strain_invariants, only: calc_eps_vol_inv, calc_dev_strain
   use mod_voigt_utils,       only: calc_dev_stress
   use mod_elastic_utils,     only: calc_stiffness_GK, calc_K_from_G_nu, calc_G_from_E_nu
   use mod_voigt_conventions, only: inflate, deflate, deflate_stiffness, &
                                    PROBLEM_3D, PROBLEM_PLANE_STRAIN
   implicit none
   private

   public :: esm_bingham, umat_bingham

contains

   ! ---------------------------------------------------------------------------
   ! Anura3D external-soil-model interface: unpacks Anura3D's additional
   ! variables and calls the UMAT-style routine below.
   ! ---------------------------------------------------------------------------
   subroutine esm_bingham(npt, noel, idset, stress, eunloading, plasticmultiplier, &
                          dstran, nstatev, statev, naddvar, additionalvar, cmname,  &
                          nprops, props, numberofphases, ntens)
      integer,           intent(in)    :: npt, noel, idset, nstatev, naddvar, nprops, numberofphases, ntens
      real(wp),          intent(inout) :: stress(ntens), dstran(ntens), statev(nstatev)
      real(wp),          intent(inout) :: additionalvar(naddvar), props(nprops)
      real(wp),          intent(out)   :: eunloading, plasticmultiplier
      character(len=80), intent(in)    :: cmname

      ! Standard UMAT arguments Bingham does not use
      real(wp) :: ddsdde(ntens,ntens), ddsddt(ntens), drplde(ntens), stran(ntens)
      real(wp) :: time(2), predef(1), dpred(1), coords(3), drot(3,3), dfgrd0(3,3), dfgrd1(3,3)
      real(wp) :: sse, spd, scd, rpl, drpldt, pnewdt, dtime, temp, dtemp, celent
      integer  :: ndi, nshr, layer, kspt, kstep, kinc

      eunloading        = 0.0_wp
      plasticmultiplier = 0.0_wp

      ! Anura3D additional variables used here: total times and the time increment.
      ! (1-6: porosity, pore pressures, saturation; 10-11: load step and time step.)
      time(1) = additionalvar(7)   ! total real time
      time(2) = additionalvar(8)   ! overall total time
      dtime   = additionalvar(9)   ! time increment

      ddsdde = 0.0_wp; ddsddt = 0.0_wp; drplde = 0.0_wp; stran = 0.0_wp
      predef = 0.0_wp; dpred = 0.0_wp; coords = 0.0_wp; drot = 0.0_wp
      dfgrd0 = 0.0_wp; dfgrd1 = 0.0_wp
      sse = 0.0_wp; spd = 0.0_wp; scd = 0.0_wp; rpl = 0.0_wp; drpldt = 0.0_wp
      pnewdt = 1.0_wp; temp = 0.0_wp; dtemp = 0.0_wp; celent = 0.0_wp
      ndi = 3; nshr = ntens - 3; layer = 0; kspt = 0; kstep = 0; kinc = 0

      call umat_bingham(stress, statev, ddsdde, sse, spd, scd, rpl, ddsddt, drplde, drpldt,   &
                        stran, dstran, time, dtime, temp, dtemp, predef, dpred, cmname,       &
                        ndi, nshr, ntens, nstatev, props, nprops, coords, drot, pnewdt,      &
                        celent, dfgrd0, dfgrd1, noel, npt, layer, kspt, kstep, kinc)

      ! Required by Anura3D to set the maximum time step
      eunloading = props(5)
   end subroutine esm_bingham

   ! ---------------------------------------------------------------------------
   ! UMAT-style stress update
   ! ---------------------------------------------------------------------------
   subroutine umat_bingham(stress, statev, ddsdde, sse, spd, scd, rpl, ddsddt, drplde, drpldt, &
                           stran, dstran, time, dtime, temp, dtemp, predef, dpred, cmname,    &
                           ndi, nshr, ntens, nstatev, props, nprops, coords, drot, pnewdt,   &
                           celent, dfgrd0, dfgrd1, noel, npt, layer, kspt, kstep, kinc)
      character(len=80) :: cmname
      integer  :: ntens, nstatev, nprops, ndi, nshr, noel, npt, layer, kspt, kstep, kinc
      real(wp) :: sse, spd, scd, rpl, drpldt, dtime, temp, dtemp, pnewdt, celent
      real(wp) :: stress(ntens), statev(nstatev), ddsdde(ntens,ntens), ddsddt(ntens), drplde(ntens)
      real(wp) :: stran(ntens), dstran(ntens), time(2), predef(1), dpred(1), props(nprops)
      real(wp) :: coords(3), drot(3,3), dfgrd0(3,3), dfgrd1(3,3)

      real(wp) :: young, nu, tau_y, viscosity, k_liquid, p_cav
      real(wp) :: sig6(6), deps6(6), rate6(6), dev_rate6(6), stiff_e(6,6)
      real(wp) :: p, J2, G, K, p_liquid
      integer  :: ptype

      young     = props(1)
      nu        = props(2)
      tau_y     = props(3)
      viscosity = props(4)
      k_liquid  = props(5)
      p_cav     = props(6)

      select case (ntens)
      case (6)
         ptype = PROBLEM_3D
      case (4)
         ptype = PROBLEM_PLANE_STRAIN   ! also axisymmetric: same components
      case default
         error stop "umat_bingham: only ntens = 6 (3D) and 4 (plane strain / axisymmetric) are supported"
      end select

      sig6  = inflate(stress, ptype)
      deps6 = inflate(dstran, ptype)

      p  = calc_p_inv(sig6)
      J2 = calc_J2_inv(calc_dev_stress(sig6, p))

      if (sqrt(J2) <= tau_y) then
         ! ---------------------------------------------------------------------
         ! Solid: linear elastic
         ! ---------------------------------------------------------------------
         G       = calc_G_from_E_nu(young, nu)
         K       = calc_K_from_G_nu(G, nu)
         stiff_e = calc_stiffness_GK(G, K)

         stress = deflate(sig6 + matmul(stiff_e, deps6), ptype)
         ddsdde = deflate_stiffness(stiff_e, ptype)
         return
      end if

      ! -------------------------------------------------------------------------
      ! Fluid: liquid pressure from the volumetric strain increment, deviatoric
      ! stress from the strain rate. Cavitation caps the liquid pressure.
      ! -------------------------------------------------------------------------
      if (p >= p_cav) then
         stress = deflate([p_cav, p_cav, p_cav, 0.0_wp, 0.0_wp, 0.0_wp], ptype)
         return
      end if

      p_liquid = p + k_liquid * calc_eps_vol_inv(deps6)
      if (p_liquid > p_cav) then
         stress = deflate([p_cav, p_cav, p_cav, 0.0_wp, 0.0_wp, 0.0_wp], ptype)
         return
      end if

      rate6     = deps6 / dtime
      dev_rate6 = calc_dev_strain(rate6, calc_eps_vol_inv(rate6))

      ! Normal: p_l + 2 mu edot_ii.  Shear: mu gammadot_ij (engineering shear rate).
      sig6(1:3) = p_liquid + 2.0_wp * viscosity * dev_rate6(1:3)
      sig6(4:6) = viscosity * dev_rate6(4:6)
      stress    = deflate(sig6, ptype)
   end subroutine umat_bingham

end module mod_bingham
