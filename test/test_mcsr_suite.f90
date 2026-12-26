! Mohr-Coulomb with strain-rate effects. Checks that do not repeat the model's formulas:
! finite differences for the flow rule and H, the strength on a triaxial path, limits of the
! rate dependence, agreement between integrators, and the UMAT from a STATEV of zeros.

module mod_test_mcsr_suite
   use mod_csm_kinds,         only: wp
   use mod_mcsr_model,        only: mcsr_model_t, mcsr_from_props
   use mod_mcsr_functions,    only: MCSR_NSTATEV
   use mod_norsand_functions, only: NORSAND_NSTATEV
   use mod_norsand_model,     only: norsand_model_t, norsand_from_props
   use mod_integrate_stress,  only: integrate_stress, integrator_params_t, INTEGRATION_EULER, &
                                    INTEGRATION_CUTTING_PLANE, INTEGRATION_IMPLICIT
   use mod_stress_invariants, only: calc_sig_inv
   use mod_fd_checks,         only: fd_flow_rule, fd_hardening_modulus
   use testdrive,             only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_mcsr_suite

   integer, parameter :: NS = MCSR_NSTATEV
   integer, parameter :: I_G = 1, I_K = 2, I_EPS_EQ = 5   !! Places in the state array

   real(wp), parameter :: G_0 = 10000.0_wp, NU = 0.3_wp, M_TC = 1.2_wp
   real(wp), parameter :: ALPHA_G = 0.05_wp
   real(wp), parameter :: ISO(6)         = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: GENERAL(6)     = [-150.0_wp, -80.0_wp, -100.0_wp, 20.0_wp, 10.0_wp, -15.0_wp]
   real(wp), parameter :: COMPRESSION(6) = [-1.0_wp, 0.5_wp, 0.5_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: MIXED(6)       = [-1.0_wp, 0.3_wp, 0.5_wp, 0.4_wp, 0.2_wp, -0.1_wp]

contains

   subroutine collect_mcsr_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("flow rule = finite differences",                test_fd_flow),       &
         new_unittest("H = finite differences, also from zero strain", test_fd_hardening),  &
         new_unittest("strength in triaxial compression is M_tc",      test_strength),      &
         new_unittest("slow loading and dt = 0 leave G and K alone",   test_slow),          &
         new_unittest("G follows the power law in the rate",           test_fast),          &
         new_unittest("three integrators converge to one answer",      test_integrators),   &
         new_unittest("UMAT from zeros matches the model (MCSR)",      test_umat_mcsr),     &
         new_unittest("UMAT from zeros matches the model (NorSand)",   test_umat_norsand)   &
      ]
   end subroutine collect_mcsr_suite

   function make_props(D_min) result(props)
      real(wp), intent(in) :: D_min
      real(wp) :: props(18)
      props = [G_0, NU, M_TC, 0.2_wp, D_min, 20.0_wp, ALPHA_G, 0.1_wp, 0.05_wp, 1.0_wp, 2.65_wp, 1.0e-3_wp, &
               0.0_wp, 5.0_wp, 1.0_wp, 1.0e-8_wp, 0.0_wp, 0.0_wp]
   end function make_props

   subroutine test_fd_flow(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcsr_model_t) :: model
      real(wp) :: state(NS), n(6), n_fd(6)

      model = mcsr_from_props(make_props(-0.4_wp))
      call model%initial_state(state)
      call model%update_hardening(state, 0.02_wp * MIXED)
      n    = model%flow_rule(GENERAL, state)
      n_fd = fd_flow_rule(model, GENERAL, state, 1.0e-3_wp)
      call check(error, maxval(abs(n - n_fd)) < 1.0e-7_wp, .true., more="dF/dsig differs from finite differences")
   end subroutine test_fd_flow

   subroutine test_fd_hardening(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcsr_model_t) :: model
      real(wp) :: state(NS), m(6), H, H_fd, start(2)
      integer  :: k

      start = [0.0_wp, 0.1_wp]      ! before and after the dilatancy peak
      model = mcsr_from_props(make_props(-0.4_wp))
      do k = 1, 2
         call model%initial_state(state)
         call model%update_hardening(state, start(k) * MIXED)
         m    = model%plastic_potential(GENERAL, state)
         H    = model%hardening_modulus(GENERAL, state, m)
         H_fd = fd_hardening_modulus(model, GENERAL, state, m, 1.0e-6_wp)
         call check(error, abs(H) > 1.0_wp .and. abs(H - H_fd) < 1.0e-5_wp * abs(H), .true., &
                    more="H differs from finite differences")
         if (allocated(error)) return
      end do
   end subroutine test_fd_hardening

   subroutine shear(model, sig, state, path, strain, n_inc, method)
      type(mcsr_model_t), intent(in)    :: model
      real(wp),           intent(inout) :: sig(6), state(NS)
      real(wp),           intent(in)    :: path(6), strain
      integer,            intent(in)    :: n_inc
      character(len=*),   intent(in)    :: method
      real(wp) :: deps(6)
      integer  :: k
      deps = path * strain / real(n_inc, wp)
      do k = 1, n_inc
         call model%update_rate(state, sig, deps, 0.0_wp)
         call integrate_stress(model, sig, state, deps, method, integrator_params_t(ftol=1.0e-8_wp, stol=1.0e-5_wp))
      end do
   end subroutine shear

   subroutine test_strength(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcsr_model_t) :: model
      real(wp) :: state(NS), sig(6), p, q, lode

      model = mcsr_from_props(make_props(0.0_wp))   ! no dilatancy: plain friction
      call model%initial_state(state)
      sig = ISO
      call shear(model, sig, state, COMPRESSION, 0.02_wp, 100, INTEGRATION_EULER)
      call calc_sig_inv(sig, p, q, lode)
      call check(error, q / (-p), M_TC, thr=1.0e-6_wp, more="q/|p| at yield")
      if (allocated(error)) return
      call check(error, p, -100.0_wp, thr=1.0e-6_wp, more="constant volume, no dilatancy: p constant")
   end subroutine test_strength

   subroutine test_slow(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcsr_model_t) :: model
      real(wp) :: state(NS), dt(2)
      integer  :: k

      model = mcsr_from_props(make_props(-0.4_wp))
      dt = [0.0_wp, 1.0e6_wp]
      do k = 1, 2
         state = 0.0_wp
         call model%update_rate(state, ISO, 1.0e-4_wp * COMPRESSION, dt(k))
         call check(error, state(I_G), G_0, thr=1.0e-9_wp, more="G")
         if (allocated(error)) return
         call check(error, state(I_K), 2.0_wp * G_0 * (1.0_wp + NU) / (3.0_wp * (1.0_wp - 2.0_wp * NU)), &
                    thr=1.0e-8_wp, more="K")
         if (allocated(error)) return
      end do
   end subroutine test_slow

   subroutine test_fast(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcsr_model_t) :: model
      real(wp) :: state(NS), G_1

      model = mcsr_from_props(make_props(-0.4_wp))
      call model%initial_state(state)
      call model%update_rate(state, ISO, 1.0e-3_wp * COMPRESSION, 1.0e-3_wp)
      G_1 = state(I_G)
      call model%update_rate(state, ISO, 1.0e-3_wp * COMPRESSION, 1.0e-4_wp)
      call check(error, G_1 > G_0, .true., more="fast loading is stiffer")
      if (allocated(error)) return
      call check(error, state(I_G) / G_1, 10.0_wp**ALPHA_G, thr=1.0e-10_wp, more="ten times the rate")
   end subroutine test_fast

   subroutine test_integrators(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcsr_model_t) :: model
      real(wp) :: state(NS), sig(6), sig_ref(6), err(2)
      character(len=16)  :: method(2)
      character(len=160) :: msg
      integer  :: i, k

      method = [character(len=16) :: INTEGRATION_CUTTING_PLANE, INTEGRATION_IMPLICIT]
      model  = mcsr_from_props(make_props(-0.4_wp))
      call model%initial_state(state)
      sig_ref = ISO
      call shear(model, sig_ref, state, MIXED, 0.03_wp, 4000, INTEGRATION_EULER)
      call check(error, state(I_EPS_EQ) > 1.0e-3_wp, .true., more="path is not plastic")
      if (allocated(error)) return

      do i = 1, 2
         do k = 1, 2
            call model%initial_state(state)
            sig = ISO
            call shear(model, sig, state, MIXED, 0.03_wp, 100 * 4**(k - 1), trim(method(i)))
            err(k) = norm2(sig - sig_ref) / norm2(sig_ref)
         end do
         write(msg, '(a, ": relative differences ", 2es10.2)') trim(method(i)), err
         call check(error, err(2) < 0.01_wp .and. err(2) < 0.4_wp * err(1), .true., more=trim(msg))
         if (allocated(error)) return
      end do
   end subroutine test_integrators

   ! ---------------------------------------------------------------------------
   ! Through the UMAT entry point, starting from zeros
   ! ---------------------------------------------------------------------------

   subroutine call_umat(name, props, deps, dt, stress, statev)
      character(len=*), intent(in)    :: name
      real(wp),         intent(in)    :: props(:), deps(6), dt
      real(wp),         intent(inout) :: stress(6), statev(:)

      interface
         subroutine UMAT(STRESS, STATEV, DDSDDE,          &
            SSE, SPD, SCD,                   &
            RPL, DDSDDT, DRPLDE, DRPLDT,    &
            STRAN, DSTRAN,                   &
            TIME, DTIME, TEMP, DTEMP,        &
            PREDEF, DPRED, CMNAME,           &
            NDI, NSHR, NTENS, NSTATEV,       &
            PROPS, NPROPS,                   &
            COORDS, DROT, PNEWDT, CELENT,    &
            DFGRD0, DFGRD1,                  &
            NOEL, NPT, LAYER, KSPT, KSTEP, KINC)
            import :: wp
            implicit none
            character(80) :: CMNAME
            integer :: NDI, NSHR, NTENS, NSTATEV, NPROPS
            integer :: NOEL, NPT, LAYER, KSPT, KSTEP, KINC
            real(wp) :: SSE, SPD, SCD, RPL, DRPLDT, DTIME, TEMP, DTEMP, PNEWDT, CELENT
            real(wp) :: STRESS(NTENS), STATEV(NSTATEV), DDSDDE(NTENS,NTENS)
            real(wp) :: DDSDDT(NTENS), DRPLDE(NTENS), STRAN(NTENS), DSTRAN(NTENS)
            real(wp) :: TIME(2), PREDEF(1), DPRED(1), COORDS(3)
            real(wp) :: DROT(3,3), DFGRD0(3,3), DFGRD1(3,3)
            real(wp) :: PROPS(NPROPS)
         end subroutine UMAT
      end interface
      character(len=80) :: cmname
      real(wp) :: ddsdde(6,6), a(6), b(6), c(6), z(10), dstran(6), time(2), pre(1), dpre(1)
      real(wp) :: coords(3), rot(3,3), f0(3,3), f1(3,3), props_c(size(props))

      cmname = name;  dstran = deps;  props_c = props
      ddsdde = 0.0_wp; a = 0.0_wp; b = 0.0_wp; c = 0.0_wp; z = 0.0_wp; time = 0.0_wp
      pre = 0.0_wp; dpre = 0.0_wp; coords = 0.0_wp; rot = 0.0_wp; f0 = 0.0_wp; f1 = 0.0_wp
      z(5) = dt
      call UMAT(stress, statev, ddsdde, z(1), z(2), z(3), z(4), a, b, z(9), c, dstran, time, z(5), &
                z(6), z(7), pre, dpre, cmname, 3, 3, 6, size(statev), props_c, size(props), coords, &
                rot, z(8), z(10), f0, f1, 1, 1, 1, 1, 1, 1)
   end subroutine call_umat

   subroutine test_umat_mcsr(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcsr_model_t) :: model
      real(wp) :: sig(6), state(NS), sig_u(6), statev(NS)
      real(wp), parameter :: DEPS(6) = 0.01_wp * MIXED, DT = 1.0e-3_wp

      model = mcsr_from_props(make_props(-0.4_wp))
      call model%initial_state(state)
      sig = GENERAL
      call model%update_rate(state, sig, DEPS, DT)
      call integrate_stress(model, sig, state, DEPS, INTEGRATION_EULER, model%iparams)

      sig_u = GENERAL;  statev = 0.0_wp
      call call_umat("MCSR", make_props(-0.4_wp), DEPS, DT, sig_u, statev)
      call check(error, state(I_EPS_EQ) > 0.0_wp .and. all(sig_u == sig) .and. all(statev == state), .true., &
                 more="UMAT and direct call differ, or the step is elastic")
   end subroutine test_umat_mcsr

   subroutine test_umat_norsand(error)
      type(error_type), allocatable, intent(out) :: error
      type(norsand_model_t) :: model
      real(wp) :: sig(6), state(NORSAND_NSTATEV), sig_u(6), statev(NORSAND_NSTATEV), props(13)
      real(wp), parameter :: DEPS(6) = 0.002_wp * MIXED

      props = [20000.0_wp, 100.0_wp, 0.5_wp, 0.2_wp, 0.70_wp, 0.95_wp, 0.03_wp, 1.0_wp, 1.25_wp, 0.3_wp, &
               3.5_wp, 100.0_wp, 200.0_wp]
      model = norsand_from_props(props)
      call model%initial_state(state)
      sig = GENERAL
      call integrate_stress(model, sig, state, DEPS, INTEGRATION_EULER, model%iparams)

      sig_u = GENERAL;  statev = 0.0_wp
      call call_umat("NORSAND", props, DEPS, 1.0_wp, sig_u, statev)
      call check(error, any(state(8:13) /= 0.0_wp) .and. all(sig_u == sig) .and. all(statev == state), .true., &
                 more="UMAT and direct call differ, or the step is elastic")
   end subroutine test_umat_norsand

end module mod_test_mcsr_suite
