! UMAT wrapper tests: the solver-side interface (PROPS/STATEV unpacking, Voigt
! order, inflate/deflate) against the model driven directly.

module mod_test_umat_suite
   use mod_csm_kinds,        only: wp
   use mod_umat_mcss,        only: umat_mcss
   use mod_mcss_model,       only: mcss_model_t, mcss_from_props, mcss_load_state, mcss_save_state
   use mod_integrate_stress, only: integrate_stress, integrator_params_t, INTEGRATION_EULER
   use testdrive,            only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_umat_suite

   ! MCSS PROPS(1:13): G, nu, c_p, c_r, phi_p, phi_r, psi_p, psi_r [deg], factor,
   ! (unused), ftol, max_substeps (0 = default), dt_min
   real(wp), parameter :: MCSS_PROPS(13) = [10000.0_wp, 0.3_wp, 10.0_wp, 2.0_wp, 30.0_wp, 20.0_wp, &
                                            10.0_wp, 0.0_wp, 100.0_wp, 0.0_wp, 1.0e-8_wp, 0.0_wp, 1.0e-9_wp]
   real(wp), parameter :: DEG_TO_RAD = 4.0_wp * atan(1.0_wp) / 180.0_wp

contains

   subroutine collect_umat_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("MCSS UMAT 3D: Abaqus Voigt order, matches direct model", test_mcss_umat_abaqus_order) &
      ]
   end subroutine collect_umat_suite

   subroutine test_mcss_umat_abaqus_order(error)
      !! A plastic 3D step with distinct sigma_13 and sigma_23 and a gamma_13
      !! increment. The UMAT receives Abaqus order [11,22,33,12,13,23] and must
      !! give exactly what the model gives when driven directly with the same
      !! vectors. A 13<->23 swap at the boundary changes J3 (terms like
      !! sigma_22*sigma_13^2), hence the Lode angle and the plastic return, so it
      !! is detected here. (Isotropic elasticity alone cannot detect it.)
      type(error_type), allocatable, intent(out) :: error

      real(wp), parameter :: SIG0(6)  = [-150.0_wp, -80.0_wp, -100.0_wp, 20.0_wp, 10.0_wp, -15.0_wp]
      real(wp), parameter :: DEPS(6)  = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.01_wp, 0.0_wp]

      ! UMAT arguments
      character(len=80) :: cmname
      real(wp) :: stress(6), statev(10), ddsdde(6,6), sse, spd, scd, rpl, ddsddt(6), drplde(6), drpldt
      real(wp) :: stran(6), dstran(6), time(2), dtime, temp, dtemp, predef(1), dpred(1)
      real(wp) :: props(13), coords(3), drot(3,3), pnewdt, celent, dfgrd0(3,3), dfgrd1(3,3)
      integer  :: noel, npt, layer, kspt, kstep, kinc

      ! Direct reference
      type(mcss_model_t) :: model
      real(wp) :: sig_ref(6), statev_ref(10)
      character(len=200) :: msg

      statev = 0.0_wp
      statev(1:3) = [MCSS_PROPS(3), MCSS_PROPS(5) * DEG_TO_RAD, MCSS_PROPS(7) * DEG_TO_RAD]
      statev_ref  = statev

      ! --- through the UMAT wrapper
      cmname = "MCSS"
      stress = SIG0;  dstran = DEPS;  stran = 0.0_wp;  props = MCSS_PROPS
      ddsdde = 0.0_wp; sse = 0.0_wp; spd = 0.0_wp; scd = 0.0_wp; rpl = 0.0_wp
      ddsddt = 0.0_wp; drplde = 0.0_wp; drpldt = 0.0_wp; time = 0.0_wp; dtime = 1.0_wp
      temp = 0.0_wp; dtemp = 0.0_wp; predef = 0.0_wp; dpred = 0.0_wp; coords = 0.0_wp
      drot = 0.0_wp; pnewdt = 1.0_wp; celent = 1.0_wp; dfgrd0 = 0.0_wp; dfgrd1 = 0.0_wp
      noel = 1; npt = 1; layer = 1; kspt = 1; kstep = 1; kinc = 1

      call umat_mcss(stress, statev, ddsdde, sse, spd, scd, rpl, ddsddt, drplde, drpldt, &
                     stran, dstran, time, dtime, temp, dtemp, predef, dpred, cmname,      &
                     3, 3, 6, 10, props, 13, coords, drot, pnewdt, celent,               &
                     dfgrd0, dfgrd1, noel, npt, layer, kspt, kstep, kinc)

      ! --- the model driven directly with the same vectors
      model = mcss_from_props(MCSS_PROPS)
      call mcss_load_state(model, statev_ref)
      sig_ref = SIG0
      call integrate_stress(model, sig_ref, DEPS, INTEGRATION_EULER, &
                            integrator_params_t(ftol=model%yield_tol))
      call mcss_save_state(model, statev_ref)

      call check(error, model%state%eps_p_eq > 0.0_wp, .true., more="UMAT 3D: test step is not plastic")
      if (allocated(error)) return

      write(msg, '("UMAT 3D: max |stress - direct| = ", es10.3, ", max |statev - direct| = ", es10.3)') &
         maxval(abs(stress - sig_ref)), maxval(abs(statev - statev_ref))
      call check(error, all(stress == sig_ref) .and. all(statev == statev_ref), .true., more=trim(msg))
   end subroutine test_mcss_umat_abaqus_order

end module mod_test_umat_suite
