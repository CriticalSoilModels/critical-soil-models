! C interface (src/capi/csm_capi_mcss.f90): each bind(C) routine gives the same result as
! the Fortran routine it wraps. Called from Fortran here; csm.jl calls the same symbols from C.

module mod_test_capi_suite
   use, intrinsic :: iso_c_binding, only: c_int
   use mod_csm_kinds,        only: wp
   use mod_mcss_functions,   only: mcss_yield_fn, mcss_flow_rule, mcss_plastic_potential, &
                                   mcss_hardening_modulus, mcss_elastic_stiffness, &
                                   mcss_set_params, mcss_params_from_props, &
                                   mcss_state_from_statev, mcss_initial_statev, &
                                   MCSS_NPROPS, MCSS_NSTATEV
   use mod_mcss_model,       only: mcss_model_t, mcss_from_props, mcss_load_state, mcss_save_state
   use mod_integrate_stress, only: integrate_stress, integrator_params_t, INTEGRATION_EULER
   use mod_csm_capi_mcss
   use testdrive,            only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_capi_suite

   real(wp), parameter :: SIG0(6) = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   ! Isochoric triaxial compression, large enough to yield and soften
   real(wp), parameter :: DEPS(6) = [-0.006_wp, 0.003_wp, 0.003_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: SIG_TEST(6) = [-150.0_wp, -80.0_wp, -95.0_wp, 10.0_wp, -5.0_wp, 3.0_wp]

contains

   subroutine collect_capi_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("sizes and initial STATEV",              test_sizes),     &
         new_unittest("pointwise routines match pure layer",   test_pointwise), &
         new_unittest("integrate matches integrate_stress",    test_integrate), &
         new_unittest("unknown method: status 1, no change",   test_bad_method) &
         ]
   end subroutine collect_capi_suite

   function test_props() result(props)
      real(wp) :: props(MCSS_NPROPS)
      props = mcss_set_params(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
                              phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, &
                              psi_res=0.0_wp, factor=100.0_wp)
   end function test_props

   subroutine test_sizes(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: statev(MCSS_NSTATEV)

      call check(error, csm_mcss_nprops() == MCSS_NPROPS)
      if (allocated(error)) return
      call check(error, csm_mcss_nstatev() == MCSS_NSTATEV)
      if (allocated(error)) return
      call csm_mcss_initial_statev(10.0_wp, 30.0_wp, 10.0_wp, statev)
      call check(error, all(statev == mcss_initial_statev(10.0_wp, 30.0_wp, 10.0_wp)))
   end subroutine test_sizes

   subroutine test_pointwise(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: props(MCSS_NPROPS), statev(MCSS_NSTATEV), v(6), m(6), stiff(6,6)

      props  = test_props()
      statev = mcss_initial_statev(10.0_wp, 30.0_wp, 10.0_wp)
      associate(params => mcss_params_from_props(props), state => mcss_state_from_statev(statev))
         call check(error, csm_mcss_yield_fn(props, statev, SIG_TEST) == &
                           mcss_yield_fn(params, state, SIG_TEST))
         if (allocated(error)) return
         call csm_mcss_flow_rule(props, statev, SIG_TEST, v)
         call check(error, all(v == mcss_flow_rule(params, state, SIG_TEST)))
         if (allocated(error)) return
         call csm_mcss_plastic_potential(props, statev, SIG_TEST, m)
         call check(error, all(m == mcss_plastic_potential(params, state, SIG_TEST)))
         if (allocated(error)) return
         call check(error, csm_mcss_hardening_modulus(props, statev, SIG_TEST, m) == &
                           mcss_hardening_modulus(params, state, SIG_TEST, m))
         if (allocated(error)) return
         call csm_mcss_elastic_stiffness(props, statev, stiff)
         call check(error, all(stiff == mcss_elastic_stiffness(params, state)))
      end associate
   end subroutine test_pointwise

   subroutine test_integrate(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: props(MCSS_NPROPS), statev_c(MCSS_NSTATEV), statev_f(MCSS_NSTATEV)
      real(wp) :: sig_c(6), sig_f(6)
      integer(c_int) :: status
      type(mcss_model_t) :: model

      props    = test_props()
      statev_c = mcss_initial_statev(10.0_wp, 30.0_wp, 10.0_wp)
      statev_f = statev_c
      sig_c    = SIG0
      sig_f    = SIG0

      call csm_mcss_integrate(props, statev_c, sig_c, DEPS, CSM_CAPI_EULER, 1.0e-8_wp, &
                              1.0e-4_wp, 1.0e-9_wp, 0_c_int, status)
      call check(error, status == 0)
      if (allocated(error)) return

      model = mcss_from_props(props)
      call mcss_load_state(model, statev_f)
      call integrate_stress(model, sig_f, DEPS, INTEGRATION_EULER, &
                            integrator_params_t(ftol=1.0e-8_wp, stol=1.0e-4_wp, dt_min=1.0e-9_wp))
      call mcss_save_state(model, statev_f)

      call check(error, statev_f(10) > 0.0_wp, "increment should be plastic")
      if (allocated(error)) return
      call check(error, all(sig_c == sig_f))
      if (allocated(error)) return
      call check(error, all(statev_c == statev_f))
   end subroutine test_integrate

   subroutine test_bad_method(error)
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: props(MCSS_NPROPS), statev(MCSS_NSTATEV), statev0(MCSS_NSTATEV), sig(6)
      integer(c_int) :: status

      props   = test_props()
      statev0 = mcss_initial_statev(10.0_wp, 30.0_wp, 10.0_wp)
      statev  = statev0
      sig     = SIG0
      call csm_mcss_integrate(props, statev, sig, DEPS, 7_c_int, 1.0e-8_wp, 1.0e-4_wp, &
                              1.0e-9_wp, 0_c_int, status)
      call check(error, status == 1)
      if (allocated(error)) return
      call check(error, all(sig == SIG0) .and. all(statev == statev0))
   end subroutine test_bad_method

end module mod_test_capi_suite
