! Exercises the library only through the public module, critical_soil_models.
! A name missing from the public API fails to compile here.

module mod_test_public_api_suite
   use critical_soil_models, only: wp, mcss_model_t, mcss_from_props, &
                                   mcss_initial_statev, linear_elastic_model_t, le_from_props, &
                                   integrator_params_t, DEFAULT_INTEGRATOR_PARAMS, &
                                   integrate_stress, INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE, &
                                   INTEGRATION_IMPLICIT, implicit_return, &
                                   to_internal, from_internal, ANURA3D_ORDER, &
                                   bingham_params_t, bingham_from_props, bingham_update, &
                                   continuum_tangent, csm_model_t, STATE_NAME_LEN, MCSS_STATE_NAMES, &
                                   mcss_set_params, mcss_props_names, abbo_sloan_params_t, DEFAULT_AS_PARAMS, &
                                   mcss_params_t, mcss_state_t, mcss_params_from_props, mcss_iparams_from_props, &
                                   mcss_state_from_statev, mcss_statev_from_state, MCSS_NPROPS, MCSS_NSTATEV, &
                                   mcss_model, mcss_params, mcss_initial_state, mcss_check_params, &
                                   linear_elastic_model
   use ieee_arithmetic, only: ieee_is_finite
   use testdrive,       only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_public_api_suite

   ! MCSS PROPS(1:12): G, nu, c_p, c_r, phi_p, phi_r, psi_p, psi_r [deg], factor,
   ! ftol, max_substeps (0 = default), dt_min
   real(wp), parameter :: MCSS_PROPS(12) = [10000.0_wp, 0.3_wp, 10.0_wp, 2.0_wp, 30.0_wp, 20.0_wp, &
                                            10.0_wp, 0.0_wp, 100.0_wp, 1.0e-8_wp, 0.0_wp, 1.0e-9_wp]
   real(wp), parameter :: DEG_TO_RAD = 4.0_wp * atan(1.0_wp) / 180.0_wp
   real(wp), parameter :: F_ON_SURF  = 1.0e-6_wp   !! |F| accepted as "on the surface" [kPa]

contains

   subroutine collect_public_api_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("MCSS via PROPS/STATEV, Euler",         test_mcss_euler),         &
         new_unittest("MCSS via PROPS/STATEV, cutting plane", test_mcss_cutting_plane), &
         new_unittest("MCSS via PROPS/STATEV, implicit",      test_mcss_implicit),      &
         new_unittest("implicit_return returns a tangent",    test_implicit_tangent),   &
         new_unittest("linear elastic via le_from_props",     test_linear_elastic),     &
         new_unittest("Voigt reorder: Anura3D round trip",    test_voigt_reorder),      &
         new_unittest("Bingham via bingham_update",           test_bingham),            &
         new_unittest("tangent: method and continuum_tangent", test_tangent),           &
         new_unittest("MCSS initial STATEV from labelled inputs", test_mcss_initial_statev), &
         new_unittest("state_names labels each snapshot entry",  test_state_names),        &
         new_unittest("MCSS PROPS from labelled inputs",         test_mcss_set_params),    &
         new_unittest("MCSS PROPS names",                        test_mcss_props_names),   &
         new_unittest("MCSS functional and class layers agree",  test_mcss_functional),    &
         new_unittest("one-step mcss_model = four-step setup",   test_mcss_one_step),      &
         new_unittest("mcss_check_params flags bad parameters",  test_mcss_check_params),  &
         new_unittest("one-step linear_elastic_model",           test_le_one_step)         &
      ]
   end subroutine collect_public_api_suite

   subroutine shear_mcss(error, method)
      !! Simple shear past yield from p = -100 kPa, with the state in a
      !! STATEV array.
      type(error_type), allocatable, intent(out) :: error
      character(len=*),              intent(in)  :: method

      type(mcss_model_t)        :: model
      type(integrator_params_t) :: iparams
      real(wp) :: sig(6), statev(10)
      integer  :: k

      model  = mcss_from_props(MCSS_PROPS)
      statev = 0.0_wp
      statev(1:3) = [MCSS_PROPS(3), MCSS_PROPS(5) * DEG_TO_RAD, MCSS_PROPS(7) * DEG_TO_RAD]

      iparams = integrator_params_t(ftol=model%yield_tol)
      sig     = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      do k = 1, 200
         call integrate_stress(model, sig, statev, [0.0_wp, 0.0_wp, 0.0_wp, 1.0e-4_wp, 0.0_wp, 0.0_wp], &
                               method, iparams)
      end do

      call check(error, all(ieee_is_finite(sig)), .true., more=method//": non-finite stress")
      if (allocated(error)) return
      call check(error, statev(10) > 0.0_wp, .true., more=method//": never yielded")
      if (allocated(error)) return
      call check(error, abs(model%yield_fn(sig, statev)) < F_ON_SURF, .true., more=method//": not on the surface")
      if (allocated(error)) return

      call check(error, statev(1) < MCSS_PROPS(3), .true., more=method//": did not soften")
   end subroutine shear_mcss

   subroutine test_mcss_euler(error)
      type(error_type), allocatable, intent(out) :: error
      call shear_mcss(error, INTEGRATION_EULER)
   end subroutine test_mcss_euler

   subroutine test_mcss_cutting_plane(error)
      type(error_type), allocatable, intent(out) :: error
      call shear_mcss(error, INTEGRATION_CUTTING_PLANE)
   end subroutine test_mcss_cutting_plane

   subroutine test_mcss_implicit(error)
      type(error_type), allocatable, intent(out) :: error
      call shear_mcss(error, INTEGRATION_IMPLICIT)
   end subroutine test_mcss_implicit

   subroutine test_implicit_tangent(error)
      !! An elastic step of implicit_return returns the stress D_e deps and tangent D_e.
      type(error_type), allocatable, intent(out) :: error

      type(linear_elastic_model_t) :: model
      real(wp) :: sig(6), no_state(0), stiff_alg(6,6)

      model = le_from_props([10000.0_wp, 0.25_wp])
      sig   = 0.0_wp
      call implicit_return(model, sig, no_state, [0.0_wp, 0.0_wp, 0.0_wp, 1.0e-4_wp, 0.0_wp, 0.0_wp], &
                           DEFAULT_INTEGRATOR_PARAMS, stiff_alg)
      call check(error, abs(sig(4) - 1.0_wp) < 1.0e-10_wp .and. all(stiff_alg == model%elastic_stiffness(no_state)), &
                 .true., more="implicit_return: elastic step")
   end subroutine test_implicit_tangent

   subroutine test_linear_elastic(error)
      !! deps = [0,0,0,g,0,0] => dsig_12 = G*g
      type(error_type), allocatable, intent(out) :: error

      type(linear_elastic_model_t) :: model
      real(wp) :: sig(6), no_state(0)

      model = le_from_props([10000.0_wp, 0.25_wp])
      sig   = 0.0_wp
      call integrate_stress(model, sig, no_state, [0.0_wp, 0.0_wp, 0.0_wp, 1.0e-4_wp, 0.0_wp, 0.0_wp], &
                            INTEGRATION_EULER, DEFAULT_INTEGRATOR_PARAMS)
      call check(error, abs(sig(4) - 1.0_wp) < 1.0e-10_wp, .true., more="linear elastic: sig_12 /= G*gamma")
   end subroutine test_linear_elastic

   subroutine test_voigt_reorder(error)
      !! Anura3D [11,22,33,12,23,13] -> Abaqus [11,22,33,12,13,23] swaps slots 5 and 6;
      !! from_internal undoes it.
      type(error_type), allocatable, intent(out) :: error

      real(wp), parameter :: SIG_ANURA(6) = [1.0_wp, 2.0_wp, 3.0_wp, 12.0_wp, 23.0_wp, 13.0_wp]
      real(wp) :: sig(6)

      sig = to_internal(SIG_ANURA, ANURA3D_ORDER)
      call check(error, all(sig == [1.0_wp, 2.0_wp, 3.0_wp, 12.0_wp, 13.0_wp, 23.0_wp]), .true., &
                 more="to_internal: Anura3D -> Abaqus order")
      if (allocated(error)) return
      call check(error, all(from_internal(sig, ANURA3D_ORDER) == SIG_ANURA), .true., &
                 more="from_internal: round trip")
   end subroutine test_voigt_reorder

   subroutine test_bingham(error)
      !! Simple shear in the fluid regime: tau_12 = mu * gammadot.
      type(error_type), allocatable, intent(out) :: error

      type(bingham_params_t) :: params
      real(wp) :: sig(6)

      ! E, nu, tau_y, mu, K_l, p_cav
      params = bingham_from_props([10000.0_wp, 0.3_wp, 20.0_wp, 5.0_wp, 2.0e6_wp, 0.0_wp])
      sig    = [-100.0_wp, -100.0_wp, -100.0_wp, 50.0_wp, 0.0_wp, 0.0_wp]
      call bingham_update(params, sig, [0.0_wp, 0.0_wp, 0.0_wp, 1.0e-3_wp, 0.0_wp, 0.0_wp], 0.01_wp)
      call check(error, abs(sig(4) - 5.0_wp * 1.0e-3_wp / 0.01_wp) < 1.0e-12_wp, .true., &
                 more="Bingham: tau_12 /= mu * gammadot")
   end subroutine test_bingham

   subroutine test_tangent(error)
      !! After simple shear past yield, the method gives D_ep (not D_e), and
      !! continuum_tangent on the model's own n, m, H gives the same matrix.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t)        :: model
      type(integrator_params_t) :: iparams
      real(wp) :: sig(6), statev(10), stiff_ep(6,6), stiff_pure(6,6), m_vec(6)
      logical  :: is_singular
      integer  :: k

      model  = mcss_from_props(MCSS_PROPS)
      statev = 0.0_wp
      statev(1:3) = [MCSS_PROPS(3), MCSS_PROPS(5) * DEG_TO_RAD, MCSS_PROPS(7) * DEG_TO_RAD]

      iparams = integrator_params_t(ftol=model%yield_tol)
      sig     = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      do k = 1, 200
         call integrate_stress(model, sig, statev, [0.0_wp, 0.0_wp, 0.0_wp, 1.0e-4_wp, 0.0_wp, 0.0_wp], &
                               INTEGRATION_EULER, iparams)
      end do

      call model%elastoplastic_tangent(sig, statev, iparams%ftol, stiff_ep)
      call check(error, any(stiff_ep /= model%elastic_stiffness(statev)), .true., &
                 more="tangent after yield is still D_e")
      if (allocated(error)) return

      m_vec = model%plastic_potential(sig, statev)
      call continuum_tangent(model%elastic_stiffness(statev), model%flow_rule(sig, statev), m_vec, &
                             model%hardening_modulus(sig, statev, m_vec), stiff_pure, is_singular)
      call check(error, .not. is_singular .and. all(stiff_pure == stiff_ep), .true., &
                 more="continuum_tangent /= elastoplastic_tangent")
   end subroutine test_tangent

   subroutine test_mcss_initial_statev(error)
      !! Peak values from the PROPS entries (angles in degrees) give the same STATEV as
      !! building it by hand, and at peak strength p0 is inside the surface.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: statev(10), statev_ref(10)

      statev = mcss_initial_statev(c_peak=MCSS_PROPS(3), phi_peak=MCSS_PROPS(5), psi_peak=MCSS_PROPS(7))
      statev_ref      = 0.0_wp
      statev_ref(1:3) = [MCSS_PROPS(3), MCSS_PROPS(5) * DEG_TO_RAD, MCSS_PROPS(7) * DEG_TO_RAD]
      call check(error, all(abs(statev - statev_ref) <= epsilon(1.0_wp) * abs(statev_ref)), .true., &
                 more="mcss_initial_statev /= peak state in radians, zero plastic strain")
      if (allocated(error)) return

      model = mcss_from_props(MCSS_PROPS)
      call check(error, model%yield_fn([-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], statev) < 0.0_wp, &
                 .true., more="isotropic state not inside the peak surface")
   end subroutine test_mcss_initial_statev

   subroutine test_state_names(error)
      !! Through class(csm_model_t): one name per state variable, n_state of them. MCSS names are the
      !! STATEV layout; linear elastic has none.
      type(error_type), allocatable, intent(out) :: error

      class(csm_model_t), allocatable :: model
      character(len=STATE_NAME_LEN), allocatable :: names(:)
      real(wp), allocatable :: values(:)

      allocate(model, source=mcss_from_props(MCSS_PROPS))
      names = model%state_names()
      allocate(values(model%n_state()))
      call model%initial_state(values)
      call check(error, size(names), size(values), more="MCSS: names and n_state differ")
      if (allocated(error)) return
      call check(error, all(names == MCSS_STATE_NAMES) .and. names(2) == "phi" .and. &
                 names(7) == "gamma_p_12" .and. names(10) == "eps_p_eq", .true., &
                 more="MCSS: unexpected state names")
      if (allocated(error)) return

      call check(error, all(values == mcss_initial_statev(MCSS_PROPS(3), MCSS_PROPS(5), MCSS_PROPS(7))), .true., &
                 more="MCSS: initial_state /= mcss_initial_statev")
      if (allocated(error)) return

      deallocate(model, values)
      allocate(model, source=le_from_props([10000.0_wp, 0.25_wp]))
      names = model%state_names()
      allocate(values(model%n_state()))
      call model%initial_state(values)
      call check(error, size(names) == 0 .and. size(values) == 0, .true., &
                 more="linear elastic: expected no state names")
   end subroutine test_state_names

   subroutine test_mcss_set_params(error)
      !! Labelled inputs reproduce the hand-written MCSS_PROPS (defaults for the optional
      !! entries), and explicit Abbo-Sloan constants reach the model through PROPS(13:18).
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t)        :: model
      type(abbo_sloan_params_t) :: asp
      real(wp) :: props(18)

      props = mcss_set_params(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
                              phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, psi_res=0.0_wp, &
                              factor=100.0_wp)
      call check(error, all(props(1:12) == MCSS_PROPS) .and. all(props(13:18) == 0.0_wp), .true., &
                 more="mcss_set_params defaults /= MCSS_PROPS")
      if (allocated(error)) return

      model = mcss_from_props(props)
      call check(error, abs(model%params%phi_peak - 30.0_wp * DEG_TO_RAD) < 1.0e-14_wp .and. &
                 model%params%as_params%lode_t == DEFAULT_AS_PARAMS%lode_t, .true., &
                 more="mcss_from_props(mcss_set_params(...)): wrong phi_peak or Abbo-Sloan defaults")
      if (allocated(error)) return

      asp = DEFAULT_AS_PARAMS
      asp%smooth_coeff = 0.001_wp
      props = mcss_set_params(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
                              phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, psi_res=0.0_wp, &
                              factor=100.0_wp, yield_tol=1.0e-6_wp, max_substeps=500, as_params=asp)
      model = mcss_from_props(props)
      call check(error, model%yield_tol == 1.0e-6_wp .and. model%max_substeps == 500 .and. &
                 model%params%as_params%smooth_coeff == 0.001_wp .and. &
                 model%params%as_params%A1 == DEFAULT_AS_PARAMS%A1, .true., &
                 more="mcss_set_params optional inputs not passed through PROPS")
   end subroutine test_mcss_set_params

   subroutine test_mcss_props_names(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: names(:)

      names = mcss_props_names()
      call check(error, size(names) == 18 .and. names(1) == "G" .and. names(5) == "phi_peak" .and. &
                 names(10) == "yield_tol" .and. names(18) == "smooth_coeff", .true., &
                 more="mcss_props_names: unexpected names")
   end subroutine test_mcss_props_names

   subroutine test_mcss_functional(error)
      !! The pure conversions (no model) give the same params, integrator settings and
      !! state as the class-layer wrappers, and STATEV -> state -> STATEV is exact.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t)        :: model
      type(mcss_params_t)       :: params
      type(mcss_state_t)        :: state
      type(integrator_params_t) :: iparams
      real(wp) :: props(MCSS_NPROPS), statev(MCSS_NSTATEV)

      props  = mcss_set_params(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
                               phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, psi_res=0.0_wp, &
                               factor=100.0_wp, max_substeps=500)
      statev = mcss_initial_statev(c_peak=10.0_wp, phi_peak=30.0_wp, psi_peak=10.0_wp)
      statev(4:10) = [1.0e-3_wp, -2.0e-3_wp, 1.0e-3_wp, 4.0e-3_wp, 0.0_wp, 0.0_wp, 5.0e-3_wp]

      ! Functional path: plain data only
      params  = mcss_params_from_props(props)
      iparams = mcss_iparams_from_props(props)
      state   = mcss_state_from_statev(statev)

      ! Class layer
      model = mcss_from_props(props)

      call check(error, params%G == model%params%G .and. params%phi_res == model%params%phi_res .and. &
                 params%factor == model%params%factor .and. &
                 params%as_params%A1 == model%params%as_params%A1, .true., &
                 more="mcss_params_from_props /= mcss_from_props params")
      if (allocated(error)) return
      call check(error, iparams%ftol == model%yield_tol .and. iparams%max_substeps == 500 .and. &
                 iparams%dt_min == model%dt_min, .true., &
                 more="mcss_iparams_from_props /= mcss_from_props integrator settings")
      if (allocated(error)) return
      call check(error, all(mcss_statev_from_state(state) == statev) &
                 .and. state%eps_p_eq == statev(10), .true., &
                 more="STATEV round trip through mcss_state_t")
   end subroutine test_mcss_functional

   subroutine test_mcss_one_step(error)
      !! mcss_model(...) gives the same model as set_params -> from_props and its
      !! initial_state the same as mcss_initial_statev; the pure mcss_params / mcss_initial_state give the same params and state.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t)        :: one, four
      type(abbo_sloan_params_t) :: asp
      real(wp) :: statev_one(MCSS_NSTATEV), statev_four(MCSS_NSTATEV)

      asp = DEFAULT_AS_PARAMS
      asp%smooth_coeff = 0.001_wp
      one  = mcss_model(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, phi_peak=30.0_wp, &
                        phi_res=20.0_wp, psi_peak=10.0_wp, psi_res=0.0_wp, factor=100.0_wp, as_params=asp)
      four = mcss_from_props(mcss_set_params(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
                                             phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, &
                                             psi_res=0.0_wp, factor=100.0_wp, as_params=asp))
      statev_four = mcss_initial_statev(c_peak=10.0_wp, phi_peak=30.0_wp, psi_peak=10.0_wp)
      call one%initial_state(statev_one)

      call check(error, all(statev_one == statev_four), .true., more="one-step state /= four-step state")
      if (allocated(error)) return
      call check(error, one%params%G == four%params%G .and. one%params%nu == four%params%nu .and. &
                 one%params%c_res == four%params%c_res .and. one%params%phi_peak == four%params%phi_peak .and. &
                 one%params%psi_res == four%params%psi_res .and. one%params%factor == four%params%factor .and. &
                 one%params%as_params%smooth_coeff == 0.001_wp .and. &
                 one%params%as_params%B2 == four%params%as_params%B2, .true., &
                 more="one-step params /= four-step params")
      if (allocated(error)) return
      call check(error, all(mcss_statev_from_state(mcss_initial_state(one%params)) == statev_one), .true., &
                 more="mcss_initial_state /= state of mcss_model")
      if (allocated(error)) return
      call check(error, one%yield_fn([-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp], statev_one) < 0.0_wp, &
                 .true., more="one-step model: isotropic p = -100 kPa not inside the surface")
   end subroutine test_mcss_one_step

   subroutine test_mcss_check_params(error)
      type(error_type), allocatable, intent(out) :: error
      type(mcss_params_t) :: good, bad

      good = mcss_params(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, phi_peak=30.0_wp, &
                         phi_res=20.0_wp, psi_peak=10.0_wp, psi_res=0.0_wp, factor=100.0_wp)
      call check(error, len(mcss_check_params(good)) == 0, .true., more="valid parameters rejected: " // &
                 mcss_check_params(good))
      if (allocated(error)) return

      bad = good;  bad%c_res = 20.0_wp
      call check(error, index(mcss_check_params(bad), "c_res") > 0, .true., more="c_res > c_peak not flagged")
      if (allocated(error)) return
      bad = good;  bad%nu = 0.5_wp
      call check(error, index(mcss_check_params(bad), "nu") > 0, .true., more="nu = 0.5 not flagged")
      if (allocated(error)) return
      bad = good;  bad%as_params%lode_t = 25.0_wp   ! degrees by mistake
      call check(error, index(mcss_check_params(bad), "lode_t") > 0, .true., &
                 more="lode_t in degrees not flagged")
   end subroutine test_mcss_check_params

   subroutine test_le_one_step(error)
      type(error_type), allocatable, intent(out) :: error
      type(linear_elastic_model_t) :: one, props_model
      real(wp) :: no_state(0)

      one         = linear_elastic_model(G=10000.0_wp, nu=0.25_wp)
      props_model = le_from_props([10000.0_wp, 0.25_wp])
      call check(error, all(one%elastic_stiffness(no_state) == props_model%elastic_stiffness(no_state)), .true., &
                 more="linear_elastic_model /= le_from_props")
   end subroutine test_le_one_step

end module mod_test_public_api_suite
