! Exercises the library only through the public module, critical_soil_models.
! A name missing from the public API fails to compile here.

module mod_test_public_api_suite
   use critical_soil_models, only: wp, mcss_model_t, mcss_from_props, mcss_load_state, &
                                   mcss_save_state, mcss_initial_statev, linear_elastic_model_t, le_from_props, &
                                   integrator_params_t, DEFAULT_INTEGRATOR_PARAMS, &
                                   integrate_stress, INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE, &
                                   to_internal, from_internal, ANURA3D_ORDER, &
                                   bingham_params_t, bingham_from_props, bingham_update, &
                                   continuum_tangent
   use ieee_arithmetic, only: ieee_is_finite
   use testdrive,       only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_public_api_suite

   ! MCSS PROPS(1:13): G, nu, c_p, c_r, phi_p, phi_r, psi_p, psi_r [deg], factor,
   ! (unused), ftol, max_substeps (0 = default), dt_min
   real(wp), parameter :: MCSS_PROPS(13) = [10000.0_wp, 0.3_wp, 10.0_wp, 2.0_wp, 30.0_wp, 20.0_wp, &
                                            10.0_wp, 0.0_wp, 100.0_wp, 0.0_wp, 1.0e-8_wp, 0.0_wp, 1.0e-9_wp]
   real(wp), parameter :: DEG_TO_RAD = 4.0_wp * atan(1.0_wp) / 180.0_wp
   real(wp), parameter :: F_ON_SURF  = 1.0e-6_wp   !! |F| accepted as "on the surface" [kPa]

contains

   subroutine collect_public_api_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("MCSS via PROPS/STATEV, Euler",         test_mcss_euler),         &
         new_unittest("MCSS via PROPS/STATEV, cutting plane", test_mcss_cutting_plane), &
         new_unittest("linear elastic via le_from_props",     test_linear_elastic),     &
         new_unittest("Voigt reorder: Anura3D round trip",    test_voigt_reorder),      &
         new_unittest("Bingham via bingham_update",           test_bingham),            &
         new_unittest("tangent: method and continuum_tangent", test_tangent),           &
         new_unittest("MCSS initial STATEV from labelled inputs", test_mcss_initial_statev) &
      ]
   end subroutine collect_public_api_suite

   subroutine shear_mcss(error, method)
      !! Simple shear past yield from p = -100 kPa, then round-trip the state
      !! through STATEV.
      type(error_type), allocatable, intent(out) :: error
      character(len=*),              intent(in)  :: method

      type(mcss_model_t)        :: model
      type(integrator_params_t) :: iparams
      real(wp) :: sig(6), statev(10)
      integer  :: k

      model  = mcss_from_props(MCSS_PROPS)
      statev = 0.0_wp
      statev(1:3) = [MCSS_PROPS(3), MCSS_PROPS(5) * DEG_TO_RAD, MCSS_PROPS(7) * DEG_TO_RAD]
      call mcss_load_state(model, statev)

      iparams = integrator_params_t(ftol=model%yield_tol)
      sig     = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      do k = 1, 200
         call integrate_stress(model, sig, [0.0_wp, 0.0_wp, 0.0_wp, 1.0e-4_wp, 0.0_wp, 0.0_wp], &
                               method, iparams)
      end do

      call check(error, all(ieee_is_finite(sig)), .true., more=method//": non-finite stress")
      if (allocated(error)) return
      call check(error, model%state%eps_p_eq > 0.0_wp, .true., more=method//": never yielded")
      if (allocated(error)) return
      call check(error, abs(model%yield_fn(sig)) < F_ON_SURF, .true., more=method//": not on the surface")
      if (allocated(error)) return

      call mcss_save_state(model, statev)
      call check(error, statev(10) == model%state%eps_p_eq .and. statev(1) == model%state%c, .true., &
                 more=method//": STATEV round trip")
   end subroutine shear_mcss

   subroutine test_mcss_euler(error)
      type(error_type), allocatable, intent(out) :: error
      call shear_mcss(error, INTEGRATION_EULER)
   end subroutine test_mcss_euler

   subroutine test_mcss_cutting_plane(error)
      type(error_type), allocatable, intent(out) :: error
      call shear_mcss(error, INTEGRATION_CUTTING_PLANE)
   end subroutine test_mcss_cutting_plane

   subroutine test_linear_elastic(error)
      !! deps = [0,0,0,g,0,0] => dsig_12 = G*g
      type(error_type), allocatable, intent(out) :: error

      type(linear_elastic_model_t) :: model
      real(wp) :: sig(6)

      model = le_from_props([10000.0_wp, 0.25_wp])
      sig   = 0.0_wp
      call integrate_stress(model, sig, [0.0_wp, 0.0_wp, 0.0_wp, 1.0e-4_wp, 0.0_wp, 0.0_wp], &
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
      call mcss_load_state(model, statev)

      iparams = integrator_params_t(ftol=model%yield_tol)
      sig     = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      do k = 1, 200
         call integrate_stress(model, sig, [0.0_wp, 0.0_wp, 0.0_wp, 1.0e-4_wp, 0.0_wp, 0.0_wp], &
                               INTEGRATION_EULER, iparams)
      end do

      call model%elastoplastic_tangent(sig, iparams%ftol, stiff_ep)
      call check(error, any(stiff_ep /= model%elastic_stiffness()), .true., &
                 more="tangent after yield is still D_e")
      if (allocated(error)) return

      m_vec = model%plastic_potential(sig)
      call continuum_tangent(model%elastic_stiffness(), model%flow_rule(sig), m_vec, &
                             model%hardening_modulus(sig, m_vec), stiff_pure, is_singular)
      call check(error, .not. is_singular .and. all(stiff_pure == stiff_ep), .true., &
                 more="continuum_tangent /= elastoplastic_tangent")
   end subroutine test_tangent

   subroutine test_mcss_initial_statev(error)
      !! Peak values from the PROPS entries (angles in degrees) give the same STATEV as
      !! building it by hand, and the loaded model is at peak and inside the surface at p0.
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
      call mcss_load_state(model, statev)
      call check(error, model%yield_fn([-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]) < 0.0_wp, &
                 .true., more="isotropic state not inside the peak surface")
   end subroutine test_mcss_initial_statev

end module mod_test_public_api_suite
