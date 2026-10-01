! Simple shear of a Mohr-Coulomb strain-softening (MCSS) element, driven through
! the public API. Run with:  fpm run --example demo
program demo
   use critical_soil_models, only: wp, mcss_model_t, mcss_from_props, mcss_load_state, &
                                   integrator_params_t, integrate_stress, INTEGRATION_EULER, &
                                   print_banner
   implicit none

   ! PROPS(1:13): G [kPa], nu, c_peak, c_res [kPa], phi_peak, phi_res, psi_peak, psi_res [deg],
   !              softening factor, (unused), ftol, max_substeps (0 = default), dt_min
   real(wp), parameter :: PROPS(13) = [10000.0_wp, 0.3_wp, 10.0_wp, 2.0_wp, 30.0_wp, 20.0_wp, &
                                       10.0_wp, 0.0_wp, 100.0_wp, 0.0_wp, 1.0e-8_wp, 0.0_wp, 1.0e-9_wp]
   real(wp), parameter :: DEG_TO_RAD = 4.0_wp * atan(1.0_wp) / 180.0_wp
   real(wp), parameter :: DGAMMA = 1.0e-4_wp   !! Shear strain increment [-]
   integer,  parameter :: N_INC  = 500

   type(mcss_model_t)        :: model
   type(integrator_params_t) :: iparams
   real(wp) :: sig(6), statev(10)
   integer  :: k

   call print_banner()

   ! Build the model from PROPS and start at peak strength (STATEV layout: see mcss_model.f90)
   model  = mcss_from_props(PROPS)
   statev = 0.0_wp
   statev(1:3) = [PROPS(3), PROPS(5) * DEG_TO_RAD, PROPS(7) * DEG_TO_RAD]
   call mcss_load_state(model, statev)

   iparams = integrator_params_t(ftol=model%yield_tol)
   sig     = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]   ! isotropic, compression negative

   print '(a8, 4a14)', "gamma", "tau_12 [kPa]", "c [kPa]", "phi [deg]", "eps_p_eq"
   do k = 1, N_INC
      call integrate_stress(model, sig, [0.0_wp, 0.0_wp, 0.0_wp, DGAMMA, 0.0_wp, 0.0_wp], &
                            INTEGRATION_EULER, iparams)
      if (mod(k, 50) == 0) print '(f8.4, 4es14.5)', k * DGAMMA, sig(4), model%state%c, &
                                 model%state%phi / DEG_TO_RAD, model%state%eps_p_eq
   end do
end program demo
