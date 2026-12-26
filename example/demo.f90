! Simple shear of a Mohr-Coulomb strain-softening (MCSS) element, driven through
! the public API. Run with:  fpm run --example demo
program demo
   use critical_soil_models, only: wp, mcss_model_t, mcss_model, STATE_NAME_LEN, &
                                   integrator_params_t, integrate_stress, INTEGRATION_EULER, &
                                   print_banner
   implicit none

   real(wp), parameter :: DGAMMA = 1.0e-4_wp   !! Shear strain increment [-]
   integer,  parameter :: N_INC  = 500
   integer,  parameter :: PRINT_EVERY = 50

   type(mcss_model_t)        :: model
   type(integrator_params_t) :: iparams
   character(len=STATE_NAME_LEN), allocatable :: names(:)
   real(wp), allocatable :: state(:)   ! state variables: owned here, updated by integrate_stress
   real(wp) :: sig(6)
   integer  :: k

   call print_banner()

   ! One call: parameters in PROPS units (angles in degrees); initial_state gives peak strength
   model = mcss_model(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
                      phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, psi_res=0.0_wp, &
                      factor=100.0_wp)

   allocate(state(model%n_state()))
   call model%initial_state(state)

   iparams = integrator_params_t(ftol=1.0e-8_wp)
   sig     = [-100.0_wp, -100.0_wp, -100.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]   ! isotropic, compression negative

   ! Column headers from the model: state_names labels the state variables
   names = model%state_names()
   print '(a8, a14, *(a12))', "gamma", "tau_12 [kPa]", (trim(names(k)), k = 1, 3), trim(names(10))
   do k = 1, N_INC
      call integrate_stress(model, sig, state, [0.0_wp, 0.0_wp, 0.0_wp, DGAMMA, 0.0_wp, 0.0_wp], &
                            INTEGRATION_EULER, iparams)
      if (mod(k, PRINT_EVERY) == 0) then
         print '(f8.4, es14.5, *(es12.4))', k * DGAMMA, sig(4), state(1:3), state(10)
      end if
   end do
end program demo
