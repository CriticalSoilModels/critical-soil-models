! Continuum elastoplastic tangent: the pure continuum_tangent and the
! csm_model_t%elastoplastic_tangent method built on it.
!
! The pure function is checked through identities of the formula; the method on
! MCSS against the stress integrators (the tangent is the limit of dsig/deps along
! a loading direction as the increment shrinks). Derivation and the evidence:
! notes/theory_manual.typ, "Continuum elastoplastic tangent".

module mod_test_tangent_suite
   use mod_csm_kinds,            only: wp
   use mod_csm_tangent,          only: continuum_tangent
   use mod_elastic_utils,        only: calc_stiffness_GK, calc_K_from_G_nu
   use mod_linear_elastic_model, only: linear_elastic_model_t, le_from_props
   use mod_mcss_types,           only: DEFAULT_AS_PARAMS
   use mod_mcss_model,           only: mcss_model_t
   use mod_mcss_functions,       only: mcss_continuum_tangent, mcss_state_from_statev, MCSS_NSTATEV
   use mod_integrate_stress,     only: integrate_stress, integrator_params_t, INTEGRATION_EULER, &
                                       INTEGRATION_CUTTING_PLANE
   use testdrive,                only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_tangent_suite

   integer, parameter :: I_EPS_P_EQ = 10   !! Accumulated plastic strain in the state array (MCSS_STATE_NAMES)

   real(wp), parameter :: PI         = 4.0_wp * atan(1.0_wp)
   real(wp), parameter :: DEG_TO_RAD = PI / 180.0_wp

   ! Material — same values as the other MCSS suites
   real(wp), parameter :: G_TEST   = 10000.0_wp               !! [kPa]
   real(wp), parameter :: NU_TEST  = 0.3_wp
   real(wp), parameter :: C_PEAK   = 10.0_wp                  !! [kPa]
   real(wp), parameter :: C_RES    = 2.0_wp                   !! [kPa]
   real(wp), parameter :: PHI_PEAK = 30.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PHI_RES  = 20.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PSI_PEAK = 10.0_wp * DEG_TO_RAD     !! [rad]
   real(wp), parameter :: PSI_RES  = 0.0_wp                   !! [rad]
   real(wp), parameter :: FACTOR   = 100.0_wp

   real(wp), parameter :: P0         = -100.0_wp   !! Initial isotropic stress [kPa]
   real(wp), parameter :: FTOL       = 1.0e-8_wp   !! Integrator yield tolerance [kPa]
   real(wp), parameter :: STRAIN_INC = 1.0e-4_wp   !! Strain per increment to reach yield [-]
   real(wp), parameter :: ID_TOL     = 1.0e-10_wp  !! Identities, relative to |D_e| [-]

   ! Arbitrary gradient, flow direction and H for the identity checks
   real(wp), parameter :: N_TEST(6) = [0.3_wp, -0.2_wp, 0.5_wp, 0.8_wp, -0.1_wp, 0.4_wp]
   real(wp), parameter :: M_TEST(6) = [0.4_wp, -0.1_wp, 0.2_wp, 0.9_wp,  0.2_wp, 0.3_wp]

contains

   subroutine collect_tangent_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
         new_unittest("pure: n^T D_ep and D_ep m scale by -H/(n.De.m - H)", test_identities),   &
         new_unittest("pure: perfect plasticity, n^T D_ep = 0 and D_ep m = 0", test_perfect),   &
         new_unittest("pure: singular denominator returns D_e",            test_singular),      &
         new_unittest("linear elastic: tangent is D_e",                    test_linear_elastic), &
         new_unittest("MCSS inside the surface: tangent is D_e",           test_mcss_elastic),  &
         new_unittest("MCSS on the surface: Euler dsig/deps -> D_ep",      test_mcss_fd_euler), &
         new_unittest("MCSS on the surface: cutting plane dsig/deps -> D_ep", test_mcss_fd_cp), &
         new_unittest("MCSS triaxial corner (|theta| > theta_T): Euler dsig/deps -> D_ep", test_mcss_fd_corner), &
         new_unittest("MCSS: pure wrapper matches the method",             test_mcss_pure),     &
         new_unittest("MCSS steep softening: falls back to D_e",           test_mcss_steep)     &
      ]
   end subroutine collect_tangent_suite

   ! ---------------------------------------------------------------------------
   ! Helpers
   ! ---------------------------------------------------------------------------

   function elastic_stiffness() result(stiff_e)
      real(wp) :: stiff_e(6,6)
      stiff_e = calc_stiffness_GK(G_TEST, calc_K_from_G_nu(G_TEST, NU_TEST))
   end function elastic_stiffness

   function make_model() result(model)
      !! MCSS parameters; model%initial_state gives the peak state, zero plastic strain.
      type(mcss_model_t) :: model

      model%params%G         = G_TEST
      model%params%nu        = NU_TEST
      model%params%c_peak    = C_PEAK
      model%params%c_res     = C_RES
      model%params%phi_peak  = PHI_PEAK
      model%params%phi_res   = PHI_RES
      model%params%psi_peak  = PSI_PEAK
      model%params%psi_res   = PSI_RES
      model%params%factor    = FACTOR
      model%params%as_params = DEFAULT_AS_PARAMS

      model%yield_tol    = FTOL
      model%max_substeps = 0
      model%dt_min       = 1.0e-9_wp
   end function make_model

   subroutine shear_to_yield(model, sig, state, path)
      !! Strain along path (default simple shear) from p = P0 until plastic flow
      !! starts, then 10 more increments: the stress is on the surface and the state
      !! has softened a little.
      type(mcss_model_t), intent(out) :: model
      real(wp),           intent(out) :: sig(6)
      real(wp),           intent(out) :: state(MCSS_NSTATEV)
      real(wp), optional, intent(in)  :: path(6)   !! Strain direction [-]

      real(wp) :: deps_inc(6)
      type(integrator_params_t) :: iparams
      integer :: k

      deps_inc = [0.0_wp, 0.0_wp, 0.0_wp, STRAIN_INC, 0.0_wp, 0.0_wp]
      if (present(path)) deps_inc = STRAIN_INC * path
      model   = make_model()
      iparams = integrator_params_t(ftol=FTOL)
      sig     = [P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp]
      call model%initial_state(state)
      do while (state(I_EPS_P_EQ) <= 0.0_wp)
         call integrate_stress(model, sig, state, deps_inc, INTEGRATION_EULER, iparams)
      end do
      do k = 1, 10
         call integrate_stress(model, sig, state, deps_inc, INTEGRATION_EULER, iparams)
      end do
   end subroutine shear_to_yield

   ! ---------------------------------------------------------------------------
   ! Pure function
   ! ---------------------------------------------------------------------------

   subroutine check_scaling(error, H, label)
      !! n^T D_ep = s n^T D_e and D_ep m = s D_e m, s = -H/(n.De.m - H).
      type(error_type), allocatable, intent(out) :: error
      real(wp),                      intent(in)  :: H
      character(len=*),              intent(in)  :: label

      real(wp) :: stiff_e(6,6), stiff_ep(6,6), s, scale
      logical  :: is_singular

      stiff_e = elastic_stiffness()
      scale   = maxval(abs(stiff_e))
      call continuum_tangent(stiff_e, N_TEST, M_TEST, H, stiff_ep, is_singular)
      call check(error, is_singular, .false., more=label//": flagged singular")
      if (allocated(error)) return

      s = -H / (dot_product(N_TEST, matmul(stiff_e, M_TEST)) - H)
      call check(error, maxval(abs(matmul(N_TEST, stiff_ep) - s * matmul(N_TEST, stiff_e))) &
                 < ID_TOL * scale, .true., more=label//": n^T D_ep")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(stiff_ep, M_TEST) - s * matmul(stiff_e, M_TEST))) &
                 < ID_TOL * scale, .true., more=label//": D_ep m")
   end subroutine check_scaling

   subroutine test_identities(error)
      type(error_type), allocatable, intent(out) :: error
      call check_scaling(error,  500.0_wp, "softening")
      if (allocated(error)) return
      call check_scaling(error, -500.0_wp, "hardening")
   end subroutine test_identities

   subroutine test_perfect(error)
      type(error_type), allocatable, intent(out) :: error
      call check_scaling(error, 0.0_wp, "perfect plasticity")
   end subroutine test_perfect

   subroutine test_singular(error)
      !! H = n.De.m (zero denominator), H > n.De.m (negative), and n = 0.
      type(error_type), allocatable, intent(out) :: error

      real(wp) :: stiff_e(6,6), stiff_ep(6,6), n_De_m
      logical  :: is_singular

      stiff_e = elastic_stiffness()
      n_De_m  = dot_product(N_TEST, matmul(stiff_e, M_TEST))

      call continuum_tangent(stiff_e, N_TEST, M_TEST, n_De_m, stiff_ep, is_singular)
      call check(error, is_singular .and. all(stiff_ep == stiff_e), .true., more="H = n.De.m")
      if (allocated(error)) return

      call continuum_tangent(stiff_e, N_TEST, M_TEST, 2.0_wp * n_De_m, stiff_ep, is_singular)
      call check(error, is_singular .and. all(stiff_ep == stiff_e), .true., more="H > n.De.m")
      if (allocated(error)) return

      call continuum_tangent(stiff_e, [real(wp) :: 0, 0, 0, 0, 0, 0], M_TEST, 0.0_wp, &
                             stiff_ep, is_singular)
      call check(error, is_singular .and. all(stiff_ep == stiff_e), .true., more="n = 0")
   end subroutine test_singular

   ! ---------------------------------------------------------------------------
   ! Method on concrete models
   ! ---------------------------------------------------------------------------

   subroutine test_linear_elastic(error)
      type(error_type), allocatable, intent(out) :: error

      type(linear_elastic_model_t) :: model
      real(wp) :: state(0), stiff_ep(6,6)

      model = le_from_props([G_TEST, NU_TEST])
      call model%elastoplastic_tangent([P0, P0, P0, 10.0_wp, 0.0_wp, 0.0_wp], state, FTOL, stiff_ep)
      call check(error, all(stiff_ep == model%elastic_stiffness(state)), .true., &
                 more="linear elastic: tangent /= D_e")
   end subroutine test_linear_elastic

   subroutine test_mcss_elastic(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: state(MCSS_NSTATEV), stiff_ep(6,6)

      model = make_model()
      call model%initial_state(state)
      call model%elastoplastic_tangent([P0, P0, P0, 0.0_wp, 0.0_wp, 0.0_wp], state, FTOL, stiff_ep)
      call check(error, all(stiff_ep == model%elastic_stiffness(state)), .true., &
                 more="isotropic state inside the surface: tangent /= D_e")
   end subroutine test_mcss_elastic

   subroutine check_fd(error, method, path)
      !! Along two loading directions d, the integrated dsig for deps = h d approaches
      !! D_ep (h d) at a rate O(h). Checked: the relative error at the smallest h, and
      !! a drop of at least FD_DROP over the two decades of h (O(h) gives 100).
      type(error_type), allocatable, intent(out) :: error
      character(len=*),              intent(in)  :: method
      real(wp), optional,            intent(in)  :: path(6)   !! Path to the surface (default simple shear)

      real(wp), parameter :: H_STEPS(3) = [1.0e-5_wp, 1.0e-6_wp, 1.0e-7_wp]
      real(wp), parameter :: FD_TOL     = 1.0e-4_wp   !! Relative error at h = 1e-7 [-]
      real(wp), parameter :: FD_DROP    = 10.0_wp     !! Required err(1e-5) / err(1e-7) [-]
      real(wp) :: dirs(6,2), d(6), sig0(6), sig(6), stiff_ep(6,6), pred(6), err(3)
      real(wp) :: state0(MCSS_NSTATEV), state(MCSS_NSTATEV)
      type(mcss_model_t)        :: model
      type(integrator_params_t) :: iparams
      character(len=200) :: msg
      integer :: i, k

      dirs(:,1) = [0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp]     ! continue simple shear
      dirs(:,2) = [-0.3_wp, 0.1_wp, 0.1_wp, 1.0_wp, 0.2_wp, -0.1_wp]   ! mixed, all components
      if (present(path)) then
         dirs(:,1) = path                                              ! continue the path
         dirs(:,2) = [-1.0_wp, 0.3_wp, 0.2_wp, 0.1_wp, 0.0_wp, 0.0_wp]  ! off the triaxial axis
      end if
      iparams   = integrator_params_t(ftol=FTOL)

      call shear_to_yield(model, sig0, state0, path)
      call model%elastoplastic_tangent(sig0, state0, FTOL, stiff_ep)

      do i = 1, 2
         d = dirs(:,i)
         ! Precondition: d loads the surface
         call check(error, dot_product(model%flow_rule(sig0, state0), matmul(model%elastic_stiffness(state0), d)) &
                    > 0.0_wp, .true., more=method//": test direction does not load the surface")
         if (allocated(error)) return

         do k = 1, size(H_STEPS)
            state = state0
            sig   = sig0
            call integrate_stress(model, sig, state, H_STEPS(k) * d, method, iparams)
            pred   = matmul(stiff_ep, H_STEPS(k) * d)
            err(k) = norm2(sig - sig0 - pred) / norm2(pred)
         end do
         write(msg, '(a, " direction ", i0, ": relative errors ", 3es10.2)') method, i, err
         call check(error, err(3) < FD_TOL .and. FD_DROP * err(3) < err(1), .true., more=trim(msg))
         if (allocated(error)) return
      end do
   end subroutine check_fd

   subroutine test_mcss_fd_euler(error)
      type(error_type), allocatable, intent(out) :: error
      call check_fd(error, INTEGRATION_EULER)
   end subroutine test_mcss_fd_euler

   subroutine test_mcss_fd_cp(error)
      type(error_type), allocatable, intent(out) :: error
      call check_fd(error, INTEGRATION_CUTTING_PLANE)
   end subroutine test_mcss_fd_cp

   subroutine test_mcss_fd_corner(error)
      !! Axial compression with equal lateral strains: sig_22 = sig_33, theta = +30 deg,
      !! in the rounded corner of the Abbo-Sloan surface (theta_T = 29.5 deg).
      type(error_type), allocatable, intent(out) :: error
      call check_fd(error, INTEGRATION_EULER, [-1.0_wp, 0.3_wp, 0.3_wp, 0.0_wp, 0.0_wp, 0.0_wp])
   end subroutine test_mcss_fd_corner

   subroutine test_mcss_pure(error)
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6), state(MCSS_NSTATEV), stiff_method(6,6), stiff_pure(6,6)
      logical  :: is_singular

      call shear_to_yield(model, sig, state)
      call model%elastoplastic_tangent(sig, state, FTOL, stiff_method)
      call mcss_continuum_tangent(model%params, mcss_state_from_statev(state), sig, stiff_pure, is_singular)
      call check(error, .not. is_singular .and. all(stiff_pure == stiff_method), .true., &
                 more="mcss_continuum_tangent /= elastoplastic_tangent")
      if (allocated(error)) return
      call check(error, any(stiff_method /= model%elastic_stiffness(state)), .true., &
                 more="on the surface: tangent is still D_e")
   end subroutine test_mcss_pure

   subroutine test_mcss_steep(error)
      !! Raise the softening rate after yield (F does not depend on it): H > n.De.m,
      !! so the method logs a warning and returns D_e.
      type(error_type), allocatable, intent(out) :: error

      type(mcss_model_t) :: model
      real(wp) :: sig(6), state(MCSS_NSTATEV), stiff_ep(6,6), m_vec(6)

      call shear_to_yield(model, sig, state)
      model%params%factor = 1.0e8_wp
      m_vec = model%plastic_potential(sig, state)
      call check(error, model%hardening_modulus(sig, state, m_vec) &
                 > dot_product(model%flow_rule(sig, state), matmul(model%elastic_stiffness(state), m_vec)), &
                 .true., more="precondition: H not above n.De.m")
      if (allocated(error)) return

      call model%elastoplastic_tangent(sig, state, FTOL, stiff_ep)
      call check(error, all(stiff_ep == model%elastic_stiffness(state)), .true., &
                 more="steep softening: tangent /= D_e")
   end subroutine test_mcss_steep

end module mod_test_tangent_suite
