! NorSand: pure constitutive functions on plain data (compression negative).
!
!    F     = q + p M_i (1 + ln(p_i/p))                                 yield function
!    m     = dq/dsig + M_i ln(p_i/p) dp/dsig                           flow direction
!    M_i   = M(theta) (1 - N chi_i |psi_i| / M_tc)
!    psi_i = e - Gamma + lambda ln(-p_i)
!    dp_i  = H p_i (M_i/M_itc) (p/p_i)^2 [exp(-chi_i psi_i/M_itc) - p_i/p] deps_q^p
!    H     = H_0 - H_y psi,   psi = e - Gamma + lambda ln(-p)
!
! m is dF/dsig without its Lode angle term. That gives the dilatancy of Table 1 below,
! M_i - q/|p|, at every Lode angle. With the term, the stress is drawn to the corner of the
! surface at triaxial compression, where dF/dsig is not defined, and the integrators converge
! to different answers.
!
! The hardening law is Table 1 of Jefferies & Shuttle (2005), doi 10.1061/40771(169)9.
! M_i, M(theta) and H(psi) follow legacy/norsand (L. E. Zambrano-Cruzatty).
!
! NOT COMPLETE (notes/theory_manual.typ, NorSand chapter): no internal cap, no strain-rate
! effects, no principal stress rotation, the void ratio ignores the elastic volume change,
! and there is no treatment of tensile mean stress.

module mod_norsand_functions
   use mod_csm_kinds,          only: wp
   use mod_norsand_types,      only: norsand_params_t, norsand_state_t
   use mod_integrator_params,  only: integrator_params_t
   use mod_elastic_utils,      only: calc_stiffness_GK, calc_K_from_G_nu
   use mod_stress_invariants,  only: calc_sig_inv
   use mod_stress_invar_deriv, only: calc_dp_by_dsig
   use mod_voigt_utils,        only: calc_dev_stress
   use mod_strain_invariants,  only: calc_eps_vol_inv, calc_dev_strain, calc_eps_q_inv
   use mod_lode_gradient,      only: safe_dq_by_dsig, safe_dlode_by_dsig, snap_lode
   implicit none
   private

   public :: norsand_yield_fn, norsand_flow_rule, norsand_plastic_potential, norsand_elastic_stiffness
   public :: norsand_update_hardening, norsand_hardening_modulus, norsand_pre_step
   public :: norsand_initial_state, norsand_M_theta
   ! PROPS / STATEV conversions (index layout lives only here)
   public :: NORSAND_NPROPS, NORSAND_NSTATEV
   public :: norsand_params_from_props, norsand_iparams_from_props
   public :: norsand_state_from_statev, norsand_statev_from_state

   integer, parameter :: NORSAND_NPROPS  = 13  !! Required PROPS (two optional ones follow)
   integer, parameter :: NORSAND_NSTATEV = 13  !! STATEV length (= NORSAND_STATE_NAMES)

   real(wp), parameter :: P_TINY  = 1.0e-8_wp  !! Mean stress treated as zero [kPa]
   real(wp), parameter :: PI      = acos(-1.0_wp)
   integer,  parameter :: MAX_INIT_ITERS = 200         !! Iterations for the initial p_i
   real(wp), parameter :: INIT_TOL       = 1.0e-14_wp  !! Relative change of p_i to stop at [-]

contains

   ! ---------------------------------------------------------------------------
   ! Yield function and flow direction
   ! ---------------------------------------------------------------------------

   pure function norsand_yield_fn(params, state, sig) result(F)
      type(norsand_params_t), intent(in) :: params
      type(norsand_state_t),  intent(in) :: state
      real(wp),               intent(in) :: sig(6)
      real(wp) :: F

      real(wp) :: p, q, lode

      call calc_sig_inv(sig, p, q, lode)

      ! No surface without compression or before p_i is set: the limit of F as p -> 0
      if (p > -P_TINY .or. state%p_i > -P_TINY) then
         F = q
         return
      end if

      F = q + p * norsand_M_theta(params, lode) * image_factor(params, state%psi_i) &
              * (1.0_wp + log(state%p_i / p))
   end function norsand_yield_fn

   pure function norsand_flow_rule(params, state, sig) result(dF_by_dsig)
      !! dF/dsig
      type(norsand_params_t), intent(in) :: params
      type(norsand_state_t),  intent(in) :: state
      real(wp),               intent(in) :: sig(6)
      real(wp) :: dF_by_dsig(6)

      real(wp) :: p, q, lode, dev(6), image, dF_dp, dF_dlode

      call calc_sig_inv(sig, p, q, lode)
      dev        = calc_dev_stress(sig, p)
      dF_by_dsig = safe_dq_by_dsig(dev, q)
      if (p > -P_TINY .or. state%p_i > -P_TINY) return

      image    = image_factor(params, state%psi_i)
      dF_dp    = norsand_M_theta(params, lode) * image * log(state%p_i / p)
      dF_dlode = p * (1.0_wp + log(state%p_i / p)) * image * dM_by_dlode(params, lode)

      dF_by_dsig = dF_by_dsig + dF_dp * calc_dp_by_dsig() &
                 + dF_dlode * safe_dlode_by_dsig(dev, q, lode)
   end function norsand_flow_rule

   pure function norsand_plastic_potential(params, state, sig) result(dg_by_dsig)
      !! Flow direction: dF/dsig without the Lode angle term (file header).
      type(norsand_params_t), intent(in) :: params
      type(norsand_state_t),  intent(in) :: state
      real(wp),               intent(in) :: sig(6)
      real(wp) :: dg_by_dsig(6)

      real(wp) :: p, q, lode

      call calc_sig_inv(sig, p, q, lode)
      dg_by_dsig = safe_dq_by_dsig(calc_dev_stress(sig, p), q)
      if (p > -P_TINY .or. state%p_i > -P_TINY) return

      dg_by_dsig = dg_by_dsig + norsand_M_theta(params, lode) * image_factor(params, state%psi_i) &
                                * log(state%p_i / p) * calc_dp_by_dsig()
   end function norsand_plastic_potential

   ! ---------------------------------------------------------------------------
   ! Stress-dependent state: moduli, p, M(theta), and p_i the first time
   ! ---------------------------------------------------------------------------

   pure subroutine norsand_pre_step(params, state, sig)
      type(norsand_params_t), intent(in)    :: params
      type(norsand_state_t),  intent(inout) :: state
      real(wp),               intent(in)    :: sig(6)

      real(wp) :: p, q, lode

      call calc_sig_inv(sig, p, q, lode)
      state%p       = p
      state%M_theta = norsand_M_theta(params, lode)

      state%G = params%G_0
      if (p < -P_TINY) state%G = params%G_0 * (-p / params%p_ref)**params%nG
      state%K = calc_K_from_G_nu(state%G, params%nu)

      if (state%p_i > -P_TINY .and. p < -P_TINY) call set_initial_image(params, state, p, q)
   end subroutine norsand_pre_step

   pure subroutine set_initial_image(params, state, p, q)
      !! p_i that puts the current stress on the yield surface, times R. F = 0 gives
      !! p_i = p exp(q/(-p M_i) - 1); M_i depends on p_i through psi_i, so iterate.
      type(norsand_params_t), intent(in)    :: params
      type(norsand_state_t),  intent(inout) :: state
      real(wp),               intent(in)    :: p, q

      real(wp) :: p_i, p_i_old, M_i
      integer  :: iter

      if (state%e <= 0.0_wp) state%e = params%e_o   ! STATEV of zeros

      p_i = p * exp(-1.0_wp)
      do iter = 1, MAX_INIT_ITERS
         p_i_old = p_i
         M_i     = state%M_theta * image_factor(params, image_psi(params, state%e, p_i))
         p_i     = p * exp(q / (-p * M_i) - 1.0_wp)
         if (abs(p_i - p_i_old) <= INIT_TOL * abs(p_i)) exit
      end do

      state%p_i   = params%R * p_i
      state%psi_i = image_psi(params, state%e, state%p_i)
   end subroutine set_initial_image

   pure function norsand_elastic_stiffness(state) result(stiff_e)
      type(norsand_state_t), intent(in) :: state
      real(wp) :: stiff_e(6,6)
      stiff_e = calc_stiffness_GK(state%G, state%K)
   end function norsand_elastic_stiffness

   ! ---------------------------------------------------------------------------
   ! Hardening
   ! ---------------------------------------------------------------------------

   pure subroutine norsand_update_hardening(params, state, deps_p)
      type(norsand_params_t), intent(in)    :: params
      type(norsand_state_t),  intent(inout) :: state
      real(wp),               intent(in)    :: deps_p(6)

      real(wp) :: deps_p_vol, deps_p_eq

      deps_p_vol = calc_eps_vol_inv(deps_p)
      deps_p_eq  = calc_eps_q_inv(calc_dev_strain(deps_p, deps_p_vol))

      state%p_i   = min(state%p_i + image_rate(params, state) * deps_p_eq, -P_TINY)
      state%e     = state%e + (1.0_wp + state%e) * deps_p_vol
      state%psi_i = image_psi(params, state%e, state%p_i)
      state%eps_p = state%eps_p + deps_p
   end subroutine norsand_update_hardening

   pure function norsand_hardening_modulus(params, state, sig, dg_by_dsig) result(H)
      !! H = dF/dlambda at fixed stress, through p_i and through psi_i (p_i and void ratio).
      type(norsand_params_t), intent(in) :: params
      type(norsand_state_t),  intent(in) :: state
      real(wp),               intent(in) :: sig(6), dg_by_dsig(6)
      real(wp) :: H

      real(wp) :: p, q, lode, M_theta, dg_vol, dp_i, dpsi_i, dF_dp_i, dF_dpsi_i

      H = 0.0_wp
      call calc_sig_inv(sig, p, q, lode)
      if (p > -P_TINY .or. state%p_i > -P_TINY) return

      M_theta   = norsand_M_theta(params, lode)
      dF_dp_i   = p * M_theta * image_factor(params, state%psi_i) / state%p_i
      dF_dpsi_i = -p * M_theta * (1.0_wp + log(state%p_i / p)) &
                  * params%N * calc_chi_i(params) * sign(1.0_wp, state%psi_i) / params%M_tc

      dg_vol = calc_eps_vol_inv(dg_by_dsig)
      dp_i   = image_rate(params, state) * calc_eps_q_inv(calc_dev_strain(dg_by_dsig, dg_vol))
      dpsi_i = (1.0_wp + state%e) * dg_vol + params%lambda_c * dp_i / state%p_i

      H = dF_dp_i * dp_i + dF_dpsi_i * dpsi_i
   end function norsand_hardening_modulus

   pure function image_rate(params, state) result(dp_i)
      !! dp_i / deps_q^p [kPa]
      type(norsand_params_t), intent(in) :: params
      type(norsand_state_t),  intent(in) :: state
      real(wp) :: dp_i

      real(wp) :: M_i, M_itc, H_mod

      dp_i = 0.0_wp
      if (state%p > -P_TINY .or. state%p_i > -P_TINY) return

      M_i   = state%M_theta * image_factor(params, state%psi_i)
      M_itc = params%M_tc   * image_factor(params, state%psi_i)
      H_mod = params%H_0 - params%H_y * image_psi(params, state%e, state%p)   ! psi at p, not p_i

      dp_i = H_mod * state%p_i * (M_i / M_itc) * (state%p / state%p_i)**2 &
             * (exp(-calc_chi_i(params) * state%psi_i / M_itc) - state%p_i / state%p)
   end function image_rate

   ! ---------------------------------------------------------------------------
   ! Ingredients
   ! ---------------------------------------------------------------------------

   pure function norsand_M_theta(params, lode) result(M_theta)
      !! Critical stress ratio at a Lode angle: M_tc in triaxial compression (+pi/6 in this
      !! library), 3 M_tc/(3 + M_tc) in extension (-pi/6). The legacy code measures the Lode
      !! angle with the opposite sign, hence its cos(-3/2 theta + pi/4).
      type(norsand_params_t), intent(in) :: params
      real(wp),               intent(in) :: lode
      real(wp) :: M_theta
      M_theta = params%M_tc - params%M_tc**2 / (3.0_wp + params%M_tc) &
                              * cos(1.5_wp * snap_lode(lode) + PI / 4.0_wp)
   end function norsand_M_theta

   pure function dM_by_dlode(params, lode) result(dM)
      type(norsand_params_t), intent(in) :: params
      real(wp),               intent(in) :: lode
      real(wp) :: dM
      dM = 1.5_wp * params%M_tc**2 / (3.0_wp + params%M_tc) * sin(1.5_wp * lode + PI / 4.0_wp)
   end function dM_by_dlode

   pure function calc_chi_i(params) result(chi_i)
      type(norsand_params_t), intent(in) :: params
      real(wp) :: chi_i
      chi_i = params%chi_tc / (1.0_wp - params%lambda_c * params%chi_tc / params%M_tc)
   end function calc_chi_i

   pure function image_factor(params, psi_i) result(factor)
      !! M_i / M(theta)
      type(norsand_params_t), intent(in) :: params
      real(wp),               intent(in) :: psi_i
      real(wp) :: factor
      factor = 1.0_wp - params%N * calc_chi_i(params) * abs(psi_i) / params%M_tc
   end function image_factor

   pure function image_psi(params, e, p) result(psi)
      !! State parameter: void ratio minus the critical one at mean stress p < 0
      type(norsand_params_t), intent(in) :: params
      real(wp),               intent(in) :: e, p
      real(wp) :: psi
      psi = e - params%Gamma + params%lambda_c * log(-p)
   end function image_psi

   ! ===========================================================================
   ! State and PROPS / STATEV. PROPS 1-13 in the order of norsand_params_t; optional
   ! 14: yield tolerance [kPa], 15: substep attempts (0 or absent: default).
   ! ===========================================================================

   pure function norsand_initial_state(params) result(state)
      !! Void ratio e_o, no plastic strain. p_i depends on the initial stress, so it is
      !! left at 0 and set by the first norsand_pre_step in compression.
      type(norsand_params_t), intent(in) :: params
      type(norsand_state_t) :: state

      state%G       = params%G_0
      state%K       = calc_K_from_G_nu(params%G_0, params%nu)
      state%p       = 0.0_wp
      state%M_theta = params%M_tc
      state%e       = params%e_o
      state%psi_i   = 0.0_wp
      state%p_i     = 0.0_wp
      state%eps_p   = 0.0_wp
   end function norsand_initial_state

   pure function norsand_params_from_props(props) result(params)
      real(wp), intent(in) :: props(:)
      type(norsand_params_t) :: params
      params = norsand_params_t(G_0=props(1), p_ref=props(2), nG=props(3), nu=props(4), e_o=props(5), &
                                Gamma=props(6), lambda_c=props(7), R=props(8), M_tc=props(9), &
                                N=props(10), chi_tc=props(11), H_0=props(12), H_y=props(13))
   end function norsand_params_from_props

   pure function norsand_iparams_from_props(props) result(iparams)
      real(wp), intent(in) :: props(:)
      type(integrator_params_t) :: iparams
      if (size(props) >= 14) then
         if (props(14) > 0.0_wp) iparams%ftol = props(14)
      end if
      if (size(props) >= 15) then
         if (props(15) > 0.0_wp) iparams%max_substeps = nint(props(15))
      end if
   end function norsand_iparams_from_props

   pure function norsand_state_from_statev(statev) result(state)
      real(wp), intent(in) :: statev(:)
      type(norsand_state_t) :: state
      state%G       = statev(1)
      state%K       = statev(2)
      state%p       = statev(3)
      state%M_theta = statev(4)
      state%e       = statev(5)
      state%psi_i   = statev(6)
      state%p_i     = statev(7)
      state%eps_p   = statev(8:13)
   end function norsand_state_from_statev

   pure function norsand_statev_from_state(state) result(statev)
      type(norsand_state_t), intent(in) :: state
      real(wp) :: statev(NORSAND_NSTATEV)
      statev = [state%G, state%K, state%p, state%M_theta, state%e, state%psi_i, state%p_i, state%eps_p]
   end function norsand_statev_from_state

end module mod_norsand_functions
