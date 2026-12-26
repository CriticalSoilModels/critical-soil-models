! Mohr-Coulomb with strain-rate effects (MCSR): pure functions on plain data
! (compression negative). Zambrano-Cruzatty, Yerro & Macedo, doi 10.1680/jgeot.21.00192.
!
!    F = q + p (M(theta) - D (1 - N)),   M = M_tc (1 + 0.25 cos(3/2 theta + pi/4)^1.2)
!    G = -D p + q                                        flow direction, no Lode term
!    D = h D_min* e exp(1 - h e),   e = accumulated equivalent plastic strain
!
! Strain rate enters once per increment, through mcsr_update_rate, which must be called
! before integrate_stress: G, K and D_min* scale with powers of I / I_0.
!
! NOT COMPLETE (notes/theory_manual.typ, MCSR chapter): the viscous terms inside the plastic
! multiplier (both formulations in the original code) are not here, I_coeff is not
! dimensionless, and there is no treatment of tensile mean stress.

module mod_mcsr_functions
   use mod_csm_kinds,          only: wp
   use mod_mcsr_types,         only: mcsr_params_t, mcsr_state_t
   use mod_integrator_params,  only: integrator_params_t
   use mod_elastic_utils,      only: calc_stiffness_GK, calc_K_from_G_nu
   use mod_stress_invariants,  only: calc_sig_inv, calc_p_inv
   use mod_stress_invar_deriv, only: calc_dp_by_dsig
   use mod_voigt_utils,        only: calc_dev_stress
   use mod_strain_invariants,  only: calc_eps_vol_inv, calc_dev_strain, calc_eps_q_inv
   use mod_lode_gradient,      only: safe_dq_by_dsig, safe_dlode_by_dsig
   implicit none
   private

   public :: mcsr_yield_fn, mcsr_flow_rule, mcsr_plastic_potential, mcsr_elastic_stiffness
   public :: mcsr_update_hardening, mcsr_hardening_modulus, mcsr_update_rate
   public :: mcsr_initial_state, mcsr_M_theta
   ! PROPS / STATEV conversions (index layout lives only here)
   public :: MCSR_NPROPS, MCSR_NSTATEV
   public :: mcsr_params_from_props, mcsr_iparams_from_props
   public :: mcsr_state_from_statev, mcsr_statev_from_state

   integer, parameter :: MCSR_NPROPS  = 18  !! PROPS length
   integer, parameter :: MCSR_NSTATEV = 13  !! STATEV length (= MCSR_STATE_NAMES)

   real(wp), parameter :: PI          = acos(-1.0_wp)
   real(wp), parameter :: P_MIN       = 1.0_wp      !! Smallest |p| used in I_coeff [kPa]
   real(wp), parameter :: I_0_DEFAULT = 2.5e-5_wp   !! Used when PROPS(12) = 0 (original code)

contains

   ! ---------------------------------------------------------------------------
   ! Yield function and flow direction
   ! ---------------------------------------------------------------------------

   pure function mcsr_yield_fn(params, state, sig) result(F)
      type(mcsr_params_t), intent(in) :: params
      type(mcsr_state_t),  intent(in) :: state
      real(wp),            intent(in) :: sig(6)
      real(wp) :: F

      real(wp) :: p, q, lode

      call calc_sig_inv(sig, p, q, lode)
      F = q + p * (mcsr_M_theta(params, lode) - state%dilation * (1.0_wp - params%N))
   end function mcsr_yield_fn

   pure function mcsr_flow_rule(params, state, sig) result(dF_by_dsig)
      type(mcsr_params_t), intent(in) :: params
      type(mcsr_state_t),  intent(in) :: state
      real(wp),            intent(in) :: sig(6)
      real(wp) :: dF_by_dsig(6)

      real(wp) :: p, q, lode, dev(6), eta_y

      call calc_sig_inv(sig, p, q, lode)
      dev   = calc_dev_stress(sig, p)
      eta_y = mcsr_M_theta(params, lode) - state%dilation * (1.0_wp - params%N)

      dF_by_dsig = safe_dq_by_dsig(dev, q) + eta_y * calc_dp_by_dsig() &
                 + p * dM_by_dlode(params, lode) * safe_dlode_by_dsig(dev, q, lode)
   end function mcsr_flow_rule

   pure function mcsr_plastic_potential(state, sig) result(dg_by_dsig)
      type(mcsr_state_t), intent(in) :: state
      real(wp),           intent(in) :: sig(6)
      real(wp) :: dg_by_dsig(6)

      real(wp) :: p, q, lode

      call calc_sig_inv(sig, p, q, lode)
      dg_by_dsig = safe_dq_by_dsig(calc_dev_stress(sig, p), q) - state%dilation * calc_dp_by_dsig()
   end function mcsr_plastic_potential

   pure function mcsr_M_theta(params, lode) result(M_theta)
      !! As in the original code: M_tc in triaxial compression (+pi/6), but 1.25 M_tc in
      !! extension (-pi/6). Extension being the stronger side needs checking with the paper.
      type(mcsr_params_t), intent(in) :: params
      real(wp),            intent(in) :: lode
      real(wp) :: M_theta
      M_theta = params%M_tc * (1.0_wp + 0.25_wp * lode_cos(lode)**1.2_wp)
   end function mcsr_M_theta

   pure function dM_by_dlode(params, lode) result(dM)
      type(mcsr_params_t), intent(in) :: params
      real(wp),            intent(in) :: lode
      real(wp) :: dM
      dM = -0.45_wp * params%M_tc * lode_cos(lode)**0.2_wp * sin(1.5_wp * lode + PI / 4.0_wp)
   end function dM_by_dlode

   pure function lode_cos(lode) result(c)
      !! Zero in triaxial compression; rounding must not make it negative (it is raised to a power)
      real(wp), intent(in) :: lode
      real(wp) :: c
      c = max(cos(1.5_wp * lode + PI / 4.0_wp), 0.0_wp)
   end function lode_cos

   pure function mcsr_elastic_stiffness(state) result(stiff_e)
      type(mcsr_state_t), intent(in) :: state
      real(wp) :: stiff_e(6,6)
      stiff_e = calc_stiffness_GK(state%G, state%K)
   end function mcsr_elastic_stiffness

   ! ---------------------------------------------------------------------------
   ! Hardening: the dilatancy follows the accumulated plastic strain
   ! ---------------------------------------------------------------------------

   pure subroutine mcsr_update_hardening(params, state, deps_p)
      type(mcsr_params_t), intent(in)    :: params
      type(mcsr_state_t),  intent(inout) :: state
      real(wp),            intent(in)    :: deps_p(6)

      state%eps_p    = state%eps_p + deps_p
      state%eps_p_eq = state%eps_p_eq + calc_eps_q_inv(calc_dev_strain(deps_p, calc_eps_vol_inv(deps_p)))
      state%dilation = calc_dilation(params, state)
   end subroutine mcsr_update_hardening

   pure function mcsr_hardening_modulus(params, state, sig, dg_by_dsig) result(H)
      !! H = dF/dD dD/deps_p_eq deps_p_eq/dlambda
      type(mcsr_params_t), intent(in) :: params
      type(mcsr_state_t),  intent(in) :: state
      real(wp),            intent(in) :: sig(6), dg_by_dsig(6)
      real(wp) :: H

      real(wp) :: dD_deps, deps_eq_rate

      dD_deps = params%h * peak_dilation(params, state) * exp(1.0_wp - params%h * state%eps_p_eq) &
                * (1.0_wp - params%h * state%eps_p_eq)
      deps_eq_rate = calc_eps_q_inv(calc_dev_strain(dg_by_dsig, calc_eps_vol_inv(dg_by_dsig)))

      H = -calc_p_inv(sig) * (1.0_wp - params%N) * dD_deps * deps_eq_rate
   end function mcsr_hardening_modulus

   pure function calc_dilation(params, state) result(D)
      type(mcsr_params_t), intent(in) :: params
      type(mcsr_state_t),  intent(in) :: state
      real(wp) :: D
      D = params%h * peak_dilation(params, state) * state%eps_p_eq * exp(1.0_wp - params%h * state%eps_p_eq)
   end function calc_dilation

   pure function peak_dilation(params, state) result(D_peak)
      !! D_min at the current rate
      type(mcsr_params_t), intent(in) :: params
      type(mcsr_state_t),  intent(in) :: state
      real(wp) :: D_peak
      D_peak = params%D_min * (max(state%I_coeff, params%I_0) / params%I_0)**params%alpha_D
   end function peak_dilation

   ! ---------------------------------------------------------------------------
   ! Strain rate: once per increment, before integrate_stress
   ! ---------------------------------------------------------------------------

   pure subroutine mcsr_update_rate(params, state, sig, deps, dt)
      !! Set I_coeff from the strain rate deps/dt, and scale G, K and the dilatancy with it.
      !! I_coeff is never below I_0, so slow loading, or dt = 0, gives the unscaled values.
      type(mcsr_params_t), intent(in)    :: params
      type(mcsr_state_t),  intent(inout) :: state
      real(wp),            intent(in)    :: sig(6)    !! Stress at the start of the increment [kPa]
      real(wp),            intent(in)    :: deps(6)   !! Strain increment [-]
      real(wp),            intent(in)    :: dt        !! Time increment [s]

      real(wp) :: rate, ratio, n_avg

      rate = 0.0_wp
      if (dt > 0.0_wp) rate = calc_eps_q_inv(calc_dev_strain(deps, calc_eps_vol_inv(deps))) / dt

      if (params%smooth .and. params%n_smooth > 1) then
         ! Running average, as in the original code: once full, drop one mean value
         n_avg = real(params%n_smooth, wp)
         state%n_rate = min(state%n_rate + 1.0_wp, n_avg)
         if (state%n_rate >= n_avg) state%sum_rate = state%sum_rate * (1.0_wp - 1.0_wp / n_avg)
         state%sum_rate = state%sum_rate + rate
         rate = state%sum_rate / state%n_rate
      end if

      ! TODO: not dimensionless ([mm/s/sqrt(kPa)]); compared with a reference strain rate [1/s]
      state%I_coeff = max(params%D_part * rate * sqrt(params%G_s / max(abs(calc_p_inv(sig)), P_MIN)), &
                          params%I_0)

      ratio          = state%I_coeff / params%I_0
      state%G        = params%G_0 * ratio**params%alpha_G
      state%K        = calc_K_from_G_nu(state%G, params%nu) * ratio**params%alpha_K
      state%dilation = calc_dilation(params, state)
   end subroutine mcsr_update_rate

   ! ===========================================================================
   ! State and PROPS / STATEV. PROPS (order of the original code):
   !   1-12: G_0, nu, M_tc, N, D_min, h, alpha_G, alpha_K, alpha_D, D_part, G_s, I_0
   !   13: smooth (0/1), 14: n_smooth, 16: yield tolerance [kPa], 17: substep attempts
   !   15, 18: chose the viscous formulation and the integrator; not used here
   ! ===========================================================================

   pure function mcsr_initial_state(params) result(state)
      type(mcsr_params_t), intent(in) :: params
      type(mcsr_state_t) :: state
      state%G        = params%G_0
      state%K        = calc_K_from_G_nu(params%G_0, params%nu)
      state%dilation = 0.0_wp
      state%I_coeff  = params%I_0
      state%eps_p_eq = 0.0_wp
      state%eps_p    = 0.0_wp
      state%n_rate   = 0.0_wp
      state%sum_rate = 0.0_wp
   end function mcsr_initial_state

   pure function mcsr_params_from_props(props) result(params)
      real(wp), intent(in) :: props(:)
      type(mcsr_params_t) :: params
      params = mcsr_params_t(G_0=props(1), nu=props(2), M_tc=props(3), N=props(4), D_min=props(5), &
                             h=props(6), alpha_G=props(7), alpha_K=props(8), alpha_D=props(9), &
                             D_part=props(10), G_s=props(11), I_0=props(12), &
                             smooth=props(13) > 0.5_wp, n_smooth=nint(props(14)))
      ! Defaults of the original code
      if (params%I_0 <= 0.0_wp) params%I_0 = I_0_DEFAULT
      if (params%alpha_G > 0.0_wp) then
         if (params%alpha_K == 0.0_wp) params%alpha_K = 2.5_wp * params%alpha_G
         if (params%alpha_D == 0.0_wp) params%alpha_D = params%alpha_G
      end if
   end function mcsr_params_from_props

   pure function mcsr_iparams_from_props(props) result(iparams)
      real(wp), intent(in) :: props(:)
      type(integrator_params_t) :: iparams
      if (props(16) > 0.0_wp) iparams%ftol         = props(16)
      if (props(17) > 0.0_wp) iparams%max_substeps = nint(props(17))
   end function mcsr_iparams_from_props

   pure function mcsr_state_from_statev(statev) result(state)
      real(wp), intent(in) :: statev(:)
      type(mcsr_state_t) :: state
      state%G        = statev(1)
      state%K        = statev(2)
      state%dilation = statev(3)
      state%I_coeff  = statev(4)
      state%eps_p_eq = statev(5)
      state%eps_p    = statev(6:11)
      state%n_rate   = statev(12)
      state%sum_rate = statev(13)
   end function mcsr_state_from_statev

   pure function mcsr_statev_from_state(state) result(statev)
      type(mcsr_state_t), intent(in) :: state
      real(wp) :: statev(MCSR_NSTATEV)
      statev = [state%G, state%K, state%dilation, state%I_coeff, state%eps_p_eq, state%eps_p, &
                state%n_rate, state%sum_rate]
   end function mcsr_statev_from_state

end module mod_mcsr_functions
