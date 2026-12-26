! Mohr-Coulomb with strain-rate effects: concrete implementation of csm_model_t.
! The equations are in mod_mcsr_functions (pure); these are thin wrappers.

module mod_mcsr_model
   use mod_csm_kinds,         only: wp
   use mod_csm_model,         only: csm_model_t, STATE_NAME_LEN
   use mod_integrator_params, only: integrator_params_t
   use mod_mcsr_types,      only: mcsr_params_t, mcsr_state_t, MCSR_STATE_NAMES
   use mod_mcsr_functions,  only: mcsr_yield_fn, mcsr_flow_rule, mcsr_elastic_stiffness, &
                                    mcsr_update_hardening, mcsr_hardening_modulus, mcsr_initial_state, &
                                    mcsr_plastic_potential, mcsr_update_rate, &
                                    mcsr_params_from_props, mcsr_iparams_from_props, &
                                    mcsr_state_from_statev, mcsr_statev_from_state, MCSR_NSTATEV
   implicit none
   private

   public :: mcsr_model_t, mcsr_from_props

   type, extends(csm_model_t) :: mcsr_model_t
      type(mcsr_params_t)     :: params   !! Fixed model parameters
      type(integrator_params_t) :: iparams  !! Integrator settings from PROPS (used by the UMAT only)
   contains
      procedure :: yield_fn          => mcsr_yield_fn_method
      procedure :: flow_rule         => mcsr_flow_rule_method
      procedure :: plastic_potential => mcsr_plastic_potential_method
      procedure :: update_hardening  => mcsr_update_hardening_method
      procedure :: elastic_stiffness => mcsr_elastic_stiffness_method
      procedure :: hardening_modulus => mcsr_hardening_modulus_method
      procedure :: n_state           => mcsr_n_state
      procedure :: initial_state     => mcsr_initial_state_method
      procedure :: state_names       => mcsr_state_names_method
      procedure :: update_rate       => mcsr_update_rate_method
   end type mcsr_model_t

contains

   function mcsr_from_props(props) result(model)
      !! Model from PROPS (layout: mod_mcsr_functions)
      real(wp), intent(in) :: props(:)
      type(mcsr_model_t) :: model
      model%params  = mcsr_params_from_props(props)
      model%iparams = mcsr_iparams_from_props(props)
   end function mcsr_from_props

   pure function mcsr_yield_fn_method(self, sig, state) result(F)
      class(mcsr_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: F
      F = mcsr_yield_fn(self%params, mcsr_state_from_statev(state), sig)
   end function mcsr_yield_fn_method

   pure function mcsr_flow_rule_method(self, sig, state) result(dF_by_dsig)
      class(mcsr_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: dF_by_dsig(6)
      dF_by_dsig = mcsr_flow_rule(self%params, mcsr_state_from_statev(state), sig)
   end function mcsr_flow_rule_method

   pure function mcsr_plastic_potential_method(self, sig, state) result(dg_by_dsig)
      class(mcsr_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: dg_by_dsig(6)
      dg_by_dsig = mcsr_plastic_potential(mcsr_state_from_statev(state), sig)
   end function mcsr_plastic_potential_method

   pure subroutine mcsr_update_hardening_method(self, state, deps_p)
      class(mcsr_model_t), intent(in) :: self
      real(wp), intent(inout) :: state(:)
      real(wp), intent(in)    :: deps_p(6)

      type(mcsr_state_t) :: named

      named = mcsr_state_from_statev(state)
      call mcsr_update_hardening(self%params, named, deps_p)
      state = mcsr_statev_from_state(named)
   end subroutine mcsr_update_hardening_method

   pure subroutine mcsr_update_rate_method(self, state, sig, deps, dt)
      !! Call once per increment, before integrate_stress. Not part of csm_model_t: only
      !! this model needs the time increment.
      class(mcsr_model_t), intent(in) :: self
      real(wp), intent(inout) :: state(:)
      real(wp), intent(in)    :: sig(6), deps(6), dt

      type(mcsr_state_t) :: named

      named = mcsr_state_from_statev(state)
      call mcsr_update_rate(self%params, named, sig, deps, dt)
      state = mcsr_statev_from_state(named)
   end subroutine mcsr_update_rate_method

   pure function mcsr_elastic_stiffness_method(self, state) result(stiff_e)
      class(mcsr_model_t), intent(in) :: self
      real(wp), intent(in) :: state(:)
      real(wp) :: stiff_e(6,6)
      stiff_e = mcsr_elastic_stiffness(mcsr_state_from_statev(state))
   end function mcsr_elastic_stiffness_method

   pure function mcsr_hardening_modulus_method(self, sig, state, dg_by_dsig) result(H)
      class(mcsr_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:), dg_by_dsig(6)
      real(wp) :: H
      H = mcsr_hardening_modulus(self%params, mcsr_state_from_statev(state), sig, dg_by_dsig)
   end function mcsr_hardening_modulus_method

   pure function mcsr_n_state(self) result(n)
      class(mcsr_model_t), intent(in) :: self
      integer :: n
      n = MCSR_NSTATEV
   end function mcsr_n_state

   pure subroutine mcsr_initial_state_method(self, state)
      class(mcsr_model_t), intent(in)  :: self
      real(wp),            intent(out) :: state(:)
      state = mcsr_statev_from_state(mcsr_initial_state(self%params))
   end subroutine mcsr_initial_state_method

   pure function mcsr_state_names_method(self) result(names)
      class(mcsr_model_t), intent(in) :: self
      character(len=STATE_NAME_LEN), allocatable :: names(:)
      names = MCSR_STATE_NAMES
   end function mcsr_state_names_method

end module mod_mcsr_model
