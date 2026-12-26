! NorSand: concrete implementation of csm_model_t.
! The equations are in mod_norsand_functions (pure); these are thin wrappers.

module mod_norsand_model
   use mod_csm_kinds,         only: wp
   use mod_csm_model,         only: csm_model_t, STATE_NAME_LEN
   use mod_integrator_params, only: integrator_params_t
   use mod_norsand_types,      only: norsand_params_t, norsand_state_t, NORSAND_STATE_NAMES
   use mod_norsand_functions,  only: norsand_yield_fn, norsand_flow_rule, norsand_plastic_potential, norsand_elastic_stiffness, &
                                    norsand_update_hardening, norsand_hardening_modulus, norsand_initial_state, &
                                    norsand_pre_step, &
                                    norsand_params_from_props, norsand_iparams_from_props, &
                                    norsand_state_from_statev, norsand_statev_from_state, NORSAND_NSTATEV
   implicit none
   private

   public :: norsand_model_t, norsand_from_props

   type, extends(csm_model_t) :: norsand_model_t
      type(norsand_params_t)     :: params   !! Fixed model parameters
      type(integrator_params_t) :: iparams  !! Integrator settings from PROPS (used by the UMAT only)
   contains
      procedure :: yield_fn          => norsand_yield_fn_method
      procedure :: flow_rule         => norsand_flow_rule_method
      procedure :: plastic_potential => norsand_plastic_potential_method
      procedure :: update_hardening  => norsand_update_hardening_method
      procedure :: elastic_stiffness => norsand_elastic_stiffness_method
      procedure :: hardening_modulus => norsand_hardening_modulus_method
      procedure :: n_state           => norsand_n_state
      procedure :: initial_state     => norsand_initial_state_method
      procedure :: state_names       => norsand_state_names_method
      procedure :: pre_step          => norsand_pre_step_method
   end type norsand_model_t

contains

   function norsand_from_props(props) result(model)
      !! Model from PROPS (layout: mod_norsand_functions)
      real(wp), intent(in) :: props(:)
      type(norsand_model_t) :: model
      model%params  = norsand_params_from_props(props)
      model%iparams = norsand_iparams_from_props(props)
   end function norsand_from_props

   pure function norsand_yield_fn_method(self, sig, state) result(F)
      class(norsand_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: F
      F = norsand_yield_fn(self%params, norsand_state_from_statev(state), sig)
   end function norsand_yield_fn_method

   pure function norsand_flow_rule_method(self, sig, state) result(dF_by_dsig)
      class(norsand_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: dF_by_dsig(6)
      dF_by_dsig = norsand_flow_rule(self%params, norsand_state_from_statev(state), sig)
   end function norsand_flow_rule_method

   pure function norsand_plastic_potential_method(self, sig, state) result(dg_by_dsig)
      class(norsand_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: dg_by_dsig(6)
      dg_by_dsig = norsand_plastic_potential(self%params, norsand_state_from_statev(state), sig)
   end function norsand_plastic_potential_method

   pure subroutine norsand_update_hardening_method(self, state, deps_p)
      class(norsand_model_t), intent(in) :: self
      real(wp), intent(inout) :: state(:)
      real(wp), intent(in)    :: deps_p(6)

      type(norsand_state_t) :: named

      named = norsand_state_from_statev(state)
      call norsand_update_hardening(self%params, named, deps_p)
      state = norsand_statev_from_state(named)
   end subroutine norsand_update_hardening_method

   pure subroutine norsand_pre_step_method(self, state, sig)
      class(norsand_model_t), intent(in) :: self
      real(wp), intent(inout) :: state(:)
      real(wp), intent(in)    :: sig(6)

      type(norsand_state_t) :: named

      named = norsand_state_from_statev(state)
      call norsand_pre_step(self%params, named, sig)
      state = norsand_statev_from_state(named)
   end subroutine norsand_pre_step_method

   pure function norsand_elastic_stiffness_method(self, state) result(stiff_e)
      class(norsand_model_t), intent(in) :: self
      real(wp), intent(in) :: state(:)
      real(wp) :: stiff_e(6,6)
      stiff_e = norsand_elastic_stiffness(norsand_state_from_statev(state))
   end function norsand_elastic_stiffness_method

   pure function norsand_hardening_modulus_method(self, sig, state, dg_by_dsig) result(H)
      class(norsand_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:), dg_by_dsig(6)
      real(wp) :: H
      H = norsand_hardening_modulus(self%params, norsand_state_from_statev(state), sig, dg_by_dsig)
   end function norsand_hardening_modulus_method

   pure function norsand_n_state(self) result(n)
      class(norsand_model_t), intent(in) :: self
      integer :: n
      n = NORSAND_NSTATEV
   end function norsand_n_state

   pure subroutine norsand_initial_state_method(self, state)
      class(norsand_model_t), intent(in)  :: self
      real(wp),            intent(out) :: state(:)
      state = norsand_statev_from_state(norsand_initial_state(self%params))
   end subroutine norsand_initial_state_method

   pure function norsand_state_names_method(self) result(names)
      class(norsand_model_t), intent(in) :: self
      character(len=STATE_NAME_LEN), allocatable :: names(:)
      names = NORSAND_STATE_NAMES
   end function norsand_state_names_method

end module mod_norsand_model
