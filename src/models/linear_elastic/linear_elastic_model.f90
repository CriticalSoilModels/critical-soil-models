! Linear elastic model — simplest concrete implementation of csm_model_t.
! No yield surface, no state variables. Always elastic.
! Used to validate the abstract base + integrator stack end-to-end.
!
! All constitutive math lives in mod_le_functions (pure, GPU-callable).
! The deferred procedure implementations here are thin wrappers only.
!
! PROPS layout:
!   1: G   shear modulus [kPa]
!   2: nu  Poisson's ratio [-]

module mod_linear_elastic_model
   use mod_csm_kinds,    only: wp
   use mod_csm_model,    only: csm_model_t, STATE_NAME_LEN
   use mod_le_types,     only: le_params_t, le_state_t
   use mod_le_functions, only: le_yield_fn, le_flow_rule, le_plastic_potential, &
                                le_elastic_stiffness, le_check_params
   implicit none
   private
   public :: linear_elastic_model_t, linear_elastic_model, le_from_props

   type(le_state_t), parameter :: NO_STATE = le_state_t()   !! For the (params, state, ...) signatures

   type, extends(csm_model_t) :: linear_elastic_model_t
      type(le_params_t) :: params
   contains
      procedure :: yield_fn          => le_yield_fn_method
      procedure :: flow_rule         => le_flow_rule_method
      procedure :: plastic_potential => le_plastic_potential_method
      procedure :: update_hardening  => le_update_hardening_method
      procedure :: elastic_stiffness => le_elastic_stiffness_method
      procedure :: n_state            => le_n_state
      procedure :: initial_state      => le_initial_state
      procedure :: hardening_modulus  => le_hardening_modulus
      procedure :: state_names        => le_state_names
   end type linear_elastic_model_t

contains

   function linear_elastic_model(G, nu) result(model)
      !! One-step initialisation, e.g. model = linear_elastic_model(G=10000.0_wp, nu=0.3_wp).
      !! Stops with a message if le_check_params rejects the parameters.
      real(wp), intent(in) :: G    !! Shear modulus [kPa]
      real(wp), intent(in) :: nu   !! Poisson's ratio [-]
      type(linear_elastic_model_t) :: model

      character(len=:), allocatable :: message

      model%params = le_params_t(G=G, nu=nu)
      message = le_check_params(model%params)
      if (len(message) > 0) error stop "linear_elastic_model: " // message
   end function linear_elastic_model

   function le_from_props(props) result(model)
      real(wp), intent(in) :: props(:)
      type(linear_elastic_model_t) :: model
      model%params%G  = props(1)
      model%params%nu = props(2)
   end function le_from_props

   ! --- Thin wrappers around pure functions ---

   pure function le_yield_fn_method(self, sig, state) result(F)
      class(linear_elastic_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: F
      F = le_yield_fn(self%params, NO_STATE, sig)
   end function le_yield_fn_method

   pure function le_flow_rule_method(self, sig, state) result(dF_by_dsig)
      class(linear_elastic_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: dF_by_dsig(6)
      dF_by_dsig = le_flow_rule(self%params, NO_STATE, sig)
   end function le_flow_rule_method

   pure function le_plastic_potential_method(self, sig, state) result(dG_by_dsig)
      class(linear_elastic_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:)
      real(wp) :: dG_by_dsig(6)
      dG_by_dsig = le_plastic_potential(self%params, NO_STATE, sig)
   end function le_plastic_potential_method

   pure subroutine le_update_hardening_method(self, state, deps_p)
      !! Nothing hardens: there is no state.
      class(linear_elastic_model_t), intent(in) :: self
      real(wp), intent(inout) :: state(:)
      real(wp), intent(in)    :: deps_p(6)
   end subroutine le_update_hardening_method

   pure function le_elastic_stiffness_method(self, state) result(stiff_e)
      class(linear_elastic_model_t), intent(in) :: self
      real(wp), intent(in) :: state(:)
      real(wp) :: stiff_e(6,6)
      stiff_e = le_elastic_stiffness(self%params, NO_STATE)
   end function le_elastic_stiffness_method

   pure function le_hardening_modulus(self, sig, state, dg_by_dsig) result(H)
      !! Perfectly plastic — yield surface never moves, H = 0.
      class(linear_elastic_model_t), intent(in) :: self
      real(wp), intent(in) :: sig(6), state(:), dg_by_dsig(6)
      real(wp) :: H
      H = 0.0_wp
   end function le_hardening_modulus

   pure function le_n_state(self) result(n)
      class(linear_elastic_model_t), intent(in) :: self
      integer :: n
      n = 0
   end function le_n_state

   pure subroutine le_initial_state(self, state)
      !! No state: nothing to set.
      class(linear_elastic_model_t), intent(in)  :: self
      real(wp),                      intent(out) :: state(:)
      state = 0.0_wp
   end subroutine le_initial_state

   pure function le_state_names(self) result(names)
      !! No state: an empty list.
      class(linear_elastic_model_t), intent(in) :: self
      character(len=STATE_NAME_LEN), allocatable :: names(:)
      allocate(names(0))
   end function le_state_names

end module mod_linear_elastic_model
