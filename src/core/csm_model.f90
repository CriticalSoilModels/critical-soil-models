! Abstract base type for all constitutive soil models.
! Every concrete model (MCSS, NorSand, MC-SR, etc.) extends this type
! and implements the nine deferred procedures. elastoplastic_tangent is
! implemented once here from those procedures; a model may override it.

module mod_csm_model
   use mod_csm_kinds,   only: wp
   use mod_csm_tangent, only: continuum_tangent
   use stdlib_logger,   only: global_logger
   implicit none

   integer, parameter :: STATE_NAME_LEN = 16   !! Length of each name returned by state_names

   ! ---------------------------------------------------------------------------
   ! Abstract base type
   ! ---------------------------------------------------------------------------
   ! Every procedure is pure, except elastoplastic_tangent, which can log a warning. So the
   ! integrators can be pure as well, and run inside do concurrent.
   !
   ! Neither stress nor state is stored here: both are passed explicitly.
   !
   ! A model holds parameters only and is never changed by a stress update. The state
   ! variables of a material point are an argument, a flat array of n_state() numbers
   ! owned by the caller (one column per particle in an MPM code, STATEV in a UMAT).
   ! What each number means is known only inside the model; the integrators copy the
   ! array to undo a trial step, without knowing its contents.

   type, abstract :: csm_model_t
   contains
      procedure(yield_fn_iface),    deferred :: yield_fn
      procedure(flow_rule_iface),   deferred :: flow_rule
      procedure(plastic_pot_iface), deferred :: plastic_potential
      procedure(harden_iface),      deferred :: update_hardening
      procedure(stiffness_iface),   deferred :: elastic_stiffness
      procedure(harden_mod_iface),   deferred :: hardening_modulus
      procedure(n_state_iface),       deferred :: n_state
      procedure(initial_state_iface), deferred :: initial_state
      procedure(state_names_iface),   deferred :: state_names
      procedure :: pre_step              => csm_pre_step
      procedure :: elastoplastic_tangent => csm_elastoplastic_tangent
   end type csm_model_t

   ! ---------------------------------------------------------------------------
   ! Abstract interfaces — defines the contract every model must satisfy
   ! ---------------------------------------------------------------------------

   abstract interface

      ! F = model%yield_fn(sig, state)
      ! Returns scalar yield function value. F < 0 = elastic, F = 0 = on surface.
      pure function yield_fn_iface(self, sig, state) result(F)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp), intent(in) :: sig(6)     ! internal Voigt convention
         real(wp), intent(in) :: state(:)   ! n_state() values
         real(wp) :: F
      end function yield_fn_iface

      ! dF_by_dsig = model%flow_rule(sig, state)
      ! Gradient of the yield surface — used for the consistency condition.
      pure function flow_rule_iface(self, sig, state) result(dF_by_dsig)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp), intent(in) :: sig(6)
         real(wp), intent(in) :: state(:)   ! n_state() values
         real(wp) :: dF_by_dsig(6)
      end function flow_rule_iface

      ! dg_plas_by_dsig = model%plastic_potential(sig, state)
      ! Flow direction. For associated flow: identical to flow_rule.
      ! For non-associated flow (e.g. MC): uses dilation angle instead of friction angle.
      pure function plastic_pot_iface(self, sig, state) result(dg_plas_by_dsig)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp), intent(in) :: sig(6)
         real(wp), intent(in) :: state(:)   ! n_state() values
         real(wp) :: dg_plas_by_dsig(6)
      end function plastic_pot_iface

      ! call model%update_hardening(state, deps_p)
      ! Updates all internal state variables given a plastic strain increment.
      ! This is the only place state changes during stress integration.
      pure subroutine harden_iface(self, state, deps_p)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp), intent(inout) :: state(:)   ! n_state() values
         real(wp), intent(in)    :: deps_p(6)
      end subroutine harden_iface

      ! stiff_e = model%elastic_stiffness(state)
      ! Returns the 6x6 elastic stiffness matrix.
      ! For models with pressure-dependent stiffness this uses current state.
      pure function stiffness_iface(self, state) result(stiff_e)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp), intent(in) :: state(:)   ! n_state() values
         real(wp) :: stiff_e(6,6)
      end function stiffness_iface

      ! n = model%n_state()
      ! Number of state variables per material point; 0 for a model with no state.
      pure function n_state_iface(self) result(n)
         import :: csm_model_t
         class(csm_model_t), intent(in) :: self
         integer :: n
      end function n_state_iface

      ! call model%initial_state(state)
      ! State of a virgin material point. Zeros are not a valid start for every model.
      pure subroutine initial_state_iface(self, state)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in)  :: self
         real(wp),           intent(out) :: state(:)   ! n_state() values
      end subroutine initial_state_iface

      ! H = model%hardening_modulus(sig, state, dg_by_dsig)
      ! Returns the hardening modulus H = ∂F/∂κ · dκ/dλ for the consistency condition.
      ! H > 0 for softening (yield surface shrinks), H < 0 for hardening (yield expands),
      ! H = 0 for perfectly plastic models.
      ! dg_by_dsig is the plastic flow direction (dG/dσ); needed to compute deps_p_eq/dλ.
      pure function harden_mod_iface(self, sig, state, dg_by_dsig) result(H)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp),           intent(in) :: sig(6), dg_by_dsig(6)
         real(wp),           intent(in) :: state(:)   ! n_state() values
         real(wp) :: H
      end function harden_mod_iface

      ! names = model%state_names()
      ! One name per state variable, in the order of the state array, so a
      ! caller can label state values without knowing the layout (column headers).
      ! Empty for a model with no state.
      pure function state_names_iface(self) result(names)
         import :: csm_model_t, STATE_NAME_LEN
         class(csm_model_t), intent(in) :: self
         character(len=STATE_NAME_LEN), allocatable :: names(:)
      end function state_names_iface

   end interface

contains

   pure subroutine csm_pre_step(self, state, sig)
      !! Bring the state variables that depend on the current stress up to date, e.g.
      !! pressure-dependent moduli. The integrators call it before elastic_stiffness and
      !! update_hardening, whenever the stress has changed. Default: nothing to do.
      class(csm_model_t), intent(in)    :: self
      real(wp),           intent(inout) :: state(:)   !! n_state() values
      real(wp),           intent(in)    :: sig(6)     !! Current stress [kPa]
   end subroutine csm_pre_step

   subroutine csm_elastoplastic_tangent(self, sig, state, ftol, stiff_ep)
      !! Continuum elastoplastic tangent at the current stress and state, for a
      !! Newton solver. Call after integrating the increment, with the end stress.
      !!
      !! Inside the surface (F < -ftol): the elastic stiffness. On the surface: D_ep
      !! from continuum_tangent; if that is singular (n.D_e.m - H not positive), the
      !! elastic stiffness and a logged warning.
      class(csm_model_t), intent(in)  :: self
      real(wp),           intent(in)  :: sig(6)        !! End-of-increment stress [kPa]
      real(wp),           intent(in)  :: state(:)      !! End-of-increment state, n_state() values
      real(wp),           intent(in)  :: ftol          !! Yield tolerance, as given to the integrator [kPa]
      real(wp),           intent(out) :: stiff_ep(6,6) !! Tangent d(sig)/d(eps) [kPa]

      real(wp) :: stiff_e(6,6), n_vec(6), m_vec(6), H
      real(wp) :: q(size(state))   ! state brought up to date with sig
      logical  :: is_singular

      q = state
      call self%pre_step(q, sig)

      stiff_e = self%elastic_stiffness(q)
      if (self%yield_fn(sig, q) < -ftol) then
         stiff_ep = stiff_e
         return
      end if

      n_vec = self%flow_rule(sig, q)
      m_vec = self%plastic_potential(sig, q)
      H     = self%hardening_modulus(sig, q, m_vec)
      call continuum_tangent(stiff_e, n_vec, m_vec, H, stiff_ep, is_singular)

      if (is_singular) then
         call global_logger%log_warning("singular elastoplastic tangent (n.De.m - H <= 0); " // &
                                        "returning the elastic stiffness", &
                                        module="mod_csm_model", procedure="elastoplastic_tangent")
      end if
   end subroutine csm_elastoplastic_tangent

end module mod_csm_model
