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
   ! Stress is NOT stored here — it is always passed explicitly to procedures.
   ! Params (fixed) and state (evolving) live in the concrete extended type.
   !
   ! snapshot/restore exist so the integrator can roll back state during the
   ! two-estimate substep loop without any knowledge of what state variables
   ! a given model has. Index magic lives only inside each model's snapshot
   ! and restore — never in the integrator.

   type, abstract :: csm_model_t
   contains
      procedure(yield_fn_iface),    deferred :: yield_fn
      procedure(flow_rule_iface),   deferred :: flow_rule
      procedure(plastic_pot_iface), deferred :: plastic_potential
      procedure(harden_iface),      deferred :: update_hardening
      procedure(stiffness_iface),   deferred :: elastic_stiffness
      procedure(snapshot_iface),     deferred :: snapshot
      procedure(restore_iface),      deferred :: restore
      procedure(harden_mod_iface),   deferred :: hardening_modulus
      procedure(state_names_iface),  deferred :: state_names
      procedure :: elastoplastic_tangent => csm_elastoplastic_tangent
   end type csm_model_t

   ! ---------------------------------------------------------------------------
   ! Abstract interfaces — defines the contract every model must satisfy
   ! ---------------------------------------------------------------------------

   abstract interface

      ! F = model%yield_fn(sig)
      ! Returns scalar yield function value. F < 0 = elastic, F = 0 = on surface.
      function yield_fn_iface(self, sig) result(F)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp), intent(in) :: sig(6)   ! internal Voigt convention
         real(wp) :: F
      end function yield_fn_iface

      ! dF_by_dsig = model%flow_rule(sig)
      ! Gradient of the yield surface — used for the consistency condition.
      function flow_rule_iface(self, sig) result(dF_by_dsig)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp), intent(in) :: sig(6)
         real(wp) :: dF_by_dsig(6)
      end function flow_rule_iface

      ! dg_plas_by_dsig = model%plastic_potential(sig)
      ! Flow direction. For associated flow: identical to flow_rule.
      ! For non-associated flow (e.g. MC): uses dilation angle instead of friction angle.
      function plastic_pot_iface(self, sig) result(dg_plas_by_dsig)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp), intent(in) :: sig(6)
         real(wp) :: dg_plas_by_dsig(6)
      end function plastic_pot_iface

      ! call model%update_hardening(deps_p)
      ! Updates all internal state variables given a plastic strain increment.
      ! This is the only place internal state changes during stress integration.
      subroutine harden_iface(self, deps_p)
         import :: csm_model_t, wp
         class(csm_model_t), intent(inout) :: self
         real(wp), intent(in) :: deps_p(6)
      end subroutine harden_iface

      ! stiff_e = model%elastic_stiffness()
      ! Returns the 6x6 elastic stiffness matrix.
      ! For models with pressure-dependent stiffness this uses current state.
      function stiffness_iface(self) result(stiff_e)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp) :: stiff_e(6,6)
      end function stiffness_iface

      ! call model%snapshot(saved)
      ! Serialises all state variables into a flat real array.
      ! The integrator holds this array opaquely — it does not interpret the contents.
      ! Index layout is defined only inside each model's implementation.
      subroutine snapshot_iface(self, saved)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in)               :: self
         real(wp), allocatable, intent(out)            :: saved(:)
      end subroutine snapshot_iface

      ! call model%restore(saved)
      ! Deserialises state from a flat array previously produced by snapshot.
      ! Inverse of snapshot — index layout must match.
      subroutine restore_iface(self, saved)
         import :: csm_model_t, wp
         class(csm_model_t), intent(inout) :: self
         real(wp),            intent(in)   :: saved(:)
      end subroutine restore_iface

      ! H = model%hardening_modulus(sig, dg_by_dsig)
      ! Returns the hardening modulus H = ∂F/∂κ · dκ/dλ for the consistency condition.
      ! H > 0 for softening (yield surface shrinks), H < 0 for hardening (yield expands),
      ! H = 0 for perfectly plastic models.
      ! dg_by_dsig is the plastic flow direction (dG/dσ); needed to compute deps_p_eq/dλ.
      function harden_mod_iface(self, sig, dg_by_dsig) result(H)
         import :: csm_model_t, wp
         class(csm_model_t), intent(in) :: self
         real(wp),           intent(in) :: sig(6), dg_by_dsig(6)
         real(wp) :: H
      end function harden_mod_iface

      ! names = model%state_names()
      ! One name per entry of the array snapshot produces, in the same order, so a
      ! caller can label state values without knowing the layout (column headers).
      ! Empty for a model with no state.
      function state_names_iface(self) result(names)
         import :: csm_model_t, STATE_NAME_LEN
         class(csm_model_t), intent(in) :: self
         character(len=STATE_NAME_LEN), allocatable :: names(:)
      end function state_names_iface

   end interface

contains

   subroutine csm_elastoplastic_tangent(self, sig, ftol, stiff_ep)
      !! Continuum elastoplastic tangent at the current stress and state, for a
      !! Newton solver. Call after integrating the increment, with the end stress.
      !!
      !! Inside the surface (F < -ftol): the elastic stiffness. On the surface: D_ep
      !! from continuum_tangent; if that is singular (n.D_e.m - H not positive), the
      !! elastic stiffness and a logged warning.
      class(csm_model_t), intent(in)  :: self
      real(wp),           intent(in)  :: sig(6)        !! End-of-increment stress [kPa]
      real(wp),           intent(in)  :: ftol          !! Yield tolerance, as given to the integrator [kPa]
      real(wp),           intent(out) :: stiff_ep(6,6) !! Tangent d(sig)/d(eps) [kPa]

      real(wp) :: stiff_e(6,6), n_vec(6), m_vec(6), H
      logical  :: is_singular

      stiff_e = self%elastic_stiffness()
      if (self%yield_fn(sig) < -ftol) then
         stiff_ep = stiff_e
         return
      end if

      n_vec = self%flow_rule(sig)
      m_vec = self%plastic_potential(sig)
      H     = self%hardening_modulus(sig, m_vec)
      call continuum_tangent(stiff_e, n_vec, m_vec, H, stiff_ep, is_singular)

      if (is_singular) then
         call global_logger%log_warning("singular elastoplastic tangent (n.De.m - H <= 0); " // &
                                        "returning the elastic stiffness", &
                                        module="mod_csm_model", procedure="elastoplastic_tangent")
      end if
   end subroutine csm_elastoplastic_tangent

end module mod_csm_model
