! Cutting-plane return algorithm (Ortiz & Simo 1986, Table I, Eqs. 9-11).
! Knows nothing about any specific model — calls only the deferred procedures
! defined in csm_model_t.
!
! From the elastic trial state, each iteration linearises the yield function at
! the current iterate (the "cut") and returns onto that plane along D^e m:
!
!    dlambda = F / (n·De·m - H)
!    sig    <- sig - dlambda De m
!    state  <- state advanced by deps_p = dlambda m
!
! until |F| < ftol. No substepping and no elastic-plastic split: accuracy
! depends on the increment size. Derivation, departures from the paper and the
! reference implementations: notes/theory_manual.typ, "Cutting-plane return".
!
! Pure. A failed increment leaves stress and state as they were and returns a status code; without the
! status argument it stops the program (mod_integrator_status).

module mod_cutting_plane
   use mod_csm_kinds,         only: wp
   use mod_csm_model,         only: csm_model_t
   use mod_integrator_params, only: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   use mod_integrator_status, only: finish_increment, CSM_OK, CSM_NO_RETURN, CSM_SOFTENING_TOO_STEEP
   implicit none
   private

   public :: cutting_plane

contains

   pure subroutine cutting_plane(model, sig, state, deps, iparams, n_reversed, status)
      class(csm_model_t),        intent(in)           :: model
      real(wp),                  intent(inout)        :: sig(6)    ! updated in place
      real(wp),                  intent(inout)        :: state(:)  ! state variables, updated in place
      real(wp),                  intent(in)           :: deps(6)   ! strain increment (internal convention)
      type(integrator_params_t), intent(in), optional :: iparams
      integer,                   intent(out), optional :: n_reversed  ! iterations with a negative plastic multiplier
      integer,                   intent(out), optional :: status      ! CSM_OK or the reason it failed; absent: stops on failure

      real(wp) :: sig_start(6), state_start(size(state))
      integer  :: code, n_rev

      sig_start   = sig
      state_start = state
      if (present(iparams)) then
         call return_to_surface(model, sig, state, deps, iparams, n_rev, code)
      else
         call return_to_surface(model, sig, state, deps, DEFAULT_INTEGRATOR_PARAMS, n_rev, code)
      end if
      if (present(n_reversed)) n_reversed = n_rev
      call finish_increment(code, "cutting_plane", sig_start, state_start, sig, state, status)
   end subroutine cutting_plane

   pure subroutine return_to_surface(model, sig, state, deps, p, n_reversed, code)
      !! The integration itself. On failure it returns at once, with sig and state part-way.
      class(csm_model_t),        intent(in)    :: model
      real(wp),                  intent(inout) :: sig(6), state(:)
      real(wp),                  intent(in)    :: deps(6)
      type(integrator_params_t), intent(in)    :: p
      integer,                   intent(out)   :: n_reversed, code

      real(wp) :: stiff_e(6,6), n_vec(6), m_vec(6), De_m(6)
      real(wp) :: F, H, denominator, dlambda
      integer  :: iter

      code       = CSM_OK
      n_reversed = 0

      ! -----------------------------------------------------------------------
      ! Elastic predictor; an elastic step ends here
      ! -----------------------------------------------------------------------
      call model%pre_step(state, sig)
      stiff_e = model%elastic_stiffness(state)
      sig     = sig + matmul(stiff_e, deps)

      F = model%yield_fn(sig, state)
      if (F < p%ftol) return

      ! -----------------------------------------------------------------------
      ! Plastic correctors
      ! -----------------------------------------------------------------------
      do iter = 1, p%max_return_iters
         ! Elastic moduli at the current iterate (Ortiz & Simo allow them to vary)
         call model%pre_step(state, sig)
         stiff_e = model%elastic_stiffness(state)
         n_vec   = model%flow_rule(sig, state)
         m_vec   = model%plastic_potential(sig, state)
         H       = model%hardening_modulus(sig, state, m_vec)

         De_m        = matmul(stiff_e, m_vec)
         denominator = dot_product(n_vec, De_m) - H

         ! Softening at least as stiff as the elastic response: no unique return
         if (denominator <= 0.0_wp) then
            code = CSM_SOFTENING_TOO_STEEP
            return
         end if

         dlambda = F / denominator

         ! Plastic flow running backwards (the iterate overshot inside the
         ! surface). Continue: the state update accumulates damage, and later
         ! iterations may reverse the overshoot. Counted, so that the caller can
         ! report it (integrate_stress logs a warning).
         if (dlambda < 0.0_wp) n_reversed = n_reversed + 1

         sig = sig - dlambda * De_m
         call model%update_hardening(state, dlambda * m_vec)

         F = model%yield_fn(sig, state)
         if (abs(F) < p%ftol) return
      end do

      code = CSM_NO_RETURN
   end subroutine return_to_surface

end module mod_cutting_plane
