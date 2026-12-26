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

module mod_cutting_plane
   use mod_csm_kinds,         only: wp
   use mod_csm_model,         only: csm_model_t
   use mod_integrator_params, only: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   use stdlib_logger,         only: global_logger
   implicit none
   private

   public :: cutting_plane

contains

   subroutine cutting_plane(model, sig, state, deps, iparams)
      class(csm_model_t),        intent(in)           :: model
      real(wp),                  intent(inout)        :: sig(6)    ! updated in place
      real(wp),                  intent(inout)        :: state(:)  ! state variables, updated in place
      real(wp),                  intent(in)           :: deps(6)   ! strain increment (internal convention)
      type(integrator_params_t), intent(in), optional :: iparams

      type(integrator_params_t) :: p
      real(wp) :: stiff_e(6,6), n_vec(6), m_vec(6), De_m(6)
      real(wp) :: F, H, denominator, dlambda
      character(len=200) :: msg
      integer  :: iter

      if (present(iparams)) then
         p = iparams
      else
         p = DEFAULT_INTEGRATOR_PARAMS
      end if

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
            error stop "cutting_plane: n.De.m - H <= 0 (softening exceeds elastic stiffness)"
         end if

         dlambda = F / denominator

         ! Plastic flow running backwards (the iterate overshot inside the
         ! surface). Continue: the state update accumulates damage, and later
         ! iterations may reverse the overshoot. Logged so it can be studied.
         if (dlambda < 0.0_wp) then
            write(msg, '("negative plastic multiplier: iteration ", i0, ", dlambda = ", es12.4, &
                       &", F = ", es12.4)') iter, dlambda, F
            call global_logger%log_warning(trim(msg), module="mod_cutting_plane", &
                                           procedure="cutting_plane")
         end if

         sig = sig - dlambda * De_m
         call model%update_hardening(state, dlambda * m_vec)

         F = model%yield_fn(sig, state)
         if (abs(F) < p%ftol) return
      end do

      error stop "cutting_plane: did not return to the yield surface within max_return_iters"
   end subroutine cutting_plane

end module mod_cutting_plane
