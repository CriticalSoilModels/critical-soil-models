! Implicit (backward Euler) return mapping with an algorithmic tangent.
! Knows nothing about any specific model: calls only the deferred procedures of
! csm_model_t. Nonlinear solve and tangent products come from fortnum.
!
! Unknowns: the end-of-increment stress sig and the plastic multiplier dlambda.
! With the elastic trial stress sig_tr = sig_n + D_e deps and the state q_n at the
! start of the increment:
!
!    m       = dG/dsig(sig; q_n)
!    q       = q_n advanced by deps_p = dlambda m           (update_hardening)
!    R_sig   = sig - sig_tr + dlambda D_e m  = 0
!    R_F     = F(sig; q)                     = 0
!
! The flow direction is taken at the end stress with the start-of-increment state,
! so the plastic strain that drives the stress return and the one that drives the
! hardening are the same vector. The yield condition is enforced at the end state.
!
! The system is solved in scaled variables, x = [sig / s, dlambda d / s], residual
! [R_sig / s, R_F / s], with s the stress scale (largest |sig_tr|, at least 1 kPa)
! and d the largest |D_e| entry, by Powell's hybrid method (fortnum
! multiroot_hybrids, forward-difference Jacobian, Broyden updates).
!
! Algorithmic tangent (implicit function theorem): R(x, deps) = 0 gives
!    dx/ddeps = -J_x^{-1} dR/ddeps,   dR_sig/ddeps = -D_e / s,   dR_F/ddeps = 0,
! with J_x by central differences at the converged root (fortnum multiroot_jvp,
! one solve per strain component). dsig/ddeps = s dx(1:6)/ddeps.
!
! A failed increment leaves stress and state as they were and returns a status code; without the status
! argument it stops the program (mod_integrator_status).
!
! Derivation, choices and evidence: notes/theory_manual.typ, "Implicit return".

module mod_implicit_return
   use mod_csm_kinds,         only: wp
   use mod_csm_model,         only: csm_model_t
   use mod_integrator_params, only: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   use mod_integrator_status, only: finish_increment, CSM_OK, CSM_NO_RETURN, CSM_NO_TANGENT
   use fortnum_multiroot,     only: multiroot_hybrids, multiroot_jvp
   use fortnum_status,        only: fortnum_status_t, status_ok
   implicit none
   private

   public :: implicit_return

   integer, parameter :: N_UNKNOWNS = 7

   real(wp), parameter :: MIN_STRESS_SCALE = 1.0_wp
      !! Floor of the stress scale s [kPa]: keeps the scaling finite at zero stress

   type :: implicit_ctx_t
      !! Everything the residual needs, fixed during the solve.
      class(csm_model_t), allocatable :: model   !! Copy of the model (parameters only)
      real(wp), allocatable :: state(:)           !! State at the start of the increment (q_n)
      real(wp) :: sig_trial(6)                    !! Elastic trial stress [kPa]
      real(wp) :: stiff_e(6,6)                    !! Elastic stiffness at q_n [kPa]
      real(wp) :: s                               !! Stress scale [kPa]
      real(wp) :: d                               !! Stiffness scale [kPa]
   end type implicit_ctx_t

contains

   subroutine implicit_return(model, sig, state, deps, iparams, stiff_alg, status)
      class(csm_model_t),        intent(in)           :: model
      real(wp),                  intent(inout)        :: sig(6)          !! Updated in place [kPa]
      real(wp),                  intent(inout)        :: state(:)        !! State variables, updated in place
      real(wp),                  intent(in)           :: deps(6)         !! Strain increment (internal convention) [-]
      type(integrator_params_t), intent(in), optional :: iparams
      real(wp),                  intent(out), optional :: stiff_alg(6,6) !! Algorithmic tangent dsig/ddeps [kPa]; zero on failure
      integer,                   intent(out), optional :: status         !! CSM_OK or the reason it failed; absent: stops on failure

      real(wp) :: sig_start(6), state_start(size(state))
      integer  :: code

      sig_start   = sig
      state_start = state
      if (present(stiff_alg)) stiff_alg = 0.0_wp
      if (present(iparams)) then
         call solve_increment(model, sig, state, deps, iparams, code, stiff_alg)
      else
         call solve_increment(model, sig, state, deps, DEFAULT_INTEGRATOR_PARAMS, code, stiff_alg)
      end if
      call finish_increment(code, "implicit_return", sig_start, state_start, sig, state, status)
   end subroutine implicit_return

   subroutine solve_increment(model, sig, state, deps, p, code, stiff_alg)
      !! The integration itself. On failure it returns at once, with sig and state part-way.
      class(csm_model_t),        intent(in)    :: model
      real(wp),                  intent(inout) :: sig(6), state(:)
      real(wp),                  intent(in)    :: deps(6)
      type(integrator_params_t), intent(in)    :: p
      integer,                   intent(out)   :: code
      real(wp),                  intent(inout), optional :: stiff_alg(6,6)

      type(implicit_ctx_t)   :: ctx
      type(fortnum_status_t) :: solver
      real(wp) :: x0(N_UNKNOWNS), x(N_UNKNOWNS)
      real(wp) :: n_vec(6), m_vec(6), H, denominator, dlambda0, F_trial

      code = CSM_OK

      ! -----------------------------------------------------------------------
      ! Elastic predictor; an elastic step ends here
      ! -----------------------------------------------------------------------
      call model%pre_step(state, sig)
      ctx%stiff_e   = model%elastic_stiffness(state)
      ctx%sig_trial = sig + matmul(ctx%stiff_e, deps)

      F_trial = model%yield_fn(ctx%sig_trial, state)
      if (F_trial < p%ftol) then
         sig = ctx%sig_trial
         if (present(stiff_alg)) stiff_alg = ctx%stiff_e
         return
      end if

      ! -----------------------------------------------------------------------
      ! Plastic corrector: solve R(x) = 0
      ! -----------------------------------------------------------------------
      allocate(ctx%model, source=model)
      allocate(ctx%state, source=state)
      ctx%s = max(maxval(abs(ctx%sig_trial)), MIN_STRESS_SCALE)
      ctx%d = maxval(abs(ctx%stiff_e))

      ! Start from the first cutting-plane step (zero if its denominator is not positive)
      n_vec       = model%flow_rule(ctx%sig_trial, state)
      m_vec       = model%plastic_potential(ctx%sig_trial, state)
      H           = model%hardening_modulus(ctx%sig_trial, state, m_vec)
      denominator = dot_product(n_vec, matmul(ctx%stiff_e, m_vec)) - H
      dlambda0    = 0.0_wp
      if (denominator > 0.0_wp) dlambda0 = F_trial / denominator

      x0(1:6) = (ctx%sig_trial - dlambda0 * matmul(ctx%stiff_e, m_vec)) / ctx%s
      x0(7)   = dlambda0 * ctx%d / ctx%s

      call multiroot_hybrids(residual, N_UNKNOWNS, x0, x, solver, &
                             ftol=p%ftol / ctx%s, max_iter=p%max_return_iters, ctx=ctx)
      ! A root with a negative plastic multiplier is not a return either
      if (.not. status_ok(solver) .or. x(7) < 0.0_wp) then
         code = CSM_NO_RETURN
         return
      end if

      ! -----------------------------------------------------------------------
      ! Accept: stress and state at the root
      ! -----------------------------------------------------------------------
      sig = ctx%s * x(1:6)
      m_vec = model%plastic_potential(sig, state)
      call model%pre_step(state, sig)
      call model%update_hardening(state, plastic_multiplier(ctx, x) * m_vec)

      if (present(stiff_alg)) call algorithmic_tangent(ctx, x, stiff_alg, code)
   end subroutine solve_increment

   ! --------------------------------------------------------------------------
   ! Residual, in the scaled variables
   ! --------------------------------------------------------------------------

   pure function plastic_multiplier(ctx, x) result(dlambda)
      type(implicit_ctx_t), intent(in) :: ctx
      real(wp),             intent(in) :: x(N_UNKNOWNS)
      real(wp) :: dlambda
      dlambda = x(7) * ctx%s / ctx%d
   end function plastic_multiplier

   subroutine residual(x, r, ctx)
      !! fortnum multiroot_fn_t. ctx is read-only, so the hardening update acts on a
      !! copy of the start-of-increment state.
      real(wp), intent(in)           :: x(:)
      real(wp), intent(out)          :: r(:)
      class(*), intent(in), optional :: ctx

      real(wp), allocatable :: q(:)
      real(wp) :: sig(6), m_vec(6), dlambda

      if (.not. present(ctx)) error stop "implicit_return: residual called without context"
      select type (ctx)
      type is (implicit_ctx_t)
         sig     = ctx%s * x(1:6)
         dlambda = plastic_multiplier(ctx, x)
         allocate(q, source=ctx%state)
         m_vec = ctx%model%plastic_potential(sig, q)            ! at q_n
         call ctx%model%pre_step(q, sig)                        ! stress-dependent part at sig
         call ctx%model%update_hardening(q, dlambda * m_vec)    ! q_n -> q
         r(1:6) = (sig - ctx%sig_trial + dlambda * matmul(ctx%stiff_e, m_vec)) / ctx%s
         r(7)   = ctx%model%yield_fn(sig, q) / ctx%s
      class default
         error stop "implicit_return: residual context has the wrong type"
      end select
   end subroutine residual

   ! --------------------------------------------------------------------------
   ! Algorithmic tangent
   ! --------------------------------------------------------------------------

   subroutine algorithmic_tangent(ctx, x, stiff_alg, code)
      type(implicit_ctx_t), intent(in)  :: ctx
      real(wp),             intent(in)  :: x(N_UNKNOWNS)
      real(wp),             intent(out) :: stiff_alg(6,6)
      integer,              intent(out) :: code

      real(wp) :: jac_x(N_UNKNOWNS, N_UNKNOWNS), r_deps(N_UNKNOWNS, 6)
      real(wp) :: dx(N_UNKNOWNS), tp(6)
      type(fortnum_status_t) :: status
      integer :: j

      code      = CSM_OK
      stiff_alg = 0.0_wp
      call central_jacobian(ctx, x, jac_x)

      r_deps        = 0.0_wp
      r_deps(1:6,:) = -ctx%stiff_e / ctx%s

      do j = 1, 6
         tp    = 0.0_wp
         tp(j) = 1.0_wp
         call multiroot_jvp(jac_x, r_deps, tp, dx, status)
         if (.not. status_ok(status)) then
            code      = CSM_NO_TANGENT
            stiff_alg = 0.0_wp
            return
         end if
         stiff_alg(:, j) = ctx%s * dx(1:6)
      end do
   end subroutine algorithmic_tangent

   subroutine central_jacobian(ctx, x, jac)
      !! dR/dx by central differences, step cbrt(eps) max(|x_j|, 1): error O(h^2).
      type(implicit_ctx_t), intent(in)  :: ctx
      real(wp),             intent(in)  :: x(N_UNKNOWNS)
      real(wp),             intent(out) :: jac(N_UNKNOWNS, N_UNKNOWNS)

      real(wp) :: xp(N_UNKNOWNS), xm(N_UNKNOWNS), rp(N_UNKNOWNS), rm(N_UNKNOWNS), h
      integer  :: j

      do j = 1, N_UNKNOWNS
         h     = epsilon(1.0_wp)**(1.0_wp/3.0_wp) * max(abs(x(j)), 1.0_wp)
         xp    = x
         xm    = x
         xp(j) = x(j) + h
         xm(j) = x(j) - h
         call residual(xp, rp, ctx)
         call residual(xm, rm, ctx)
         jac(:, j) = (rp - rm) / (2.0_wp * h)
      end do
   end subroutine central_jacobian

end module mod_implicit_return
