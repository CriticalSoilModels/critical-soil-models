! Generic modified Euler integrator with automatic substepping and error control.
! Knows nothing about any specific model — calls only the deferred procedures
! defined in csm_model_t.
! Pure: may be called inside do concurrent. A failed increment leaves stress and state as they were and
! returns a status code; without the status argument it stops the program (mod_integrator_status).

module mod_euler_substep
   use mod_csm_kinds, only: wp
   use mod_csm_model, only: csm_model_t
   use mod_csm_tangent, only: TANGENT_SINGULAR_TOL
   use mod_integrator_params, only: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS, &
                                    DEFAULT_MAX_SUBSTEPS, DEFAULT_MAX_GROWTH, &
                                    DEFAULT_MAX_DRIFT_ITERS, DEFAULT_MAX_INTERSECTION_ITERS
   use mod_integrator_status, only: finish_increment, CSM_OK, CSM_MAX_SUBSTEPS, CSM_NO_RETURN, &
                                    CSM_SOFTENING_TOO_STEEP, CSM_NO_INTERSECTION
   implicit none
   private

   ! Safety factor on the optimal step-size estimate, and floor on the error
   ! estimate so a zero error does not divide by zero.
   real(wp), parameter :: STEP_SAFETY = 0.9_wp
   real(wp), parameter :: ERR_FLOOR   = 1.0e-12_wp

   ! Elastic unloading check (Sloan et al. 2001). A start point on the surface
   ! whose elastic step makes cos(angle(n, dsig_e)) < -LOAD_TOL is unloading.
   ! The re-crossing is bracketed by scanning N_SCAN points, refined up to
   ! MAX_SCAN_REFINE times before the excursion is treated as negligible.
   real(wp), parameter :: LOAD_TOL        = 1.0e-6_wp
   integer,  parameter :: N_SCAN          = 10
   integer,  parameter :: MAX_SCAN_REFINE = 3

   public :: euler_substep
   public :: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   public :: DEFAULT_MAX_SUBSTEPS, DEFAULT_MAX_GROWTH
   public :: DEFAULT_MAX_DRIFT_ITERS, DEFAULT_MAX_INTERSECTION_ITERS

contains

   pure subroutine euler_substep(model, sig, state, deps, iparams, status)
      class(csm_model_t),      intent(in)    :: model
      real(wp),                intent(inout) :: sig(6)    ! updated in place
      real(wp),                intent(inout) :: state(:)  ! state variables, updated in place
      real(wp),                intent(in)    :: deps(6)   ! strain increment (internal convention)
      type(integrator_params_t), intent(in), optional :: iparams
      integer,                 intent(out), optional :: status   ! CSM_OK or the reason it failed; absent: stops on failure

      real(wp) :: sig_start(6), state_start(size(state))
      integer  :: code

      sig_start   = sig
      state_start = state
      if (present(iparams)) then
         call substep_increment(model, sig, state, deps, iparams, code)
      else
         call substep_increment(model, sig, state, deps, DEFAULT_INTEGRATOR_PARAMS, code)
      end if
      call finish_increment(code, "euler_substep", sig_start, state_start, sig, state, status)
   end subroutine euler_substep

   ! ---------------------------------------------------------------------------
   ! The integration itself. On failure it returns at once, with sig and state part-way
   ! ---------------------------------------------------------------------------
   pure subroutine substep_increment(model, sig, state, deps, p, code)
      class(csm_model_t),        intent(in)    :: model
      real(wp),                  intent(inout) :: sig(6), state(:)
      real(wp),                  intent(in)    :: deps(6)
      type(integrator_params_t), intent(in)    :: p
      integer,                   intent(out)   :: code

      real(wp) :: stiff_e(6,6), stiff_e_2(6,6)
      real(wp) :: sig_tr(6), F
      real(wp) :: alpha_ep
      real(wp) :: t_sub, dt_sub, err_rel, growth
      real(wp) :: sig_t(6), deps_ep(6)
      real(wp) :: dsig_1(6), dsig_2(6), deps_p1(6), deps_p2(6)
      real(wp) :: saved(size(state))   ! state before a trial step
      logical  :: step_failed
      integer  :: n_attempts

      code = CSM_OK

      ! -----------------------------------------------------------------------
      ! 1. Elastic predictor
      ! -----------------------------------------------------------------------
      call model%pre_step(state, sig)
      stiff_e = model%elastic_stiffness(state)
      sig_tr  = sig + matmul(stiff_e, deps)

      ! -----------------------------------------------------------------------
      ! 2. Check yield — purely elastic step
      ! -----------------------------------------------------------------------
      F = model%yield_fn(sig_tr, state)
      if (F < p%ftol) then
         sig = sig_tr
         return
      end if

      ! -----------------------------------------------------------------------
      ! 3. Find elastic/plastic split alpha_ep in [0,1]
      ! -----------------------------------------------------------------------
      call find_yield_intersection(model, sig, state, deps, stiff_e, p, alpha_ep, code)
      if (code /= CSM_OK) return

      sig     = sig + alpha_ep * matmul(stiff_e, deps)
      deps_ep = (1.0_wp - alpha_ep) * deps

      ! -----------------------------------------------------------------------
      ! 4. Modified Euler substep loop with error control
      ! -----------------------------------------------------------------------
      t_sub       = 0.0_wp
      dt_sub      = 1.0_wp
      step_failed = .false.
      n_attempts  = 0

      do while (t_sub < 1.0_wp)

         ! Every attempt counts, accepted or rejected: a run of rejections at
         ! dt_min is exactly the case this guard must catch.
         n_attempts = n_attempts + 1
         if (n_attempts > p%max_substeps) then
            code = CSM_MAX_SUBSTEPS
            return
         end if

         sig_t = sig
         call model%pre_step(state, sig_t)
         stiff_e = model%elastic_stiffness(state)

         call euler_step(model, sig_t, state, deps_ep*dt_sub, stiff_e, dsig_1, deps_p1, code)
         if (code /= CSM_OK) return

         saved = state
         call model%update_hardening(state, deps_p1)
         call model%pre_step(state, sig_t + dsig_1)
         stiff_e_2 = model%elastic_stiffness(state)
         call euler_step(model, sig_t + dsig_1, state, deps_ep*dt_sub, stiff_e_2, dsig_2, deps_p2, code)
         if (code /= CSM_OK) return
         state = saved

         err_rel = 0.5_wp * norm2(dsig_1 - dsig_2) &
                   / max(norm2(sig_t + 0.5_wp*(dsig_1 + dsig_2)), ERR_FLOOR)

         if (err_rel > p%stol) then
            ! Reject: shrink toward the size the error estimate predicts will pass
            dt_sub      = max(STEP_SAFETY * sqrt(p%stol/err_rel) * dt_sub, p%dt_min)
            step_failed = .true.
         else
            sig = sig_t + 0.5_wp * (dsig_1 + dsig_2)
            call model%update_hardening(state, 0.5_wp * (deps_p1 + deps_p2))

            F = model%yield_fn(sig, state)
            if (abs(F) > p%ftol) then
               call correct_drift(model, sig, state, stiff_e, p, code)
               if (code /= CSM_OK) return
            end if

            t_sub = t_sub + dt_sub

            ! Accept: grow by the predicted factor, capped at max_growth. A tiny
            ! error estimate would otherwise allow ~1e4x growth and a reject/retry
            ! cycle. Right after a rejection, do not grow at all (Sloan et al. 2001).
            growth = min(STEP_SAFETY * sqrt(p%stol / max(err_rel, ERR_FLOOR)), p%max_growth)
            if (step_failed) growth = min(growth, 1.0_wp)
            step_failed = .false.

            dt_sub = min(growth * dt_sub, 1.0_wp - t_sub)
         end if

      end do

   end subroutine substep_increment

   ! ---------------------------------------------------------------------------
   ! Single explicit Euler stress increment
   ! ---------------------------------------------------------------------------
   pure subroutine euler_step(model, sig, state, deps_sub, stiff_e, dsig, deps_p, code)
      class(csm_model_t), intent(in)  :: model
      real(wp),           intent(in)  :: sig(6), state(:), deps_sub(6), stiff_e(6,6)
      real(wp),           intent(out) :: dsig(6), deps_p(6)
      integer,            intent(out) :: code

      real(wp) :: dF_by_dsig(6), dg_plas_by_dsig(6), dlambda
      real(wp) :: stiff_e_dG(6), dF_stiff_e(6)
      real(wp) :: H, n_De_m, denominator

      code   = CSM_OK
      dsig   = 0.0_wp
      deps_p = 0.0_wp

      dF_by_dsig      = model%flow_rule(sig, state)
      dg_plas_by_dsig = model%plastic_potential(sig, state)

      ! Hardening modulus from consistency condition:
      !   dlambda = (n·De·dε) / (n·De·m - H)
      ! H > 0 for softening, H < 0 for hardening, H = 0 for perfectly plastic.
      ! dlambda is clamped to >= 0 only when n·De·m - H > 0, where dlambda < 0
      ! means elastic unloading. With softening steeper than the elastic response
      ! (n·De·m - H < 0) a loading increment gives dlambda < 0, the stress-drop
      ! branch of the snap-back, and the state still softens.
      H = model%hardening_modulus(sig, state, dg_plas_by_dsig)

      stiff_e_dG  = matmul(stiff_e, dg_plas_by_dsig)
      dF_stiff_e  = matmul(dF_by_dsig, stiff_e)
      n_De_m      = dot_product(dF_stiff_e, dg_plas_by_dsig)
      denominator = n_De_m - H
      if (abs(denominator) <= TANGENT_SINGULAR_TOL * abs(n_De_m)) then
         code = CSM_SOFTENING_TOO_STEEP
         return
      end if
      dlambda     = dot_product(dF_stiff_e, deps_sub) / denominator
      if (denominator > 0.0_wp) dlambda = max(dlambda, 0.0_wp)

      deps_p = dlambda * dg_plas_by_dsig
      dsig   = matmul(stiff_e, deps_sub - deps_p)
   end subroutine euler_step

   ! ---------------------------------------------------------------------------
   ! Elastic-plastic split: alpha_ep in [0,1] such that the first alpha_ep of the
   ! elastic step is elastic and the rest plastic. Caller guarantees the trial
   ! stress sig + dsig_e is outside the surface.
   ! ---------------------------------------------------------------------------
   pure subroutine find_yield_intersection(model, sig, state, deps, stiff_e, p, alpha_ep, code)
      class(csm_model_t),        intent(in)  :: model
      real(wp),                  intent(in)  :: sig(6), state(:), deps(6), stiff_e(6,6)
      type(integrator_params_t), intent(in)  :: p
      real(wp),                  intent(out) :: alpha_ep
      integer,                   intent(out) :: code

      real(wp) :: dsig_e(6), n_vec(6)
      real(wp) :: F0, F1, cos_angle

      code   = CSM_OK
      dsig_e = matmul(stiff_e, deps)
      F0     = model%yield_fn(sig, state)
      F1     = model%yield_fn(sig + dsig_e, state)

      ! Start inside the surface: the crossing is bracketed by [0, 1]
      if (F0 < -p%ftol) then
         call pegasus(model, sig, state, dsig_e, 0.0_wp, F0, 1.0_wp, F1, p, alpha_ep, code)
         return
      end if

      ! Start on the surface. Loading (step points outward or tangentially):
      ! the whole step is plastic.
      n_vec     = model%flow_rule(sig, state)
      cos_angle = dot_product(n_vec, dsig_e) / max(norm2(n_vec) * norm2(dsig_e), ERR_FLOOR)
      if (cos_angle >= -LOAD_TOL) then
         alpha_ep = 0.0_wp
         return
      end if

      ! Elastic unloading followed by reloading within the same step: find the
      ! point where the path re-crosses the surface.
      call find_reentry(model, sig, state, dsig_e, p, alpha_ep, code)
   end subroutine find_yield_intersection

   pure subroutine find_reentry(model, sig, state, dsig_e, p, alpha_ep, code)
      !! Path starts on the surface, dips inside, and ends outside. Scan for the
      !! first outside point and the last inside point before it, then Pegasus on
      !! that bracket. If no inside point is resolved after MAX_SCAN_REFINE
      !! refinements the excursion is below resolution: treat the step as plastic.
      class(csm_model_t),        intent(in) :: model
      real(wp),                  intent(in) :: sig(6), state(:), dsig_e(6)
      type(integrator_params_t), intent(in) :: p
      real(wp),                  intent(out) :: alpha_ep
      integer,                   intent(out) :: code

      real(wp) :: a_lo, a_hi, da, a, Fa, a_prev, F_prev
      integer  :: refine, k

      code = CSM_OK
      a_lo = 0.0_wp
      a_hi = 1.0_wp

      do refine = 1, MAX_SCAN_REFINE
         da     = (a_hi - a_lo) / real(N_SCAN, wp)
         a_prev = a_lo
         F_prev = model%yield_fn(sig + a_lo * dsig_e, state)
         do k = 1, N_SCAN
            a  = a_lo + real(k, wp) * da
            Fa = model%yield_fn(sig + a * dsig_e, state)
            if (Fa > p%ftol) exit
            a_prev = a
            F_prev = Fa
         end do

         if (F_prev < -p%ftol) then
            call pegasus(model, sig, state, dsig_e, a_prev, F_prev, a, Fa, p, alpha_ep, code)
            return
         end if

         ! First outside point follows a point still on the surface: refine there
         a_lo = a_prev
         a_hi = a
      end do

      alpha_ep = 0.0_wp
   end subroutine find_reentry

   pure subroutine pegasus(model, sig, state, dsig_e, a0_in, F0_in, a1_in, F1_in, p, alpha, code)
      !! Pegasus root of F(sig + alpha*dsig_e) = 0 on a bracket with F0 < 0 < F1.
      class(csm_model_t),        intent(in) :: model
      real(wp),                  intent(in) :: sig(6), state(:), dsig_e(6)
      real(wp),                  intent(in) :: a0_in, F0_in, a1_in, F1_in
      type(integrator_params_t), intent(in) :: p
      real(wp),                  intent(out) :: alpha
      integer,                   intent(out) :: code

      real(wp) :: a0, a1, F0, F1, F_new
      integer  :: iter

      code  = CSM_OK
      alpha = 0.0_wp
      a0 = a0_in;  F0 = F0_in
      a1 = a1_in;  F1 = F1_in

      do iter = 1, p%max_intersection_iters
         alpha = a1 - F1 * (a1 - a0) / (F1 - F0)
         F_new = model%yield_fn(sig + alpha * dsig_e, state)
         if (abs(F_new) < p%ftol) return
         if (F_new * F1 < 0.0_wp) then
            a0 = a1;  F0 = F1
         else
            F0 = F0 * F1 / (F1 + F_new)
         end if
         a1 = alpha;  F1 = F_new
      end do

      code = CSM_NO_INTERSECTION
   end subroutine pegasus

   ! ---------------------------------------------------------------------------
   ! Drift correction: return the stress to the yield surface after a substep
   ! (Sloan et al. 2001). Consistent correction first, updating stress and state:
   !    dlambda = F / (n·De·m - H),  sig -= dlambda De m,  state += dlambda m
   ! accepted only if dlambda >= 0 (plastic flow never runs backwards, keeping
   ! damage-like softening monotonic), the denominator is positive, and |F| does
   ! not grow. Otherwise normal correction, stress only:
   !    sig -= F n / (n·n)
   ! ---------------------------------------------------------------------------
   pure subroutine correct_drift(model, sig, state, stiff_e, p, code)
      class(csm_model_t),        intent(in)    :: model
      real(wp),                  intent(inout) :: sig(6)
      real(wp),                  intent(inout) :: state(:)
      real(wp),                  intent(in)    :: stiff_e(6,6)
      type(integrator_params_t), intent(in)    :: p
      integer,                   intent(out)   :: code

      real(wp) :: F0, F_c, n_vec(6), m_vec(6), De_m(6), sig_c(6)
      real(wp) :: H, denominator, dlambda
      real(wp) :: saved(size(state))   ! state before a trial step
      logical  :: use_consistent
      integer  :: iter

      code = CSM_OK
      do iter = 1, p%max_drift_iters
         call model%pre_step(state, sig)
         F0 = model%yield_fn(sig, state)
         if (abs(F0) < p%ftol) return

         n_vec       = model%flow_rule(sig, state)
         m_vec       = model%plastic_potential(sig, state)
         H           = model%hardening_modulus(sig, state, m_vec)
         De_m        = matmul(stiff_e, m_vec)
         denominator = dot_product(n_vec, De_m) - H

         use_consistent = .false.
         if (denominator > 0.0_wp) then
            dlambda = F0 / denominator
            if (dlambda >= 0.0_wp) then
               saved = state
               sig_c = sig - dlambda * De_m
               call model%update_hardening(state, dlambda * m_vec)
               F_c = model%yield_fn(sig_c, state)
               use_consistent = abs(F_c) <= abs(F0)
               if (.not. use_consistent) state = saved
            end if
         end if

         if (use_consistent) then
            sig = sig_c
         else
            sig = sig - F0 / dot_product(n_vec, n_vec) * n_vec
         end if
      end do

      if (abs(model%yield_fn(sig, state)) >= p%ftol) code = CSM_NO_RETURN
   end subroutine correct_drift

end module mod_euler_substep
