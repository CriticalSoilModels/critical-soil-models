! Generic modified Euler integrator with automatic substepping and error control.
! Knows nothing about any specific model — calls only the deferred procedures
! defined in csm_model_t.

module mod_euler_substep
   use mod_csm_kinds, only: wp
   use mod_csm_model, only: csm_model_t
   implicit none
   private

   ! ---------------------------------------------------------------------------
   ! Integration control parameters — tolerances and step-size limits.
   ! Every field has a default, so callers set only what they need, e.g.
   !    integrator_params_t(ftol=1.0e-6_wp, max_substeps=500)
   ! ---------------------------------------------------------------------------
   integer,  parameter :: DEFAULT_MAX_SUBSTEPS = 1000
   real(wp), parameter :: DEFAULT_MAX_GROWTH   = 2.0_wp   ! Sloan et al. (2001)

   type :: integrator_params_t
      real(wp) :: ftol         = 1.0e-8_wp  !! Yield surface tolerance [stress units]
      real(wp) :: stol         = 1.0e-4_wp  !! Relative stress error tolerance for substepping [-]
      real(wp) :: dt_min       = 1.0e-9_wp  !! Minimum pseudo-time substep [-]
      integer  :: max_substeps = DEFAULT_MAX_SUBSTEPS
         !! Substep attempts (accepted + rejected) before the integration fails
      real(wp) :: max_growth   = DEFAULT_MAX_GROWTH
         !! Largest factor a substep may grow by after an accepted step [-]
   end type integrator_params_t

   type(integrator_params_t), parameter :: DEFAULT_INTEGRATOR_PARAMS = integrator_params_t()

   ! Safety factor on the optimal step-size estimate, and floor on the error
   ! estimate so a zero error does not divide by zero.
   real(wp), parameter :: STEP_SAFETY = 0.9_wp
   real(wp), parameter :: ERR_FLOOR   = 1.0e-12_wp

   public :: euler_substep
   public :: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   public :: DEFAULT_MAX_SUBSTEPS, DEFAULT_MAX_GROWTH

contains

   subroutine euler_substep(model, sig, deps, iparams)
      class(csm_model_t),      intent(inout) :: model
      real(wp),                intent(inout) :: sig(6)    ! updated in place
      real(wp),                intent(in)    :: deps(6)   ! strain increment (internal convention)
      type(integrator_params_t), intent(in), optional :: iparams

      type(integrator_params_t) :: p
      real(wp) :: stiff_e(6,6)
      real(wp) :: sig_tr(6), F
      real(wp) :: alpha_ep
      real(wp) :: t_sub, dt_sub, err_rel, growth
      real(wp) :: sig_t(6), deps_ep(6)
      real(wp) :: dsig_1(6), dsig_2(6), deps_p1(6), deps_p2(6)
      real(wp), allocatable :: saved(:)
      logical  :: step_failed
      integer  :: n_attempts

      if (present(iparams)) then
         p = iparams
      else
         p = DEFAULT_INTEGRATOR_PARAMS
      end if

      ! -----------------------------------------------------------------------
      ! 1. Elastic predictor
      ! -----------------------------------------------------------------------
      stiff_e = model%elastic_stiffness()
      sig_tr  = sig + matmul(stiff_e, deps)

      ! -----------------------------------------------------------------------
      ! 2. Check yield — purely elastic step
      ! -----------------------------------------------------------------------
      F = model%yield_fn(sig_tr)
      if (F < p%ftol) then
         sig = sig_tr
         return
      end if

      ! -----------------------------------------------------------------------
      ! 3. Find elastic/plastic split alpha_ep in [0,1]
      ! -----------------------------------------------------------------------
      call find_yield_intersection(model, sig, deps, stiff_e, p%ftol, alpha_ep)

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
            error stop "euler_substep: max_substeps exceeded before reaching the end of the increment"
         end if

         sig_t = sig

         call euler_step(model, sig_t, deps_ep*dt_sub, stiff_e, dsig_1, deps_p1)

         call model%snapshot(saved)
         call model%update_hardening(deps_p1)
         call euler_step(model, sig_t + dsig_1, deps_ep*dt_sub, stiff_e, dsig_2, deps_p2)
         call model%restore(saved)

         err_rel = 0.5_wp * norm2(dsig_1 - dsig_2) &
                   / max(norm2(sig_t + 0.5_wp*(dsig_1 + dsig_2)), ERR_FLOOR)

         if (err_rel > p%stol) then
            ! Reject: shrink toward the size the error estimate predicts will pass
            dt_sub      = max(STEP_SAFETY * sqrt(p%stol/err_rel) * dt_sub, p%dt_min)
            step_failed = .true.
         else
            sig = sig_t + 0.5_wp * (dsig_1 + dsig_2)
            call model%update_hardening(0.5_wp * (deps_p1 + deps_p2))

            F = model%yield_fn(sig)
            if (abs(F) > p%ftol) call correct_drift(model, sig, stiff_e, p%ftol)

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

   end subroutine euler_substep

   ! ---------------------------------------------------------------------------
   ! Single explicit Euler stress increment
   ! ---------------------------------------------------------------------------
   subroutine euler_step(model, sig, deps_sub, stiff_e, dsig, deps_p)
      class(csm_model_t), intent(in)  :: model
      real(wp),           intent(in)  :: sig(6), deps_sub(6), stiff_e(6,6)
      real(wp),           intent(out) :: dsig(6), deps_p(6)

      real(wp) :: dF_by_dsig(6), dg_plas_by_dsig(6), dlambda
      real(wp) :: stiff_e_dG(6), dF_stiff_e(6)
      real(wp) :: H, denominator

      dF_by_dsig      = model%flow_rule(sig)
      dg_plas_by_dsig = model%plastic_potential(sig)

      ! Hardening modulus from consistency condition:
      !   dlambda = (n·De·dε) / (n·De·m - H)
      ! H > 0 for softening, H < 0 for hardening, H = 0 for perfectly plastic.
      H = model%hardening_modulus(sig, dg_plas_by_dsig)

      stiff_e_dG  = matmul(stiff_e, dg_plas_by_dsig)
      dF_stiff_e  = matmul(dF_by_dsig, stiff_e)
      denominator = dot_product(dF_stiff_e, dg_plas_by_dsig) - H
      dlambda     = dot_product(dF_stiff_e, deps_sub) / denominator
      dlambda     = max(dlambda, 0.0_wp)

      deps_p = dlambda * dg_plas_by_dsig
      dsig   = matmul(stiff_e, deps_sub - deps_p)
   end subroutine euler_step

   ! ---------------------------------------------------------------------------
   ! Pegasus method: find alpha_ep such that yield_fn(sig + alpha_ep*dsig_e) = 0
   ! ---------------------------------------------------------------------------
   subroutine find_yield_intersection(model, sig, deps, stiff_e, ftol, alpha_ep)
      class(csm_model_t), intent(in)  :: model
      real(wp),           intent(in)  :: sig(6), deps(6), stiff_e(6,6), ftol
      real(wp),           intent(out) :: alpha_ep

      real(wp) :: dsig_e(6)
      real(wp) :: alpha0, alpha1, F0, F1, alpha_new, F_new
      integer  :: iter

      dsig_e = matmul(stiff_e, deps)
      alpha0 = 0.0_wp;  F0 = model%yield_fn(sig)
      alpha1 = 1.0_wp;  F1 = model%yield_fn(sig + dsig_e)

      if (F0 >= -ftol) then
         alpha_ep = 0.0_wp
         return
      end if

      do iter = 1, 50
         alpha_new = alpha1 - F1 * (alpha1 - alpha0) / (F1 - F0)
         F_new     = model%yield_fn(sig + alpha_new * dsig_e)
         if (abs(F_new) < ftol) exit
         if (F_new * F1 < 0.0_wp) then
            alpha0 = alpha1;  F0 = F1
         else
            F0 = F0 * F1 / (F1 + F_new)
         end if
         alpha1 = alpha_new;  F1 = F_new
      end do

      alpha_ep = alpha_new
   end subroutine find_yield_intersection

   ! ---------------------------------------------------------------------------
   ! Drift correction: project stress back onto yield surface
   ! ---------------------------------------------------------------------------
   subroutine correct_drift(model, sig, stiff_e, ftol)
      class(csm_model_t), intent(inout) :: model
      real(wp),           intent(inout) :: sig(6)
      real(wp),           intent(in)    :: stiff_e(6,6), ftol

      real(wp) :: F, dF_by_dsig(6), dg_plas_by_dsig(6), dlambda
      integer  :: iter

      do iter = 1, 100
         F = model%yield_fn(sig)
         if (abs(F) < ftol) return

         dF_by_dsig      = model%flow_rule(sig)
         dg_plas_by_dsig = model%plastic_potential(sig)
         dlambda         = F / dot_product(dF_by_dsig, matmul(stiff_e, dg_plas_by_dsig))
         sig             = sig - dlambda * matmul(stiff_e, dg_plas_by_dsig)
         call model%update_hardening(dlambda * dg_plas_by_dsig)
      end do

   end subroutine correct_drift

end module mod_euler_substep
