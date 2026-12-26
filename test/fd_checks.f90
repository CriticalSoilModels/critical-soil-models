! Finite-difference references for the derivative procedures of csm_model_t.
!
! Model-agnostic: everything goes through the deferred procedures, so any
! concrete model can be checked without model-specific code. Derivations and
! step-size reasoning are in notes/theory_manual.typ ("Consistency condition and the hardening modulus H";
! MCSS worked example under "FD checks").
!
!   fd_flow_rule          ≈ flow_rule(sig)              = ∂F/∂σ
!   fd_hardening_modulus  ≈ hardening_modulus(sig, m)   = ∂F/∂λ at fixed σ

module mod_fd_checks
   use mod_csm_kinds, only: wp
   use mod_csm_model, only: csm_model_t
   implicit none
   private

   public :: fd_flow_rule, fd_hardening_modulus

contains

   function fd_flow_rule(model, sig, state, h) result(dF_by_dsig)
      !! Central difference of yield_fn w.r.t. each Voigt stress component.
      !! Perturbing a shear slot perturbs both σ_ij and σ_ji, so shear entries
      !! carry the factor 2 of the Voigt stress-derivative convention.
      class(csm_model_t), intent(in) :: model
      real(wp),           intent(in) :: sig(6)
      real(wp),           intent(in) :: state(:)
      real(wp),           intent(in) :: h        !! Stress step [stress units]
      real(wp) :: dF_by_dsig(6)

      real(wp) :: sig_plus(6), sig_minus(6)
      integer  :: i

      do i = 1, 6
         sig_plus     = sig
         sig_minus    = sig
         sig_plus(i)  = sig(i) + h
         sig_minus(i) = sig(i) - h
         dF_by_dsig(i) = (model%yield_fn(sig_plus, state) - model%yield_fn(sig_minus, state)) / (2.0_wp * h)
      end do
   end function fd_flow_rule

   function fd_hardening_modulus(model, sig, state, dg_by_dsig, h_lambda) result(H)
      !! ∂F/∂λ at fixed σ: advance the internal state by deps_p = h_lambda·m and
      !! 2·h_lambda·m through update_hardening and difference the yield function.
      !!
      !! Second-order *forward* difference, (−3F₀ + 4F₁ − F₂) / (2h). Only λ ≥ 0 is
      !! physical, and for models with a monotonic softening variable (e.g. MCSS,
      !! eps_p_eq += eps_q(deps_p)) a negative step also advances the state, so a
      !! central difference would not measure ∂F/∂λ.
      class(csm_model_t), intent(in) :: model
      real(wp),           intent(in) :: sig(6)
      real(wp),           intent(in) :: state(:)
      real(wp),           intent(in) :: dg_by_dsig(6)  !! Plastic flow direction m
      real(wp),           intent(in) :: h_lambda       !! Plastic multiplier step [-]
      real(wp) :: H

      real(wp) :: state_1(size(state)), state_2(size(state))

      state_1 = state
      call model%update_hardening(state_1, h_lambda * dg_by_dsig)

      state_2 = state
      call model%update_hardening(state_2, 2.0_wp * h_lambda * dg_by_dsig)

      H = (-3.0_wp * model%yield_fn(sig, state) + 4.0_wp * model%yield_fn(sig, state_1) &
           - model%yield_fn(sig, state_2)) / (2.0_wp * h_lambda)
   end function fd_hardening_modulus

end module mod_fd_checks
