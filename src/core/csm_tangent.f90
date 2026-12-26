! Continuum elastoplastic tangent, generic over models.
!
! From the consistency condition (notes/theory_manual.typ, "Continuum elastoplastic tangent"):
!
!    D_ep = D_e - (D_e m)(n^T D_e) / (n.D_e.m - H)
!
! n = dF/dsig, m = dG/dsig, H the hardening modulus (H > 0 softening). Non-symmetric
! when m /= n (non-associated flow). This is the tangent of the rate equations, not
! the algorithmic tangent of an integrator, so Newton converges superlinearly with
! it, not quadratically.
!
! Pure on plain arrays (GPU path): the caller decides whether the point is plastic,
! and handles a singular denominator (logging, fallback) outside.

module mod_csm_tangent
   use mod_csm_kinds, only: wp
   implicit none
   private

   public :: continuum_tangent, TANGENT_SINGULAR_TOL

   real(wp), parameter :: TANGENT_SINGULAR_TOL = 1.0e-10_wp
      !! Singular when n.D_e.m - H <= TANGENT_SINGULAR_TOL * |n.D_e.m| [-]

contains

   pure subroutine continuum_tangent(stiff_e, n_vec, m_vec, H, stiff_ep, is_singular)
      !! Continuum elastoplastic tangent. If the denominator n.D_e.m - H is not
      !! positive (relative to n.D_e.m), returns the elastic stiffness and
      !! is_singular = .true.: softening at least as steep as the elastic response,
      !! or a model with no plastic flow (n = 0).
      real(wp), intent(in)  :: stiff_e(6,6)   !! Elastic stiffness D_e [kPa]
      real(wp), intent(in)  :: n_vec(6)       !! Yield surface gradient dF/dsig
      real(wp), intent(in)  :: m_vec(6)       !! Flow direction dG/dsig
      real(wp), intent(in)  :: H              !! Hardening modulus (> 0 softening) [kPa]
      real(wp), intent(out) :: stiff_ep(6,6)  !! Elastoplastic tangent D_ep [kPa]
      logical,  intent(out) :: is_singular

      real(wp) :: De_m(6), n_De(6), n_De_m, denominator
      integer  :: j

      De_m        = matmul(stiff_e, m_vec)
      n_De        = matmul(n_vec, stiff_e)
      n_De_m      = dot_product(n_vec, De_m)
      denominator = n_De_m - H

      is_singular = denominator <= TANGENT_SINGULAR_TOL * abs(n_De_m)
      if (is_singular) then
         stiff_ep = stiff_e
         return
      end if

      do j = 1, 6
         stiff_ep(:, j) = stiff_e(:, j) - De_m * n_De(j) / denominator
      end do
   end subroutine continuum_tangent

end module mod_csm_tangent
