! Gradients of q and the Lode angle that stay finite where they are not defined:
! at a hydrostatic stress (q = 0), and for the Lode angle at triaxial compression and
! extension (cos(3 lode) = 0). There the gradient is taken as zero.
!
! At those corners the angle itself is noisy: it is asin of a number that rounds near 1, so
! an error of 1e-16 there becomes 1e-8 in the angle. A yield function whose M(lode) has a slope
! at the corner then jitters by about 1e-7 kPa at 100 kPa and cannot be brought below a tolerance
! of 1e-8. snap_lode removes this by putting an angle within rounding of a corner exactly on it.

module mod_lode_gradient
   use mod_csm_kinds,          only: wp
   use mod_stress_invariants,  only: calc_J2_inv, calc_J3_inv
   use mod_stress_invar_deriv, only: calc_dq_by_dsig, calc_dJ3_by_dsig, calc_dlode_angle_by_dsig
   implicit none
   private

   public :: safe_dq_by_dsig, safe_dlode_by_dsig, snap_lode

   real(wp), parameter :: Q_TINY    = 1.0e-8_wp  !! Below this q is hydrostatic [kPa]
   real(wp), parameter :: COS3_TINY = 1.0e-6_wp  !! Below this the Lode angle is at a corner [-]

contains

   pure function safe_dq_by_dsig(dev, q) result(dq_by_dsig)
      real(wp), intent(in) :: dev(6)   !! Deviatoric stress [kPa]
      real(wp), intent(in) :: q        !! Deviatoric stress invariant [kPa]
      real(wp) :: dq_by_dsig(6)

      dq_by_dsig = 0.0_wp
      if (q > Q_TINY) dq_by_dsig = calc_dq_by_dsig(dev, q)
   end function safe_dq_by_dsig

   pure function safe_dlode_by_dsig(dev, q, lode) result(dlode_by_dsig)
      real(wp), intent(in) :: dev(6)   !! Deviatoric stress [kPa]
      real(wp), intent(in) :: q        !! Deviatoric stress invariant [kPa]
      real(wp), intent(in) :: lode     !! Lode angle [rad]
      real(wp) :: dlode_by_dsig(6)

      dlode_by_dsig = 0.0_wp
      if (q > Q_TINY .and. abs(cos(3.0_wp * lode)) > COS3_TINY) then
         dlode_by_dsig = calc_dlode_angle_by_dsig(calc_dJ3_by_dsig(dev), dev, calc_J3_inv(dev), &
                                                  calc_J2_inv(dev), lode)
      end if
   end function safe_dlode_by_dsig

   pure function snap_lode(lode) result(snapped)
      real(wp), intent(in) :: lode   !! Lode angle [rad]
      real(wp) :: snapped

      real(wp), parameter :: CORNER = acos(-1.0_wp) / 6.0_wp

      snapped = lode
      if (abs(cos(3.0_wp * lode)) <= COS3_TINY) snapped = sign(CORNER, lode)
   end function snap_lode

end module mod_lode_gradient
