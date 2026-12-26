! Empirical correlations for soil properties, for setting up a problem. No soil model uses them.
!
! Plan: if this grows past a handful, move it to its own package, next to csm-tensors. To keep that easy,
! this file must not use anything but the wp kind, and no model may use this file.

module mod_correlations
   use mod_csm_kinds, only: wp
   implicit none
   private
   public :: k0_jaky

   real(wp), parameter :: DEG_TO_RAD = acos(-1.0_wp)/180.0_wp

contains

   elemental function k0_jaky(phi) result(k0)
      !! Coefficient of earth pressure at rest, horizontal / vertical effective stress: K0 = 1 - sin(phi').
      !! Jaky (1944), in its usual simplified form. For normally consolidated soil: an overconsolidated soil has
      !! a higher K0.
      real(wp), intent(in) :: phi   !! effective friction angle [degrees]
      real(wp) :: k0

      k0 = 1.0_wp - sin(phi*DEG_TO_RAD)
   end function k0_jaky

end module mod_correlations
