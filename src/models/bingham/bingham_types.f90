! Plain-data parameters for the Bingham viscoplastic fluid (from Anura3D).
! No logic here — just data layout. Bingham has no state variables.
module mod_bingham_types
   use mod_csm_kinds, only: wp
   implicit none
   private

   public :: bingham_params_t

   type :: bingham_params_t
      real(wp) :: young     !! Young's modulus, solid regime [kPa]
      real(wp) :: nu        !! Poisson's ratio, solid regime [-]
      real(wp) :: tau_y     !! Yield stress in shear: solid while sqrt(J2) <= tau_y [kPa]
      real(wp) :: viscosity !! Dynamic viscosity, fluid regime [kPa s]
      real(wp) :: k_liquid  !! Liquid bulk modulus, fluid regime [kPa]
      real(wp) :: p_cav     !! Cavitation pressure: mean stress cap in the fluid regime [kPa]
   end type bingham_params_t

end module mod_bingham_types
