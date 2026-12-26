! Plain data for the NorSand model: parameters and state. No logic.

module mod_norsand_types
   use mod_csm_kinds, only: wp
   implicit none
   private

   public :: norsand_params_t, norsand_state_t, NORSAND_STATE_NAMES

   ! State variables in state / STATEV order. Units: G, K, p, p_i [kPa], the rest [-].
   character(len=*), parameter :: NORSAND_STATE_NAMES(13) = [character(len=10) :: &
      "G", "K", "p", "M_theta", "e", "psi_i", "p_i", &
      "eps_p_11", "eps_p_22", "eps_p_33", "gamma_p_12", "gamma_p_13", "gamma_p_23"]

   type :: norsand_params_t
      real(wp) :: G_0       !! Shear modulus at p = -p_ref [kPa]
      real(wp) :: p_ref     !! Reference mean stress, positive [kPa]
      real(wp) :: nG        !! Shear modulus exponent [-]
      real(wp) :: nu        !! Poisson's ratio [-]
      real(wp) :: e_o       !! Initial void ratio [-]
      real(wp) :: Gamma     !! Critical void ratio at 1 kPa [-]
      real(wp) :: lambda_c  !! Slope of the critical state line, natural log [-]
      real(wp) :: R         !! Overconsolidation ratio, sets the initial p_i [-]
      real(wp) :: M_tc      !! Critical stress ratio in triaxial compression [-]
      real(wp) :: N         !! Volumetric coupling coefficient [-]
      real(wp) :: chi_tc    !! Dilatancy coefficient in triaxial compression [-]
      real(wp) :: H_0       !! Hardening modulus at psi = 0 [-]
      real(wp) :: H_y       !! Decrease of the hardening modulus with psi [-]
   end type norsand_params_t

   type :: norsand_state_t
      ! Follow the current stress (norsand_pre_step)
      real(wp) :: G         !! Shear modulus [kPa]
      real(wp) :: K         !! Bulk modulus [kPa]
      real(wp) :: p         !! Mean stress, compression negative [kPa]
      real(wp) :: M_theta   !! Critical stress ratio at the current Lode angle [-]
      ! Follow the plastic strain (norsand_update_hardening)
      real(wp) :: e         !! Void ratio [-]
      real(wp) :: psi_i     !! State parameter at the image pressure, e - e_c(p_i) [-]
      real(wp) :: p_i       !! Image mean stress, compression negative; 0 = not set yet [kPa]
      real(wp) :: eps_p(6)  !! Plastic strain (Voigt, engineering shear) [-]
   end type norsand_state_t

end module mod_norsand_types
