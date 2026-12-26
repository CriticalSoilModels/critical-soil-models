! Plain data for Mohr-Coulomb with strain-rate effects (MCSR). No logic.

module mod_mcsr_types
   use mod_csm_kinds, only: wp
   implicit none
   private

   public :: mcsr_params_t, mcsr_state_t, MCSR_STATE_NAMES

   ! State variables in state / STATEV order. Units: G, K [kPa], sum_rate [1/s], the rest [-].
   character(len=*), parameter :: MCSR_STATE_NAMES(13) = [character(len=10) :: &
      "G", "K", "dilation", "I_coeff", "eps_p_eq", &
      "eps_p_11", "eps_p_22", "eps_p_33", "gamma_p_12", "gamma_p_13", "gamma_p_23", &
      "n_rate", "sum_rate"]

   type :: mcsr_params_t
      real(wp) :: G_0       !! Shear modulus at the reference rate [kPa]
      real(wp) :: nu        !! Poisson's ratio [-]
      real(wp) :: M_tc      !! Critical stress ratio in triaxial compression [-]
      real(wp) :: N         !! Volumetric coupling coefficient [-]
      real(wp) :: D_min     !! Peak dilatancy; negative = dilates and is stronger [-]
      real(wp) :: h         !! Dilatancy peaks at a plastic strain of 1/h [-]
      real(wp) :: alpha_G   !! Rate exponent of the shear modulus [-]
      real(wp) :: alpha_K   !! Rate exponent of the bulk modulus [-]
      real(wp) :: alpha_D   !! Rate exponent of the dilatancy [-]
      real(wp) :: D_part    !! Particle diameter [mm]
      real(wp) :: G_s       !! Specific gravity [-]
      real(wp) :: I_0       !! Reference value of I_coeff, below which rate has no effect
      logical  :: smooth    !! Average the strain rate over n_smooth increments
      integer  :: n_smooth  !! Increments in that average
   end type mcsr_params_t

   type :: mcsr_state_t
      real(wp) :: G         !! Shear modulus at the current rate [kPa]
      real(wp) :: K         !! Bulk modulus at the current rate [kPa]
      real(wp) :: dilation  !! Current dilatancy D [-]
      real(wp) :: I_coeff   !! Inertial coefficient, not below I_0
      real(wp) :: eps_p_eq  !! Accumulated equivalent plastic strain [-]
      real(wp) :: eps_p(6)  !! Plastic strain (Voigt, engineering shear) [-]
      real(wp) :: n_rate    !! Increments in the rate average so far [-]
      real(wp) :: sum_rate  !! Sum of strain rates for the average [1/s]
   end type mcsr_state_t

end module mod_mcsr_types
