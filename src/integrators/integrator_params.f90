! Control parameters shared by all stress integrators (euler_substep, cutting_plane).
!
! Every field has a default, so callers set only what they need, e.g.
!    integrator_params_t(ftol=1.0e-6_wp, max_substeps=500)
! Meaning of each field and the defaults: notes/theory_manual.typ, chapter "Stress integration".

module mod_integrator_params
   use mod_csm_kinds, only: wp
   implicit none
   private

   public :: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   public :: DEFAULT_MAX_SUBSTEPS, DEFAULT_MAX_GROWTH
   public :: DEFAULT_MAX_DRIFT_ITERS, DEFAULT_MAX_INTERSECTION_ITERS
   public :: DEFAULT_MAX_RETURN_ITERS

   integer,  parameter :: DEFAULT_MAX_SUBSTEPS           = 1000
   real(wp), parameter :: DEFAULT_MAX_GROWTH             = 2.0_wp   ! Sloan et al. (2001)
   integer,  parameter :: DEFAULT_MAX_DRIFT_ITERS        = 100
   integer,  parameter :: DEFAULT_MAX_INTERSECTION_ITERS = 1000     ! legacy MCSS value
   integer,  parameter :: DEFAULT_MAX_RETURN_ITERS       = 1000

   type :: integrator_params_t
      real(wp) :: ftol         = 1.0e-8_wp  !! Yield surface tolerance [stress units]
      real(wp) :: stol         = 1.0e-4_wp  !! Relative stress error tolerance for substepping [-]
      real(wp) :: dt_min       = 1.0e-9_wp  !! Minimum pseudo-time substep [-]
      integer  :: max_substeps = DEFAULT_MAX_SUBSTEPS
         !! Euler: substep attempts (accepted + rejected) before the integration fails
      real(wp) :: max_growth   = DEFAULT_MAX_GROWTH
         !! Euler: largest factor a substep may grow by after an accepted step [-]
      integer  :: max_drift_iters = DEFAULT_MAX_DRIFT_ITERS
         !! Euler: drift-correction iterations before the integration fails
      integer  :: max_intersection_iters = DEFAULT_MAX_INTERSECTION_ITERS
         !! Euler: Pegasus iterations for the elastic-plastic split before the integration fails
      integer  :: max_return_iters = DEFAULT_MAX_RETURN_ITERS
         !! Cutting plane: return iterations before the integration fails
   end type integrator_params_t

   type(integrator_params_t), parameter :: DEFAULT_INTEGRATOR_PARAMS = integrator_params_t()

end module mod_integrator_params
