! Dispatch wrapper for stress integration methods.
!
! Provides a single call site for all integrators so that model UMATs
! and test drivers do not call integrators directly.  The method is
! selected at runtime via a string, enabling comparison across methods
! without recompilation.
!
! Named constants (use these — do not write bare string literals):
!   INTEGRATION_EULER       = "euler"
!   INTEGRATION_CUTTING_PLANE = "cutting_plane"  (cutting-plane return, Ortiz & Simo 1986)
!   INTEGRATION_IMPLICIT    = "implicit"     (backward Euler return, fortnum solver;
!                                             call implicit_return directly for its
!                                             algorithmic tangent)
!
! A failed increment (no convergence, NaN, ...) leaves stress and state as they were. With the status argument
! the caller gets a code (CSM_OK = 0; status_message gives the text); without it the program stops.
!
! Not pure: it logs a warning for the cutting plane, and the implicit method uses fortnum's solver,
! which is not pure. Inside do concurrent call euler_substep or cutting_plane directly; both are pure.

module mod_integrate_stress
   use mod_csm_kinds,     only: wp
   use mod_csm_model,     only: csm_model_t
   use mod_euler_substep,     only: euler_substep
   use mod_cutting_plane,     only: cutting_plane
   use mod_implicit_return,   only: implicit_return
   use mod_integrator_params, only: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   use mod_integrator_status, only: status_message, CSM_OK, CSM_MAX_SUBSTEPS, CSM_NO_RETURN, &
                                    CSM_SOFTENING_TOO_STEEP, CSM_NO_INTERSECTION, CSM_NOT_FINITE, CSM_NO_TANGENT
   use stdlib_logger,         only: global_logger
   implicit none
   private
   public :: integrate_stress
   public :: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   public :: INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE, INTEGRATION_IMPLICIT
   public :: status_message, CSM_OK, CSM_MAX_SUBSTEPS, CSM_NO_RETURN, CSM_SOFTENING_TOO_STEEP
   public :: CSM_NO_INTERSECTION, CSM_NOT_FINITE, CSM_NO_TANGENT

   character(len=*), parameter :: INTEGRATION_EULER      = "euler"
   character(len=*), parameter :: INTEGRATION_CUTTING_PLANE = "cutting_plane"
   character(len=*), parameter :: INTEGRATION_IMPLICIT      = "implicit"

contains

   subroutine integrate_stress(model, sig, state, deps, method, iparams, status)
      !! Integrate the stress state by one increment using the named method.
      !!
      !! model   — concrete csm_model_t (provides yield_fn, flow_rule, etc.)
      !! sig     — stress vector [6], updated in place
      !! state   — state variables [model%n_state()], updated in place; start from model%initial_state
      !! deps    — strain increment [6]
      !! method  — integration method name; use the INTEGRATION_* constants
      !! iparams — tolerances and step-size limits (optional; defaults used if absent)
      !! status  — CSM_OK or the reason the increment failed (optional; if absent, a failure stops the program)
      class(csm_model_t),        intent(in)           :: model
      real(wp),                  intent(inout)        :: sig(6)
      real(wp),                  intent(inout)        :: state(:)
      real(wp),                  intent(in)           :: deps(6)
      character(len=*),          intent(in)           :: method
      type(integrator_params_t), intent(in), optional :: iparams
      integer,                   intent(out), optional :: status

      character(len=80) :: msg
      integer :: n_reversed

      select case(trim(method))

      case(INTEGRATION_EULER)
         call euler_substep(model, sig, state, deps, iparams, status)

      case(INTEGRATION_CUTTING_PLANE)
         call cutting_plane(model, sig, state, deps, iparams, n_reversed, status)
         if (n_reversed > 0) then
            write(msg, '("negative plastic multiplier in ", i0, " iteration(s)")') n_reversed
            call global_logger%log_warning(trim(msg), module="mod_integrate_stress", procedure="cutting_plane")
         end if

      case(INTEGRATION_IMPLICIT)
         call implicit_return(model, sig, state, deps, iparams, status=status)

      case default
         ! A mistake in the calling program, not a failed increment
         error stop "integrate_stress: unknown integration method"

      end select
   end subroutine integrate_stress

end module mod_integrate_stress
