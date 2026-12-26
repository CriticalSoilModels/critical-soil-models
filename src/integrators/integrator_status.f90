! Status codes of the stress integrators: one integer per increment, CSM_OK = 0 when it worked.
!
! Plain integers, so that pure integrators can return them inside a parallel loop and a solver can keep one
! per particle. status_message turns a code into text afterwards, outside the loop.
!
! Every integrator treats a failed increment the same way (finish_increment):
!   - stress and state go back to their values at the start of the increment;
!   - with a status argument the code is returned; without one the program stops with the message.

module mod_integrator_status
   use mod_csm_kinds, only: wp
   implicit none
   private

   public :: CSM_OK, CSM_MAX_SUBSTEPS, CSM_NO_RETURN, CSM_SOFTENING_TOO_STEEP, CSM_NO_INTERSECTION
   public :: CSM_NOT_FINITE, CSM_NO_TANGENT
   public :: status_message, finish_increment

   integer, parameter :: CSM_OK                  = 0
   integer, parameter :: CSM_MAX_SUBSTEPS        = 1   !! Euler: max_substeps attempts used up
   integer, parameter :: CSM_NO_RETURN           = 2   !! stress did not return to the yield surface
   integer, parameter :: CSM_SOFTENING_TOO_STEEP = 3   !! softening as steep as the elastic response, or steeper
   integer, parameter :: CSM_NO_INTERSECTION     = 4   !! Euler: point where the step reaches the surface not found
   integer, parameter :: CSM_NOT_FINITE          = 5   !! NaN or infinite stress or state
   integer, parameter :: CSM_NO_TANGENT          = 6   !! implicit: algorithmic tangent not found

contains

   pure function status_message(status) result(message)
      !! What a status code means.
      integer, intent(in) :: status
      character(len=:), allocatable :: message

      select case (status)
      case (CSM_OK)
         message = "ok"
      case (CSM_MAX_SUBSTEPS)
         message = "max_substeps used up before the end of the increment"
      case (CSM_NO_RETURN)
         message = "the stress did not return to the yield surface"
      case (CSM_SOFTENING_TOO_STEEP)
         message = "softening is at least as steep as the elastic response (n.De.m - H <= 0)"
      case (CSM_NO_INTERSECTION)
         message = "did not find where the step reaches the yield surface"
      case (CSM_NOT_FINITE)
         message = "the stress or state is NaN or infinite"
      case (CSM_NO_TANGENT)
         message = "could not compute the algorithmic tangent"
      case default
         message = "unknown status code"
      end select
   end function status_message

   pure subroutine finish_increment(code, name, sig_start, state_start, sig, state, status)
      !! The end of every integrator: checks the result, undoes a failed increment, and returns the code or stops.
      integer,           intent(in)    :: code             !! what happened
      character(len=*),  intent(in)    :: name             !! the integrator, for the message
      real(wp),          intent(in)    :: sig_start(6), state_start(:)
      real(wp),          intent(inout) :: sig(6), state(:)
      integer, optional, intent(out)   :: status

      character(len=160) :: message
      integer :: final_code

      final_code = code
      if (code == CSM_OK) then
         ! Written so that NaN, which fails every comparison, counts as not finite
         if (.not. (all(abs(sig) <= huge(1.0_wp)) .and. all(abs(state) <= huge(1.0_wp)))) final_code = CSM_NOT_FINITE
      end if

      if (final_code /= CSM_OK) then
         sig   = sig_start
         state = state_start
      end if

      if (present(status)) then
         status = final_code
      else if (final_code /= CSM_OK) then
         message = name//": "//status_message(final_code)
         error stop trim(message)
      end if
   end subroutine finish_increment

end module mod_integrator_status
