module mod_umat_mcss
   implicit none
   private
   public :: umat_mcss

contains

! UMAT wrapper for the MCSS model under the new architecture.
!
! Responsibilities of this wrapper — and ONLY this wrapper:
!   1. Unpack PROPS/STATEV into typed model fields
!   2. Determine problem dimensionality from NDI/NSHR (plane stress is not
!      supported; problem_type stops on it)
!   3. Inflate solver vectors (NTENS) to internal 6-component form
!      (no reordering: solver arrays are in Abaqus order = internal order)
!   4. Call the integrator
!   5. Deflate back to solver NTENS components
!   6. Pack model state back into STATEV
!   7. Compute DDSDDE
!
! Everything below this layer uses named fields and 6-component internal vectors.
! =============================================================================

subroutine umat_mcss(STRESS, STATEV, DDSDDE,       &
                                     SSE, SPD, SCD,                 &
                                     RPL, DDSDDT, DRPLDE, DRPLDT,  &
                                     STRAN, DSTRAN,                 &
                                     TIME, DTIME, TEMP, DTEMP,     &
                                     PREDEF, DPRED, CMNAME,        &
                                     NDI, NSHR, NTENS, NSTATEV,    &
                                     PROPS, NPROPS,                 &
                                     COORDS, DROT, PNEWDT, CELENT, &
                                     DFGRD0, DFGRD1,               &
                                     NOEL, NPT, LAYER, KSPT, KSTEP, KINC)

   use mod_csm_kinds,          only: wp
   use mod_mcss_model,        only: mcss_model_t, mcss_from_props, &
                                    mcss_load_state, mcss_save_state
   use mod_integrate_stress,  only: integrate_stress, integrator_params_t
   use mod_cmname_parser,     only: integrator_name
   use mod_voigt_conventions, only: problem_type, inflate, deflate, deflate_stiffness

   implicit none

   ! --- Standard UMAT arguments ---
   character(80) :: CMNAME
   integer :: NDI, NSHR, NTENS, NSTATEV, NPROPS
   integer :: NOEL, NPT, LAYER, KSPT, KSTEP, KINC
   real(wp) :: SSE, SPD, SCD, RPL, DRPLDT, DTIME, TEMP, DTEMP, PNEWDT, CELENT
   real(wp) :: STRESS(NTENS), STATEV(NSTATEV), DDSDDE(NTENS,NTENS)
   real(wp) :: DDSDDT(NTENS), DRPLDE(NTENS), STRAN(NTENS), DSTRAN(NTENS)
   real(wp) :: TIME(2), PREDEF(1), DPRED(1), COORDS(3)
   real(wp) :: DROT(3,3), DFGRD0(3,3), DFGRD1(3,3)
   real(wp) :: PROPS(NPROPS)

   ! --- Local ---
   type(mcss_model_t)       :: model
   type(integrator_params_t) :: iparams
   integer  :: ptype
   real(wp) :: sig6(6), dstran6(6)
   real(wp) :: D6(6,6)

   ! -----------------------------------------------------------------------
   ! 1. Build model from PROPS + STATEV
   ! -----------------------------------------------------------------------
   model           = mcss_from_props(PROPS)
   iparams%ftol    = model%yield_tol
   iparams%stol    = 1.0e-4_wp
   iparams%dt_min  = model%dt_min
   if (model%max_substeps > 0) iparams%max_substeps = model%max_substeps
   call mcss_load_state(model, STATEV)

   ! -----------------------------------------------------------------------
   ! 2. Determine problem dimensionality
   ! -----------------------------------------------------------------------
   ptype = problem_type(NDI, NSHR)

   ! -----------------------------------------------------------------------
   ! 3. Inflate to 6 components (4->6 padding). Solver arrays are in
   !    Abaqus Voigt order [11,22,33,12,13,23], which is the internal order:
   !    no reordering here. Solvers with another order (e.g. Anura3D) convert
   !    before and after the call (to_internal / from_internal in csm-tensors).
   ! -----------------------------------------------------------------------
   sig6    = inflate(STRESS(1:NTENS), ptype)
   dstran6 = inflate(DSTRAN(1:NTENS), ptype)

   ! -----------------------------------------------------------------------
   ! 4. Integrate — integrator and model work entirely in 6-component space
   ! -----------------------------------------------------------------------
   call integrate_stress(model, sig6, dstran6,              &
                         method=integrator_name(CMNAME),   &
                         iparams=iparams)

   ! -----------------------------------------------------------------------
   ! 5. Deflate back to the solver's NTENS components
   ! -----------------------------------------------------------------------
   STRESS(1:NTENS) = deflate(sig6, ptype)

   ! -----------------------------------------------------------------------
   ! 6. Pack updated state
   ! -----------------------------------------------------------------------
   call mcss_save_state(model, STATEV)

   ! -----------------------------------------------------------------------
   ! 7. Tangent stiffness: compute in 6-component space, deflate to NTENS x NTENS
   ! -----------------------------------------------------------------------
   D6 = model%elastic_stiffness()
   DDSDDE(1:NTENS, 1:NTENS) = deflate_stiffness(D6, ptype)

end subroutine umat_mcss

end module mod_umat_mcss
