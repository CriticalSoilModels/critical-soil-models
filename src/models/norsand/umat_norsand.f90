! UMAT wrapper for NorSand. Abaqus Voigt order; DDSDDE is the elastic stiffness.
! A STATEV of zeros is a valid start: the first call sets the void ratio and image pressure.

module mod_umat_norsand
   implicit none
   private
   public :: umat_norsand

contains

subroutine umat_norsand(STRESS, STATEV, DDSDDE,       &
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

   use mod_csm_kinds,         only: wp
   use mod_norsand_model,      only: norsand_model_t, norsand_from_props
   use mod_norsand_functions,  only: NORSAND_NSTATEV
   use mod_integrate_stress,  only: integrate_stress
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
   type(norsand_model_t) :: model
   integer  :: ptype
   real(wp) :: sig6(6), dstran6(6)

   model   = norsand_from_props(PROPS)
   ptype   = problem_type(NDI, NSHR)
   sig6    = inflate(STRESS(1:NTENS), ptype)
   dstran6 = inflate(DSTRAN(1:NTENS), ptype)

   call integrate_stress(model, sig6, STATEV(1:NORSAND_NSTATEV), dstran6, &
                         method=integrator_name(CMNAME), iparams=model%iparams)

   STRESS(1:NTENS) = deflate(sig6, ptype)
   DDSDDE(1:NTENS, 1:NTENS) = deflate_stiffness(model%elastic_stiffness(STATEV(1:NORSAND_NSTATEV)), ptype)

end subroutine umat_norsand

end module mod_umat_norsand
