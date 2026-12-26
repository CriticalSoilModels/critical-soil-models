! Public API of critical-soil-models: the one module users import, with an
! `only` list so each name's origin stays visible, e.g.
!
!    use critical_soil_models, only: wp, mcss_model_t, mcss_from_props, &
!                                    integrate_stress, INTEGRATION_EULER
!
! Only the names listed below are exported. Internal modules (per-model pure
! physics, UMAT wrappers, CMNAME parsing) stay private to the library. Each model's
! PROPS/STATEV helpers come in two forms: pure functions on plain data (e.g.
! mcss_params_from_props, mcss_state_from_statev; the functional / GPU path) and the
! class-layer wrappers built on them (mcss_from_props, mcss_load_state). Solvers
! that call the Abaqus-style interface link the external UMAT in src/umat.f90.
! Invariants, Voigt helpers and elastic conversions are in csm-tensors.
!
! Voigt order: every model and the UMAT use Abaqus order [11, 22, 33, 12, 13, 23].
! For a solver with a different order, the reorder helpers below (from
! csm-tensors) convert a 6-component vector or 6x6 stiffness, e.g. for Anura3D:
!    sig = to_internal(sig_anura, ANURA3D_ORDER)        ! before the call
!    sig_anura = from_internal(sig, ANURA3D_ORDER)      ! after the call
module critical_soil_models
   ! Kinds
   use mod_csm_kinds,            only: wp

   ! Voigt order conversion (csm-tensors)
   use mod_voigt_conventions,    only: to_internal, from_internal, reorder_stiffness, &
                                       ABAQUS_ORDER, ANURA3D_ORDER

   ! Base type every model extends
   use mod_csm_model,            only: csm_model_t, STATE_NAME_LEN

   ! Continuum elastoplastic tangent on plain arrays (models: csm_model_t%elastoplastic_tangent)
   use mod_csm_tangent,          only: continuum_tangent, TANGENT_SINGULAR_TOL

   ! Stress integration
   use mod_integrate_stress,     only: integrate_stress, INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE, &
                                       INTEGRATION_IMPLICIT
   use mod_euler_substep,        only: euler_substep
   use mod_cutting_plane,        only: cutting_plane
   use mod_implicit_return,      only: implicit_return
   use mod_integrator_params,    only: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS, &
                                       DEFAULT_MAX_SUBSTEPS, DEFAULT_MAX_GROWTH, &
                                       DEFAULT_MAX_DRIFT_ITERS, DEFAULT_MAX_INTERSECTION_ITERS, &
                                       DEFAULT_MAX_RETURN_ITERS

   ! Linear elastic
   use mod_linear_elastic_model, only: linear_elastic_model_t, linear_elastic_model, le_from_props
   use mod_le_types,             only: le_params_t, le_state_t

   ! Mohr-Coulomb strain softening (MCSS)
   use mod_mcss_model,           only: mcss_model_t, mcss_model, mcss_from_props, mcss_load_state, mcss_save_state, &
                                       mcss_initial_statev, mcss_set_params, mcss_props_names
   use mod_mcss_types,           only: mcss_params_t, mcss_state_t, abbo_sloan_params_t, DEFAULT_AS_PARAMS, &
                                       MCSS_STATE_NAMES
   ! MCSS pure PROPS/STATEV conversions on plain data (functional / GPU path)
   use mod_mcss_functions,       only: mcss_params_from_props, mcss_iparams_from_props, &
                                       mcss_state_from_statev, mcss_statev_from_state, &
                                       MCSS_NPROPS, MCSS_NSTATEV, &
                                       mcss_params, mcss_initial_state, mcss_check_params

   ! Bingham viscoplastic fluid: a direct stress update on plain data (no class layer)
   use mod_bingham_types,        only: bingham_params_t
   use mod_bingham_functions,    only: bingham_from_props, bingham_update

   implicit none
   private

   ! Kinds
   public :: wp

   ! Voigt order conversion
   public :: to_internal, from_internal, reorder_stiffness, ABAQUS_ORDER, ANURA3D_ORDER

   ! Base type
   public :: csm_model_t, STATE_NAME_LEN

   ! Tangent
   public :: continuum_tangent, TANGENT_SINGULAR_TOL

   ! Stress integration
   public :: integrate_stress, INTEGRATION_EULER, INTEGRATION_CUTTING_PLANE, INTEGRATION_IMPLICIT
   public :: euler_substep, cutting_plane, implicit_return
   public :: integrator_params_t, DEFAULT_INTEGRATOR_PARAMS
   public :: DEFAULT_MAX_SUBSTEPS, DEFAULT_MAX_GROWTH
   public :: DEFAULT_MAX_DRIFT_ITERS, DEFAULT_MAX_INTERSECTION_ITERS, DEFAULT_MAX_RETURN_ITERS

   ! Linear elastic
   public :: linear_elastic_model_t, linear_elastic_model, le_from_props, le_params_t, le_state_t

   ! MCSS
   public :: mcss_model_t, mcss_model, mcss_from_props, mcss_load_state, mcss_save_state, mcss_initial_statev
   public :: mcss_set_params, mcss_props_names
   public :: mcss_params_from_props, mcss_iparams_from_props, mcss_state_from_statev, mcss_statev_from_state
   public :: MCSS_NPROPS, MCSS_NSTATEV
   public :: mcss_params, mcss_initial_state, mcss_check_params
   public :: mcss_params_t, mcss_state_t, abbo_sloan_params_t, DEFAULT_AS_PARAMS, MCSS_STATE_NAMES

   ! Bingham
   public :: bingham_params_t, bingham_from_props, bingham_update

   ! Utilities
   public :: print_banner

contains

   subroutine print_banner()
      print *, " "
      print *, "---------------------------------------"
      print *, " Critical Soil Models Module for Fortran"
      print *, "             WaveHello"
      print *, "---------------------------------------"
      ! print *, " with contributions from: "
      ! add more contributors here :)
      print *, " "
   end subroutine print_banner

end module critical_soil_models
