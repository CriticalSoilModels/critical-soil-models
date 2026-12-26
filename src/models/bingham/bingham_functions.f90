! Bingham viscoplastic fluid (from Anura3D): stress update on plain data.
!
! Below yield (sqrt(J2) <= tau_y, tested on the start-of-increment stress) the
! material is linear elastic. Above it the stress is replaced by a Newtonian
! fluid stress: liquid pressure from the volumetric strain increment, plus
! 2*mu*edot (normal) and mu*gammadot (shear) from the strain rate, with the
! mean stress capped at the cavitation pressure. Compression negative; 6
! components in Abaqus Voigt order (the model treats every shear slot alike).
!
! The physics is in pure functions (GPU path). bingham_update is a thin,
! non-pure entry point that also logs through stdlib_logger, which a GPU
! kernel cannot do (see notes/theory_manual.typ, "Design principles: GPU path").
! Equations, decisions and the legacy comparison: notes/theory_manual.typ,
! Bingham chapter. No UMAT wrapper yet (deferred).

module mod_bingham_functions
   use mod_csm_kinds,         only: wp
   use mod_bingham_types,     only: bingham_params_t
   use mod_stress_invariants, only: calc_p_inv, calc_J2_inv
   use mod_strain_invariants, only: calc_eps_vol_inv, calc_dev_strain
   use mod_voigt_utils,       only: calc_dev_stress
   use mod_elastic_utils,     only: calc_stiffness_GK, calc_K_from_G_nu, calc_G_from_E_nu
   use stdlib_logger,         only: global_logger
   implicit none
   private

   public :: bingham_from_props, bingham_update
   public :: bingham_is_solid, bingham_solid_stress, bingham_fluid_stress

contains

   pure function bingham_from_props(props) result(params)
      !! PROPS: 1 E [kPa], 2 nu [-], 3 tau_y [kPa], 4 mu [kPa s], 5 K_l [kPa], 6 p_cav [kPa]
      real(wp), intent(in) :: props(:)
      type(bingham_params_t) :: params

      params%young     = props(1)
      params%nu        = props(2)
      params%tau_y     = props(3)
      params%viscosity = props(4)
      params%k_liquid  = props(5)
      params%p_cav     = props(6)
   end function bingham_from_props

   subroutine bingham_update(params, sig, deps, dt)
      !! Update the stress over one increment. Not pure: logs when dt <= 0 in the
      !! fluid regime. The fluid stress is rebuilt from the strain rate, which
      !! needs dt > 0; with no time elapsed nothing changes, so the stress is
      !! returned unchanged (a zero rate would instead wipe the shear stress).
      type(bingham_params_t), intent(in)    :: params
      real(wp),               intent(inout) :: sig(6)   !! Stress, updated in place [kPa]
      real(wp),               intent(in)    :: deps(6)  !! Strain increment (engineering shear) [-]
      real(wp),               intent(in)    :: dt       !! Time increment [s]

      character(len=120) :: msg

      if (bingham_is_solid(params, sig)) then
         sig = bingham_solid_stress(params, sig, deps)
         return
      end if

      if (dt <= 0.0_wp) then
         write(msg, '("fluid regime with dt = ", es10.3, ": no time elapsed, stress unchanged")') dt
         call global_logger%log_warning(trim(msg), module="mod_bingham_functions", &
                                        procedure="bingham_update")
         return
      end if

      sig = bingham_fluid_stress(params, sig, deps, deps / dt)
   end subroutine bingham_update

   pure function bingham_is_solid(params, sig) result(solid)
      !! Regime switch on the start-of-increment stress: solid while sqrt(J2) <= tau_y.
      type(bingham_params_t), intent(in) :: params
      real(wp),               intent(in) :: sig(6)
      logical :: solid

      solid = sqrt(calc_J2_inv(calc_dev_stress(sig, calc_p_inv(sig)))) <= params%tau_y
   end function bingham_is_solid

   pure function bingham_solid_stress(params, sig, deps) result(sig_new)
      !! Linear isotropic elastic step: sig + D^e deps.
      type(bingham_params_t), intent(in) :: params
      real(wp),               intent(in) :: sig(6), deps(6)
      real(wp) :: sig_new(6)

      real(wp) :: G

      G       = calc_G_from_E_nu(params%young, params%nu)
      sig_new = sig + matmul(calc_stiffness_GK(G, calc_K_from_G_nu(G, params%nu)), deps)
   end function bingham_solid_stress

   pure function bingham_fluid_stress(params, sig, deps, rate) result(sig_new)
      !! Newtonian fluid stress with liquid pressure and cavitation cap:
      !!   p_l = p + K_l deps_v  (p of the start-of-increment stress)
      !!   sig_ii = p_l + 2 mu edot_ii,  sig_ij = mu gammadot_ij
      !! If p >= p_cav, or p_l > p_cav, the stress is hydrostatic p_cav.
      type(bingham_params_t), intent(in) :: params
      real(wp),               intent(in) :: sig(6), deps(6)
      real(wp),               intent(in) :: rate(6)   !! Strain rate (engineering shear) [1/s]
      real(wp) :: sig_new(6)

      real(wp) :: p, p_liquid, dev_rate(6)

      p        = calc_p_inv(sig)
      p_liquid = p + params%k_liquid * calc_eps_vol_inv(deps)

      if (p >= params%p_cav .or. p_liquid > params%p_cav) then
         sig_new = [params%p_cav, params%p_cav, params%p_cav, 0.0_wp, 0.0_wp, 0.0_wp]
         return
      end if

      dev_rate     = calc_dev_strain(rate, calc_eps_vol_inv(rate))
      sig_new(1:3) = p_liquid + 2.0_wp * params%viscosity * dev_rate(1:3)
      sig_new(4:6) = params%viscosity * dev_rate(4:6)
   end function bingham_fluid_stress

end module mod_bingham_functions
