#import "../../notes/template.typ": *
#show: note.with(
  title: "Legacy MCSS implementation notes",
  subtitle: [Review of #code("umat_mcss_legacy.f90") and #code("mcss_functions.f90") to inform the new architecture],
)

#callout([The new-architecture MCSS deliberately departs from this legacy implementation], purple)[
  Results from #code("src/models/mohr_coulomb_ss/") will *not* match legacy except on monotonic,
  shear-free paths. Derivations and evidence: #code("notes/mcss_derivatives.typ") / `.pdf`,
  section "Departures from legacy". Decided 2026-09-27.

  #table(
    columns: (auto, 1fr, 1fr, 1.2fr),
    align: (center, left, left, left),
    table.header([*\#*], [*Legacy*], [*New*], [*Why*]),
    [1], [Softening from $epsilon_q$ of the *total* plastic strain `EpsP`],
         [Softening from *accumulated* $epsilon_q^p = sum epsilon_q (Delta bold(epsilon)^p)$, stored in `STATEV(10)`],
         [MCSS is damage-like: strength must not recover when plastic flow reverses or turns],
    [2], [$epsilon_q$ weights Voigt shear as tensor shear, $4/3 thin epsilon_(12)^2$],
         [Engineering shear, $2/3 dot 1/2 gamma_(12)^2$],
         [Solvers pass engineering shear strains; legacy over-counts shear 4×],
    [3], [$d epsilon_q \/ d bold(epsilon)^p = 0$ when $epsilon_q < 10^(-11)$: no softening term on the first plastic step],
         [Exact one-sided rate $epsilon_q ("dev" bold(m))$],
         [Correct consistency condition from a virgin state],
    [4], [9 state variables], [10 state variables], [Consequence of \#1],
  )
]

= Yield function (Abbo & Sloan 1995)

The yield surface is a *smooth hyperbolic approximation* to Mohr–Coulomb:
$ F = p sin phi + sqrt(J^2 K^2 + a^2 sin^2 phi) - c cos phi $ <yield>
where
- $p = (sigma_1 + sigma_2 + sigma_3)\/3$ is the mean stress;
- $J = sqrt(J_2)$ is the deviatoric stress invariant;
- $K(theta)$ is the Lode-angle-dependent shape function (below);
- $a = 0.0005 thin c cot phi$ is the tip smoothing parameter (small; makes $F$ differentiable at the apex).

This is *not* the simplified $F = q + eta p - c$ form: it is the proper Mohr–Coulomb strength envelope
in $(p, J, theta)$ space. At the transition Lode angle $theta_T$ (`LodeT`), $K$ switches between
$ K = cases(
  cos theta - 1/sqrt(3) sin phi sin theta & |theta| < theta_T quad "(exact Mohr–Coulomb)",
  A - B sin 3 theta & |theta| >= theta_T quad "(polynomial rounding at the corners)"
) $

The active constants use $theta_T = 29.5 degree$ ($A_1, A_2, B_1, B_2$ hard-coded; the $25 degree$ and $30 degree$
options are commented out).

= Stress invariants

$ p &= 1/3 (sigma_1 + sigma_2 + sigma_3) \
  J_2 &= 1/6 [(sigma_1 - sigma_2)^2 + (sigma_1 - sigma_3)^2 + (sigma_2 - sigma_3)^2] + tau_12^2 + tau_23^2 + tau_13^2 \
  J &= sqrt(J_2) \
  J_3 &= det bold(s) quad "(third deviatoric invariant)" \
  theta &= 1/3 arcsin(-(3 sqrt(3))/2 J_3 / J^3), quad theta in [-pi\/6, pi\/6] $

`S3TA` ($sin 3 theta$) is clamped to $[-1, 1]$ before the arcsin to handle floating-point noise.

Legacy Voigt order: $[sigma_11, sigma_22, sigma_33, sigma_12, sigma_23, sigma_13]$ (Anura3D order).
#callout([Note], blue)[
  The new architecture's *internal* order is $[11, 22, 33, 12, 13, 23]$; the UMAT wrapper reorders
  from the solver's convention (#code("src/conventions/voigt_conventions.f90")).
]

= Plastic potential (non-associated)

Same form as the yield function, with the dilation angle $psi$ replacing the friction angle $phi$:
$ G = p sin psi + sqrt(J^2 K_psi^2 + a_psi^2 sin^2 psi) - c cos psi $

Near pure hydrostatic stress ($J -> 0$), $psi$ is linearly interpolated toward $phi$ over
$J in [0, J_0]$ with $J_0 = 0.001$ to avoid the singularity. If $phi = psi$, `DPPDSig = DFDSig`
(associated flow).

= Softening law: exponential decay

A single scalar $eta$ (`factor`, shape parameter) controls the rate:
$ c = c_r + (c_p - c_r) e^(-eta epsilon_q^p), quad
  phi = phi_r + (phi_p - phi_r) e^(-eta epsilon_q^p), quad
  psi = psi_r + (psi_p - psi_r) e^(-eta epsilon_q^p) $
All three parameters soften at the *same rate* with the *same* scalar equivalent plastic strain.
Derivatives:
$ (d c)/(d epsilon_q^p) = -eta (c_p - c_r) e^(-eta epsilon_q^p), quad
  (d phi)/(d epsilon_q^p) = -eta (phi_p - phi_r) e^(-eta epsilon_q^p), quad
  (d psi)/(d epsilon_q^p) = -eta (psi_p - psi_r) e^(-eta epsilon_q^p) $

#callout([#departure What drives $epsilon_q^p$], purple)[
  Legacy evaluates $epsilon_q^p = epsilon_q (bold(epsilon)^p)$ from the *total* plastic strain, recomputing $c, phi, psi$ from it at
  every substep (`CalculateEpsPEq` then `CalculateSofteningParameters` in `MOHRStrainSoftening`);
  the $c, phi, psi$ read from `STATEV` are only used for the first yield check. Strength therefore
  recovers when plastic flow reverses. The new model accumulates $epsilon_q^p$ instead
  (departure 1 above).
]

= Equivalent plastic strain

Deviatoric-only norm (J#sub[2]-plasticity convention):
$ epsilon_q^p = sqrt(2/3 thin bold(e)^p : bold(e)^p) $
where $bold(e)^p$ is the deviatoric part of the plastic strain tensor. Legacy Voigt form
(`CalculateEpsPEq`):
$ epsilon_M^p &= 1/3 (epsilon_1^p + epsilon_2^p + epsilon_3^p), quad e_i^p = epsilon_i^p - epsilon_M^p quad (i = 1, 2, 3) \
  epsilon_q^p &= sqrt(2/3 (e_1^2 + e_2^2 + e_3^2) + 4/3 (epsilon_4^2 + epsilon_5^2 + epsilon_6^2)) $ <legacy-eq>
The legacy comment justifies the $4\/3 = 2 dot 2\/3$ shear factor as "engineering shear strain is 2 × tensorial
shear strain".

#callout([#departure Incorrect shear factor], red)[
  The $4\/3$ factor in @legacy-eq is wrong when the Voigt vector stores *engineering* shear strains
  ($gamma = 2 epsilon_"tensor"$), the convention used throughout this codebase. In full tensor form
  $bold(epsilon) : bold(epsilon) = epsilon_11^2 + epsilon_22^2 + epsilon_33^2 + 2(epsilon_12^2 + epsilon_13^2 + epsilon_23^2)$. Substituting $gamma_(i j) = 2 epsilon_(i j)$:
  $ bold(epsilon) : bold(epsilon) = epsilon_11^2 + epsilon_22^2 + epsilon_33^2 + 1/2 (gamma_12^2 + gamma_13^2 + gamma_23^2) $
  so with engineering shear strains
  $ epsilon_q^p = sqrt(2/3 (e_1^2 + e_2^2 + e_3^2) + 1/3 (gamma_4^2 + gamma_5^2 + gamma_6^2)) . $
  The $4\/3$ factor is only correct if the Voigt vector stores *tensor* (non-doubled) shear components.

  Confirmed by porting the reference Python implementation (`calc_dev_strain_invariant`) to Fortran and
  comparing against `calc_eps_q_inv`, which uses `calc_two_norm_tensor_strain` (applies $1\/2$ to the
  shear terms, equivalent to the $1\/3$ factor). Both agreed; the $4\/3$ formula gave values about 2×
  larger for states with significant plastic shear.

  *Fixed in* #code("src/models/mohr_coulomb_ss/mcss_functions.f90"): the new model uses `calc_eps_q_inv`
  from the invariant library, applied to each plastic strain *increment* and accumulated (departure 1).
]

The derivative $d epsilon_q^p \/ d bold(epsilon)^p$ is `CalculateDerivativesEquivalentPlasticStrainRespectPlasticStrain`; it
is consistent with @legacy-eq and returns zero for $epsilon_q^p < 10^(-11)$ (departure 3).

= Integration schemes

Two schemes, selected by `PROPS(10)`.

== 0: Modified Euler substepping

+ Elastic predictor: $bold(sigma)_"trial" = bold(sigma) + bold(D)^e Delta bold(epsilon)$.
+ If $F(bold(sigma)_"trial") > "FTOL"$: find the elastic–plastic split $alpha$ with the *Pegasus method*
  (secant iteration, max 1000 iterations).
+ Substep the plastic integration with error control.
+ Apply *end-of-step drift correction* (consistent correction, fallback to normal correction).

== 1: Ortiz–Simo (return mapping)

Gradient descent from the elastic predictor back to the yield surface:
$ d lambda &= F / (bold(n) dot bold(D)^e bold(m) - H) \
  H &= ((partial F)/(partial bold(X)_s) dot (d bold(X)_s)/(d epsilon_q^p)) ((d epsilon_q^p)/(d bold(epsilon)^p) dot bold(m)) \
  bold(sigma) &<- bold(sigma) - d lambda thin bold(D)^e bold(m) $
where $bold(X)_s = (c, phi, psi)$ are the softening parameters. Iterates until $|F| < "FTOL"$ or the
counter exceeds the maximum number of iterations.

= State variables

Legacy `STATEV` layout (9 entries):
#table(
  columns: (auto, auto, 1fr),
  table.header([*Index*], [*Symbol*], [*Meaning*]),
  [1], [$c$], [current cohesion],
  [2], [$phi$], [current friction angle (rad)],
  [3], [$psi$], [current dilation angle (rad)],
  [4–9], [$bold(epsilon)^p$], [accumulated (total) plastic strain, Voigt],
)
Initialisation: at `KSTEP = 1` and `KINC = 1` the state is set to the peak values.
The new model adds $epsilon_q^p$ as entry 10 (departure 4).

= Design questions for the new implementation

== Yield function form
Use the full *Abbo & Sloan smooth hyperbolic* form, not a simplified one. The tip smoothing ($a$) and
the Lode-angle-dependent $K$ are both needed for robustness.

Keep the Lode-angle transition constants ($theta_T, A_1, A_2, B_1, B_2$) as named module parameters so
they can be changed without hunting through the code.
#callout([Status], blue)[
  Done: they are fields of `abbo_sloan_params_t` (#code("mcss_types.f90")), overridable through
  `PROPS(14:19)`. Open: $A_1 dots B_2$ should be derived from $theta_T$ rather than set independently
  (see `TODO.md`).
]

== Lode angle dependency
Yes, full $K(theta)$ dependency: required to recover the correct Mohr–Coulomb strength in triaxial
extension vs. compression.

== Softening law
Exponential decay with a single `factor` (shape parameter). All three strength parameters
$(c, phi, psi)$ soften at the same rate. This maps cleanly to `mcss_update_hardening`.

== What to rewrite vs. reuse

*Rewrite* (new module, clean API):
- `calc_yield_fn_mcss(p, J, lode, s3ta, c, phi)`: pure function
- `calc_dF_by_dsig_mcss(sig, c, phi, psi)`: subroutine
- `calc_dg_plas_by_dsig_mcss(sig, c, phi, psi)`: subroutine
- `calc_eps_p_eq(eps_p)`: *do not port*; use `calc_eps_q_inv(calc_dev_strain(...))` from the invariant
  library (see the shear-factor note above)
- `calc_softening_params(eps_p_eq, ...)`: pure function
- `calc_dsoftening_by_deps_p_eq(...)`: pure function

*Keep the logic, adapt the interface*:
- `DetermineElasticProportionPegasusMethod`: rename, clean up intent/kind
- `EndOfStepCorrection`: adapt to the new signature

*Skip* (handled by the generic integrator):
- the `DetermineDSigAndDEpsP` elastoplastic matrix computation; `euler_substep` does this generically.

== Pending `mcss_yield_fn` fix #resolved
The placeholder `mcss_yield_fn` in `mcss_model.f90` used $F = q - phi p - c$, which is dimensionally
wrong ($phi$ in radians used directly as a multiplier on $p$). It has since been replaced by the
Abbo & Sloan form in #code("mcss_functions.f90") (`mcss_yield_fn`), verified by the FD suite.
