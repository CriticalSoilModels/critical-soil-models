#import "template.typ": *
#show: note.with(
  title: "Mohr–Coulomb Strain Softening (MCSS)",
  subtitle: [Model math, derivatives, verification and legacy comparison · started 2026-09-27],
)

This note is the single reference for the MCSS model. It derives every quantity the model uses,
ties each equation to the line of code that implements it, records the finite-difference (FD)
evidence, and documents where the new implementation departs from the legacy one. Status tags:
#verified the FD suite agrees with the code;
#failing the FD suite shows the code is wrong;
#proposed a correction not yet implemented;
#departure the new model deliberately differs from legacy.

Code references are `file:line` in the working tree (2026-09-27).
#code("mcss_functions.f90") = #code("src/models/mohr_coulomb_ss/mcss_functions.f90");
legacy code is in #code("legacy/mohr_coulomb_ss/") (#code("umat_mcss_legacy.f90"), #code("mcss_functions.f90")).

= Departures from legacy <sec-departures>

The new-architecture MCSS deliberately differs from the legacy implementation. *Results will not
match legacy except on monotonic, shear-free paths* (e.g. axisymmetric triaxial compression with a
fixed flow direction). Decided 2026-09-27. The same list is in the header of #code("mcss_model.f90").

#table(
  columns: (auto, 1fr, 1fr, 1.3fr),
  align: (center, left, left, left),
  table.header([*\#*], [*Legacy*], [*New*], [*Why*]),
  [1], [Softening from $epsilon_q$ of the *total* plastic strain $bold(epsilon)^p$],
       [Softening from the *accumulated* $epsilon_q^p = sum epsilon_q (Delta bold(epsilon)^p)$, stored in `STATEV(10)`],
       [MCSS is damage-like: strength must never recover when plastic flow reverses or turns. See @sec-accumulated.],
  [2], [$epsilon_q$ weights Voigt shear as tensor shear, $4/3 thin epsilon_(12)^2$],
       [Engineering shear, $2/3 dot 1/2 gamma_(12)^2$],
       [Solvers pass engineering shear strains; legacy over-counts shear 4×. See @sec-eq-strain.],
  [3], [$d epsilon_q \/ d bold(epsilon)^p = 0$ when $epsilon_q < 10^(-11)$: no softening term on the first plastic step],
       [Exact rate $epsilon_q ("dev" bold(m))$ at every state],
       [Correct consistency condition from a virgin state. See @sec-rate.],
  [4], [9 state variables], [10 state variables], [Consequence of \#1. See @sec-statev.],
)

= Conventions <sec-conventions>

- *Voigt order* (internal): $[11, 22, 33, 12, 13, 23]$. Legacy and Anura3D use $[11, 22, 33, 12, 23, 13]$;
  the UMAT wrapper reorders (#code("src/conventions/voigt_conventions.f90")).
- *Sign*: compression negative, so $p < 0$ in compression.
- *Stress-derivative vectors* (e.g. $partial F \/ partial bold(sigma)$) carry *doubled* shear entries:
  slot 4 is $partial F \/ partial sigma_12 + partial F \/ partial sigma_21$. A finite difference that
  perturbs Voigt slot 4 perturbs both tensor entries and reproduces this automatically.
- *Strain vectors* use *engineering* shear, $gamma_(i j) = 2 epsilon_(i j)$. Because of the doubling above,
  $d bold(epsilon)^p = d lambda thin bold(m)$ with $bold(m) = partial G \/ partial bold(sigma)$ is automatically
  an engineering-shear strain vector.
- *Invariants*:
  $ p = 1/3 (sigma_1 + sigma_2 + sigma_3), quad
    J_2 = 1/6 [(sigma_1 - sigma_2)^2 + (sigma_1 - sigma_3)^2 + (sigma_2 - sigma_3)^2] + tau_12^2 + tau_23^2 + tau_13^2, quad
    J = sqrt(J_2), quad J_3 = det bold(s) $
- *Lode angle* (#code("stress_invariants.f90:81-88")), with $sin 3 theta$ clamped to $[-1, 1]$ against round-off:
  $ sin 3 theta = -(3 sqrt(3))/2 J_3 / J^3, quad theta in [-pi\/6, pi\/6]. $ <lode>

= Yield function and plastic potential

== Yield function (Abbo & Sloan 1995)

#code("mcss_functions.f90:55"). A *smooth hyperbolic approximation* to Mohr–Coulomb in $(p, J, theta)$ space
(not the simplified $F = q + eta p - c$ form):
$ F(bold(sigma); c, phi) = p sin phi + sqrt(J^2 K(theta, phi)^2 + a^2 sin^2 phi) - c cos phi $ <yield>
Write $h = sqrt(J^2 K^2 + a^2 sin^2 phi)$ for the square-root kernel (`h_kernel` in code).

*Lode dependence* (#code("calc_K"), #code("mcss_functions.f90:226")). The full $K(theta)$ is needed to recover the
correct strength in triaxial extension vs. compression. With transition angle $theta_T$:
$ K = cases(
  cos theta - 1/sqrt(3) sin phi sin theta & |theta| < theta_T quad "(exact Mohr–Coulomb)",
  (A_1 + A_2 op("sgn")(theta) sin phi) - (B_1 op("sgn")(theta) + B_2 sin phi) sin 3 theta quad & |theta| >= theta_T quad "(corner rounding)"
) $ <K>
$A_1, A_2, B_1, B_2$ depend only on $theta_T$, so they are constants for differentiation. Defaults are the
$theta_T = 29.5 degree$ values (legacy hard-codes these; its $25 degree$ and $30 degree$ sets are commented out). In the
new code they are fields of `abbo_sloan_params_t` (#code("mcss_types.f90")), overridable via `PROPS(14:19)`.
Open item: derive $A_1 dots B_2$ from $theta_T$ instead of setting them independently (`TODO.md`).

*Tip smoothing* (#code("calc_a_smooth"), #code("mcss_functions.f90:262")), with $s$ = `smooth_coeff` (default $0.0005$);
small, it makes $F$ differentiable at the apex:
$ a = s thin c cot phi $ <a>

== Plastic potential (non-associated)

Same form as @yield with the dilation angle $psi$ in place of $phi$:
$ G = p sin psi + sqrt(J^2 K_psi^2 + a_psi^2 sin^2 psi) - c cos psi $
Near pure hydrostatic stress ($J < J_0 = 0.001$), $psi$ is linearly interpolated toward $phi$ to avoid the
singularity. If $phi = psi$ the flow is associated. Only the gradient $bold(m) = partial G \/ partial bold(sigma)$ is used, computed by
the same routine as $partial F \/ partial bold(sigma)$ (@sec-grad) with $psi$ in place of $phi$.

= Stress gradient $partial F \/ partial bold(sigma)$ #verified <sec-grad>

Implemented in #code("calc_dF_dsig_abbo") (#code("mcss_functions.f90:274")). Chain rule through the invariants:
$ (partial F)/(partial bold(sigma)) = (partial F)/(partial p) (partial p)/(partial bold(sigma))
  + (partial F)/(partial J) (partial J)/(partial bold(sigma))
  + (partial F)/(partial J_3) (partial J_3)/(partial bold(sigma)) $

Here $partial F\/partial J$ and $partial F\/partial J_3$ are taken with the *other* invariant held fixed,
so $theta$ varies with both. Differentiating @lode:
$ (partial theta)/(partial J) = -(tan 3 theta)/J, quad
  (partial theta)/(partial J_3) = -sqrt(3)/(2 J^3 cos 3 theta) $

Then, with $K' = partial K \/ partial theta$ (#code("calc_dK_dlode"), line 244):
$ (partial F)/(partial p) = sin phi $
$ (partial F)/(partial J) = (J K)/h (K - tan 3 theta thin K') quad arrow.l #code("line 308") $
$ (partial F)/(partial J_3) = (J^2 K K')/h dot (partial theta)/(partial J_3)
  = -sqrt(3)/2 dot K' dot (J K)/h dot 1/(J^2 cos 3 theta) quad arrow.l #code("line 309") $

`jk_over_H` (line 305) is $J K \/ h$. The invariant gradients come from
#code("stress_invariant_deriv.f90"): $partial J \/ partial bold(sigma) = (partial J_2 \/ partial bold(sigma)) \/ (2J)$
(line 58, zeroed for $J < 10^(-4)$) and $partial J_3 \/ partial bold(sigma)$ (line 74).

*FD evidence:* central difference in each Voigt slot matches to relative error $< 10^(-6)$ at a general
stress in the inner region and at a stress near triaxial compression in the outer region.

= Equivalent plastic strain <sec-eq-strain>

*Definition* (#code("strain_invariants.f90"), #code("voigt_utils.f90:44")): deviatoric-only norm (J#sub[2]-plasticity
convention), with $e_i = epsilon_i - epsilon_v \/ 3$ for $i <= 3$ and engineering shear $gamma_i = epsilon_i$ for $i >= 4$:
$ epsilon_q (bold(epsilon)) = sqrt(2/3 thin bold(e) : bold(e)) = sqrt(2/3) norm(bold(e)), quad
  norm(bold(e))^2 = sum_(i=1)^3 e_i^2 + 1/2 sum_(i=4)^6 gamma_i^2 $ <eq-def>

*Why $1\/2 gamma^2$.* In tensor form $bold(epsilon) : bold(epsilon) = epsilon_11^2 + epsilon_22^2 + epsilon_33^2 + 2(epsilon_12^2 + epsilon_13^2 + epsilon_23^2)$; substituting
$gamma_(i j) = 2 epsilon_(i j)$ gives $1/2 (gamma_12^2 + gamma_13^2 + gamma_23^2)$ for the shear part.

== Legacy shear factor #departure

Legacy (`CalculateEpsPEq`, #code("legacy/.../mcss_functions.f90:928")) computes
$ epsilon_q^("legacy") = sqrt(2/3 (e_1^2 + e_2^2 + e_3^2) + 4/3 (epsilon_4^2 + epsilon_5^2 + epsilon_6^2)) $
justified in its comments as "engineering shear strain is 2 × tensorial". That factor is only right if
the Voigt slots hold *tensor* shear. Abaqus and Anura3D pass *engineering* shear in `DSTRAN`, and $bold(m)$
from a Voigt stress gradient is an engineering-shear vector (@sec-conventions), so @eq-def is the consistent
choice; legacy over-counts the shear contribution 4× (2× in $epsilon_q$ for pure shear). Confirmed by
porting the reference Python `calc_dev_strain_invariant` to Fortran: it agreed with `calc_eps_q_inv`, and
the $4\/3$ formula gave values about 2× larger for states with significant plastic shear.

Legacy's derivative `CalculateDerivativesEquivalentPlasticStrainRespectPlasticStrain` (line 885) is
consistent with its own definition: normal slots reduce to $2 e_i \/ (3 epsilon_q)$ (the scaled "mean" it
subtracts cancels inside $2 epsilon_1 - epsilon_2 - epsilon_3$), shear slots are $4 epsilon_i \/ (3 epsilon_q)$. It returns zero for
$epsilon_q < 10^(-11)$, so legacy has $H = 0$ on the first plastic step from a virgin state (departure 3).

= Softening and the hardening modulus $H$ <sec-H>

== Softening law #departure <sec-soft-law>

#code("mcss_update_hardening"), lines 113–126. A single shape parameter $eta$ (`factor`) controls the rate;
$c, phi, psi$ all soften at the same rate with the same scalar. $epsilon_q^p$ is *accumulated* from the
increments (line 119) and stored as `eps_p_eq` (`STATEV(10)`):
$ epsilon_q^p arrow.l epsilon_q^p + epsilon_q (Delta bold(epsilon)^p), quad
  c = c_r + (c_p - c_r) e^(-eta epsilon_q^p), quad
  phi = phi_r + (phi_p - phi_r) e^(-eta epsilon_q^p), quad
  psi = psi_r + (psi_p - psi_r) e^(-eta epsilon_q^p) $ <soft-law>
Since $epsilon_q >= 0$, $epsilon_q^p$ never decreases, so the strength never increases. Hence
$ (d c)/(d epsilon_q^p) = -eta (c - c_r), quad (d phi)/(d epsilon_q^p) = -eta (phi - phi_r), quad (d psi)/(d epsilon_q^p) = -eta (psi - psi_r) $

=== Why accumulated, not $epsilon_q$ of the total strain <sec-accumulated>

MCSS is a damage-like model: plastic flow degrades the material, and further plastic flow in *any*
direction must never make it stronger. "Permanent" plastic strain means it is not recovered on
*unloading*; it does not prevent later plastic flow in the opposite direction. Example, simple shear:
yield to the right ($gamma^p = +0.01$), unload, then yield to the left until $gamma^p = 0$. The soil has
undergone $0.02$ of plastic shearing but its total plastic strain is zero.

*How legacy does it.* `MOHRStrainSoftening` evaluates $epsilon_q^p = epsilon_q (bold(epsilon)^p)$ from the *total* plastic strain
(`CalculateEpsPEq`) and recomputes $c, phi, psi$ from it at every substep (`CalculateSofteningParameters`).
The $c, phi, psi$ read from `STATEV` only serve the first yield check; the total $bold(epsilon)^p$ is the real state.
This model did the same before 2026-09-27. Under that law:
- reversing the plastic flow reduces $epsilon_q^p$ and *recovers strength*: in the example above $c$
  returns to peak;
- when the flow direction turns (non-proportional loading), $epsilon_q^p$ grows by the length of the
  resultant, not the path, so damage is under-counted;
- the rate becomes $(partial epsilon_q \/ partial bold(epsilon)^p) dot bold(m) = 2 \/ (3 epsilon_q^p) (sum_(i<=3) e_i m_i + 1/2 sum_(i>=4) gamma_i m_i)$, which
  depends on the history and can be negative. The code used @deq anyway, which by Cauchy–Schwarz
  overestimated $|H|$ on non-proportional paths (FD: 992.47 vs 110.60 before the change).

The two laws agree exactly on monotonic loading with a fixed flow direction (triaxial compression,
one-way simple shear), which is why the difference is easy to miss. They differ under cyclic
loading, active/passive reversals, rotating principal stresses and large-deformation (MPM) paths.
The regression test `hardening: reversal keeps softening` applies $Delta bold(epsilon)^p = [a, -a, 0, 0, 0, 0]$ and then its
negative: $bold(epsilon)^p$ returns to zero, $epsilon_q^p = 2 a sqrt(4\/3)$, and $c$ keeps decreasing.

*Storage.* $epsilon_q^p$ is an explicit state variable rather than being carried implicitly by $c, phi, psi$ (which
the exponential law would allow via $c arrow.l c_r + (c - c_r) e^(-eta Delta epsilon_q)$). It is the standard output for
strain localisation, works for any softening law, and stays defined when $c_p = c_r$.

== Definition and sign convention of $H$

Consistency during plastic flow, with internal variables $bold(kappa) = (c, phi)$ that evolve with $lambda$:
$ d F = (partial F)/(partial bold(sigma)) dot d bold(sigma) + (partial F)/(partial bold(kappa)) dot (d bold(kappa))/(d lambda) d lambda = 0, quad
  d bold(sigma) = bold(D)^e (d bold(epsilon) - d lambda thin bold(m)) $
Solving for $d lambda$ with $bold(n) = partial F \/ partial bold(sigma)$:
$ d lambda = (bold(n) dot bold(D)^e d bold(epsilon))/(bold(n) dot bold(D)^e bold(m) - H), quad
  H := (partial F)/(partial bold(kappa)) dot (d bold(kappa))/(d lambda) = lr((d F)/(d lambda)|)_(bold(sigma) "fixed") $ <H-def>
This matches #code("euler_substep.f90:138"). $H > 0$ means $F$ grows with plastic flow at fixed stress,
i.e. the surface shrinks: *softening*. The last form of @H-def is what the FD check measures.
For MCSS ($psi$ evolves but does not enter $F$):
$ H = ( (partial F)/(partial c) (d c)/(d epsilon_q^p) + (partial F)/(partial phi) (d phi)/(d epsilon_q^p) ) (d epsilon_q^p)/(d lambda) quad arrow.l #code("line 208") $ <H-chain>

== $partial F \/ partial c$ #verified

From @yield and @a, $partial a \/ partial c = a \/ c = s cot phi$:
$ (partial F)/(partial c) = -cos phi + (a sin^2 phi)/h (partial a)/(partial c)
  = -cos phi + (s thin a sin phi cos phi)/h quad arrow.l #code("line 175") $ <dFdc>
The intermediate form $a^2 sin^2 phi \/ (c h)$ divides by $c$ and gives $0\/0 = "NaN"$ for a cohesionless
material ($c = 0$); the code used it until 2026-09-27. The final form is finite at $c = 0$.

== $partial F \/ partial phi$ #verified

$ (partial F)/(partial phi) = p cos phi + c sin phi
  + 1/h ( J^2 K (partial K)/(partial phi) + a sin^2 phi (partial a)/(partial phi) + a^2 sin phi cos phi ) quad arrow.l #code("line 195") $
with, from @K and @a,
$ (partial K)/(partial phi) = cases(
  -1/sqrt(3) cos phi sin theta & |theta| < theta_T quad arrow.l #code("line 180"),
  (A_2 op("sgn")(theta) - B_2 sin 3 theta) cos phi & |theta| >= theta_T quad arrow.l #code("line 182")
), quad
(partial a)/(partial phi) = -(s thin c)/(sin^2 phi) quad arrow.l #code("line 190") $

The FD tests check $(partial F \/ partial c) thin dot(c) + (partial F \/ partial phi) thin dot(phi)$ in the inner region only; the outer
branch of $partial K \/ partial phi$ is not yet exercised.

== Equivalent plastic strain rate $d epsilon_q^p \/ d lambda$ #verified <sec-rate>

$epsilon_q$ is positively homogeneous of degree 1, $epsilon_q (d lambda thin bold(m)) = d lambda thin epsilon_q (bold(m))$ for $d lambda >= 0$. With
the accumulation law @soft-law and $d bold(epsilon)^p = d lambda thin bold(m)$:
$ (d epsilon_q^p)/(d lambda) = epsilon_q ("dev"(bold(m))) quad arrow.l #code("lines 205–206") $ <deq>
This is exact at every state, independent of the loading history. $H >= 0$ always for MCSS (pure
softening), because $d c \/ d epsilon_q^p <= 0$, $d phi \/ d epsilon_q^p <= 0$, and $partial F \/ partial c < 0$, $partial F \/ partial phi > 0$ in the
compressive range.

= State variables <sec-statev>

#table(
  columns: (auto, auto, 1fr, auto),
  align: (center, center, left, center),
  table.header([*Index*], [*Symbol*], [*Meaning*], [*Legacy*]),
  [1], [$c$], [current cohesion [kPa]], [same],
  [2], [$phi$], [current friction angle [rad]], [same],
  [3], [$psi$], [current dilation angle [rad]], [same],
  [4–9], [$bold(epsilon)^p$], [total plastic strain, Voigt (output only; does not drive softening)], [drives softening],
  [10], [$epsilon_q^p$], [accumulated equivalent plastic strain, drives softening], [—],
)
Layout defined only in `mcss_load_state` / `mcss_save_state` (#code("mcss_model.f90")). Legacy
initialises the state to peak values at `KSTEP = 1`, `KINC = 1`.

= Stress integration

The new model uses the generic modified-Euler integrator (#code("src/integrators/euler_substep.f90")),
which calls only the deferred procedures of `csm_model_t`. Legacy offers two schemes, selected by
`PROPS(10)`; they are recorded here for comparison.

*Legacy 0: modified Euler substepping.*
+ Elastic predictor: $bold(sigma)_"trial" = bold(sigma) + bold(D)^e Delta bold(epsilon)$.
+ If $F(bold(sigma)_"trial") > "FTOL"$: find the elastic–plastic split $alpha$ with the *Pegasus method*
  (secant iteration, max 1000 iterations).
+ Substep the plastic integration with error control.
+ Apply *end-of-step drift correction* (consistent correction, fallback to normal correction).

The new integrator follows the same steps generically (replacing legacy's `DetermineDSigAndDEpsP`), but
is not a faithful port: its Pegasus split (`find_yield_intersection`) is capped at 50 iterations, and
its drift correction (`correct_drift`) omits $H$ from the denominator and has no normal-correction
fallback or convergence check. It also has no substep cap, so a step that fails at `dt_min` loops
forever (review finding, not yet fixed).

*Legacy 1: Ortiz–Simo (return mapping).* Gradient descent from the elastic predictor back to the yield surface:
$ d lambda = F / (bold(n) dot bold(D)^e bold(m) - H), quad
  bold(sigma) <- bold(sigma) - d lambda thin bold(D)^e bold(m) $
with $H$ as in @H-def, iterating until $|F| < "FTOL"$ or the iteration limit. Not yet ported
(`integrate_stress` stops with "ortiz_simo not yet implemented").

= FD checks

Source: #code("test/fd_checks.f90") (generic, any `csm_model_t`) and
#code("test/test_mcss_derivatives_suite.f90"). Run with `fpm test -- test_mcss_derivatives`.

== Method

*Flow rule*, central difference in each Voigt slot, step $h_sigma = 10^(-4)$ kPa:
$ (partial F)/(partial sigma_i) approx (F(bold(sigma) + h_sigma bold(e)_i) - F(bold(sigma) - h_sigma bold(e)_i))/(2 h_sigma) $

*Hardening modulus*, the last form of @H-def: copy the model (`allocate(..., source=model)`), advance
its state with `update_hardening(h_λ m)` and `update_hardening(2 h_λ m)`, and difference $F$ at fixed
$bold(sigma)$ with a second-order *forward* difference:
$ H approx (-3 F_0 + 4 F_1 - F_2)/(2 h_lambda), quad F_k = F(bold(sigma); bold(kappa) "after" k h_lambda bold(m)), quad h_lambda = 10^(-7) $
Only $lambda >= 0$ is physical. With a monotonic softening variable a *negative* step also advances
$epsilon_q^p$, so a central difference would measure nothing useful.

*Step sizes.* Stresses are $O(100)$ kPa and $F = O(10)$: truncation error $O(h_sigma^2) approx 10^(-8)$,
round-off $approx 10^(-16) dot 10 \/ 10^(-4) = 10^(-11)$. For $lambda$ the curvature scales with $eta^2 = 10^4$,
giving truncation $O(h_lambda^2 eta^3) approx 10^(-8)$ relative. Tolerances: $10^(-6)$ for the flow rule and
$10^(-5)$ for $H$, both relative.

*Pitfalls handled by the tests.*
- The test state must be consistent: $c, phi, psi$ are produced by `mcss_update_hardening` from
  $epsilon_q^p$, never set by hand, otherwise the FD and analytic values describe different states.
- $epsilon_q$ has a kink at zero increment, so only forward (positive-$lambda$) differences are meaningful.
- The flow-rule tests assert which Abbo–Sloan region ($|theta| < theta_T$ or not) the stress lies in.

== Results (2026-09-27)

Material: $G = 10^4$ kPa, $nu = 0.3$, $c_p\/c_r = 10\/2$ kPa, $phi_p\/phi_r = 30\/20 degree$,
$psi_p\/psi_r = 10\/0 degree$, $eta = 100$, default Abbo–Sloan constants.
General stress $bold(sigma) = [-150, -80, -100, 20, 10, -15]$ kPa;
near-TXC stress $[-200, -100, -100.5, 0.2, 0, 0]$ kPa.

#table(
  columns: (auto, 1fr, auto),
  align: (left, left, center),
  table.header([*Test*], [*State*], [*Result*]),
  [flow rule], [inner region, peak], [pass],
  [flow rule], [outer region, peak], [pass],
  [$H$], [virgin], [pass],
  [$H$], [pre-strain $parallel bold(m)$, $epsilon_q^p = 0.005$], [pass],
  [$H$], [pre-strain $gamma_13 = 0.006$ (non-proportional)], [pass],
  [$H$], [$c_p = c_r = 0$ (cohesionless), virgin], [pass],
)

All 43 tests in the full suite pass under LFortran 0.61 and gfortran 15.2 with identical results.

*History.* The first run (total-strain law, $c$-dividing $partial F \/ partial c$) failed two cases:
non-proportional (analytic 992.47 vs FD 110.60, fixed by @sec-accumulated) and cohesionless
(analytic NaN vs FD 1000.57, fixed by @dFdc).

= Open items

+ Add an outer-region ($|theta| >= theta_T$) case for $H$.
+ Single-element driver tests (triaxial, simple shear, cyclic shear) through the full integrator.
+ Before any legacy-vs-new single-element comparison, account for the differences in @sec-departures.
+ Derive the Abbo–Sloan constants $A_1 dots B_2$ from $theta_T$ (see `TODO.md`).
+ Port the Ortiz–Simo return mapping.
