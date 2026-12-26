#import "template.typ": *
#show: note.with(
  title: "critical-soil-models: theory manual",
  subtitle: [Conventions, stress integration and constitutive models · started 2026-09-27],
)

This manual is the single reference for the library's math and physics. It derives every quantity
the code uses, ties each equation to the line that implements it, records the verification evidence,
and documents where the implementation departs from the legacy code. Chapters: shared conventions;
the generic stress integrator; one chapter per constitutive model (currently MCSS). Status tags:
#verified the FD suite agrees with the code;
#failing the FD suite shows the code is wrong;
#proposed a correction not yet implemented;
#departure the new model deliberately differs from legacy;
#tested implemented and covered by tests (not an FD derivative check).

Code references are `file:line` in the working tree. Paths starting `csm-tensors/` are in the shared
library `../csm-tensors` (invariants, Voigt helpers and elastic conversions moved there on 2026-09-30).
#code("mcss_functions.f90") = #code("src/models/mohr_coulomb_ss/mcss_functions.f90");
legacy code is in #code("legacy/mohr_coulomb_ss/") (#code("umat_mcss_legacy.f90"), #code("mcss_functions.f90")).

= Design principles: GPU path <ch-principles>

The library is built so the constitutive models can later run inside GPU kernels (OpenACC, OpenMP
target, CUDA Fortran), where polymorphic dispatch, allocatables, I/O and `error stop` are unavailable
or impractical. This shapes every layer. Recorded here 2026-09-30, from #code("ARCHITECTURE.md")
("Model Development Workflow", "Layered Structure") and #code("notes/future_considerations.md") §7.

*Two calling paths from the same library.*
- _Research / CPU:_ integrator (`integrate_stress`, `euler_substep`, `cutting_plane`, taking `class(csm_model_t)`)
  → abstract type → concrete model → pure functions.
- _HPC / GPU:_ a flat, per-model integrator → pure functions directly; no `class()`, no dynamic dispatch.
  Not built yet: the plan is to write each integrator algorithm once and instantiate it per model
  (e.g. INCLUDE templates), once the pure layer exists for at least two models.

*Rules.*
+ *Physics lives in pure procedures* (`*_functions.f90`) that take plain-data `*_params_t` / `*_state_t`
  and explicit arguments: no `class()`, no allocatables, no I/O, no `error stop`. They are the
  `!$acc routine seq` candidates.
+ *`*_params_t` and `*_state_t` are plain data*: no allocatable components, no procedure pointers, no
  type-bound procedures. They are shared by both paths (and are the structure-of-arrays building blocks
  for MPM consumers).
+ *Integrators are free procedures, not methods.* The integration method and `integrator_params_t` are
  passed in by the caller; they are never stored on a model.
+ *The class layer is a thin CPU convenience.* `csm_model_t` and its extensions wrap the pure functions
  for the research path and the generic integrators. Keep it shallow: a model's needs are met in the
  pure layer, not by adding levels to the type hierarchy.
+ *A model need not use the class layer.* A model that is not a yield-surface return (e.g. Bingham's fluid
  regime, @ch-bingham) is a pure update on plain data, called directly by its UMAT wrapper.

*CPU-only constructs in the current integrators* (acceptable on the research path; the flat GPU
integrators must replace them):
- `stdlib_logger` warnings in the cutting plane (@sec-cp-negative): I/O.
- Failure (@sec-status): the explicit integrators return a status code, but still `error stop` when called without the `status` argument. A returned status is the GPU form,
  which also fits returning `PNEWDT < 1` to the solver.

*Considered and rejected (2026-09-30):* a root abstract type above `csm_model_t` with a type-bound
`update_stress(sig, deps, dt)` and the integrator choice stored on the model. It grows the class layer,
moves integration into methods and puts non-plain data (an allocatable method string) on the model,
against rules 3–4.

= Conventions <sec-conventions>

- *Voigt order*: Abaqus order $[11, 22, 33, 12, 13, 23]$ everywhere: inside every model and integrator *and*
  at the UMAT boundary (`STRESS`, `STRAN`, `DSTRAN`, `DDSDDE`), so the wrappers never reorder (decided
  2026-09-30). Anura3D and the legacy models use $[11, 22, 33, 12, 23, 13]$; a solver with another order
  converts before and after the call with `to_internal`, `from_internal`, `reorder_stiffness` and
  `ANURA3D_ORDER` (#code("csm-tensors/src/voigt/voigt_conventions.f90"), exported by `critical_soil_models`).
  These take 6-component vectors; the 2D orders $[11, 22, 33, 12]$ coincide.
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
- *Lode angle* (#code("csm-tensors/src/invariants/stress_invariants.f90:84-91")), with $sin 3 theta$ clamped to $[-1, 1]$ against round-off:
  $ sin 3 theta = -(3 sqrt(3))/2 J_3 / J^3, quad theta in [-pi\/6, pi\/6]. $ <lode>

= Stress integration <sec-integration>

Every model uses the generic modified-Euler integrator with automatic substepping
(#code("src/integrators/euler_substep.f90"), after Sloan et al. 2001). It calls only the deferred procedures
of `csm_model_t` (yield function, gradients, $H$, state update), so nothing in this chapter
is model-specific; the MCSS values quoted come from the MCSS tests. Control parameters live in `integrator_params_t` (#code("src/integrators/integrator_params.f90"), shared by both integrators);
every field has a default:

#table(
  columns: (auto, auto, 1fr),
  table.header([*Field*], [*Default*], [*Meaning*]),
  [`ftol`], [$10^(-8)$], [yield surface tolerance (MCSS: `PROPS(10)`)],
  [`stol`], [$10^(-4)$], [relative stress error tolerance per substep],
  [`dt_min`], [$10^(-9)$], [smallest pseudo-time substep (MCSS: `PROPS(12)`)],
  [`max_substeps`], [1000], [substep *attempts*, accepted + rejected, before the increment fails (MCSS: `PROPS(11)`, 0 = default)],
  [`max_growth`], [2], [largest substep growth factor after an accepted step],
  [`max_drift_iters`], [100], [drift-correction iterations before the increment fails],
  [`max_intersection_iters`], [1000], [Pegasus iterations for the elastic–plastic split before the increment fails (legacy value)],
  [`max_return_iters`], [1000], [cutting plane: return iterations before the increment fails (@sec-cutting-plane)],
)

== Consistency condition and the hardening modulus $H$ <sec-consistency>

Consistency during plastic flow, with internal variables $bold(kappa)$ that evolve with the plastic multiplier $lambda$:
$ d F = (partial F)/(partial bold(sigma)) dot d bold(sigma) + (partial F)/(partial bold(kappa)) dot (d bold(kappa))/(d lambda) d lambda = 0, quad
  d bold(sigma) = bold(D)^e (d bold(epsilon) - d lambda thin bold(m)) $
Solving for $d lambda$ with $bold(n) = partial F \/ partial bold(sigma)$:
$ d lambda = (bold(n) dot bold(D)^e d bold(epsilon))/(bold(n) dot bold(D)^e bold(m) - H), quad
  H := (partial F)/(partial bold(kappa)) dot (d bold(kappa))/(d lambda) = lr((d F)/(d lambda)|)_(bold(sigma) "fixed") $ <H-def>
This is the denominator in `euler_step` (#code("euler_substep.f90:165")) and in the drift correction (@sec-drift). $H > 0$ means $F$ grows with plastic flow at fixed stress,
i.e. the surface shrinks: *softening*. Each model supplies $H$ through `hardening_modulus`; the last form of @H-def is what the FD check
(#code("test/fd_checks.f90")) measures, for any model.

== Continuum elastoplastic tangent #tested <sec-tangent>

For a Newton solver (element-driver; later the UMAT `DDSDDE`). Substituting $d lambda$ from @H-def into
$d bold(sigma) = bold(D)^e (d bold(epsilon) - d lambda thin bold(m))$:
$ d bold(sigma) = bold(D)^"ep" d bold(epsilon), quad
  bold(D)^"ep" = bold(D)^e - ((bold(D)^e bold(m)) (bold(n)^T bold(D)^e)) / (bold(n) dot bold(D)^e bold(m) - H) $ <D-ep>
(#code("src/core/csm_tangent.f90:54")). Not symmetric unless $bold(m) parallel bold(n)$ (MCSS: $psi != phi$).
Two identities follow, and the tests use them: with $s = -H \/ (bold(n) dot bold(D)^e bold(m) - H)$,
$ bold(n)^T bold(D)^"ep" = s thin bold(n)^T bold(D)^e, quad bold(D)^"ep" bold(m) = s thin bold(D)^e bold(m), $
so for perfect plasticity ($H = 0$) a plastic strain rate along $bold(m)$ gives no stress rate, and no strain rate
moves the stress off the surface.

*Continuum, not consistent.* @D-ep is the tangent of the rate equations at the end-of-increment state. It is
not the derivative of either integrator's $Delta bold(sigma)(Delta bold(epsilon))$: Euler substepping with error control and drift
correction has no closed-form derivative, and neither integrator is a closed-point return. So Newton with
$bold(D)^"ep"$ converges faster than with $bold(D)^e$ but not quadratically; the error grows with the increment.

*Implementation* (decided 2026-10-01):
- `continuum_tangent(stiff_e, n_vec, m_vec, H, stiff_ep, is_singular)`, a pure subroutine on plain arrays
  (#code("src/core/csm_tangent.f90"); GPU path, exported). It does not decide whether the point is plastic.
- `csm_model_t%elastoplastic_tangent(sig, state, ftol, stiff_ep)` (#code("src/core/csm_model.f90:139")), a concrete
  (not deferred) binding written once from the deferred procedures; a model may override it.
  Elastic if $F(bold(sigma)) < -"ftol"$ (line 156); otherwise @D-ep. A subroutine, not a function, because it logs.
- Per-model pure wrapper for the GPU path: `mcss_continuum_tangent` (#code("mcss_functions.f90:233")). Linear
  elastic has none (always elastic).
- element-driver's `csm_update` returns `elastoplastic_tangent` at the end stress, with `iparams%ftol`.

*Elastic or plastic.* Decided by the yield function at the end stress, not by the integrator: an increment that
unloads ends inside the surface and gets $bold(D)^e$. An elastic increment that ends exactly on the surface would
get $bold(D)^"ep"$, harmless for a Newton tangent. The integrators are unchanged.

*Singular denominator.* $bold(n) dot bold(D)^e bold(m) - H <= 10^(-10) |bold(n) dot bold(D)^e bold(m)|$ (`TANGENT_SINGULAR_TOL`, line 47):
softening at least as steep as the elastic response, or $bold(n) = bold(0)$. The pure function returns
$bold(D)^e$ and `is_singular`; the method logs a warning (stdlib `global_logger`) and returns $bold(D)^e$. The cutting
plane `error stop`s on the same condition (@sec-cutting-plane).

*Evidence* (#code("test/test_tangent_suite.f90"), 2026-10-01). Identities above to $10^(-10) |bold(D)^e|$ for $H = plus.minus 500, 0$;
singular cases ($H = bold(n) dot bold(D)^e bold(m)$, $H = 2 bold(n) dot bold(D)^e bold(m)$, $bold(n) = bold(0)$) return $bold(D)^e$ exactly; linear elastic
and an MCSS isotropic state return $bold(D)^e$. On the MCSS surface after simple shear past yield, the integrated
$Delta bold(sigma)$ for $Delta bold(epsilon) = h bold(d)$ approaches $bold(D)^"ep" h bold(d)$ at $O(h)$ along two loading directions:

#table(
  columns: (auto, auto, auto, auto, auto),
  table.header([*Integrator*], [*$bold(d)$*], [*$h = 10^(-5)$*], [*$10^(-6)$*], [*$10^(-7)$*]),
  [Euler], [simple shear], [$2.3 times 10^(-4)$], [$2.3 times 10^(-5)$], [$2.3 times 10^(-6)$],
  [Euler], [mixed], [$3.8 times 10^(-4)$], [$3.8 times 10^(-5)$], [$3.8 times 10^(-6)$],
  [cutting plane], [simple shear], [$6.6 times 10^(-6)$], [$1.6 times 10^(-12)$], [$3.1 times 10^(-12)$],
  [cutting plane], [mixed], [$6.9 times 10^(-4)$], [$6.9 times 10^(-5)$], [$6.9 times 10^(-6)$],
)
(relative error $|Delta bold(sigma) - bold(D)^"ep" h bold(d)| \/ |bold(D)^"ep" h bold(d)|$). In the rounded triaxial corner
(axial compression with equal lateral strains, $theta = 30 degree > theta_T = 29.5 degree$), Euler along the path:
$1.0 times 10^(-4)$, $1.0 times 10^(-5)$, $1.0 times 10^(-6)$ (test `MCSS triaxial corner`). Steep softening (`factor` = $10^8$ after yield) makes
$H > bold(n) dot bold(D)^e bold(m)$; the method returns $bold(D)^e$ and logs.

*In element-driver* (MCSS drained triaxial, 1000 increments of 0.01%, measured 2026-10-01, elastic
$->$ continuum tangent): Euler mean Newton iterations per increment 33.5 $->$ 15.8 at 50 kPa and
20.7 $->$ 3.0 at 100 kPa (max 106 $->$ 5); cutting plane 40.6 $->$ 19.2 and 41.3 $->$ 35.5. Before the peak 2--4
iterations; after it, bimodal (3 or 35--45), which suggests iterates switching between loading and
unloading under softening. At 200 kPa both integrators now *fail* at increment 166, the snap-back of
element-driver I13 ($H > E m_1 n_1$ at the peak): no nearby solution under axial strain control, and the
elastic-tangent iteration had jumped to a distant one. Open (@sec-bug-log).

== Algorithm <sec-substep>

+ *Elastic predictor*: $bold(sigma)_"tr" = bold(sigma) + bold(D)^e Delta bold(epsilon)$. If $F(bold(sigma)_"tr") < "ftol"$ the step is elastic.
+ *Elastic–plastic split* (line 76, @sec-split): find $alpha in [0, 1]$ where the elastic path
  $bold(sigma) + alpha Delta bold(sigma)^e$, $Delta bold(sigma)^e = bold(D)^e Delta bold(epsilon)$, crosses the surface. The plastic part is
  $Delta bold(epsilon)_"ep" = (1 - alpha) Delta bold(epsilon)$, integrated over pseudo-time $T in [0, 1]$.
+ *Substep of size $Delta T$*. Each explicit step (`euler_step`, line 140) solves the consistency condition
  @H-def for $d lambda >= 0$ and returns $Delta bold(sigma) = bold(D)^e (Delta bold(epsilon) - d lambda thin bold(m))$. Two estimates:
  $ Delta bold(sigma)_1 = Delta bold(sigma)(bold(sigma), bold(kappa)), quad
    Delta bold(sigma)_2 = Delta bold(sigma)(bold(sigma) + Delta bold(sigma)_1, bold(kappa) + Delta bold(kappa)_1), quad
    Delta bold(epsilon) = Delta T thin Delta bold(epsilon)_"ep" $
  The state array is copied before and put back after the second estimate, so a rejected substep
  leaves no trace.
+ *Error estimate* (line 107):
  $ R = (1/2 norm(Delta bold(sigma)_1 - Delta bold(sigma)_2)) / max(norm(bold(sigma) + 1/2 (Delta bold(sigma)_1 + Delta bold(sigma)_2)), 10^(-12)) $ <err>
+ *Reject* if $R > "stol"$ (line 110): shrink toward the size the estimate predicts will pass,
  $ Delta T arrow.l max(q Delta T, Delta T_min), quad q = 0.9 sqrt("stol" \/ R) $ <shrink>
+ *Accept* otherwise: $bold(sigma) arrow.l bold(sigma) + 1/2 (Delta bold(sigma)_1 + Delta bold(sigma)_2)$, advance the state by the average plastic
  strain, drift-correct if $|F| > "ftol"$ (@sec-drift), $T arrow.l T + Delta T$, then (lines 126–130)
  $ Delta T arrow.l min(g Delta T, 1 - T), quad
    g = cases(min(q, 1) & "if the previous attempt was rejected",
              min(q, g_max) & "otherwise") $ <grow>
  with $q$ from @shrink evaluated with $max(R, 10^(-12))$ and $g_max$ = `max_growth`.
+ *Attempt cap* (line 94): every attempt, accepted or rejected, counts toward `max_substeps`. When
  it is exceeded the increment fails (@sec-status). This is what catches a step that keeps
  failing at $Delta T_min$ (@shrink cannot shrink it further), which previously looped forever.

== Why the growth cap

Growth is not needed for correctness: error control rejects any substep that is too inaccurate. The
cap is about not wasting work and not over-trusting @err.
- *Reject/retry cycles.* Without the cap, $q$ in @grow is unbounded as $R -> 0$: with the
  $10^(-12)$ floor, $q = 0.9 sqrt(10^(-4) \/ 10^(-12)) approx 9000$. The next substep then takes the whole remaining
  increment, fails, and is recomputed smaller. Each failure costs two stress evaluations and two
  state copies, all discarded.
- *A small $R$ can be a coincidence.* $R$ compares two estimates at the start and end of the substep;
  they can agree while both being poor, for instance when the path crosses the Abbo–Sloan transition
  $theta_T$ or during the fast early part of exponential softening. A small $R$ on one substep says
  little about a substep thousands of times larger. Capping growth at $g_max = 2$ (Sloan et al. 2001;
  legacy uses 1.1) keeps each substep within a factor of two of a size that has been shown to work.
- *No growth right after a rejection* (Sloan et al. 2001). The previous code intended this but its
  guard, `dt_sub = min(dt_sub, 1 - t_sub)`, repeated the line before it and did nothing. Fixed
  2026-09-27.

== Elastic–plastic split and the unloading check <sec-split>

`find_yield_intersection` (line 172). Let $F_0 = F(bold(sigma))$; the caller guarantees $F(bold(sigma) + Delta bold(sigma)^e) > "ftol"$.
- $F_0 < -"ftol"$ (start inside): Pegasus on $[0, 1]$.
- $F_0 >= -"ftol"$ (start on the surface): check the loading direction (line 195),
  $ cos theta_(n sigma) = (bold(n) dot Delta bold(sigma)^e) / (norm(bold(n)) norm(Delta bold(sigma)^e)) $
  where $theta_(n sigma)$ is the angle between $bold(n)$ and $Delta bold(sigma)^e$. If $cos theta_(n sigma) >= -"LOAD_TOL"$ ($10^(-6)$) the step loads from the start: $alpha = 0$. Otherwise the path *unloads
  into the elastic region and re-crosses the surface within the same increment*; `find_reentry`
  (line 205) scans $N = 10$ points for the first outside point and the last inside point before it,
  refining the bracket up to 3 times, then runs Pegasus on it. If no inside point is resolved the
  excursion is below resolution and $alpha = 0$.
- Pegasus (`pegasus`) fails after `max_intersection_iters` (@sec-status).

*Why the direction at the start is enough.* The routine only receives the total strain increment
$Delta bold(epsilon)$; the strain history *within* the increment is unknown. Like every UMAT, the integrator therefore
assumes the strain is applied proportionally over the increment, $bold(epsilon)(alpha) = bold(epsilon)_0 + alpha Delta bold(epsilon)$, $alpha in [0, 1]$.
"Unloading" means unloading along this assumed path. While the path is elastic the stress is
$ bold(sigma)(alpha) = bold(sigma)_0 + alpha Delta bold(sigma)^e, quad Delta bold(sigma)^e = bold(D)^e Delta bold(epsilon), $
a straight line in stress space (exact when $bold(D)^e$ is constant, as for MCSS). Along it,
$ f(alpha) = F(bold(sigma)_0 + alpha Delta bold(sigma)^e), quad f'(0) = bold(n) dot Delta bold(sigma)^e, quad bold(n) = partial F \/ partial bold(sigma) |_(bold(sigma)_0), $
so with $f(0) approx 0$ the sign of $bold(n) dot Delta bold(sigma)^e$ says whether the path heads outside (loading) or inside
(unloading). For a fixed state the yield surface is convex (Abbo–Sloan is), so $f$ is a convex function
of $alpha$. Hence:
- $f'(0) >= 0$ implies $f(alpha) >= 0$ for all $alpha > 0$: the path cannot dip inside later, so no unloading is missed;
- $f'(0) < 0$ together with $f(1) > 0$ (guaranteed by the caller) implies exactly one re-crossing, which
  the scan brackets.

*Limitations.*
- The true strain path inside the increment is invisible to any UMAT; if it zig-zags, only smaller
  increments help.
- With stress-dependent elastic stiffness (e.g. NorSand, $G(p)$), the elastic path
  $bold(sigma)(alpha)$ is curved, not straight. The sign of $bold(n) dot Delta bold(sigma)^e$ is still the correct first-order test at the
  start, but the scan along $bold(sigma)_0 + alpha Delta bold(sigma)^e$ and the convexity argument become approximations.
  Revisit when porting such a model.

*History.* The unloading check was never implemented and never decided. Legacy skips it explicitly
(#code("umat_mcss_legacy.f90:461-462"): "Calculate the direction of the stress path --> missing. It is
assumed that the direction is always outside the yield surface"), and the first architecture
prototype (`e28cdb8`, 2026-03-21) carried the assumption over without comment, with a 50-iteration
Pegasus cap. Added 2026-09-28 following Sloan et al. (2001). A pure elastic unload was always caught
by the elastic check on $bold(sigma)_"tr"$; what was missed is the unload-then-reload increment, which was then
integrated as plastic from the start point.

*Evidence.* Single-element test `unload-reload in one increment matches fine path`: from a shear
state on the surface, one reverse increment $Delta gamma_12 = -0.02$ (elastic range $approx 2 tau_y \/ G approx 0.012$) is
compared with the same reversal in 200 increments. With the check: relative difference $4.9 times 10^(-6)$
in stress and $2.8 times 10^(-6)$ in $epsilon_q^p$. With the old $alpha = 0$ behaviour (mutation): $58%$ and $66%$.

== Drift correction <sec-drift>

`correct_drift` (line 284), after Sloan et al. (2001) and legacy `EndOfStepCorrection`. Each iteration
starts from $F_0 = F(bold(sigma), bold(kappa))$ and stops when $|F_0| < "ftol"$:
+ *Consistent correction* (stress and state):
  $ d lambda = F_0 / (bold(n) dot bold(D)^e bold(m) - H), quad bold(sigma)_c = bold(sigma) - d lambda thin bold(D)^e bold(m), quad bold(kappa)_c = bold(kappa)(d lambda thin bold(m)) $
  accepted only if the denominator is positive, $d lambda >= 0$ and $|F(bold(sigma)_c, bold(kappa)_c)| <= |F_0|$.
+ Otherwise restore the state and apply the *normal correction* (stress only):
  $ bold(sigma) arrow.l bold(sigma) - F_0 / (bold(n) dot bold(n)) bold(n) $
  The Voigt $bold(n)$ carries doubled shear entries, so to first order this changes $F$ by exactly $-F_0$.
+ After `max_drift_iters` without reaching the surface the increment fails (@sec-status).

*Departures from the previous code and from legacy.* The previous `correct_drift` left $H$ out of the
denominator and had neither the fallback nor a convergence check. The $d lambda >= 0$ condition is new
relative to Sloan and legacy: a consistent correction with $d lambda < 0$ would run plastic flow backwards,
and with the accumulated $epsilon_q^p$ (@sec-accumulated) that would *add* damage rather than remove it. Legacy's
normal correction also updates $bold(epsilon)^p$ without updating $c, phi, psi$; here the normal correction
leaves the whole state unchanged.

*Evidence.* The single-element tests exercise the consistent correction on every plastic substep. As
a coverage check, forcing the normal correction on every iteration (mutation) still passes all four,
so the fallback returns to the surface and keeps the damage invariants.

== Failed increments and status codes <sec-status>

Every integrator has an optional last argument `status`, a plain integer. The codes are in `mod_integrator_status`;
`status_message(status)` gives the text.

#table(
  columns: (auto, auto, 1fr),
  table.header([*Code*], [*Name*], [*Meaning*]),
  [0], [`CSM_OK`], [worked],
  [1], [`CSM_MAX_SUBSTEPS`], [Euler: `max_substeps` attempts used up],
  [2], [`CSM_NO_RETURN`], [the stress did not return to the yield surface (any integrator)],
  [3], [`CSM_SOFTENING_TOO_STEEP`], [Euler: $bold(n) dot bold(D)^e bold(m) - H = 0$; cutting plane: $<= 0$],
  [4], [`CSM_NO_INTERSECTION`], [Euler: Pegasus did not converge],
  [5], [`CSM_NOT_FINITE`], [NaN or infinite stress or state],
  [6], [`CSM_NO_TANGENT`], [implicit: algorithmic tangent not found],
)

- On failure stress and state go back to their values at the start of the increment.
- Without `status` a failure is an `error stop`, as before. The UMATs still work this way.
- The check for NaN is new (2026-12-26). NaN fails every comparison, so Euler used to accept such a step.
- An integer rather than a derived type with a message, because the caller may keep one per particle and set it
  inside a parallel loop.

== Remaining gaps

- The UMATs could use the status to set `PNEWDT < 1` (let the solver cut the step).
- No test triggers the normal-correction fallback naturally; it is covered only by the mutation check.

== Cutting-plane return #tested <sec-cutting-plane>

#code("src/integrators/cutting_plane.f90") (implemented 2026-09-30), selected by `_INTEG_CUTTING_PLANE` in CMNAME.
Reference: M. Ortiz and J. C. Simo, "An analysis of a new class of integration algorithms for
elastoplastic constitutive relations", _Int. J. Numer. Meth. Eng._ 23, 353–366 (1986): Table I (p. 358),
Eqs. (9)–(11), Fig. 2.

=== Algorithm

The paper splits the rate equations into an elastic predictor and a plastic relaxation (its Eqs. 5–8),
then relaxes iteratively. At iterate $i$ it linearises the yield function about $(bold(sigma)^((i)), bold(q)^((i)))$ (Eq. 9), discretises
the relaxation (Eq. 10) and sets the linearised $phi$ to zero, giving (Eq. 11)
$ Delta gamma = phi^((i)) / (bold(nu)^((i)) : bold(D)^((i)) : bold(r)^((i)) - bold(nu)^((i)) : bold(B)^((i)) dot bold(h)^((i)) - bold(xi)^((i)) dot bold(h)^((i))) . $
With the paper's symbols mapped to ours, $phi -> F$, $bold(nu) -> bold(n)$, $bold(r) -> bold(m)$, $bold(xi) dot bold(h) -> H$, $Delta gamma -> Delta lambda$, and $bold(B) = bold(0)$
(no elastic–plastic coupling in our models), the implementation (line 28) is:
$ bold(sigma)^((0)) = bold(sigma)_n + bold(D)^e Delta bold(epsilon), quad bold(kappa)^((0)) = bold(kappa)_n; quad "stop if" F^((0)) < "ftol" $
$ Delta lambda^((k)) &= F^((k)) / (bold(n)^((k)) dot bold(D)^(e,(k)) bold(m)^((k)) - H^((k))) quad arrow.l #code("line 67") \
  bold(sigma)^((k+1)) &= bold(sigma)^((k)) - Delta lambda^((k)) bold(D)^(e,(k)) bold(m)^((k)) \
  bold(kappa)^((k+1)) &= bold(kappa)^((k)) "advanced by" Delta bold(epsilon)^p = Delta lambda^((k)) bold(m)^((k)) quad arrow.l #code("line 87") $ <cp-iter>
until $|F^((k+1))| < "ftol"$ (line 90). Each linearisation defines a straight "cut" $phi = 0$; the iterate is projected
onto it with $bold(D)^e$ as the metric. The cuts become tangent to the yield surface in the limit, where the
paper states consistency is restored at a quadratic rate (Fig. 2). Only first derivatives are used.

=== Departures from the paper

- *Absolute tolerance.* The paper stops at $|phi^((i+1))| <= "TOL" |phi^((0))|$ (Table I, step v). Here $|F| < "ftol"$,
  the same absolute yield tolerance as the Euler integrator (`PROPS(10)` for MCSS).
- *Linear stress update.* The paper evaluates $bold(sigma) = bold(sigma)(bold(epsilon)^e, bold(q))$ from a possibly nonlinear elastic law;
  here the update is $bold(sigma) arrow.l bold(sigma) - Delta lambda bold(D)^e bold(m)$ with $bold(D)^e$ re-evaluated at each iterate. Identical for constant $bold(D)^e$ (MCSS).
- *Failure modes, not addressed in the paper:* denominator $<= 0$ (softening exceeds the elastic
  stiffness, line 71) and `max_return_iters` exceeded (line 93) both fail the increment (@sec-status).
- *Negative $Delta lambda$* is allowed and logged (@sec-cp-negative); the paper's Kuhn–Tucker condition (2b)
  requires $dot(gamma) >= 0$ but the iteration does not enforce it.

=== Negative $Delta lambda$ <sec-cp-negative>

*Decision (2026-09-30):* do not stop. The iteration continues; `update_hardening` with $Delta lambda < 0$ still
*accumulates* damage ($epsilon_q^p$ grows by $|Delta lambda| thin epsilon_q ("dev" bold(m))$), on the reasoning that later iterations may
reverse the overshoot. The increment is logged through the stdlib logger, by `integrate_stress` since 2026-12-26 so that `cutting_plane` is pure. Originally, for each iteration:
```
WARN: negative plastic multiplier: iteration 2, dlambda = -2.1892E-09, F = -2.3131E-05
```
*Alternative (open, to be tested):* sign the deviatoric plastic strain increment by the flow direction, so
an overshoot correction removes the damage the overshoot added instead of adding more.

*Finding.* With softening the first cut *systematically overshoots inside* the surface, so iteration 2
has $Delta lambda < 0$ on almost every plastic increment. In the single-element suite: 4941 warnings, all at
iteration 2, $Delta lambda in [-1.3 times 10^(-6), -10^(-12)]$, with $F approx -10^(-5)$ kPa at the overshoot. The convexity
argument that suggests iterates approach from outside does not survive the linearisation of the
softening term. The damage added per overshoot is $O(10^(-9))$ here, but the *log volume* would be one line
per Gauss point per increment in a real analysis (open).

=== Verification

- The three path-invariant single-element tests (simple shear and isochoric compression to residual,
  cyclic simple shear) pass under the cutting plane (@sec-single-element).
- *Convergence to Euler.* Simple shear to $gamma_12 = 0.03$, compared with Euler in 3000 increments:
  #table(
    columns: (auto, auto, auto),
    table.header([*Increments*], [*Rel. stress error*], [*Rel. $epsilon_q^p$ error*]),
    [30], [$8.7 times 10^(-3)$], [$4.7 times 10^(-4)$],
    [300], [$8.7 times 10^(-4)$], [$4.3 times 10^(-5)$],
    [3000], [$8.7 times 10^(-5)$], [$4.3 times 10^(-6)$],
  )
  First order in the increment size (no substepping). The test requires the errors to decrease and the
  finest to be below $10^(-3)$.
- *$H$ does not change the converged answer.* Dropping $H$ from the denominator (mutation) passes every test:
  each iteration re-evaluates $F$ with the updated state, so the fixed point $F = 0$ is independent of $H$;
  $H$ should only affect how fast the iteration converges (iteration counts not yet measured). Skipping the state update (mutation) fails the tests.
- The "one increment matches the fine path" test stays Euler-only: without substepping the cutting
  plane's accuracy depends on the increment size.

=== Reference implementations

#table(
  columns: (auto, 1fr, 1fr),
  table.header([], [*MCSR* (#code("legacy/mohr_coulomb_sr/mcsr_cutting_plane.f90"))], [*Legacy MCSS* (`MCSS_Ortiz_Simo_Integration`)]),
  [$bold(n), bold(m), H$ per iteration], [Partly: the hardening derivative `a` and the dilatancy are frozen before the loop], [Yes],
  [State per iteration], [Only $M$ and the stress ratio], [Yes ($c, phi, psi$ from $bold(epsilon)^p$)],
  [Iteration cap], [Returns the unconverged stress silently], [Returns the unconverged stress silently; prints the iteration count on every call],
  [Denominator / $Delta lambda$ sign], [Not checked], [Not checked],
  [Defects], [`eta_yu = Mu - dil_u*(1.0 * No)` before the loop vs `(1.0 - No)` inside it], [Elastic branch sets `EpsP(:) = 0`, wiping the accumulated plastic strain],
)
The generic implementation follows the legacy MCSS structure (which matches the paper) without these
defects; they are logged in @sec-bug-log.

== Implicit return #tested <sec-implicit>

#code("src/integrators/implicit_return.f90") (implemented 2026-12-16), selected by `_INTEG_IMPLICIT` in CMNAME
or `INTEGRATION_IMPLICIT`; called directly, `implicit_return(model, sig, deps, iparams, stiff_alg)` also returns the
algorithmic tangent. Generic: it uses only the deferred procedures of `csm_model_t`. The nonlinear solve
and the tangent products come from fortnum (pinned git dependency, `fpm.toml`).

=== Residual

From the elastic trial stress $bold(sigma)^"tr" = bold(sigma)_n + bold(D)^e Delta bold(epsilon)$ (line 83; elastic if $F(bold(sigma)^"tr") < "ftol"$, line 86), the
unknowns are $bold(sigma)$ (the end stress) and $Delta lambda$:
$ bold(m) &= partial G \/ partial bold(sigma) (bold(sigma); bold(kappa)_n) quad arrow.l #code("line 158") \
  bold(kappa) &= bold(kappa)_n "advanced by" Delta bold(epsilon)^p = Delta lambda thin bold(m) quad arrow.l #code("line 159") \
  bold(R)_sigma &= bold(sigma) - bold(sigma)^"tr" + Delta lambda thin bold(D)^e bold(m) = bold(0) quad arrow.l #code("line 160") \
  R_F &= F(bold(sigma); bold(kappa)) = 0 quad arrow.l #code("line 161") $ <impl-res>
Backward Euler in $bold(sigma)$ and $bold(kappa)$; the flow direction is evaluated at the end stress but the *start* state $bold(kappa)_n$.
That choice makes the plastic strain that returns the stress and the one that drives the hardening the same
vector without adding the internal variables as unknowns (possible with the state array,
at the cost of model-specific scaling). Fully implicit in $bold(kappa)$ would take $bold(m)(bold(sigma); bold(kappa))$; the difference is
$O(Delta lambda thin Delta bold(kappa) thin partial bold(m) \/ partial bold(kappa))$, second order in the increment for MCSS ($psi$ softens).

*Scaling.* Solved in $bold(x) = [bold(sigma) \/ s, thin Delta lambda thin d \/ s]$ with residual $[bold(R)_sigma \/ s, thin R_F \/ s]$, $s = max(max_i |sigma_i^"tr"|, 1 "kPa")$ and
$d = max_(i j) |D^e_(i j)|$ (lines 97, 109), so all seven unknowns and residuals are $O(1)$ and the solver's absolute
tolerance is $"ftol" \/ s$.

*Solver.* fortnum `multiroot_hybrids` (line 111): Powell's hybrid method as in MINPACK `hybrd` (dogleg trust
region, forward-difference Jacobian, Broyden updates); success only when $||bold(R)||_infinity <= "ftol" \/ s$. Start from the
first cutting-plane step $Delta lambda_0 = F^"tr" \/ (bold(n) dot bold(D)^e bold(m) - H)$ (zero if that denominator is not positive, line 106). No
model supplies second derivatives: the Jacobian is by finite differences. Failure (iteration cap
`max_return_iters` or stagnation) fails the increment, as for the other integrators; a
negative $Delta lambda$ at the root also does (@sec-status).

=== Algorithmic tangent

$bold(R)(bold(x), Delta bold(epsilon)) = bold(0)$ at the root, so by the implicit function theorem
$ (d bold(x)) / (d Delta bold(epsilon)) = - bold(J)_x^(-1) (partial bold(R)) / (partial Delta bold(epsilon)), quad (partial bold(R)_sigma) / (partial Delta bold(epsilon)) = - bold(D)^e \/ s, quad (partial R_F) / (partial Delta bold(epsilon)) = bold(0), quad bold(D)^"alg" = s (d bold(x)_(1:6)) / (d Delta bold(epsilon)) $
(lines 184, 191), without differentiating the iterations: fortnum `multiroot_jvp`, one solve per strain
component (line 189). $bold(J)_x$ is re-evaluated by central differences at the root, step $epsilon_"mach"^(1\/3) max(|x_j|, 1)$ (line 205),
error $O(h^2)$. Non-symmetric for $psi != phi$, like $bold(D)^"ep"$.

=== Verification

#code("test/test_implicit_return_suite.f90") (7 tests) and two public-API tests; all pass (gfortran 12.2).
Numbers from a probe with the suite's material (MCSS, $p_0 = -100$ kPa, yielded in simple shear then 10
more increments of $10^(-4)$):
#table(
  columns: (1fr, auto),
  table.header([*Check*], [*Result*]),
  [$bold(D)^"alg"$ vs central differences of the step ($h = 10^(-7)$), simple shear / mixed / triaxial corner ($theta = 30 degree$)], [$2.2 times 10^(-9)$ / $3.8 times 10^(-9)$ / $5.1 times 10^(-7)$ (test: $< 10^(-5)$)],
  [$||bold(D)^"alg" - bold(D)^"ep"|| \/ ||bold(D)^"ep"||$ for $|Delta bold(epsilon)| = 10^(-5), 10^(-6), 10^(-7)$], [$4.9 times 10^(-4)$, $4.9 times 10^(-5)$, $4.9 times 10^(-6)$: $O(|Delta bold(epsilon)|)$],
  [Mixed path $20 times 10^(-4)$ in $N = 1, 10, 100$ steps vs Euler ($"stol" = 10^(-8)$)], [$4.9 times 10^(-3)$, $5.7 times 10^(-4)$, $5.8 times 10^(-5)$: first order],
  [One step of $2 times 10^(-2)$ (10× the path above)], [Implicit converges in one solve ($epsilon_q^p = 1.054 times 10^(-2)$); Euler with $"stol" = 10^(-8)$ exceeds `max_substeps`],
  [Cost per plastic step ($10^(-4)$, mixed)], [Implicit 26 µs, with tangent 68 µs; Euler substepping 17 µs],
)

=== Open

- Exact Jacobian instead of finite differences: a pure MCSS residual differentiated by fortad (forward
  vector mode, 7 directions), checked against this finite-difference version.
- UMAT: `DDSDDE` is still $bold(D)^e$ (bug log 09-27); `stiff_alg` is available but needs `UNSYMM` for $psi != phi$.
- Behaviour under softening steeper than the elastic response (the Euler bug of 10-02) not yet probed.

== Design note: shared return step (not adopted) <sec-design-shared>

Drift correction and the cutting-plane return perform the same core step,
$ d lambda = F / (bold(n) dot bold(D)^e bold(m) - H), quad bold(sigma) arrow.l bold(sigma) - d lambda thin bold(D)^e bold(m), quad bold(kappa) arrow.l bold(kappa)(d lambda thin bold(m)): $
drift correction applies it after an accepted substep, the cutting-plane integrator iterates it from
the elastic predictor until $|F| < "ftol"$. They could share one implementation. *Decision
(2026-09-28):* keep separate implementations in each routine for now; revisit once both are
implemented and tested, so a shared kernel does not couple two routines still being validated.

#include "integration_alternatives.typ"
= Mohr–Coulomb Strain Softening (MCSS) <ch-mcss>

Smooth Mohr–Coulomb (Abbo & Sloan 1995) with exponential softening of $c, phi, psi$; code in
#code("src/models/mohr_coulomb_ss/"). Integrated by @sec-integration.

== Departures from legacy <sec-departures>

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
  [6], [UMAT arrays in Anura3D Voigt order $[11, 22, 33, 12, 23, 13]$],
       [Abaqus order $[11, 22, 33, 12, 13, 23]$, no reordering in the wrapper],
       [One convention for all models; other solvers convert with the exported helpers. See @sec-conventions.],
  [5], [`PROPS(12)`: retry limit *within one* substep],
       [`PROPS(11)` (legacy slot 12, see \#7): *total* substep attempts per increment (accepted + rejected); 0 = default 1000],
       [A per-increment cap is what stops a stuck integration. Legacy values (e.g. 10) are far too small; use 0. See @sec-substep.],
  [7], [`PROPS(10)` selects the integrator (0 Euler, 1 Ortiz–Simo); 13 required entries],
       [No integrator entry: the CMNAME suffix selects it. Legacy `PROPS(11:13)` are `PROPS(10:12)`; Abbo–Sloan constants `PROPS(13:18)`; 12 required entries],
       [The slot was dead once the CMNAME suffix chose the integrator (2026-10-02). Legacy decks must be renumbered, not only edited for \#5. Build `PROPS` with `mcss_set_params`; `mcss_props_names` labels it.],
)

== Yield function and plastic potential

=== Yield function (Abbo & Sloan 1995)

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
new code they are fields of `abbo_sloan_params_t` (#code("mcss_types.f90")), overridable via `PROPS(13:18)`.
Open item: derive $A_1 dots B_2$ from $theta_T$ instead of setting them independently (`TODO.md`).

*Tip smoothing* (#code("calc_a_smooth"), #code("mcss_functions.f90:262")), with $s$ = `smooth_coeff` (default $0.0005$);
small, it makes $F$ differentiable at the apex:
$ a = s thin c cot phi $ <a>

=== Plastic potential (non-associated)

Same form as @yield with the dilation angle $psi$ in place of $phi$:
$ G = p sin psi + sqrt(J^2 K_psi^2 + a_psi^2 sin^2 psi) - c cos psi $
Near pure hydrostatic stress ($J < J_0 = 0.001$), $psi$ is linearly interpolated toward $phi$ to avoid the
singularity. If $phi = psi$ the flow is associated. Only the gradient $bold(m) = partial G \/ partial bold(sigma)$ is used, computed by
the same routine as $partial F \/ partial bold(sigma)$ (@sec-grad) with $psi$ in place of $phi$.

== Stress gradient $partial F \/ partial bold(sigma)$ #verified <sec-grad>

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
#code("csm-tensors/src/invariants/stress_invariant_deriv.f90"): $partial J \/ partial bold(sigma) = (partial J_2 \/ partial bold(sigma)) \/ (2J)$
(line 58, zeroed for $J < 10^(-4)$) and $partial J_3 \/ partial bold(sigma)$ (line 74).

*FD evidence:* central difference in each Voigt slot matches to relative error $< 10^(-6)$ at a general
stress in the inner region and at a stress near triaxial compression in the outer region.

== Equivalent plastic strain <sec-eq-strain>

*Definition* (#code("csm-tensors/src/invariants/strain_invariants.f90:37"), #code("csm-tensors/src/voigt/voigt_utils.f90:44")): deviatoric-only norm (J#sub[2]-plasticity
convention), with $e_i = epsilon_i - epsilon_v \/ 3$ for $i <= 3$ and engineering shear $gamma_i = epsilon_i$ for $i >= 4$:
$ epsilon_q (bold(epsilon)) = sqrt(2/3 thin bold(e) : bold(e)) = sqrt(2/3) norm(bold(e)), quad
  norm(bold(e))^2 = sum_(i=1)^3 e_i^2 + 1/2 sum_(i=4)^6 gamma_i^2 $ <eq-def>

*Why $1\/2 gamma^2$.* In tensor form $bold(epsilon) : bold(epsilon) = epsilon_11^2 + epsilon_22^2 + epsilon_33^2 + 2(epsilon_12^2 + epsilon_13^2 + epsilon_23^2)$; substituting
$gamma_(i j) = 2 epsilon_(i j)$ gives $1/2 (gamma_12^2 + gamma_13^2 + gamma_23^2)$ for the shear part.

=== Legacy shear factor #departure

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

== Softening and the hardening modulus $H$ <sec-H>

=== Softening law #departure <sec-soft-law>

#code("mcss_update_hardening"), lines 113–126. A single shape parameter $eta$ (`factor`) controls the rate;
$c, phi, psi$ all soften at the same rate with the same scalar. $epsilon_q^p$ is *accumulated* from the
increments (line 119) and stored as `eps_p_eq` (`STATEV(10)`):
$ epsilon_q^p arrow.l epsilon_q^p + epsilon_q (Delta bold(epsilon)^p), quad
  c = c_r + (c_p - c_r) e^(-eta epsilon_q^p), quad
  phi = phi_r + (phi_p - phi_r) e^(-eta epsilon_q^p), quad
  psi = psi_r + (psi_p - psi_r) e^(-eta epsilon_q^p) $ <soft-law>
Since $epsilon_q >= 0$, $epsilon_q^p$ never decreases, so the strength never increases. Hence
$ (d c)/(d epsilon_q^p) = -eta (c - c_r), quad (d phi)/(d epsilon_q^p) = -eta (phi - phi_r), quad (d psi)/(d epsilon_q^p) = -eta (psi - psi_r) $

==== Why accumulated, not $epsilon_q$ of the total strain <sec-accumulated>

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

=== $H$ for MCSS

With the generic definition @H-def and internal variables $bold(kappa) = (c, phi)$
($psi$ evolves but does not enter $F$):
$ H = ( (partial F)/(partial c) (d c)/(d epsilon_q^p) + (partial F)/(partial phi) (d phi)/(d epsilon_q^p) ) (d epsilon_q^p)/(d lambda) quad arrow.l #code("line 208") $ <H-chain>

=== $partial F \/ partial c$ #verified

From @yield and @a, $partial a \/ partial c = a \/ c = s cot phi$:
$ (partial F)/(partial c) = -cos phi + (a sin^2 phi)/h (partial a)/(partial c)
  = -cos phi + (s thin a sin phi cos phi)/h quad arrow.l #code("line 175") $ <dFdc>
The intermediate form $a^2 sin^2 phi \/ (c h)$ divides by $c$ and gives $0\/0 = "NaN"$ for a cohesionless
material ($c = 0$); the code used it until 2026-09-27. The final form is finite at $c = 0$.

=== $partial F \/ partial phi$ #verified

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

=== Equivalent plastic strain rate $d epsilon_q^p \/ d lambda$ #verified <sec-rate>

$epsilon_q$ is positively homogeneous of degree 1, $epsilon_q (d lambda thin bold(m)) = d lambda thin epsilon_q (bold(m))$ for $d lambda >= 0$. With
the accumulation law @soft-law and $d bold(epsilon)^p = d lambda thin bold(m)$:
$ (d epsilon_q^p)/(d lambda) = epsilon_q ("dev"(bold(m))) quad arrow.l #code("lines 205–206") $ <deq>
This is exact at every state, independent of the loading history. $H >= 0$ always for MCSS (pure
softening), because $d c \/ d epsilon_q^p <= 0$, $d phi \/ d epsilon_q^p <= 0$, and $partial F \/ partial c < 0$, $partial F \/ partial phi > 0$ in the
compressive range.

== State variables <sec-statev>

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
Layout defined only in the pure conversions `mcss_state_from_statev` / `mcss_statev_from_state`
(#code("mcss_functions.f90"), section "PROPS / STATEV"); `STATEV` is passed
to the integrator as the `state` argument, and the model converts it. Legacy
initialises the state to peak values at `KSTEP = 1`, `KINC = 1`; here the caller does, with
`mcss_initial_statev(c_peak, phi_peak, psi_peak)` (peak values as in `PROPS(3)`, `PROPS(5)`, `PROPS(7)`,
angles in degrees) or `model%initial_state(state)`. `STATEV = 0` gives NaN stress.

*Names.* `model%state_names()` (deferred in `csm_model_t`, #code("src/core/csm_model.f90")) returns one name per
state variable, in the order of the state array, so a driver can label state output without knowing the layout:
`names = model%state_names()` gives the column headers, the state array one row. For
MCSS the names are the plain-data constant `MCSS_STATE_NAMES` (#code("mcss_types.f90")), which is also the
`STATEV` layout: `c`, `phi`, `psi`, `eps_p_11`, `eps_p_22`, `eps_p_33`, `gamma_p_12`, `gamma_p_13`, `gamma_p_23`,
`eps_p_eq` (shear slots are engineering shear, $gamma = 2 epsilon$; units as in the table). Linear elastic returns
an empty list; Bingham has no state.

== One-step initialisation #tested <sec-mcss-init>

Implemented 2026-10-02 (proposed the same day). Before, a model took four calls and the peak strength was
entered twice (`mcss_set_params` $->$ `mcss_from_props` $->$ `mcss_initial_statev` $->$ `mcss_load_state`), with
nothing tying the state's $c, phi, psi$ to the parameters. Now one labelled call per layer, and the state is
derived from the parameters:
#table(
  columns: (auto, 1fr),
  table.header([*Layer*], [*Call*]),
  [OOP], [`model = mcss_model(G=..., nu=..., c_peak=..., c_res=..., phi_peak=..., phi_res=..., psi_peak=..., psi_res=..., factor=... [, as_params])` (#code("mcss_model.f90"))],
  [pure], [`params = mcss_params(...)` (same inputs); `state = mcss_initial_state(params)`; `message = mcss_check_params(params)` (#code("mcss_functions.f90"))],
)
Inputs in PROPS units (angles in degrees); `as_params` defaults to `DEFAULT_AS_PARAMS` and is given whole.
- *Virgin state only.* `mcss_initial_state` returns the peak state with zero plastic strain. A pre-softened
  start is not supported (not needed; set `STATEV` directly if ever wanted).
- *Validation.* `mcss_check_params` is pure and returns an empty string or the first problem: $G > 0$;
  $-1 < nu < 0.5$; $0 <= c_r <= c_p$; $0 <= phi_r <= phi_p < 90 degree$; $c_p > 0$ or $phi_p > 0$; $|psi| < 90 degree$;
  `factor` $>= 0$; $0 < theta_T < 30 degree$ (catches $theta_T$ given in degrees); `smooth_coeff` $>= 0$. `mcss_model`
  stops with the message. `mcss_from_props` does not call it yet (bug log, PROPS validation).
- *No integrator settings.* `yield_tol`, `max_substeps`, `dt_min` on `mcss_model_t` are read only by `umat_mcss`
  (#code("umat_mcss.f90:67")); `mcss_model` sets them to `DEFAULT_INTEGRATOR_PARAMS`, and other callers pass
  `integrator_params_t` to `integrate_stress` (@ch-principles). Removing the three fields from the type is a
  separate, undecided step.
- `mcss_params_from_props` now calls `mcss_params`, so the degree conversion is written once.
- *Linear elastic:* `linear_elastic_model(G=..., nu=...)` with `le_check_params`. Bingham has plain data only
  (`bingham_params_t` constructor). No generic base-type initialiser: each model's parameters differ; the
  constructor-function form matches `ed_csm_model` in element-driver.

*Evidence* (`test_public_api_suite`): `mcss_model(...)` equals the four-step setup in every parameter and
state entry; `mcss_initial_state` equals its state; `mcss_check_params` passes valid inputs and names
$c_r > c_p$, $nu = 0.5$ and $theta_T = 25$ (degrees by mistake); `linear_elastic_model` equals `le_from_props`.

== Legacy stress integration schemes <sec-legacy-integration>

Legacy MCSS offers two schemes, selected by `PROPS(10)`; recorded for comparison with @sec-integration.

*Legacy 0: modified Euler substepping.* Same structure as above: elastic predictor, Pegasus split
(max 1000 iterations), substepping with error control, end-of-step drift correction (consistent
correction, fallback to normal correction). Its step-size factor is limited to $[0.1, 1.1]$, and
`PROPS(12)` caps the retries *within* a substep (departure 5).

*Legacy 1: cutting-plane return* (Ortiz & Simo 1986; legacy `MCSS_Ortiz_Simo_Integration`). Iterates from the elastic predictor back to the yield surface:
$ d lambda = F / (bold(n) dot bold(D)^e bold(m) - H), quad
  bold(sigma) <- bold(sigma) - d lambda thin bold(D)^e bold(m) $
with $H$ as in @H-def, iterating until $|F| < "FTOL"$ or the iteration limit. Now implemented generically
(@sec-cutting-plane).

== FD checks

Source: #code("test/fd_checks.f90") (generic, any `csm_model_t`) and
#code("test/test_mcss_derivatives_suite.f90"). Run with `fpm test -- test_mcss_derivatives`.

=== Method

*Flow rule*, central difference in each Voigt slot, step $h_sigma = 10^(-4)$ kPa:
$ (partial F)/(partial sigma_i) approx (F(bold(sigma) + h_sigma bold(e)_i) - F(bold(sigma) - h_sigma bold(e)_i))/(2 h_sigma) $

*Hardening modulus*, the last form of @H-def: copy the state, advance
it with `update_hardening(state, h_λ m)` and `update_hardening(state, 2 h_λ m)`, and difference $F$ at fixed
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

=== Results (2026-09-27)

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

These results were first obtained under both LFortran 0.61 and gfortran 15.2 (identical). Since 2026-09-29 gfortran is the
base compiler; the suite is verified with gfortran.

*History.* The first run (total-strain law, $c$-dividing $partial F \/ partial c$) failed two cases:
non-proportional (analytic 992.47 vs FD 110.60, fixed by @sec-accumulated) and cohesionless
(analytic NaN vs FD 1000.57, fixed by @dFdc).

== Single-element tests <sec-single-element>

#code("test/test_mcss_single_element_suite.f90") drives MCSS through the full integrator
(`integrate_stress` → `euler_substep`) from an isotropic start $p_0 = -100$ kPa, same material as the FD
checks, strain increments of $10^(-4)$. After *every* increment it checks the path-independent invariants:
stress and state finite; $epsilon_q^p$ non-decreasing; $c, phi, psi$ non-increasing and not below residual;
an elastic increment ends with $F < "ftol"$, a plastic one with $|F| < 10^(-6)$ kPa.

#table(
  columns: (auto, 1fr, auto),
  table.header([*Test*], [*Path*], [*Extra check*]),
  [simple shear], [$gamma_12$ to 0.1, all other strains zero], [ends within 1% of residual $c$],
  [isochoric compression], [$Delta bold(epsilon) = [-1, 1/2, 1/2, 0, 0, 0] times 10^(-4)$, 1000 increments], [ends within 1% of residual $c$],
  [cyclic simple shear], [$gamma_12$: $0 -> 0.02 -> -0.02 -> 0.02$], [reverse yielding occurs; $epsilon_q^p > 1.5 thin epsilon_q (bold(epsilon)^p)$],
  [unload–reload], [$gamma_12$ to 0.01, then $-0.02$ in *one* increment], [matches the same reversal in 200 increments to $10^(-3)$ (@sec-split)],
)

All pass (gfortran, the base compiler). *Sensitivity* (mutation checks, 2026-09-27): restoring the
total-strain softening law fails the cyclic test at the first reverse yielding ("eps_p_eq decreased"),
while the monotonic tests still pass, as expected, since the laws agree there; disabling drift
correction fails all three with $|F| approx 1.2 times 10^(-6)$ kPa on the first plastic increments.

The failures are covered by `test_integrator_status_suite.f90`, through the status codes (@sec-status).
Plane stress is not supported (removed 2026-10-01). Stress-controlled (drained triaxial) paths are tested in a
separate testing repo.

= Mohr–Coulomb with strain-rate effects (MCSR): port #proposed <ch-mcsr>

Status (2026-12-26): *ported, not complete* (@sec-mcsr-port). The rest of this chapter was written on
2026-09-30, before the port. Legacy code is in #code("legacy/mohr_coulomb_sr/") (abbreviated `mcsr/` below) and is
no longer compiled. Source model: "Constitutive modelling of non-cohesive soils under high-strain
rates", _Géotechnique_, doi 10.1680/jgeot.21.00192. *The equations below are read from the code; they have
not been checked against the paper, which is not in the repository.*

== What was ported, and what is missing (2026-12-26) <sec-mcsr-port>

GitHub's `main` had a port to an older interface. It was the starting point, but was checked against the
legacy code. The choices below follow the proposals in @sec-mcsr-decisions and are #proposed until confirmed.
- Strain rate enters through `mcsr_update_rate(params, state, sig, deps, dt)`, called once before `integrate_stress`
  (`model%update_rate`; the UMAT does it).
- $M(theta)$ is evaluated at the current stress, so $F$ and its gradient agree; the state holds $D$, not $eta_y$.
- The dilatancy follows the *accumulated* plastic strain, as in MCSS.
- $I$ is never below $I_0$. On `main`, a strain rate of zero gave $G = 0$.
- The sign of $partial F \/ partial theta$ is corrected (finite differences agree).

*Missing or open.*
- The viscous terms inside the plastic multiplier, in both formulations. `PROPS(15)` has no effect.
- $M(theta)$ makes extension 25% stronger than compression. The author's published code (the paper's
  supplement, in Zotero) has the same formula and Lode sign, so it is not a porting slip. The paper itself has not been read.
- $I$ is not dimensionless. $|p|$ is kept above 1 kPa in $I$ so it stays finite; that value is a guess.
- `D_min` is negative for a soil that dilates: a positive value weakens it. The tests on `main` used $+0.3$.
- No treatment of tensile mean stress.

== Legacy model as implemented <sec-mcsr-legacy>

*Yield function* (#code("mcsr/yield_function.f90:65")), compression negative:
$ F = q + eta_y p, quad eta_y = M(theta) - D (1 - N) $ <mcsr-yield>
with Lode-dependent critical stress ratio (#code("mcsr/state_parameters.f90:125"))
$ M(theta) = M_"tc" (1 + 0.25 cos(3/2 theta + pi/4)^(1.2)) $ <mcsr-M>
and Nova's coupling coefficient $N$. $eta_y$ is stored as a state variable: $M$ is evaluated at the
start-of-increment Lode angle (#code("mcsr/mcsr_core.f90:105")) and held fixed for the whole increment
(line 362).

*Flow direction* (#code("mcsr/plastic_potential.f90:30")), non-associated, no Lode term:
$ bold(m) = (partial G)/(partial bold(sigma)) = -D (partial p)/(partial bold(sigma)) + (partial q)/(partial bold(sigma)) $

*Dilatancy* (#code("mcsr/state_parameters.f90:149")): rises to a peak at $epsilon_q^p = 1\/h$, then decays,
$ D = h thin D_min^* thin epsilon_q^p thin e^(1 - h epsilon_q^p), quad
  D_min^* = cases(D_min (I \/ I_0)^(alpha_D) & "rate update active", D_min & "otherwise") $ <mcsr-dil>
with $epsilon_q^p = epsilon_q (bold(epsilon)^p)$ of the *total* plastic strain.

*Rate dependence.*
- Strain rate $dot(bold(epsilon)) = Delta bold(epsilon) \/ Delta t$ (#code("mcsr/umat_mcsr_legacy.f90:192")), optionally smoothed over the last $N_S$
  increments (#code("mcsr/mcsr_core.f90:141-157"), state $N_i$, $Sigma dot(epsilon)$).
- Inertial number (#code("mcsr/state_parameters.f90:61")): $I = D_"part" thin dot(epsilon)_q thin sqrt(G_s \/ |p|)$.
- `check4crossing` (line 94) activates rate updates when $I$ is above the reference $I_0$ now or at the
  previous increment. Then (#code("mcsr/state_parameters.f90:165,171"))
  $ G = G_0 (I \/ I_0)^(alpha_G), quad K = K_0(G, nu) (I \/ I_0)^(alpha_K), $
  and $D_min^*$ as in @mcsr-dil. These updates are applied at the start of the increment
  (#code("mcsr/mcsr_core.f90:179-185")) *and* again inside each plastic substep.
- *Viscous terms inside the plastic multiplier* (#code("mcsr/mcsr_substepping.f90:248-284")), with
  $L = partial F \/ partial D = -p (1 - N)$, $bold(a) = partial D \/ partial bold(epsilon)^p$, $b = partial D \/ partial I$:
  $ d lambda = (bold(n) dot bold(D)^e d bold(epsilon) + [L b thin d I]) / (bold(n) dot bold(D)^e bold(m) - L thin bold(a) dot bold(m) + [H_"vp"]) $
  The bracketed terms are alternatives selected by `PROPS(15)`: Olzak & Perzyna adds $L b thin d I$ to the
  numerator; "Wang" (original) adds $H_"vp" prop 1 \/ (Delta t thin Delta T)$ to the denominator.

*Integration.* MCSR carries its own modified-Euler substepping with Newton elastic–plastic split and
drift correction (#code("mcsr/mcsr_substepping.f90")) and its own cutting plane (@sec-cutting-plane, reference
table), selected by `PROPS(18)`.

*State* (14 `STATEV`): $G$, $K$, $eta_y$, $D$, $I$, yield flag, $bold(epsilon)^p$ (6), $N_i$, $Sigma dot(epsilon)$.
*Properties* (18 `PROPS`): $G_0$, $nu$, $M_"tc"$, $N$, $D_min$, $h$, $alpha_G$, $alpha_K$, $alpha_D$, $D_"part"$, $G_s$, reference rate $I_0$,
smoothing switch, $N_S$, viscous-formulation switch, FTOL, max iterations, integration switch.

== Fit with the architecture

What maps directly onto `csm_model_t`: $F$, $bold(n)$, $bold(m)$, the elastic stiffness from the state $G, K$,
and $H = -L thin bold(a) dot bold(m)$ for the rate-independent part. The generic integrators then replace MCSR's
own (@sec-integration). What does *not* map:
+ *Time.* No deferred procedure receives $Delta t$ or the strain rate; `update_hardening(state, deps_p)` sees only
  the plastic strain (also noted in `notes/future_considerations.md`, item 4).
+ *Rate forcing inside the plastic step.* The $L b thin d I$ numerator term is a change of state driven by
  $d I$, not by $d lambda$; the generic consistency condition @H-def has no slot for it. $H_"vp"$ depends on
  $Delta t$ and the pseudo-time substep $Delta T$, which the model never sees.
+ *Frozen $M$.* $F$ as evaluated uses a stored $eta_y$, i.e. a cone with no Lode dependence within the
  increment, while the gradient (#code("mcsr/yield_function.f90:53")) includes $partial M \/ partial theta$. The generic FD check
  (@sec-H) would flag this mismatch.

== Decisions <sec-mcsr-decisions>

+ *How rate dependence enters.* _Deferred (2026-09-30): revisit under @ch-principles; the type-bound
  `update_rate` below adds a method to `csm_model_t`, against rule 4. The likely replacement is a pure
  `mcsr_update_rate(params, state, sig, deps, dt)` called by the wrapper before `integrate_stress`._
  _Original proposal:_ operator split. Add a type-bound procedure
  `update_rate(sig, deps, dt)` to `csm_model_t` with a no-op default (MCSS and linear elastic unchanged).
  The UMAT wrapper calls it before `integrate_stress`; MCSR computes $dot(bold(epsilon))$, the smoothing, $I$ and the
  crossing check there and updates $G$, $K$ and $D_min^*$ in its state. Integrators stay rate-free.
  _Cost:_ the in-step viscous terms (both variants) are replaced by the pre-step update and `PROPS(15)`
  loses its meaning; to be quantified against legacy runs. _Alternative:_ pass `dt` into
  `integrate_stress` and extend the interface with rate terms; more faithful, but every model and
  integrator carries it.
+ *Lode dependence of $F$.* _Proposed:_ $F = q + (M(theta(bold(sigma))) - D(1 - N)) p$ evaluated consistently, with $D$ (not
  $eta_y$) as the state; the gradient then includes $partial M \/ partial theta$ consistently and the FD check verifies it.
+ *Total vs accumulated $epsilon_q^p$ in @mcsr-dil.* Past the peak the dilatancy softens like damage, so the
  total-strain law recovers strength on flow reversal (as for MCSS, @sec-accumulated). _Proposed:_
  accumulated, matching MCSS.
+ *Inertial number units.* The code's own TODO: $I = D_"part" dot(epsilon)_q sqrt(G_s \/ |p|)$ is not dimensionless (specific
  gravity $G_s$ where a density belongs; $D_"part"$ in mm). _Options:_ port as-is first so results can be
  compared with legacy, then fix with a test; or fix during the port.
+ *Integrators and file layout.* _Proposed:_ MCSR's own Euler, Newton split, drift correction and cutting
  plane are dropped in favour of the generic integrators; legacy files move to `legacy/mohr_coulomb_sr/`
  (as for MCSS); new `mcsr_types.f90`, `mcsr_functions.f90` (pure), `mcsr_model.f90`, `umat_mcsr.f90`;
  `MCSR` added to the `UMAT` dispatch; Abaqus Voigt order (@sec-conventions).

== Defects found in the legacy code

Also logged in @sec-bug-log.
- `MAXITER` is declared but its assignment is commented out (#code("mcsr/mcsr_core.f90:89")); it is used as the
  iteration limit of `Newton_Raphson` (lines 241, 249) and of the substep retry test (line 346).
- *Sign of $partial F \/ partial theta$.* From @mcsr-yield and @mcsr-M, $partial F \/ partial theta = p thin M'(theta) = -0.45 thin p thin M_"tc" cos(3/2 theta + pi/4)^(0.2) sin(3/2 theta + pi/4)$;
  the code (#code("mcsr/yield_function.f90:20")) has the opposite sign. To be settled by the FD check after the port.
- *Orientation of $M(theta)$.* With this library's Lode convention (@lode), triaxial compression is $theta = +pi\/6$,
  where @mcsr-M gives $M = M_"tc"$, and triaxial extension $theta = -pi\/6$ gives $1.25 M_"tc"$: extension would be the
  *stronger* direction. Possibly a Lode-sign difference from the paper; to be checked against it.
- $eta_y$ is first initialised (#code("mcsr/mcsr_core.f90:123-125")) from the Lode angle of the *strain increment*, not
  the stress.
- Inertial-number units (decision 4) and the `(1.0 * No)` typo in the cutting plane
  (#code("mcsr/mcsr_cutting_plane.f90:112")) are already logged.

== Test plan

- FD checks of $partial F \/ partial bold(sigma)$ (both Lode regions) and of $H$ through `fd_checks`, as for MCSS.
- Single-element path invariants under both integrators; rate-independent limit ($alpha_G = alpha_K = alpha_D = 0$ or
  $I <= I_0$) against legacy.
- Rate effects: a constant-rate path above $I_0$ checks the $G, K, D_min^*$ scaling; quantify the operator-split
  departure (decision 1) against legacy runs from `old_files/`.
- `MCSR` through `UMAT` (Abaqus order) and the public module.

== Open questions

+ The paper (doi 10.1680/jgeot.21.00192): needed to check @mcsr-M, the definition of $I$, and which viscous
  formulation (Olzak & Perzyna or Wang) is intended.
+ Decisions 1–4 above.

= NorSand: port <ch-norsand>

Status (2026-12-26): *ported, not complete.* Code: #code("src/models/norsand/"), equations in the header of
#code("norsand_functions.f90"). Starting points: the port on GitHub's `main` and the original
(#code("legacy/norsand/umat_norsand_legacy.f90"), L. E. Zambrano-Cruzatty). Reference: Jefferies and Shuttle (2005), Table 1,
#link("https://doi.org/10.1061/40771(169)9")[doi 10.1061/40771(169)9] (pages 209--216 read).

*Interface.* The stiffness depends on the current stress, so `csm_model_t` has a new procedure `pre_step(state, sig)`,
which does nothing unless a model overrides it. The integrators call it whenever the stress has changed. The initial $p_i$
also depends on the stress; the first `pre_step` sets it so that the stress is on the yield surface, times $R$.

== Corrected relative to `main`

- *Lode angle.* The original measures it with the opposite sign. `main` kept its formula but used this
  library's angle, so triaxial compression got the extension strength.
- *Initial state.* $p_i$ was never set, so from a `STATEV` of zeros the model could not yield.
- *$H$.* The dependence of $M_i$ on $psi_i$ was left out. The tests on `main` used $N = 0$ and $chi = 0$, which hides it.
- *$H(psi)$* uses $psi$ at $p$, as in the original, not at $p_i$.
- *Flow direction.* The Lode angle term is left out of $bold(m)$ (not of $bold(n)$). With it, the stress is drawn to the corner of the
  surface at triaxial compression, where $partial F \/ partial bold(sigma)$ is not defined, and Euler and the cutting plane converged to
  answers 3% apart. Without it, the dilatancy is $M_i - q \/ |p|$ at every Lode angle, as in Table 1. The original
  also has no such term in effect (its condition on $cos 3 theta$ is reversed). All three integrators now agree.
- *Rounding.* Near triaxial compression the Lode angle carries an error of about $10^(-8)$, enough to keep $F$ above
  the tolerance. `snap_lode` puts such an angle on the corner.

== Missing or open <sec-norsand-missing>

- The *internal cap* of Table 1, which limits how far dense sand can unload or dilate without yielding.
- Strain-rate effects, the partial drainage term $S$, and softening under principal stress rotation.
- The void ratio follows only the plastic volume change, as on `main`; the elastic part is ignored.
- Tensile mean stress: there is no yield surface there. In MPM, particles can get there.
- $M(theta)$ is the original code's, not the average of Table 1; $M_i$ has the factor $N chi_i$ that Table 1 lacks.
- Not compared with test data. Figure 7 of the paper (Erksak sand) is a candidate.

== Evidence

#code("test/test_norsand_suite.f90"): finite differences of $F$ and $H$ with all terms active; loose and dense samples sheared at constant
volume end at $q \/ |p| = M_"tc" = 1.250$ (compression) and $3 M_"tc" \/ (3 + M_"tc") = 0.882$ (extension) with $psi_i -> 0$; the integrators
converge to one answer.

= Bingham viscoplastic fluid #tested <ch-bingham>

Status (2026-09-30): ported (@sec-bingham-impl) as a direct stress update on plain data, outside the class
layer; no UMAT wrapper yet (deferred). Taken from Anura3D. Line numbers in @sec-bingham-legacy and in the
defect list refer to the legacy copy #code("legacy/bingham/umat_bingham_legacy.f90"). *No source paper is
referenced in the code; the equations are read from it.*

== Legacy model as implemented <sec-bingham-legacy>

Two entry points: `esm_bingham` (lines 11–79), the Anura3D external-soil-model interface, which unpacks
Anura3D's `additionalvar` (porosity, pore pressures, saturation, time, $Delta t$ = `additionalvar(9)`) and calls an
internal `umat` (lines 81–233). `PROPS`: $E$, $nu$, yield stress $tau_y$, viscosity $mu$, liquid bulk modulus $K_l$,
cavitation pressure $p_"cav"$. No state variables are used. Compression negative.

*Regime switch* (lines 128–148), on the *start-of-increment* stress:
$ sqrt(1/3 [(sigma_11 - sigma_22)^2 + (sigma_11 - sigma_33)^2 + (sigma_22 - sigma_33)^2] + 2 (tau_12^2 + tau_13^2 + tau_23^2)) &= sqrt(2 J_2) <= sqrt(2) tau_y \
  <==> quad sqrt(J_2) &<= tau_y , $
i.e. a von Mises condition with yield stress $tau_y$ in shear.

*Solid regime* (lines 149–183): linear isotropic elasticity from $E, nu$, $bold(sigma) arrow.l bold(sigma) + bold(D)^e Delta bold(epsilon)$, `DDSDDE` $= bold(D)^e$.

*Fluid regime* (lines 184–232): no plastic return; the stress is *replaced* by a Newtonian fluid stress
built from the strain rate $dot(bold(epsilon)) = Delta bold(epsilon) \/ Delta t$ (line 189):
$ p_l arrow.l p + K_l Delta epsilon_v, quad
  sigma_(i i) = p_l + 2 mu thin dot(e)_(i i), quad
  sigma_(i j) = mu thin dot(gamma)_(i j) quad (i != j), $
where $p = tr(bold(sigma))\/3$ of the start-of-increment stress and $dot(bold(e))$ the deviatoric strain rate (engineering shear). If
the liquid pressure reaches the cavitation pressure, $p_l >= p_"cav"$ (lines 200, 209, 223), the stress is set to
the hydrostatic state $p_"cav"$ with zero shear.

*Voigt order.* Every shear component is treated identically (elastic $G$, viscous $mu$, and the sum of
squares in the switch), so the model is independent of the 13/23 slot order.

== Cleanup (2026-09-30) <sec-bingham-cleanup>

Before porting, the existing code was tidied in place without changing what it computes (commit `7b9e168`;
that intermediate file was then replaced by the port, @sec-bingham-impl). The original
is kept in #code("legacy/bingham/umat_bingham_legacy.f90") (not compiled).
- The hand-expanded $sqrt(2 J_2)$ for 3D and 2D, the $E, nu -> G$ conversion, the component-by-component
  stiffness and stress increment, and the deviatoric strain rate are replaced by csm-tensors helpers
  (`calc_p_inv`, `calc_dev_stress`, `calc_J2_inv`, `calc_G_from_E_nu`, `calc_K_from_G_nu`, `calc_stiffness_GK`,
  `calc_eps_vol_inv`, `calc_dev_strain`). The `ntens == 6 / 4` branches become one 6-component path via
  `inflate`, `deflate` and `deflate_stiffness`. The switch is written $sqrt(J_2) <= tau_y$ (the legacy
  $sqrt(2 J_2) <= sqrt(2) tau_y$ used a single-precision `sqrt(2.0)`; the two differ only within $approx 10^(-8)$ of the boundary).
- The internal `umat` is renamed `umat_bingham`; module is `private` with `esm_bingham` and `umat_bingham`
  public; `use ..., only:`; intents on the Anura3D interface; fixed-size locals instead of allocated
  arrays; the unused Anura3D variables (porosity, pore pressures, saturation, step counters) dropped.
- Plane stress now stops with a message instead of reading an uninitialised variable. The other
  defects (no $Delta t = 0$ guard, `DDSDDE` unset in the fluid regime) are deliberately kept for the port.

*Evidence.* #code("test/test_bingham_suite.f90") was written against the *pre-cleanup* code with expected values
computed independently from the equations of @sec-bingham-legacy (solid 3D and 2D including `DDSDDE`,
fluid 3D and 2D, cavitation cap); all five passed, then passed unchanged after the cleanup.

== Fit with the architecture

Only the solid regime maps onto `csm_model_t` (it is the linear elastic model). The fluid regime has no
yield-surface return: no $bold(n)$, $bold(m)$ or $H$ drive it, and it needs $Delta t$. Neither generic integrator can
produce it. Under @ch-principles that is not a defect of Bingham: the pure-function layer can represent it
directly. What Bingham exposes is that everything *above* that layer (the UMAT wrappers, the public API,
the single-element tests) has so far assumed every model is a `csm_model_t` driven by `integrate_stress`.

== Decisions <sec-bingham-decisions>

Decided 2026-09-30.
+ *How Bingham enters the architecture:* a direct stress update on plain data, outside the class layer
  (@ch-principles). Bingham does not extend `csm_model_t` (it has no flow rule or $H$) and does not use the
  generic integrators. _Rejected:_ a stress-update hook on the base type, or a root type above it.
+ *Newtonian fluid regime, as in the legacy code.* A Bingham fluid would carry the yield stress while
  flowing, $tau = tau_y + mu dot(gamma)$; the legacy code (and the port) drops $tau_y$ once the switch trips. Kept
  for now; revisit with a reference.
+ *Regime switch on the start-of-increment stress, as in the legacy code.* An elastic step that crosses
  $tau_y$ is not corrected; the switch takes effect from the next increment. _Note:_ checking the trial
  stress instead is a possible later change (`TODO.md`).
+ *No tangent stiffness.* `bingham_update` returns only the stress. Nothing iterates on Bingham: it is
  called directly, not run through a Newton loop (e.g. element-driver), and the flowing material has no
  meaningful elastic tangent. A UMAT wrapper will need one (`DDSDDE`); that is decided with the wrapper.
+ *$Delta t <= 0$ in the fluid regime:* logged through the stdlib logger, and the stress is returned
  *unchanged*. The fluid stress is rebuilt from the strain rate $Delta bold(epsilon) \/ Delta t$, so with no elapsed time
  nothing can change; setting the rate to zero instead would *replace* the shear stress by zero. A
  GPU-compatible status system replaces the logger when the GPU path is built.
+ *`esm_bingham` (Anura3D interface) removed* as bloat. Anura3D can call the UMAT wrapper once it exists.
+ *UMAT wrapper deferred* (`TODO.md`): it obscures the model, and Bingham is usable directly. When added it
  needs the 2D inflate/deflate, `DDSDDE`, and `BINGHAM` in the `UMAT` dispatch.

== Implementation <sec-bingham-impl>

#code("src/models/bingham/bingham_types.f90"): plain-data `bingham_params_t` ($E$, $nu$, $tau_y$, $mu$, $K_l$, $p_"cav"$); no state.
#code("src/models/bingham/bingham_functions.f90"), on 6 components in Abaqus order:
- `bingham_from_props` (line 32), pure: `PROPS` in the legacy order.
- `bingham_is_solid` (line 72), pure: $sqrt(J_2) <= tau_y$ on the start-of-increment stress.
- `bingham_solid_stress` (line 81), pure: $bold(sigma) + bold(D)^e Delta bold(epsilon)$.
- `bingham_fluid_stress` (line 93), pure: liquid pressure, Newtonian deviatoric stress from a given strain
  rate, cavitation cap (line 108).
- `bingham_update` (line 45), *not* pure: the regime switch, the $Delta t <= 0$ check and its log message (line 62),
  then the pure functions. Keeping the I/O here keeps the physics GPU-callable (@ch-principles).
Exported by `critical_soil_models`: `bingham_params_t`, `bingham_from_props`, `bingham_update`.

== Defects found in the legacy code

Also logged in @sec-bug-log.
- $Delta t = 0$ divides by zero in the strain rate (line 189). _Port: logged, stress unchanged._
- `DDSDDE` is not set in the fluid regime (left stale from the caller). _Port: no tangent is returned (decision 4)._
- `ntens = 3` (plane stress) leaves the switch variable `shearstress` uninitialised (lines 128–146). _Port: 2D is the
  future UMAT wrapper's job; the update works on 6 components._
- Lines 216–217 assign `sigma` and are immediately overwritten by lines 219–221 (dead code). _Removed._
- The volumetric stiffness changes between regimes: $K = E \/ (3(1 - 2 nu))$ when solid, $K_l$ when fluid. _Model
  property, kept._
- Mixed-kind literals (`sqrt(2.0)`, `3.0`, `1.0d0`) in `real(wp)` arithmetic. _Removed._

== Verification

#code("test/test_bingham_suite.f90"), expected values computed independently from the equations of
@sec-bingham-legacy; the solid, fluid and cavitation values are the ones that pinned the legacy code before
its cleanup (@sec-bingham-cleanup).
- Solid regime: linear elastic step.
- Fluid regime: Newtonian stress from the strain rate.
- Cavitation: start above $p_"cav"$; liquid pressure passing $p_"cav"$.
- $Delta t = 0$ in the fluid regime: stress unchanged (and logged).
- Regime switch: $sqrt(J_2) = tau_y$ is solid, $1.001 tau_y$ is fluid.
- Public API: simple shear in the fluid regime, $tau_12 = mu dot(gamma)$, through `critical_soil_models` only.
The 2D (`ntens = 4`) cases of the cleanup tests return with the UMAT wrapper.

== Deferred

+ UMAT wrapper (2D, `DDSDDE`, `UMAT` dispatch).
+ Regime switch on the trial stress.
+ $tau_y$ in the fluid regime (true Bingham), with a reference.

= Decision and bug log <ch-log>

A running record: every design decision and every bug found gets a row, added in the commit that makes
the decision or fixes the bug. Details stay in the section referenced.

== Design decisions <sec-decision-log>

#table(
  columns: (auto, 1.4fr, 1.4fr, auto, auto),
  align: (left, left, left, left, left),
  table.header([*Date*], [*Decision*], [*Why*], [*Where*], [*Commit*]),
  [09-27], [MCSS softening driven by the *accumulated* $epsilon_q^p = sum epsilon_q (Delta bold(epsilon)^p)$ (departs legacy)], [Damage-like model: strength must never recover when plastic flow reverses or turns], [@sec-accumulated], [`f53676d`],
  [09-27], [$epsilon_q^p$ stored explicitly as `STATEV(10)`, not carried implicitly by $c, phi, psi$], [Standard output for localisation; any softening law; defined when $c_p = c_r$], [@sec-accumulated], [`f53676d`],
  [09-27], [$epsilon_q$ with engineering-shear weighting $1/2 gamma^2$ (departs legacy $4/3 epsilon^2$)], [Solvers pass engineering shear strains], [@sec-eq-strain], [—],
  [09-27], [Integration failure ends the analysis with `error stop`], [Simple for now; returning a status for `PNEWDT` is a possible later change], [@sec-substep], [`955a7a4`],
  [09-27], [`max_substeps` (default 1000) counts accepted *and* rejected attempts; user-settable], [A run of rejections at `dt_min` is the case the cap must catch], [@sec-substep], [`955a7a4`],
  [09-27], [Substep growth capped at `max_growth` = 2; no growth after a rejection], [Avoid reject/retry cycles; do not over-trust a small error estimate], [@sec-substep], [`955a7a4`],
  [09-27], [`PROPS(12)` is the total substep attempts per increment (departs legacy)], [Legacy per-substep retry values are far too small as a total], [@sec-departures], [`955a7a4`],
  [09-27], [Plane stress deferred], [Rare in geotechnical practice], [Open items], [`0928a8e`],
  [09-27], [Stress-controlled (drained triaxial) tests live in a separate testing repo], [Keep this suite at unit / strain-controlled level], [@sec-single-element], [`eea3964`],
  [09-27], [Ortiz–Simo integrator renamed *cutting plane* (`_INTEG_CUTTING_PLANE`, no alias)], [Describes the algorithm; authors kept as citation], [@sec-cutting-plane], [`2c3a88a`],
  [09-27], [Math/physics notes in typst, one theory manual in `notes/`], [Readable PDFs; no repeated information], [—], [`9bc1ae7`],
  [09-28], [Drift correction and cutting plane keep separate implementations], [Do not couple two routines still being validated], [@sec-design-shared], [`9ace502`],
  [09-28], [Consistent drift correction only with $d lambda >= 0$ (departs Sloan and legacy)], [Backward plastic flow would add damage under accumulated $epsilon_q^p$], [@sec-drift], [`3efcf44`],
  [09-28], [`max_drift_iters` (100) and `max_intersection_iters` (1000) user-settable; failure is `error stop`], [No silent non-convergence], [@sec-drift, @sec-split], [`3efcf44`],
  [09-29], [gfortran is the base compiler; LFortran optional (was the default from 09-27, `24c253f`)], [LFortran still alpha; allows `stdlib_linalg` `det`/`solve`], [—], [`09420eb`],
  [09-30], [Invariants, Voigt helpers and conventions, elastic conversions moved to `csm-tensors`], [Shared with `element-driver` and `fumat`], [—], [`d06c357`],
  [09-30], [Cutting-plane return implemented as a generic integrator (Ortiz & Simo 1986, Table I)], [Second integrator; cross-checks Euler], [@sec-cutting-plane], [`6166137`],
  [09-30], [`integrator_params_t` moved to its own module; `max_return_iters` = 1000], [Shared by both integrators; user-settable cap], [@sec-cutting-plane], [`6166137`],
  [09-30], [Cutting plane: negative $Delta lambda$ continues, accumulates damage, and is logged (stdlib logger); not `error stop`], [Later iterations may reverse the overshoot; study before deciding. Signed-increment alternative open], [@sec-cp-negative], [`6166137`],
  [09-30], [Cutting plane converges on absolute `ftol` (departs paper's relative $"TOL" |phi^((0))|$)], [Same meaning as the Euler integrator and `PROPS(11)`], [@sec-cutting-plane], [`6166137`],
  [09-30], [Cutting plane: denominator $<= 0$ and `max_return_iters` exceeded end with `error stop`], [Consistent with the Euler integrator's failure handling], [@sec-cutting-plane], [`6166137`],
  [09-30], [Single public module `critical_soil_models` (`use critical_soil_models`); `private` by default, re-exports kinds, base type, integrators and each model's type/constructor/state helpers], [One import for users, as in fortplot; internal modules stay hidden], [—], [`44f615e`],
  [09-30], [Abaqus Voigt order $[11, 22, 33, 12, 13, 23]$ for all models *and* the UMAT interface; wrappers no longer reorder; `to_internal`/`from_internal`/`reorder_stiffness`/`ANURA3D_ORDER` exported for other solvers (departure 6)], [One convention everywhere; conversion is the caller's choice], [@sec-conventions], [`7dbb010`],
  [09-30], [MCSR port proposed: operator split for rate effects, consistent Lode-dependent $F$, accumulated $epsilon_q^p$, generic integrators; decisions open], [Rate dependence does not fit `csm_model_t` as is], [@ch-mcsr], [—],
  [09-30], [Bingham port proposed: standalone update or a base-type stress-update hook (shared with MCSR); decisions open], [Fluid regime is not a plastic return and needs $Delta t$], [@ch-bingham], [—],
  [09-30], [Bingham code cleaned up in place (csm-tensors helpers, one 6-component path, private module); behaviour pinned by tests before and after; legacy copy kept], [Readable base for the port], [@sec-bingham-cleanup], [`7b9e168`],
  [09-30], [GPU design principles recorded: physics in pure procedures on plain-data params/state; integrators are free procedures with method and `iparams` passed in; class layer thin and shallow; a model need not use it], [Keep the GPU path (flat integrators + pure functions) open; principles existed in `ARCHITECTURE.md` but were not in the manual], [@ch-principles], [`18aa83d`],
  [09-30], [Rejected: root abstract type above `csm_model_t` with a type-bound `update_stress` and the integrator stored on the model], [Grows the class layer and moves integration into methods (principles 3–4)], [@ch-principles], [`18aa83d`],
  [09-30], [Bingham enters as a pure update on plain data, outside the class layer (decision 1, proposed); focus on Bingham before MCSR], [Bingham is not a yield-surface return; MCSR needs more design decisions], [@sec-bingham-decisions], [`18aa83d`],
  [09-30], [Bingham ported: `bingham_params_t` + pure functions + non-pure `bingham_update`; Newtonian fluid regime and start-of-increment switch kept; no tangent returned; $Delta t <= 0$ logged with stress unchanged; `esm_bingham` removed; UMAT wrapper deferred], [Direct, iteration-free update; logging kept out of the pure physics], [@sec-bingham-decisions], [`75d0433`],
  [10-01], [Continuum elastoplastic tangent @D-ep: pure `continuum_tangent` on plain arrays + one concrete (not deferred) `csm_model_t%elastoplastic_tangent` binding; per-model pure wrapper (`mcss_continuum_tangent`)], [Formula is model-independent; a deferred binding would copy it into every model; pure layer keeps the GPU path], [@sec-tangent], [`7784ca1`],
  [10-01], [Continuum, not consistent, tangent], [Neither integrator has a closed-form derivative (substepping, drift correction)], [@sec-tangent], [`7784ca1`],
  [10-01], [Tangent is elastic when $F(bold(sigma)_"end") < -"ftol"$; caller passes `ftol`; integrators unchanged], [Unloading increments must get $bold(D)^e$; `ftol` lives in `integrator_params_t`, not on the model], [@sec-tangent], [`7784ca1`],
  [10-01], [Singular denominator ($<= 10^(-10) |bold(n) dot bold(D)^e bold(m)|$): return $bold(D)^e$, `is_singular` from the pure function, warning logged by the method], [Newton can continue; pure layer stays I/O-free], [@sec-tangent], [`7784ca1`],
  [10-01], [element-driver `csm_update` returns `elastoplastic_tangent` (its milestone 6, I8); pending, see the snap-back bug], [Newton was slow with $bold(D)^e$ under plasticity], [@sec-tangent], [—],
  [10-02], [`mcss_initial_statev(c_peak, phi_peak, psi_peak)`: virgin `STATEV(1:10)` from the labelled peak inputs, angles in degrees as in `PROPS`, stored in radians; exported], [Solver default `STATEV = 0` gives NaN; the radian/degree split between `STATEV` and `PROPS` is easy to get wrong], [@sec-statev], [`7784ca1`],
  [10-02], [`state_names()` deferred in `csm_model_t`: one name per `snapshot` entry, same order (`STATE_NAME_LEN` = 16); MCSS names in the plain-data `MCSS_STATE_NAMES` (= `STATEV` layout, engineering shear named `gamma_p_ij`); linear elastic empty], [Lets a driver (element-driver) label state output, a poor man's dataframe; deferred because the layout is model-specific, like `snapshot`], [@sec-statev], [`74b183b`],
  [10-02], [`mcss_set_params(G, nu, c_peak, ..., factor, [yield_tol, max_substeps, dt_min, as_params])` returns `PROPS(1:18)` from labelled inputs (PROPS units, angles in degrees; Abbo–Sloan constants only as a whole `abbo_sloan_params_t`); `mcss_props_names()` returns the 18 names in PROPS order], [Build and label PROPS without counting indices; the six smoothing constants must stay consistent (bug: $theta_T$ alone)], [@sec-departures], [`74b183b`],
  [10-02], [`PROPS` shrunk from 19 to 18: the unused integrator slot 10 removed, entries 11--19 moved down by one (departure 7)], [Dead slot since the CMNAME suffix selects the integrator; renumbering is cheapest before external input decks exist], [@sec-departures], [`74b183b`],
  [10-02], [PROPS/STATEV conversions are pure functions on plain data in `mcss_functions.f90` (`mcss_params_from_props`, `mcss_iparams_from_props`, `mcss_state_from_statev`, `mcss_statev_from_state`, `mcss_set_params`, `mcss_props_names`, `mcss_initial_statev`; layouts documented there); `mcss_from_props`, `mcss_load_state`, `mcss_save_state`, `snapshot`, `restore` wrap them; all exported], [Every helper has a pure functional form and an OOP wrapper, so the GPU path needs no class layer (@ch-principles); one place for the index layout], [@sec-statev], [`74b183b`],
  [10-02], [One-step initialisation: `mcss_model(...)` (OOP) and `mcss_params` + `mcss_initial_state` (pure) from labelled inputs; `mcss_check_params` validates, `mcss_model` stops on a bad value; virgin state only; no integrator settings as inputs; `linear_elastic_model(G, nu)` + `le_check_params`], [Enter every parameter once; the state follows from the parameters, so `STATEV = 0` cannot happen on this path. Pre-softened starts not needed (user, 2026-10-02). Name `mcss_model`, not an overloaded `mcss_model_t(...)` constructor], [@sec-mcss-init], [`74b183b`],
  [12-13], [C interface `src/capi/csm_capi_mcss.f90`: `bind(C)` routines on plain `PROPS`/`STATEV`/`sig` arrays wrapping the pure MCSS functions, and `csm_mcss_integrate` (class layer, `integrate_stress`; method code 0 Euler, 1 cutting plane; `status` 1 for an unknown method); not in `critical_soil_models`; tested by `test_capi`], [External verification (csm.jl: reference ODE solutions, finite-difference and tangent checks in Julia/SciML) without touching the class layer; plain arrays keep the GPU-path rules. Integrator failure is still `error stop`, so callers isolate runs in a subprocess], [—], [`be0cf10`],
  [10-01], [Plane stress removed (supersedes "deferred", 09-27): `enforce_plane_stress` deleted from `umat_mcss`; `PROBLEM_PLANE_STRESS` and its `inflate`/`deflate`/`deflate_stiffness` cases deleted from csm-tensors; `problem_type` stops on NDI = 2, NSHR = 1], [Rarely needed in geotechnical analysis; the only implementation was wrong (integrated twice) and `deflate_stiffness` did not condense $sigma_33 = 0$], [—], [`0e7e5ad`, csm-tensors `1d18c36`],
  [12-16], [Implicit (backward Euler) return `implicit_return` / `_INTEG_IMPLICIT`, generic over `csm_model_t`, with the algorithmic tangent from the implicit function theorem], [Large steps in one solve; a consistent tangent for Newton in the PDE solver], [@sec-implicit], [`5479975`],
  [12-16], [fortnum is a hard dependency, pinned to a commit (`5107082`); used only in the class layer (integrators), never in `*_functions.f90`], [User decision; pre-1.0, single maintainer, so pinned; `class(*)` contexts are CPU-only (@ch-principles)], [@sec-implicit], [`5479975`],
  [12-16], [Implicit return: flow direction at the end stress and the *start* state, $bold(m)(bold(sigma)_(n+1); bold(kappa)_n)$, used for both the stress return and the hardening], [Same plastic strain in both updates without internal variables as unknowns; differs from fully implicit at second order], [@sec-implicit], [`5479975`],
  [12-16], [Implicit return Jacobian by finite differences (forward in the solver, central for the tangent); no second derivatives required from models], [Works for every model now; exact Jacobian (fortad) to follow and be checked against it], [@sec-implicit], [`5479975`],
  [12-26], [State is an argument: `integrate_stress(model, sig, state, deps, method)`, `state` a flat array of `model%n_state()` numbers owned by the caller, started by `model%initial_state(state)`. The model holds parameters only and is `intent(in)` everywhere. `snapshot`, `restore`, `mcss_load_state`, `mcss_save_state` removed; `STATEV` is passed as it is], [User decision, for fortMPM: one model per material serves many particles (and threads), without loading and unloading. Results identical to the last digit in all integrators; time per call between 5% more and 20% less], [@sec-statev], [—],
  [12-26], [fortnum comes from our fork, `CriticalSoilModels/fortnum`, without the line `openmp = "*"`], [LFortran does not support `!$omp declare target` (issue 18847); the fork is updated by merging upstream], [@sec-implicit], [—],
  [12-26], [NorSand and MCSR ported; `pre_step(state, sig)` added to `csm_model_t`], [Stress-dependent stiffness; no effect on MCSS], [@ch-norsand, @sec-mcsr-port], [—],
  [12-26], [Model procedures, `euler_substep` and `cutting_plane` are `pure`; `integrate_stress` is not (log, and fortnum's solver in the implicit method)], [Side effects are caught by the compiler; the integrators can run in `do concurrent`], [@sec-cp-negative], [—],
  [12-26], [Integrators return an optional integer `status`; a failed increment is undone; without `status` it is still an `error stop` (extends 09-27)], [A solver must be able to go on, or stop cleanly, when one of its points fails; integers can be set in parallel loops], [@sec-status], [—],
  [12-26], [Empirical correlations in `src/utils/correlations.f90`, first $K_0 = 1 - sin phi'$ (`k0_jaky`, degrees). They move to their own package if the number grows large; until then the file uses only `wp`, and no model uses it], [User decision; needed to start a soil column at rest], [—], [—],
)

== Bugs <sec-bug-log>

Status: *fixed*, *open*, *deferred*, or *legacy* (in reference code only; recorded so it is not ported).

#table(
  columns: (auto, auto, 1.6fr, auto, auto),
  align: (left, left, left, left, left),
  table.header([*Found*], [*Where*], [*Bug*], [*Status*], [*Fix*]),
  [09-27], [`mcss_hardening_modulus`], [$partial F \/ partial c$ divided by $c$: NaN for cohesionless material], [fixed], [`f53676d`],
  [09-27], [`mcss_hardening_modulus`], [$d epsilon_q^p \/ d lambda = epsilon_q ("dev" bold(m))$ inconsistent with the total-strain law: $H$ 9× too large on non-proportional paths], [fixed], [`f53676d`],
  [09-27], [`euler_substep`], [Infinite loop when a substep keeps failing at `dt_min`], [fixed], [`955a7a4`],
  [09-27], [`euler_substep`], [Unbounded step growth (factor up to ≈ 9000)], [fixed], [`955a7a4`],
  [09-27], [`euler_substep`], ["No growth after a rejection" guard was a no-op], [fixed], [`955a7a4`],
  [09-27], [`correct_drift`], [$H$ omitted from the denominator; no fallback; no convergence check], [fixed], [`3efcf44`],
  [09-27], [`find_yield_intersection`], [No elastic-unloading check: unload–reload increments integrated as plastic (58% stress error)], [fixed], [`3efcf44`],
  [09-27], [`find_yield_intersection`], [Pegasus silently stopped after 50 iterations], [fixed], [`3efcf44`],
  [09-27], [`umat_mcss` plane stress], [Stress integrated twice; bypasses the CMNAME integrator], [moot (plane stress removed 10-01)], [`0e7e5ad`],
  [09-27], [`umat_mcss`, `umat_linear`], [Voigt order hard-coded to Anura3D: σ13/σ23 swapped for Abaqus 3D (UMAT test: 25 kPa stress error when reintroduced)], [fixed], [`7dbb010`],
  [09-30], [`umat_mcss`, `umat_linear`], [`to_internal(STRESS(1:NTENS), ...)` with NTENS = 4 or 3 passed a short array to a 6-component dummy: out-of-bounds read in 2D], [fixed (call removed)], [`7dbb010`],
  [09-30], [MCSR, NorSand, Bingham UMATs], [Voigt order not set to Abaqus (MCSR's Anura3D reorder is commented out; NorSand/Bingham unverified). Not reachable from `UMAT`], [open (on porting)], [—],
  [09-27], [`umat_mcss`], [DDSDDE is the elastic stiffness, not a consistent tangent (slow implicit convergence)], [open (`elastoplastic_tangent` available, @sec-tangent; UMAT not switched: needs `UNSYMM` for $psi != phi$)], [—],
  [10-01], [element-driver + continuum tangent], [MCSS drained triaxial at 200 kPa fails at the snap-back (increment 166) with $bold(D)^"ep"$ for both integrators; passes with $bold(D)^e$. Post-peak Newton bimodal (3 or 35--45 iterations)], [open], [—],
  [10-02], [`umat_mcss` (#code("umat_mcss.f90:71"))], [`STATEV` is used as given: with the solver's default `STATEV = 0` ($c = phi = psi = 0$) the first shear increment returns NaN stress and state (probe, 3D, $gamma = 10^(-4)$ from $p = -100$ kPa). The user must initialise `STATEV(1:3)` to the peak values in radians; nothing checks it. Legacy initialised them on the first increment. Helper added 10-02: `mcss_initial_statev` (the UMAT still does not initialise)], [open], [—],
  [10-02], [`euler_step` (#code("euler_substep.f90:158")) + `correct_drift`], [No guard on $bold(n) dot bold(D)^e bold(m) - H <= 0$: with softening steeper than the elastic response, $d lambda < 0$ is clamped to 0 and the normal drift correction projects the stress back, so the stress stays on the *peak* surface with $epsilon_q^p = 0$ and no softening, silently (probe: `factor` $= 10^6$, $H = 1.5 times 10^7$ vs $1.2 times 10^4$; after 200 shear increments $c = c_p$, $|F| = 2 times 10^(-11)$). A zero denominator divides by zero. The cutting plane `error stop`s on the same condition. Also reached with a realistic `factor` $= 300$ (csm-testing `tangent_sensitivity`, drained triaxial at 200 kPa, peak 10 kPa / $30 degree$ / $10 degree$ to residual 2 kPa / $20 degree$ / $0 degree$): $q$ stays at the peak 431.4 kPa to 10% axial strain with $epsilon_q^p = 0$, with either Newton tangent], [open], [—],
  [10-02], [`mcss_as_params_from_props` (#code("mcss_functions.f90:314"))], [Each of `PROPS(13:18)` (was `14:19` before departure 7) is overridden independently: setting $theta_T$ alone keeps $A_1 dots B_2$ derived for $29.5 degree$, so $K$ jumps at $theta_T$ (probe, $phi = 30 degree$, $theta_T = 25 degree$: inner $K = 0.784$, outer $1.048$). `PROPS(13)` is in radians while `PROPS(5:8)` are in degrees. `mcss_set_params` takes the six constants together (`as_params`), which avoids this when PROPS is built with it. See the open item on deriving $A_1 dots B_2$], [open], [—],
  [10-02], [`mcss_params_from_props`, `mcss_iparams_from_props` (#code("mcss_functions.f90:289"), line 307)], [No validation of `PROPS` (indices after departure 7): `PROPS(10)` $= 0$ (yield tolerance) ends the first plastic increment with `error stop` in Pegasus (probe); `PROPS(12)` $= 0$ is not defaulted; `NPROPS < 12` reads out of bounds. `PROPS(11)` $= 0$ is the only defaulted entry. A legacy-layout deck (13 entries) is not detected and is read shifted by one. `mcss_check_params` (@sec-mcss-init) checks the material parameters but is not yet called from `mcss_from_props`], [open], [—],
  [10-02], [`euler_substep` error estimate (#code("euler_substep.f90:106"))], [Relative error uses the stress only; the internal variables ($c, phi, psi$ through $epsilon_q^p$) are not in the estimate, whereas Sloan et al. (2001) take the larger of the stress and hardening-parameter errors. Under fast softening the state error is uncontrolled (not measured)], [open (accuracy)], [—],
  [10-02], [`euler_substep` (#code("euler_substep.f90:60"))], [`stiff_e` is evaluated once per increment and reused in every substep and drift correction, contradicting the `elastic_stiffness` interface comment ("uses current state"). Correct for MCSS (constant $G, nu$); wrong for pressure-dependent elasticity (NorSand)], [latent], [—],
  [10-02], [`calc_a_smooth` (#code("mcss_functions.f90:285"))], [$a = s c cot(phi)$ with an exact-zero branch $a = s c$: $a sin phi -> s c$ as $phi -> 0$ but is $0$ at $phi = 0$, so the potential loses its apex smoothing exactly when $psi = 0$ (e.g. $psi_p = psi_r = 0$). Computing $a sin phi = s c cos phi$ directly avoids the branch. Minor], [open], [—],
  [10-02], [`mcss_plastic_potential` (#code("mcss_functions.f90:98"))], [The $psi -> phi$ interpolation range `J0` $= 0.001$ is in stress units: $10^(-3)$ kPa here, a different range if the solver works in Pa or MPa. Minor], [open], [—],
  [10-02], [legacy MCSS wrapper], [`STATEV(2:3)` initialised from `PROPS(5)`, `PROPS(7)` in *degrees*, then read as radians: the first yield check uses $phi = 30$ rad], [legacy], [—],
  [09-27], [legacy MCSS], [$epsilon_q$ uses tensor-shear weighting (4× shear contribution)], [legacy], [departure 2],
  [09-27], [legacy MCSS], [$d epsilon_q \/ d bold(epsilon)^p = 0$ at a virgin state], [legacy], [departure 3],
  [09-27], [legacy MCSS], [Softening from total strain: strength recovers on reversal], [legacy], [departure 1],
  [09-27], [legacy MCSS], [No elastic-unloading check in the split], [legacy], [—],
  [09-30], [legacy MCSS cutting plane], [Elastic branch sets `EpsP(:) = 0`], [legacy], [—],
  [09-30], [legacy MCSS cutting plane], [Silent non-convergence; prints on every call], [legacy], [—],
  [09-30], [MCSR cutting plane], [`(1.0 * No)` before the loop vs `(1.0 - No)` inside it], [open], [—],
  [09-30], [MCSR cutting plane], [Hardening derivative and dilatancy frozen during the iteration; silent non-convergence], [open], [—],
  [09-30], [MCSR core], [`MAXITER` never assigned (line 89 commented out) but used as the Newton and substep iteration limit], [open], [—],
  [09-30], [MCSR yield function], [Sign of $partial F \/ partial theta$ opposite to the derivative of $M(theta)$ (to be confirmed by FD)], [open], [—],
  [09-30], [MCSR $M(theta)$], [Under this library's Lode convention extension gets $1.25 M_"tc"$ and compression $M_"tc"$ (to check against the paper)], [open], [—],
  [09-30], [MCSR core], [$F$ uses $eta_y$ frozen at the start-of-increment Lode angle; gradient includes $partial M \/ partial theta$ (function and gradient inconsistent)], [open], [—],
  [09-30], [MCSR core], [$eta_y$ first initialised from the Lode angle of the strain increment, not the stress], [open], [—],
  [09-30], [MCSR `Get_I_coeff`], [Inertial number not dimensionless ($G_s$ in place of a density; $D_"part"$ in mm); noted in the code's TODO], [open], [—],
  [09-30], [Bingham UMAT], [$Delta t = 0$ divides by zero in the strain rate], [fixed (logged, stress unchanged)], [`75d0433`],
  [09-30], [Bingham UMAT], [`DDSDDE` not set in the fluid regime], [moot (no tangent returned; UMAT deferred)], [`75d0433`],
  [09-30], [Bingham UMAT], [Plane stress (`ntens = 3`) leaves the regime-switch variable uninitialised], [fixed (explicit stop)], [`7b9e168`],
  [09-30], [Bingham UMAT], [Fluid regime drops $tau_y$ (Newtonian, not Bingham) — to check against a reference], [kept by decision (deferred)], [—],
)

= Open items

+ Add an outer-region ($|theta| >= theta_T$) case for $H$.
+ Drained (stress-controlled) triaxial tests: done in a separate testing repo, not here.
+ Before any legacy-vs-new single-element comparison, account for the differences in @sec-departures.
+ Derive the Abbo–Sloan constants $A_1 dots B_2$ from $theta_T$ (see `TODO.md`).
+ Cutting plane: decide the negative-$Delta lambda$ treatment (accumulate vs signed increment) and the log volume (@sec-cp-negative).
