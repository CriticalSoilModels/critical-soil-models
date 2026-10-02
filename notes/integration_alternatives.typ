// Alternative stress-integration schemes: accuracy, robustness, cost, tangent.
// Included from theory_manual.typ at the end of the "Stress integration" chapter;
// headings are level 2/3 so this sits inside that chapter.
#import "template.typ": *

== Alternative integration schemes <sec-integration-alternatives>

Survey written 2026-10-02 to place the two implemented integrators (modified Euler substepping, @sec-substep;
cutting plane, @sec-cutting-plane) among the standard alternatives, and to rank them. Nothing in this
section is implemented except where a #code("file:line") is given; the recommendation at the end is #proposed.
Literature statements that were not re-read for this note are marked "(not checked)".

=== Common notation and the rate problem <sec-ia-notation>

One strain increment $Delta bold(epsilon)$ from the converged state $(bold(sigma)_n, bold(kappa)_n)$, assumed applied proportionally
(@sec-split). Trial stress $bold(sigma)_"tr" = bold(sigma)_n + bold(D)^e Delta bold(epsilon)$. As in @sec-consistency,
$ bold(n) = (partial F)/(partial bold(sigma)), quad bold(m) = (partial G)/(partial bold(sigma)), quad
  bold(h)(bold(sigma), bold(kappa)) = (d bold(kappa))/(d lambda), quad
  H = (partial F)/(partial bold(kappa)) dot bold(h), quad
  chi := bold(n) dot bold(D)^e bold(m) - H , $ <ia-chi>
with $H > 0$ softening, and $chi$ the consistency denominator (#code("euler_substep.f90:158"),
#code("cutting_plane.f90:66"), #code("csm_tangent.f90:45")). For MCSS, $bold(kappa) = epsilon_q^p$ (scalar),
$h = epsilon_q ("dev" bold(m))$ (@deq), and $c, phi, psi$ are functions of $epsilon_q^p$ (@soft-law).
With pseudo-time $T in [0, 1]$ along the plastic part $Delta bold(epsilon)_"ep"$ of the increment, the strain-driven
rate problem is the ODE
$ (d bold(y))/(d T) = bold(f)(bold(y)), quad bold(y) = (bold(sigma), bold(kappa)), quad
  bold(f) = mat(bold(D)^"ep" (bold(sigma), bold(kappa)) Delta bold(epsilon)_"ep"; dot(lambda) thin bold(h)), quad
  dot(lambda) = max(0, (bold(n) dot bold(D)^e Delta bold(epsilon)_"ep")/chi) $ <ia-ode>
with $bold(D)^"ep"$ from @D-ep. Every scheme below is either a time integrator for @ia-ode (explicit
family) or a discretisation of the incremental flow rule solved as an algebraic system (return-mapping
family). Two facts govern the comparison:

- *Smoothness of $bold(f)$.* $bold(f)$ is only piecewise smooth: the $max(0, dot)$ switch, the elastic–plastic
  split, the Abbo–Sloan branch switch at $|theta| = theta_T$ (@K: $K$ is matched in value and slope there,
  so $bold(n)$ is continuous but its stress derivative is not, unless the constants $A_1 dots B_2$ also
  match curvature; not checked for the hard-coded set), and the $psi -> phi$ interpolation for
  $J < J_0$. A scheme of order $p$ attains it only on substeps that do not straddle a switch; error
  control detects the order reduction by rejecting, a fixed-step scheme silently loses it.
- *Uniqueness.* For the strain-driven material point, the rate response is unique iff $chi > 0$.
  Under *mixed* control (element-driver drained triaxial: axial strain with lateral stresses prescribed)
  the relevant denominator is different (@sec-tangent: $H > E m_1 n_1$ at the peak), and it can vanish while
  $chi > 0$. No local integrator can restore a solution the global problem does not have; it can only
  make the loss visible (a singular algorithmic tangent) or step past it (IMPL-EX, @sec-ia-implex).

*Accuracy measures used below.* Local order $p$: error of one step of size $h$ (substep or whole
increment) is $O(h^(p+1))$. Global error at fixed increment size $Delta epsilon$ along a path of fixed length:
$O(Delta epsilon^p)$. An error-controlled scheme instead targets a user tolerance, and its cost
scales as $"stol"^(-1\/p)$ substeps per unit path.

=== Forward Euler, no substepping (baseline) <sec-ia-fe>

$ Delta lambda = max(0, (bold(n)_n dot bold(D)^e Delta bold(epsilon))/chi_n), quad
  bold(sigma)_(n+1) = bold(sigma)_n + bold(D)^e (Delta bold(epsilon) - Delta lambda thin bold(m)_n), quad
  bold(kappa)_(n+1) = bold(kappa)_n + Delta lambda thin bold(h)_n . $ <ia-fe>
This is one `euler_step` (#code("euler_substep.f90:139-164")) applied to the whole plastic part.
- *Accuracy*: local order 1, global $O(Delta epsilon)$. Drift $F(bold(sigma)_(n+1), bold(kappa)_(n+1)) = O(Delta epsilon^2)$ per increment and
  *accumulates*, because nothing returns the stress to the surface; with softening the drift is outward and
  overstates strength.
- *Stability*: explicit, conditionally accurate; no failure mode except $chi_n <= 0$.
- *Cost*: one evaluation of $(bold(n), bold(m), H)$; no iteration.
- *Tangent*: differentiable in closed form. Ignoring the split ($alpha$ fixed), $partial bold(sigma)_(n+1) \/ partial Delta bold(epsilon) = bold(D)^"ep" (bold(sigma)_n, bold(kappa)_n)$,
  i.e. the continuum tangent at the *start* of the increment. The library evaluates @D-ep at the *end*
  (#code("csm_model.f90:123")), which is the continuum tangent of the backward-Euler limit, not of this scheme.
- *Corners / GPU*: same as the smooth surface; trivially pure, branch-free apart from the $max$.

=== Modified Euler with error control and drift correction (implemented) <sec-ia-me>

Sloan, Abbo & Sheng (2001); @sec-substep. Two Euler evaluations per substep of size $Delta T$
(#code("euler_substep.f90:99-104")):
$ Delta bold(sigma)_1 = bold(f)_sigma (bold(y)) Delta T, quad Delta bold(sigma)_2 = bold(f)_sigma (bold(y) + Delta bold(y)_1) Delta T, quad
  bold(sigma) arrow.l bold(sigma) + 1/2 (Delta bold(sigma)_1 + Delta bold(sigma)_2) $
(Heun's method, #code("line 114")), with the relative error estimate @err of the *first-order* solution (line 106),
step control $q = 0.9 sqrt("stol"\/R)$ (lines 111, 125; exponent $1\/2$ because $R = O(Delta T^2)$), and drift
correction after every accepted substep (line 118, @sec-drift).
- *Accuracy*: local order 2 on the accepted (extrapolated) solution, so the controlled error is that of the
  lower-order estimate and the true local error is $O(Delta T^3)$, smaller. Error control is per step and
  relative; Sloan et al. (2001) report the resulting global stress error to be of the order of `stol`
  (not checked as a bound; it is not one in general). Independent of the global increment.
- *Drift*: $|F| < "ftol"$ after every accepted substep (consistent correction, fallback normal correction).
  The consistent correction moves the state, so it is part of the scheme, not a post-process.
- *Stability*: explicit; robust to any increment size because the substep shrinks, at a cost that grows
  without bound as $chi -> 0^+$ (stiff limit) or near a switch.
- *Cost*: per attempt, 2 evaluations of $(bold(n), bold(m), H)$, 2 `snapshot`/`restore` pairs, 1–3 yield
  evaluations; plus Pegasus for the split. First derivatives only.
- *Tangent*: no closed form. $Delta bold(sigma)(Delta bold(epsilon))$ is a composition of a data-dependent number of substeps,
  rejections, $max(0, dot)$ clamps and drift iterations, so it is only piecewise differentiable.
  Differentiating the accepted sequence (fixed $Delta T_k$) needs $partial bold(m) \/ partial bold(sigma)$, $partial H \/ partial bold(sigma)$, $partial H \/ partial bold(kappa)$
  (second derivatives) and the drift step's derivative; a perturbation tangent (Pérez-Foguet et al. 2000)
  needs 6 extra integrations. Hence the continuum tangent and non-quadratic Newton (@sec-tangent).
- *Softening*: `euler_step` divides by $chi$ without a sign check (lines 158–160). For $chi < 0$ with loading,
  $Delta lambda < 0$ is clamped to $0$ (line 160) and the substep is *elastic*; drift correction then rejects the
  consistent correction (line 306) and applies the normal correction. For $chi = 0$ the division gives
  $plus.minus infinity$ or NaN. So the explicit scheme passes $chi <= 0$ silently with a non-physical answer,
  whereas the cutting plane stops (#code("cutting_plane.f90:69-70")). Not yet logged as a bug (left to the log
  owner).
- *Corners*: Abbo–Sloan rounding makes $bold(n)$ continuous; the rounding region ($theta_T = 29.5 degree$ to $30 degree$) has
  high curvature, so substeps shrink there (the tangent tests in the rounded triaxial corner confirm $O(h)$
  agreement, @sec-tangent).
- *GPU*: pure-able, but the substep count is data dependent (divergence across Gauss points), and
  `snapshot` returns an allocatable (#code("csm_model.f90:95")); a flat version copies a plain `state_t`.

=== Embedded Runge–Kutta substepping (RK23, RK45) <sec-ia-rk>

Same framework as @sec-ia-me with a higher-order embedded pair for @ia-ode. With stages
$bold(k)_i = bold(f)(bold(y) + Delta T sum_(j<i) a_(i j) bold(k)_j)$,
$ bold(y)^((p)) = bold(y) + Delta T sum_i b_i bold(k)_i, quad bold(y)^((p-1)) = bold(y) + Delta T sum_i hat(b)_i bold(k)_i, quad
  R = norm(bold(sigma)^((p)) - bold(sigma)^((p-1))) \/ norm(bold(sigma)^((p))), quad
  q = 0.9 ("stol"\/R)^(1\/p) $
(local extrapolation: advance with the order-$p$ solution). Modified Euler is the $(2, 1)$ pair.
- *Bogacki–Shampine 3(2)*: 4 stages, first-same-as-last (FSAL), so 3 new evaluations per accepted step.
  *Dormand–Prince 5(4)*: 7 stages, FSAL, 6 new evaluations. Each evaluation is one `euler_step`-like
  rate evaluation at an intermediate $(bold(sigma), bold(kappa))$, i.e. one $(bold(n), bold(m), H)$ evaluation and one state
  restore.
- *Accuracy*: local order 3 or 5. For a smooth path, the number of substeps per unit path is
  $prop "stol"^(-1\/p)$, so at tight tolerance (`stol` $<= 10^(-6)$) the higher pair wins despite more stages; at
  `stol` $= 10^(-3) dots 10^(-4)$ (the library default) modified Euler is competitive. Sloan et al. and Sheng et al.
  compared modified Euler with Runge–Kutta pairs for critical-state models and found modified Euler the most
  efficient at engineering tolerances (not checked: which pairs and which models). The order is lost on
  substeps that straddle a switch of @ia-ode, where the high-order pair pays for its extra stages without
  benefit and error control rejects instead.
- *Drift*: $O("stol")$ per substep; drift correction still needed (same `correct_drift`).
- *Tangent, softening, corners*: as @sec-ia-me (no closed-form tangent; same $chi <= 0$ issue in every stage).
- *GPU*: a Butcher table is plain constant data; one generic pure substep routine serves all pairs.
  More stages means more state copies per substep, but fewer substeps; divergence as @sec-ia-me.

=== Cutting-plane return (implemented) <sec-ia-cp>

Ortiz & Simo (1986); @sec-cutting-plane, update @cp-iter (#code("cutting_plane.f90:58-92")). From $bold(sigma)^((0)) = bold(sigma)_"tr"$:
$ Delta lambda^((k)) = F^((k)) / chi^((k)), quad bold(sigma)^((k+1)) = bold(sigma)^((k)) - Delta lambda^((k)) bold(D)^e bold(m)^((k)), quad
  bold(kappa)^((k+1)) = bold(kappa)^((k)) + Delta lambda^((k)) bold(h)^((k)) . $
- *Accuracy*: the converged update is $bold(sigma)_(n+1) = bold(sigma)_"tr" - bold(D)^e sum_k Delta lambda^((k)) bold(m)^((k))$: the flow direction is a
  weighted mix of directions at the iterates, which all lie *outside* the final surface. Consistent to first
  order, global $O(Delta epsilon)$, confirmed by the convergence table in @sec-cutting-plane ($8.7 times 10^(-3) -> 10^(-4) -> 10^(-5)$
  per decade of increments). Exact (equal to the closest point) only when $bold(m)$ and $bold(n)$ are constant along the
  return.
- *Convergence of the iteration*: Newton on $F$ along the return path with only the first-order part of the
  Jacobian; the paper states a quadratic rate in the limit (Fig. 2). With softening the first cut overshoots
  inside (@sec-cp-negative), giving $Delta lambda < 0$ at iteration 2 on almost every plastic increment.
- *Drift*: none at convergence, $|F| < "ftol"$ (line 89).
- *Stability*: not unconditionally stable; for large increments on a curved surface the iteration can
  diverge or cycle (capped at `max_return_iters`, line 92).
- *Cost*: per iteration one $(bold(n), bold(m), H, bold(D)^e)$ evaluation, a scalar division, one yield evaluation; no
  linear solve, no second derivatives. Typically 2–4 iterations (not measured here).
- *Tangent*: no closed form for curved surfaces; the result depends on $Delta bold(epsilon)$ through every cut. Linearising
  only the last cut gives @D-ep at the end state, i.e. the library's continuum tangent; the measured
  element-driver counts with it (19–36 mean iterations, @sec-tangent) show it is far from consistent under softening.
- *Softening*: stops for $chi^((k)) <= 0$ (line 69). Negative $Delta lambda$ *adds* damage under the accumulated $epsilon_q^p$
  (open, @sec-cp-negative).
- *Corners*: as the smooth surface; the high curvature of the rounding is where cuts converge slowest.
- *GPU*: the best fit of the implemented schemes: scalar iteration, no solve, no state rollback. Needs the
  logger (line 81) and `error stop` replaced by a status.

=== Closest-point projection: backward Euler return mapping <sec-ia-cpp>

Simo & Taylor (1985, 1986); Simo & Hughes (1998). Fully implicit flow rule, all gradients at $n+1$:
$ bold(r)_sigma &= bold(sigma) - bold(sigma)_"tr" + Delta lambda thin bold(D)^e bold(m)(bold(sigma), bold(kappa)) = bold(0) \
  bold(r)_kappa &= bold(kappa) - bold(kappa)_n - Delta lambda thin bold(h)(bold(sigma), bold(kappa)) = bold(0) \
  r_F &= F(bold(sigma), bold(kappa)) = 0, quad Delta lambda >= 0 $ <ia-be>
solved by Newton in $(bold(sigma), bold(kappa), Delta lambda)$: $6 + n_kappa + 1$ unknowns, 8 for MCSS. For associated flow and
constant $bold(D)^e$, $bold(sigma)_(n+1)$ is the closest point to $bold(sigma)_"tr"$ in the energy norm $norm(dot)_((bold(D)^e)^(-1))$. For MCSS the
accumulation is $Delta epsilon_q^p = Delta lambda thin epsilon_q ("dev" bold(m)_(n+1)) >= 0$, consistent with the damage-like law provided $Delta lambda >= 0$.
- *Jacobian* (needs second derivatives): $partial bold(m) \/ partial bold(sigma)$ (Hessian of $G$, through $partial^2 J \/ partial bold(sigma)^2$,
  $partial^2 J_3 \/ partial bold(sigma)^2$, $K''(theta)$ and the $theta_T$ branch), $partial bold(m) \/ partial bold(kappa)$ (through $c, psi$), $partial F \/ partial bold(kappa)$,
  $partial bold(h) \/ partial bold(sigma)$ (again $partial bold(m) \/ partial bold(sigma)$), $partial bold(h) \/ partial bold(kappa)$. None exist in the code today.
- *Algorithmic tangent* (closed form). With $bold(kappa)$ eliminated for display (frozen-$bold(kappa)$ form) and
  $ bold(Xi) = [ (bold(D)^e)^(-1) + Delta lambda thin (partial bold(m))/(partial bold(sigma)) ]^(-1), quad
    bold(D)^"alg" = bold(Xi) - ((bold(Xi) bold(m)) (bold(n)^T bold(Xi)))/(bold(n) dot bold(Xi) bold(m) - tilde(H)) , $ <ia-Dalg>
  i.e. @D-ep with $bold(D)^e -> bold(Xi)$ and $H -> tilde(H)$, where $tilde(H)$ collects the linearised $bold(kappa)$ equations
  (equal to $H$ when $bold(h)$ is independent of $bold(sigma), bold(kappa)$). In general it is obtained from the inverse of the
  converged local Jacobian; $bold(D)^"alg" -> bold(D)^"ep"$ as $Delta lambda -> 0$. With it the global Newton iteration converges
  quadratically near a solution (Simo & Taylor 1985), provided the solution is locally unique.
- *Accuracy*: local order 1, global $O(Delta epsilon)$; the error constant is usually smaller than forward Euler's for
  curved surfaces because the direction at the end is used.
- *Stability*: unconditionally stable; for associated flow, perfect plasticity or hardening, B-stable
  (contractive) (Simo & Govindjee 1991). Neither holds for non-associated flow or softening.
- *Softening*: the local problem reduces to the scalar $f(Delta lambda) = F(bold(sigma)(Delta lambda), bold(kappa)(Delta lambda)) = 0$ with
  $f(0) > 0$ and $f'(0) = -chi_"tr"$ (evaluated at the trial point). For $chi > 0$ throughout, $f$ decreases and the
  root is unique; with steep softening $f$ can be non-monotone (several roots, or none), and plain Newton
  can converge to $Delta lambda < 0$ or diverge. Remedies: line search on $norm(bold(r))$, a bracketed scalar solve in
  $Delta lambda$, or substepping (@sec-ia-implicit-sub). $det bold(D)^"alg"$ (or of the global stiffness) $-> 0$ at the
  loss of uniqueness, which is the signal a path-following driver needs.
- *Corners*: on the Abbo–Sloan surface the Hessian is large in the rounding zone (curvature $prop 1\/(30 degree - theta_T)$) and
  at the tip ($prop 1\/a$), which shrinks Newton's convergence radius; true MC corners need @sec-ia-principal.
- *Cost*: 3–8 Newton iterations typical (not measured), each an $8 times 8$ dense solve plus $(bold(n), bold(m), H)$ and
  their derivatives. More code than any other scheme here: all Hessians, each needing an FD check
  (#code("test/fd_checks.f90") already provides the method).
- *GPU*: good: fixed-size unknowns, a pure unrolled LU on a stack $8 times 8$ array, no allocatables,
  bounded iteration count with a status on failure. `stdlib_linalg` `solve` is CPU only.

*Generalised midpoint / $theta$-method* (Ortiz & Popov 1985). Evaluate the flow direction at
$bold(sigma)_(n+theta.alt) = (1 - theta.alt) bold(sigma)_n + theta.alt bold(sigma)_(n+1)$, $theta.alt in [0, 1]$, with consistency $F_(n+1) = 0$ (one of the two variants studied):
$ bold(sigma)_(n+1) = bold(sigma)_"tr" - Delta lambda thin bold(D)^e bold(m)(bold(sigma)_(n+theta.alt), bold(kappa)_(n+theta.alt)), quad F(bold(sigma)_(n+1), bold(kappa)_(n+1)) = 0 . $
$theta.alt = 0$ is forward Euler with a return to the surface, $theta.alt = 1$ is @ia-be. Second order only for
$theta.alt = 1\/2$; unconditionally stable for $theta.alt >= 1\/2$. The trade-off reported by Ortiz & Popov: $theta.alt = 1\/2$ is most
accurate for small increments, $theta.alt = 1$ is better behaved for large ones on curved surfaces (not checked
in detail). Simo & Hughes (1998) note that for $theta.alt < 1$ the algorithmic tangent loses the simple structure of
@ia-Dalg (not checked). Same Hessians, same cost as $theta.alt = 1$.

=== Principal-space return for Mohr–Coulomb with corner and apex returns <sec-ia-principal>

de Souza Neto, Perić & Owen (2008), Ch. 8 (not checked: section numbers). For isotropic elasticity and an
isotropic yield function, @ia-be is coaxial with $bold(sigma)_"tr"$, so it can be solved in principal stresses
$sigma_1 >= sigma_2 >= sigma_3$ of the trial state with the trial eigenvectors. True MC is then six planes meeting at
edges and an apex; each return is a backward-Euler return onto a face, an edge (two multipliers, Koiter's
rule) or the apex:
$ bold(sigma)_(n+1)^"pr" = bold(sigma)_"tr"^"pr" - sum_(a in cal(A)) Delta lambda_a bold(D)^e_"pr" bold(m)_a, quad F_a(bold(sigma)_(n+1)^"pr", bold(kappa)_(n+1)) = 0 quad (a in cal(A)) $
with the active set $cal(A)$ chosen by tests on the result: main plane first; if the returned stress violates
the ordering, the right or left edge ($2 times 2$ system); if the edges fail, the apex (scalar).
- *Accuracy*: with constant $bold(n)_a, bold(m)_a$ on a face (fixed $phi, psi$) and linear hardening the return is
  the *exact* solution of @ia-ode for a strain path that stays on that face with fixed principal directions;
  with MCSS softening of $phi$ and $psi$ the face normals change with $bold(kappa)$, so it is backward Euler, first order.
- *Robustness*: very high: one scalar or $2 times 2$ Newton for linear $c(epsilon_q^p)$, exact corner and apex
  treatment; no rounding curvature.
- *Tangent*: closed form, including the spectral terms from the derivative of the eigenprojections, with
  special cases for repeated principal stresses.
- *Versus Abbo–Sloan (current)*: Abbo–Sloan replaces the corners by a $C^1$ rounding ($|theta| >= theta_T$, @K) and the apex by
  a hyperbola ($a$, @a), so one smooth gradient exists everywhere and the generic integrators need no
  active-set logic. The price is (i) a different material at the corners and apex (strength differs from MC
  in $|theta| > theta_T$ and near the tip), (ii) high curvature in the rounding, hard for any implicit return, and
  (iii) no exact face solution. Switching MCSS to principal-space MC would change the model, not just the
  integrator, and add to the departures from legacy (@sec-departures).
- *GPU*: a closed-form $3 times 3$ symmetric eigen-solve (or Jacobi), a few branches for the active set; fixed
  cost, moderate divergence. Model-specific: it is not a generic integrator over `csm_model_t`.

=== Implicit substepping <sec-ia-implicit-sub>

Apply @ia-be on each substep $Delta bold(epsilon)_k = Delta T_k Delta bold(epsilon)_"ep"$, $sum_k Delta T_k = 1$, starting each from the previous substep's
converged state. Error control by step doubling (one step versus two half steps, local error $approx$ their
difference, $q = 0.9 ("stol"\/R)^(1\/2)$ for order 1); Richardson extrapolation of the pair gives order 2.
- *Accuracy*: order 1 per substep; reaches a tolerance like @sec-ia-me but with $prop "stol"^(-1)$ substeps, so
  more substeps than modified Euler for the same `stol`.
- *Robustness*: each substep is unconditionally stable and the smaller $Delta lambda$ keeps Newton inside its
  convergence radius in the rounding and under softening; the usual fallback when a single return fails.
- *Tangent*: closed form by the chain rule over the substeps (Pérez-Foguet et al. 2001):
  $partial bold(y)_k \/ partial Delta bold(epsilon) = bold(A)_k thin partial bold(y)_(k-1) \/ partial Delta bold(epsilon) + bold(B)_k Delta T_k$, with $bold(A)_k, bold(B)_k$ from the substep's converged Jacobian.
  Quadratic global convergence is kept for a fixed substep sequence (the sequence itself is not
  differentiable in $Delta bold(epsilon)$).
- *Cost*: substeps $times$ Newton iterations $times$ $8 times 8$ solves; the most expensive scheme here.
- *GPU*: two nested data-dependent loops; workable with caps and a status.

=== IMPL-EX <sec-ia-implex>

Oliver, Huespe & Cante (2008). Two stages per increment. *Implicit stage*: after global convergence, a
standard return @ia-be gives $Delta lambda_n$, $bold(kappa)_(n+1)$ (stored, used only for extrapolation). *Explicit stage*: the
stress used by the global solver comes from a linear extrapolation of the multiplier in time,
$ Delta tilde(lambda)_(n+1) = (Delta t_(n+1))/(Delta t_n) Delta lambda_n, quad
  tilde(bold(kappa))_(n+1) = bold(kappa)_n + Delta tilde(lambda)_(n+1) bold(h)_n, quad
  tilde(bold(sigma))_(n+1) = bold(sigma)_"tr" - Delta tilde(lambda)_(n+1) bold(D)^e bold(m)_n , $
(the exact choice of which quantities are extrapolated and where $bold(m)$ is evaluated differs between the
paper's damage and plasticity versions; not checked for this form). For fixed $Delta tilde(lambda)$ and $bold(m)_n$, $tilde(bold(sigma))$ is affine in
$Delta bold(epsilon)$ with tangent $bold(D)^e$ (or an equally constant "extrapolated" secant), so the global problem in each step
is *linear*: one Newton iteration, positive definite tangent even past the peak.
- *Accuracy*: first order, plus an extrapolation error $O(Delta t)$; consistency is not enforced at $n+1$
  ($F(tilde(bold(sigma))_(n+1)) != 0$, bounded by the extrapolation error). The least accurate scheme at a fixed increment;
  the paper uses adaptive time stepping to bound the error.
- *Robustness*: highest of all for softening: no local or global iteration can fail. Past a snap-back it
  produces a continuous answer that lags the true (non-unique or non-existent) static response, so it
  *hides* the instability rather than resolving it.
- *Needs*: a time or load parameter ($Delta t_(n+1) \/ Delta t_n$: `DTIME` in the UMAT, increment ratio in element-driver)
  and $Delta lambda_n$ as an extra state variable.
- *GPU*: excellent for the explicit stage (no iteration); the implicit stage is one return per converged step.

=== Exact and exponential-map integration <sec-ia-exact>

For von Mises perfect plasticity with constant elastic moduli and a constant deviatoric strain rate within
the increment, the rate equations are a linear ODE in the deviatoric stress on the yield cylinder and can
be integrated in closed form (Krieg & Krieg 1977); the consistent tangent of the exact update is also in
closed form (Wei, Perić & Owen 1996, not checked). Exponential-map schemes (e.g. Auricchio & Beirão da
Veiga 2003) extend this to linear hardening and satisfy consistency exactly. Both rely on the
structure of J#sub[2]: pressure-independent, Lode-independent, associated, with the radial return direction
$bold(m) prop bold(s)$. MCSS has none of these: $F$ and $G$ depend on $p$ and $theta$, flow is non-associated, and softening of
$c, phi, psi$ changes the surface's shape, so @ia-ode is genuinely non-linear and has no closed-form solution.
Exact integration is useful here only as a *reference solution* for a linear-elastic/von Mises test model.

=== Ranking <sec-ia-ranking>

*Accuracy and robustness are separate rankings.* Accuracy (rows ordered by theoretical global error at a
fixed increment, smooth path) says how close one increment is to the solution of @ia-ode. Robustness says
whether an answer is returned at all for large increments, softening and corners. Error-controlled schemes
reach `stol` for *any* increment, so they are ranked among themselves by cost to reach a tolerance; a
first-order implicit scheme can be the least accurate per increment and the most robust.

#table(
  columns: (auto, auto, auto, 1fr, 1fr, auto),
  align: (left, center, left, left, left, center),
  table.header([*Scheme*], [*Local order*], [*Global error, fixed $Delta epsilon$*], [*Robustness*], [*Cost per increment*], [*Consistent tangent*]),
  [Exact (J#sub[2] only)], [exact], [0 (round-off)], [high], [1 closed-form update], [closed form],
  [RK45 (Dormand–Prince) + control], [5], [$approx$ stol, any $Delta epsilon$], [medium: explicit; cost $-> infinity$ as $chi -> 0^+$], [6 rate evals per substep; fewest substeps at tight stol], [no],
  [RK23 (Bogacki–Shampine) + control], [3], [$approx$ stol, any $Delta epsilon$], [medium], [3 per substep], [no],
  [Modified Euler + control (*current*)], [2], [$approx$ stol, any $Delta epsilon$], [medium; passes $chi <= 0$ silently], [2 per substep + drift + split], [no],
  [Implicit substepping + control], [1 (2 with Richardson)], [$approx$ stol, any $Delta epsilon$], [high], [highest: substeps $times$ Newton $times$ $8 times 8$ solve], [closed form (chain rule)],
  [Generalised midpoint, $theta.alt = 1\/2$], [2], [$O(Delta epsilon^2)$], [medium for large steps], [Newton, Hessians], [closed form, less simple],
  [Closest point (backward Euler)], [1], [$O(Delta epsilon)$, small constant], [high: unconditionally stable; softening needs line search], [3–8 Newton, $8 times 8$ solve, Hessians], [closed form @ia-Dalg],
  [Principal-space MC return], [1 (exact on a face with fixed $bold(n)_a, bold(m)_a$)], [$O(Delta epsilon)$], [very high, exact corners and apex], [eigen-solve + scalar or $2 times 2$ Newton], [closed form + spectral terms],
  [Cutting plane (*implemented*)], [1], [$O(Delta epsilon)$ (measured)], [low–medium: fails on large steps, stops at $chi <= 0$], [2–4 scalar iterations, first derivatives], [no (continuum only)],
  [Forward Euler, no substeps], [1], [$O(Delta epsilon)$ + accumulating drift], [low], [1 rate eval], [continuum at $bold(sigma)_n$],
  [IMPL-EX], [1 + extrapolation], [$O(Delta epsilon)$, largest constant; $F != 0$], [highest: one global iteration, never fails], [1 return + 1 explicit update], [constant, exact for the linearised step],
)

Robustness ranking: IMPL-EX > principal-space MC $approx$ implicit substepping > closest point > error-controlled
explicit (RK45 $approx$ RK23 $approx$ modified Euler) > cutting plane > forward Euler. Cost to reach a fixed
`stol` with error control: RK45 < RK23 < modified Euler < implicit substepping at tight tolerance; at the
default `stol` $= 10^(-4)$ modified Euler and RK23 are close (measure before switching).

=== Recommendation for this library #proposed <sec-ia-recommendation>

Not a decision; to be discussed and, if adopted, logged in @ch-log.
+ *Accuracy is not the bottleneck.* The modified-Euler integrator already controls the error to `stol`
  independently of the increment; an RK23 pair would reduce the substep count only at tighter tolerances.
  Cheap and worthwhile now: make `euler_step` handle $chi <= 0$ explicitly (status, as in the cutting
  plane) instead of the silent clamp to an elastic substep (#code("euler_substep.f90:158-160")).
+ *The Newton problem is a tangent problem, and the snap-back is not an integrator problem.* For a
  consistent tangent, add a backward-Euler closest-point return for MCSS on the pure layer
  (#code("mcss_functions.f90")), with the Hessians of $F$ and $G$ (each FD-checked) and the tangent @ia-Dalg,
  falling back to implicit substepping when the local Newton fails. This would make the element-driver
  iteration counts quadratic where a solution exists, and turn the bimodal 3 / 35–45 counts into a
  test: if they persist with $bold(D)^"alg"$, they come from loading/unloading switching, not the tangent. Before
  writing the Hessians, a perturbation tangent of the *existing* `euler_substep` (6 extra integrations,
  CPU only, research path) gives the same diagnosis at almost no coding cost. The increment-166 failure
  at 200 kPa is a loss of uniqueness under axial-strain control; no tangent fixes it. It needs path
  following in element-driver (arc length, or control by a monotonic quantity such as lateral strain
  or $epsilon_q^p$), or IMPL-EX if the goal is only to pass the peak in boundary-value problems.
+ *GPU path.* The closest-point return fits best: fixed $8 times 8$ unknowns, a pure unrolled LU on stack
  arrays, a capped iteration count and a returned status. It needs the Hessians in the pure layer
  only; adding them as deferred procedures of `csm_model_t` would widen the class layer, against
  @ch-principles, so the generic class-layer integrators should keep first derivatives only. Error-controlled
  explicit substepping stays the research-path reference for accuracy.
+ *Not recommended for MCSS:* principal-space MC (changes the model and its departures from legacy);
  exact/exponential integration (does not apply); IMPL-EX as the default (least accurate; useful as an
  option for robustness only).

=== References <sec-ia-refs>

- F. Auricchio and L. Beirão da Veiga, "On a new integration scheme for von-Mises plasticity with linear
  hardening", _Int. J. Numer. Meth. Eng._ 56 (2003) (not checked).
- P. Bogacki and L. F. Shampine, "A 3(2) pair of Runge–Kutta formulas", _Appl. Math. Lett._ 2(4) (1989).
- E. A. de Souza Neto, D. Perić and D. R. J. Owen, _Computational Methods for Plasticity: Theory and
  Applications_, Wiley (2008).
- J. R. Dormand and P. J. Prince, "A family of embedded Runge–Kutta formulae", _J. Comput. Appl. Math._ 6(1) (1980).
- R. D. Krieg and D. B. Krieg, "Accuracies of numerical solution methods for the elastic-perfectly plastic
  model", _J. Pressure Vessel Technol._ 99(4) (1977).
- J. Oliver, A. E. Huespe and J. C. Cante, "An implicit/explicit integration scheme to increase
  computability of non-linear material and contact/friction problems", _Comput. Methods Appl. Mech. Eng._
  197 (2008).
- M. Ortiz and E. P. Popov, "Accuracy and stability of integration algorithms for elastoplastic constitutive
  relations", _Int. J. Numer. Meth. Eng._ 21 (1985).
- M. Ortiz and J. C. Simo, "An analysis of a new class of integration algorithms for elastoplastic
  constitutive relations", _Int. J. Numer. Meth. Eng._ 23 (1986).
- A. Pérez-Foguet, A. Rodríguez-Ferran and A. Huerta, "Numerical differentiation for local and global
  tangent operators in computational plasticity", _Comput. Methods Appl. Mech. Eng._ 189 (2000).
- A. Pérez-Foguet, A. Rodríguez-Ferran and A. Huerta, "Consistent tangent matrices for substepping
  schemes", _Comput. Methods Appl. Mech. Eng._ 190 (2001) (not checked).
- D. Sheng, S. W. Sloan and H. S. Yu, "Aspects of finite element implementation of critical state models",
  _Comput. Mech._ 26 (2000) (not checked).
- J. C. Simo and S. Govindjee, "Non-linear B-stability and symmetry preserving return mapping algorithms for
  plasticity and viscoplasticity", _Int. J. Numer. Meth. Eng._ 31 (1991).
- J. C. Simo and T. J. R. Hughes, _Computational Inelasticity_, Springer (1998).
- J. C. Simo and R. L. Taylor, "Consistent tangent operators for rate-independent elastoplasticity",
  _Comput. Methods Appl. Mech. Eng._ 48 (1985).
- J. C. Simo and R. L. Taylor, "A return mapping algorithm for plane stress elastoplasticity",
  _Int. J. Numer. Meth. Eng._ 22 (1986).
- S. W. Sloan, "Substepping schemes for the numerical integration of elastoplastic stress–strain relations",
  _Int. J. Numer. Meth. Eng._ 24 (1987).
- S. W. Sloan, A. J. Abbo and D. Sheng, "Refined explicit integration of elastoplastic models with automatic
  error control", _Eng. Comput._ 18(1/2) (2001).
- Z. Wei, D. Perić and D. R. J. Owen, "Consistent linearization for the exact stress update of
  Prandtl–Reuss non-hardening elastoplastic models", _Int. J. Numer. Meth. Eng._ 39 (1996) (not checked).
