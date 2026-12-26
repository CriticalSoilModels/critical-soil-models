# TODO

## Invariants library — DONE ✓

The invariants library (`src/invariants/`) is stable and fully tested:
- All functions follow `calc_` prefix; derivatives use `d"num"_by_d"denom"` (e.g. `dJ2_by_dsig`)
- All argument and local variable names are lowercase snake_case
- `lode_angle` used everywhere (not `theta`)
- Full-form reference implementations in `test/mod_stress_invar_refs.f90` and `test/mod_strain_invar_refs.f90`
- All utilities in `src/utils/voigt_utils.f90` are pure functions with no dead arguments
- Tests use fixed stress states (no `random_number`)

## Repo-wide modernisation — partially done

Completed across the whole repo:
- All `double precision` replaced with `real(dp)` (`use stdlib_kinds, only: dp`)
- Dilation variable renamed from `Dp`/`D_p` → `dilation`/`dil_u` (avoids `dp` kind collision)
- `state_params_deriv`: `Get_dD_to_dI` → `calc_ddil_by_dI`, `Get_dD_to_dEpsP` → `calc_ddil_by_deps_p`

Still needed in `src/models/mohr_coulomb_sr/` (outside invariants scope):
- `yield_function.f90`: local vars `dpdsig`, `dqdSig`, `dJ3dsig`, `dlode_angle_dSig` → `_by_dsig` convention
- `plastic_potential.f90`: same
- General camelCase variable names in legacy MCSS and MCSR files

---

## New architecture — pseudocode written, not yet compiled

The following files describe the target architecture but are marked `PSEUDOCODE — does not compile`:

- `src/core/csm_model.f90` — abstract base type `csm_model_t`
- `src/integrators/euler_substep.f90` — modified Euler substepping integrator
- `src/conventions/voigt_conventions.f90` — Voigt reordering and inflate/deflate
- `src/models/mohr_coulomb_ss/mcss_model.f90` — MCSS concrete model
- `src/models/mohr_coulomb_ss/umat_mcss.f90` — MCSS UMAT wrapper

Suggested order to make them compile:

### Step 1 — `csm_model.f90` (abstract base)
No dependencies on other new-arch files. Start here; it gates everything else.

### Step 2 — `voigt_conventions.f90`
Standalone utility module. Needed by all UMAT wrappers. Can be done in parallel with Step 1.

### Step 3 — `euler_substep.f90` (integrator)
Depends only on `csm_model_t`. Can compile against the abstract type once Step 1 is done.
Has no concrete model calls — purely polymorphic dispatch through deferred procedures.

### Step 4 — Linear elastic model (validate the scaffold)
Simplest possible concrete model: no state, no yield surface.
Write `linear_elastic_model.f90` (extends `csm_model_t`) and a UMAT wrapper.
This validates the full stack (base type → integrator → UMAT) with the least complexity.
A passing single-element driver test here proves the architecture works end-to-end.

### Step 5 — MCSS model
Once the scaffold is proven with linear elastic:
- Implement `mcss_model.f90` properly (the pseudocode is a detailed spec)
- Implement `mcss_functions.f90` (yield fn, flow rule, softening)
- Unit-test the constitutive functions in isolation
- Wire up `umat_mcss.f90`

---

## Hardening modulus — verified ✓

`mcss_hardening_modulus` is checked against a second-order forward finite difference of F along
the plastic multiplier (`test/fd_checks.f90`, `test/test_mcss_derivatives_suite.f90`): virgin,
proportional, non-proportional and cohesionless (c = 0) states all pass. Derivation in
`notes/theory_manual.typ`. Still to add: an outer-region (|θ| ≥ θ_T) case for H, and the
single-element driver check of softening behaviour.

---

## Voigt shear ordering — review needed

`calc_J3_inv` and `calc_voigt_square` hardcode the `[11,22,33,12,13,23]` shear pairing
in their arithmetic. Everything else (J2, p, q, elastic stiffness) is already agnostic.
Review and find a better approach to make J3 and the lode angle independent of shear
slot ordering.

---

## Abbo & Sloan transition angle θ_T — derive A/B constants from it

`lode_t` (θ_T) can already be overridden via `PROPS(13)` (`mcss_as_params_from_props` in
`src/models/mohr_coulomb_ss/mcss_model.f90`), but the corner-rounding constants A1, A2, B1, B2
are read independently from `PROPS(14:17)` and default to the θ_T = 29.5° values in
`mcss_types.f90`. Changing θ_T alone therefore gives a K(θ) that is no longer C¹-continuous at
the transition (value and slope mismatch between inner and outer regions).

Add a pure function that computes the constants from θ_T and use it whenever θ_T is supplied
(drop the separate A/B props, or keep them only as an expert override):

    A1 = cos θT (3 + tan θT tan 3θT) / 3
    A2 = cos θT (tan 3θT − 3 tan θT) / (3√3)
    B1 = sin θT / (3 cos 3θT)
    B2 = cos θT / (3√3 cos 3θT)

(Checked against the legacy θ_T = 25° constants, `legacy/mohr_coulomb_ss/mcss_functions.f90:489-492`.)
Test: K and ∂K/∂θ continuous at |θ| = θ_T for several θ_T, and the defaults reproduce
`DEFAULT_A1..B2`. Also note: θ_T → 30° is singular (cos 3θT → 0); guard or cap it.

---

## Bingham — deferred items

The model is ported as a direct update (`src/models/bingham/`, `bingham_update`); see
`notes/theory_manual.typ`, Bingham chapter.
- **UMAT wrapper (later).** Deliberately not written yet: the UMAT obscures the model, and Bingham is
  usable directly. When added it needs the 2D (`ntens = 4`) inflate/deflate, a `DDSDDE` choice for the
  fluid regime, and `BINGHAM` in the `UMAT` dispatch; restore the 2D cases of the old cleanup tests.
- **Regime switch on the trial stress.** The switch tests the start-of-increment stress (as in the legacy
  code), so an elastic step that crosses tau_y is not corrected until the next increment.
- **tau_y in the fluid regime.** The fluid regime is Newtonian; a true Bingham fluid has
  tau = tau_y + mu*gammadot. Needs a reference.

---

## Longer term

- Complete NorSand and MCSR: see "Missing or open" in their chapters of notes/theory_manual.typ
- Set up CI/CD (GitHub Actions with `fpm test`)
- Extract invariants library to its own fpm dependency once signatures are stable
