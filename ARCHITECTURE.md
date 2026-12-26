# Architecture Design Notes

## Goals

- Decouple constitutive models from integration algorithms
- Enable unit testing of yield functions, flow rules, and hardening laws independently
- Share generic integrators (Euler substepping, cutting-plane return) across all models
- Set a single internal Voigt convention; translate at the solver boundary only

---

## Model Development Workflow

New constitutive models follow a five-step process that prioritises getting the physics
right before optimising for performance.

**Step 1 — Define POD structs**

Write `*_params_t` and `*_state_t` as plain-old-data types: no allocatables, no
procedure pointers, no OOP machinery. These are the primitive building blocks that
both the OOP interface and the GPU layer will share.

**Step 2 — Write the OOP interface with math inside**

Implement the deferred procedures of `csm_model_t` (`yield_fn`, `flow_rule`,
`plastic_potential`, `update_hardening`, `elastic_stiffness`, `hardening_modulus`, `n_state`,
`initial_state`, `state_names`) directly on the concrete model type. Put the
full constitutive math here. This keeps the physics readable and co-located with the
type definition during the development phase.

**Step 3 — Test and iterate**

Use the OOP interface and the generic `euler_substep` integrator against single-element
drivers. All unit tests operate at this level. Iterate on the physics until the model
behaviour is correct.

**Step 4 — Extract math into pure procedures**

Once the model is validated, move the constitutive math out of the OOP methods and into
module-level `pure` functions in `*_functions.f90`. These are annotated `!$acc routine seq`
(or equivalent) so they are GPU-callable. The functions take `params` and `state` as
explicit arguments — no `class()`, no dynamic dispatch.

**Step 5 — Make OOP methods thin wrappers**

Update each deferred procedure to delegate to the corresponding pure function:

```fortran
function mcss_yield_fn_method(self, sig, state) result(F)
   class(mcss_model_t), intent(in) :: self
   real(dp),            intent(in) :: sig(6), state(:)
   real(dp) :: F
   F = mcss_yield_fn(self%params, mcss_state_from_statev(state), sig)  ! one line
end function
```

The OOP interface is behaviourally identical — all existing tests still pass. The pure
functions are now independently callable from GPU kernels without any polymorphism.

This workflow means the math is always visible during implementation (Step 2–3) and the
refactor to GPU-callable form (Steps 4–5) is mechanical, not a redesign.

---

## Layered Structure

```
┌─────────────────────────────────────────────┐
│  UMAT wrapper (thin)                        │  ← solver-facing (Abaqus, Anura3D, etc.)
│  - unpack PROPS/STATEV                      │
│  - translate Voigt convention               │
│  - call integrator                          │
│  - pack STATEV, fill DDSDDE                 │
├─────────────────────────────────────────────┤
│  OOP integrators (CPU / research path)      │  ← src/integrators/
│  - euler_substep (class(csm_model_t))       │
│  - cutting_plane                            │
│  (know nothing about any specific model)    │
├─────────────────────────────────────────────┤
│  Abstract model type  (csm_model_t)         │  ← src/core/
│  - deferred: yield_fn, flow_rule,           │
│    plastic_potential, update_hardening,     │
│    elastic_stiffness, n_state, initial_state│
├─────────────────────────────────────────────┤
│  Concrete OOP models  (*_model.f90)         │  ← src/models/*/
│  - extend csm_model_t                       │
│  - hold params_t; state is an argument      │
│  - deferred procedures are thin wrappers    │
│    around the pure function layer below     │
├─────────────────────────────────────────────┤
│  Pure function layer  (*_functions.f90)     │  ← src/models/*/
│  - no class(), no dynamic dispatch          │
│  - !$acc routine seq — GPU callable         │
│  - take (params_t, state_t, sig) explicitly │
│  - model-specific flat integrators live     │
│    here too (HPC / GPU path)                │
├─────────────────────────────────────────────┤
│  POD structs  (*_params_t, *_state_t)       │  ← src/models/*/
│  - no allocatables, no procedures           │
│  - shared by OOP and pure function layers   │
│  - SoA building blocks for MPM consumers   │
├─────────────────────────────────────────────┤
│  Shared infrastructure                      │  ← csm-tensors (fpm dependency)
│  - stress/strain invariants                 │
│  - Voigt convention translation             │
└─────────────────────────────────────────────┘
```

**Two calling paths from the same library:**

- **Research / prototyping:** OOP integrator → abstract type → concrete model → pure functions
- **HPC / GPU:** flat integrator → pure functions directly (no polymorphism)

---

## Layer 1: Internal Convention

**Canonical internal Voigt order:** `[11, 22, 33, 12, 13, 23]`

This is the standard mechanics order and matches the incremental driver. All models and
integrators use this convention internally. Translation to/from solver conventions happens
only at the UMAT boundary.

```fortran
! csm-tensors: src/voigt/voigt_conventions.f90
module mod_voigt_conventions

  integer, parameter :: ANURA3D_ORDER(6) = [1, 2, 3, 4, 6, 5]
  ! add others as needed: ABAQUS_ORDER, etc.

  function to_internal(v, from_order) result(v_out)
  function from_internal(v, to_order) result(v_out)

end module
```

---

## Layer 2: Abstract Model Type

The model type carries **parameters** only (fixed, set from PROPS). **Stress and state are always
passed separately**, and belong to the caller: STRESS and STATEV in a UMAT, one column per particle in
an MPM code. `state` is a flat array of `model%n_state()` numbers whose layout only the model knows;
a virgin point starts from `model%initial_state(state)`. One model object can therefore serve every
point made of that material, and several threads at once.

```fortran
! src/model_base/csm_model.f90
type, abstract :: csm_model_t
  ! No stress. No flat PROPS/STATEV arrays.
  ! Concrete types define their own named param fields.
contains
  procedure(yield_iface),     deferred :: yield_fn
    ! F = model%yield_fn(sig, state)

  procedure(flow_iface),      deferred :: flow_rule
    ! dF_by_dsig = model%flow_rule(sig, state)      [yield surface gradient]

  procedure(potential_iface), deferred :: plastic_potential
    ! dG_by_dsig = model%plastic_potential(sig, state)  [flow direction, non-associated]

  procedure(harden_iface),    deferred :: update_hardening
    ! call model%update_hardening(state, deps_p)    [updates state]

  procedure(stiff_iface),     deferred :: elastic_stiffness
    ! stiff_e = model%elastic_stiffness(state)    [6x6, depends only on current state]

end type
```

### Concrete model example (MCSS)

```fortran
type, extends(csm_model_t) :: mcss_model_t
  ! --- parameters (set once from PROPS) ---
  real(dp) :: G, nu
  real(dp) :: c_peak, c_res
  real(dp) :: phi_peak, phi_res
  real(dp) :: psi_peak, psi_res, shape_factor
contains
  procedure :: yield_fn          => mcss_yield_fn
  procedure :: flow_rule         => mcss_flow_rule
  procedure :: plastic_potential => mcss_plastic_potential
  procedure :: update_hardening  => mcss_update_hardening
  procedure :: elastic_stiffness => mcss_elastic_stiffness
end type
```

---

## Layer 3: Generic Integrators

Integrators live in `src/integrators/` and call only the deferred procedures — no
model-specific code.

```fortran
! src/integrators/euler_substep.f90
subroutine euler_substep(model, sig, state, deps, ftol, stol)
  class(csm_model_t), intent(in) :: model
  real(dp), intent(inout) :: sig(6), state(:)
  real(dp), intent(in)    :: deps(6)
  real(dp), intent(in)    :: ftol, stol

  ! 1. elastic predictor
  stiff_e = model%elastic_stiffness(state)
  sig_tr  = sig + matmul(stiff_e, deps)

  ! 2. check yield
  F = model%yield_fn(sig_tr, state)
  if (F < ftol) then
    sig = sig_tr; return   ! elastic step
  end if

  ! 3. find elastic/plastic split (alpha_ep)
  ! ... pegasus / Newton on model%yield_fn ...

  ! 4. substep loop
  do while (t_sub < 1.0)
    dG_by_dsig = model%plastic_potential(sig, state)
    dF_by_dsig = model%flow_rule(sig, state)
    ! ... compute dsig_1, dsig_2, err_rel ...
    call model%update_hardening(state, deps_p)
    ! ... accept/reject step, adjust dt_sub ...
  end do

end subroutine
```

---

## Layer 4: UMAT Wrapper (thin)

The UMAT is the only layer that sees the solver arrays and conventions. PROPS indexing and
the STATEV layout are written once, in the pure conversions of `*_functions.f90`
(`mcss_params_from_props`, `mcss_iparams_from_props`, `mcss_state_from_statev`,
`mcss_statev_from_state`). STATEV is the `state` argument itself. Everything below this
layer uses named fields and internal conventions. Sketch of `umat_mcss`:

```fortran
subroutine umat_mcss(STRESS, STATEV, DDSDDE, ..., PROPS, ...)

  ! 1. Unpack (layout: mcss_functions.f90, "PROPS / STATEV")
  model = mcss_from_props(PROPS)       ! params + integrator settings

  ! 2. Inflate to 6 components (Abaqus order is the internal order: no reordering)
  sig6 = inflate(STRESS(1:NTENS), ptype)

  ! 3. Integrate; the integrator comes from the CMNAME suffix
  call integrate_stress(model, sig6, STATEV(1:MCSS_NSTATEV), dstran6, method=integrator_name(CMNAME), iparams=iparams)

  ! 4. Deflate
  STRESS(1:NTENS) = deflate(sig6, ptype)

  ! 5. Tangent stiffness (elastic for now; elastoplastic_tangent exists, see the theory manual)
  DDSDDE(1:NTENS, 1:NTENS) = deflate_stiffness(model%elastic_stiffness(STATEV(1:MCSS_NSTATEV)), ptype)

end subroutine
```

---

## State rollback in the integrator

The modified Euler substep needs to temporarily advance state for the second estimate
then roll back. The two paths handle this differently:

**OOP integrator (CPU path):** copies the state array, `real(dp) :: saved(size(state))`. It never
interprets the contents: the index layout lives only inside each model's implementation. (Until
2026-12-26 the model held its state, and `snapshot` / `restore` procedures did this.)

```fortran
saved = state
call model%update_hardening(state, deps_p1)
call euler_step(model, sig1, state, ...)
state = saved
```

**Flat integrator (GPU path):** because `*_state_t` is a POD type with no allocatables,
saving and undoing the state is a plain Fortran struct assignment — fixed-size, stack-allocated,
no subroutine call needed. This is GPU-safe and avoids any heap allocation inside a kernel.

```fortran
pure subroutine mcss_euler_substep(params, state, sig, deps, ftol, stol)
   type(mcss_state_t) :: saved_state   ! stack copy — compiler knows the size

   saved_state = state                 ! save
   call mcss_update_hardening(params, state, deps_p1)
   ! ... compute error ...
   if (err > stol) state = saved_state ! undo
end subroutine
```

This is the payoff of requiring POD structs: undoing a step on GPU costs nothing
beyond a stack frame copy, with no abstraction overhead.

## Params vs state split

Both params and state are POD types (no allocatables, no procedure pointers).

- **Params** (`*_params_t`, fixed after construction from PROPS): named fields such as
  `G`, `phi_peak`. No wrapping overhead — params are read in every procedure and the
  extra indirection adds noise for no benefit. The OOP model holds `model%params`.

- **State** (`*_state_t`, evolves during integration): separate named type in the
  pure layer (`state%c`, `state%eps_p`), and a flat array in the class layer. The model converts between
  the two (`mcss_state_from_statev`, `mcss_statev_from_state`), so the integrator never needs to know
  what fields exist. For the pure function layer, state is passed explicitly and returned by
  `intent(inout)` — the caller (MPM loop) owns the storage.

Both types are the SoA building blocks for MPM consumers: `real(dp) :: G(n_points)` in
the MPM code is just the SoA version of `params%G`.

**Hard rule:** `*_params_t` and `*_state_t` must never contain allocatable members,
pointers, or type-bound procedures. This is not a style preference — it is what makes
struct assignment a safe, fixed-size stack copy inside GPU kernels (undoing a trial step in
the flat integrator), and what allows MPM consumers to build SoA layouts from scalar
fields.

## Deferred procedure rules (Fortran)

- All arguments except `self` must match the interface exactly (type, kind, rank, intent).
- The `self` argument **can** be the concrete type (`class(mcss_model_t)`) even though
  the interface declares `class(csm_model_t)`. This is passed-object covariance.
- This means concrete implementations access named fields directly with no `SELECT TYPE`.

## Directory structure

```
src/
├── critical-soil-models.f90       ← top-level re-export
│
├── core/                          ← framework only: abstract base type
│   └── csm_model.f90
│
├── capi/                          ← bind(C) layer for external tools (csm.jl); wraps the
│   └── csm_capi_mcss.f90             pure functions, plus integrate_stress
│
├── integrators/                   ← generic integrators, no model-specific code
│   ├── euler_substep.f90
│   └── cutting_plane.f90          ← future
│
├── models/                        ← all concrete model implementations
│   ├── linear_elastic/
│   │   ├── linear_elastic_model.f90
│   │   └── umat_linear_elastic.f90
│   ├── bingham/
│   │   ├── bingham_model.f90
│   │   └── umat_bingham.f90
│   ├── mohr_coulomb_ss/
│   │   ├── mcss_model.f90
│   │   ├── mcss_functions.f90
│   │   └── umat_mcss.f90
│   ├── mohr_coulomb_sr/
│   │   ├── mcsr_types.f90
│   │   ├── mcsr_model.f90
│   │   ├── mcsr_functions.f90
│   │   └── umat_mcsr.f90
│   └── norsand/
│       ├── norsand_types.f90
│       ├── norsand_functions.f90
│       ├── norsand_model.f90
│       └── umat_norsand.f90
│
└── utils/                         ← audit needed; keep for now
    ├── correlations.f90           ← empirical correlations (K0); own package if it grows
    ├── array_helper.f90
    └── boolean_helper_funcs.f90
```

Each model directory contains exactly three files:
- `*_model.f90` — defines `*_params_t` and `*_state_t` POD structs; extends
  `csm_model_t`; deferred procedures are thin wrappers that delegate to `*_functions.f90`
- `*_functions.f90` — pure constitutive math (`!$acc routine seq`); takes params and
  state as explicit arguments; no `class()`; GPU-callable; independently unit-testable.
  Also the pure PROPS/STATEV conversions (the only place their index layout appears) and
  the pure one-step initialisation (`mcss_params`, `mcss_initial_state`, `mcss_check_params`).
  Every user-facing helper has this pure form and a class-layer wrapper in `*_model.f90`.
- `umat_*.f90` — thin wrapper over the solver arrays and conventions; calls the class-layer
  PROPS/STATEV wrappers

---

## Invariants library

Stress and strain invariants (p, q, Lode angle, their derivatives), the Voigt helpers and
conventions, the elastic conversions, and the `wp` kind (`mod_csm_kinds`) live in the separate
library `csm-tensors` (`../csm-tensors`), an fpm dependency. They moved there on 2026-09-30 with
their tests and unchanged module names, so `use` statements here did not change.
`element-driver` and `fumat` use the same library, so each quantity is defined once.

Every deferred procedure of `csm_model_t` is `pure`, and so are `integrate_stress` and all the integrators: a new model or
integrator must be `pure` too, so that solvers can call `integrate_stress` inside `do concurrent`. No logging there: return
the information instead.

The implicit (backward Euler) integrator is on the branch `implicit-return`, because its solver (`fortnum`) is not pure.

Do not add soil-model-specific logic to `csm-tensors`. It stays pure tensor/mechanics math;
yield functions and anything model-specific stay here.

## Type hierarchy (small strain vs finite strain)

The base type is named `csm_model_t` — neutral, not `csm_small_strain_t`. When finite
strain models are needed, the hierarchy expands by addition:

```
csm_model_t                  ← current base; interface is implicitly small-strain
                               (takes stress, not F)
└── csm_finite_strain_t      ← future; adds deferred procedures that take F, DROT etc.
```

Existing small-strain models extend `csm_model_t` directly and are untouched when
`csm_finite_strain_t` is added. Deferring this until a finite-strain model is actually
being implemented is the right call — it is a pure addition with no refactoring of
existing code.

## Public API — two levels

`src/critical-soil-models.f90` exports two levels of interface:

**Level 1 — Model types directly (primary API)**
Users construct a model, keep the stress and state arrays, and call integrators themselves. No UMAT involved.
Suitable for test drivers, calibration tools, and custom solvers.

```fortran
use critical_soil_models, only: mcss_model_t, mcss_model, integrator_params_t, &
                                 integrate_stress, INTEGRATION_EULER

type(mcss_model_t) :: model
model = mcss_model(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
                   phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, psi_res=0.0_wp, &
                   factor=100.0_wp)
allocate(state(model%n_state()))
call model%initial_state(state)      ! virgin point: peak strength
call integrate_stress(model, sig, state, deps, INTEGRATION_EULER, integrator_params_t(ftol=1.0e-8_wp))
```

From solver arrays instead: `model = mcss_from_props(props)`, and pass `statev` as the state
(`mcss_set_params` and `mcss_initial_statev` build `props` and `statev` from labelled inputs).
Pure equivalents for the functional / GPU path: `mcss_params`, `mcss_initial_state`,
`mcss_params_from_props`, `mcss_state_from_statev`.

**Level 2 — UMAT wrappers (solver integration)**
Thin adapters for Abaqus, Anura3D, etc. Call the same model types internally.

```fortran
use critical_soil_models, only: umat_mc_strain_softening
```

`csm_model_t` and the integrators are also exported so users can write generic
code that works across models (e.g. a single-element driver that accepts any
`class(csm_model_t)`).

## Open Design Questions

- [ ] Which model to prototype first — linear elastic (validates scaffolding)
      or MCSS (real-world complexity)?
- [ ] Integrator tolerance parameters: pass as arguments (current) or store inside
      the model type alongside yield_tol / max_iters?
- [ ] Tangent stiffness (DDSDDE): the UMATs still return the elastic stiffness. The continuum
      tangent exists (`csm_model_t%elastoplastic_tangent`, `continuum_tangent`; theory manual,
      "Continuum elastoplastic tangent"); switching the UMAT needs `UNSYMM` for non-associated flow.
