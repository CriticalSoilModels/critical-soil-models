# critical-soil-models

[![Docs](https://github.com/CriticalSoilModels/critical-soil-models/actions/workflows/docs.yml/badge.svg)](https://criticalsoilmodels.github.io/critical-soil-models/)
[![GFortran](https://github.com/CriticalSoilModels/critical-soil-models/actions/workflows/ci-gcc.yml/badge.svg)](https://github.com/CriticalSoilModels/critical-soil-models/actions/workflows/ci-gcc.yml)
[![Intel ifx](https://github.com/CriticalSoilModels/critical-soil-models/actions/workflows/ci-ifx.yml/badge.svg)](https://github.com/CriticalSoilModels/critical-soil-models/actions/workflows/ci-ifx.yml)
[![Intel ifx (Windows)](https://github.com/CriticalSoilModels/critical-soil-models/actions/workflows/ci-ifx-windows.yml/badge.svg)](https://github.com/CriticalSoilModels/critical-soil-models/actions/workflows/ci-ifx-windows.yml)

A Modern Fortran library of geotechnical constitutive models, implemented as UMAT subroutines compatible with FEA solvers like Abaqus and decoupled from any PDE solver for independent testing and validation.

Geotechnical engineers spend too much time reimplementing and debugging constitutive relations that already exist. This library aims to collect, abstract, and accelerate constitutive model development by providing a framework that is independent of any one PDE solver. Decoupling the constitutive model from the solver makes it easier to isolate bugs, cross-validate implementations, and share models across projects.

---

## Implemented Models

### Linear Elastic
- Standard isotropic linear elasticity
- Fully integrated into the `csm_model_t` architecture
- Unit tested and validated through the generic Euler substepping integrator

### Bingham Viscoplastic
- Ported from Anura3D
- A direct stress update, outside the generic integrators; unit tested, no UMAT wrapper yet

### Mohr-Coulomb Strain Softening (MCSS)
- Associative or non-associative MC model with exponential softening of cohesion and friction angle from peak to residual
- Derivatives checked by finite differences; Euler, cutting-plane and implicit integrators
- C interface for use from other languages (`src/capi/`)

### Mohr-Coulomb with Strain Rate (MCSR)
- MC model with rate-dependent elastic moduli and yield parameters via an inertial coefficient
- Based on [Zambrano-Cruzatty et al. (2024)](https://doi.org/10.1680/jgeot.21.00192)
- Tested, but **not complete**: the viscous terms of the original code are missing
- Call `model%update_rate` before each `integrate_stress` (the UMAT does)

### NorSand
- Critical state model; hardening law from [Jefferies & Shuttle (2005)](https://doi.org/10.1061/40771(169)9)
- Tested, but **not complete**: no internal cap or strain-rate effects, and not compared with test data

What is missing in each model is listed in `notes/theory_manual.typ`.

---

## Usage

Everything user-facing comes from one module. Import what you use with an `only` list, so it stays
clear where each name comes from (Fortran has no namespaces):

```fortran
use critical_soil_models, only: wp, mcss_model_t, mcss_model, &
                                integrator_params_t, integrate_stress, INTEGRATION_EULER

type(mcss_model_t) :: model
real(wp) :: sig(6), deps(6)
real(wp), allocatable :: state(:)   ! state variables, kept by you like the stress

model = mcss_model(G=10000.0_wp, nu=0.3_wp, c_peak=10.0_wp, c_res=2.0_wp, &
                   phi_peak=30.0_wp, phi_res=20.0_wp, psi_peak=10.0_wp, psi_res=0.0_wp, &
                   factor=100.0_wp)                        ! parameters checked
allocate(state(model%n_state()))
call model%initial_state(state)                             ! virgin: peak strength
call integrate_stress(model, sig, state, deps, INTEGRATION_EULER, integrator_params_t(ftol=1.0e-8_wp))
```

It exports the working precision `wp`, the base type `csm_model_t`, the stress integrators
(`integrate_stress` with `INTEGRATION_EULER` or `INTEGRATION_CUTTING_PLANE`, and `integrator_params_t`),
the continuum tangent (`model%elastoplastic_tangent`, `continuum_tangent`), and for each model:

- a one-step constructor from labelled inputs (`mcss_model(...)`, `linear_elastic_model(G=, nu=)`);
- the same in pure form on plain data, for the functional / GPU path (`mcss_params(...)`,
  `mcss_initial_state(params)`, `mcss_check_params(params)`);
- PROPS / STATEV helpers for UMAT-style input: `mcss_set_params(...)` builds `PROPS` from labelled
  inputs, `mcss_initial_statev(...)` builds `STATEV`, `mcss_from_props` reads `PROPS`, and
  `STATEV` is passed as the state (pure forms: `mcss_params_from_props`,
  `mcss_state_from_statev`, `mcss_statev_from_state`);
- labels: `model%state_names()` names each state variable, and
  `mcss_props_names()` names each PROPS entry.

MCSS PROPS has 18 entries: `G, nu, c_peak, c_res, phi_peak, phi_res, psi_peak, psi_res` (angles in
degrees), `factor, yield_tol, max_substeps, dt_min`, then the optional Abbo–Sloan constants
`lode_t, A1, A2, B1, B2, smooth_coeff`. The integrator is chosen by the CMNAME suffix
(`_INTEG_CUTTING_PLANE`), not by PROPS. A complete simple-shear example is in `example/demo.f90`:

```bash
fpm run --example demo
```

Solvers using the Abaqus-style interface link the external `UMAT` subroutine (`src/umat.f90`) instead.

All models and the UMAT use **Abaqus Voigt order** `[11, 22, 33, 12, 13, 23]` with engineering shear
strains. If your solver uses another order, convert before and after the call:

```fortran
use critical_soil_models, only: to_internal, from_internal, ANURA3D_ORDER
sig    = to_internal(sig_anura3d, ANURA3D_ORDER)     ! solver order -> Abaqus order
sig_anura3d = from_internal(sig, ANURA3D_ORDER)      ! Abaqus order -> solver order
```
Stress/strain invariants and Voigt helpers live in the companion library `csm-tensors`.

---

## Setup

[pixi](https://pixi.sh) is a cross-platform package manager that installs all required compilers and tools automatically. No manual compiler installation needed.

**Install pixi** (one-time, then restart your terminal):

| Platform | Command |
|----------|---------|
| Linux / macOS | `curl -fsSL https://pixi.sh/install.sh \| bash` |
| Windows (PowerShell) | `iwr -useb https://pixi.sh/install.ps1 \| iex` |

**Install project dependencies:**

```bash
git clone https://github.com/CriticalSoilModels/critical-soil-models.git
cd critical-soil-models
pixi install
```

This installs the compilers, [fpm](https://fpm.fortran-lang.org/) (build tool), fortls (language server), and ford (documentation generator). Compiler availability by platform:

| Compiler | Linux | macOS | Windows |
|----------|-------|-------|---------|
| Intel ifx | ✓ | — | ✓ |
| LLVM flang | ✓ | — | — |
| lfortran | ✓ | ✓ | ✓ |
| gfortran | ✓ | ✓ | ✓ |

> **Note:** the test suite is run locally with gfortran 15 and a development build of LFortran. LFortran
> releases up to 0.71.0 cannot build it; use gfortran until a newer one is out.
> gfortran 13 or newer is needed: gfortran 12 crashes while compiling the tests.

---

## Building and Testing

Activate the environment first, then use `fpm` directly:

```bash
pixi shell       # enter the environment (compilers are now on your PATH)
fpm @ifx_test    # run the test suite
exit             # leave when done
```

Or prefix individual commands with `pixi run` without entering the shell:

```bash
pixi run fpm @ifx_test
```

On Linux, `pixi run test` runs the tests with LFortran, if a development build is in `~/opt/lfortran/current` or
`LFORTRAN_HOME`, and `pixi run test-gfortran` with gfortran.

### Choosing a compiler

| Platform | Use |
|----------|-----|
| Linux | `fpm @ifx_test` |
| Windows | `fpm @ifx_test` |
| macOS | `fpm test --compiler gfortran` |

### Common commands

```bash
# Run the full test suite
fpm @ifx_test

# Run with debug flags (bounds checking, tracebacks)
fpm @ifx_debug

# Run a specific test suite
fpm @ifx_test -- test_norsand

# Run a specific test by name
fpm @ifx_test -- test_norsand "shear modulus follows the pressure"

# Build without running tests
fpm @ifx

# Run examples (output written to example/outputs/)
fpm @ifx_example

# Generate documentation
ford fpm.toml

# Clean build artifacts (keeps downloaded dependencies)
fpm clean
```

### All fpm.rsp profiles

| Tag | Action | Compiler flags |
|-----|--------|----------------|
| `@ifx` | build | default |
| `@ifx_test` | test | default |
| `@ifx_debug` | test | `-g -traceback -check all -fpe0 -warn all` |
| `@ifx_release` | build | `-O3 -xHost` |
| `@ifx_release_test` | test | `-O3 -xHost` |
| `@flang` | build | default |
| `@flang_test` | test | default |
| `@flang_debug` | test | `-g -fdebug-info-for-profiling -fcheck=bounds` |
| `@flang_release` | build | `-O3 -march=native -funroll-loops` |
| `@flang_release_test` | test | `-O3 -march=native -funroll-loops` |
| `@lfortran` | build | LFortran flags¹ |
| `@lfortran_test` | test | LFortran flags¹ |
| `@lfortran_debug` | test | `-g` + LFortran flags¹ |
| `@lfortran_release` | build | `-O3` + LFortran flags¹ |
| `@lfortran_release_test` | test | `-O3` + LFortran flags¹ |

¹ `--realloc-lhs-arrays --legacy-array-sections --strict-array-bounds-checking`. `@lfortran_debug` also needs
`llvm-dwarfdump` (part of LLVM) on the path.

---

## License

Distributed under the [GNU General Public License v3.0](LICENSE).

## Citations

If you use this library in research or a published manuscript, please cite it and the paper the model implementation was taken from. See `CITATION.cff` for citation details.
