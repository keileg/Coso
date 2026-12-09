# The Coso setup of `runscript_4_standalone.py`

Line numbers refer to the version of `runscript_4_standalone.py` committed together with
this file. References of the form `porepy/...:N` are to PorePy at the named state
`coso-dt` (commit `f24eb4a2f`, worktree `/workdir/porepy-coso-dt/src/porepy`).

The file holds the whole setup of runscript_4 at grid multiplier 4, without the
solver-experiment harness. It reproduces the harness run `lith_conversion/rs4_m4`
attempt by attempt over the two years:

- Initialization: 17 time steps, 43 Newton iterations.
- Main run: 363 attempts, of which 358 converged and 5 failed, 1532 Newton iterations.
- Every attempt took the same number of iterations, and every step the same dt.
- The initialized state is bit-identical.

The code state is PorePy `coso-dt` with pp_solvers `053dfef`. The well schedule, the
variable cap and the time-step rule are not on PorePy's `develop`. Run it
single-threaded (module docstring, [L18-L30](runscript_4_standalone.py#L18-L30)).

## Map of the file

| Part | Lines |
|---|---|
| Run settings: schedule, strain rate, mesh, time stepping, variable cap | [L71-L104](runscript_4_standalone.py#L71-L104) |
| Geometry data: fault corners, wells, padding, layers | [L106-L164](runscript_4_standalone.py#L106-L164) |
| Material constants | [L166-L202](runscript_4_standalone.py#L166-L202) |
| Model mixins | [L208-L655](runscript_4_standalone.py#L208-L655) |
| The model class (MRO order is significant) | [L658-L685](runscript_4_standalone.py#L658-L685) |
| Schedule and well schedule | [L691-L775](runscript_4_standalone.py#L691-L775) |
| Time stepper | [L778-L813](runscript_4_standalone.py#L778-L813) |
| Nonlinear and linear solver | [L819-L850](runscript_4_standalone.py#L819-L850) |
| From the initialized state to the main run | [L856-L947](runscript_4_standalone.py#L856-L947) |
| Model parameters, the two stages, `__main__` | [L953-L1049](runscript_4_standalone.py#L953-L1049) |

## 1. Boundary conditions

| Field | Outer boundary (all six sides) | Wellheads (top face of each well) | Initialization vs main run | Where |
|---|---|---|---|---|
| Pressure / Darcy flux | Dirichlet, hydrostatic pressure. It is integrated from atmospheric pressure at z = 0 with the model's density ρ(p, T) along the geotherm. | Open: Dirichlet, the scheduled wellhead pressure. Shut: Neumann, zero flux. The switches are ramped (section 2). | Same on the outer boundary. No wells in the initialization. | Type: PorePy default, Dirichlet on all boundary faces (`porepy/models/fluid_mass_balance.py:429`). Values: `hydrostatic_pressure` [L339](runscript_4_standalone.py#L339), via `HydrostaticBoundaryPressureValues` (`porepy/applications/boundary_conditions/model_boundary_conditions.py:666`). Wells: below. |
| Temperature / Fourier flux | Dirichlet, the geotherm: 20 °C at the surface, 150 K/km down to 1.1 km, then 20 K/km. | Open: Dirichlet, the scheduled wellhead temperature. Shut: Neumann, zero flux. Not ramped. | Same on the outer boundary. | `temperature_at_depth` [L319](runscript_4_standalone.py#L319), via `ThermalGradientBoundaryTemperatureValues` (`model_boundary_conditions.py:746`). |
| Enthalpy (advective) flux | Dirichlet type on all faces (PorePy default). The upwinded inflow carries the boundary temperature. | Dirichlet type also during shut-ins. This has no effect once the ramped Darcy flux is zero. | Same | `porepy/models/energy_balance.py:719` |
| Mechanics | **Initialization:** Neumann, the lithostatic total traction, zero at the surface, scaled by multipliers (0.62, 1.55, 1.0) in (x, y, z). Three anchor faces against rigid motion sit at the top edge of the west, south and east sides. **Main run:** Dirichlet on all faces, the top included. The boundary is held at the initialized displacement plus an extension in x, u_x = 1e-6/yr · (x − x_min) · t. | – | They differ, as described in the previous column. | `MechanicsBoundaryConditions` [L396-L441](runscript_4_standalone.py#L396-L441): type [L414](runscript_4_standalone.py#L414), values [L423](runscript_4_standalone.py#L423). Lithostatic traction: `model_boundary_conditions.py:551`. Anchors: `model_boundary_conditions.py:332`, `:391`. Multipliers [L968](runscript_4_standalone.py#L968), strain rate [L84](runscript_4_standalone.py#L84). |
| Fault faces of the matrix | Dirichlet (`internal_to_dirichlet`), coupled to the faults through the interfaces. | – | Same | [L420](runscript_4_standalone.py#L420) |

**Main-run boundary displacement.** The main run's Dirichlet data are
`displacement_from_depth` plus the extension ([L368](runscript_4_standalone.py#L368)).
They enter the stress only through their change from the reference state, which
`set_main_run_reference` sets at the start of the main run
([L926](runscript_4_standalone.py#L926)). The boundary therefore stays where the
initialization left it, apart from the extension.

**Initial conditions.**
- Pressure: hydrostatic.
- Temperature: the geotherm.
- Displacement: `displacement_from_depth` ([L434](runscript_4_standalone.py#L434)).

In the main run, all of these are overwritten by the initialized state, except in the
wells (section 4).

## 2. Well schedule

All three wells switch at the same times. 1 year = 365 days.

| Period [days] | Wellhead BC | Notes |
|---|---|---|
| 0 – 1.917 | Neumann, zero flux (shut) | Initial shut-in. Intervals: [L725-L729](runscript_4_standalone.py#L725-L729). |
| 1.917 – 2 | Dirichlet | Opening ramp: the wellhead pressure goes linearly from its last converged value to the scheduled value. |
| 2 – 362 | Dirichlet (production) | |
| 362 – 364.917 | Neumann (shut-in) | Over the first 2 h the wellhead flux is ramped from its last converged value to zero. |
| 364.917 – 365 | Dirichlet | Opening ramp |
| 365 – 727 | Dirichlet (production) | |
| 727 – 729.917 | Neumann (shut-in) | Flux ramp over the first 2 h |
| 729.917 – 730 | Dirichlet | Opening ramp, then the run ends. |

Scheduled values when a well is open, in `well_schedule`
([L745-L775](runscript_4_standalone.py#L745-L775)):

| Well | Pressure | Temperature |
|---|---|---|
| Injector 68-20RD | 0.3 MPa | 40 °C (313.15 K) |
| Producers 16A-20, 16B-20 | atmospheric | 475 K |

- **Schedule lengths:** production, shut-in and ramp durations are set at
  [L76-L81](runscript_4_standalone.py#L76-L81).
- **Schedule construction:** `create_schedule`
  ([L691](runscript_4_standalone.py#L691)).
- **Ramps:** `WellRamps` ([L444-L546](runscript_4_standalone.py#L444-L546)). The
  pressure ramp is at [L511](runscript_4_standalone.py#L511), the flux ramp at
  [L532](runscript_4_standalone.py#L532).
- **Switching between Dirichlet and Neumann:** PorePy's `NeumannWellBCsFirstTimeInterval`
  (`porepy/examples/geothermal_reservoir.py:310`).
- **Wellhead values:** PorePy's `WellBoundaryConditions`
  (`porepy/examples/geothermal_reservoir.py:238`).
- **Producer temperature:** the producers' wellhead temperature of 475 K is imposed at
  z = 0, where the rock is at 293 K. At every opening the Fourier flux therefore sees a
  182 K jump at the producer wellheads. This is untested as a cause of the producer
  temperature failures.

## 3. Fault geometry

| Item | Value | Where |
|---|---|---|
| Faults | Four: 0000, 0001, 0003 and 0005. Each is a rectangle fitted to a cluster of seismic events and extended (`fault_extensions.json`). The corners are the exact inputs to `pp.PlaneFracture`, so the faults are bit-identical to runscript_4's. | `FAULT_CORNERS` [L115-L136](runscript_4_standalone.py#L115-L136), `set_fractures` [L219](runscript_4_standalone.py#L219) |
| Domain | The bounding box of wells and faults, padded by 2 km horizontally and 1.5 km at the bottom. The top is at z = 0. | `set_domain` [L225](runscript_4_standalone.py#L225), padding [L159-L160](runscript_4_standalone.py#L159-L160) |
| Grid 4 sizes | 2846 matrix cells. Faults 0000, 0001, 0003 and 0005 have 46, 80, 58 and 113 cells. There are three fault intersection lines (6, 5 and 1 cells), three wells (7 cells each) and three well–fault junction points. | Mesh sizes [L87-L90](runscript_4_standalone.py#L87-L90) |
| Connectivity | One continuous path: injector → 0003 → 0001 → 0005 → both producers. Fault 0000 hangs off 0005. At grid 4 the link between 0001 and 0005 is a single intersection cell. | |

## 4. Initialization

The initialization is two stages, written out in the file; there is no harness.

**Stage 1 (`initialize`, [L984-L1012](runscript_4_standalone.py#L984-L1012)).**
- **Model:** `CosoModel` without wells (`use_wells: False`), with lithostatic Neumann
  tractions (`lithostatic_traction_boundary: True`) and no extension
  ([L999-L1002](runscript_4_standalone.py#L999-L1002)).
- **Pipeline:** PorePy's `initialization_pipeline` (`porepy/applications/initialization/initialization.py:437`).
  It time steps a simplified subclass of the model, with constant porosity and no shear
  dilation (`initialization.py:167`). Its clock is frozen at the main run's first data
  time, t0 + dt0 = 10 s.
- **Time stepping:** dt grows from 1 s to 1 year, up to 1000 years (`initialization.py:75`).
- **Stopping:** the run stops at a steady state, reached no earlier than 1 year. A steady
  state means rates below 100 Pa/yr, 1 K/yr and 1 cm/yr (`initialization.py:146-148`), and
  a residual below 1e-5 ([L1008-L1009](runscript_4_standalone.py#L1008-L1009)).
- **Increment tolerance:** 1e-5 ([L1007](runscript_4_standalone.py#L1007)).
- **Result:** the steady state becomes the initial state and the reference state, the
  reference stress included. It is saved to `<out>/initialization/steady_state.npz` and
  reused by a later run if it still fits the model.

**Stage 2 set-up (`prepare_main_run`, [L1015-L1028](runscript_4_standalone.py#L1015-L1028)).**
1. Build the model with wells and Dirichlet mechanics, and run `prepare_simulation`.
2. `copy_initialized_state` ([L896](runscript_4_standalone.py#L896)) copies every array
   of every grid of the stage-1 model into the same grid of the main model, matched by a
   grid signature ([L856-L893](runscript_4_standalone.py#L856-L893)). The arrays include
   variables, boundary values and reference values. The grid ids differ between the two
   models, but the meshes are identical.
3. `set_main_run_reference` ([L926](runscript_4_standalone.py#L926)) makes the copied
   state the reference for the variables, and the main run's own Dirichlet data the
   reference for the boundary values. The reference stress stays the one from stage 1.

**The wells.**
- **When they appear:** only at the start of the main run, t = 0.
- **Initial state:** their initial condition, hydrostatic pressure and the geotherm
  temperature, which is also their reference state.
- **Coupling:** none of their grids exist in stage 1, so nothing is copied into them.
- **Schedule:** they start shut (Neumann) and open with the ramp ending at 2 days.

## 5. Friction and contact

| Item | Value | Where |
|---|---|---|
| Friction law | Coulomb. The bound is −F·t_n, with constant F = 0.9 on all faults and no cohesion. | [L177](runscript_4_standalone.py#L177); `porepy/models/constitutive_laws.py:4134` (`CoulombFrictionBound`) |
| Tangential contact equation | Scaled projection formulation | `ScaledProjectionTangentialContactMechanicsEquation`, [L680](runscript_4_standalone.py#L680); `porepy/models/contact_mechanics.py:246` |
| Dilation | None (dilation angle 0) | [L187](runscript_4_standalone.py#L187) |
| Elastic normal opening | None (maximum opening 0). The normal stiffness is therefore inactive. | [L193-L194](runscript_4_standalone.py#L193-L194) |
| Fault permeability | Cubic law with a residual aperture of 1 mm | [L190](runscript_4_standalone.py#L190), `CubicLawPermeability` [L674](runscript_4_standalone.py#L674) |
| Line search | Contact-constraint line search (`ConstraintLineSearchNonlinearSolver`), with `ContactIndicators` | [L838-L849](runscript_4_standalone.py#L838-L849), [L675](runscript_4_standalone.py#L675) |

The stress state that friction acts on comes from the lithostatic initialization, so
per-fault slip tendency follows from the multipliers (0.62, 1.55, 1.0) and the fault
orientations.

## 6. Well geometry

- **Shape:** each well is a straight line from its wellhead at z = 0 to the deepest
  point of its surveyed trajectory ([L140-L155](runscript_4_standalone.py#L140-L155)).
- **Trimming:** each well is cut 100 m along its length below its deepest crossing of a
  fault (`set_well_network` [L240](runscript_4_standalone.py#L240),
  [L157](runscript_4_standalone.py#L157)).
- **Crossings:** each well crosses exactly one fault. The injector 68-20RD crosses 0003;
  the producers 16A-20 and 16B-20 cross 0005.
- **No well extends further:** below its crossing, each well ends in a 100 m dead-end
  stub.
- **Coupling:** PorePy's wells exchange no fluid with the matrix. Each well couples to
  the model only at its one well–fault junction, so the stub below it carries no flow.
- **Permeability:** r²/8 = 1.25e-3 m² (Hagen–Poiseuille, r = 0.1 m; `HagenPoiseuilleWellPermeability` [L567](runscript_4_standalone.py#L567)).

## Time stepping, solvers and material

**Time stepping** (`build_time_stepper` [L778](runscript_4_standalone.py#L778), settings
[L92-L100](runscript_4_standalone.py#L92-L100)):
- **Intervals:** one time interval per schedule interval.
- **First step:** dt starts at 10 s where a well BC changes; elsewhere it starts at half
  the interval.
- **Limits:** dt_max is half the interval; dt_min is 0.01 s.
- **Step control:** dt aims at 6 Newton iterations (`ScaledTargetNonlinearIterations`,
  `porepy/time_stepper/time_step_constraint.py:137`) and is multiplied by 0.2 after a
  failed attempt, with at most 10 attempts per step.

**Nonlinear solver** ([L819](runscript_4_standalone.py#L819)):
- **Convergence:** the Euclidean norm of the residual below 1e-5 and of the increment
  below 1e-8 (main run) or 1e-5 (initialization), in model units.
- **Iterations:** at most 20.
- **Variable cap:** pressure ≥ 0 and 273.16 K ≤ T ≤ 647 K, in SI units
  ([L104](runscript_4_standalone.py#L104), applied by
  `porepy/models/solution_strategy.py:399`).

**Linear solver** ([L834-L837](runscript_4_standalone.py#L834-L837)):
- **Method:** GMRES with at most 400 iterations and no restart, preconditioned by
  pp_solvers' THM preconditioner.
- **Preconditioner stages:** nested Schur complements over contact, interface and well
  fluxes, then mechanics (AMG, fixed stress), then a two-stage CPR for pressure and
  temperature.

**Material** ([L166-L202](runscript_4_standalone.py#L166-L202)):

| Rock (granodiorite) | Value |
|---|---|
| Bulk modulus | 26.9 GPa |
| Young's modulus | 74 GPa |
| Density | 2650 kg/m³ |
| Porosity | 0.01 |
| Biot coefficient | 0.5 |
| Matrix permeability | 5e-18 m², ×1000 between 1.1 km and 3 km depth (`LayeredPermeability` [L549](runscript_4_standalone.py#L549)) |
| Thermal values | PorePy's granite |

- **Fluid:** PorePy's water, with the thermal expansion refitted to 7.87e-4 1/K.
- **Units:** kg is scaled by 1e9 ([L962](runscript_4_standalone.py#L962)).

**Output:**
- Paraview files at every accepted time step in `<out>/` (PorePy's default with no
  `times_to_export`). The schedule's extra points only make the time stepping hit those
  times.
- One line per time-step attempt (time, dt, Newton iterations, outcome) in
  `<out>/steps.csv`, from `StepLog` ([L621](runscript_4_standalone.py#L621)).
- For stage 1, the same in `<out>/initialization_initialization/`.

## Class composition check

The model is a stack of mixins, so a method can be shadowed without any error. The
check below confirmed that each override takes effect and that nothing is shadowed by
mistake. It ran on 2026-12-09 against PorePy `coso-dt` and pp_solvers `053dfef`.

**How.**
1. Listed every attribute defined by more than one class in the 100-class MRO of
   `CosoModel`, and followed which definitions are reached through `super()`.
2. Checked that every method defined in the file either overrides on purpose or is
   called.
3. Repeated step 1 for the subclass the initialization pipeline swaps in.
4. Built the model on grid 4, without time stepping, and checked:
   - which grids are wells;
   - the permeability on each kind of lower-dimensional grid;
   - the order of the wells.
5. Grepped PorePy and pp_solvers for every parameter key the file sets.

**Overrides in this file, and what they shadow or chain to.**

| Method | Class in this file | Effect |
|---|---|---|
| `after_nonlinear_convergence` | `StepLog` → `WellRamps` → PorePy | Chained through `super()`; both run. |
| `after_nonlinear_failure`, `before_nonlinear_loop`, `before_nonlinear_iteration` | `StepLog` | Chained |
| `bc_values_pressure` | `WellRamps` → `WellBoundaryConditions` → `HydrostaticBoundaryPressureValues` | Chained: hydrostatic, then the wellhead value, then the ramp. |
| `bc_values_darcy_flux` | `WellRamps` → PorePy's zero flux | Chained |
| `bc_type_darcy_flux`, `bc_type_fourier_flux` | (PorePy) `NeumannWellBCsFirstTimeInterval` → PorePy's Dirichlet default | Chained |
| `bc_values_temperature` | (PorePy) `WellBoundaryConditions` → `ThermalGradientBoundaryTemperatureValues` | Chained |
| `bc_type_mechanics` | `MechanicsBoundaryConditions` | Replaces both the Neumann class's and PorePy's default, and calls the Neumann class explicitly in the initialization. As intended. |
| `bc_values_displacement` | `MechanicsBoundaryConditions` | Replaces PorePy's version on the outer boundary; falls back to it on lower-dimensional boundary grids. |
| `ic_values_displacement` | `MechanicsBoundaryConditions` | Replaces PorePy's zero initial condition |
| `hydrostatic_pressure` | `BackgroundState` | Replaces the linear ρgz version. It is used by the initial condition, the boundary values and the ramp's fallback value. |
| `temperature_at_depth` | `BackgroundState` | Replaces the linear geotherm. It is used by the initial condition and the boundary values. |
| `matrix_permeability` | `LayeredPermeability` | Replaces the constant permeability |
| `intersection_permeability` | `HagenPoiseuilleWellPermeability` → `CubicLawPermeability` | Wells get r²/8; other intersections chain to the cubic law. |
| `matrix_porosity` | `CappedPorosity` → thermo-poromechanical porosity | Chained, upper cap only |
| `set_domain`, `set_fractures`, `set_well_network`, `depth` | `CosoGeometry` | Replace PorePy's defaults. `depth` (−z) equals PorePy's z_max − z, since z_max = 0. |

**Results.**
- **No unintended shadowing.** The remaining duplicates in the MRO are PorePy's own
  compositions, each as PorePy composes it for thermo-poromechanics:
  - `GravityForce` over `ZeroGravityForce`;
  - `CubicLawPermeability` over the constant permeability;
  - the scaled projection over the plain tangential equation;
  - the density, enthalpy and aperture laws;
  - the chained solution-strategy, variable, equation, boundary and initial-condition
    hooks.
- **Initialization subclass.** It changes the winner of exactly five methods, all as
  designed:
  - `matrix_porosity`: the constant reference porosity replaces `CappedPorosity`. The cap
    never binds at a porosity of 0.01.
  - `shear_dilation_gap` becomes zero. The dilation angle is zero anyway.
  - `before_time_step`, `after_nonlinear_convergence` and `after_nonlinear_failure`
    freeze and restore the clock. They chain through `super()`, so `StepLog` and
    `WellRamps` still run.
- **Grid 4 probe.**
  - **Wells:** exactly the three wells are well grids.
  - **Permeability:** 1.25e-3 m² in the wells and 8.33e-8 m² (a²/12) on the fault
    intersection lines. The three well–fault junction points get 8.33e-4 m² from the
    cubic law, but a 0-d grid has no faces, so this value enters no equation.
  - **Well order:** `well_names` follows the order of the well network. This matters
    because `WellBoundaryConditions.bc_values_temperature` indexes `well_names` by the
    well number (`geothermal_reservoir.py:299`), while `bc_values_pressure` uses the
    well's tag.
- **Parameters.**
  - Every key the file sets is read by PorePy or pp_solvers, except four that only the
    file reads: `use_wells`, `lithostatic_traction_boundary`, `well_transition_duration`
    and `boundary_displacement_velocity`. None is misspelled.
  - `thermal_gradient` and `datum_pressure` are not set: the file's geotherm and
    hydrostatic integration replace the methods that read them.
- **Dead code removed:** `fracture_names` and `domain_sizes` were never called.
