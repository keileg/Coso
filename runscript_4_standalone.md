# The Coso setup of `runscript_4_standalone.py`

Line numbers refer to the version of `runscript_4_standalone.py` committed together with
this file.

The file holds the whole Coso setup. It reads the fault planes
(`fault_planes.py`, `point_cloud_clusters/`, `fault_extensions.json`), the well
trajectories (`data/wellbores.xlsx`) and the rock constants (`material_parameters.py`)
from the directory it sits in. For its output it also uses `CosoExporter` from
`exporting.py` and the plot in `plot_seismic_moment_and_flux.py`. Both need matplotlib,
which is a PorePy dependency.

The code state is the two commits above. Neither is on the `develop` branch of its
repository, and the script does not run on PorePy's `develop`: the well schedule, the
variable cap, the time-step rule and the linear-solver status that pp_solvers `053dfef`
imports are missing there, and Newton behaves differently (module docstring,
[L28-L43](runscript_4_standalone.py#L28-L43)). The other requirements are listed at
[L13-L15](runscript_4_standalone.py#L13-L15). Run it single-threaded
([L45-L50](runscript_4_standalone.py#L45-L50)).

## Map of the file

| Part | Lines |
|---|---|
| Run settings: schedule, strain rate, mesh, time stepping, variable cap | [L112-L142](runscript_4_standalone.py#L112-L142) |
| Geometry data: fault and well files, padding, layers | [L144-L188](runscript_4_standalone.py#L144-L188) |
| Material constants (rock: `material_parameters.py`; fluid) | [L190-L198](runscript_4_standalone.py#L190-L198) |
| Model mixins | [L218-L597](runscript_4_standalone.py#L218-L597) |
| The model class (MRO order is significant) | [L600-L628](runscript_4_standalone.py#L600-L628) |
| Schedule and well schedule | [L634-L699](runscript_4_standalone.py#L634-L699) |
| Time stepper | [L702-L740](runscript_4_standalone.py#L702-L740) |
| Nonlinear and linear solver | [L746-L781](runscript_4_standalone.py#L746-L781) |
| From the initialized state to the main run | [L787-L878](runscript_4_standalone.py#L787-L878) |
| Model parameters, the two stages, the plots, `__main__` | [L884-L1108](runscript_4_standalone.py#L884-L1108) |

## 1. Boundary conditions

| Field | Outer boundary (all six sides) | Wellheads (top face of each well) | Initialization vs main run | Where |
|---|---|---|---|---|
| Pressure / Darcy flux | Dirichlet, hydrostatic pressure. It is integrated from atmospheric pressure at z = 0 with the model's density ρ(p, T) along the geotherm. | Open: Dirichlet, the scheduled wellhead pressure. Shut: Neumann, zero flux. The switches are abrupt (section 2). | Same on the outer boundary. No wells in the initialization. | Type: PorePy default, Dirichlet on all boundary faces (`porepy/models/fluid_mass_balance.py:429`). Values: `hydrostatic_pressure` [L380](runscript_4_standalone.py#L380), via `HydrostaticBoundaryPressureValues` (`porepy/applications/boundary_conditions/model_boundary_conditions.py:666`). Wells: below. |
| Temperature / Fourier flux | Dirichlet, the geotherm: 20 °C at the surface, 150 K/km down to 1.1 km, then 20 K/km. | Open: Dirichlet, the scheduled wellhead temperature. Shut: Neumann, zero flux. Not ramped. | Same on the outer boundary. | `temperature_at_depth` [L360](runscript_4_standalone.py#L360), via `ThermalGradientBoundaryTemperatureValues` (`model_boundary_conditions.py:746`). |
| Enthalpy (advective) flux | Dirichlet type on all faces (PorePy default). The upwinded inflow carries the boundary temperature. | Dirichlet type also during shut-ins. This has no effect, since the Darcy flux is zero. | Same | `porepy/models/energy_balance.py:719` |
| Mechanics | **Initialization:** Neumann, the lithostatic total traction, zero at the surface, scaled by multipliers (0.62, 1.55, 1.0) in (x, y, z). Three anchor faces against rigid motion sit at the top edge of the west, south and east sides. **Main run:** Dirichlet on all faces, the top included. The boundary is held at the initialized displacement plus an extension in x, u_x = 1e-6/yr · (x − x_min) · (t − t0 − dt0). | – | They differ, as described in the previous column. | `MechanicsBoundaryConditions` [L440-L488](runscript_4_standalone.py#L440-L488): type [L459](runscript_4_standalone.py#L459), values [L470](runscript_4_standalone.py#L470). Lithostatic traction: `model_boundary_conditions.py:551`. Anchors: `model_boundary_conditions.py:332`, `:391`. Multipliers [L900](runscript_4_standalone.py#L900), strain rate [L122](runscript_4_standalone.py#L122). |
| Fault faces of the matrix | Dirichlet (`internal_to_dirichlet`), coupled to the faults through the interfaces. | – | Same | [L467](runscript_4_standalone.py#L467) |

**Main-run boundary displacement.** The main run's Dirichlet data are
`displacement_from_depth` plus the extension ([L409](runscript_4_standalone.py#L409)).
They enter the stress only through their change from the reference state, which
`set_main_run_reference` sets at the start of the main run, from the data at the end of
the first time step, t0 + dt0 = 10 s ([L857](runscript_4_standalone.py#L857)). The
boundary therefore stays where the initialization left it, apart from the extension.

**Initial conditions.**
- Pressure: hydrostatic.
- Temperature: the geotherm.
- Displacement: `displacement_from_depth` ([L481](runscript_4_standalone.py#L481)).

In the main run, all of these are overwritten by the initialized state, except in the
wells (section 4).

## 2. Well schedule

All three wells switch at the same times. 1 year = 365 days.

| Period [days] | Wellhead BC | Notes |
|---|---|---|
| 0 – 362 | Dirichlet (production) | The wells open at t = 0. Shut-ins: [L650](runscript_4_standalone.py#L650). |
| 362 – 365 | Neumann, zero flux (shut) | |
| 365 – 727 | Dirichlet (production) | |
| 727 – 730 | Neumann, zero flux (shut) | The run ends at 730 days. |

Every switch is abrupt: the boundary condition changes from one time step to the next,
and dt starts again at 10 s.

Scheduled values when a well is open, in `well_schedule`
([L669-L699](runscript_4_standalone.py#L669-L699)):

| Well | Pressure | Temperature |
|---|---|---|
| Injector 68-20RD | 0.3 MPa | 40 °C (313.15 K) |
| Producers 16A-20, 16B-20 | atmospheric | 475 K |

- **Schedule lengths:** production and shut-in durations are set at
  [L116-L119](runscript_4_standalone.py#L116-L119).
- **Schedule construction:** `create_schedule`
  ([L634](runscript_4_standalone.py#L634)).
- **Switching between Dirichlet and Neumann:** PorePy's `NeumannWellBCsFirstTimeInterval`
  (`porepy/examples/geothermal_reservoir.py:310`). Despite its name, at this commit it
  applies to every Neumann interval of the schedule, here the shut-ins.
- **Wellhead values:** PorePy's `WellBoundaryConditions`
  (`porepy/examples/geothermal_reservoir.py:238`).
- **Producer temperature:** the producers' wellhead temperature of 475 K acts through
  conduction at the top face of the well, and on any fluid flowing in there. Wells
  exchange no heat with the rock, so at an opening the Fourier flux sees the difference
  between 475 K and the well's own top-cell temperature. At the first opening the wells
  are still at their initial temperature, the geotherm (293 K at z = 0). At later
  openings the difference depends on the production history.

## 3. Fault geometry

| Item | Value | Where |
|---|---|---|
| Faults | Four: 0000, 0001, 0003 and 0005. Each starts as the minimum-area rectangle around a cluster of seismic events, in the plane fitted to the cluster (`fault_planes.load_fault_planes`). `apply_extensions` then moves edges as given in `fault_extensions.json`: 0003 and 0005 are extended (0003 becomes a parallelogram with angles of 82° and 98°; 0005 stays within 1.1° of a rectangle); 0001 is shortened by 100 m at its upper end and 200 m at its lower end; 0000 is left as fitted. | `EXCLUDE_FAULTS` [L154-L164](runscript_4_standalone.py#L154-L164), `load_faults` [L218](runscript_4_standalone.py#L218), `set_fractures` [L261](runscript_4_standalone.py#L261) |
| Domain | The bounding box of the faults and of the full surveyed wells (before they are cut, section 6), padded by 2 km on each horizontal side and 1.5 km at the bottom. The top is at z = 0. The result is x from −2388 to 3335 m, y from −5613 to −4 m and z from −4696 to 0 m. The bottom is set by the survey of 16B-20 (deepest point 3196 m), not by the model's wells, which end at 2238 m at most. | `set_domain` [L268](runscript_4_standalone.py#L268), padding [L181-L183](runscript_4_standalone.py#L181-L183) |
| Grid 4 sizes | 2846 matrix cells. Faults 0000, 0001, 0003 and 0005 have 46, 80, 58 and 113 cells. There are three fault intersection lines (6, 5 and 1 cells), three wells (7 cells each) and three well–fault junction points. | Mesh sizes of the matrix and faults [L125-L128](runscript_4_standalone.py#L125-L128). The file sets no cell size for the wells. |
| Connectivity | One continuous path: injector → 0003 → 0001 → 0005 → both producers. Fault 0000 hangs off 0005. At grid 4 the link between 0001 and 0005 is a single intersection cell. | |

## 4. Initialization

The initialization has two stages, written out in the file.

**Stage 1 (`initialize`, [L938-L967](runscript_4_standalone.py#L938-L967)).**
- **Model:** `CosoModel` without wells (`use_wells: False`), with lithostatic Neumann
  tractions (`lithostatic_traction_boundary: True`) and no extension
  ([L954-L957](runscript_4_standalone.py#L954-L957)).
- **Pipeline:** PorePy's `initialization_pipeline` (`porepy/applications/initialization/initialization.py:437`).
  It time steps a simplified subclass of the model, with constant porosity and no shear
  dilation (`initialization.py:167`). Its clock is frozen at the main run's first data
  time, t0 + dt0 = 10 s.
- **Reference state during stage 1:** 20 °C and atmospheric pressure everywhere, so the
  pore pressure and the thermal expansion enter the stress relative to these.
- **Time stepping:** a tailored schedule (`build_initialization_time_manager`): dt up to 1 day for the first day, then free to grow, to at most 200 years in total. The step size aims at a target number of Newton iterations.
- **Stopping:** the run stops at a steady state, reached no earlier than 1 year. A steady
  state means both of the following:
  - per variable, the root mean square of the rate of change is below 100 Pa/yr for
    pressure, 1 K/yr for temperature, 1 cm/yr for displacement, and 1e-3 per second in
    model units for every other variable (`initialization.py:143-149`);
  - per equation, the residual is below 1e-5, in PorePy's `EquationBasedLebesgueMetric`
    ([L963-L964](runscript_4_standalone.py#L963-L964)).
- **Increment tolerance:** 1e-5 ([L962](runscript_4_standalone.py#L962)).
- **Result:** the steady state becomes the initial state and the reference state, the
  reference stress included. It is saved to `<out>/initialization/steady_state.npz` and
  reused by a later run with the same output folder if it still fits the model.

**Stage 2 set-up (`prepare_main_run`, [L1038-L1051](runscript_4_standalone.py#L1038-L1051)).**
1. Build the model with wells and Dirichlet mechanics, and run `prepare_simulation`.
2. `copy_initialized_state` ([L827](runscript_4_standalone.py#L827)) copies every array
   of every grid of the stage-1 model into the same grid of the main model, matched by a
   grid signature ([L787-L824](runscript_4_standalone.py#L787-L824)). The arrays include
   variables, boundary values and reference values. The grid ids differ between the two
   models, but the meshes are identical: the matrix and fault mesh is made before the
   wells are added.
3. `set_main_run_reference` ([L857](runscript_4_standalone.py#L857)) makes the copied
   state the reference for the variables, and the main run's own Dirichlet data the
   reference for the boundary values. The reference stress stays the one from stage 1.

**The wells.**
- **When they appear:** only at the start of the main run, t = 0.
- **Initial state:** their initial condition, hydrostatic pressure and the geotherm
  temperature, which is also their reference state.
- **Coupling:** none of their grids exist in stage 1, so nothing is copied into them.
- **Schedule:** they open at t = 0, straight from this initial state.

## 5. Friction and contact

| Item | Value | Where |
|---|---|---|
| Friction law | Coulomb. The bound is −F·t_n, no cohesion. | `porepy/models/constitutive_laws.py:4134` (`CoulombFrictionBound`) |
| Friction coefficient | Per fault, back-computed from the initialized state: F = max(|t_t|/|t_n|) / `TARGET_SLIP_TENDENCY`, floored at `MIN_FRICTION` = 0.1 (physical lower bound for granodiorite). Each fault therefore starts at slip tendency 0.99 at its most critical cell, unless held up by the floor. With `CELLWISE_FRICTION = True`, F is instead computed per cell, so every cell starts at 0.99 (off by default). The values used are written to `<out>/run_config.json`. | `with_tuned_friction` [L970](runscript_4_standalone.py#L970), `back_compute_friction_coefficient` [physical_model.py:484](physical_model.py#L484) |
| Tangential contact equation | Scaled projection formulation | `ScaledProjectionTangentialContactMechanicsEquation`, [L623](runscript_4_standalone.py#L623); `porepy/models/contact_mechanics.py:246` |
| Dilation | None (dilation angle 0) | [dilation_angle](material_parameters.py#L42) |
| Elastic normal opening | None (maximum opening 0). The normal stiffness is therefore inactive. | [fracture_normal_stiffness](material_parameters.py#L49), [maximum_elastic_fracture_opening](material_parameters.py#L50) |
| Fault permeability | Cubic law with a residual aperture of 1 mm | [residual_aperture](material_parameters.py#L45), `CubicLawPermeability` [L617](runscript_4_standalone.py#L617) |
| Line search | Contact-constraint line search (`ConstraintLineSearchNonlinearSolver`), with `ContactIndicators` | [L769-L780](runscript_4_standalone.py#L769-L780), [L618](runscript_4_standalone.py#L618) |

The stress state that friction acts on comes from the lithostatic initialization. On the
outer boundary it has the anisotropy of the multipliers (0.62, 1.55, 1.0). Inside the
domain it also contains the pore-pressure and thermal-expansion terms relative to the
reference state of stage 1, and the effect of slip on the faults. Per-fault slip
tendency therefore depends on the multipliers, the fault orientations and the pore
pressure. How much the thermal term changes it has not been checked.

## 6. Well geometry

- **Shape:** each well is a straight line from its wellhead at z = 0 to the deepest
  point of its surveyed trajectory (`well_ends` [L228-L247](runscript_4_standalone.py#L228-L247), reading `data/wellbores.xlsx`).
- **Wellhead:** at z = 0, the elevation of the Coso reference point (1344 m above sea
  level), not at the well's own elevation; the survey of 68-20RD starts about 100 m
  below it. The x and y of the wellhead come from the second survey point, within 0.3 m
  of the first (see the docstring of `well_ends`).
- **Trimming:** each well is cut 100 m along its length below its deepest crossing of a
  fault (`set_well_network` [L283](runscript_4_standalone.py#L283),
  [L174](runscript_4_standalone.py#L174)).
- **Crossings:** each well crosses exactly one fault. The injector 68-20RD crosses 0003;
  the producers 16A-20 and 16B-20 cross 0005.
- **No well extends further:** below its crossing, each well ends in a 100 m dead-end
  stub, with zero flux at its lower end.
- **Coupling:** PorePy's wells exchange neither fluid nor heat with the matrix. Each well
  couples to the model only at its one well–fault junction. The stub below it carries no
  flow at steady state, only the flow that changes its own storage.
- **Permeability:** r²/8 = 1.25e-3 m² (Hagen–Poiseuille, r = 0.1 m; `HagenPoiseuilleWellPermeability` [L509](runscript_4_standalone.py#L509)).

## Time stepping, solvers and material

**Time stepping** (`build_time_stepper` [L702](runscript_4_standalone.py#L702), settings
[L130-L138](runscript_4_standalone.py#L130-L138)):
- **Intervals:** one time interval per schedule interval.
- **First step:** dt starts at 10 s where the wells open or shut;
  elsewhere it starts at half the interval. The step-control rule below then scales it
  by the iteration count of the previous step.
- **Limits:** dt_max is half the interval; dt_min is 0.01 s.
- **Step control:** dt aims at 6 Newton iterations (`ScaledTargetNonlinearIterations`,
  `porepy/time_stepper/time_step_constraint.py:137`) and is multiplied by 0.2 after a
  failed attempt, with at most 10 attempts per step.

**Nonlinear solver** ([L746](runscript_4_standalone.py#L746)):
- **Convergence:** the root mean square (Euclidean norm divided by the square root of
  the vector length; `pp.EuclideanMetric`, `porepy/models/metric.py:84`) of the residual
  below 1e-5 and of the increment below 1e-8 (main run) or 1e-5 (initialization), in
  model units.
- **Iterations:** at most 20.
- **Variable cap:** pressure ≥ 0 and 273.16 K ≤ T ≤ 647 K, in SI units
  ([L142](runscript_4_standalone.py#L142)).
  - Each increment is cut so that the iterate stays inside the bounds
    (`porepy/numerics/solvers/newton_solver.py:625`; the bounds are converted to model
    units at `porepy/models/solution_strategy.py:399`).
  - An iteration whose increment was cut is not accepted as converged
    (`newton_solver.py:795`).

**Linear solver** ([L764-L768](runscript_4_standalone.py#L764-L768)):
- **Method:** GMRES with at most 400 iterations and no restart, preconditioned by
  pp_solvers' THM preconditioner.
- **Tolerance:** pp_solvers' default relative tolerance of 1e-12
  (`pp_solvers/preconditioners.py:471`), so a solve usually stops at 400 iterations.
- **A solve that stops short** is used as an inexact Newton step if it reduced the
  Krylov residual by at least a factor of 1000. Otherwise the linear solve fails, and
  with it the time-step attempt (`pp_solvers/porepy_integration.py:73`, `:535`). This
  rule is specific to the pp_solvers commit above.
- **Preconditioner stages:** nested Schur complements over contact, interface and well
  fluxes, then mechanics (AMG, fixed stress), then a two-stage CPR for pressure and
  temperature.

**Material** (rock: `granodiorite_values`, [material_parameters.py L31-L54](material_parameters.py#L31-L54); fluid: [L190-L198](runscript_4_standalone.py#L190-L198)):

| Rock (granodiorite) | Value |
|---|---|
| Bulk modulus | 26.9 GPa |
| Young's modulus | 74 GPa |
| Density | 2650 kg/m³ |
| Porosity | 0.01 |
| Biot coefficient | 0.5 |
| Matrix permeability | 5e-18 m², ×1000 between 1.1 km and 3 km depth (`LayeredPermeability` [L491](runscript_4_standalone.py#L491)) |
| Thermal values | PorePy's granite |

- **Fluid:** PorePy's water, with the thermal expansion refitted to 7.87e-4 1/K.
- **Units:** kg is scaled by 1e9 ([L894](runscript_4_standalone.py#L894)).

**Output:**
- `<out>` is the first command-line argument, by default
  `standalone/num_faults_<n>/cell_size_<multiplier>/friction_per_fracture`.
- `<out>/run_config.json`: parameters, schedule, friction tuning and the code versions used.
- Paraview files at every accepted time step in `<out>/` (PorePy's default with no
  `times_to_export`). The schedule's extra points are the output times the script
  names: the time stepping hits them exactly, so they are always among the exported
  times, but they are not the only ones. Besides the variables, `CosoExporter` adds
  initial pressure, temperature and displacement, permeability, depth, density,
  porosity, hydrostatic pressure, geotherm temperature, fluid-flux vectors, the
  displacement divergence, and fracture and well tags. The well tag is the first two
  characters of the well name, so both producers are tagged 16.
- One line per time-step attempt (time, dt, Newton iterations, outcome) in
  `<out>/steps.csv`, from `StepLog`.
- Rows appended at every converged time step of the main run, by `CosoExporter`
  (`exporting.py`), in `<out>_saved_data/well_monitoring/` (the model parameter
  `data_folder_name` is `<out>_saved_data`):
  - `coso.csv`: per well, at the wellhead, the pressure (Pa), the Darcy flux (m³/s)
    and the fluid flux (kg/s), both positive out of the well, the temperature of the
    top well cell (K) and the enthalpy flux (W/m²).
  - `coso_fractures.csv`: per fault, the seismic moment of the step (N m), the
    area-averaged slip of the step (m), the mean, minimum and maximum slip tendency,
    and the area-averaged pressure and critical pressure for slip (Pa).
    - The moment is G times the integral of |du_t| over the fault, where du_t is the
      change of the plastic tangential displacement jump over the step. It counts all
      slip, aseismic slip included.
    - The critical pressure is the pressure at which a cell would slip with its
      tractions frozen (`CosoExporter.critical_pressure_for_slip`), averaged over the
      cells in contact.
    - The faults are named by their ids (`0000`, ...).
- At the end of the run, `<out>/figures/slip_rate_and_flux_<well>.png` for each
  production well. Each figure shows the faults' moment rate, binned
  `NUM_BINS_PER_INTERVAL` times per production and shut-in interval, against the
  well's flux. Time is on a broken axis: days in production, hours in shut-in.
  - A failed plot is logged and does not affect the run.
  - To plot during a run, or again afterwards, run from the script's directory:
    `python -c "import runscript_4_standalone as r; r.plot_results('<out>')"`.
- For stage 1, the same in `<out>/initialization_initialization/`.
- gmsh writes `gmsh_frac_file.*` and `well_mesh.msh` into the current directory.

## Class composition check

The model is a stack of mixins, so a method can be shadowed without any error. The
check below confirmed that each override takes effect and that nothing is shadowed by
mistake. It ran on 2026-12-09, against PorePy `f24eb4a2f` and pp_solvers `053dfef`, on
a version of the script that still held the fault corners, well ends and rock constants
as literals. The classes and their methods have not changed since. The grid-4 probe was
repeated on the current version on 2026-12-14, with the same results.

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
| `after_nonlinear_convergence` | `StepLog` → `CosoExporter` → PorePy | Chained through `super()`; all run. |
| `before_nonlinear_loop` | `StepLog` → `CosoExporter` → PorePy | Chained |
| `data_to_export` | `CosoExporter` → PorePy's `FractureDeformationExporting` | Chained: adds fields to the VTU export. |
| `after_nonlinear_failure`, `before_nonlinear_iteration` | `StepLog` | Chained |
| `bc_values_pressure` | (PorePy) `WellBoundaryConditions` → `HydrostaticBoundaryPressureValues` | Chained: hydrostatic, then the wellhead value. |
| `bc_type_darcy_flux`, `bc_type_fourier_flux` | (PorePy) `NeumannWellBCsFirstTimeInterval` → PorePy's Dirichlet default | Chained |
| `bc_values_temperature` | (PorePy) `WellBoundaryConditions` → `ThermalGradientBoundaryTemperatureValues` | Chained |
| `bc_type_mechanics` | `MechanicsBoundaryConditions` | Replaces both the Neumann class's and PorePy's default, and calls the Neumann class explicitly in the initialization. As intended. |
| `bc_values_displacement` | `MechanicsBoundaryConditions` | Replaces PorePy's version on the outer boundary; falls back to it on lower-dimensional boundary grids. |
| `ic_values_displacement` | `MechanicsBoundaryConditions` | Replaces PorePy's zero initial condition |
| `hydrostatic_pressure` | `BackgroundState` | Replaces the linear ρgz version. It is used by the initial condition and the boundary values. |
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
    freeze and restore the clock. They chain through `super()`, so `StepLog` still
    runs.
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
  - Every key the file sets is read by PorePy or pp_solvers, except five that only the
    Coso code reads: `use_wells`, `lithostatic_traction_boundary` and
    `boundary_displacement_velocity` (this file), and `slip_and_flux_monitoring` and
    `data_folder_name` (`CosoExporter`). None is misspelled.
  - `thermal_gradient` and `datum_pressure` are not set: the file's geotherm and
    hydrostatic integration replace the methods that read them.
