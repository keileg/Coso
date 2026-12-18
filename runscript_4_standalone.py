"""Coso: thermo-poromechanics with four faults and three wells, two years of operation.

The whole setup is in this file: geometry, material constants, initial and boundary
conditions, the well schedule, the initialization, the time stepping and the solvers.
It uses three things from the Coso repository, in the directory of this file: the
fault planes (``fault_planes.py``, ``point_cloud_clusters/``,
``fault_extensions.json``), the well trajectories (``data/wellbores.xlsx``) and the
material constants (``material_parameters.py``). For its output it also uses
``SlipAndFluxMonitoring`` (``exporting.py``), which writes well fluxes and fault slip to
CSV at every time step, and the plot of ``plot_seismic_moment_and_flux.py``, called at
the end of the run (``plot_results``).

Requirements: PorePy and pp_solvers at the commits below, numpy, scipy, pandas and
openpyxl (to read the ``.xlsx`` file), and petsc4py with a PETSc built with hypre (the
preconditioner of pp_solvers uses hypre's AMG).

The run has two stages:

1. Initialization, without wells. The model is time stepped to a steady state under
   lithostatic tractions on the outer boundary, with PorePy's initialization pipeline.
   The steady state is the initial state and the reference state.
2. Main run, with the wells, over two years (730 days). The steady state of stage 1 is
   copied into a model with wells; the outer boundary is then held in place
   (Dirichlet), apart from a slow tectonic extension. The wells are shut for the first
   two days, then produce until a three-day shut-in at the end of each year. The run
   ends at the end of the second shut-in.

Code state:

- PorePy: ``https://github.com/pmgbergen/porepy``, branch
  ``coso-dt-control``, commit ``f24eb4a2f``.
- pp_solvers: ``https://github.com/pmgbergen/porepy-iterative-solvers``, branch
  ``linear-solve-not-converged``, commit ``053dfef``. This commit is not on the
  ``develop`` branch of pp_solvers.

The script does not run on PorePy's ``develop``, which currently lacks: the well
schedule (``WellInterval``, ``WellBCType``; the classes
``NeumannWellBCsFirstTimeInterval`` and ``WellBoundaryConditions`` exist there, but
without schedules), the variable cap ``variable_bounds``, the time-step rule
``ScaledTargetNonlinearIterations``, and the status ``LinearSolverStatusNotConverged``
that pp_solvers ``053dfef`` imports. The PorePy commit also changes Newton's behaviour:
an iteration whose increment was capped is never accepted as converged, and the update
from a failed linear solve is not applied.

Run single-threaded. With a threaded BLAS (MKL, for instance, which may also back the
arithmetic inside PETSc and hypre), reductions make the iterates depend on the thread
count::

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE \\
        python runscript_4_standalone.py [output_folder]

"""

import functools
import logging
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import porepy as pp
import pp_solvers
from porepy.applications.boundary_conditions.model_boundary_conditions import (
    BoundaryConditionsMechanicsNeumann,
    HydrostaticBoundaryPressureValues,
    LithostaticBoundaryStressValues,
    ThermalGradientBoundaryTemperatureValues,
)
from porepy.applications.initial_conditions.model_initial_conditions import (
    InitialConditionHydrostaticPressureValues,
    InitialConditionThermalGradientTemperatureValues,
)
from porepy.applications.initialization.initialization import (
    default_initialization_time_manager,
    default_rate_tolerances,
    initialization_pipeline,
)
from porepy.examples.geothermal_reservoir import (
    NeumannWellBCsFirstTimeInterval,
    WellBCType,
    WellBoundaryConditions,
    WellInterval,
)
from porepy.models.contact_mechanics import (
    ScaledProjectionTangentialContactMechanicsEquation,
)
from porepy.viz.data_saving_model_mixin import FractureDeformationExporting

# From the Coso repository, in the directory of this script.
from exporting import SlipAndFluxMonitoring
from fault_planes import apply_extensions, load_fault_planes
from material_parameters import granodiorite_values
from run_config import code_versions, save_run_config
from physical_model import (
    HeterogeneousFrictionCoefficient,
    compute_friction_coefficients_each_fracture,
)

logger = logging.getLogger(__name__)

# Friction tuning: physical lower bound for granodiorite, and the slip tendency the
# most critical cell of each fault starts at.
MIN_FRICTION = 0.1
TARGET_SLIP_TENDENCY = 0.99
# False: one coefficient per fault, set by its most critical cell. True: one per cell,
# putting every cell at the target slip tendency (subject to MIN_FRICTION).
CELLWISE_FRICTION = False

# ----------------------------------------------------------------------------------
# Run settings
# ----------------------------------------------------------------------------------

# Schedule.
FINAL_TIME = 2 * pp.YEAR
PRODUCTION_PERIOD = 1 * pp.YEAR  # One cycle: production, then a shut-in.
SHUT_IN_DURATION = 3 * pp.DAY  # At the end of each cycle.
INITIAL_SHUTIN_DURATION = 2 * pp.DAY  # Wells shut at the start of the main run.
TRANSITION_DURATION = 2 * pp.HOUR  # Ramps between shut and open wells.
NUM_BINS_PER_INTERVAL = 3  # Extra output times per production / shut-in interval.

# Tectonic extension in x in the main run [1/year].
BOUNDARY_STRAIN_RATE = 1.0e-6

# Mesh. The multiplier scales all cell sizes; 1 is the original Coso mesh.
CELL_SIZE_MULTIPLIER = 3.0
CELL_SIZE_BOUNDARY = 318.0 * CELL_SIZE_MULTIPLIER  # [m]
CELL_SIZE_FRACTURE = 76.0 * CELL_SIZE_MULTIPLIER  # [m]
CELL_SIZE_MIN = 38.0 * CELL_SIZE_MULTIPLIER  # [m]

# Time stepping of the main run: each schedule interval starts with dt = 10 s if a
# boundary condition changes at its start, otherwise with half the interval. The
# step is chosen to aim at 6 Newton iterations, and cut by 0.2 after a failure.
DT_START_TRANSITION = 10.0  # [s]
DT_MIN = 1e-2  # [s]
DT_MAX_DIVISOR = 2.0  # dt_max is the interval length divided by this.
TARGET_ITERATIONS = 6
RETRY_FACTOR = 0.2
MAX_ATTEMPTS = 10

# Iterates of pressure and temperature are kept inside these bounds [SI units]:
# positive pressure, liquid water (triple point to critical temperature).
VARIABLE_BOUNDS = {"pressure": (0.0, np.inf), "temperature": (273.16, 647.0)}

# ----------------------------------------------------------------------------------
# Geometry
# ----------------------------------------------------------------------------------
# The data files are read from the directory of this script (the Coso repository).
COSO_DIR = Path(__file__).resolve().parent

# Faults. Each is a rectangle fitted to a cluster of seismic events (``point_cloud_
# clusters/<name>.csv``), extended as in ``fault_extensions.json``; see
# ``fault_planes.py``. Of the clusters, only 0000, 0001, 0003 and 0005 are used; the
# others are excluded.
EXCLUDE_FAULTS = [
    "0002",
    "0004",
    "0006",  # Intersects 5. Favourable for shut-in?
    "0007",
    "0008",
    "0009",
    "0010",
    "0011",
    "0012",
]
FAULT_EXTENSION_CONFIG = COSO_DIR / "fault_extensions.json"

# Wells as straight lines from the wellhead (at the surface) to the deepest point of the
# surveyed trajectory (Coso ``data/wellbores.xlsx``) [m].
INJECTION_WELLS = ["68-20RD"]
PRODUCTION_WELLS = ["16A-20", "16B-20"]
# Each well ends this far (along the well) below its deepest crossing of a fault.
# EK: This still leaves a dangling end of the well. We could investigate whether it
# impacts the problem conditioning.
WELL_DEPTH_MARGIN = 100.0  # [m]

# The domain is the bounding box of the faults and of the full surveyed wells (before
# they are cut at WELL_DEPTH_MARGIN), padded by these. The bottom is thus set by the
# deepest survey point (16B-20, 3196 m), not by the model's wells. EK: The padding
# is applied in both directions, so the domain is 4 km wider than the bounding box of
# wells and faults.
DOMAIN_PADDING_XY = 2.0e3  # [m]
# EK: Z-padding is applied only downwards.
DOMAIN_PADDING_Z = 1.5e3  # [m]

# Layers: the matrix permeability is 1000 times higher between these depths.
# EK: Verified this is used to set matrix permeability and nothing else..
CAPROCK_DEPTH = 1.1e3  # [m]
RESERVOIR_DEPTH = 3e3  # [m]

# ----------------------------------------------------------------------------------
# Material constants
# ----------------------------------------------------------------------------------
# Granodiorite: the values of ``material_parameters.py`` in the Coso repository, where
# the sources are given.

# PorePy's water, with the thermal expansion refitted to the density of water over the
# temperature range of the Coso geotherm.
FLUID_VALUES = {**pp.fluid_values.water, "thermal_expansion": 7.8745e-04}

_num_fracs = 13 - len(EXCLUDE_FAULTS)
# Runs predating the cellwise option have no friction specification in folder name.
_friction = "/friction_per_cell" if CELLWISE_FRICTION else "/friction_per_fracture"
default_folder = (
    f"standalone/num_faults_{_num_fracs}/cell_size_{CELL_SIZE_MULTIPLIER}" + _friction
)

OUTPUT_FOLDER = Path(sys.argv[1] if len(sys.argv) > 1 else default_folder)


# ----------------------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------------------
def load_faults() -> list[pp.PlaneFracture]:
    """The four faults: the fitted planes with the extensions applied."""
    faults = load_fault_planes(
        COSO_DIR / "point_cloud_clusters", exclude=EXCLUDE_FAULTS
    )
    names = [fault.fault_name for fault in faults]
    return apply_extensions(faults, names, FAULT_EXTENSION_CONFIG)


@functools.cache
def well_ends() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Wellhead (z = 0) and deepest point of the surveyed trajectory of each well [m].

    The wellhead is put at z = 0, the elevation of the Coso reference point (1344 m
    above sea level, see ``fault_planes.py``), not at the well's own elevation (the
    survey of 68-20RD starts about 100 m below it). Its x and y come from the second
    survey point, since ``read_excel`` takes the first row after ``skiprows`` as the
    header; it is within 0.3 m of the first.

    """
    ends = {}
    with pd.ExcelFile(COSO_DIR / "data" / "wellbores.xlsx") as xls:
        for name in INJECTION_WELLS + PRODUCTION_WELLS:
            df = pd.read_excel(xls, sheet_name=name, usecols=[3, 4, 5], skiprows=1)
            # The file stores y, x, z with depth positive down.
            pts = df.iloc[:, [1, 0, 2]].values.T
            pts[2] *= -1
            head = np.array([pts[0, 0], pts[1, 0], 0.0])
            ends[name] = (head, pts[:, np.argmin(pts[2])])
    return ends


class CosoGeometry:
    """The four faults, the three wells and the domain around them.

    The wells are cut ``WELL_DEPTH_MARGIN`` below their deepest crossing of a fault
    (each crosses exactly one). A well is coupled to the rest of the model only where it
    meets a fault: PorePy's wells exchange neither fluid nor heat with the matrix.

    With the model parameter ``use_wells`` set to False, the model has no wells.

    """

    def set_fractures(self) -> None:
        self._fractures = load_faults()

    def fracture_names(self) -> list[str]:
        """The fault ids (``0000``, ...), indexed by ``sd.frac_num``."""
        return [frac.fault_name for frac in self._fractures]

    def set_domain(self) -> None:
        self.set_fractures()
        well_lines = [np.column_stack(ends) for ends in well_ends().values()]
        points = np.hstack([*well_lines, *(frac.pts for frac in self._fractures)])
        self._domain = pp.Domain(
            bounding_box={
                "xmin": points[0].min() - DOMAIN_PADDING_XY,
                "xmax": points[0].max() + DOMAIN_PADDING_XY,
                "ymin": points[1].min() - DOMAIN_PADDING_XY,
                "ymax": points[1].max() + DOMAIN_PADDING_XY,
                "zmin": points[2].min() - DOMAIN_PADDING_Z,
                "zmax": 0.0,
            }
        )

    def set_well_network(self) -> None:
        wells = []
        if self.params["use_wells"]:
            for name in INJECTION_WELLS + PRODUCTION_WELLS:
                top, bottom = well_ends()[name]
                crossings = [
                    t
                    for frac in self._fractures
                    if (t := self._crossing(top, bottom, frac.pts)) is not None
                ]
                if crossings:
                    length = np.linalg.norm(bottom - top)
                    t_end = min(1.0, max(crossings) + WELL_DEPTH_MARGIN / length)
                    bottom = top + t_end * (bottom - top)
                wells.append(
                    pp.Well(np.column_stack([top, bottom]), tags={"well_name": name})
                )
        self.well_network = pp.WellNetwork3d(domain=self._domain, wells=wells)

    @staticmethod
    def _crossing(p0: np.ndarray, p1: np.ndarray, corners: np.ndarray) -> float | None:
        """Parameter t in [0, 1] where p0 + t (p1 - p0) crosses the fault, if any."""
        e1, e2 = corners[:, 1] - corners[:, 0], corners[:, 3] - corners[:, 0]
        normal = np.cross(e1, e2)
        direction = p1 - p0
        denom = normal @ direction
        if abs(denom) < 1e-12:
            return None
        t = normal @ (corners[:, 0] - p0) / denom
        if not -1e-9 <= t <= 1.0 + 1e-9:
            return None
        # Is the crossing inside the (parallelogram) fault?
        rel = p0 + t * direction - corners[:, 0]
        coeffs = np.linalg.lstsq(np.column_stack([e1, e2]), rel, rcond=None)[0]
        inside = np.all((coeffs >= -1e-9) & (coeffs <= 1.0 + 1e-9))
        return min(t, 1.0) if inside else None

    def depth(self, coords: np.ndarray) -> np.ndarray:
        """Depth below the surface z = 0 (the top of the domain)."""
        return -coords[2]


class WellRoles:
    """Which well is an injector and which a producer."""

    @property
    def injection_well_names(self) -> list[str]:
        return INJECTION_WELLS

    @property
    def production_well_names(self) -> list[str]:
        return PRODUCTION_WELLS

    @property
    def well_names(self) -> list[str]:
        """In the order of the well network: well_num indexes this list."""
        return self.injection_well_names + self.production_well_names

    def parent_well(self, sd: pp.Grid) -> pp.Well | None:
        if self.is_well_grid(sd):
            return self.well_network.wells[sd.well_num]
        return None

    def is_injection_well(self, well: pp.Well | None) -> bool:
        return well is not None and well.tags["well_name"] in self.injection_well_names

    def is_production_well(self, well: pp.Well | None) -> bool:
        return well is not None and well.tags["well_name"] in self.production_well_names


class BackgroundState:
    """Geotherm, hydrostatic pressure and a depth-dependent displacement.

    They give the initial state, and the pressure and temperature on the outer boundary.

    """

    def temperature_at_depth(self, depth: np.ndarray) -> np.ndarray:
        """Piecewise linear geotherm: 150 K/km down to 1.1 km, 20 K/km below (Davatzes
        and Hickman), from the surface temperature (20 C)."""
        gradient1 = self.units.convert_units(150e-3, "K*m^-1")
        gradient2 = self.units.convert_units(20e-3, "K*m^-1")
        return np.where(
            depth < 1100,
            self.surface_temperature + gradient1 * depth,
            self.surface_temperature + gradient1 * 1100 + gradient2 * (depth - 1100),
        )

    def _fluid_density_np(self, T: np.ndarray, p: np.ndarray) -> np.ndarray:
        """The model's fluid density, rho_0 exp(c_p (p - p_ref) - c_T (T - T_ref))."""
        rho_0 = self.fluid.reference_component.density
        c_p = self.fluid.reference_component.compressibility
        c_T = self.fluid.reference_component.thermal_expansion
        p_ref = self.reference_variable_values.pressure
        T_ref = self.reference_variable_values.temperature
        return rho_0 * np.exp(c_p * (p - p_ref) - c_T * (T - T_ref))

    def hydrostatic_pressure(self, depth: np.ndarray) -> np.ndarray:
        """Integrate dp/dz = rho(T(z), p) g from atmospheric pressure at the surface,
        with the geotherm and the model's own density law."""
        if depth.size == 0:
            return super().hydrostatic_pressure(depth)
        from scipy.integrate import solve_ivp

        g = self.units.convert_units(pp.GRAVITY_ACCELERATION, "m*s^-2")
        p_surface = self.units.convert_units(pp.ATMOSPHERIC_PRESSURE, "Pa")
        z_max = float(np.max(depth))
        if z_max == 0.0:
            return np.full_like(depth, p_surface, dtype=float)

        def rhs(z: float, p_vec: list) -> list:
            T = self.temperature_at_depth(np.array([z]))[0]
            rho = self._fluid_density_np(np.array([T]), np.array([p_vec[0]]))[0]
            return [rho * g]

        sol = solve_ivp(
            rhs,
            t_span=(0.0, z_max),
            y0=[p_surface],
            method="RK45",
            dense_output=True,
            rtol=1e-6,
            atol=self.units.convert_units(1e0, "Pa"),
        )
        return sol.sol(depth)[0]

    def displacement_from_depth(self, coords: np.ndarray) -> np.ndarray:
        """Displacement growing with depth and with the horizontal distance from the
        centre of the domain, scaled by the lithostatic stress multipliers.

        It is the initial guess of the initialization, the value at its three anchor
        faces, and the main run's boundary displacement. Its own size (a few
        millimetres) does not matter: in the main run the boundary displacement enters
        the stress only through its change from the reference state.

        EK note: This was introduced as part of the new initialization pipeline.
        Emperically it seems to work, but that is all that I know of it.

        """
        gradient = (
            self.params["lithostatic_stress_multipliers"]
            * (
                self.solid.density * (1 - self.solid.porosity)
                + self.fluid.reference_component.density * self.solid.porosity
            )
            * pp.GRAVITY_ACCELERATION
            / self.bulk_modulus(None)._value
        )
        box = self.domain.bounding_box
        center = np.array([box["xmin"] + box["xmax"], box["ymin"] + box["ymax"]]) / 2
        distances = (center[:, np.newaxis] - coords[:2, :]) / np.array(
            [box["xmax"] - box["xmin"], box["ymax"] - box["ymin"]]
        )[:, np.newaxis]
        distances = np.vstack([distances, np.ones_like(distances[0])])
        return gradient[:, np.newaxis] * distances * self.depth(coords)


class MechanicsBoundaryConditions(BoundaryConditionsMechanicsNeumann):
    """Lithostatic tractions in the initialization, displacement in the main run.

    With the model parameter ``lithostatic_traction_boundary`` set (initialization),
    all outer faces carry the lithostatic total stress of
    ``LithostaticBoundaryStressValues`` (zero at the surface), except three anchor faces
    against rigid motion, at the top edge of the west, south and east sides, with some
    displacement components fixed (``BoundaryConditionsMechanicsNeumann``). The stress
    on the outer boundary then has the anisotropy of ``lithostatic_stress_multipliers``.

    Otherwise (main run), all outer faces, the top included, are Dirichlet. The
    boundary data enter the stress only through their change from the reference
    state, which is set at the start of the main run (``set_main_run_reference``) from
    the data at the end of the first time step, t0 + dt0. So the boundary stays at the
    initialized displacement, plus a uniform extension in x,
    ``u_x = strain_rate * (x - x_min) * (t - t0 - dt0)``.

    """

    def bc_type_mechanics(self, sd: pp.Grid) -> pp.BoundaryConditionVectorial:
        # NOTE: The key ``lithostatic_traction_boundary`` here works as a switch between
        # the initialization and the main run. EK: This is not robust.
        if self.params.get("lithostatic_traction_boundary", False):
            return BoundaryConditionsMechanicsNeumann.bc_type_mechanics(self, sd)
        bc = pp.BoundaryConditionVectorial(
            sd, self.domain_boundary_sides(sd).all_bf, "dir"
        )
        bc.internal_to_dirichlet(sd)
        return bc

    def bc_values_displacement(self, boundary_grid: pp.BoundaryGrid) -> np.ndarray:
        if boundary_grid.dim < self.nd - 1:
            return super().bc_values_displacement(boundary_grid)
        coords = boundary_grid.cell_centers
        values = self.displacement_from_depth(coords)
        x_from_boundary = coords[0] - self.domain.bounding_box["xmin"]
        values += np.outer(self.boundary_displacement_velocity, x_from_boundary) * (
            self.time_manager.time
        )
        return values.ravel("F")

    def ic_values_displacement(self, sd: pp.Grid) -> np.ndarray:
        return self.displacement_from_depth(sd.cell_centers).ravel("F")

    @property
    def boundary_displacement_velocity(self) -> np.ndarray:
        """Extension rate [s^-1], in x only."""
        rate = self.params["boundary_displacement_velocity"]
        return self.units.convert_units(rate, "s^-1") * np.array([1.0, 0.0, 0.0])


class WellRamps(pp.PorePyModel):
    """Linear ramps over ``well_transition_duration`` at each well event.

    The well schedule switches a well between Dirichlet (open: wellhead pressure and
    temperature) and Neumann (shut: zero flux), see ``well_schedule``. Two ramps smooth
    the switches:

    - Shut-in (Dirichlet -> Neumann): the Darcy flux at the wellhead is ramped from its
      last converged value to zero over the first ``well_transition_duration`` of the
      Neumann interval.
    - Opening (Neumann -> Dirichlet): over the first ``well_transition_duration`` of
      the Dirichlet interval, the wellhead pressure is ramped from its last converged
      value to the scheduled one. The temperature is not ramped.

    """

    def _transition_progress(self, start_times: list[float]) -> float | None:
        """Progress in (0, 1] if the current time is in a ramp starting at one of
        ``start_times``, else None."""
        duration = float(self.params.get("well_transition_duration", 0.0))
        if duration <= 0.0:
            return None
        t = self.time_manager.time
        for t0 in start_times:
            if t0 < t <= t0 + duration:
                return (t - t0) / duration
        return None

    def _shutin_start_times(self, well_name: str) -> list[float]:
        return [s for s, _ in self.well_bc_intervals(well_name, WellBCType.NEUMANN)]

    def _opening_start_times(self, well_name: str) -> list[float]:
        return [e for _, e in self.well_bc_intervals(well_name, WellBCType.NEUMANN)]

    def _top_face_index(self, sd: pp.Grid) -> int | None:
        idxs = np.where(self.domain_boundary_sides(sd).top)[0]
        return int(idxs[0]) if len(idxs) > 0 else None

    def after_nonlinear_convergence(self) -> None:
        """Remember the wellhead flux and pressure, the start values of the ramps.

        Each is not updated while its own ramp runs.

        """
        super().after_nonlinear_convergence()
        if float(self.params.get("well_transition_duration", 0.0)) <= 0.0:
            return
        if not hasattr(self, "_cached_well_top_flux"):
            self._cached_well_top_flux: dict[str, float] = {}
            self._cached_well_top_pressure: dict[str, float] = {}
        for sd in self.mdg.subdomains(dim=1):
            well = self.parent_well(sd)
            if not (self.is_production_well(well) or self.is_injection_well(well)):
                continue
            face = self._top_face_index(sd)
            if face is None:
                continue
            name = well.tags["well_name"]
            if self._transition_progress(self._shutin_start_times(name)) is None:
                flux = self.darcy_flux([sd]).value(self.equation_system)
                # Boundary fluxes are given along the outward normal (up at the top).
                # The face normal of a well is a unit vector along an inclined well, so
                # only the sign of its vertical component is used.
                outwards_sign = np.sign(
                    sd.face_normals[:, face] @ np.array([0.0, 0.0, 1.0])
                )
                self._cached_well_top_flux[name] = float(flux[face] * outwards_sign)
            if self._transition_progress(self._opening_start_times(name)) is None:
                pressure = self.pressure_trace([sd]).value(self.equation_system)
                self._cached_well_top_pressure[name] = float(pressure[face])

    def bc_values_pressure(self, bg: pp.BoundaryGrid) -> np.ndarray:
        vals = super().bc_values_pressure(bg)
        well = self.parent_well(bg.parent)
        if not (self.is_production_well(well) or self.is_injection_well(well)):
            return vals
        name = well.tags["well_name"]
        alpha = self._transition_progress(self._opening_start_times(name))
        if alpha is None:
            return vals
        top = self.domain_boundary_sides(bg).top
        if not np.any(top):
            return vals
        top_idx = int(np.where(top)[0][0])
        # Without a remembered value, start from hydrostatic pressure.
        p_start = getattr(self, "_cached_well_top_pressure", {}).get(
            name, float(self.hydrostatic_pressure(self.depth(bg.cell_centers))[top_idx])
        )
        p_target = float(vals[top_idx])
        vals[top] = (1.0 - alpha) * p_start + alpha * p_target
        return vals

    def bc_values_darcy_flux(self, bg: pp.BoundaryGrid) -> np.ndarray:
        vals = super().bc_values_darcy_flux(bg)
        well = self.parent_well(bg.parent)
        if not (self.is_production_well(well) or self.is_injection_well(well)):
            return vals
        name = well.tags["well_name"]
        alpha = self._transition_progress(self._shutin_start_times(name))
        if alpha is None:
            return vals
        top = self.domain_boundary_sides(bg).top
        if not np.any(top):
            return vals
        q_last = getattr(self, "_cached_well_top_flux", {}).get(name, 0.0)
        vals[top] = (1.0 - alpha) * q_last
        return vals


class LayeredPermeability:
    """Matrix permeability, 1000 times higher between the caprock and reservoir
    depths than above and below."""

    def matrix_permeability(self, subdomains: list[pp.Grid]) -> pp.ad.Operator:
        if len(subdomains) == 0:
            return pp.wrap_as_dense_ad_array(0, size=0, grids=[])
        cc = np.hstack([sd.cell_centers for sd in subdomains])
        size = sum(sd.num_cells for sd in subdomains)
        vals = self.solid.permeability * np.ones(size)
        depth = -cc[2, :]
        vals[np.logical_and(depth > CAPROCK_DEPTH, depth < RESERVOIR_DEPTH)] *= 1000
        permeability = pp.wrap_as_dense_ad_array(
            vals, size=size, name="heterogeneous_permeability", grids=subdomains
        )
        return self.isotropic_second_order_tensor(subdomains, permeability)


class HagenPoiseuilleWellPermeability:
    """Permeability r_w^2 / 8 in the wells (laminar pipe flow)."""

    def intersection_permeability(self, subdomains: list[pp.Grid]) -> pp.ad.Operator:
        if len(subdomains) == 0:
            return super().intersection_permeability(subdomains)
        projection = pp.ad.SubdomainProjections(subdomains, dim=9)
        wells = [sd for sd in subdomains if self.is_well_grid(sd)]
        non_wells = [sd for sd in subdomains if not self.is_well_grid(sd)]
        permeability = pp.wrap_as_dense_ad_array(
            0,
            size=sum(sd.num_cells for sd in subdomains) * 9,
            name="intersection_permeability",
            grids=subdomains,
        )
        if len(wells) > 0:
            well_perm = pp.wrap_as_dense_ad_array(
                self.solid.well_radius**2 / 8.0,
                size=sum(sd.num_cells for sd in wells),
                name="hagen_poiseuille_well_permeability",
                grids=wells,
            )
            well_tensor = self.isotropic_second_order_tensor(wells, well_perm)
            permeability = (
                permeability + projection.cell_prolongation(wells) @ well_tensor
            )
        if len(non_wells) > 0:
            permeability = permeability + projection.cell_prolongation(
                non_wells
            ) @ super().intersection_permeability(non_wells)
        return permeability


class CappedPorosity:
    """Porosity capped from above at 1 - 1e-8; there is no lower bound.

    In the initialization the pipeline replaces this by the constant reference
    porosity.

    """

    def matrix_porosity(self, subdomains: list[pp.Grid]) -> pp.ad.Operator:
        phi = super().matrix_porosity(subdomains)
        f_max = pp.ad.Function(
            pp.ad.maximum,
            "maximum_function",
            pp.ad.OperatorSpace.from_domains(subdomains),
        )
        f_max.set_name("max for porosity")
        eps = 1e-8
        m = pp.ad.Scalar(-1)
        return m * f_max(phi * m, pp.ad.Scalar(eps - 1))


class StepLog:
    """Write one line per time-step attempt: time, dt, Newton iterations, outcome.

    In the initialization the clock is frozen at the first data time, so the time
    column there is constant.

    """

    def before_nonlinear_loop(self) -> None:
        super().before_nonlinear_loop()
        self._newton_iterations = 0

    def before_nonlinear_iteration(self) -> None:
        super().before_nonlinear_iteration()
        self._newton_iterations += 1

    def after_nonlinear_convergence(self) -> None:
        super().after_nonlinear_convergence()
        self._log_attempt("converged")

    def after_nonlinear_failure(self) -> None:
        super().after_nonlinear_failure()
        self._log_attempt("failed")

    def _log_attempt(self, outcome: str) -> None:
        path = Path(self.params["folder_name"]) / "steps.csv"
        new = not path.exists()
        with path.open("a") as f:
            if new:
                f.write("time,dt,newton_iterations,outcome\n")
            tm = self.time_manager
            f.write(
                f"{float(tm.time)!r},{float(tm.dt)!r},{self._newton_iterations},"
                f"{outcome}\n"
            )


class CosoModel(  # type: ignore[misc]
    StepLog,
    SlipAndFluxMonitoring,  # Well fluxes and fault slip per time step, to CSV.
    # Initial and boundary conditions. The order matters: the well classes change the
    # values and types of the classes below them through super().
    BackgroundState,
    WellRamps,
    NeumannWellBCsFirstTimeInterval,  # Zero flux in the Neumann (shut) intervals.
    InitialConditionHydrostaticPressureValues,
    InitialConditionThermalGradientTemperatureValues,
    WellBoundaryConditions,  # Wellhead pressure and temperature when open.
    MechanicsBoundaryConditions,
    # Constitutive laws, geometry, exporting.
    LayeredPermeability,
    HeterogeneousFrictionCoefficient,  # Per-fracture values, see with_tuned_friction().
    FractureDeformationExporting,
    CosoGeometry,
    HagenPoiseuilleWellPermeability,
    pp.constitutive_laws.CubicLawPermeability,
    pp.models.solution_strategy.ContactIndicators,  # For the contact line search.
    WellRoles,
    HydrostaticBoundaryPressureValues,
    ThermalGradientBoundaryTemperatureValues,
    LithostaticBoundaryStressValues,
    ScaledProjectionTangentialContactMechanicsEquation,
    CappedPorosity,
    pp.constitutive_laws.GravityForce,
    pp.Thermoporomechanics,
):
    """Coso reservoir with faults 0000, 0001, 0003, 0005 and three wells."""


# ----------------------------------------------------------------------------------
# Schedule
# ----------------------------------------------------------------------------------
def create_schedule() -> tuple[np.ndarray, list[tuple[float, float]], np.ndarray]:
    """Times the time stepping must hit, the shut (Neumann) intervals of the wells,
    and which schedule points are well events.

    Each cycle of ``PRODUCTION_PERIOD`` is production, then a shut-in of
    ``SHUT_IN_DURATION``. The wells are also shut from 0 to
    ``INITIAL_SHUTIN_DURATION``. Each Neumann interval ends ``TRANSITION_DURATION``
    before the shut-in ends; the opening ramp fills that last part.

    Returns:
        The schedule [s]; the Neumann intervals ``(start, end)``; for each schedule
        point, whether a well boundary condition or its ramp starts or ends there
        (True), or it is only a point the time stepping must hit (False).

    """
    n = int(np.ceil(FINAL_TIME / PRODUCTION_PERIOD))

    checkpoints = []
    for i in np.arange(1, n + 1):
        # Shut-in start, end of the shut-in ramp, start of the opening ramp, cycle end.
        checkpoints.append(i * PRODUCTION_PERIOD - SHUT_IN_DURATION)
        checkpoints.append(
            i * PRODUCTION_PERIOD - SHUT_IN_DURATION + TRANSITION_DURATION
        )
        checkpoints.append(i * PRODUCTION_PERIOD - TRANSITION_DURATION)
        checkpoints.append(i * PRODUCTION_PERIOD)

    # Add start of the first cycle.
    schedule = np.insert(np.array(checkpoints), 0, 0.0)
    # The initial shut-in, and its opening ramp.
    ramp_start = INITIAL_SHUTIN_DURATION - TRANSITION_DURATION

    # Add the initial shut-in and its opening ramp to the schedule. np.unique() sorts
    # and removes duplicates.
    schedule = np.unique(
        np.concatenate([schedule, [INITIAL_SHUTIN_DURATION, ramp_start]])
    )
    # Store the well events (the times when the well boundary conditions change) for
    # later use - before we add the output times to the schedule.
    well_events = schedule

    # Extra points, equally spaced in each production and shut-in interval.
    bin_times = []
    for i in np.arange(1, n + 1):
        prod_start = (i - 1) * PRODUCTION_PERIOD
        prod_end = i * PRODUCTION_PERIOD - SHUT_IN_DURATION
        bin_times.append(np.linspace(prod_start, prod_end, NUM_BINS_PER_INTERVAL + 1))
        bin_times.append(
            np.linspace(prod_end, i * PRODUCTION_PERIOD, NUM_BINS_PER_INTERVAL + 1)
        )
    # Add the extra points to the schedule, and sort and remove duplicates.
    schedule = np.unique(np.concatenate([schedule] + bin_times))

    # The Neumann intervals start at the beginning of the shut-in, and end at the start
    # of the opening ramp.
    neumann_intervals = [(0.0, ramp_start)] + [
        (
            i * PRODUCTION_PERIOD - SHUT_IN_DURATION,
            i * PRODUCTION_PERIOD - TRANSITION_DURATION,
        )
        for i in np.arange(1, n + 1)
    ]

    return schedule, neumann_intervals, np.isin(schedule, well_events)


def well_schedule(
    neumann_intervals: list[tuple[float, float]],
) -> dict[str, list[WellInterval]]:
    """Wells shut (Neumann, zero flux) in the Neumann intervals, open (Dirichlet) in
    between, all three at the same times.

    When open: the injector at a wellhead pressure of 0.3 MPa and 40 C; the producers
    at atmospheric pressure and 475 K. The temperature acts only where fluid flows in
    and through conduction at the wellhead.

    """
    bc_types = {0.0: WellBCType.DIRICHLET}
    for start, end in neumann_intervals:
        bc_types[float(start)] = WellBCType.NEUMANN
        bc_types[float(end)] = WellBCType.DIRICHLET

    def intervals(**values: float) -> list[WellInterval]:
        return [
            WellInterval(t, values, bc_type) for t, bc_type in sorted(bc_types.items())
        ]

    schedules = {}
    for name in INJECTION_WELLS:
        schedules[name] = intervals(
            pressures=0.3 * pp.MEGA * pp.PASCAL, temperatures=pp.Celsius_to_Kelvin(40)
        )
    for name in PRODUCTION_WELLS:
        schedules[name] = intervals(
            pressures=pp.ATMOSPHERIC_PRESSURE, temperatures=475.0
        )
    return schedules


def build_time_stepper(
    schedule: np.ndarray, is_well_event: np.ndarray
) -> pp.time_stepper.TimeStepper:
    """One time interval per schedule interval, each with its own step limits."""
    lengths = np.diff(schedule)
    # The time stepper's dt_start is either DT_START_TRANSITION at a well event, or the
    # length of the interval divided by DT_MAX_DIVISOR. At the start of an interval, the
    # time-step rule then scales dt_start by the iteration count of the previous step.
    dt_starts = np.where(
        is_well_event[:-1], DT_START_TRANSITION, lengths / DT_MAX_DIVISOR
    )
    intervals = [
        pp.time_stepper.TimeInterval.create(
            t_start=t_start,
            dt_start=dt_start,
            dt_min=DT_MIN,
            dt_max=length / DT_MAX_DIVISOR,
            constraints=[
                pp.time_stepper.ScaledTargetNonlinearIterations(
                    target_iterations=TARGET_ITERATIONS, retry_factor=RETRY_FACTOR
                )
            ],
            name=f"interval_{i}",
        )
        for i, (t_start, length, dt_start) in enumerate(
            zip(schedule[:-1], lengths, dt_starts)
        )
    ]
    time_manager = pp.TimeManager(
        schedule=pp.time_stepper.Schedule(intervals, t_end=schedule[-1])
    )
    time_stepper = pp.time_stepper.TimeStepper(
        scheduler=pp.time_stepper.TimeScheduler(
            time_manager=time_manager, schedule=time_manager.schedule, t_snap=1e-5
        ),
        max_attempts=MAX_ATTEMPTS,
    )
    time_stepper.time_manager = time_manager
    return time_stepper


# ----------------------------------------------------------------------------------
# Solvers
# ----------------------------------------------------------------------------------
def build_nonlinear_solver(
    increment_tolerance: float,
) -> pp.solvers.ConstraintLineSearchNonlinearSolver:
    """Newton with the contact line search, and GMRES preconditioned by pp_solvers'
    THM preconditioner.

    The preconditioner eliminates, by nested Schur complements: the contact tractions
    (block diagonal), the interface and well fluxes (ILU, diagonal approximation), the
    displacement (AMG, fixed-stress approximation), then solves pressure and
    temperature with a two-stage CPR (AMG on pressure, then ILU on both).


    Convergence: the root mean square (Euclidean norm divided by the square root of the
    vector length) of the residual below 1e-5 and of the increment below
    ``increment_tolerance``, in model units, and no entry of the increment capped by
    ``VARIABLE_BOUNDS``. At most 20 iterations.

    """
    linear_solver = pp_solvers.IterativeLinearSolver(
        configuration_factory=pp_solvers.thm_factory,
        # EK NOTE: GMRES performance depends on it not being restarted.
        solver_options={"gmres": {"ksp_max_it": 400, "ksp_gmres_restart": 400}},
    )
    return pp.solvers.ConstraintLineSearchNonlinearSolver(
        params={
            "nl_convergence_res_atol": 1e-5,
            "nl_convergence_inc_atol": increment_tolerance,
            "nl_divergence_res_atol": 1e20,
            "nl_max_iterations": 20,
            "local_line_search": 1,
            "global_line_search": 0,
            "residual_line_search_interval_size": 1e-3,
            "constraint_violation_tolerance": 1e-3,
        },
        linear_solver=linear_solver,
    )


# ----------------------------------------------------------------------------------
# From the initialized state to the main run
# ----------------------------------------------------------------------------------
def _grid_signature(grid) -> tuple:
    """Identify a grid by type, dimension, size and cell-centre centroid.

    Grid ids and positions differ between the models with and without wells, but the
    matrix and fault meshes are identical.

    """
    centers = np.asarray(grid.cell_centers)
    centroid = (
        tuple(np.round(centers.mean(axis=1), 3).tolist()) if grid.num_cells else ()
    )
    return (type(grid).__name__, int(grid.dim), int(grid.num_cells), centroid)


def _grids_with_signatures(model) -> list[tuple[tuple, dict]]:
    """All subdomains, interfaces and boundary grids with their data, and signatures.

    An interface is also identified by its two subdomains, and a boundary grid by its
    parent: the two interfaces of a fault intersection line differ only in the fault on
    their other side.

    """
    mdg = model.mdg
    subdomain = {sd: _grid_signature(sd) for sd in mdg.subdomains()}
    grids = [(("sd", subdomain[sd]), data) for sd, data in mdg.subdomains(True)]
    grids += [
        (
            ("intf", _grid_signature(intf))
            + tuple(subdomain[sd] for sd in mdg.interface_to_subdomain_pair(intf)),
            data,
        )
        for intf, data in mdg.interfaces(return_data=True)
    ]
    grids += [
        (("bg", _grid_signature(bg), subdomain[bg.parent]), data)
        for bg, data in mdg.boundaries(return_data=True)
    ]
    return grids


def copy_initialized_state(source, target) -> None:
    """Copy the state of every grid of ``source`` into the same grid of ``target``.

    The state is every value in the grids' data dictionaries: variables at all
    iterate and time-step indices, boundary values, reference values (the reference
    stress included). Grids of ``target`` that ``source`` lacks (the wells, their
    junctions and their interfaces) keep their initial condition.

    """
    available: dict[tuple, list[dict]] = {}
    for signature, data in _grids_with_signatures(target):
        available.setdefault(signature, []).append(data)
    locations = (pp.ITERATE_SOLUTIONS, pp.TIME_STEP_SOLUTIONS, pp.REFERENCE_SOLUTIONS)
    for signature, source_data in _grids_with_signatures(source):
        candidates = available.get(signature, [])
        if not candidates:
            raise ValueError(f"No grid of the main model matches {signature}.")
        if len(candidates) > 1 and signature[1][2] > 0:
            raise ValueError(f"Several grids of the main model match {signature}.")
        target_data = candidates.pop(0)
        for location in locations:
            stored = target_data.setdefault(location, {})
            for name, values in source_data.get(location, {}).items():
                if location == pp.REFERENCE_SOLUTIONS:
                    stored[name] = values.copy()
                else:
                    for index, array in values.items():
                        stored.setdefault(name, {})[index] = array.copy()


def set_main_run_reference(model) -> None:
    """Make the copied state the reference state of the main run.

    The variables' reference values become their current values, the wells' initial
    condition included. The boundary values and their references become those of the
    main run's own (Dirichlet) boundary conditions, the references evaluated at the
    first time step as the initialization does, so that the boundary data enter the
    stress only through their change during the main run. The reference stress stays
    the one found by the initialization.

    """
    equation_system = model.equation_system
    equation_system.set_variable_values(
        equation_system.get_variable_values(iterate_index=0), reference=True
    )
    time_manager = model.time_manager
    clock = time_manager.time
    time_manager.time = time_manager.time_init + time_manager.dt_init
    model.update_all_boundary_conditions()
    model.set_boundary_reference_values()
    time_manager.time = clock
    model.update_all_boundary_conditions()


# ----------------------------------------------------------------------------------
# Run
# ----------------------------------------------------------------------------------
def model_parameters(neumann_intervals: list[tuple[float, float]]) -> dict:
    """Parameters of the main run's model."""
    return {
        "file_name": "coso",
        "folder_name": str(OUTPUT_FOLDER),
        "material_constants": {
            "solid": pp.SolidConstants(**granodiorite_values),
            "fluid": pp.FluidComponent(**FLUID_VALUES),
        },
        "units": pp.Units(m=1.0e0, kg=1.0e9, K=1.0),
        "reference_variable_values": pp.ReferenceVariableValues(
            temperature=pp.Celsius_to_Kelvin(20), pressure=pp.ATMOSPHERIC_PRESSURE
        ),
        "surface_temperature": pp.Celsius_to_Kelvin(20.0),
        # Lithostatic stress in x, y, z relative to the overburden.
        "lithostatic_stress_multipliers": np.array([0.62, 1.55, 1.0]),
        "grid_type": "simplex",
        "meshing_arguments": {
            "cell_size_boundary": CELL_SIZE_BOUNDARY,
            "cell_size_fracture": CELL_SIZE_FRACTURE,
            "cell_size_min": CELL_SIZE_MIN,
        },
        "adaptive_indicator_scaling": 1,  # For the contact line search.
        "variable_bounds": VARIABLE_BOUNDS,
        "boundary_displacement_velocity": BOUNDARY_STRAIN_RATE / pp.YEAR,
        "use_wells": True,
        "well_transition_duration": TRANSITION_DURATION,
        "well_schedule": well_schedule(neumann_intervals),
    }


def build_initialization_time_manager() -> pp.TimeManager:
    def interval(t_start, dt_start, name, dt_max=None):
        return pp.time_stepper.TimeInterval.create(
            t_start=t_start,
            dt_start=dt_start,
            dt_max=dt_max,
            dt_min=1.0 * pp.SECOND,
            constraints=[pp.time_stepper.TargetNonlinearIterations()],
            name=name,
        )

    return pp.TimeManager(
        pp.time_stepper.Schedule(
            intervals=[
                interval(0, pp.DAY, "first day", dt_max=pp.DAY),
                interval(pp.DAY, pp.YEAR, "first year"),
                interval(pp.YEAR, 100 * pp.YEAR, "to steady state"),
            ],
            t_end=200 * pp.YEAR,
        )
    )


def initialize(model_params: dict, time_manager: pp.TimeManager) -> CosoModel:
    """Stage 1: the steady state without wells, under lithostatic tractions.

    The pipeline time steps a simplified model (no shear dilation, constant porosity)
    with the boundary data of the main run's first time step (from ``time_manager``),
    without extension, until the rates of change and the residual are small (after at
    least 1 year, at most 1000 years). The steady state becomes the initial and the
    reference state. It is saved in ``<folder>/initialization/steady_state.npz`` and
    reused by a later run if it still fits the model.

    """
    init_model = CosoModel(
        {
            **model_params,
            "folder_name": str(Path(model_params["folder_name"]) / "initialization"),
            "time_manager": time_manager,
            "use_wells": False,
            "slip_and_flux_monitoring": False,
            "lithostatic_traction_boundary": True,
            "boundary_displacement_velocity": 0.0,
        }
    )
    initialization_pipeline(
        init_model,
        nonlinear_solver=build_nonlinear_solver(increment_tolerance=1e-5),
        rate_tolerances=default_rate_tolerances(init_model),
        residual_tolerances=defaultdict(lambda: 1e-5),
        time_manager=build_initialization_time_manager(),
    )
    return init_model


def with_tuned_friction(model_params: dict, init_model: CosoModel) -> dict:
    """Per-fracture friction coefficients back-computed from the initialized state.

    Each fracture gets the coefficient putting its most critical cell at
    ``TARGET_SLIP_TENDENCY``, but not below ``MIN_FRICTION``. Fractures held up by the
    lower bound start below the target. With ``CELLWISE_FRICTION``, each cell gets its
    own coefficient instead. Raises if the normal traction is tensile or almost zero,
    where the back-computation fails.

    """
    coefficients = compute_friction_coefficients_each_fracture(
        init_model,
        floor_value=MIN_FRICTION,
        target_slip_tendency=TARGET_SLIP_TENDENCY,
        cellwise=CELLWISE_FRICTION,
    )
    logger.info("Friction coefficients from the initialization: %s", coefficients)
    return {
        **model_params,
        "heterogeneous_friction_coefficient": True,
        "friction_coefficients": coefficients,
    }


def record_run_config(
    model_params: dict,
    schedule: np.ndarray,
    neumann_intervals: list[tuple[float, float]],
    is_well_event: np.ndarray,
) -> None:
    """Write ``<folder>/run_config.json``: parameters, schedule, friction, code state."""
    state_file = (
        Path(model_params["folder_name"]) / "initialization" / "steady_state.npz"
    )
    save_run_config(
        model_params["folder_name"],
        model_params=model_params,
        schedule=schedule,
        neumann_intervals=neumann_intervals,
        is_well_event=is_well_event,
        friction_tuning={
            "min_friction": MIN_FRICTION,
            "target_slip_tendency": TARGET_SLIP_TENDENCY,
            "cellwise": CELLWISE_FRICTION,
            "friction_coefficients": model_params["friction_coefficients"],
        },
        time_stepping={
            "dt_start_transition": DT_START_TRANSITION,
            "dt_min": DT_MIN,
            "dt_max_divisor": DT_MAX_DIVISOR,
            "target_iterations": TARGET_ITERATIONS,
            "retry_factor": RETRY_FACTOR,
            "max_attempts": MAX_ATTEMPTS,
        },
        initialization_state={
            "path": str(state_file),
            "modified": datetime.fromtimestamp(state_file.stat().st_mtime).isoformat()
            if state_file.exists()
            else None,
        },
        code_versions=code_versions(
            coso=COSO_DIR,
            porepy=Path(pp.__file__).parent,
            pp_solvers=Path(pp_solvers.__file__).parent,
        ),
    )


def prepare_main_run(
    model_params: dict, init_model: CosoModel, time_manager: pp.TimeManager
) -> CosoModel:
    """Stage 2, set-up: the model with wells, started from the initialized state."""
    model = CosoModel({**model_params, "time_manager": time_manager})
    # Not exported before the initialized state is in place.
    model.params["times_to_export"] = []
    model.prepare_simulation()
    del model.params["times_to_export"]
    copy_initialized_state(init_model, model)
    set_main_run_reference(model)
    model.update_derived_quantities()
    model.save_data_time_step()
    return model


def plot_results(folder: Path | str = OUTPUT_FOLDER) -> None:
    """Plot the faults' moment rate against each production well's flux.

    Reads the CSV files that ``SlipAndFluxMonitoring`` writes to
    ``<folder>/well_monitoring``, so it also works during a run or after an
    interrupted one. Writes ``<folder>/figures/slip_rate_and_flux_<well>.png``.

    """
    from plot_seismic_moment_and_flux import plot_seismic_moment_and_flux

    folder = Path(folder)
    run_label = "/".join(folder.parts[-3:])
    for well in PRODUCTION_WELLS:
        plot_seismic_moment_and_flux(
            csv_dir=folder / "well_monitoring",
            file_base="coso",
            production_period=PRODUCTION_PERIOD,
            shut_in_duration=SHUT_IN_DURATION,
            final_time=FINAL_TIME,
            production_well=well,
            num_bins_per_interval=NUM_BINS_PER_INTERVAL,
            # On a log axis, bins without slip are drawn at the smallest positive
            # rate and look like slip; symlog draws them at zero.
            symlog=True,
            title=f"{run_label}: fault moment rate and flux of {well}",
            out_path=folder / "figures" / f"slip_rate_and_flux_{well}.png",
        )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    logging.getLogger("pp_solvers.porepy_integration").setLevel(logging.WARNING)

    schedule, neumann_intervals, is_well_event = create_schedule()
    model_params = model_parameters(neumann_intervals)
    # Each stage has its own time stepper; the initialization reads only the start
    # time and the first time step of its time manager.
    init_model = initialize(
        model_params, build_time_stepper(schedule, is_well_event).time_manager
    )
    model_params = with_tuned_friction(model_params, init_model)
    record_run_config(model_params, schedule, neumann_intervals, is_well_event)
    time_stepper = build_time_stepper(schedule, is_well_event)
    model = prepare_main_run(model_params, init_model, time_stepper.time_manager)
    pp.ModelRunner(
        model,
        params={"prepare_simulation": False},
        nonlinear_solver=build_nonlinear_solver(increment_tolerance=1e-8),
        time_stepper=time_stepper,
    ).run()
    try:
        plot_results(OUTPUT_FOLDER)
    except Exception:
        # A failed plot must not cost the run; plot_results() can be called again.
        logger.exception("Plotting failed. The CSV files and the run are unaffected.")
