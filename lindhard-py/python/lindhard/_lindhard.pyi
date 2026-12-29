"""Type stubs for the compiled module ``lindhard._lindhard``."""

import os
from typing import Any, Mapping, Sequence

from typing_extensions import Self, final

import numpy as np
import numpy.typing as npt

__version__: str
__all__ = [
    "FATE_NAMES",
    "Beam",
    "Crystal",
    "DynamicRunResult",
    "ElectronRun",
    "ElectronRunResult",
    "Element",
    "EnergyHistogram",
    "Histogram",
    "InputError",
    "Layer",
    "LindhardError",
    "Material",
    "Physics",
    "Run",
    "RunError",
    "RunResult",
    "StoppingTable",
    "StoppingTableResult",
    "StoppingTableSeries",
    "Tally",
    "Target",
    "__version__",
    "area_dose",
    "exposure_dose",
    "exposure_direct",
    "exposure_dose_grid",
    "iso_contours",
    "read_damage_export",
]

FATE_NAMES: list[str]
"""Names of the codes in ``RunResult.ions["fate"]``: stopped, backscattered, transmitted, lateral."""

class LindhardError(Exception):
    """Base class of every exception raised by lindhard."""

class InputError(LindhardError, ValueError):
    """The configuration is malformed or has an invalid value."""

class RunError(LindhardError, RuntimeError):
    """The configuration was accepted but the run failed."""

@final
class Element:
    """One element of a material (give `symbol` or `z`, and one fraction kind)."""

    symbol: str | None
    z: int | None
    atom_fraction: float | None
    mass_fraction: float | None
    e_d_ev: float | None
    e_b_ev: float | None
    e_s_ev: float | None
    def __new__(
        cls,
        symbol: str | None = None,
        *,
        z: int | None = None,
        atom_fraction: float | None = None,
        mass_fraction: float | None = None,
        e_d_ev: float | None = None,
        e_b_ev: float | None = None,
        e_s_ev: float | None = None,
    ) -> Self: ...

@final
class Material:
    """Elements with fractions and a mass density (required for compounds)."""

    elements: list[Element]
    density_g_cm3: float | None
    name: str | None
    def __new__(
        cls,
        elements: Sequence[Element],
        density_g_cm3: float | None = None,
        name: str | None = None,
    ) -> Self: ...

@final
class Layer:
    """One finite layer: a material (name or `Material`) and a thickness in nm."""

    material: str | Material
    thickness_nm: float
    def __new__(cls, material: str | Material, thickness_nm: float) -> Self: ...

@final
class Target:
    """Finite layers front to back, then an optional semi-infinite substrate."""

    layers: list[Layer]
    substrate: str | Material | None
    def __new__(
        cls,
        layers: Sequence[Layer] | None = None,
        substrate: str | Material | None = None,
    ) -> Self: ...

@final
class Beam:
    """The incident beam.

    ``divergence_model`` is ``"gaussian"`` (``divergence_deg`` is the standard
    deviation per plane) or ``"uniform-cone"`` (``divergence_deg`` is the cone
    half-angle); both in degrees. ``None``: no divergence.
    """

    ion: str
    energy_ev: float
    mass_amu: float | None
    tilt_deg: float
    azimuth_deg: float
    divergence_model: str | None
    divergence_deg: float | None
    def __new__(
        cls,
        ion: str,
        energy_ev: float,
        mass_amu: float | None = None,
        tilt_deg: float = 0.0,
        azimuth_deg: float = 0.0,
        divergence_model: str | None = None,
        divergence_deg: float | None = None,
    ) -> Self: ...

@final
class Physics:
    """Model choices and cutoffs (the `[physics]` table).

    Defaults: potential "zbl", stopping "lindhard-scharff", free_path "constant"
    (the extension cannot expose these string defaults as signature values).
    """

    primary_cutoff_ev: float
    recoil_cutoff_ev: float
    potential: str
    screening_length: str | None
    stopping: str
    free_path: str
    min_cm_angle_deg: float | None
    weak_collisions: int
    follow_recoils: bool
    primary_surface_binding_ev: float
    energies: dict[str, dict[str, float]]
    def __new__(
        cls,
        primary_cutoff_ev: float,
        recoil_cutoff_ev: float,
        *,
        potential: str = ...,
        screening_length: str | None = None,
        stopping: str = ...,
        free_path: str = ...,
        min_cm_angle_deg: float | None = None,
        weak_collisions: int = 0,
        follow_recoils: bool = True,
        primary_surface_binding_ev: float = 0.0,
        energies: Mapping[str, Mapping[str, float]] | None = None,
    ) -> Self: ...

@final
class Tally:
    """What the run records (the `[tally]` table); defaults are the CLI's."""

    depth_bin_nm: float
    depth_bins: int
    per_ion: bool
    lateral_bin_nm: float
    lateral_bins: int
    escape_energy_max_ev: float | None
    escape_energy_bins: int
    escape_polar_bins: int
    dual_pearson: bool
    def __new__(
        cls,
        depth_bin_nm: float | None = None,
        depth_bins: int | None = None,
        per_ion: bool | None = None,
        lateral_bin_nm: float | None = None,
        lateral_bins: int | None = None,
        escape_energy_max_ev: float | None = None,
        escape_energy_bins: int | None = None,
        escape_polar_bins: int | None = None,
        dual_pearson: bool | None = None,
    ) -> Self: ...

@final
class Crystal:
    """One cubic crystal filling some stack layers (a `[[crystal]]` entry).

    ``layers`` are stack indices (front layer first, the substrate last);
    ``preset`` is ``"Si"``, ``"Ge"``, ``"GaAs"`` or ``"3C-SiC"``; ``normal``
    is the surface plane ``(hkl)`` and ``reference`` a direction ``[uvw]`` in
    it, the zero of the beam azimuth. ``temperature_k`` turns on thermal
    vibration; ``debye_temperature_k`` is only valid with it.
    """

    layers: list[int]
    preset: str
    normal: list[int]
    reference: list[int]
    wafer_rotation_deg: float
    temperature_k: float | None
    debye_temperature_k: float | None
    p_max_nm: float | None
    q_max_nm: float | None
    search_length_nm: float | None
    def __new__(
        cls,
        layers: Sequence[int],
        preset: str,
        normal: Sequence[int],
        reference: Sequence[int],
        *,
        wafer_rotation_deg: float = 0.0,
        temperature_k: float | None = None,
        debye_temperature_k: float | None = None,
        p_max_nm: float | None = None,
        q_max_nm: float | None = None,
        search_length_nm: float | None = None,
    ) -> Self: ...

@final
class Histogram:
    """Counts over uniform bins with edges and per-ion densities."""

    @property
    def edges(self) -> npt.NDArray[np.float64]: ...
    @property
    def centers(self) -> npt.NDArray[np.float64]: ...
    @property
    def counts(self) -> npt.NDArray[np.uint64]: ...
    @property
    def density(self) -> npt.NDArray[np.float64]: ...
    @property
    def underflow(self) -> int: ...
    @property
    def overflow(self) -> int: ...
    @property
    def unit(self) -> str: ...
    def __len__(self) -> int: ...

@final
class EnergyHistogram:
    """Energy by depth: per-bin sums (eV, over all histories) and densities."""

    @property
    def edges(self) -> npt.NDArray[np.float64]: ...
    @property
    def centers(self) -> npt.NDArray[np.float64]: ...
    @property
    def energy(self) -> npt.NDArray[np.float64]: ...
    @property
    def density(self) -> npt.NDArray[np.float64]: ...
    @property
    def underflow(self) -> float: ...
    @property
    def overflow(self) -> float: ...
    def __len__(self) -> int: ...

def read_damage_export(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Read a damage-export file (format version 2) into a dict of NumPy
    arrays: grid, tallies, ``mass_kg`` (kg per voxel, NaN where unavailable)
    and ``provenance`` (``producer``, ``engine``, ``seed``,
    ``lindhard_version``, ``input_sha256``, ``format_version``). Raises
    ``InputError`` for version 1 files and unknown versions."""

@final
class RunResult:
    """The tallies of a finished run."""

    @property
    def histories(self) -> int: ...
    @property
    def depth(self) -> Histogram: ...
    @property
    def lateral_y(self) -> Histogram: ...
    @property
    def lateral_z(self) -> Histogram: ...
    @property
    def radial(self) -> Histogram: ...
    @property
    def vacancies(self) -> Histogram: ...
    @property
    def interstitials(self) -> Histogram: ...
    @property
    def replacements(self) -> Histogram: ...
    @property
    def damage_by_element(self) -> dict[int, dict[str, Any]] | None: ...
    @property
    def primary_knock_ons(self) -> Histogram | None: ...
    @property
    def energy_profile(self) -> dict[str, EnergyHistogram]: ...
    @property
    def energy_split(self) -> dict[str, EnergyHistogram]: ...
    @property
    def escapes(self) -> list[dict[str, Any]]: ...
    @property
    def ions(self) -> dict[str, npt.NDArray[Any]] | None: ...
    def damage_export(self) -> dict[str, Any] | None:
        """The ``[tally.voxel]`` tally in the damage-export layout (as
        ``read_damage_export``, including ``mass_kg``), or ``None``."""
    def summary(self) -> dict[str, Any]: ...
    def summary_json(self) -> str: ...
    def write(self, out_dir: str | os.PathLike[str]) -> None: ...

@final
class DynamicRunResult:
    """The fluence-step series and slab composition of a finished dynamic run.

    Lengths are in nm, ``fluence_cm2`` in ions/cm^2 and areal inventory in
    atoms/cm^2, as in the dynamic CSVs. Index 0 of every per-step array and of
    ``composition`` is step 0, the initial target.
    """

    @property
    def species(self) -> list[str]: ...
    @property
    def species_z(self) -> npt.NDArray[np.uint8]: ...
    @property
    def n_steps(self) -> int: ...
    @property
    def rejected_attempts(self) -> int: ...
    @property
    def steps(self) -> dict[str, npt.NDArray[Any]]:
        """Per-step arrays: ``step``, ``first_index``, ``ions``, ``ions_done``,
        ``attempts``, ``clamped``, ``removed_slabs``, ``n_slabs``, ``cum_*``
        counts (uint64); ``fluence_cm2``, ``max_change``, ``surface_nm``,
        ``thickness_nm``, ``sputter_yield`` (float64); and
        ``cum_sputtered_by_species`` of shape ``(n_steps, len(species))``."""
    @property
    def composition(self) -> list[dict[str, Any]]:
        """One dict per step: ``step`` (int), ``front_nm``, ``back_nm``,
        ``thickness_nm`` of shape ``(n_slabs,)`` and ``atoms_per_cm2``,
        ``fraction`` of shape ``(n_slabs, len(species))``. ``n_slabs`` can
        change between steps when erosion removes slabs."""
    def summary(self) -> dict[str, Any]: ...
    def summary_json(self) -> str: ...
    def write(self, out_dir: str | os.PathLike[str]) -> None: ...

@final
class Run:
    """A complete run description: the whole input document of the CLI."""

    base_dir: str | os.PathLike[str] | None
    beam: Beam
    target: Target
    physics: Physics
    tally: Tally
    materials: dict[str, Material]
    stopping_tables: list[str]
    crystal: list[Crystal]
    ions: int
    seed: int
    threads: int | None
    def __new__(
        cls,
        beam: Beam,
        target: Target,
        physics: Physics,
        ions: int,
        seed: int,
        *,
        threads: int | None = None,
        tally: Tally | None = None,
        materials: Mapping[str, Material] | None = None,
        stopping_tables: Sequence[str] | None = None,
        base_dir: str | os.PathLike[str] | None = None,
        crystal: Sequence[Crystal] | None = None,
    ) -> Self: ...
    @staticmethod
    def from_toml(text: str, base_dir: str | os.PathLike[str] | None = None) -> Run: ...
    @staticmethod
    def from_toml_file(path: str | os.PathLike[str]) -> Run: ...
    def to_toml(self) -> str: ...
    def validate(self) -> list[str]: ...
    def run(
        self,
        *,
        ions: int | None = None,
        seed: int | None = None,
        threads: int | None = None,
    ) -> RunResult: ...
    def run_dynamic(
        self,
        *,
        ions: int | None = None,
        seed: int | None = None,
        threads: int | None = None,
    ) -> DynamicRunResult: ...

@final
class StoppingTable:
    """A stopping-table input in the CLI's TOML schema."""

    base_dir: str | os.PathLike[str] | None
    @staticmethod
    def from_toml(
        text: str, base_dir: str | os.PathLike[str] | None = None
    ) -> StoppingTable: ...
    @staticmethod
    def from_toml_file(path: str | os.PathLike[str]) -> StoppingTable: ...
    def to_toml(self) -> str: ...
    def run(self) -> StoppingTableResult: ...

@final
class StoppingTableResult:
    """One stopping series per input pair, in CLI order."""

    @property
    def tables(self) -> tuple[StoppingTableSeries, ...]: ...
    @property
    def stopping_unit(self) -> str: ...
    @property
    def range_unit(self) -> str: ...
    def summary(self) -> dict[str, Any]: ...
    def write(self, out_dir: str | os.PathLike[str]) -> None: ...

@final
class StoppingTableSeries:
    """The numeric columns for one pair. Disabled ranges are None."""

    @property
    def ion(self) -> str: ...
    @property
    def target(self) -> str: ...
    @property
    def energy_ev(self) -> npt.NDArray[np.float64]: ...
    @property
    def electronic_stopping(self) -> npt.NDArray[np.float64]: ...
    @property
    def nuclear_stopping(self) -> npt.NDArray[np.float64]: ...
    @property
    def total_stopping(self) -> npt.NDArray[np.float64]: ...
    @property
    def csda_range(self) -> npt.NDArray[np.float64] | None: ...
    @property
    def csda_range_m(self) -> npt.NDArray[np.float64] | None: ...

@final
class ElectronRun:
    """An electron run: the whole input document of an electron ``lindhard run``.

    Read from the CLI's TOML schema (an ``[electron]`` table). Relative data
    paths resolve against ``base_dir`` (set by ``from_toml_file`` to the file's
    directory; the working directory if ``None``).
    """

    base_dir: str | os.PathLike[str] | None
    histories: int
    seed: int
    threads: int | None
    @staticmethod
    def from_toml(
        text: str, base_dir: str | os.PathLike[str] | None = None
    ) -> ElectronRun: ...
    @staticmethod
    def from_toml_file(path: str | os.PathLike[str]) -> ElectronRun: ...
    def to_toml(self) -> str: ...
    def validate(self) -> list[str]: ...
    def run(
        self,
        *,
        histories: int | None = None,
        seed: int | None = None,
        threads: int | None = None,
        table_cache: str | os.PathLike[str] | None = None,
    ) -> ElectronRunResult: ...

@final
class ElectronRunResult:
    """The tallies of a finished electron run."""

    @property
    def histories(self) -> int: ...
    @property
    def escape_spectra(self) -> dict[str, dict[str, Histogram]]:
        """``{"front": {...}, "back": {...}}``, each with ``energy`` (eV),
        ``polar_slow`` and ``polar_fast`` (degrees from the outward normal)."""
    @property
    def cartesian(self) -> dict[str, Any] | None:
        """``x_edges_nm``, ``y_edges_nm``, ``z_edges_nm``; ``energy_ev`` and
        ``ev_per_primary_per_nm3`` of shape ``(nx, ny, nz)``; ``outside_ev``.
        ``None`` if the grid is not configured."""
    @property
    def cylindrical(self) -> dict[str, Any] | None:
        """``r_edges_nm``, ``depth_edges_nm``; ``energy_ev`` and
        ``ev_per_primary_per_nm3`` of shape ``(nr, ndepth)``; ``outside_ev``.
        ``None`` if the grid is not configured."""
    @property
    def layer_dose(self) -> list[dict[str, Any]] | None:
        """Per layer: ``index``, ``name``, ``thickness_m``, ``areal_mass_kg_m2``,
        ``energy_ev`` and ``dose_gy_m2`` (``(mean, std_err)`` per primary; the
        dose is per unit incident fluence and ``None`` for a semi-infinite
        layer). ``None`` without ``[electron.tally.dose]``."""
    @property
    def depth_dose(self) -> dict[str, Any] | None:
        """``x_edges_nm``, ``layer``, ``energy_ev``, ``ev_per_nm``,
        ``dose_gy_m2`` (each with ``_std_err``) and ``outside_ev``, or ``None``."""
    @property
    def transmission(self) -> list[dict[str, Any]] | None:
        """Interface crossings, four per interface (forward/back, primary/
        secondary), or ``None``."""
    @property
    def charge_cartesian(self) -> dict[str, Any] | None:
        """``x_edges_nm``, ``y_edges_nm``, ``z_edges_nm``; ``stopped_primary``,
        ``stopped_secondary``, ``created_by_primary``, ``created_by_secondary``,
        ``net``, ``net_per_primary`` and ``net_per_primary_se`` of shape
        ``(nx, ny, nz)``. ``None`` if the grid is not configured."""
    @property
    def charge_cylindrical(self) -> dict[str, Any] | None:
        """``r_edges_nm``, ``depth_edges_nm`` and the arrays of
        ``charge_cartesian`` of shape ``(nr, ndepth)``, or ``None``."""
    @property
    def psf(self) -> dict[str, Any] | None:
        """In metres: ``r_edges_m``, ``r_center_m``, ``area_m2``,
        ``energy_ev``, ``std_err_ev``, ``density_ev_per_m2``,
        ``density_std_err_ev_per_m2``, ``fits`` (per model: ``model_ev``,
        ``normalized_residual`` (NaN for excluded bins), ``parameters``,
        ``chi2``, ``dof``, ``reduced_chi2``, ``converged``, ``iterations``)
        and ``fit_errors``. ``None`` without ``[electron.tally.psf]``."""
    @property
    def exposure_histogram(self) -> list[dict[str, Any]] | None:
        """Per volume: ``volume``, ``lo_ev``, ``hi_ev``, ``count`` and
        ``fraction``; entry 0 is ``X = 0``. ``None`` without
        ``[electron.tally.exposure]``."""
    def write(self, dir: str | os.PathLike[str]) -> None:
        """Write the files of ``lindhard run`` into ``dir``."""
    def damage_export(self) -> dict[str, Any] | None:
        """The ``[electron.tally.voxel]`` tally in the damage-export layout
        (as ``read_damage_export``, including ``mass_kg``), or ``None``
        without the table."""
    def summary(self) -> dict[str, Any]: ...
    def summary_json(self) -> str: ...


def exposure_dose(
    shots: str | npt.NDArray[np.float64],
    x_m: npt.NDArray[np.float64],
    y_m: npt.NDArray[np.float64],
    *,
    total_ev: float,
    alpha_m: float,
    beta_m: float,
    eta: float,
    gamma_m: float | None = None,
    nu: float | None = None,
    blur_m: float = 0.0,
    subsamples: int = 16,
    threads: int | None = None,
) -> npt.NDArray[np.float64]:
    """Dose (eV/m^2) at the points ``(x_m[i], y_m[i])`` of a shot list.

    ``shots`` is a CSV string or an ``(n, 3)`` array of ``x_m, y_m, weight``.
    """

def exposure_dose_grid(
    shots: str | npt.NDArray[np.float64],
    x0_m: float,
    y0_m: float,
    dx_m: float,
    dy_m: float,
    nx: int,
    ny: int,
    *,
    total_ev: float,
    alpha_m: float,
    beta_m: float,
    eta: float,
    gamma_m: float | None = None,
    nu: float | None = None,
    blur_m: float = 0.0,
    subsamples: int = 16,
    threads: int | None = None,
) -> npt.NDArray[np.float64]:
    """Dose (eV/m^2) on a grid, shape ``(ny, nx)``."""

def exposure_direct(
    shots: str | npt.NDArray[np.float64],
    run: ElectronRun,
    x0_m: float,
    y0_m: float,
    dx_m: float,
    dy_m: float,
    nx: int,
    ny: int,
    *,
    total_ev: float,
    alpha_m: float,
    beta_m: float,
    eta: float,
    slab_hi_m: float,
    histories_per_shot: int,
    gamma_m: float | None = None,
    nu: float | None = None,
    blur_m: float = 0.0,
    subsamples: int = 16,
    replicas: int = 8,
    seed: int = 1,
    slab_lo_m: float = 0.0,
    tolerance_sigmas: float = 5.0,
    conv_rel_err: float = 0.0,
    floor_fraction: float = 0.01,
    threads: int | None = None,
) -> dict[str, npt.NDArray[np.float64] | npt.NDArray[np.bool_]]:
    """Direct Monte Carlo exposure compared with the convolution (``(ny, nx)`` arrays)."""

def area_dose(
    *,
    total_ev: float,
    alpha_m: float,
    beta_m: float,
    eta: float,
    gamma_m: float | None = None,
    nu: float | None = None,
    weight_per_m2: float = 1.0,
) -> dict[str, float]:
    """Large-area dose: total, forward-only and long-range (backscatter) parts."""

def iso_contours(
    dose: npt.NDArray[np.float64],
    x0_m: float,
    y0_m: float,
    dx_m: float,
    dy_m: float,
    threshold: float,
) -> list[dict[str, Any]]:
    """Iso-dose contours with ``points``, ``closed``, ``area_m2``, ``centroid_m``."""
