//! Sparse 3D voxel tallies of implanted atoms, damage and deposited energy,
//! with CSV and VTK export.
//!
//! [`VoxelTally`] implements [`BcaTally`]. It bins events by position on its
//! own regular grid ([`VoxelTallyGrid`]), so it works with any
//! [`crate::geometry::Geometry`] (a [`crate::geometry::VoxelGrid`], a mesh or
//! a CSG solid), not only with a voxel grid; use
//! [`VoxelTallyGrid::from_voxel_grid`] to tally on the voxels of a grid
//! target. Build one prototype with [`VoxelTally::new`], hand clones to
//! [`crate::ion::bca::Bca::run`], and turn the merged tally into a plain-data
//! [`VoxelReport`] with [`VoxelTally::report`].
//!
//! Units: positions and lengths in metres, energies in eV. `x` is the depth.
//!
//! # What is tallied per voxel
//!
//! * `implanted`: beam particles that came to rest in the voxel (the voxel
//!   counterpart of [`crate::tally::ion::RangeReport::stopped`]).
//! * `displacements`: target atoms displaced in the voxel, counted where the
//!   recoil is created (transfer above `E_d`), the simulated cascade count of
//!   [`crate::tally::ion::CascadeDefects::displacements`]. This is the
//!   damage measure of the tally. The NRT / Kinchin-Pease model estimate
//!   ([`crate::ion::damage`]) needs a per-material Lindhard partition and is
//!   not tallied per voxel; the two are never conflated (see
//!   [`crate::ion::damage`] for the convention and its sources, Norgett,
//!   Robinson and Torrens, Nucl. Eng. Des. 33 (1975) 50, and Lindhard et al.,
//!   Mat. Fys. Medd. Dan. Vid. Selsk. 33 (1963) no. 10).
//! * Per-element defects, when the tally knows the species of the run (see
//!   [`VoxelTally::with_species`]): for every species index of the engine
//!   ([`crate::ion::bca::Bca::species_z`]), the `vacancies` at the
//!   displacement site, the `interstitials` where a displaced atom came to
//!   rest without filling a site, and the `replacements`. These use the
//!   definitions of [`crate::tally::ion::CascadeDefects`] and its
//!   replacement rule (one shared implementation), so summed over voxels
//!   (and [`VoxelReport::outside`]) and species they equal that struct's
//!   totals exactly. A replacement is attributed to the species of the atom
//!   it replaced, at the site of that atom, so `vacancies = displacements -
//!   replacements` holds per species and voxel. Beam particles are not
//!   interstitials here (they are `implanted`).
//! * Deposited energy, split by channel so each can be checked against the
//!   engine's [`crate::ion::bca::EnergyBudget`]:
//!   `electronic_ev` (nonlocal and local electronic loss),
//!   `lattice_ev` (nuclear energy left in the lattice: subthreshold and weak
//!   transfers and the binding energy of displaced atoms) and `rest_ev` (the
//!   kinetic energy of a particle when it stops below its cutoff).
//!   [`VoxelCell::deposited_ev`] is their sum. The work done against the
//!   planar surface barrier and the energy carried out of the target are not
//!   deposited in any voxel and are not tallied here.
//!
//! The nonlocal electronic loss of a free flight is spread uniformly along
//! the straight segment (the engine's convention, see
//! [`crate::ion::bca::BcaTally::electronic`]), so a segment that crosses
//! voxel faces is split between the voxels in proportion to the length in
//! each. Everything else is a point event and goes to the voxel containing
//! it. Voxels own the half-open box `[o + i h, o + (i + 1) h)` on each axis;
//! events outside the grid are summed in [`VoxelReport::outside`].
//!
//! # Sparse storage
//!
//! Only voxels that received an event are stored, in a `BTreeMap` keyed on the
//! flat index `i + nx (j + ny k)`, so empty voxels cost no memory and
//! iteration, merging and export follow one fixed order.
//!
//! # Determinism
//!
//! Counts are integers and energies are `f64` sums, merged voxel by voxel in
//! the order [`crate::rng::run_particles`] calls `merge` (chunk order). For a
//! fixed `chunk_size` the result is bit-identical at any thread count
//! (`lindhard/tests/voxel_tally.rs`).
//!
//! # Export formats
//!
//! [`VoxelReport::write_csv`] writes one row per occupied voxel after a
//! `# key = value` header that carries the grid, so the file reads back
//! ([`VoxelReport::read_csv`]) exactly: floats are written in the shortest
//! form that parses back to the same bits. [`VoxelReport::write_vtk`] writes
//! a legacy ASCII VTK 3.0 `UNSTRUCTURED_GRID` of `VTK_VOXEL` cells, one per
//! occupied voxel (so the file is as sparse as the tally), with the tallies
//! as cell scalars; format: Kitware, *The VTK User's Guide*, 11th ed. (2006),
//! "VTK File Formats". The VTK file does not carry the `outside` sums.
//! A tally built with [`VoxelTally::with_species`] writes format version 2:
//! the species are named in the header and each adds `vacancies`,
//! `interstitials` and `replacements` columns (scalars). A tally without
//! species writes version 1 exactly as before, and both readers accept both
//! versions.
//! [`VoxelReport::read_vtk`] reads back what `write_vtk` writes.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::ion::ReplacementTracker;
use crate::geometry::{Geometry, VoxelGrid};
use crate::ion::bca::{BcaTally, ElectronicChannel, Face, LatticeDeposit, Particle};

mod csv;
mod vtk;

pub use csv::{ExportProvenance, EXPORT_BANNER, EXPORT_FORMAT_VERSION, EXPORT_PRODUCER};

/// Errors from building a [`VoxelTallyGrid`] or reading an exported file.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum VoxelTallyError {
    /// A grid dimension was zero.
    #[error("voxel tally grid dimension on axis {axis} is zero")]
    ZeroDimension {
        /// Axis (0 = x, 1 = y, 2 = z).
        axis: usize,
    },
    /// A spacing was zero, negative or not finite.
    #[error(
        "voxel tally spacing {spacing_m} m on axis {axis} is invalid: must be finite and positive"
    )]
    InvalidSpacing {
        /// Axis (0 = x, 1 = y, 2 = z).
        axis: usize,
        /// Offending value.
        spacing_m: f64,
    },
    /// An origin coordinate was not finite.
    #[error("voxel tally origin {origin_m} m on axis {axis} is not finite")]
    InvalidOrigin {
        /// Axis (0 = x, 1 = y, 2 = z).
        axis: usize,
        /// Offending value.
        origin_m: f64,
    },
    /// The number of voxels does not fit in `u64`.
    #[error("voxel tally dimensions {dims:?} overflow the voxel count")]
    TooManyVoxels {
        /// Requested dimensions.
        dims: [usize; 3],
    },
    /// The target geometry cannot give the volume of each material in a box
    /// (a mesh or CSG target), so no per-voxel mass is available.
    #[error(
        "per-voxel mass is not available for this geometry (mesh and CSG targets are unsupported)"
    )]
    MassUnsupported,
    /// An exported file could not be read. `line` is 1-based.
    #[error("voxel tally parse error (line {line}): {message}")]
    Parse {
        /// Line number in the file.
        line: usize,
        /// What was wrong.
        message: String,
    },
}

pub(super) fn parse_err(line: usize, message: impl Into<String>) -> VoxelTallyError {
    VoxelTallyError::Parse {
        line,
        message: message.into(),
    }
}

/// The regular grid a [`VoxelTally`] bins on: `dims` voxels of edge
/// `spacing_m` starting at `origin_m`. Voxel `(i, j, k)` has the flat index
/// `i + nx (j + ny k)` (x fastest, as in [`VoxelGrid`]).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct VoxelTallyGrid {
    origin_m: [f64; 3],
    spacing_m: [f64; 3],
    dims: [usize; 3],
}

impl VoxelTallyGrid {
    /// A grid of `dims` voxels of edge lengths `spacing_m` whose lowest corner
    /// is `origin_m`. Every dimension must be nonzero, every spacing finite
    /// and positive, the origin finite, and the voxel count must fit in `u64`.
    pub fn new(
        origin_m: [f64; 3],
        spacing_m: [f64; 3],
        dims: [usize; 3],
    ) -> Result<Self, VoxelTallyError> {
        for axis in 0..3 {
            if dims[axis] == 0 {
                return Err(VoxelTallyError::ZeroDimension { axis });
            }
            let h = spacing_m[axis];
            if !(h.is_finite() && h > 0.0) {
                return Err(VoxelTallyError::InvalidSpacing { axis, spacing_m: h });
            }
            if !origin_m[axis].is_finite() {
                return Err(VoxelTallyError::InvalidOrigin {
                    axis,
                    origin_m: origin_m[axis],
                });
            }
        }
        (dims[0] as u64)
            .checked_mul(dims[1] as u64)
            .and_then(|v| v.checked_mul(dims[2] as u64))
            .ok_or(VoxelTallyError::TooManyVoxels { dims })?;
        Ok(Self {
            origin_m,
            spacing_m,
            dims,
        })
    }

    /// The grid of the voxels of `grid` (origin at the corner of the front
    /// face), so a tally voxel is a target voxel.
    pub fn from_voxel_grid(grid: &VoxelGrid) -> Self {
        Self {
            origin_m: [0.0; 3],
            spacing_m: grid.spacing_m(),
            dims: grid.dims(),
        }
    }

    /// Lowest corner `[x, y, z]`, m.
    pub fn origin_m(&self) -> [f64; 3] {
        self.origin_m
    }

    /// Voxel edge lengths `[hx, hy, hz]`, m.
    pub fn spacing_m(&self) -> [f64; 3] {
        self.spacing_m
    }

    /// Voxels per axis `[nx, ny, nz]`.
    pub fn dims(&self) -> [usize; 3] {
        self.dims
    }

    /// Total number of voxels `nx ny nz`.
    pub fn n_voxels(&self) -> u64 {
        self.dims.iter().map(|&n| n as u64).product()
    }

    /// The voxel `[i, j, k]` containing `pos`, or `None` outside the grid
    /// (or for a non-finite position). Voxels are half-open, so a point on an
    /// interior face belongs to the voxel with the higher index and a point
    /// on the far end of the grid is outside.
    pub fn locate(&self, pos: [f64; 3]) -> Option<[usize; 3]> {
        let mut ijk = [0usize; 3];
        for a in 0..3 {
            let s = ((pos[a] - self.origin_m[a]) / self.spacing_m[a]).floor();
            if !(s >= 0.0 && s < self.dims[a] as f64) {
                return None;
            }
            ijk[a] = s as usize;
        }
        Some(ijk)
    }

    /// Flat index `i + nx (j + ny k)` of voxel `ijk`.
    pub fn flat_index(&self, ijk: [usize; 3]) -> u64 {
        ijk[0] as u64 + self.dims[0] as u64 * (ijk[1] as u64 + self.dims[1] as u64 * ijk[2] as u64)
    }

    /// The voxel `[i, j, k]` of flat index `flat` (the inverse of
    /// [`Self::flat_index`]).
    pub fn unflatten(&self, flat: u64) -> [usize; 3] {
        let nx = self.dims[0] as u64;
        let ny = self.dims[1] as u64;
        [
            (flat % nx) as usize,
            ((flat / nx) % ny) as usize,
            (flat / (nx * ny)) as usize,
        ]
    }

    /// Lowest corner of voxel `ijk`, m.
    pub fn corner_m(&self, ijk: [usize; 3]) -> [f64; 3] {
        std::array::from_fn(|a| self.origin_m[a] + ijk[a] as f64 * self.spacing_m[a])
    }

    /// Centre of voxel `ijk`, m.
    pub fn center_m(&self, ijk: [usize; 3]) -> [f64; 3] {
        std::array::from_fn(|a| self.origin_m[a] + (ijk[a] as f64 + 0.5) * self.spacing_m[a])
    }
}

/// Defects of one species in one voxel (or summed), as defined by
/// [`crate::tally::ion::CascadeDefects`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct SpeciesDefects {
    /// Atoms displaced here and not replaced.
    pub vacancies: u64,
    /// Displaced atoms that came to rest here and did not fill a site.
    pub interstitials: u64,
    /// Replacement events here.
    pub replacements: u64,
}

impl SpeciesDefects {
    /// Field-wise sum.
    pub fn add(&mut self, o: &SpeciesDefects) {
        self.vacancies += o.vacancies;
        self.interstitials += o.interstitials;
        self.replacements += o.replacements;
    }
}

/// Raw per-species counts; `vacancies = displacements - replacements`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
struct DefectAcc {
    displacements: u64,
    replacements: u64,
    interstitials: u64,
}

impl DefectAcc {
    fn add(&mut self, o: &DefectAcc) {
        self.displacements += o.displacements;
        self.replacements += o.replacements;
        self.interstitials += o.interstitials;
    }

    fn report(&self) -> SpeciesDefects {
        SpeciesDefects {
            vacancies: self.displacements - self.replacements,
            interstitials: self.interstitials,
            replacements: self.replacements,
        }
    }
}

fn report_defects(acc: &[DefectAcc]) -> Vec<SpeciesDefects> {
    acc.iter().map(DefectAcc::report).collect()
}

/// The tallies of one voxel (or of the whole grid, for totals).
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct VoxelCell {
    /// Beam particles that came to rest here.
    pub implanted: u64,
    /// Target atoms displaced here (recoils created).
    pub displacements: u64,
    /// Electronic energy loss deposited here, eV.
    pub electronic_ev: f64,
    /// Nuclear energy left in the lattice here, eV.
    pub lattice_ev: f64,
    /// Kinetic energy of particles that stopped here, eV.
    pub rest_ev: f64,
}

impl VoxelCell {
    /// Energy deposited in the target: `electronic_ev + lattice_ev +
    /// rest_ev`, eV.
    pub fn deposited_ev(&self) -> f64 {
        self.electronic_ev + self.lattice_ev + self.rest_ev
    }

    /// Field-wise sum.
    pub fn add(&mut self, o: &VoxelCell) {
        self.implanted += o.implanted;
        self.displacements += o.displacements;
        self.electronic_ev += o.electronic_ev;
        self.lattice_ev += o.lattice_ev;
        self.rest_ev += o.rest_ev;
    }
}

/// A sparse voxel tally; see the [module docs](self).
#[derive(Debug, Clone)]
pub struct VoxelTally {
    grid: VoxelTallyGrid,
    histories: u64,
    cells: BTreeMap<u64, VoxelCell>,
    outside: VoxelCell,
    /// `Z` of each species index; empty when defects are not tallied.
    species_z: Vec<u8>,
    /// Per-species defects of the voxels that have any (a subset of `cells`).
    defects: BTreeMap<u64, Vec<DefectAcc>>,
    outside_defects: Vec<DefectAcc>,
    tracker: ReplacementTracker,
    /// Scratch for splitting a flight segment (not merged).
    cuts: Vec<f64>,
}

impl VoxelTally {
    /// An empty tally on `grid`.
    pub fn new(grid: VoxelTallyGrid) -> Self {
        Self {
            grid,
            histories: 0,
            cells: BTreeMap::new(),
            outside: VoxelCell::default(),
            species_z: Vec::new(),
            defects: BTreeMap::new(),
            outside_defects: Vec::new(),
            tracker: ReplacementTracker::default(),
            cuts: Vec::new(),
        }
    }

    /// Also tally vacancies, interstitials and replacements per species.
    /// `species_z` is [`crate::ion::bca::Bca::species_z`] of the run: entry
    /// `s` is the atomic number of species index `s`.
    pub fn with_species(mut self, species_z: &[u8]) -> Self {
        self.species_z = species_z.to_vec();
        self.outside_defects = vec![DefectAcc::default(); species_z.len()];
        self
    }

    /// The species `Z` this tally keeps defects for (empty: none).
    pub fn species_z(&self) -> &[u8] {
        &self.species_z
    }

    fn defect_at(&mut self, pos: [f64; 3], species: usize) -> &mut DefectAcc {
        let n = self.species_z.len();
        match self.grid.locate(pos) {
            Some(ijk) => &mut self
                .defects
                .entry(self.grid.flat_index(ijk))
                .or_insert_with(|| vec![DefectAcc::default(); n])[species],
            None => &mut self.outside_defects[species],
        }
    }

    /// The grid this tally bins on.
    pub fn grid(&self) -> &VoxelTallyGrid {
        &self.grid
    }

    /// Number of stored (occupied) voxels.
    pub fn occupied(&self) -> usize {
        self.cells.len()
    }

    fn cell_at(&mut self, pos: [f64; 3]) -> &mut VoxelCell {
        match self.grid.locate(pos) {
            Some(ijk) => self.cells.entry(self.grid.flat_index(ijk)).or_default(),
            None => &mut self.outside,
        }
    }

    /// Spread `energy_ev` uniformly along the straight segment `from..to`,
    /// adding each voxel's share with `add`.
    fn spread(
        &mut self,
        from: [f64; 3],
        to: [f64; 3],
        energy_ev: f64,
        add: fn(&mut VoxelCell, f64),
    ) {
        let (a, b) = (self.grid.locate(from), self.grid.locate(to));
        if a.is_some() && a == b {
            add(self.cell_at(from), energy_ev);
            return;
        }
        // Fractions of the segment at which it crosses a voxel face, with
        // faces clamped to the grid (beyond it everything is "outside").
        let mut cuts = std::mem::take(&mut self.cuts);
        cuts.clear();
        cuts.push(0.0);
        for ax in 0..3 {
            let h = self.grid.spacing_m[ax];
            let f0 = (from[ax] - self.grid.origin_m[ax]) / h;
            let f1 = (to[ax] - self.grid.origin_m[ax]) / h;
            if !(f0.is_finite() && f1.is_finite()) || f0 == f1 {
                continue;
            }
            let n = self.grid.dims[ax] as f64;
            let first = (f0.min(f1).floor() + 1.0).max(0.0);
            let last = (f0.max(f1).ceil() - 1.0).min(n);
            let mut k = first;
            while k <= last {
                let t = (k - f0) / (f1 - f0);
                if t > 0.0 && t < 1.0 {
                    cuts.push(t);
                }
                k += 1.0;
            }
        }
        cuts.push(1.0);
        cuts.sort_by(f64::total_cmp);
        for w in cuts.windows(2) {
            let (t0, t1) = (w[0], w[1]);
            if t1 > t0 {
                let tm = 0.5 * (t0 + t1);
                let mid = std::array::from_fn(|i| from[i] + tm * (to[i] - from[i]));
                add(self.cell_at(mid), energy_ev * (t1 - t0));
            }
        }
        self.cuts = cuts;
    }

    /// The merged tally as plain data: occupied voxels in flat-index order.
    pub fn report(&self) -> VoxelReport {
        let n = self.species_z.len();
        VoxelReport {
            grid: self.grid,
            histories: self.histories,
            voxels: self
                .cells
                .iter()
                .map(|(&flat, &cell)| VoxelRecord {
                    index: self.grid.unflatten(flat),
                    cell,
                    mass_kg: None,
                    defects: match self.defects.get(&flat) {
                        Some(acc) => report_defects(acc),
                        None => vec![SpeciesDefects::default(); n],
                    },
                })
                .collect(),
            outside: self.outside,
            species_z: self.species_z.clone(),
            outside_defects: report_defects(&self.outside_defects),
        }
    }
}

impl BcaTally for VoxelTally {
    fn electronic(
        &mut self,
        p: &Particle,
        from: [f64; 3],
        channel: ElectronicChannel,
        energy_ev: f64,
    ) {
        let add = |c: &mut VoxelCell, e: f64| c.electronic_ev += e;
        match channel {
            ElectronicChannel::NonLocal => self.spread(from, p.pos, energy_ev, add),
            ElectronicChannel::Local => add(self.cell_at(p.pos), energy_ev),
        }
    }

    fn begin_history(&mut self, _index: u64) {
        self.tracker.clear();
    }

    fn lattice(
        &mut self,
        at: [f64; 3],
        _layer: usize,
        kind: LatticeDeposit,
        energy_ev: f64,
        _generation: u32,
    ) {
        if kind == LatticeDeposit::Subthreshold {
            self.tracker.clear();
        }
        self.cell_at(at).lattice_ev += energy_ev;
    }

    fn recoil(&mut self, r: &Particle) {
        self.cell_at(r.pos).displacements += 1;
        self.tracker.recoil(r);
        if !self.species_z.is_empty() {
            self.defect_at(r.pos, r.species).displacements += 1;
        }
    }

    fn stopped(&mut self, p: &Particle) {
        let primary = p.is_primary();
        let replaced = self.tracker.stopped(p);
        if !self.species_z.is_empty() {
            if let Some(species) = replaced {
                self.defect_at(p.pos, species).replacements += 1;
            } else if !primary {
                self.defect_at(p.pos, p.species).interstitials += 1;
            }
        }
        let cell = self.cell_at(p.pos);
        cell.rest_ev += p.energy_ev;
        if primary {
            cell.implanted += 1;
        }
    }

    fn escaped(&mut self, _p: &Particle, _face: Face) {
        self.tracker.clear();
    }

    fn end_history(&mut self, _index: u64, _budget: &crate::ion::bca::EnergyBudget) {
        self.tracker.clear();
        self.histories += 1;
    }

    /// Voxel-by-voxel merge.
    ///
    /// # Panics
    /// If `other` was built on a different grid or for different species.
    fn merge(&mut self, o: Self) {
        assert!(
            self.grid == o.grid,
            "merging voxel tallies built on different grids"
        );
        assert!(
            self.species_z == o.species_z,
            "merging voxel tallies built for different species"
        );
        for (a, b) in self.outside_defects.iter_mut().zip(&o.outside_defects) {
            a.add(b);
        }
        for (flat, acc) in o.defects {
            let mine = self
                .defects
                .entry(flat)
                .or_insert_with(|| vec![DefectAcc::default(); acc.len()]);
            for (a, b) in mine.iter_mut().zip(&acc) {
                a.add(b);
            }
        }
        self.histories += o.histories;
        self.outside.add(&o.outside);
        for (flat, cell) in o.cells {
            self.cells.entry(flat).or_default().add(&cell);
        }
    }
}

/// One occupied voxel of a [`VoxelReport`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VoxelRecord {
    /// Voxel indices `[i, j, k]`.
    pub index: [usize; 3],
    /// Its tallies.
    pub cell: VoxelCell,
    /// Defects per species index (same length as [`VoxelReport::species_z`];
    /// empty when the tally had no species).
    #[serde(default)]
    pub defects: Vec<SpeciesDefects>,
    /// Target mass inside the voxel, kg, once set by
    /// [`VoxelReport::attach_masses`]; `None` until then. Written to and read
    /// from the damage-export file (`mass_kg` column, empty when `None`);
    /// not part of the standalone CSV and VTK exports.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_kg: Option<f64>,
}

/// A [`VoxelTally`] as plain data. Voxels are in increasing flat-index order
/// (`i + nx (j + ny k)`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VoxelReport {
    /// The grid the voxels refer to.
    pub grid: VoxelTallyGrid,
    /// Primary histories tallied.
    pub histories: u64,
    /// Occupied voxels.
    pub voxels: Vec<VoxelRecord>,
    /// Sum of the events outside the grid.
    pub outside: VoxelCell,
    /// Atomic number of each species index; empty when defects were not
    /// tallied ([`VoxelTally::with_species`]).
    #[serde(default)]
    pub species_z: Vec<u8>,
    /// Defects outside the grid, per species index.
    #[serde(default)]
    pub outside_defects: Vec<SpeciesDefects>,
}

impl VoxelReport {
    /// Mass, kg, of the target inside each occupied voxel (same order as
    /// [`Self::voxels`]): the volume of each material in the voxel times its
    /// [`crate::material::Material::mass_density`], summed over materials, so
    /// a voxel straddling two materials gets the volume-weighted mass. Only
    /// the part of the voxel inside the target counts, so a voxel partly
    /// outside has a smaller mass and one wholly outside has zero.
    ///
    /// # Errors
    /// [`VoxelTallyError::MassUnsupported`] if the geometry cannot supply
    /// material volumes in a box (a mesh or CSG target).
    pub fn voxel_masses_kg(&self, geometry: &dyn Geometry) -> Result<Vec<f64>, VoxelTallyError> {
        self.voxels
            .iter()
            .map(|v| {
                let lo = self.grid.corner_m(v.index);
                let h = self.grid.spacing_m();
                let hi = std::array::from_fn(|a| lo[a] + h[a]);
                let vols = geometry
                    .material_volumes_in_box(lo, hi)
                    .ok_or(VoxelTallyError::MassUnsupported)?;
                Ok(vols
                    .iter()
                    .enumerate()
                    .map(|(m, vol)| vol * geometry.material(m).mass_density())
                    .sum())
            })
            .collect()
    }

    /// Compute [`Self::voxel_masses_kg`] and store each in its record's
    /// [`VoxelRecord::mass_kg`]. Nothing is changed on error.
    ///
    /// # Errors
    /// As [`Self::voxel_masses_kg`].
    pub fn attach_masses(&mut self, geometry: &dyn Geometry) -> Result<(), VoxelTallyError> {
        let masses = self.voxel_masses_kg(geometry)?;
        for (v, m) in self.voxels.iter_mut().zip(masses) {
            v.mass_kg = Some(m);
        }
        Ok(())
    }

    /// Per-species defects summed over the occupied voxels (not including
    /// [`Self::outside_defects`]); empty without species.
    pub fn defect_totals(&self) -> Vec<SpeciesDefects> {
        let mut t = vec![SpeciesDefects::default(); self.species_z.len()];
        for v in &self.voxels {
            for (a, b) in t.iter_mut().zip(&v.defects) {
                a.add(b);
            }
        }
        t
    }

    /// Per-species defects over the grid and the outside.
    pub fn grand_defect_totals(&self) -> Vec<SpeciesDefects> {
        let mut t = self.defect_totals();
        for (a, b) in t.iter_mut().zip(&self.outside_defects) {
            a.add(b);
        }
        t
    }

    /// Sum over the occupied voxels (not including [`Self::outside`]), added
    /// in flat-index order.
    pub fn totals(&self) -> VoxelCell {
        let mut t = VoxelCell::default();
        for v in &self.voxels {
            t.add(&v.cell);
        }
        t
    }

    /// Sum over the grid and the outside: everything the tally received.
    pub fn grand_totals(&self) -> VoxelCell {
        let mut t = self.totals();
        t.add(&self.outside);
        t
    }

    /// Per-slab sums along `axis` (0 = x): entry `n` adds every occupied
    /// voxel whose index on that axis is `n`. This is the laterally
    /// integrated profile, comparable to a 1D depth tally of the same bins.
    pub fn profile(&self, axis: usize) -> Vec<VoxelCell> {
        let mut out = vec![VoxelCell::default(); self.grid.dims[axis]];
        for v in &self.voxels {
            out[v.index[axis]].add(&v.cell);
        }
        out
    }
}
