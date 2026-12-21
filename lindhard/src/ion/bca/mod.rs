//! Amorphous binary-collision-approximation (BCA) transport in a layered or
//! voxelised target, with full recoil cascades.
//!
//! # Model
//!
//! The target is any [`Geometry`]: a [`Stack`](crate::geometry::Stack) of
//! layers or a [`VoxelGrid`](crate::geometry::VoxelGrid), whose regions are
//! homogeneous, structureless (amorphous). A particle alternates straight
//! free flights and binary elastic collisions with target atoms, losing
//! energy continuously to electrons along each flight. This is the
//! amorphous-target BCA of J. P. Biersack and L. G. Haggmark, Nucl. Instrum.
//! Methods 174 (1980) 257 (TRIM), within the general BCA framework of M. T.
//! Robinson and I. M. Torrens, Phys. Rev. B 9 (1974) 5008 and the treatment
//! in W. Eckstein, *Computer Simulation of Ion-Solid Interactions*
//! (Springer, 1991). Everything here is implemented from those
//! publications; no code from the Tier B/C programs named in
//! `CONTRIBUTING.md` was consulted.
//!
//! One history:
//!
//! 1. The primary enters at the geometry's entry point (the origin of the
//!    front face of a stack; the centre of the front face of a voxel grid
//!    unless [`Bca::with_entry_point`] chooses another) with the beam's
//!    direction.
//! 2. **Free flight** of length `tau * lambda` ([`MeanFreePath`]), with the
//!    electronic loss `N S_e(E) s` taken at the energy at the start of the
//!    segment (Bragg additivity over the layer composition,
//!    [`crate::ion::stopping::bragg`]).
//! 3. **Collision** with a partner drawn by stoichiometry, at impact parameter
//!    `p = p_max sqrt(R)` (uniform over the disc of radius `p_max`) and a
//!    uniform azimuth. The centre-of-mass angle comes from the
//!    [`ScatteringTable`]; lab angles and the transfer `T` from
//!    [`kinematics`].
//! 4. **Recoil**: if `T > E_d` (the partner's displacement energy) the atom is
//!    displaced with energy `T - E_b` (the lattice binding `E_b` stays in the
//!    lattice). Otherwise `T` stays in the lattice at the site. This is the
//!    displacement criterion of Biersack and Haggmark (1980) and Eckstein
//!    (1991). Displaced atoms are followed in turn as full cascades
//!    ([`BcaConfig::follow_recoils`]), from an explicit stack (no recursion),
//!    and draw from the same per-history random stream, so the stream is
//!    keyed on the primary index only and results do not depend on the thread
//!    count.
//! 5. A particle stops when its energy falls below its **cutoff**
//!    ([`BcaConfig::primary_cutoff_ev`], [`BcaConfig::recoil_cutoff_ev`]),
//!    or leaves through the front or back face if it can overcome the planar
//!    surface barrier ([`kinematics::refract_out`]); otherwise it is reflected
//!    specularly back into the target.
//!
//! # Free-path convention and layer boundaries
//!
//! [`Particle::layer`] is the particle's *region* in the geometry: the layer
//! index in a stack, the flat voxel index in a voxel grid. Material data
//! (scattering, stopping, energies) is cached per material, shared by all
//! voxels of that material. The surface barrier of an escaping atom uses the
//! `E_s` of the material it leaves from and the actual outward normal of the
//! face (see [`kinematics::refract_out_normal`]); a particle that cannot
//! escape is reflected specularly about that normal. Escapes through a
//! lateral face — a voxel-grid side wall, or a lateral face of a
//! `[[target.solids]]` CSG scene — are reported as [`Face::Side`] and
//! counted in [`EnergyBudget::lateral`], but are deliberately left out of
//! the face-escape spectra (see `docs/cli.md`, "Lateral escapes").
//! [`crate::tally::ion::IonTally`] describes any [`Geometry`] — a stack, a
//! CSG scene or a voxel grid — and the CLI tallies are built on it and
//! [`SummaryTally`]; [`crate::tally::voxel::VoxelTally`], which bins by
//! position on its own grid, remains the tally of choice for voxel runs.
//!
//! A flight is drawn as a dimensionless number of mean free paths `tau` and
//! converted to a length with the local `lambda`. When a flight reaches a
//! change of material (or a periodic wrap of a voxel grid) it is truncated
//! exactly there, the electronic loss for the truncated length is applied,
//! the material is switched, and the flight continues in the new region
//! with the **unused** part `tau - s/lambda` (the flight is not redrawn). A
//! voxel face between voxels of one material is not an event; the region a
//! flight ends in is still tracked ([`Geometry::flight`]), so the collision,
//! its tallies and its recoils carry the region of the collision site. The
//! collision happens in the material where the flight ends, with a partner
//! and `p_max` from that material. For exponential paths this is exact by
//! memorylessness; for the constant path it means a layer split of one
//! material changes nothing but floating-point rounding,
//! which the `split_layer_is_equivalent` test checks.
//!
//! # Weak collisions (optional)
//!
//! With the constant free path every flight ends in one collision with
//! `p <= p_max`, and the nuclear loss of collisions with `p > p_max` is
//! dropped, while the electronic loss of the flight is charged in full. At
//! cascade-tail energies (a few to tens of eV) the dropped part is large: for
//! Cu on Cu with the ZBL potential the disc `p <= p_max` carries 45 % of the
//! nuclear stopping cross section at 5 eV and 54 % at 10 eV, so the
//! electronic share of a cascade comes out far too high (issue #64; the level-1
//! check `damage.cascade_electronic_share` measures it).
//!
//! [`BcaConfig::weak_collisions`] `= K` adds the "weak" collisions of
//! W. Moller and W. Eckstein, *TRIDYN - Binary collision simulation of atomic
//! collisions and dynamic composition changes in solids*, report IPP 9/64,
//! Max-Planck-Institut fur Plasmaphysik, Garching (1988) (the long write-up
//! of Comput. Phys. Commun. 51 (1988) 355), read at
//! <https://pure.mpg.de/rest/items/item_2131703/component/file_2131702/content>.
//! Read only the report body, PDF pp. 1-47: never Appendix 1 (the TRIDYN
//! program listing, PDF pp. 48-86), which is Tier C (see `CONTRIBUTING.md`).
//! Quoted:
//!
//! * p. 14: "'weak' collisions might occur with more distant atoms which
//!   might contribute to energy loss and angular deflection. The present
//!   version allows up to three additional weak collisions with impact
//!   parameters larger than `p_max`, each of them representing one additional
//!   atomic volume", with eq. (9) replaced by eq. (26),
//!   `p_k^weak = p_max sqrt(k + r_p)`, `k = 1, 2, 3` (`r_p` uniform in
//!   `[0, 1)`): the `k`-th partner is uniform over the annulus between
//!   `p_max sqrt(k)` and `p_max sqrt(k + 1)`, of area `pi p_max^2`. Fig. 3
//!   (p. 11) draws the first-order partner at its own azimuth.
//! * p. 26: "the weak collision loop is entered which finally defines new
//!   directions after each of the simultaneous collisions. (Actually, the
//!   last passage of the weak collision loop represents the hard collision.)
//!   A primary recoil may be generated and stored for each hard collision."
//! * p. 35: the program sums the elastic energy transfers of the weak and
//!   hard collisions, and their local inelastic (Oen-Robinson) losses.
//! * Figs. 7 and 8, pp. 29-30 (flow charts of the projectile and cascade
//!   loops): inside the weak-collision loop, after the partner's species,
//!   azimuth and impact parameter are drawn, a "Target beyond Surf.?" test
//!   skips the passage when the partner would lie outside the target; and
//!   "Elastic Energy Loss" is applied once, after the loop.
//!
//! So each collision step here is: the `K` weak collisions, `k = 1..K`, each
//! with a partner drawn by stoichiometry, `p = p_max sqrt(k + R)` and a
//! uniform azimuth, then the hard collision with `p = p_max sqrt(R)`. Each
//! deflects the particle and takes its transfer `T`; under
//! [`ElectronicLoss::EquipartitionLsOr`] each also takes its Oen-Robinson
//! local loss, so the local half is sampled out to `p_max sqrt(K + 1)`. A weak
//! collision never makes a recoil: its `T` stays in the lattice at the site
//! ([`LatticeDeposit::Weak`], counted in [`EnergyBudget::lattice`]). Random
//! draws per weak collision: partner, `R`, azimuth, in that order and before
//! the hard collision's, so `K = 0` draws exactly what the engine drew before
//! the option existed and reproduces it bit for bit.
//!
//! **Surface test.** As in Figs. 7 and 8, a weak collision whose partner would
//! lie in front of the front surface (in vacuum) is skipped; its draws are
//! still made. The partner sits at distance `p` from the path on the side
//! opposite to the deflection (where a hard collision sends its recoil). In
//! TRIDYN the test also covers the hard collision (the loop's last passage);
//! here it does not, because that would change the engine without weak
//! collisions, which this option leaves untouched. Whether the hard
//! collision should be tested too is left as a separate model decision. The
//! back face of a finite target is not tested: the flow charts test "the
//! surface" only.
//!
//! **Deviation from TRIDYN: the energy of each collision.** The flow charts
//! apply the elastic loss once, after the loop, and p. 35 sums the
//! transfers, so in TRIDYN every collision of a step is evaluated at the
//! energy the step starts with. Here each is evaluated at the energy left
//! after the previous one (and in the direction after it), so no transfer
//! can exceed the particle's energy. Evaluated at the starting energy, the
//! summed transfers of a slow atom often exceed its energy, and the report
//! shows no rule for that case: for Ar 1 keV on Cu with `E_d = E_s` and
//! `K = 3`, 18 % of the binary collisions would need a clamp, about 200 eV per
//! ion in all, and the sputter yield would depend on how the clamp is
//! applied. Measured on that problem (20 000 ions, seed 1): 0.882 as here;
//! 0.875 with only the weak collisions at the starting energy (each transfer
//! clamped to the energy left, the hard collision at the energy left); 0.976
//! with every collision at the starting energy and each transfer clamped in
//! loop order. Since the clamp is not in the source, the sequential choice
//! is kept.
//!
//! With `K` weak collisions the nuclear loss per path is the stopping cross
//! section integrated to `p_max sqrt(K + 1)` instead of `p_max` (93 % of the
//! full value at 5 eV for Cu on Cu with `K = 3`). It is available with
//! [`MeanFreePath::Constant`] only (`p_max` is the constant-path radius);
//! [`MeanFreePath::EnergyDependent`] rejects it, since that convention drops
//! small-angle collisions by design.
//!
//! **Default 0**, because there is no single published convention: Biersack
//! and Haggmark (1980), whose constant free path this engine follows, use one
//! collision per flight; TRIDYN allows up to three (the report read does not
//! give a default); SDTrimSP, a TRIDYN descendant, defaults to two for
//! projectiles and two for recoils (`iwc`, `iwcr`: A. Mutzke et al.,
//! *SDTrimSP Version 6.00*, report IPP 2019-02 (2019), Table 13, p. 73,
//! "number of ring cylinders for weak simultaneous collisions"); and the
//! RustBCA manual documents `weak_collision_order` with a default of 0 (its
//! GitHub wiki, "Standalone Code: Input File"; manual only, Tier B).
//!
//! The option is not a free improvement, which is the other reason it is off
//! by default. It brings the electronic share of a cascade in line with the
//! Lindhard partition integral equation solved for the engine's own inputs
//! (level-1 rows `damage.cascade_electronic_share.*`: for Cu on Cu at 1 keV
//! about 0.79 without weak collisions and 0.35 with `K = 3`, against 0.38).
//! But a weak transfer stays in the lattice, and at a few eV it is a large
//! part of the energy (Cu on Cu at 5 eV, ZBL: on average 46, 25 and 13 % in
//! the first three annuli), so slow atoms near the surface stop sooner: the
//! Ar 1 keV on Cu sputter yield with `E_d = E_s` falls from 1.93 to 0.88 with
//! `K = 3` (0.66 without the surface test; `docs/validation.md`, level 2).
//! Use it for the energy partition (damage energy, electronic share); its
//! effect on yields is large and has not been checked against measured
//! yields.
//!
//! # Energy bookkeeping
//!
//! Every energy change is subtracted from the particle and added to exactly
//! one field of an [`EnergyBudget`], so each history conserves energy up to
//! rounding (`EnergyBudget::residual`). Electronic losses larger than the
//! particle's energy are clamped to it.
//!
//! Vacancy, interstitial and replacement counts, and the NRT damage estimate,
//! are kept by the tally [`crate::tally::IonTally`] from the events reported
//! here ([`crate::ion::damage`] has the models).
//!
//! # Crystal regions
//!
//! Everything above is the amorphous partner model. [`Bca::with_crystal`]
//! switches chosen regions to the crystal flight model (partners from an
//! explicit lattice, in [`crystal`]); the other regions, and engines that do
//! not call it, are untouched and bit-identical to the amorphous engine.
//!
//! # Not modelled here (see the issue tracker)
//!
//! Damage accumulation in crystal regions (the lattice there is perfect,
//! static or thermally vibrating; the local Oen-Robinson loss of
//! [`ElectronicLoss::EquipartitionLsOr`] is taken at every lattice partner,
//! see [`crystal`]), target composition changes with fluence, and refraction
//! of the incident beam at the entrance surface (negligible at keV energies).

pub mod crystal;
pub mod kinematics;
pub mod tally;

mod beam;
mod setup;
mod types;

pub use beam::{
    Beam, DivergenceMetadata, EnergySpectrum, EnergySpectrumMetadata, SpectrumLineMetadata,
    DIVERGENCE_STREAM_WORD, ENERGY_STREAM_WORD, MAX_DIVERGENCE_ATTEMPTS,
};
pub use crystal::{CrystalMetadata, CrystalTarget, Thermal, ThermalMetadata};
pub use tally::{BcaTally, ElectronicChannel, EnergyBudget, Face, LatticeDeposit, SummaryTally};
pub use types::{BcaError, ElectronicLoss, HistoryBuffers, HistoryError, MeanFreePath, Particle};

use std::f64::consts::PI;

use crate::geometry::{ExitOutcome, Flight, Geometry};
use crate::ion::crystal::debye::sample_gaussian_1d;
use crate::ion::crystal::Divergence;
use crate::ion::potential::Screening;
use crate::ion::scattering::{closest_approach, theta_quadrature, ScatteringTable};
use crate::ion::stopping::bethe::EffectiveCharge;
use crate::ion::stopping::bragg::{bragg_cross_section_per_atom, NoCorrection};
use crate::ion::stopping::straggling::{variance_per_atom_material, StragglingModel};
use crate::ion::stopping::{ElectronicStopping, StoppingError};
use crate::rng::{run_particles_range, uniform, ParticleRng};
use crate::units::J_PER_EV;

use beam::sample_inward;
use setup::{
    BetaMaxGrid, LayerData, MixNonLocal, PairData, Setup, SpeciesData, StraggleSegment,
    STRAGGLE_SEGMENT_K,
};
use types::Scratch;

/// Largest [`BcaConfig::weak_collisions`]: "up to three additional weak
/// collisions" (Moller and Eckstein, IPP 9/64 (1988), p. 14).
pub const MAX_WEAK_COLLISIONS: u8 = 3;

/// Run configuration.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BcaConfig {
    /// Free-path convention. Default [`MeanFreePath::Constant`].
    pub mean_free_path: MeanFreePath,
    /// Electronic-loss treatment. Default [`ElectronicLoss::NonLocal`].
    pub electronic: ElectronicLoss,
    /// Number of simultaneous weak collisions per collision step, `0..=3`
    /// ([`MeanFreePath::Constant`] only; see the module docs, "Weak
    /// collisions"). Default 0, the single-collision convention of Biersack
    /// and Haggmark (1980).
    pub weak_collisions: u8,
    /// Follow displaced atoms as full cascades. If `false`, a displaced atom
    /// stops where it was created and its energy counts as rest energy (an
    /// ion-only run). Default `true`.
    pub follow_recoils: bool,
    /// The primary stops when its energy falls below this, eV.
    pub primary_cutoff_ev: f64,
    /// Recoils stop when their energy falls below this, eV. A recoil cutoff
    /// above the surface binding energies suppresses sputtering, so keep it
    /// below the smallest `E_s` when sputtering matters (Eckstein 1991).
    pub recoil_cutoff_ev: f64,
    /// Planar surface barrier for the primary's species at both faces, eV.
    /// Default 0 (backscattered ions are not bound). Target atoms use the
    /// `E_s` of the material at the face (see [`Bca::new`]).
    pub primary_surface_binding_ev: f64,
    /// Electronic energy-loss straggling of the nonlocal loss: the
    /// fluctuation of the accumulated electronic loss is drawn once per path
    /// segment, from a Gaussian with the Bohr variance accumulated over that
    /// segment ([`StragglingModel`], the `ion::stopping::straggling` module
    /// docs). `None` (the default) keeps the deterministic mean loss and
    /// draws nothing.
    pub straggling: Option<StragglingModel>,
    /// Run seed for [`crate::rng::stream`].
    pub seed: u64,
    /// Histories per work chunk for [`crate::rng::run_particles`]; fixes the summation
    /// order, so keep it independent of the thread count. Default 64.
    pub chunk_size: u64,
}

impl BcaConfig {
    /// Defaults with the two cutoffs, which have no defensible default and
    /// must be chosen for the problem.
    pub fn new(primary_cutoff_ev: f64, recoil_cutoff_ev: f64) -> Self {
        Self {
            mean_free_path: MeanFreePath::Constant,
            electronic: ElectronicLoss::NonLocal,
            weak_collisions: 0,
            follow_recoils: true,
            primary_cutoff_ev,
            recoil_cutoff_ev,
            primary_surface_binding_ev: 0.0,
            straggling: None,
            seed: 0,
            chunk_size: 64,
        }
    }
}

/// What [`Bca::binary`] reports: the energy transfer `T`, the direction of
/// the projectile before the collision, and the recoil's lab deflection as
/// `(sin, cos)`.
type BinaryOutcome = (f64, [f64; 3], (f64, f64));

/// The BCA engine for one beam, target and configuration.
///
/// Holds borrowed, read-only inputs and precomputed per-layer and per-pair
/// data, so it is `Sync` and shared by all worker threads.
pub struct Bca<'a> {
    beam: Beam,
    geometry: &'a dyn Geometry,
    entry_pos: [f64; 3],
    entry_region: usize,
    config: BcaConfig,
    stopping: &'a (dyn ElectronicStopping + Sync),
    mix: MixNonLocal,
    table: &'a ScatteringTable,
    screening: Screening,
    species: Vec<SpeciesData>,
    /// Per-material data (indexed by material index, not region).
    layers: Vec<LayerData>,
    /// Surface barrier `E_s` by `material * n_species + species`.
    barriers: Vec<f64>,
    /// `pairs[projectile species * n_species + target species]`.
    pairs: Vec<PairData>,
    beta_max: Option<BetaMaxGrid>,
    /// Crystal partner models ([`Bca::with_crystal`]); empty for an
    /// amorphous target.
    crystals: Vec<crystal::CrystalData>,
    /// Index into `crystals` by region; empty when there are no crystals.
    region_crystal: Vec<Option<usize>>,
    /// Beam divergence about the nominal direction ([`Bca::with_divergence`]);
    /// [`Divergence::None`] (the default) draws nothing.
    divergence: Divergence,
    /// Primary-energy spectrum ([`Bca::with_spectrum`]); `None` (the default)
    /// gives every primary [`Beam::energy_ev`] and draws nothing.
    spectrum: Option<EnergySpectrum>,
}

// Manual: the geometry and stopping model are trait objects without `Debug`,
// and the precomputed tables are large.
impl std::fmt::Debug for Bca<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Bca")
            .field("beam", &self.beam)
            .field("entry_pos", &self.entry_pos)
            .field("entry_region", &self.entry_region)
            .field("config", &self.config)
            .field("screening", &self.screening)
            .field("crystals", &self.crystals.len())
            .finish_non_exhaustive()
    }
}

impl<'a> Bca<'a> {
    /// Validate the inputs and precompute per-layer and per-pair data.
    ///
    /// * Every layer material must have `E_d`, `E_b` and `E_s` set for every
    ///   element (checked with [`crate::material::Material::unset_energies`]),
    ///   so a run never fails half way for a missing parameter.
    /// * The scattering table fixes the screening function and length
    ///   convention; the same table serves every projectile/target pair,
    ///   since the angle depends on the reduced variables only.
    /// * Target atoms use, at each face, the `E_s` of their element in the
    ///   material they leave from; an element absent from that material uses
    ///   its `E_s` in the first material that contains it.
    /// * `geometry` is a [`Stack`](crate::geometry::Stack) or a
    ///   [`VoxelGrid`](crate::geometry::VoxelGrid) (or any other
    ///   [`Geometry`]); its default entry point must lie in the target
    ///   ([`Bca::with_entry_point`] changes it).
    pub fn new(
        beam: Beam,
        geometry: &'a dyn Geometry,
        config: BcaConfig,
        stopping: &'a (dyn ElectronicStopping + Sync),
        table: &'a ScatteringTable,
    ) -> Result<Self, BcaError> {
        let Setup {
            entry_pos,
            entry_region,
            mix,
            species,
            layers,
            barriers,
            pairs,
            beta_max,
        } = Setup::build(&beam, geometry, &config, stopping, table)?;
        let tp = table.potential();
        Ok(Self {
            beam,
            geometry,
            entry_pos,
            entry_region,
            config,
            stopping,
            mix,
            table,
            screening: tp.screening,
            species,
            layers,
            barriers,
            pairs,
            beta_max,
            crystals: Vec::new(),
            region_crystal: Vec::new(),
            divergence: Divergence::None,
            spectrum: None,
        })
    }

    /// Give the beam an angular spread about its nominal direction (opt-in;
    /// the default is [`Divergence::None`], which changes nothing).
    ///
    /// Each primary's initial direction is the nominal
    /// [`Beam::direction`] deflected by [`Divergence::sample_direction`] and
    /// *conditioned on pointing into the target* (positive depth component):
    /// a deflected direction with `dir[0] <= 0` is rejected and redrawn, up
    /// to [`MAX_DIVERGENCE_ATTEMPTS`] attempts, after which the history
    /// fails with [`BcaError::BeamDivergence`]. The draws come from a copy of
    /// the history's stream positioned at word `2^65`
    /// ([`DIVERGENCE_STREAM_WORD`]), a segment disjoint from the transport
    /// draws, the thermal segment (`2^66`) and the crystal-shift segment
    /// (`2^67`), so the spread changes no other draw of the history. The
    /// spread is a property of the beam: it applies to the primary from the
    /// entry point, including while it crosses an amorphous layer; recoils
    /// keep their collision-generated directions. The nominal orientation
    /// convention (and the crystal orientation built from it) is unchanged.
    ///
    /// Errors with [`BcaError::InvalidBeam`] when the parameters fail
    /// [`Divergence::validate`].
    pub fn with_divergence(mut self, divergence: Divergence) -> Result<Self, BcaError> {
        divergence
            .validate()
            .map_err(|e| BcaError::InvalidBeam(format!("divergence: {e}")))?;
        self.divergence = divergence;
        Ok(self)
    }

    /// Give the primaries a weighted energy spectrum (opt-in; the default is
    /// none, which changes nothing). Each history draws its primary energy
    /// from [`EnergySpectrum`] using a copy of its own stream at
    /// [`ENERGY_STREAM_WORD`]; the energy budget's incident energy and the
    /// primary's start energy are that draw. [`Beam::energy_ev`] is then not
    /// used as the primary energy, but it must still be valid (the callers
    /// set it to the largest line).
    pub fn with_spectrum(mut self, spectrum: EnergySpectrum) -> Self {
        self.spectrum = Some(spectrum);
        self
    }

    /// Metadata of the primary-energy spectrum; `None` without one.
    pub fn spectrum_metadata(&self) -> Option<EnergySpectrumMetadata> {
        self.spectrum.as_ref().map(EnergySpectrumMetadata::new)
    }

    /// The incident energy of the history with stream `rng`: the beam energy,
    /// or the spectrum draw (see [`Bca::with_spectrum`]).
    fn initial_energy(&self, rng: &ParticleRng) -> f64 {
        match &self.spectrum {
            None => self.beam.energy_ev,
            Some(sp) => {
                let mut erng = rng.clone();
                erng.set_word_pos(ENERGY_STREAM_WORD);
                sp.sample(&mut erng)
            }
        }
    }

    /// Metadata of the beam divergence; `None` without one.
    pub fn divergence_metadata(&self) -> Option<DivergenceMetadata> {
        DivergenceMetadata::new(&self.divergence)
    }

    /// The beam divergence ([`Divergence::None`] unless set by
    /// [`Bca::with_divergence`]).
    pub fn divergence(&self) -> Divergence {
        self.divergence
    }

    /// The initial direction of primary `index` of this engine's run: what
    /// [`Bca::run`] gives that history (the stream is
    /// [`crate::rng::stream`]`(seed, index)`). The nominal direction without
    /// divergence; otherwise the inward-conditioned divergent sample.
    pub fn primary_direction(&self, index: u64) -> Result<[f64; 3], BcaError> {
        self.initial_direction(&crate::rng::stream(self.config.seed, index))
            .map_err(|e| match e {
                HistoryError::BeamDivergence { attempts } => {
                    BcaError::BeamDivergence { index, attempts }
                }
                HistoryError::Stopping(source) => BcaError::Stopping { index, source },
            })
    }

    /// The direction of primary history `rng` starts with: the nominal beam
    /// direction, or the inward-conditioned divergent sample (see
    /// [`Bca::with_divergence`]).
    fn initial_direction(&self, rng: &ParticleRng) -> Result<[f64; 3], HistoryError> {
        let central = self.beam.direction();
        if matches!(self.divergence, Divergence::None) {
            return Ok(central);
        }
        let mut brng = rng.clone();
        brng.set_word_pos(DIVERGENCE_STREAM_WORD);
        sample_inward(&self.divergence, central, &mut brng)
    }

    /// Start primaries at `pos` instead of the geometry's default entry point.
    /// `pos` must lie in the target (for a voxel grid this selects the
    /// incident voxel explicitly; on a shared face the voxel with the higher
    /// index owns the point).
    pub fn with_entry_point(mut self, pos: [f64; 3]) -> Result<Self, BcaError> {
        self.entry_region = self.geometry.locate(pos).ok_or_else(|| {
            BcaError::InvalidBeam(format!("entry point {pos:?} is outside the target"))
        })?;
        self.entry_pos = pos;
        Ok(self)
    }

    /// The beam.
    pub fn beam(&self) -> &Beam {
        &self.beam
    }

    /// The configuration.
    pub fn config(&self) -> &BcaConfig {
        &self.config
    }

    /// Atomic numbers of the particle species, by species index (index 0 is
    /// the beam).
    pub fn species_z(&self) -> Vec<u8> {
        self.species.iter().map(|s| s.ion.z()).collect()
    }

    /// Run all `beam.count` histories in parallel on the current rayon pool
    /// and return the merged tally. Bit-identical at any thread count when the
    /// tally's `merge` is order-independent of scheduling (it is called in
    /// chunk order). If a history fails, the error of the lowest failing
    /// index is returned.
    pub fn run<T, N>(&self, new_tally: N) -> Result<T, BcaError>
    where
        T: BcaTally,
        N: Fn() -> T + Sync,
    {
        self.run_range(0, self.beam.count, new_tally)
    }

    /// [`Bca::run`] for the global primary indices
    /// `first_index..first_index + count` (instead of `0..beam.count`):
    /// primary `first_index + k` uses the stream
    /// `stream(seed, first_index + k)` and reports that index to the tally
    /// hooks. A run cut into consecutive ranges draws exactly the histories of
    /// one longer run; this is what lets the fluence steps of a dynamic run
    /// continue the global stream. `run` is `run_range(0, beam.count, ..)`.
    pub fn run_range<T, N>(&self, first_index: u64, count: u64, new_tally: N) -> Result<T, BcaError>
    where
        T: BcaTally,
        N: Fn() -> T + Sync,
    {
        struct Acc<T> {
            tally: T,
            err: Option<(u64, HistoryError)>,
            buffers: HistoryBuffers,
        }
        let acc = run_particles_range(
            self.config.seed,
            first_index,
            count,
            self.config.chunk_size,
            || Acc {
                tally: new_tally(),
                err: None,
                buffers: HistoryBuffers::new(),
            },
            |acc: &mut Acc<T>, rng, i| {
                if acc.err.is_some() {
                    return;
                }
                if let Err(e) = self.history_in(&mut acc.buffers, &mut acc.tally, rng, i) {
                    acc.err = Some((i, e));
                }
            },
            |a, b| {
                if a.err.is_none() {
                    a.err = b.err;
                }
                a.tally.merge(b.tally);
            },
        );
        match acc.err {
            Some((index, HistoryError::Stopping(source))) => {
                Err(BcaError::Stopping { index, source })
            }
            Some((index, HistoryError::BeamDivergence { attempts })) => {
                Err(BcaError::BeamDivergence { index, attempts })
            }
            None => Ok(acc.tally),
        }
    }

    /// Simulate primary `index` and its cascade with the given stream (use
    /// [`crate::rng::stream`]`(seed, index)` for results consistent with
    /// [`Bca::run`]). Returns the history's energy budget.
    pub fn history<T: BcaTally>(
        &self,
        tally: &mut T,
        rng: &mut ParticleRng,
        index: u64,
    ) -> Result<EnergyBudget, HistoryError> {
        self.history_in(&mut HistoryBuffers::new(), tally, rng, index)
    }

    /// [`Bca::history`] in caller-owned working memory. Identical results;
    /// reusing `buffers` across histories removes the per-history
    /// allocations ([`Bca::run`] does this per worker chunk).
    pub fn history_in<T: BcaTally>(
        &self,
        buffers: &mut HistoryBuffers,
        tally: &mut T,
        rng: &mut ParticleRng,
        index: u64,
    ) -> Result<EnergyBudget, HistoryError> {
        tally.begin_history(index);
        let e_primary = self.initial_energy(rng);
        let mut budget = EnergyBudget {
            incident: e_primary,
            ..EnergyBudget::default()
        };
        let HistoryBuffers {
            pending,
            scratch,
            shifts,
            thermal_rng,
        } = buffers;
        // Each crystal's lattice is translated by a random vector for every
        // history, uniformly over the rectangular cell that tiles it
        // (`Lattice::orthogonal_cell`), so the beam samples all positions of
        // the unit cell. The shifts come from a copy of this history's stream
        // positioned at word 2^67, half the ChaCha period: a segment the
        // transport draws below can never reach. So the transport stream is the same with or
        // without crystals, and a particle that never enters a crystal
        // region sees exactly the draws of the amorphous engine
        // (`tests/crystal_amorphous_identity.rs`).
        shifts.clear();
        if !self.crystals.is_empty() {
            let mut srng = rng.clone();
            srng.set_word_pos(1u128 << 67);
            for cr in &self.crystals {
                let e = cr.cell_edges();
                shifts.push([
                    e[0] * uniform(&mut srng),
                    e[1] * uniform(&mut srng),
                    e[2] * uniform(&mut srng),
                ]);
            }
        }
        // Thermal displacements of lattice sites come from a third copy of
        // the stream, at word 2^66: like the shifts, a segment neither the
        // transport draws nor the shifts reach, so turning vibration on
        // changes no other draw of the history.
        *thermal_rng = if self.crystals.iter().any(|c| c.is_thermal()) {
            let mut trng = rng.clone();
            trng.set_word_pos(1u128 << 66);
            Some(trng)
        } else {
            None
        };
        pending.clear();
        let dir = self.initial_direction(rng)?;
        pending.push(Particle {
            species: 0,
            z: self.beam.ion.z(),
            mass_amu: self.beam.ion.mass_amu(),
            energy_ev: e_primary,
            pos: self.entry_pos,
            dir,
            layer: self.entry_region,
            origin_layer: self.entry_region,
            generation: 0,
        });
        while let Some(p) = pending.pop() {
            self.transport(
                p,
                rng,
                pending,
                &mut budget,
                tally,
                scratch,
                shifts,
                thermal_rng,
            )?;
        }
        tally.end_history(index, &budget);
        Ok(budget)
    }

    /// Per-material data of the material filling `region`.
    fn lay(&self, region: usize) -> &LayerData {
        &self.layers[self.geometry.material_index(region)]
    }

    /// Number of mean free paths for a new flight.
    fn draw_tau(&self, rng: &mut ParticleRng, first_primary_flight: bool) -> f64 {
        match self.config.mean_free_path {
            MeanFreePath::Constant if first_primary_flight => uniform(rng),
            MeanFreePath::Constant => 1.0,
            MeanFreePath::EnergyDependent { .. } => -(1.0 - uniform(rng)).ln(),
        }
    }

    /// Mean free path at the particle's energy in its layer; fills
    /// `scratch` with the per-element `p_max` and cumulative partner weights.
    fn flight(&self, p: &Particle, lay: &LayerData, scratch: &mut Scratch) -> f64 {
        scratch.p_max.clear();
        scratch.cum.clear();
        let mut acc = 0.0;
        match &self.beta_max {
            None => {
                for e in &lay.elems {
                    acc += e.fraction;
                    scratch.p_max.push(lay.p_const);
                    scratch.cum.push(acc);
                }
                lay.ell
            }
            Some(grid) => {
                let ns = self.species.len();
                for e in &lay.elems {
                    let pair = &self.pairs[p.species * ns + e.species];
                    let pm = (grid.beta(p.energy_ev * pair.eps_per_ev) * pair.a).min(lay.p_const);
                    acc += e.fraction * pm * pm;
                    scratch.p_max.push(pm);
                    scratch.cum.push(acc);
                }
                1.0 / (lay.n * PI * acc)
            }
        }
    }

    /// Take the flight's mean nonlocal electronic loss and accumulate the
    /// flight's mean and Bohr variance into `seg`, closing the segment (one
    /// deviation drawn and applied) at the criterion of
    /// [`STRAGGLE_SEGMENT_K`].
    #[allow(clippy::too_many_arguments)]
    fn electronic_nonlocal<T: BcaTally>(
        &self,
        p: &mut Particle,
        from: [f64; 3],
        len: f64,
        rng: &mut ParticleRng,
        budget: &mut EnergyBudget,
        tally: &mut T,
        seg: &mut StraggleSegment,
    ) -> Result<(), StoppingError> {
        if len <= 0.0 {
            return Ok(());
        }
        let mi = self.geometry.material_index(p.layer);
        let lay = &self.layers[mi];
        let s = match lay.loss_coef[p.species] {
            // `c sqrt(E)`; the `E > 0` test keeps a non-physical energy on the
            // general path, which reports it.
            Some(c) if p.energy_ev > 0.0 && p.energy_ev.is_finite() => c * p.energy_ev.sqrt(),
            _ => {
                let model: &dyn ElectronicStopping = match self.config.electronic {
                    ElectronicLoss::NonLocal => self.stopping,
                    ElectronicLoss::EquipartitionLsOr => &self.mix,
                };
                let material = self.geometry.material(mi);
                let ion = &self.species[p.species].ion;
                bragg_cross_section_per_atom(model, &NoCorrection, ion, material, p.energy_ev)?
            }
        };
        let de = (lay.n * s * len / J_PER_EV).min(p.energy_ev);
        if de > 0.0 {
            p.energy_ev -= de;
            budget.electronic_nonlocal += de;
            tally.electronic(p, from, ElectronicChannel::NonLocal, de);
        }
        // Opt-in straggling (`BcaConfig::straggling`): the flight's mean loss
        // is taken as above, and the flight also contributes to this
        // particle's pending straggling segment — its mean loss and its Bohr
        // variance `n Omega^2 s` (the variance per target atom
        // `variance_per_atom`, Bragg-added over the local composition,
        // computed at the flight's energy — or read from the per-layer hoist
        // below when it cannot depend on energy — and scaled by the areal
        // density `n s`). Because Bohr's variance is linear in path length,
        // the accumulated variance of a segment of any number of flights is
        // exactly Bohr's variance for the whole segment, so drawing **one**
        // deviation when the segment closes reproduces the published result
        // per unit path length. Drawing per flight instead would put every
        // draw in the regime `sigma_E >= mu` — a flight of the constant free
        // path is 0.21 nm in carbon — where the Gaussian does not describe
        // the loss distribution and clamping it to `[0, E]` left-censors it
        // into a badly biased mean (the `ion::stopping::straggling` module
        // docs carry the measured size of that old bias). The segment closes
        // at `STRAGGLE_SEGMENT_K`, or when the particle's transport ends
        // (`close_straggle_segment`); the draw comes from this history's own
        // transport stream, so the result stays keyed on `(seed, index)` at
        // any thread count. The effective charge is the `Bare` form, in
        // which Bohr's expression is written; the BCA's mean loss uses no
        // charge correction either. A disabled (`None`) run makes no draw at
        // all, so its stream, and therefore its results, are those of a
        // build without the option.
        if let Some(model) = self.config.straggling {
            if p.energy_ev > 0.0 {
                let material = self.geometry.material(mi);
                let ion = &self.species[p.species].ion;
                // Hoisted beside `loss_coef` when it cannot depend on energy
                // (`Bohr` with the `Bare` charge below); the hoisted arm
                // contains no `components()` loop. The `E > 0` and finite
                // test keeps a non-physical energy on the general path,
                // which reports it — same reasoning as the `lay.loss_coef`
                // arm above, which already rejected one before this block.
                let omega2 = match lay.straggle_var[p.species] {
                    Some(v) if p.energy_ev > 0.0 && p.energy_ev.is_finite() => v,
                    _ => variance_per_atom_material(
                        model,
                        EffectiveCharge::Bare,
                        ion,
                        material,
                        p.energy_ev,
                    )?,
                };
                seg.mu += de;
                seg.sigma2 += lay.n * omega2 * len / (J_PER_EV * J_PER_EV);
                if seg.mu >= STRAGGLE_SEGMENT_K * seg.sigma2.sqrt() {
                    self.close_straggle_segment(seg, p, from, rng, budget, tally);
                }
            }
        }
        Ok(())
    }

    /// Draw and apply the one straggling deviation of the pending segment
    /// (`StraggleSegment`), and empty it. The deviation is clamped to
    /// `[-mu, E]`: the sampled loss of the segment, `mu + dev`, can then
    /// never fall below zero (no history gains energy relative to the start
    /// of its segment) and never exceeds the ion's energy. At
    /// [`STRAGGLE_SEGMENT_K`] the lower clamp is essentially inactive
    /// (`Phi(-k)` of segments); it matters only on a partial segment closed
    /// at the end of a transport, where it keeps the books exact. The
    /// deviation is tallied on the flight that closes the segment — the
    /// fluctuation is localized at the segment's end rather than spread
    /// along it, a second-order effect on the deposition profile next to
    /// the mean bias it removes (module docs).
    fn close_straggle_segment<T: BcaTally>(
        &self,
        seg: &mut StraggleSegment,
        p: &mut Particle,
        from: [f64; 3],
        rng: &mut ParticleRng,
        budget: &mut EnergyBudget,
        tally: &mut T,
    ) {
        let dev = sample_gaussian_1d(seg.sigma2.sqrt(), rng).clamp(-seg.mu, p.energy_ev);
        seg.mu = 0.0;
        seg.sigma2 = 0.0;
        if dev != 0.0 {
            p.energy_ev -= dev;
            budget.electronic_nonlocal += dev;
            tally.electronic(p, from, ElectronicChannel::NonLocal, dev);
        }
    }

    fn advance(p: &mut Particle, len: f64) {
        for k in 0..3 {
            p.pos[k] += len * p.dir[k];
        }
    }

    /// Follow one particle until it stops or escapes; push its recoils.
    #[allow(clippy::too_many_arguments)]
    fn transport<T: BcaTally>(
        &self,
        mut p: Particle,
        rng: &mut ParticleRng,
        pending: &mut Vec<Particle>,
        budget: &mut EnergyBudget,
        tally: &mut T,
        scratch: &mut Scratch,
        shifts: &[[f64; 3]],
        thermal_rng: &mut Option<ParticleRng>,
    ) -> Result<(), StoppingError> {
        let cutoff = self.species[p.species].cutoff_ev;
        let mut tau = self.draw_tau(rng, p.is_primary());
        let mut seg = StraggleSegment::default();
        scratch.last.clear();
        scratch.new_line();
        loop {
            if p.energy_ev < cutoff {
                // This particle's transport ends here. A pending straggling
                // segment closes first: its deviation belongs to the loss
                // already taken, and a negative deviation (less than the
                // mean loss along the segment) can lift the energy back
                // above the cutoff, so the stop is decided after the draw.
                if !seg.is_empty() {
                    let at = p.pos;
                    self.close_straggle_segment(&mut seg, &mut p, at, rng, budget, tally);
                }
                if p.energy_ev < cutoff {
                    budget.rest += p.energy_ev;
                    tally.stopped(&p);
                    return Ok(());
                }
            }
            if let Some(ci) = self.crystal_at(p.layer) {
                if self.crystal_step(
                    ci,
                    shifts[ci],
                    &mut p,
                    rng,
                    pending,
                    budget,
                    tally,
                    scratch,
                    thermal_rng,
                    &mut seg,
                )? {
                    return Ok(());
                }
                if self.crystal_at(p.layer).is_none() {
                    // Left the crystal for an amorphous region: a fresh flight.
                    tau = self.draw_tau(rng, false);
                    scratch.last.clear();
                    scratch.new_line();
                }
                continue;
            }
            let lay = self.lay(p.layer);
            let lambda = self.flight(&p, lay, scratch);
            let s = tau * lambda;

            let ex = match self.geometry.flight(p.layer, p.pos, p.dir, s) {
                Flight::Event(ex) => ex,
                Flight::Clear { region } => {
                    // The whole flight is in one material, but it may have
                    // crossed same-material faces (voxels of one block):
                    // take the region it ends in before colliding, so the
                    // next flight, the tallies and any recoil start from the
                    // right one.
                    let from = p.pos;
                    Self::advance(&mut p, s);
                    p.layer = region;
                    self.electronic_nonlocal(&mut p, from, s, rng, budget, tally, &mut seg)?;
                    if p.energy_ev >= cutoff {
                        self.collide(&mut p, rng, scratch, pending, budget, tally)?;
                        tau = self.draw_tau(rng, false);
                    }
                    continue;
                }
            };
            // Truncate at the event; keep the unused part of the flight.
            let d_b = ex.distance;
            let from = p.pos;
            p.pos = ex.at;
            self.electronic_nonlocal(&mut p, from, d_b, rng, budget, tally, &mut seg)?;
            tau = (tau - d_b / lambda).max(0.0);
            if p.energy_ev < cutoff {
                continue;
            }
            if self.apply_event(&mut p, ex.outcome, budget, tally, &mut seg, rng) {
                return Ok(());
            }
        }
    }

    /// Apply the outcome of a geometry event to `p`, which is already at the
    /// event point with the electronic loss of the segment taken: enter the
    /// next region, or reach a surface and escape (returns `true`, the
    /// particle is finished) or reflect specularly (returns `false`).
    /// Escaping closes the particle's pending straggling segment first: the
    /// fluctuation happened inside the target, so it belongs in the energy
    /// the particle carries out.
    #[allow(clippy::too_many_arguments)]
    fn apply_event<T: BcaTally>(
        &self,
        p: &mut Particle,
        outcome: ExitOutcome,
        budget: &mut EnergyBudget,
        tally: &mut T,
        seg: &mut StraggleSegment,
        rng: &mut ParticleRng,
    ) -> bool {
        match outcome {
            ExitOutcome::Enter { region, pos } => {
                p.layer = region;
                p.pos = pos;
            }
            ExitOutcome::Escape { face, normal } => {
                if !seg.is_empty() {
                    self.close_straggle_segment(seg, p, p.pos, rng, budget, tally);
                }
                let mi = self.geometry.material_index(p.layer);
                let e_s = self.barriers[mi * self.species.len() + p.species];
                match kinematics::refract_out_normal(p.energy_ev, p.dir, normal, e_s) {
                    Some((e_out, dir_out)) => {
                        budget.surface_barrier += p.energy_ev - e_out;
                        p.energy_ev = e_out;
                        p.dir = dir_out;
                        match (face, p.is_primary()) {
                            (Face::Front, true) => budget.backscattered += e_out,
                            (Face::Front, false) => budget.sputtered += e_out,
                            (Face::Back, _) => budget.transmitted += e_out,
                            (Face::Side, _) => budget.lateral += e_out,
                        }
                        tally.escaped(p, face);
                        return true;
                    }
                    None => {
                        // Specular reflection about the face normal.
                        let dn = p.dir[0] * normal[0] + p.dir[1] * normal[1] + p.dir[2] * normal[2];
                        for (d, n) in p.dir.iter_mut().zip(normal) {
                            *d -= 2.0 * dn * n;
                        }
                    }
                }
            }
        }
        false
    }

    /// `tan(theta / 2)` for the centre-of-mass angle at `(eps, beta)`.
    fn half_angle_tan(&self, eps: f64, beta: f64) -> f64 {
        // Outside the tabulated energy range fall back to direct quadrature
        // (deterministic, just slower).
        self.table
            .half_angle_tan(eps, beta)
            .unwrap_or_else(|| (0.5 * theta_quadrature(self.screening, eps, beta)).tan())
    }

    /// Partner element index, by stoichiometry (weighted by `p_max^2` for
    /// the energy-dependent free path).
    fn draw_partner(rng: &mut ParticleRng, scratch: &Scratch) -> usize {
        let total = *scratch.cum.last().expect("layer has elements");
        let u = uniform(rng) * total;
        scratch
            .cum
            .iter()
            .position(|&c| u < c)
            .unwrap_or(scratch.cum.len() - 1)
    }

    /// One binary collision of `p`, at its current energy and direction,
    /// with element `j` of its layer at impact parameter `b` and azimuth
    /// azimuth `(sin, cos)` = `azimuth`. Deflects `p`, removes the transfer `T`
    /// and, under [`ElectronicLoss::EquipartitionLsOr`], the local electronic
    /// loss (clamped to the energy left), and returns `(T, incoming
    /// direction, recoil lab angle as (sin, cos))`.
    ///
    /// The angles are carried as sines and cosines: with `t = tan(theta/2)`
    /// from the table, `sin(theta/2) = t / sqrt(1 + t^2)` and `cos(theta/2) =
    /// 1 / sqrt(1 + t^2)` give the energy transfer, the projectile deflection
    /// ([`kinematics::lab_projectile_sc`]) and the recoil deflection
    /// `phi = (pi - theta) / 2`, `(sin, cos) = (cos(theta/2), sin(theta/2))`
    /// with one square root and no `atan`, `atan2`, `sin` or `cos`.
    #[allow(clippy::too_many_arguments)]
    fn binary<T: BcaTally>(
        &self,
        p: &mut Particle,
        j: usize,
        b: f64,
        azimuth: (f64, f64),
        budget: &mut EnergyBudget,
        tally: &mut T,
    ) -> Result<BinaryOutcome, StoppingError> {
        tally.partner(p, b, 1);
        let elem = &self.lay(p.layer).elems[j];
        let pair = self.pairs[p.species * self.species.len() + elem.species];
        let e0 = p.energy_ev;
        let eps = e0 * pair.eps_per_ev;
        let beta = b / pair.a;
        let tan_half = self.half_angle_tan(eps, beta);
        let c = 1.0 / (1.0 + tan_half * tan_half).sqrt();
        let s = tan_half * c;
        let t = (pair.gamma * e0 * s * s).min(e0);
        let psi = kinematics::lab_projectile_sc(s, c, pair.mu);
        let incoming = p.dir;
        p.dir = kinematics::rotate_sc(incoming, psi, azimuth);
        p.energy_ev -= t;

        if self.config.electronic == ElectronicLoss::EquipartitionLsOr {
            let r_min = closest_approach(self.screening, eps, beta) * pair.a;
            let ion = &self.species[p.species].ion;
            let q = (self.mix.0.local_loss(ion, elem.z, e0, r_min)? / J_PER_EV).min(p.energy_ev);
            if q > 0.0 {
                p.energy_ev -= q;
                budget.electronic_local += q;
                tally.electronic(p, p.pos, ElectronicChannel::Local, q);
            }
        }
        Ok((t, incoming, (c, s)))
    }

    /// Whether the partner of a weak collision of `p` at impact parameter
    /// `b` and azimuth `azimuth` lies in front of the target's front surface,
    /// in vacuum. The partner sits at distance `b` from the path on the side
    /// opposite to the deflection, where a hard collision sends its recoil:
    /// at `b rotate(dir, pi/2, azimuth + pi)` from the collision site.
    fn partner_beyond_surface(&self, p: &Particle, b: f64, azimuth: (f64, f64)) -> bool {
        // sin and cos of `azimuth + pi` are the negatives.
        let offset = kinematics::rotate_sc(p.dir, (1.0, 0.0), (-azimuth.0, -azimuth.1));
        self.geometry.in_vacuum([
            p.pos[0] + b * offset[0],
            p.pos[1] + b * offset[1],
            p.pos[2] + b * offset[2],
        ])
    }

    /// One collision step: the `weak_collisions` simultaneous weak
    /// collisions, then the hard collision (see the module docs).
    fn collide<T: BcaTally>(
        &self,
        p: &mut Particle,
        rng: &mut ParticleRng,
        scratch: &Scratch,
        pending: &mut Vec<Particle>,
        budget: &mut EnergyBudget,
        tally: &mut T,
    ) -> Result<(), StoppingError> {
        // Weak collisions (Moller and Eckstein, IPP 9/64 (1988), p. 14,
        // eq. (26)): the k-th partner sits in the k-th annulus,
        // p = p_max sqrt(k + R), with its own species and azimuth. They come
        // before the hard collision, the direction is updated after each, and
        // only the hard collision makes a recoil (p. 26); a weak transfer
        // stays in the lattice at the site. A weak partner that would lie
        // beyond the front surface is skipped, after its draws are made (the
        // "Target beyond Surf.?" test inside the weak-collision loop of the
        // flow charts, Figs. 7 and 8, pp. 29-30). Each collision is evaluated
        // at the energy left after the previous one, a deliberate deviation
        // from TRIDYN (module docs).
        for k in 1..=self.config.weak_collisions {
            let j = Self::draw_partner(rng, scratch);
            let b = scratch.p_max[j] * (f64::from(k) + uniform(rng)).sqrt();
            let azimuth = kinematics::sin_cos_turns(uniform(rng));
            if self.partner_beyond_surface(p, b, azimuth) {
                continue;
            }
            let (t, _, _) = self.binary(p, j, b, azimuth, budget, tally)?;
            if t > 0.0 {
                budget.lattice += t;
                tally.lattice(p.pos, p.layer, LatticeDeposit::Weak, t, p.generation);
            }
        }

        // The hard collision: impact parameter uniform over the disc of
        // radius p_max, p = p_max sqrt(R). Its partner is not tested against
        // the surface, unlike in TRIDYN: that would change the engine
        // without weak collisions (module docs).
        let j = Self::draw_partner(rng, scratch);
        let b = scratch.p_max[j] * uniform(rng).sqrt();
        let azimuth = kinematics::sin_cos_turns(uniform(rng));
        let (t, incoming, phi) = self.binary(p, j, b, azimuth, budget, tally)?;

        self.emit_recoil(
            p.generation,
            p.pos,
            p.layer,
            j,
            t,
            || kinematics::rotate_sc(incoming, phi, (-azimuth.0, -azimuth.1)),
            pending,
            budget,
            tally,
        );
        Ok(())
    }

    /// Dispose of the energy `t` transferred to element `j` of the material
    /// of `layer` at `pos`: a displaced atom (if `t` exceeds both `E_d` and
    /// `E_b`; it starts with `t - E_b` along `recoil_dir()` and is followed
    /// or stopped as configured), otherwise heat in the lattice. The same
    /// criterion for the amorphous and the crystal flight model.
    #[allow(clippy::too_many_arguments)]
    fn emit_recoil<T: BcaTally>(
        &self,
        parent_generation: u32,
        pos: [f64; 3],
        layer: usize,
        j: usize,
        t: f64,
        recoil_dir: impl FnOnce() -> [f64; 3],
        pending: &mut Vec<Particle>,
        budget: &mut EnergyBudget,
        tally: &mut T,
    ) {
        let elem = &self.lay(layer).elems[j];
        if t > elem.e_d_ev && t > elem.e_b_ev {
            let e_r = t - elem.e_b_ev;
            if elem.e_b_ev > 0.0 {
                budget.lattice += elem.e_b_ev;
                tally.lattice(
                    pos,
                    layer,
                    LatticeDeposit::Binding,
                    elem.e_b_ev,
                    parent_generation,
                );
            }
            let sp = &self.species[elem.species];
            let r = Particle {
                species: elem.species,
                z: elem.z,
                mass_amu: sp.ion.mass_amu(),
                energy_ev: e_r,
                pos,
                dir: recoil_dir(),
                layer,
                origin_layer: layer,
                generation: parent_generation + 1,
            };
            tally.recoil(&r);
            if self.config.follow_recoils && e_r >= sp.cutoff_ev {
                pending.push(r);
            } else {
                budget.rest += e_r;
                tally.stopped(&r);
            }
        } else if t > 0.0 {
            budget.lattice += t;
            tally.lattice(
                pos,
                layer,
                LatticeDeposit::Subthreshold,
                t,
                parent_generation,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Stack;
    use crate::ion::potential::{Potential, Screening};
    use crate::ion::scattering::TableSpec;
    use crate::ion::stopping::Ion;
    use crate::material::Material;

    fn si() -> Material {
        let mut m = Material::from_atom_fractions(&[(14, 1.0)], None).unwrap();
        m.set_displacement_energy_ev(14, 15.0).unwrap();
        m
    }

    fn small_table() -> ScatteringTable {
        let pot = Potential::new(Screening::ZblUniversal, 14.0, 14.0);
        ScatteringTable::build(
            &pot,
            &TableSpec {
                eps_min: 1e-6,
                eps_max: 1e3,
                beta_min: 1e-5,
                beta_max: 1e2,
                per_decade: 8,
            },
        )
    }

    #[test]
    fn weak_partner_surface_test() {
        let stack = Stack::semi_infinite(si());
        let table = small_table();
        let ls = crate::ion::stopping::lindhard_scharff::LindhardScharff::new();
        let bca = Bca::new(
            Beam::normal(Ion::new(14).unwrap(), 1e3, 1),
            &stack,
            BcaConfig::new(5.0, 2.0),
            &ls,
            &table,
        )
        .unwrap();
        let b = 2e-10;
        let at = |x: f64, dir: [f64; 3]| Particle {
            species: 0,
            z: 14,
            mass_amu: 28.0,
            energy_ev: 10.0,
            pos: [x, 0.0, 0.0],
            dir,
            layer: 0,
            origin_layer: 0,
            generation: 0,
        };
        let n = 3600;
        let azimuths = (0..n).map(|i| 2.0 * PI * (i as f64 + 0.5) / n as f64);
        let beyond = |p: &Particle| {
            azimuths
                .clone()
                .filter(|&az| bca.partner_beyond_surface(p, b, az.sin_cos()))
                .count() as f64
                / n as f64
        };
        // Moving parallel to the surface: on the surface half of the
        // partners are in vacuum, at depth b/2 a third (offset_x < -1/2),
        // at depth b none. Moving along the normal, none.
        let par = [0.0, 1.0, 0.0];
        assert!((beyond(&at(0.0, par)) - 0.5).abs() < 1e-3);
        assert!((beyond(&at(0.5 * b, par)) - 1.0 / 3.0).abs() < 1e-3);
        assert_eq!(beyond(&at(1.0001 * b, par)), 0.0);
        assert_eq!(beyond(&at(0.0, [1.0, 0.0, 0.0])), 0.0);
        // The partner is on the side opposite to the deflection.
        let p = at(0.0, par);
        for az in azimuths {
            let deflected = kinematics::rotate(p.dir, 0.3, az);
            if deflected[0].abs() > 1e-6 {
                assert_eq!(
                    bca.partner_beyond_surface(&p, b, az.sin_cos()),
                    deflected[0] > 0.0
                );
            }
        }
    }

    fn straggling_bca<'a>(
        model: Option<StragglingModel>,
        stack: &'a Stack,
        table: &'a ScatteringTable,
        stopping: &'a (dyn ElectronicStopping + Sync),
    ) -> Bca<'a> {
        let mut cfg = BcaConfig::new(5.0, 2.0);
        cfg.straggling = model;
        Bca::new(
            Beam::normal(Ion::proton(), 1e6, 1),
            stack,
            cfg,
            stopping,
            table,
        )
        .unwrap()
    }

    #[test]
    fn straggling_reports_an_invalid_flight_energy_via_fall_through() {
        let table = small_table();
        let ls = crate::ion::stopping::lindhard_scharff::LindhardScharff::new();
        let m = si();
        let stack = Stack::semi_infinite(m);
        let bca = straggling_bca(Some(StragglingModel::Bohr), &stack, &table, &ls);
        let from = [0.0, 0.0, 0.0];
        // A hoisted constant must never be applied to a non-physical energy:
        // the guard drops the flight onto the general paths, which report
        // `InvalidEnergy` — the mean loss first, then the straggling
        // fall-through, so the guarantee holds even if a future stopping
        // model accepted such an energy.
        for energy_ev in [-1.0, 0.0, f64::NAN, f64::INFINITY] {
            let mut p = Particle {
                species: 0,
                z: 1,
                mass_amu: Ion::proton().mass_amu(),
                energy_ev,
                pos: [1e-9, 0.0, 0.0],
                dir: [1.0, 0.0, 0.0],
                layer: 0,
                origin_layer: 0,
                generation: 0,
            };
            let mut rng = crate::rng::stream(1, 0);
            let mut budget = EnergyBudget {
                incident: 1e6,
                ..EnergyBudget::default()
            };
            let mut tally = SummaryTally::new(1e-9, 4);
            let mut seg = StraggleSegment::default();
            let r = bca.electronic_nonlocal(
                &mut p,
                from,
                1e-9,
                &mut rng,
                &mut budget,
                &mut tally,
                &mut seg,
            );
            assert!(
                matches!(r, Err(StoppingError::InvalidEnergy(e)) if e == energy_ev || energy_ev.is_nan()),
                "energy {energy_ev}: {r:?}"
            );
        }
        // A physical energy still draws on the hoisted path without error.
        let mut p = Particle {
            species: 0,
            z: 1,
            mass_amu: Ion::proton().mass_amu(),
            energy_ev: 1e6,
            pos: [1e-9, 0.0, 0.0],
            dir: [1.0, 0.0, 0.0],
            layer: 0,
            origin_layer: 0,
            generation: 0,
        };
        let mut rng = crate::rng::stream(1, 0);
        let mut budget = EnergyBudget {
            incident: 1e6,
            ..EnergyBudget::default()
        };
        let mut tally = SummaryTally::new(1e-9, 4);
        let mut seg = StraggleSegment::default();
        assert!(bca
            .electronic_nonlocal(
                &mut p,
                from,
                1e-9,
                &mut rng,
                &mut budget,
                &mut tally,
                &mut seg
            )
            .is_ok());
    }
}
