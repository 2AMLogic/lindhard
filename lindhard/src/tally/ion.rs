//! The full ion tally: ranges, damage and escapes, wired to the BCA engine.
//!
//! [`IonTally`] implements [`BcaTally`]. Build one prototype with
//! [`IonTally::new`] and hand clones to [`crate::ion::bca::Bca::run`]; the
//! merged tally turns into a plain-data [`IonReport`] with
//! [`IonTally::report`].
//!
//! Units: positions and lengths in metres, energies in eV, angles in radians.
//! Totals are summed over all histories; divide by
//! [`IonReport::histories`] for per-ion values (the escape coefficients are
//! already per ion).
//!
//! # Coordinates
//!
//! Depth is the coordinate `x`. The lateral and radial quantities of stopped
//! primaries are measured from the *beam axis*: the line along `x` through
//! the point where primaries start, which is the geometry's
//! [`entry_point`](Geometry::entry_point) unless
//! [`Bca::with_entry_point`](crate::ion::bca::Bca::with_entry_point) chose
//! another. It is `y = z = 0` for a layer stack. Particle positions and the
//! voxel tally ([`super::VoxelTally`]) stay in geometry coordinates.
//!
//! # Determinism
//!
//! Counts are integers, moments use the mergeable accumulator of
//! [`super::moments`], and energy sums are plain `f64` sums; all are merged
//! field by field in the order [`crate::rng::run_particles`] calls `merge`
//! (chunk order). For a fixed `chunk_size` the result is bit-identical at any
//! thread count (`lindhard/tests/tally.rs`). Nothing is stored in a hash map.

use serde::{Deserialize, Serialize};

use super::hist::{Binning, Histogram, WeightedHistogram};
use super::moments::{MomentSummary, Moments};
use super::pearson::{DualPearson, DualPearsonFit, PearsonError, PearsonIv};
use crate::geometry::Geometry;
use crate::ion::bca::{BcaTally, ElectronicChannel, EnergyBudget, Face, LatticeDeposit, Particle};
use crate::ion::damage::{damage_energy_ev, kinchin_pease, nrt_displacements};
use crate::material::MaterialError;

/// Binnings for an [`IonTally`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct IonTallyConfig {
    /// Depth `x`, m: range histograms (overall and per layer) and the
    /// defect depth histograms.
    pub depth: Binning,
    /// Lateral offsets `y - y0` and `z - z0` of stopped primaries from the
    /// beam axis `(y0, z0)`, m.
    pub lateral: Binning,
    /// Radial distance `((y - y0)^2 + (z - z0)^2)^(1/2)` of stopped
    /// primaries from the beam axis, m.
    pub radial: Binning,
    /// Kinetic energy outside the target of escaping particles, eV.
    pub escape_energy: Binning,
    /// Polar angle of escaping particles from the outward surface normal,
    /// rad (`0` is along the normal, `π/2` grazing).
    pub escape_polar: Binning,
}

/// Displacement-model estimates (NRT and Kinchin-Pease) from the PKA damage
/// energies. **Not** a count of simulated defects: see [`CascadeDefects`]
/// and [`crate::ion::damage`] for why the two are kept apart.
///
/// In a layer with more than one element, the Lindhard partition uses the
/// PKA's own `Z1`/`A1` and the layer's atom-fraction mean `Z2`/`A2`. NRT is
/// defined for monatomic targets, so this is an approximation and this
/// crate's own convention: see
/// [the compound-target section](crate::ion::damage#compound-and-multi-element-targets-an-approximation)
/// of [`crate::ion::damage`].
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct NrtDamage {
    /// Primary knock-on atoms: target atoms displaced by the beam particle.
    pub pka_count: u64,
    /// Sum of the PKA energies `T` (energy transferred, before the lattice
    /// binding is subtracted), eV.
    pub pka_energy_ev: f64,
    /// Sum of the PKA damage energies `T_dam` (Lindhard partition), eV.
    pub damage_energy_ev: f64,
    /// Sum of the NRT displacements `N_NRT(T_dam)` over PKAs.
    pub nrt_displacements: f64,
    /// Sum of the Kinchin-Pease displacements `N_KP(T_dam)` over PKAs.
    pub kinchin_pease_displacements: f64,
}

impl NrtDamage {
    fn merge(&mut self, o: &NrtDamage) {
        self.pka_count += o.pka_count;
        self.pka_energy_ev += o.pka_energy_ev;
        self.damage_energy_ev += o.damage_energy_ev;
        self.nrt_displacements += o.nrt_displacements;
        self.kinchin_pease_displacements += o.kinchin_pease_displacements;
    }
}

/// Defects counted event by event in the simulated cascades.
///
/// * `displacements`: target atoms given more than `E_d` (recoils created).
/// * `replacements`: a moving atom came to rest, immediately after the
///   collision in which it displaced an atom of its own element, at that
///   atom's site, so it fills the site. In this engine a particle stops when
///   its energy falls below its cutoff, so this count depends on the cutoffs
///   (a recoil cutoff near `E_d` gives the most replacements). When a recoil
///   is not followed (below its cutoff, or with
///   [`BcaConfig::follow_recoils`](crate::ion::bca::BcaConfig::follow_recoils)
///   `= false`), the engine reports `stopped(&r)` straight after
///   `recoil(&r)`, which clears the pending site, so the displacer cannot
///   score a replacement in that collision. With `follow_recoils = false` the
///   replacement count is therefore always 0.
/// * `vacancies = displacements - replacements`.
/// * `interstitials`: recoils that came to rest in the target and did not
///   fill a site. Implanted beam particles are not counted here (see the
///   range tally). Recoils that leave the target create a vacancy and no
///   interstitial, so the two counts differ.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct CascadeDefects {
    /// Atoms displaced.
    pub displacements: u64,
    /// Replacement events.
    pub replacements: u64,
    /// Vacancies left.
    pub vacancies: u64,
    /// Interstitials left.
    pub interstitials: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Default)]
struct DefectCounts {
    displacements: u64,
    replacements: u64,
    interstitials: u64,
}

impl DefectCounts {
    fn merge(&mut self, o: &DefectCounts) {
        self.displacements += o.displacements;
        self.replacements += o.replacements;
        self.interstitials += o.interstitials;
    }

    fn report(&self) -> CascadeDefects {
        CascadeDefects {
            displacements: self.displacements,
            replacements: self.replacements,
            vacancies: self.displacements - self.replacements,
            interstitials: self.interstitials,
        }
    }
}

/// Per-layer constants for the damage models (not merged).
#[derive(Debug, Clone, PartialEq)]
struct LayerConsts {
    /// `(Z, E_d, E_b)` of each element, eV.
    elems: Vec<(u8, f64, f64)>,
    /// Atom-fraction mean atomic number.
    mean_z: f64,
    /// Mean atomic weight, u.
    mean_a: f64,
}

#[derive(Debug, Clone, PartialEq)]
struct LayerAcc {
    stopped: Moments,
    depth_hist: Histogram,
    nrt: NrtDamage,
    defects: DefectCounts,
}

/// The raw per-species defect tallies of [`IonTally`]: the counts of
/// [`DefectCounts`] by depth, for one species index. The vacancies are
/// formed at report time, as [`DefectCounts::report`] forms them.
#[derive(Debug, Clone, PartialEq)]
struct SpeciesHists {
    displacements: Histogram,
    replacements: Histogram,
    interstitials: Histogram,
}

impl SpeciesHists {
    fn new(c: &IonTallyConfig) -> Self {
        Self {
            displacements: Histogram::new(c.depth),
            replacements: Histogram::new(c.depth),
            interstitials: Histogram::new(c.depth),
        }
    }

    fn merge(&mut self, o: &Self) {
        self.displacements.merge(&o.displacements);
        self.replacements.merge(&o.replacements);
        self.interstitials.merge(&o.interstitials);
    }
}

/// Vacancies from a displacement and a replacement histogram on the same
/// binning: the difference, bin by bin and in the underflow and overflow.
fn vacancies(displacements: &Histogram, replacements: &Histogram) -> Histogram {
    assert_eq!(
        displacements.binning, replacements.binning,
        "vacancies need two histograms on one binning"
    );
    let mut vacancies = displacements.clone();
    for (v, r) in vacancies.counts.iter_mut().zip(&replacements.counts) {
        *v -= r;
    }
    vacancies.underflow -= replacements.underflow;
    vacancies.overflow -= replacements.overflow;
    vacancies
}

#[derive(Debug, Clone, PartialEq)]
struct FaceAcc {
    count: u64,
    energy_ev: f64,
    energy_hist: Histogram,
    polar_hist: Histogram,
}

impl FaceAcc {
    fn new(c: &IonTallyConfig) -> Self {
        Self {
            count: 0,
            energy_ev: 0.0,
            energy_hist: Histogram::new(c.escape_energy),
            polar_hist: Histogram::new(c.escape_polar),
        }
    }

    fn merge(&mut self, o: &FaceAcc) {
        self.count += o.count;
        self.energy_ev += o.energy_ev;
        self.energy_hist.merge(&o.energy_hist);
        self.polar_hist.merge(&o.polar_hist);
    }

    fn report(&self, histories: u64) -> FaceEscape {
        FaceEscape {
            count: self.count,
            per_ion: per(self.count as f64, histories),
            energy_ev: self.energy_ev,
            mean_energy_ev: if self.count > 0 {
                self.energy_ev / self.count as f64
            } else {
                0.0
            },
            energy_histogram: self.energy_hist.clone(),
            polar_histogram: self.polar_hist.clone(),
        }
    }
}

fn per(x: f64, histories: u64) -> f64 {
    if histories == 0 {
        0.0
    } else {
        x / histories as f64
    }
}

/// The site of the most recent displacement, for replacement detection.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Site {
    pos: [f64; 3],
    z: u8,
    species: usize,
    displacer_generation: u32,
}

/// The replacement rule of [`CascadeDefects`], shared with the per-element
/// voxel tally ([`crate::tally::VoxelTally`]) so both count the same events.
///
/// Feed it the engine's hooks: [`Self::recoil`] on every `recoil`,
/// [`Self::clear`] on `begin_history`, `escaped`, `end_history` and on a
/// `lattice` deposit of kind [`LatticeDeposit::Subthreshold`], and
/// [`Self::stopped`] on every `stopped`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct ReplacementTracker {
    site: Option<Site>,
}

impl ReplacementTracker {
    /// Forget the pending displacement site.
    pub(crate) fn clear(&mut self) {
        self.site = None;
    }

    /// A target atom was displaced: remember its site.
    pub(crate) fn recoil(&mut self, r: &Particle) {
        self.site = Some(Site {
            pos: r.pos,
            z: r.z,
            species: r.species,
            displacer_generation: r.generation.saturating_sub(1),
        });
    }

    /// A particle stopped. If it fills the pending site, returns the species
    /// of the displaced atom; either way the pending site is cleared.
    pub(crate) fn stopped(&mut self, p: &Particle) -> Option<usize> {
        let hit = match self.site {
            Some(s) if s.pos == p.pos && s.z == p.z && s.displacer_generation == p.generation => {
                Some(s.species)
            }
            _ => None,
        };
        self.site = None;
        hit
    }
}

/// Range, damage and escape tally for the BCA engine. See the module docs.
#[derive(Debug, Clone, PartialEq)]
pub struct IonTally {
    config: IonTallyConfig,
    species_z: Vec<u8>,
    consts: Vec<LayerConsts>,
    histories: u64,
    budget: EnergyBudget,
    /// `(y0, z0)` of the beam axis, m: where the latest primary started.
    axis: [f64; 2],
    depth: Moments,
    lateral_y: Moments,
    lateral_z: Moments,
    radial: Moments,
    depth_hist: Histogram,
    lateral_y_hist: Histogram,
    lateral_z_hist: Histogram,
    radial_hist: Histogram,
    layers: Vec<LayerAcc>,
    displacement_hist: Histogram,
    replacement_hist: Histogram,
    interstitial_hist: Histogram,
    /// `[species] -> defect histograms` of that species of the run, as
    /// [`SpeciesEscape::species`] indexes it. Index 0, the beam, is kept but
    /// stays empty: a beam particle is never a displaced target atom, and a
    /// replacement is attributed to the displaced atom's species.
    species_defects: Vec<SpeciesHists>,
    /// Primary knock-on atoms (generation 1 recoils) by depth, all elements.
    knock_on_hist: Histogram,
    electronic_energy: WeightedHistogram,
    lattice_energy: WeightedHistogram,
    recoil_energy: WeightedHistogram,
    /// The electronic and the lattice profile by who lost the energy: the
    /// beam particles or the recoils.
    electronic_by_ions: WeightedHistogram,
    electronic_by_recoils: WeightedHistogram,
    lattice_by_ions: WeightedHistogram,
    lattice_by_recoils: WeightedHistogram,
    /// NRT displacements by PKA depth.
    nrt_hist: WeightedHistogram,
    /// Kinchin-Pease displacements by PKA depth.
    kp_hist: WeightedHistogram,
    /// `[species] -> (front, back)`.
    escapes: Vec<(FaceAcc, FaceAcc)>,
    /// Per-history scratch: not part of the result, reset every history.
    last_site: ReplacementTracker,
}

impl IonTally {
    /// Empty tally for `geometry`, with the particle species of the engine
    /// (`species_z`, as returned by [`crate::ion::bca::Bca::species_z`]:
    /// index 0 is the beam).
    ///
    /// One accumulator is built per **region** (`Particle.layer` is the
    /// region index: a stack layer, the flat voxel index of a grid, or a
    /// top-level solid of a CSG target), with the material the geometry
    /// fills it with — for a CSG target, regions and materials are not 1:1,
    /// so indexing by material would merge solids.
    ///
    /// Every element of every region's material must have `E_d` and `E_b`
    /// set (the engine requires the same).
    pub fn new(
        geometry: &dyn Geometry,
        species_z: &[u8],
        config: IonTallyConfig,
    ) -> Result<Self, MaterialError> {
        let n = geometry.n_regions();
        let mut consts = Vec::with_capacity(n);
        for region in 0..n {
            let m = geometry.material(geometry.material_index(region));
            let mut elems = Vec::new();
            let mut mean_z = 0.0;
            for (z, x) in m.atom_fractions() {
                elems.push((
                    z,
                    m.displacement_energy_ev(z)?,
                    m.lattice_binding_energy_ev(z)?,
                ));
                mean_z += x * f64::from(z);
            }
            consts.push(LayerConsts {
                elems,
                mean_z,
                mean_a: m.mean_atomic_weight(),
            });
        }
        let layers = (0..consts.len())
            .map(|_| LayerAcc {
                stopped: Moments::new(),
                depth_hist: Histogram::new(config.depth),
                nrt: NrtDamage::default(),
                defects: DefectCounts::default(),
            })
            .collect();
        let [_, y0, z0] = geometry.entry_point();
        Ok(Self {
            axis: [y0, z0],
            config,
            species_z: species_z.to_vec(),
            consts,
            histories: 0,
            budget: EnergyBudget::default(),
            depth: Moments::new(),
            lateral_y: Moments::new(),
            lateral_z: Moments::new(),
            radial: Moments::new(),
            depth_hist: Histogram::new(config.depth),
            lateral_y_hist: Histogram::new(config.lateral),
            lateral_z_hist: Histogram::new(config.lateral),
            radial_hist: Histogram::new(config.radial),
            layers,
            displacement_hist: Histogram::new(config.depth),
            replacement_hist: Histogram::new(config.depth),
            interstitial_hist: Histogram::new(config.depth),
            species_defects: species_z
                .iter()
                .map(|_| SpeciesHists::new(&config))
                .collect(),
            knock_on_hist: Histogram::new(config.depth),
            electronic_energy: WeightedHistogram::new(config.depth),
            lattice_energy: WeightedHistogram::new(config.depth),
            recoil_energy: WeightedHistogram::new(config.depth),
            electronic_by_ions: WeightedHistogram::new(config.depth),
            electronic_by_recoils: WeightedHistogram::new(config.depth),
            lattice_by_ions: WeightedHistogram::new(config.depth),
            lattice_by_recoils: WeightedHistogram::new(config.depth),
            nrt_hist: WeightedHistogram::new(config.depth),
            kp_hist: WeightedHistogram::new(config.depth),
            escapes: species_z
                .iter()
                .map(|_| (FaceAcc::new(&config), FaceAcc::new(&config)))
                .collect(),
            last_site: ReplacementTracker::default(),
        })
    }

    /// Histories tallied so far.
    pub fn histories(&self) -> u64 {
        self.histories
    }

    /// `E_d` and `E_b` of element `z` in layer `layer`.
    fn energies(&self, layer: usize, z: u8) -> (f64, f64) {
        self.consts[layer]
            .elems
            .iter()
            .find(|e| e.0 == z)
            .map(|e| (e.1, e.2))
            .expect("recoils are elements of their layer")
    }

    /// The plain-data result. With `fit_dual_pearson` the depth histogram is
    /// also fitted with [`DualPearson::fit`] (slower: a few thousand
    /// evaluations over the histogram).
    pub fn report(&self, fit_dual_pearson: bool) -> IonReport {
        let h = self.histories;
        let depth = self.depth.summary();
        let (pearson_iv, pearson_iv_error) = match depth {
            None => (None, None),
            Some(s) => match PearsonIv::from_moments(s.mean, s.std_dev, s.skewness, s.kurtosis) {
                Ok(p) => (Some(p), None),
                Err(e) => (None, Some(e)),
            },
        };
        let (dual_pearson, dual_pearson_error) = if fit_dual_pearson {
            match DualPearson::fit(&self.depth_hist) {
                Ok(f) => (Some(f), None),
                Err(e) => (None, Some(e)),
            }
        } else {
            (None, None)
        };
        let range = RangeReport {
            stopped: self.depth.n,
            beam_axis: Some(self.axis),
            depth,
            pearson_iv,
            pearson_iv_error,
            dual_pearson,
            dual_pearson_error,
            depth_histogram: self.depth_hist.clone(),
            lateral_y: self.lateral_y.summary(),
            lateral_z: self.lateral_z.summary(),
            radial: self.radial.summary(),
            lateral_y_histogram: self.lateral_y_hist.clone(),
            lateral_z_histogram: self.lateral_z_hist.clone(),
            radial_histogram: self.radial_hist.clone(),
            layers: self
                .layers
                .iter()
                .enumerate()
                .map(|(i, l)| LayerRange {
                    layer: i,
                    stopped: l.stopped.n,
                    depth: l.stopped.summary(),
                    depth_histogram: l.depth_hist.clone(),
                })
                .collect(),
        };
        let mut nrt = NrtDamage::default();
        let mut defects = DefectCounts::default();
        for l in &self.layers {
            nrt.merge(&l.nrt);
            defects.merge(&l.defects);
        }
        let vacancy_hist = vacancies(&self.displacement_hist, &self.replacement_hist);
        let by_element = ElementDamageReport {
            species: self
                .species_defects
                .iter()
                .enumerate()
                .map(|(i, s)| SpeciesDefectProfile {
                    species: i,
                    z: self.species_z[i],
                    beam: i == 0,
                    displacements: s.displacements.clone(),
                    vacancies: vacancies(&s.displacements, &s.replacements),
                    interstitials: s.interstitials.clone(),
                    replacements: s.replacements.clone(),
                })
                .collect(),
            knock_on_histogram: self.knock_on_hist.clone(),
        };
        let damage = DamageReport {
            nrt,
            cascade: defects.report(),
            layers: self
                .layers
                .iter()
                .enumerate()
                .map(|(i, l)| LayerDamage {
                    layer: i,
                    nrt: l.nrt,
                    cascade: l.defects.report(),
                })
                .collect(),
            vacancy_histogram: vacancy_hist,
            interstitial_histogram: self.interstitial_hist.clone(),
            replacement_histogram: self.replacement_hist.clone(),
            nrt_histogram: self.nrt_hist.clone(),
            kinchin_pease_histogram: self.kp_hist.clone(),
            by_element: Some(by_element),
        };
        let species: Vec<SpeciesEscape> = self
            .escapes
            .iter()
            .enumerate()
            .map(|(i, (f, b))| SpeciesEscape {
                species: i,
                z: self.species_z[i],
                beam: i == 0,
                front: f.report(h),
                back: b.report(h),
            })
            .collect();
        let sputtered: u64 = self.escapes.iter().skip(1).map(|e| e.0.count).sum();
        let escapes = EscapeReport {
            backscatter_coefficient: per(self.escapes[0].0.count as f64, h),
            transmission_coefficient: per(self.escapes[0].1.count as f64, h),
            energy_reflection_coefficient: if self.budget.incident > 0.0 {
                self.budget.backscattered / self.budget.incident
            } else {
                0.0
            },
            sputter_yield: per(sputtered as f64, h),
            species,
        };
        let energy = EnergyProfileReport {
            electronic: self.electronic_energy.clone(),
            lattice: self.lattice_energy.clone(),
            recoil: self.recoil_energy.clone(),
            split: Some(EnergySplitReport {
                electronic_by_ions: self.electronic_by_ions.clone(),
                electronic_by_recoils: self.electronic_by_recoils.clone(),
                lattice_by_ions: self.lattice_by_ions.clone(),
                lattice_by_recoils: self.lattice_by_recoils.clone(),
            }),
        };
        IonReport {
            histories: h,
            species_z: self.species_z.clone(),
            budget: self.budget,
            range,
            damage,
            energy,
            escapes,
        }
    }
}

impl BcaTally for IonTally {
    fn begin_history(&mut self, _index: u64) {
        self.last_site.clear();
    }

    fn primary_start(&mut self, pos: [f64; 3]) {
        self.axis = [pos[1], pos[2]];
    }

    fn electronic(
        &mut self,
        p: &Particle,
        from: [f64; 3],
        channel: ElectronicChannel,
        energy_ev: f64,
    ) {
        let (all, part) = if p.is_primary() {
            (&mut self.electronic_energy, &mut self.electronic_by_ions)
        } else {
            (&mut self.electronic_energy, &mut self.electronic_by_recoils)
        };
        match channel {
            ElectronicChannel::NonLocal => {
                let x0 = from[0];
                let x1 = p.pos[0];
                all.fill_segment(x0, x1, energy_ev);
                part.fill_segment(x0, x1, energy_ev);
            }
            ElectronicChannel::Local => {
                all.fill(p.pos[0], energy_ev);
                part.fill(p.pos[0], energy_ev);
            }
        }
    }

    fn lattice(
        &mut self,
        at: [f64; 3],
        _layer: usize,
        kind: LatticeDeposit,
        energy_ev: f64,
        generation: u32,
    ) {
        self.lattice_energy.fill(at[0], energy_ev);
        if generation == 0 {
            self.lattice_by_ions.fill(at[0], energy_ev);
        } else {
            self.lattice_by_recoils.fill(at[0], energy_ev);
        }
        if kind == LatticeDeposit::Subthreshold {
            self.last_site.clear();
        }
    }

    fn recoil(&mut self, r: &Particle) {
        let layer = r.layer;
        let (e_d, e_b) = self.energies(layer, r.z);
        let acc = &mut self.layers[layer];
        acc.defects.displacements += 1;
        self.displacement_hist.fill(r.pos[0]);
        self.species_defects[r.species].displacements.fill(r.pos[0]);
        if r.generation == 1 {
            // A PKA: the transfer T is the recoil energy plus the binding
            // energy the engine left in the lattice.
            self.knock_on_hist.fill(r.pos[0]);
            let c = &self.consts[layer];
            let t = r.energy_ev + e_b;
            let t_dam = damage_energy_ev(t, f64::from(r.z), r.mass_amu, c.mean_z, c.mean_a);
            acc.nrt.pka_count += 1;
            acc.nrt.pka_energy_ev += t;
            self.recoil_energy.fill(r.pos[0], t);
            acc.nrt.damage_energy_ev += t_dam;
            let n_nrt = nrt_displacements(t_dam, e_d);
            let n_kp = kinchin_pease(t_dam, e_d);
            acc.nrt.nrt_displacements += n_nrt;
            acc.nrt.kinchin_pease_displacements += n_kp;
            self.nrt_hist.fill(r.pos[0], n_nrt);
            self.kp_hist.fill(r.pos[0], n_kp);
        }
        self.last_site.recoil(r);
    }

    fn stopped(&mut self, p: &Particle) {
        // A replacement is attributed to the species of the displaced atom
        // whose site was filled, as the voxel tally attributes it.
        let replaced = self.last_site.stopped(p);
        let x = p.pos[0];
        // The rest energy of every stopped particle is lattice energy, so the
        // profile integrates to `budget.lattice + budget.rest`.
        self.lattice_energy.fill(x, p.energy_ev);
        if p.is_primary() {
            self.lattice_by_ions.fill(x, p.energy_ev);
        } else {
            self.lattice_by_recoils.fill(x, p.energy_ev);
        }
        if let Some(species) = replaced {
            self.layers[p.layer].defects.replacements += 1;
            self.replacement_hist.fill(x);
            self.species_defects[species].replacements.fill(x);
        } else if !p.is_primary() {
            self.layers[p.layer].defects.interstitials += 1;
            self.interstitial_hist.fill(x);
            self.species_defects[p.species].interstitials.fill(x);
        }
        if p.is_primary() {
            let (y, z) = (p.pos[1] - self.axis[0], p.pos[2] - self.axis[1]);
            let r = y.hypot(z);
            self.depth.push(x);
            self.lateral_y.push(y);
            self.lateral_z.push(z);
            self.radial.push(r);
            self.depth_hist.fill(x);
            self.lateral_y_hist.fill(y);
            self.lateral_z_hist.fill(z);
            self.radial_hist.fill(r);
            let l = &mut self.layers[p.layer];
            l.stopped.push(x);
            l.depth_hist.fill(x);
        }
    }

    fn escaped(&mut self, p: &Particle, face: Face) {
        self.last_site.clear();
        let polar = p.dir[0].abs().min(1.0).acos();
        let pair = &mut self.escapes[p.species];
        let acc = match face {
            Face::Front => &mut pair.0,
            Face::Back => &mut pair.1,
            // A side escape — a voxel-grid side wall or a CSG solid's
            // lateral face — is counted in `EnergyBudget::lateral` but
            // deliberately left out of the face-escape spectra
            // (escape_spectra.csv); see docs/cli.md, "Lateral escapes".
            Face::Side => return,
        };
        acc.count += 1;
        acc.energy_ev += p.energy_ev;
        acc.energy_hist.fill(p.energy_ev);
        acc.polar_hist.fill(polar);
    }

    fn end_history(&mut self, _index: u64, budget: &EnergyBudget) {
        self.histories += 1;
        self.budget.add(budget);
        self.last_site.clear();
    }

    /// Field-wise merge.
    ///
    /// # Panics
    /// If `other` was built with a different stack, species list or
    /// configuration.
    fn merge(&mut self, o: Self) {
        assert!(
            self.config == o.config && self.species_z == o.species_z && self.consts == o.consts,
            "merging ion tallies built for different runs"
        );
        // A tally with no history still holds the geometry's default axis,
        // which an entry override replaces.
        if o.histories > 0 {
            self.axis = o.axis;
        }
        self.histories += o.histories;
        self.budget.add(&o.budget);
        self.depth.merge(&o.depth);
        self.lateral_y.merge(&o.lateral_y);
        self.lateral_z.merge(&o.lateral_z);
        self.radial.merge(&o.radial);
        self.depth_hist.merge(&o.depth_hist);
        self.lateral_y_hist.merge(&o.lateral_y_hist);
        self.lateral_z_hist.merge(&o.lateral_z_hist);
        self.radial_hist.merge(&o.radial_hist);
        for (a, b) in self.layers.iter_mut().zip(&o.layers) {
            a.stopped.merge(&b.stopped);
            a.depth_hist.merge(&b.depth_hist);
            a.nrt.merge(&b.nrt);
            a.defects.merge(&b.defects);
        }
        self.displacement_hist.merge(&o.displacement_hist);
        self.replacement_hist.merge(&o.replacement_hist);
        self.interstitial_hist.merge(&o.interstitial_hist);
        for (a, b) in self.species_defects.iter_mut().zip(&o.species_defects) {
            a.merge(b);
        }
        self.knock_on_hist.merge(&o.knock_on_hist);
        self.electronic_energy.merge(&o.electronic_energy);
        self.lattice_energy.merge(&o.lattice_energy);
        self.recoil_energy.merge(&o.recoil_energy);
        self.electronic_by_ions.merge(&o.electronic_by_ions);
        self.electronic_by_recoils.merge(&o.electronic_by_recoils);
        self.lattice_by_ions.merge(&o.lattice_by_ions);
        self.lattice_by_recoils.merge(&o.lattice_by_recoils);
        self.nrt_hist.merge(&o.nrt_hist);
        self.kp_hist.merge(&o.kp_hist);
        for (a, b) in self.escapes.iter_mut().zip(&o.escapes) {
            a.0.merge(&b.0);
            a.1.merge(&b.1);
        }
    }
}

/// Everything an [`IonTally`] measured, as plain data.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IonReport {
    /// Primary histories.
    pub histories: u64,
    /// Atomic number by species index (0 is the beam).
    pub species_z: Vec<u8>,
    /// Summed energy budget of all histories, eV.
    pub budget: EnergyBudget,
    /// Range distributions of the stopped beam particles.
    pub range: RangeReport,
    /// Damage: model estimates and cascade counts, side by side.
    pub damage: DamageReport,
    /// Where the energy of the beam went, by depth.
    pub energy: EnergyProfileReport,
    /// Backscattering, transmission and sputtering.
    pub escapes: EscapeReport,
}

/// Range distributions of beam particles that came to rest in the target.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RangeReport {
    /// Beam particles at rest in the target.
    pub stopped: u64,
    /// `(y0, z0)` of the beam axis the lateral and radial quantities below
    /// are measured from, m (see the module docs). `None` only for a report
    /// saved before it was recorded, whose lateral and radial quantities are
    /// measured from `y = z = 0`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beam_axis: Option<[f64; 2]>,
    /// Depth moments (`Rp`, `ΔRp`, `γ`, `β`), m. `None` with fewer than two
    /// stopped particles.
    pub depth: Option<MomentSummary>,
    /// Pearson IV with the depth moments, if they are in the type IV region.
    pub pearson_iv: Option<PearsonIv>,
    /// Why `pearson_iv` is `None`, when there were moments to try.
    pub pearson_iv_error: Option<PearsonError>,
    /// Dual-Pearson fit to the depth histogram, if requested and possible.
    pub dual_pearson: Option<DualPearsonFit>,
    /// Why the requested dual-Pearson fit failed.
    pub dual_pearson_error: Option<PearsonError>,
    /// Depth histogram, m.
    pub depth_histogram: Histogram,
    /// Moments of the lateral offset `y - y0` from the beam axis, m.
    pub lateral_y: Option<MomentSummary>,
    /// Moments of the lateral offset `z - z0` from the beam axis, m.
    pub lateral_z: Option<MomentSummary>,
    /// Moments of the radial distance from the beam axis through the entry
    /// point, m.
    pub radial: Option<MomentSummary>,
    /// Histogram of `y - y0`, m.
    pub lateral_y_histogram: Histogram,
    /// Histogram of `z - z0`, m.
    pub lateral_z_histogram: Histogram,
    /// Histogram of the radial distance, m.
    pub radial_histogram: Histogram,
    /// The same depth statistics per layer (by where the particle stopped).
    pub layers: Vec<LayerRange>,
}

/// Depth statistics of the beam particles that stopped in one layer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LayerRange {
    /// Layer index (0 is the front layer).
    pub layer: usize,
    /// Beam particles at rest in this layer.
    pub stopped: u64,
    /// Their depth moments, m.
    pub depth: Option<MomentSummary>,
    /// Their depth histogram, m (overall binning).
    pub depth_histogram: Histogram,
}

/// Energy deposited by depth, on the binning of the range histogram, eV
/// summed over all histories (divide by [`IonReport::histories`] for per-ion
/// values). Each profile plus its underflow and overflow equals the matching
/// [`EnergyBudget`] total; energy that leaves the target has no depth and is
/// in no profile.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EnergyProfileReport {
    /// Electronic loss of all particles: `electronic_nonlocal` (spread along
    /// each flight segment) plus `electronic_local` (at the collision).
    /// Sums to `budget.electronic_nonlocal + budget.electronic_local`.
    pub electronic: WeightedHistogram,
    /// Energy left in the lattice: subthreshold, weak-collision and binding
    /// deposits at the collision, and the energy of each particle where it
    /// stopped. Sums to `budget.lattice + budget.rest`.
    pub lattice: WeightedHistogram,
    /// Energy `T` transferred to primary knock-on atoms (generation 1), at
    /// the recoil depth. Sums to [`NrtDamage::pka_energy_ev`]. This is a
    /// share of the other two profiles in a later stage, not an extra
    /// channel: do not add it to them.
    pub recoil: WeightedHistogram,
    /// The electronic and the lattice profile again, each split into the
    /// part lost by the beam particles and the part lost by the recoils.
    /// Present for every new run. Older saved reports lack this breakdown.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub split: Option<EnergySplitReport>,
}

/// Who lost the energy of [`EnergyProfileReport`]: the beam particle of a
/// history (generation 0, "ions") or a recoil of any generation. Each pair
/// sums to the all-particle profile of the same name, bin by bin and in the
/// underflow and overflow, up to floating-point rounding (the three sums are
/// accumulated separately).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EnergySplitReport {
    /// Electronic loss of the beam particles. With
    /// [`Self::electronic_by_recoils`] it sums to
    /// [`EnergyProfileReport::electronic`].
    pub electronic_by_ions: WeightedHistogram,
    /// Electronic loss of the recoils.
    pub electronic_by_recoils: WeightedHistogram,
    /// Energy left in the lattice by the beam particles: its subthreshold
    /// and weak-collision transfers, the binding energy of the recoils it
    /// displaces, and its rest energy. With [`Self::lattice_by_recoils`] it
    /// sums to [`EnergyProfileReport::lattice`].
    pub lattice_by_ions: WeightedHistogram,
    /// Energy left in the lattice by the recoils: their subthreshold and
    /// weak-collision transfers, the binding energy of the recoils they
    /// displace, and their rest energy where they stop, including a recoil
    /// that is not followed.
    pub lattice_by_recoils: WeightedHistogram,
}

/// Damage, as two separate kinds of result. See [`crate::ion::damage`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DamageReport {
    /// NRT / Kinchin-Pease model estimates, all layers.
    pub nrt: NrtDamage,
    /// Simulated cascade defect counts, all layers.
    pub cascade: CascadeDefects,
    /// Both, per layer (by the layer of the event).
    pub layers: Vec<LayerDamage>,
    /// Depth histogram of vacancies, m.
    pub vacancy_histogram: Histogram,
    /// Depth histogram of interstitials, m.
    pub interstitial_histogram: Histogram,
    /// Depth histogram of replacements, m.
    pub replacement_histogram: Histogram,
    /// NRT displacement estimate by depth of the PKA, m. A model estimate
    /// (damage-energy based, no cascade spread), not an event count; its sum
    /// over bins, underflow and overflow is `nrt.nrt_displacements`.
    pub nrt_histogram: WeightedHistogram,
    /// Kinchin-Pease displacement estimate by PKA depth, m; sums to
    /// `nrt.kinchin_pease_displacements`.
    pub kinchin_pease_histogram: WeightedHistogram,
    /// The cascade defect depth histograms again, one set per target
    /// element, and the primary knock-on atoms by depth. Present for every
    /// new run. Older saved reports lack them.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub by_element: Option<ElementDamageReport>,
}

/// The cascade defects of [`DamageReport`] per target element, and the
/// primary knock-on atoms by depth. The histograms above are sums over the
/// elements; these keep the elements apart, so a compound target has one
/// vacancy profile per element. They are always on: no input key.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ElementDamageReport {
    /// One entry per species index of the run ([`IonReport::species_z`]),
    /// the target elements in order of first appearance after index 0, the
    /// beam. The beam's entry is always empty: a beam particle is never a
    /// displaced target atom, and a replacement is attributed to the
    /// displaced atom's species.
    pub species: Vec<SpeciesDefectProfile>,
    /// Primary knock-on atoms by depth, m: one count for every target atom
    /// displaced by a beam particle (a recoil of generation 1), of every
    /// element. Its sum over the bins, the underflow and the overflow is
    /// [`NrtDamage::pka_count`].
    pub knock_on_histogram: Histogram,
}

/// The cascade defect depth profiles of one species, as [`CascadeDefects`]
/// counts them. Summed over the species, each profile is the all-element
/// histogram of the same name in [`DamageReport`], bin by bin and in the
/// underflow and overflow. With
/// [`BcaConfig::follow_recoils`](crate::ion::bca::BcaConfig::follow_recoils)
/// `= false` nothing replaces a displaced atom, so the vacancies are the
/// primary knock-ons of the species and the interstitials the same atoms
/// resting where they were created, as for the all-element counts.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpeciesDefectProfile {
    /// Species index.
    pub species: usize,
    /// Atomic number.
    pub z: u8,
    /// True for the beam species (index 0), false for a target element.
    pub beam: bool,
    /// Depth histogram of the atoms of this species that were displaced, m.
    pub displacements: Histogram,
    /// Depth histogram of the vacancies of this species, m: `displacements`
    /// minus `replacements`.
    pub vacancies: Histogram,
    /// Depth histogram of the interstitials of this species, m: recoils of
    /// this species that came to rest in the target without filling a site.
    pub interstitials: Histogram,
    /// Depth histogram of the replacements of this species, m, at the site
    /// of the displaced atom, which is an atom of this species.
    pub replacements: Histogram,
}

/// Damage in one layer.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LayerDamage {
    /// Layer index.
    pub layer: usize,
    /// Model estimates for PKAs created in this layer.
    pub nrt: NrtDamage,
    /// Cascade counts for events in this layer.
    pub cascade: CascadeDefects,
}

/// Particles leaving the target.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EscapeReport {
    /// Beam particles leaving the front face, per incident ion.
    pub backscatter_coefficient: f64,
    /// Beam particles leaving the back face, per incident ion.
    pub transmission_coefficient: f64,
    /// Energy carried out of the front face by beam particles, as a fraction
    /// of the incident energy.
    pub energy_reflection_coefficient: f64,
    /// Target atoms leaving the front face, all species, per incident ion.
    pub sputter_yield: f64,
    /// Per species (index 0 is the beam).
    pub species: Vec<SpeciesEscape>,
}

/// Escapes of one species through each face.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpeciesEscape {
    /// Species index.
    pub species: usize,
    /// Atomic number.
    pub z: u8,
    /// True for the beam species (front escapes are backscattering), false
    /// for a target element (front escapes are sputtering).
    pub beam: bool,
    /// Through the front face (`x = 0`).
    pub front: FaceEscape,
    /// Through the back face of a finite stack.
    pub back: FaceEscape,
}

/// Count and spectra of particles leaving through one face.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FaceEscape {
    /// Particles.
    pub count: u64,
    /// Particles per incident ion (backscatter or transmission coefficient,
    /// or partial sputter yield).
    pub per_ion: f64,
    /// Sum of their energies outside the target, eV.
    pub energy_ev: f64,
    /// Mean energy outside the target, eV (0 if none escaped).
    pub mean_energy_ev: f64,
    /// Energy spectrum, eV.
    pub energy_histogram: Histogram,
    /// Polar angle from the outward normal, rad.
    pub polar_histogram: Histogram,
}
