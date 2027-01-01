//! The photon transport loop.

use crate::geometry::{ExitOutcome, Face, Flight, Geometry};
use crate::material::MaterialError;
use rand_core::Rng;
use serde::Serialize;

use crate::rng::{run_particles, uniform, ParticleRng};
use crate::tally::PhotonTally;
use crate::vec3::{norm, normalize, V3};

use super::data::{AtomPhotonData, PhotonTable, ENERGY_MAX_EV, ENERGY_MIN_EV, Z_MAX};
use super::sample::{rotate, sample_incoherent, CoherentSampler};

/// 1 barn in m².
const BARN_M2: f64 = 1.0e-28;

/// Errors from setting up or running photon transport.
#[derive(Debug, thiserror::Error)]
pub enum PhotonTransportError {
    /// A material contains an element the photon table lacks.
    #[error("the photon table has no data for element Z = {z}")]
    MissingElement {
        /// Atomic number.
        z: u8,
    },
    /// A material is unusable.
    #[error("material error: {0}")]
    Material(#[from] MaterialError),
    /// The source energy is outside the range the table covers for the
    /// target's elements (within 1 keV to 1 MeV).
    #[error(
        "source energy {energy_ev} eV is outside the photon table range \
         {min_ev}..={max_ev} eV"
    )]
    EnergyOutOfRange {
        /// The offending energy, eV.
        energy_ev: f64,
        /// Lowest energy covered, eV.
        min_ev: f64,
        /// Highest energy covered, eV.
        max_ev: f64,
    },
    /// The source direction is not a finite non-zero vector.
    #[error("source direction must be a finite non-zero vector")]
    BadDirection,
    /// The source position is not finite.
    #[error("source position must be finite")]
    BadPosition,
}

/// A monoenergetic, mono-directional point source of photons.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhotonSource {
    /// Photon energy, eV (within the table range, 1 keV to 1 MeV).
    pub energy_ev: f64,
    /// Where the photons start, m; `None` for the geometry's entry point.
    pub position: Option<[f64; 3]>,
    /// Direction of flight (normalised internally); `+x` for [`Self::beam`].
    pub direction: [f64; 3],
}

impl PhotonSource {
    /// A beam of photons of `energy_ev` entering at the geometry's entry
    /// point along `+x`.
    pub fn beam(energy_ev: f64) -> Self {
        Self {
            energy_ev,
            position: None,
            direction: [1.0, 0.0, 0.0],
        }
    }
}

/// How the history of one photon ended.
#[derive(Debug, Clone, PartialEq)]
pub enum PhotonOutcome {
    /// It left the target through `face` with `energy_ev`, flying along
    /// `direction` (a unit vector), after the `deposits` of its earlier
    /// incoherent scatterings (none when it left uncollided).
    Escaped {
        /// The face it left through.
        face: Face,
        /// Its energy at exit, eV.
        energy_ev: f64,
        /// Its direction of flight at exit, a unit vector.
        direction: V3,
        /// The cosine of the angle between `direction` and the outward normal
        /// of the face at the exit point, in `[0, 1]`.
        cos_exit: f64,
        /// The recoil-electron deposits made before it left, in order. With
        /// `energy_ev` they sum to its energy at emission.
        deposits: Vec<PhotonDeposit>,
        /// Whether it left without any interaction, coherent scattering
        /// included (as `direction` carries the source direction normalised,
        /// comparing directions does not tell).
        uncollided: bool,
    },
    /// It ended in the target, and these are all the deposits it made there,
    /// in order: the recoil electron of each incoherent scattering
    /// (`E - E'`), then the deposit that ended it. Their energies sum to its
    /// energy at emission.
    Absorbed {
        /// Every photon-borne deposit of the history.
        deposits: Vec<PhotonDeposit>,
    },
    /// It began outside the target and never entered.
    Missed,
}

/// One photon-borne deposit: where, how much, and through which interaction
/// (each as the photoelectron rule of the [module docs](super) has it).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct PhotonDeposit {
    /// The region of the deposit.
    pub region: usize,
    /// The energy deposited, eV.
    pub energy_ev: f64,
    /// The interaction that deposited it.
    pub channel: PhotonChannel,
}

/// The photon interaction through which a photon-borne deposit was made.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum PhotonChannel {
    /// Photoelectric absorption (the whole photon).
    Photoelectric,
    /// The recoil electron of an incoherent scattering (`E - E'`).
    Compton,
    /// Absorption below the table's lowest energy (the whole photon).
    Cutoff,
}

/// The elements of one material: atoms per m³ and their photon data.
#[derive(Debug, Clone)]
struct MaterialPhotonData {
    elements: Vec<(f64, AtomPhotonData)>,
    /// An element the table lacks; only a material no region uses can have one.
    missing: Option<u8>,
}

impl MaterialPhotonData {
    /// The elements, for a material query.
    ///
    /// # Panics
    ///
    /// If the table lacks one of them: a partial sum would be wrong.
    fn queried(&self) -> &[(f64, AtomPhotonData)] {
        if let Some(z) = self.missing {
            panic!("the photon table has no data for element Z = {z}");
        }
        &self.elements
    }

    /// Macroscopic total cross section, 1/m.
    fn sigma_total(&self, e_ev: f64) -> f64 {
        self.elements
            .iter()
            .map(|(n, a)| n * a.total_barns(e_ev))
            .sum::<f64>()
            * BARN_M2
    }
}

/// The photon data of the materials of a target, without the target itself:
/// for every material its elements' number densities and cross sections, and
/// the coherent-angle sampler of every element. Built once per run and
/// read-only afterwards, so histories run in parallel without locks; it is
/// what [`PhotonTransport`] holds next to its geometry and what the electron
/// transport's bremsstrahlung channel uses to follow the photons an electron
/// emits.
#[derive(Debug, Clone)]
pub(crate) struct PhotonMaterials {
    materials: Vec<MaterialPhotonData>,
    coherent: Vec<Option<CoherentSampler>>,
    /// The energy interval the curves cover, eV.
    min_ev: f64,
    max_ev: f64,
}

impl std::fmt::Debug for PhotonTransport<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PhotonTransport")
            .field("n_materials", &self.materials.n_materials())
            .field("n_regions", &self.geometry.n_regions())
            .finish_non_exhaustive()
    }
}

/// Monte Carlo transport of photons through a [`Geometry`].
///
/// See the [module docs](super) for the physics. Built once per run: it holds
/// the per-material element lists and the per-element coherent-angle samplers,
/// all read-only afterwards, so histories run in parallel without locks.
pub struct PhotonTransport<'a> {
    geometry: &'a dyn Geometry,
    materials: PhotonMaterials,
}

impl PhotonMaterials {
    /// The data of the materials of `geometry` from `table`; every element of
    /// every material that fills a region must be in the table. A material no
    /// region uses needs no data and does not narrow the covered interval,
    /// but the data the table has for it are kept for material queries.
    pub(crate) fn new(
        geometry: &dyn Geometry,
        table: &PhotonTable,
    ) -> Result<Self, PhotonTransportError> {
        let mut coherent: Vec<Option<CoherentSampler>> = vec![None; usize::from(Z_MAX) + 1];
        let mut materials = Vec::with_capacity(geometry.n_materials());
        let (mut min_ev, mut max_ev) = (ENERGY_MIN_EV, ENERGY_MAX_EV);
        let mut used = vec![false; geometry.n_materials()];
        for region in 0..geometry.n_regions() {
            used[geometry.material_index(region)] = true;
        }
        for (m, &used) in used.iter().enumerate() {
            let mat = geometry.material(m);
            let mut elements = Vec::new();
            let mut missing = None;
            for c in mat.components() {
                let z = c.z();
                // An element of zero number density contributes nothing: it
                // needs no data and does not narrow the covered interval.
                let n = mat.number_density_of(z)?;
                if n == 0.0 {
                    continue;
                }
                let Some(atom) = table.atom(z) else {
                    if used {
                        return Err(PhotonTransportError::MissingElement { z });
                    }
                    missing = Some(z);
                    continue;
                };
                if used {
                    for curve in [&atom.photoelectric, &atom.incoherent, &atom.coherent] {
                        let x = curve.x();
                        min_ev = min_ev.max(x[0]);
                        max_ev = max_ev.min(x[x.len() - 1]);
                    }
                    coherent[usize::from(z)]
                        .get_or_insert_with(|| CoherentSampler::new(&atom.form_factor));
                }
                elements.push((n, atom.clone()));
            }
            materials.push(MaterialPhotonData { elements, missing });
        }
        Ok(Self {
            materials,
            coherent,
            min_ev,
            max_ev,
        })
    }

    /// Lowest photon energy that every cross-section curve of the target's
    /// elements covers, eV (at least [`ENERGY_MIN_EV`]). Photons scattered
    /// below it are absorbed on the spot: no curve is extrapolated.
    pub(crate) fn min_energy_ev(&self) -> f64 {
        self.min_ev
    }

    /// Highest photon energy that every such curve covers, eV (at most
    /// [`ENERGY_MAX_EV`]).
    pub(crate) fn max_energy_ev(&self) -> f64 {
        self.max_ev
    }

    /// Number of materials.
    fn n_materials(&self) -> usize {
        self.materials.len()
    }

    /// Macroscopic cross sections of material `index` at `energy_ev`:
    /// `(photoelectric, incoherent, coherent)`, 1/m.
    fn macroscopic_cross_sections(&self, index: usize, energy_ev: f64) -> [f64; 3] {
        let mut s = [0.0; 3];
        for (n, a) in self.materials[index].queried() {
            let [pe, inc, coh] = a.cross_sections_barns(energy_ev);
            s[0] += n * pe;
            s[1] += n * inc;
            s[2] += n * coh;
        }
        s.map(|v| v * BARN_M2)
    }

    /// Total linear attenuation coefficient of material `index`, 1/m.
    fn attenuation_coefficient(&self, index: usize, energy_ev: f64) -> f64 {
        let material = &self.materials[index];
        material.queried();
        material.sigma_total(energy_ev)
    }

    /// Follow one photon from `source` to its end through `geometry` and
    /// return how it ended; `tally`, if given, receives the events along the
    /// way ([`PhotonTransport::history`]).
    fn trace<R: Rng + ?Sized>(
        &self,
        geometry: &dyn Geometry,
        source: &PhotonSource,
        rng: &mut R,
        tally: Option<&mut PhotonTally>,
    ) -> PhotonOutcome {
        let pos = source.position.unwrap_or_else(|| geometry.entry_point());
        self.follow(
            geometry,
            geometry.locate(pos),
            source,
            rng,
            tally,
            |_, _, _, _| {},
        )
    }

    /// [`PhotonTransport::trace`] for a photon that starts in `region`, which
    /// its position alone need not determine: a photon emitted on a face
    /// belongs to the region the emitter was in.
    pub(crate) fn trace_from<R: Rng + ?Sized>(
        &self,
        geometry: &dyn Geometry,
        region: usize,
        source: &PhotonSource,
        rng: &mut R,
        collision: impl FnMut(usize, V3, V3, f64),
    ) -> PhotonOutcome {
        self.follow(geometry, Some(region), source, rng, None, collision)
    }

    /// The history of one photon from `start`, the region of the source
    /// position (`None` outside the target: the photon misses it).
    fn follow<R: Rng + ?Sized>(
        &self,
        geometry: &dyn Geometry,
        start: Option<usize>,
        source: &PhotonSource,
        rng: &mut R,
        mut tally: Option<&mut PhotonTally>,
        mut collision: impl FnMut(usize, V3, V3, f64),
    ) -> PhotonOutcome {
        if let Some(t) = tally.as_deref_mut() {
            t.n_histories += 1;
            t.incident_ev += source.energy_ev;
        }
        let mut pos: V3 = source.position.unwrap_or_else(|| geometry.entry_point());
        let dir = normalize(source.direction);
        let Some(mut region) = start else {
            if let Some(t) = tally.as_deref_mut() {
                t.n_missed += 1;
                t.missed_ev += source.energy_ev;
            }
            return PhotonOutcome::Missed;
        };
        let mut dir = dir;
        let mut e = source.energy_ev;
        let mut uncollided = true;
        let mut deposits = Vec::new();
        loop {
            if e < self.min_ev {
                if let Some(t) = tally.as_deref_mut() {
                    t.cutoff_ev[region] += e;
                    t.n_cutoff += 1;
                }
                deposits.push(PhotonDeposit {
                    region,
                    energy_ev: e,
                    channel: PhotonChannel::Cutoff,
                });
                return PhotonOutcome::Absorbed { deposits };
            }
            let mat = &self.materials[geometry.material_index(region)];
            let sigma_total = mat.sigma_total(e);
            let s = -(1.0 - uniform(rng)).ln() / sigma_total;
            match geometry.flight(region, pos, dir, s) {
                Flight::Event(exit) => match exit.outcome {
                    ExitOutcome::Enter { region: r, pos: p } => {
                        region = r;
                        pos = p;
                    }
                    ExitOutcome::Escape { face, normal } => {
                        if let Some(t) = tally.as_deref_mut() {
                            t.record_escape(face, e, uncollided);
                        }
                        let cos_exit =
                            (dir[0] * normal[0] + dir[1] * normal[1] + dir[2] * normal[2])
                                .abs()
                                .min(1.0);
                        return PhotonOutcome::Escaped {
                            face,
                            energy_ev: e,
                            direction: dir,
                            cos_exit,
                            deposits,
                            uncollided,
                        };
                    }
                },
                Flight::Clear { region: r } => {
                    region = r;
                    pos = [
                        pos[0] + s * dir[0],
                        pos[1] + s * dir[1],
                        pos[2] + s * dir[2],
                    ];
                    collision(region, pos, dir, e);
                    match self.interact(mat, sigma_total, e, rng) {
                        Interaction::Photoelectric => {
                            if let Some(t) = tally.as_deref_mut() {
                                t.photoelectric_ev[region] += e;
                                t.n_photoelectric += 1;
                            }
                            deposits.push(PhotonDeposit {
                                region,
                                energy_ev: e,
                                channel: PhotonChannel::Photoelectric,
                            });
                            return PhotonOutcome::Absorbed { deposits };
                        }
                        Interaction::Incoherent { cos_t, e_out } => {
                            if let Some(t) = tally.as_deref_mut() {
                                t.compton_ev[region] += e - e_out;
                                t.n_incoherent += 1;
                            }
                            deposits.push(PhotonDeposit {
                                region,
                                energy_ev: e - e_out,
                                channel: PhotonChannel::Compton,
                            });
                            dir = rotate(dir, cos_t, std::f64::consts::TAU * uniform(rng));
                            e = e_out;
                        }
                        Interaction::Coherent { cos_t } => {
                            if let Some(t) = tally.as_deref_mut() {
                                t.n_coherent += 1;
                            }
                            dir = rotate(dir, cos_t, std::f64::consts::TAU * uniform(rng));
                        }
                    }
                    uncollided = false;
                }
            }
        }
    }

    /// Choose the element, then the process, of an interaction at `e` in
    /// `mat`. `sigma_total` must be `mat.sigma_total(e)`: the flight that
    /// ended here was drawn from it, so it is passed in, not evaluated again.
    fn interact<R: Rng + ?Sized>(
        &self,
        mat: &MaterialPhotonData,
        sigma_total: f64,
        e: f64,
        rng: &mut R,
    ) -> Interaction {
        debug_assert_eq!(sigma_total.to_bits(), mat.sigma_total(e).to_bits());
        let target = uniform(rng) * (sigma_total / BARN_M2);
        // The scan stops at the first element whose cumulative weight passes
        // the target, or at the last one if rounding lets none pass. Either
        // way the chosen element is the one evaluated last, and the cross
        // sections evaluated for its weight also decide the process.
        let mut acc = 0.0;
        let mut chosen = None;
        for (n, a) in &mat.elements {
            let [pe, inc, coh] = a.cross_sections_barns(e);
            let total = pe + inc + coh;
            acc += n * total;
            chosen = Some((a, pe, inc, total));
            if target < acc {
                break;
            }
        }
        let (atom, pe, inc, total) = chosen.expect("a material that fills a region has an element");
        let u = uniform(rng) * total;
        if u < pe {
            Interaction::Photoelectric
        } else if u < pe + inc {
            let (cos_t, e_out) = sample_incoherent(rng, e, atom.z, &atom.scattering_function);
            Interaction::Incoherent { cos_t, e_out }
        } else {
            let sampler = self.coherent[usize::from(atom.z)]
                .as_ref()
                .expect("built for every element of every used material");
            Interaction::Coherent {
                cos_t: sampler.sample_cos(rng, e),
            }
        }
    }
}

impl<'a> PhotonTransport<'a> {
    /// Prepare transport through `geometry` with the data in `table`; every
    /// element of every material that fills a region must be in the table.
    pub fn new(
        geometry: &'a dyn Geometry,
        table: &PhotonTable,
    ) -> Result<Self, PhotonTransportError> {
        Ok(Self {
            geometry,
            materials: PhotonMaterials::new(geometry, table)?,
        })
    }

    /// The geometry.
    pub fn geometry(&self) -> &dyn Geometry {
        self.geometry
    }

    /// Macroscopic cross sections of material `index` at `energy_ev`:
    /// `(photoelectric, incoherent, coherent)`, 1/m. The material need not
    /// fill a region.
    ///
    /// # Panics
    ///
    /// If `index` is out of range, or the table lacks an element of the
    /// material (possible only for a material no region uses).
    pub fn macroscopic_cross_sections(&self, index: usize, energy_ev: f64) -> [f64; 3] {
        self.materials.macroscopic_cross_sections(index, energy_ev)
    }

    /// Total linear attenuation coefficient of material `index`, 1/m. The
    /// material need not fill a region.
    ///
    /// # Panics
    ///
    /// As [`Self::macroscopic_cross_sections`].
    pub fn attenuation_coefficient(&self, index: usize, energy_ev: f64) -> f64 {
        self.materials.attenuation_coefficient(index, energy_ev)
    }

    fn check_source(&self, src: &PhotonSource) -> Result<(), PhotonTransportError> {
        let (min_ev, max_ev) = (self.materials.min_ev, self.materials.max_ev);
        if !(min_ev..=max_ev).contains(&src.energy_ev) {
            return Err(PhotonTransportError::EnergyOutOfRange {
                energy_ev: src.energy_ev,
                min_ev,
                max_ev,
            });
        }
        let d = src.direction;
        if !d.iter().all(|v| v.is_finite()) || norm(d) == 0.0 {
            return Err(PhotonTransportError::BadDirection);
        }
        if src
            .position
            .is_some_and(|p| !p.iter().all(|v| v.is_finite()))
        {
            return Err(PhotonTransportError::BadPosition);
        }
        Ok(())
    }

    /// Run `n_photons` histories on the current rayon pool and return the
    /// merged tally. Bit-identical for any thread count (see
    /// [`crate::rng::run_particles`]); `chunk_size` must not depend on it.
    pub fn run(
        &self,
        source: &PhotonSource,
        seed: u64,
        n_photons: u64,
        chunk_size: u64,
    ) -> Result<PhotonTally, PhotonTransportError> {
        self.check_source(source)?;
        let n_regions = self.geometry.n_regions();
        Ok(run_particles(
            seed,
            n_photons,
            chunk_size,
            || PhotonTally::new(n_regions),
            |tally, rng, _index| self.history(source, rng, tally),
            |total, chunk| total.merge(chunk),
        ))
    }

    /// Follow one photon and add its events to `tally`. The source must meet
    /// the checks of [`Self::run`]; use `run` unless driving the stream directly.
    pub fn history(&self, source: &PhotonSource, rng: &mut ParticleRng, tally: &mut PhotonTally) {
        self.trace(source, rng, Some(tally));
    }

    /// Follow one photon through this transport's prepared target and return
    /// how it ended. When supplied, `tally` records its events as in [`Self::history`].
    /// The source must meet the same checks as in [`Self::run`].
    ///
    /// Flights are exact: the path to the next interaction is drawn from the
    /// current material's total cross section, the geometry says whether a
    /// face comes first, and at a face the photon is moved there and the draw
    /// is repeated in the next region (the exponential law is memoryless).
    pub fn trace<R: Rng + ?Sized>(
        &self,
        source: &PhotonSource,
        rng: &mut R,
        tally: Option<&mut PhotonTally>,
    ) -> PhotonOutcome {
        self.materials.trace(self.geometry, source, rng, tally)
    }
}

#[derive(Debug, PartialEq)]
enum Interaction {
    Photoelectric,
    Incoherent { cos_t: f64, e_out: f64 },
    Coherent { cos_t: f64 },
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Stack;
    use crate::material::Material;
    use crate::rng::stream;

    /// The collision draw written out from the curves with nothing reused:
    /// the element by its weight `n σ` against the material's total, then
    /// the process by its cross section against that element's total.
    fn direct_interaction<R: Rng + ?Sized>(
        materials: &PhotonMaterials,
        mat: &MaterialPhotonData,
        e: f64,
        rng: &mut R,
    ) -> Interaction {
        let sigma = |a: &AtomPhotonData| {
            a.photoelectric.eval(e) + a.incoherent.eval(e) + a.coherent.eval(e)
        };
        let weights: Vec<f64> = mat.elements.iter().map(|(n, a)| n * sigma(a)).collect();
        let target = uniform(rng) * (weights.iter().sum::<f64>() * BARN_M2 / BARN_M2);
        let mut acc = 0.0;
        let passed = weights.iter().position(|w| {
            acc += w;
            target < acc
        });
        let atom = &mat.elements[passed.unwrap_or(weights.len() - 1)].1;
        let u = uniform(rng) * sigma(atom);
        if u < atom.photoelectric.eval(e) {
            Interaction::Photoelectric
        } else if u < atom.photoelectric.eval(e) + atom.incoherent.eval(e) {
            let (cos_t, e_out) = sample_incoherent(rng, e, atom.z, &atom.scattering_function);
            Interaction::Incoherent { cos_t, e_out }
        } else {
            let sampler = materials.coherent[usize::from(atom.z)].as_ref().unwrap();
            Interaction::Coherent {
                cos_t: sampler.sample_cos(rng, e),
            }
        }
    }

    #[test]
    fn collision_draw_reusing_cross_sections_matches_direct_evaluation() {
        let mix = |fractions: &[(u8, f64)], rho_kg_m3: f64| {
            Material::from_atom_fractions(fractions, Some(rho_kg_m3)).unwrap()
        };
        let stack = Stack::new(
            vec![
                (
                    mix(&[(29, 0.45), (30, 0.15), (8, 0.25), (13, 0.15)], 6200.0),
                    1.0e-5,
                ),
                (mix(&[(82, 0.2), (14, 0.25), (8, 0.55)], 4800.0), 1.0e-5),
            ],
            None,
        )
        .unwrap();
        let materials = PhotonMaterials::new(&stack, &PhotonTable::standard()).unwrap();
        // The ends of the table, the K edges of Cu and Pb, a hair below the
        // Cu edge, and energies between table points.
        let energies = [
            1.0e3,
            8.978_999e3,
            8.979e3,
            1.234_567_8e4,
            8.8e4,
            1.37e5,
            6.617e5,
            1.0e6,
        ];
        let mut seen = [0u32; 3];
        for (seed, mat) in (1103..).zip(&materials.materials) {
            for (k, e) in (0u64..).zip(energies) {
                for i in 0..2_000 {
                    let mut rng = stream(seed, (k << 32) | i);
                    let mut direct_rng = rng.clone();
                    let got = materials.interact(mat, mat.sigma_total(e), e, &mut rng);
                    let direct = direct_interaction(&materials, mat, e, &mut direct_rng);
                    assert_eq!(got, direct, "E = {e} eV, history {i}");
                    // Both took the same number of draws.
                    assert_eq!(rng.next_u64(), direct_rng.next_u64());
                    seen[match got {
                        Interaction::Photoelectric => 0,
                        Interaction::Incoherent { .. } => 1,
                        Interaction::Coherent { .. } => 2,
                    }] += 1;
                }
            }
        }
        assert!(seen.iter().all(|&n| n > 500), "{seen:?}");
    }
}
