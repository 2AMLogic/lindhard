//! The resolved electron run: [`ResolvedElectron`] and its parts.

use std::borrow::Cow;
use std::collections::BTreeMap;

use crate::electron::beam::BeamSpread;
use crate::electron::boundary::BandStructure;
use crate::electron::data::{OpticalElf, Subshell, SubshellBindingTable};
use crate::electron::elastic::corrections::{
    Corrections, CorrelationPolarization, PolarizationCutoff, CORRELATION_POLARIZATION_MODEL,
    EXCHANGE_MODEL,
};
use crate::electron::inelastic::{MerminFitOptions, PennAlgorithm};
use crate::electron::phonon::InsulatorChannels;
use crate::electron::secondary::SecondaryModel;
use crate::electron::transport::{BoundaryModel, Primary, TransportConfig};
use crate::geometry::Stack;
use crate::input::{DataFile, ModelInfo, ResolvedLayer, Target};
use crate::material::Material;
use crate::photon::KramersBrems;
use crate::tally::electron::SE_BSE_SPLIT_SOURCE;
use crate::tally::{ElectronTallyConfig, PsfModel, PsfNormalization, VoxelTallyGrid};

use super::schema::*;

/// The elastic choices after validation.
#[derive(Debug, Clone, PartialEq)]
pub struct ElasticChoice {
    /// The elastic model.
    pub model: ElasticModelChoice,
    /// The atomic potential.
    pub potential: PotentialChoice,
    /// Furness-McCarthy exchange on or off.
    pub exchange: bool,
    /// Per-element correlation-polarization inputs (empty when off).
    pub correlation_polarization: BTreeMap<u8, CorrelationPolarization>,
}

impl ElasticChoice {
    /// The corrections for element `z`.
    pub fn corrections(&self, z: u8) -> Corrections {
        Corrections {
            exchange: self.exchange,
            correlation_polarization: self.correlation_polarization.get(&z).cloned(),
        }
    }

    /// Whether any correction is on.
    pub fn any_correction(&self) -> bool {
        self.exchange || !self.correlation_polarization.is_empty()
    }

    /// One line naming the corrections and their inputs, appended to the
    /// potential description of every element's table (empty when none is
    /// on).
    pub fn corrections_description(&self) -> String {
        if !self.any_correction() {
            return String::new();
        }
        let mut parts = Vec::new();
        if self.exchange {
            parts.push(format!("exchange: {EXCHANGE_MODEL}"));
        }
        if !self.correlation_polarization.is_empty() {
            let each: Vec<String> = self
                .correlation_polarization
                .iter()
                .map(|(z, c)| {
                    let sym = crate::elements::symbol(*z);
                    let cut = match c.cutoff {
                        PolarizationCutoff::Seltzer => "Seltzer b_pol^2".to_string(),
                        PolarizationCutoff::BPolSquared(b) => format!("b_pol^2 = {b}"),
                    };
                    format!(
                        "{sym}: alpha_p = {} bohr^3 ({}), {cut}, outer radius {} bohr",
                        c.polarizability, c.polarizability_source, c.outer_radius
                    )
                })
                .collect();
            parts.push(format!(
                "correlation-polarization: {CORRELATION_POLARIZATION_MODEL}; {}",
                each.join("; ")
            ));
        }
        format!("; corrections: {}", parts.join("; "))
    }
}

/// The inner-shell channels of one material after loading and validation.
#[derive(Debug, Clone, PartialEq)]
pub struct ResolvedInnerShells {
    /// The subshells of every element of the material that become channels,
    /// in input order.
    pub subshells: Vec<Subshell>,
    /// The binding energies and occupancies (checked to cover every element
    /// and subshell above).
    pub binding: SubshellBindingTable,
    /// The `binding` file; `None` for the embedded EADL2017 table.
    pub binding_file: Option<DataFile>,
}

/// The electron data of one material after loading and validation.
#[derive(Debug, Clone, PartialEq)]
pub struct ResolvedElectronMaterial {
    /// The name the target uses.
    pub name: String,
    /// The material (composition and density).
    pub material: Material,
    /// The optical ELF, validated (with its provenance).
    pub optical_elf: OpticalElf,
    /// The ELF file.
    pub optical_elf_file: DataFile,
    /// Band parameters, if given.
    pub band: Option<BandStructure>,
    /// Insulator channels (none by default).
    pub channels: InsulatorChannels,
    /// Options of the Mermin oscillator fit of the `mermin-melf` table:
    /// [`MerminFitOptions::default`] unless `mermin_fit` is given.
    pub mermin_fit: MerminFitOptions,
    /// Inner-shell channels, if given.
    pub inner_shells: Option<ResolvedInnerShells>,
    /// Energy per electron-hole pair, eV, and its source; `None` when the
    /// input gives none (no pair count is then reported).
    pub e_pair: Option<ResolvedEPair>,
}

/// `E_pair` of a material, validated.
#[derive(Debug, Clone, PartialEq)]
pub struct ResolvedEPair {
    /// Energy per electron-hole pair, eV.
    pub ev: f64,
    /// The citation, trimmed.
    pub source: String,
}

/// A validated electron input, in the engine's types.
#[derive(Debug, Clone)]
pub struct ResolvedElectron {
    /// The input as echoed: defaults filled in, `run.threads` removed.
    pub input: ElectronInput,
    /// The target: a layer stack (`[[target.layers]]` with an optional
    /// `target.substrate`), the CSG scene of a `[[target.solids]]` target
    /// with one region per solid, in listing order (the first listed owns an
    /// overlap), a `[target.voxels]` grid with one region per voxel, or
    /// `[[target.meshes]]` with one region per mesh.
    pub target: Target,
    /// The mesh files of a `[[target.meshes]]` target, in listing order
    /// (empty otherwise).
    pub mesh_files: Vec<DataFile>,
    /// Regions in region order — the stack's layers with the substrate last,
    /// the CSG or mesh solids, or the voxels — with where each material came
    /// from.
    pub layers: Vec<ResolvedLayer>,
    /// For each region, the index of its material in `materials`.
    pub layer_material: Vec<usize>,
    /// The materials the target uses, by name, with their electron data.
    pub materials: Vec<ResolvedElectronMaterial>,
    /// Transport configuration.
    pub config: TransportConfig,
    /// The primary electron.
    pub primary: Primary,
    /// Landing profile and divergence of the beam (a point beam by default);
    /// run with [`Transport::run_beam`](crate::electron::transport::Transport::run_beam).
    pub beam: BeamSpread,
    /// Elastic choices.
    pub elastic: ElasticChoice,
    /// Inelastic model.
    pub inelastic: PennAlgorithm,
    /// Inelastic Fermi energy, eV, of the tables of materials without a band
    /// (0 if any material has one).
    pub inelastic_fermi_ev: f64,
    /// Energy grid of every table, eV.
    pub table_energy_ev: Vec<f64>,
    /// The bremsstrahlung channel (photon-energy cutoff included); `None`
    /// when off, the default.
    pub brems: Option<KramersBrems>,
    /// Tally configuration (SI units).
    pub tally: ElectronTallyConfig,
    /// The grid of `electron.tally.voxel` (SI units), if configured.
    pub voxel_grid: Option<VoxelTallyGrid>,
    /// The PSF forms to fit to the profile of `tally.psf`, in input order
    /// (duplicates removed).
    pub psf_fits: Vec<PsfModel>,
    /// How the PSF fits set their energy scale.
    pub psf_normalization: PsfNormalization,
    /// Non-fatal advice.
    pub warnings: Vec<String>,
}

impl ResolvedElectron {
    /// The layer stack, when the target is one. `None` for the other target
    /// kinds: paths that need layers (the step barrier, the dose tally)
    /// refuse them at resolution.
    pub fn stack(&self) -> Option<&Stack> {
        self.target.stack()
    }

    /// Every model in use, with its published source, for the output
    /// metadata. Data provenance (the ELF files, band, phonon and polaron
    /// parameters, and the tables built from them) is recorded separately.
    pub fn models(&self) -> Vec<ModelInfo> {
        let mut m = vec![
            ModelInfo {
                role: "electron transport",
                name: "event-by-event",
                citation: Cow::Borrowed(
                    "Kieft and Bosch, J. Phys. D: Appl. Phys. 41, 215310 (2008), \
                     doi:10.1088/0022-3727/41/21/215310",
                ),
            },
            ModelInfo {
                role: "elastic scattering",
                name: "mott-partial-waves",
                citation: Cow::Borrowed(
                    "Mott cross section from radial-Dirac phase shifts (electron::elastic), \
                     independent-atom additivity (electron::elastic::table)",
                ),
            },
        ];
        m.push(match self.elastic.potential {
            PotentialChoice::ThomasFermiYukawa => ModelInfo {
                role: "elastic potential",
                name: "thomas-fermi-yukawa",
                citation: Cow::Borrowed(
                    "STAND-IN Yukawa potential with the Thomas-Fermi screening length \
                     a = 0.8853 a0 Z^(-1/3) (Firsov 1958; Lindhard, Scharff and Schiott 1963); \
                     not a DHFS atomic potential",
                ),
            },
            PotentialChoice::SalvatDhfs => ModelInfo {
                role: "elastic potential",
                name: "salvat-dhfs",
                citation: Cow::Borrowed(
                    "Salvat, Martinez, Mayol and Parellada, Phys. Rev. A 36, 467 (1987), \
                     doi:10.1103/PhysRevA.36.467",
                ),
            },
        });
        if self.elastic.exchange {
            m.push(ModelInfo {
                role: "elastic exchange correction",
                name: "furness-mccarthy",
                citation: Cow::Borrowed(EXCHANGE_MODEL),
            });
        }
        if !self.elastic.correlation_polarization.is_empty() {
            m.push(ModelInfo {
                role: "elastic correlation-polarization correction",
                name: "salvat-2003",
                citation: Cow::Borrowed(CORRELATION_POLARIZATION_MODEL),
            });
        }
        m.push(ModelInfo {
            role: "inelastic scattering",
            name: self.inelastic.label(),
            citation: Cow::Borrowed(match self.inelastic {
                PennAlgorithm::SinglePole => {
                    "single-pole Penn algorithm, Penn, Phys. Rev. B 35, 482 (1987), as written \
                     in Shinotsuka et al., Surf. Interface Anal. 49, 238 (2017), \
                     doi:10.1002/sia.6123, eqs. (7)-(13)"
                }
                PennAlgorithm::Full => {
                    "full Penn algorithm, Penn, Phys. Rev. B 35, 482 (1987), as written in \
                     Shinotsuka et al., Surf. Interface Anal. 49, 238 (2017), \
                     doi:10.1002/sia.6123, eqs. (4)-(6)"
                }
                PennAlgorithm::Mermin => {
                    "Mermin-ELF (MELF-GOS) oscillator fit, Mermin, Phys. Rev. B 1, 2362 (1970), \
                     as written in de Vera et al., Int. J. Mol. Sci. 23, 6121 (2022), \
                     doi:10.3390/ijms23116121, eqs. (3)-(5)"
                }
            }),
        });
        if self.config.secondaries != SecondaryModel::Off {
            m.push(ModelInfo {
                role: "secondary electrons",
                name: "kieft-bosch",
                citation: Cow::Borrowed(
                    "Kieft and Bosch, J. Phys. D 41, 215310 (2008), as written out in Verduin, \
                     PhD thesis, TU Delft (2017), doi:10.4233/uuid:f214f594-a21f-4318-9f29-9776d60ab06c, \
                     Eqs. 3.86, 3.100-3.111; ported from Nebula (BSD-3-Clause)",
                ),
            });
        }
        if self.config.boundary != BoundaryModel::Transparent {
            m.push(ModelInfo {
                role: "surface and interface barrier",
                name: "step-barrier",
                citation: Cow::Borrowed(
                    "inner-potential step, Verduin, PhD thesis, TU Delft (2017), Eqs. 3.136, \
                     3.139, 3.145; ported from Nebula (BSD-3-Clause)",
                ),
            });
        }
        if self.materials.iter().any(|x| x.channels.phonon.is_some()) {
            m.push(ModelInfo {
                role: "LO-phonon scattering",
                name: "frohlich",
                citation: Cow::Borrowed(
                    "Frohlich, Adv. Phys. 3, 325 (1954), as written in Ding, Li, Da, Liu, Sci. \
                     Technol. Adv. Mater. 22, 932 (2021), Eqs. (14)-(16), and Taioli and Dapor, \
                     arXiv:2404.07521v5, Eqs. (33)-(34)",
                ),
            });
        }
        if self.materials.iter().any(|x| x.channels.polaron.is_some()) {
            m.push(ModelInfo {
                role: "polaron trapping",
                name: "ganachaud-mokrani",
                citation: Cow::Borrowed(
                    "C exp(-gamma E), Ganachaud and Mokrani, Surf. Sci. 334, 329 (1995), as \
                     written in Taioli and Dapor, arXiv:2404.07521v5, Eq. (37)",
                ),
            });
        }
        if self.input.electron.vacancy_relaxation {
            m.push(ModelInfo {
                role: "single-vacancy relaxation",
                name: "eadl2017-first-transition",
                citation: Cow::Borrowed("D. E. Cullen, EPICS2017 EADL, ENDF-6 MF 28 MT 533. Auger and photoelectrons deposit locally."),
            });
        }
        if self.materials.iter().any(|x| x.inner_shells.is_some()) {
            m.push(ModelInfo {
                role: "inner-shell ionisation",
                name: "hydrogenic-shell-single-pole-penn",
                citation: Cow::Borrowed(
                    "one channel per inner subshell, each from that shell's hydrogenic optical \
                     ELF (electron::inelastic::shell_elf) with single-pole Penn, as the inner \
                     part of the ELF in de Vera et al., Int. J. Mol. Sci. 23, 6121 (2022), \
                     doi:10.3390/ijms23116121, eqs. (1)-(2), (32), (35); secondary energy \
                     E_F + W - B (Verduin 2017, Eq. 3.86); no exchange correction",
                ),
            });
        }
        m.push(ModelInfo {
            role: "SE/BSE split",
            name: "energy-split",
            citation: Cow::Borrowed(SE_BSE_SPLIT_SOURCE),
        });
        if let Some(brems) = &self.brems {
            m.push(ModelInfo {
                role: "bremsstrahlung generation",
                name: brems.name(),
                citation: Cow::Borrowed(if brems.name() == "elwert-born" {
                    "nonrelativistic Born (Kramers) spectrum of an unscreened nucleus times \
                     the Elwert factor (Nozawa, Itoh and Kohyama 1998, eqs. (26), (34)), \
                     photons generated above the cutoff as a competing event of the free \
                     flight with null collisions, dipole emission pattern (photon::brems, \
                     module docs; sources read and unread in docs/data-provenance.md)"
                } else {
                    "nonrelativistic Born (Kramers) spectrum of an unscreened nucleus, \
                     (8/3) alpha Z^2 r_e^2 (mc^2/(T k)) \
                     ln[(1+sqrt(1-k/T))/(1-sqrt(1-k/T))], \
                     photons generated above the cutoff as a competing event of the free \
                     flight, dipole emission pattern (photon::brems, module docs; sources \
                     read and unread in docs/data-provenance.md)"
                }),
            });
            m.push(ModelInfo {
                role: "bremsstrahlung photon transport",
                name: "xcom-epdl2017",
                citation: Cow::Owned(format!(
                    "photon::PhotonTransport: {} (photons above {} eV)",
                    crate::photon::PhotonTable::standard().provenance(),
                    brems.cutoff_ev()
                )),
            });
        }
        m
    }
}
