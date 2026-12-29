//! Tallies: turning particle histories into results.
//!
//! * [`hist`]: fixed-binning histograms with integer counts.
//! * [`moments`]: mergeable one-pass moments (mean, `σ`, `γ`, `β`) with
//!   standard errors.
//! * [`pearson`]: Pearson IV and dual-Pearson representations of a range
//!   profile.
//! * [`ion`]: the [`crate::ion::bca::BcaTally`] that collects range, damage
//!   (NRT model estimates alongside cascade defect counts) and
//!   backscatter/transmission/sputter statistics, and its plain-data
//!   [`IonReport`].
//! * [`electron`]: the [`crate::electron::transport::ElectronTally`] that
//!   collects 3D energy deposition (Cartesian and cylindrical grids),
//!   backscatter and secondary yields split at a configurable energy
//!   (50 eV by default), escape spectra, generation-volume moments and the
//!   energy balance, and its plain-data [`ElectronReport`].
//! * [`exposure`]: per-electron energy deposited in small target volumes and the
//!   compound-Poisson distribution of the energy of a finite exposure.
//! * [`photon`]: the [`crate::photon::PhotonTransport`] tally: photon-borne
//!   energy deposited per region (split from electron-borne dose), escape by
//!   face and the energy balance.
//! * [`psf`]: the radial point-spread function of a pencil beam in a depth
//!   slab (log radial bins, per-history errors) and its double- and
//!   triple-Gaussian fits, with CSV export and serde derives.
//! * [`table_coverage`]: counts of the electron transport's cross-section
//!   rate evaluations inside and beyond each table's energy grid, per layer
//!   and channel (a numerical diagnostic, carried by the electron report).
//! * [`voxel`]: the sparse 3D [`VoxelTally`] of implanted atoms, displacements
//!   and deposited energy on a regular grid (any geometry), with CSV and VTK
//!   export.
//! * [`trajectory`]: the opt-in [`TrajectoryRecorder`] of per-history collision
//!   points of ions and their recoils, and the [`Recorded`] pairing with an
//!   ordinary tally.
//!
//! Every accumulator here merges deterministically: integer counts are exact
//! sums, and floating-point accumulators are combined in the order the caller
//! merges them, which [`crate::rng::run_particles`] fixes to chunk order. The
//! report types derive `serde::Serialize`, with units documented per field
//! (SI lengths in metres, energies in eV, angles in radians).

pub mod dose;
pub mod electron;
pub mod exposure;
pub mod hist;
pub mod ion;
pub mod moments;
pub mod pearson;
pub mod photon;
pub mod psf;
pub mod psf_scan;
pub mod table_coverage;
pub mod trajectory;
pub mod voxel;

pub use dose::{
    DepthDose, DepthDoseConfig, DoseConfig, DoseError, DoseReport, Estimate, InterfaceRefine,
    InterfaceTransmission, LayerDose,
};
pub use electron::{
    net_mean_se, CartesianCharge, CartesianDeposition, CartesianGrid, ChargeCells, ChargeCounts,
    ChargeReport, CylindricalCharge, CylindricalDeposition, CylindricalGrid, DepositionReport,
    ElectronEnergyBudget, ElectronReport, ElectronTallyConfig, ElectronTallyError,
    ElectronTallyMetadata, EmissionClass, EscapedCharge, EventCapCounts, FaceEmission, FateCounts,
    FullElectronTally, GenerationVolume, PrimaryStoppingPoints, StoppingPoints, Yields,
    SE_BSE_SPLIT_EV,
};
pub use electron::{PhotonEmission, PhotonFaceEmission, PhotonSpectrumBin, PhotonSpectrumConfig};
pub use exposure::{
    Bracket, CompoundDistribution, CompoundPoisson, CompoundRequest, ExposureAccumulator,
    ExposureConfig, ExposureError, ExposureHistogram, ExposureReport, ExposureVolume,
    ExposureVolumeReport, QuantileResult, ThresholdResult, VolumeShape,
};
pub use hist::{Binning, BinningError, Histogram, WeightedHistogram};
pub use ion::{
    CascadeDefects, DamageReport, ElementDamageReport, EnergyProfileReport, EnergySplitReport,
    EscapeReport, FaceEscape, IonReport, IonTally, IonTallyConfig, LayerDamage, LayerRange,
    NrtDamage, RangeReport, SpeciesDefectProfile, SpeciesEscape,
};
pub use moments::{MomentSummary, Moments};
pub use pearson::{type_iv_min_kurtosis, DualPearson, DualPearsonFit, PearsonError, PearsonIv};
pub use photon::{PhotonEnergyBalance, PhotonFaceEscape, PhotonTally};
pub use psf::{
    fit_psf, GaussianPsf, LogRadialBinning, PsfConfig, PsfError, PsfFit, PsfFitOptions, PsfModel,
    PsfNormalization, PsfReport, PsfResidual, RadialAccumulator, RadialProfile,
};
pub use psf_scan::{
    point_seed, scan_landing_points, PsfScanConfig, PsfScanError, PsfScanPoint, PsfScanReport,
};
pub use table_coverage::{LayerTableCoverage, TableCoverageCounts, TableCoverageTally};
pub use trajectory::{
    History, Recorded, Track, TrackEnd, TrajectoryConfig, TrajectoryPoint, TrajectoryRecorder,
};
pub use voxel::{
    ExportProvenance, SpeciesDefects, VoxelCell, VoxelRecord, VoxelReport, VoxelTally,
    VoxelTallyError, VoxelTallyGrid, EXPORT_FORMAT_VERSION,
};
