//! Amorphous transport must be unchanged by the crystal flight model
//! (issue #180). Two kinds of check:
//!
//! * **Portable, in-process A/B** (every platform): the complete serialised
//!   `IonReport` of a plain `Bca` is compared with the same run after
//!   `with_crystal` attaches a crystal to a region the particles never reach.
//!   Both reports come from the same process, so they must be bit-identical
//!   everywhere. This tests the property itself: attaching a crystal does not
//!   touch transport, or the random streams, in amorphous regions.
//! * **Fixed digests** (x86_64 Linux only): SHA-256 of the report produced
//!   by the engine, so any change to any tallied bit fails here. They were
//!   first recorded at `4538a48` (before the crystal flight model) and
//!   re-recorded when the collision azimuth moved from libm `sin_cos` to
//!   `kinematics::sin_cos_turns` (#424), which changes results at the
//!   1e-16 level, and re-recorded again when the universal screening length
//!   switched to the Thomas-Fermi constant (#536), a relative shift of about
//!   1e-4 in the potential, and re-recorded once more when the damage report
//!   gained the NRT and Kinchin-Pease depth histograms (#640). That change
//!   only adds serialised fields: with those two fields excluded from the
//!   JSON, the previous digests still matched, so transport is unchanged.
//!   Adding the ion and recoil energy profiles (#1048) also changed both
//!   digests. Omitting only `EnergyProfileReport::split` from serialisation
//!   reproduced both pre-#1048 digests. The per-element damage profiles
//!   (#1047) changed both digests again. Omitting only `DamageReport::by_element`
//!   from serialisation reproduced both pre-#1047 digests. Recording the beam
//!   axis (#1117) changed both digests again. Omitting only
//!   `RangeReport::beam_axis` from serialisation reproduced both pre-#1117
//!   digests.
//!   They were recorded on x86_64 Linux; libm
//!   `exp`/`ln`/`pow`/trigonometry differ in the last bit on other targets
//!   (macOS, aarch64 Linux), so the serialised floats, and the digests, are
//!   platform dependent. The gate keeps the before/after
//!   evidence for the refactor on the platform where it was measured.
//!
//! The cases mirror `examples/b_5keV_si.toml` (B 5 keV into Si at 7 degrees,
//! Lindhard-Scharff, constant free path) and a variant that turns on the
//! optional branches of the flight loop (local electronic loss, weak
//! collisions in the digest case, a layered target with an interface).

use lindhard::geometry::Stack;
use lindhard::ion::bca::{Bca, BcaConfig, Beam, ElectronicLoss};
use lindhard::ion::stopping::lindhard_scharff::LindhardScharff;
use lindhard::ion::stopping::Ion;
use lindhard::tally::{Binning, IonTally, IonTallyConfig};

const NM: f64 = 1e-9;
/// Incident polar angle of every case here, degrees. The crystal is oriented
/// along it, so the two must stay the same number.
const TILT_DEG: f64 = 7.0;

mod common;
use common::elemental;
use common::zbl_si_table as table;

/// Serialised `IonReport` of a 7-degree run; with `crystal`, a silicon
/// crystal is attached to the given regions.
fn report_json(
    stack: &Stack,
    z_ion: u8,
    energy_ev: f64,
    cfg: BcaConfig,
    n: u64,
    crystal: Option<&[usize]>,
) -> String {
    let ls = LindhardScharff::new();
    let beam = Beam {
        ion: Ion::new(z_ion).unwrap(),
        energy_ev,
        polar_rad: TILT_DEG.to_radians(),
        azimuth_rad: 0.0,
        count: n,
    };
    let mut bca = Bca::new(beam, stack, cfg, &ls, table()).unwrap();
    if let Some(regions) = crystal {
        bca = bca
            .with_crystal(common::crystal_si(TILT_DEG, 0.0), regions)
            .unwrap();
    }
    let species = bca.species_z();
    let tc = IonTallyConfig {
        depth: Binning::new(0.0, 200.0 * NM, 200).unwrap(),
        lateral: Binning::new(-100.0 * NM, 100.0 * NM, 100).unwrap(),
        radial: Binning::new(0.0, 100.0 * NM, 50).unwrap(),
        escape_energy: Binning::new(0.0, 5.0e4, 50).unwrap(),
        escape_polar: Binning::new(0.0, std::f64::consts::FRAC_PI_2, 18).unwrap(),
    };
    let tally = bca
        .run(|| IonTally::new(stack, &species, tc).unwrap())
        .unwrap();
    serde_json::to_string(&tally.report(false)).unwrap()
}

#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
fn digest(stack: &Stack, z_ion: u8, energy_ev: f64, cfg: BcaConfig, n: u64) -> String {
    use sha2::{Digest, Sha256};
    let json = report_json(stack, z_ion, energy_ev, cfg, n, None);
    Sha256::digest(json.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

#[test]
#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
fn b_5kev_si_example_is_unchanged() {
    let stack = Stack::semi_infinite(elemental(14));
    let mut cfg = BcaConfig::new(5.0, 2.0);
    cfg.seed = 1;
    let d = digest(&stack, 5, 5.0e3, cfg, 3000);
    assert_eq!(
        d, "5d7be8d5dda7065aa6ba7a671ff9356f8f3cf38294f3e0de0dcb9bdd1c33f465",
        "amorphous B 5 keV Si report changed"
    );
}

#[test]
#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
fn all_optional_branches_are_unchanged() {
    let stack = Stack::new(vec![(elemental(14), 30.0 * NM)], Some(elemental(29))).unwrap();
    let mut cfg = BcaConfig::new(5.0, 2.0);
    cfg.seed = 7;
    cfg.electronic = ElectronicLoss::EquipartitionLsOr;
    cfg.weak_collisions = 2;
    let d = digest(&stack, 18, 2.0e3, cfg, 1500);
    assert_eq!(
        d, "4a81666a921e8c8f20e797466c04225e466e47bfea06e2372491391b08547885",
        "amorphous multi-branch report changed"
    );
}

/// B 5 keV (range of order 20 nm) into 1 um of amorphous Si on a Si crystal
/// substrate that no particle reaches.
#[test]
fn unreachable_crystal_leaves_b_5kev_si_identical() {
    let stack = Stack::new(vec![(elemental(14), 1000.0 * NM)], Some(elemental(14))).unwrap();
    let mut cfg = BcaConfig::new(5.0, 2.0);
    cfg.seed = 1;
    let plain = report_json(&stack, 5, 5.0e3, cfg, 3000, None);
    let with = report_json(&stack, 5, 5.0e3, cfg, 3000, Some(&[1]));
    assert!(
        plain == with,
        "attaching an unreachable crystal changed the amorphous report"
    );
}

/// Ar 2 keV through 30 nm Si into 1 um Cu (an interface, local electronic
/// loss) with a Si crystal substrate behind it that no particle reaches.
/// Weak collisions are amorphous-only and cannot be combined with a crystal.
#[test]
fn unreachable_crystal_leaves_layered_run_identical() {
    let stack = Stack::new(
        vec![(elemental(14), 30.0 * NM), (elemental(29), 1000.0 * NM)],
        Some(elemental(14)),
    )
    .unwrap();
    let mut cfg = BcaConfig::new(5.0, 2.0);
    cfg.seed = 7;
    cfg.electronic = ElectronicLoss::EquipartitionLsOr;
    let plain = report_json(&stack, 18, 2.0e3, cfg, 1500, None);
    let with = report_json(&stack, 18, 2.0e3, cfg, 1500, Some(&[2]));
    assert!(
        plain == with,
        "attaching an unreachable crystal changed the amorphous report"
    );
}
