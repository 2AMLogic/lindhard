//! Ion lateral and radial quantities are measured from the axis through the
//! point where primaries start, not from `y = z = 0` (#1117).

use lindhard::input::Input;
use lindhard::tally::{IonTally, MomentSummary, RangeReport};

const NM: f64 = 1e-9;

fn toml(target: &str) -> String {
    format!(
        r#"
[beam]
ion = "B"
energy_ev = 2000.0
tilt_deg = 7.0

[target]
{target}

[physics]
potential = "zbl"
stopping = "lindhard-scharff"
free_path = "constant"
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0

[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 600
seed = 11

[tally]
depth_bin_nm = 1.0
depth_bins = 100
"#
    )
}

/// A Si block centred on `(y, z) = (y0, z0)` nm.
fn block(y0: f64, z0: f64) -> String {
    format!(
        "[[target.solids]]
shape = \"cuboid\"
material = \"Si\"
lo_nm = [0.0, {:?}, {:?}]
hi_nm = [200.0, {:?}, {:?}]
",
        y0 - 500.0,
        z0 - 500.0,
        y0 + 500.0,
        z0 + 500.0
    )
}

const STACK: &str = "[[target.layers]]
material = \"Si\"
thickness_nm = 200.0
";

/// The range report of `target`, with primaries started at `entry_nm` when
/// given, on `threads` workers.
fn range(target: &str, entry_nm: Option<[f64; 3]>, threads: usize) -> RangeReport {
    let r = Input::from_toml_str(&toml(target))
        .unwrap()
        .resolve()
        .unwrap();
    let table = r.scattering_table();
    let stopping = r.stopping_model();
    let mut bca = r.bca(&*stopping, &table).unwrap();
    if let Some(p) = entry_nm {
        bca = bca.with_entry_point(p.map(|v| v * NM)).unwrap();
    }
    let proto = IonTally::new(
        r.geometry(),
        &bca.species_z(),
        r.ion_tally_config().unwrap(),
    )
    .unwrap();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    let tally = pool.install(|| bca.run(|| proto.clone())).unwrap();
    tally.report(false).range
}

fn close(a: Option<MomentSummary>, b: Option<MomentSummary>) {
    let (a, b) = (a.unwrap(), b.unwrap());
    assert_eq!(a.n, b.n);
    for (x, y, scale) in [
        (a.mean, b.mean, NM),
        (a.std_dev, b.std_dev, NM),
        (a.skewness, b.skewness, 1.0),
        (a.kurtosis, b.kurtosis, 1.0),
    ] {
        assert!((x - y).abs() <= 1e-9 * scale, "{x:e} vs {y:e}");
    }
}

fn same_lateral(a: &RangeReport, b: &RangeReport) {
    close(a.lateral_y, b.lateral_y);
    close(a.lateral_z, b.lateral_z);
    close(a.radial, b.radial);
    assert_eq!(a.lateral_y_histogram, b.lateral_y_histogram);
    assert_eq!(a.lateral_z_histogram, b.lateral_z_histogram);
    assert_eq!(a.radial_histogram, b.radial_histogram);
}

#[test]
fn shifting_a_scene_leaves_lateral_and_radial_results_unchanged() {
    let centred = range(&block(0.0, 0.0), None, 2);
    let shifted = range(&block(370.0, -530.0), None, 2);
    assert_eq!(centred.beam_axis, Some([0.0, 0.0]));
    let axis = shifted.beam_axis.unwrap();
    assert!((axis[0] - 370.0 * NM).abs() < 1e-18);
    assert!((axis[1] + 530.0 * NM).abs() < 1e-18);
    same_lateral(&centred, &shifted);
}

#[test]
fn an_entry_override_moves_the_axis_at_any_thread_count() {
    let centred = range(STACK, None, 2);
    let moved = range(STACK, Some([0.0, 370.0, -530.0]), 2);
    assert_eq!(moved.beam_axis, Some([370.0 * NM, -530.0 * NM]));
    same_lateral(&centred, &moved);
    assert_eq!(moved, range(STACK, Some([0.0, 370.0, -530.0]), 1));
}
