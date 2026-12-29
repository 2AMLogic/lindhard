//! `lindhard exposure`: files written, PSF read from a parameters CSV, and
//! the dose independent of the thread count.

use lindhard_cli::exposure::{
    psf_from_parameters_csv, run, ExposureArgs, CONTOURS_FILE, DOSE_FILE, FEATURES_FILE,
    SUMMARY_FILE,
};

mod common;
use common::scratch;

const PARAMS: &str = "model,parameter,value,std_error\n\
double_gaussian,total_ev,1e4,\ndouble_gaussian,alpha_m,4e-8,\n\
double_gaussian,beta_m,1.2e-7,\ndouble_gaussian,eta,0.7,\n\
double_gaussian,chi2,3,\n";

fn args(dir: &std::path::Path, threads: Option<usize>) -> ExposureArgs {
    ExposureArgs {
        shots: dir.join("shots.csv"),
        psf_parameters: Some(dir.join("params.csv")),
        model: None,
        total_ev: None,
        alpha_m: None,
        beta_m: None,
        eta: None,
        gamma_m: None,
        nu: None,
        blur_m: 1e-8,
        subsamples: 8,
        x0_m: -2e-7,
        y0_m: -2e-7,
        dx_m: 2e-8,
        dy_m: 2e-8,
        nx: 30,
        ny: 30,
        threshold: None,
        threshold_fraction: Some(0.5),
        direct: None,
        direct_histories: 80_000,
        direct_replicas: 8,
        direct_seed: 1,
        slab_lo_m: 0.0,
        slab_hi_m: None,
        tolerance_sigmas: 5.0,
        conv_rel_err: 0.0,
        floor_fraction: 0.01,
        out: dir.join(format!("out{}", threads.unwrap_or(0))),
        threads,
    }
}

#[test]
fn writes_dose_contours_and_summary_identically_at_any_thread_count() {
    let dir = scratch("exposure");
    std::fs::write(dir.join("params.csv"), PARAMS).unwrap();
    std::fs::write(
        dir.join("shots.csv"),
        "x_m,y_m,weight,shape,size_m\n0,0,1,point,\n5e-8,0,2,disc,2e-8\n",
    )
    .unwrap();
    let mut dose = Vec::new();
    for t in [1, 2, 4] {
        let a = args(&dir, Some(t));
        run(&a).unwrap();
        for f in [DOSE_FILE, CONTOURS_FILE, FEATURES_FILE, SUMMARY_FILE] {
            assert!(a.out.join(f).exists(), "{f}");
        }
        dose.push(std::fs::read(a.out.join(DOSE_FILE)).unwrap());
    }
    assert!(dose[0] == dose[1] && dose[1] == dose[2]);
    assert_eq!(
        String::from_utf8_lossy(&dose[0]).lines().count(),
        1 + 30 * 30
    );
}

#[test]
fn psf_parameters_csv_picks_the_requested_fit() {
    let psf = psf_from_parameters_csv(PARAMS, None).unwrap();
    assert_eq!((psf.total_ev, psf.alpha_m, psf.eta), (1e4, 4e-8, 0.7));
    assert!(psf.gamma_m.is_none());
    assert!(psf_from_parameters_csv(PARAMS, Some("triple_gaussian")).is_err());
    assert!(psf_from_parameters_csv(PARAMS, Some("nope")).is_err());
}

/// `--direct`: the transport dose and the comparison are written, listed in
/// the summary, and identical for 1 and 4 threads.
#[test]
fn direct_mode_writes_dose_and_comparison_identically_at_any_thread_count() {
    use lindhard_cli::exposure::{COMPARISON_FILE, DIRECT_FILE};

    let ex = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../examples/electron");
    let dir = scratch("exposure-direct");
    std::fs::copy(
        ex.join("synthetic_plasmon_elf.toml"),
        dir.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    let toml = std::fs::read_to_string(ex.join("e_10keV_si.toml"))
        .unwrap()
        .replace("points_per_decade = 8.0", "points_per_decade = 3.0");
    std::fs::write(dir.join("target.toml"), toml).unwrap();
    std::fs::write(dir.join("params.csv"), PARAMS).unwrap();
    std::fs::write(dir.join("shots.csv"), "x_m,y_m,weight\n0,0,1\n5e-8,0,2\n").unwrap();

    let mut files = Vec::new();
    for threads in [1, 4] {
        let mut a = args(&dir, Some(threads));
        a.direct = Some(dir.join("target.toml"));
        a.direct_histories = 80;
        a.direct_replicas = 2;
        a.slab_hi_m = Some(5e-8);
        a.threshold_fraction = None;
        run(&a).unwrap();
        let read = |n: &str| std::fs::read_to_string(a.out.join(n)).unwrap();
        let direct = read(DIRECT_FILE);
        assert!(direct.starts_with("x_m,y_m,dose_ev_per_m2,std_err_ev_per_m2\n"));
        assert_eq!(direct.lines().count(), 1 + 30 * 30);
        let cmp = read(COMPARISON_FILE);
        assert!(cmp.starts_with("x_m,y_m,convolution_ev_per_m2,direct_ev_per_m2,"));
        let summary: serde_json::Value = serde_json::from_str(&read(SUMMARY_FILE)).unwrap();
        assert_eq!(summary["direct"]["replicas"], 2);
        assert_eq!(summary["direct"]["points"], 900);
        files.push((direct, cmp));
    }
    assert_eq!(files[0], files[1]);

    // Without --slab-hi-m the mode is refused.
    let mut a = args(&dir, Some(1));
    a.direct = Some(dir.join("target.toml"));
    assert!(run(&a).is_err());
}

/// A `[[target.solids]]` target with a buried edge (#1049), in the sense
/// of the position-dependent PSF check of #572: a 20 nm silicon film over a
/// substrate that is gold for `y > 0` and silicon beyond. The beam lands on
/// the edge, and the slab is the film. Backscatter from the gold returns
/// energy through the film, so the transport dose in the film cell next to
/// the axis is several times larger over the gold than over the silicon; the
/// convolution assumes a laterally uniform film and gives the same dose on
/// both sides of the edge, so it cannot match both and the comparison flags
/// the points. The PSF is typed in: the test needs no fitted value of it,
/// only that the convolution cannot match both sides.
#[test]
fn direct_mode_sees_a_buried_edge_that_the_convolution_cannot() {
    use lindhard_cli::exposure::{COMPARISON_FILE, DIRECT_FILE};

    let ex = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../examples/electron");
    let dir = scratch("exposure-buried-edge");
    std::fs::copy(
        ex.join("synthetic_plasmon_elf.toml"),
        dir.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    std::fs::write(
        dir.join("target.toml"),
        r#"
[electron.beam]
energy_ev = 10000.0

[electron.transport]
cutoff_ev = 20.0
boundary = "transparent"

[electron.elastic]
potential = "thomas-fermi-yukawa"

[electron.tables]
min_energy_ev = 20.0
points_per_decade = 3.0

[electron.materials.Gold]
optical_elf = "synthetic_plasmon_elf.toml"

[electron.materials.Si]
optical_elf = "synthetic_plasmon_elf.toml"

[materials.Gold]
density_g_cm3 = 19.3
elements = [{ symbol = "Au", atom_fraction = 1.0 }]

# Listing order is priority order: the gold block listed before the silicon
# block owns their overlap, so the substrate is gold for y > 0. The film is
# listed first; the beam enters at (0, 0, 0), on the edge.
[[target.solids]]
shape = "cuboid"
material = "Si"
lo_nm = [0.0, -1500.0, -1500.0]
hi_nm = [20.0, 1500.0, 1500.0]

[[target.solids]]
shape = "cuboid"
material = "Gold"
lo_nm = [20.0, 0.0, -1500.0]
hi_nm = [3000.0, 1500.0, 1500.0]

[[target.solids]]
shape = "cuboid"
material = "Si"
lo_nm = [20.0, -1500.0, -1500.0]
hi_nm = [3000.0, 1500.0, 1500.0]

[run]
histories = 1
seed = 1
"#,
    )
    .unwrap();
    std::fs::write(dir.join("shots.csv"), "x_m,y_m,weight\n0,0,1\n").unwrap();

    // Exposure `x` is the geometry's `y`, so the edge is at `x = 0`. Cells
    // of 40 nm with the axis on a cell edge: the cells at `x = -20` and
    // `x = +20` nm are the ones either side of the edge, about the beam
    // axis (one cell wide in `y`).
    let (nx, ny) = (4, 1);
    let mut a = args(&dir, Some(2));
    a.psf_parameters = None;
    a.total_ev = Some(240.0);
    a.alpha_m = Some(1.1e-8);
    a.beta_m = Some(6.1e-7);
    a.eta = Some(1.2);
    a.blur_m = 0.0;
    a.x0_m = -6e-8;
    a.dx_m = 4e-8;
    a.nx = nx;
    a.y0_m = 0.0;
    a.dy_m = 4e-8;
    a.ny = ny;
    a.threshold_fraction = None;
    a.direct = Some(dir.join("target.toml"));
    a.direct_histories = 16_000;
    a.direct_replicas = 4;
    a.slab_lo_m = 0.0;
    a.slab_hi_m = Some(2e-8);
    a.floor_fraction = 1e-4;
    run(&a).unwrap();

    let read = |n: &str| std::fs::read_to_string(a.out.join(n)).unwrap();
    let summary: serde_json::Value = serde_json::from_str(&read(SUMMARY_FILE)).unwrap();
    let flagged = summary["direct"]["flagged"].as_u64().unwrap();
    let rows = |text: &str| -> Vec<Vec<f64>> {
        text.lines()
            .skip(1)
            .map(|l| l.split(',').map(|x| x.parse::<f64>().unwrap()).collect())
            .collect()
    };
    let direct = rows(&read(DIRECT_FILE));
    let cmp = rows(&read(COMPARISON_FILE));
    assert_eq!(direct.len(), nx * ny);
    assert_eq!(cmp.len(), nx * ny);
    // The target is named in the summary and the slab is the film.
    assert!(summary["direct"]["target"]
        .as_str()
        .unwrap()
        .ends_with("target.toml"));
    assert_eq!(summary["direct"]["slab_m"][1], 2e-8);

    // The cell at `x = -20` nm (silicon below) against the one at
    // `x = +20` nm (gold below): the convolution is the same on both sides
    // of the edge, the transport dose is several times larger over the gold,
    // well beyond the combined error, and one point of the pair is flagged.
    let (light, heavy) = (&cmp[1], &cmp[2]);
    let (d, h) = (&direct[1], &direct[2]);
    assert!((d[0] + 2e-8).abs() < 1e-14 && (h[0] - 2e-8).abs() < 1e-14);
    assert!(
        (heavy[2] / light[2] - 1.0).abs() < 1e-9,
        "the convolution cannot see the edge"
    );
    assert!(h[2] > 2.0 * d[2], "over gold {} vs silicon {}", h[2], d[2]);
    let se = d[3].hypot(h[3]);
    assert!(se > 0.0, "expected a nonzero combined standard error");
    assert!(h[2] - d[2] > 10.0 * se, "a difference of {}", h[2] - d[2]);
    assert!(
        heavy[6] == 1.0 || light[6] == 1.0,
        "neither point of the pair is flagged"
    );
    assert!(flagged >= 1, "{flagged} points flagged");
}

/// Re-running into a populated `--out` without a threshold removes the
/// previous run's optional contour files and leaves the new summary, which
/// reports no contours. Unrelated files in the directory are untouched.
#[test]
fn rerun_without_a_threshold_removes_the_stale_contour_files() {
    let dir = scratch("exposure-rerun");
    std::fs::write(dir.join("params.csv"), PARAMS).unwrap();
    std::fs::write(dir.join("shots.csv"), "x_m,y_m,weight\n0,0,1\n5e-8,0,2\n").unwrap();

    let mut a = args(&dir, Some(1));
    a.threshold_fraction = None;
    a.threshold = Some(1e10);
    run(&a).unwrap();
    for f in [DOSE_FILE, CONTOURS_FILE, FEATURES_FILE, SUMMARY_FILE] {
        assert!(a.out.join(f).exists(), "{f}");
    }
    let first: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(a.out.join(SUMMARY_FILE)).unwrap()).unwrap();
    assert_eq!(first["contours"]["threshold_ev_per_m2"], 1e10);
    std::fs::write(a.out.join("notes.txt"), "mine").unwrap();

    a.threshold = None;
    run(&a).unwrap();
    assert!(!a.out.join(CONTOURS_FILE).exists());
    assert!(!a.out.join(FEATURES_FILE).exists());
    assert!(a.out.join(DOSE_FILE).exists());
    let second: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(a.out.join(SUMMARY_FILE)).unwrap()).unwrap();
    assert!(second["contours"].is_null());
    assert_eq!(
        std::fs::read_to_string(a.out.join("notes.txt")).unwrap(),
        "mine"
    );
    // The summary is renamed into place, so no temporary sibling is left.
    assert!(!a.out.join(format!(".{SUMMARY_FILE}.tmp")).exists());
}
