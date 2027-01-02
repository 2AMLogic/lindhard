//! `lindhard import-layout` through the binary (#434): a layout window and a
//! process stack become a `[[target.solids]]` target that checks and runs.
//!
//! lindhard does not read layouts; `klayout-tools` does. Two kinds of test
//! cover that seam:
//!
//! * Always on (Unix): the command runs a stand-in `klt` that replays the
//!   output of the pinned release, recorded in `tests/data/layout/`
//!   (provenance: `docs/data-provenance.md`). These run in CI with no
//!   layout tool installed.
//! * `#[ignore]`d: the command runs the pinned release itself. It needs
//!   `uvx` (or `LINDHARD_TEST_KLT`) and network access:
//!
//!   ```sh
//!   cargo test -p lindhard-cli --test import_layout -- --ignored
//!   ```
//!
//!   The live tests check the recorded files and the pin's area rounding.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

#[cfg(unix)]
use lindhard::geometry::{ExitOutcome, Face};
#[cfg(unix)]
use lindhard::input::electron::ElectronInput;
use lindhard::input::{Input, Resolved, SolidShape, SolidSpec};
use serde_json::Value;

mod common;
use common::scratch;

const BIN: &str = env!("CARGO_BIN_EXE_lindhard");

fn repo(path: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(path)
}

fn recorded(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/layout")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

fn pin() -> String {
    std::fs::read_to_string(repo("tools/klayout-tools.pin"))
        .unwrap()
        .trim()
        .to_owned()
}

fn text(o: &Output) -> String {
    format!(
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    )
}

fn ok(o: &Output) {
    assert!(o.status.success(), "exit {:?}\n{}", o.status, text(o));
}

/// A cap, then one film per layer of the fixture, each of its own material,
/// then a substrate: the material at mid-depth of a film tells its layer.
const STACK: &str = r#"
[[stack]]
material = "C"
thickness_nm = 10.0

[[stack]]
layer = [1, 0]
rule = "mask"
material = "SiO2"
thickness_nm = 20.0

[[stack]]
layer = [1, 1]
rule = "mask"
material = "C"
thickness_nm = 20.0

[[stack]]
material = "Si"
thickness_nm = 300.0
"#;

const BASE: &str = r#"
[beam]
ion = "B"
energy_ev = 5000.0

[materials.SiO2]
density_g_cm3 = 2.2
elements = [
  { symbol = "Si", atom_fraction = 1.0 },
  { symbol = "O", atom_fraction = 2.0, e_d_ev = 20.0, e_s_ev = 2.0 },
]

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
[physics.energies.Si]
e_d_ev = 15.0
[physics.energies.C]
e_d_ev = 28.0

[run]
ions = 100
seed = 1
"#;

/// One import: its scratch directory, the files it reads and the command
/// that stands for `klt`.
struct Case {
    dir: PathBuf,
    layout: PathBuf,
    stack: PathBuf,
    base: PathBuf,
    top: Option<&'static str>,
    klt: String,
}

impl Case {
    fn new(name: &str, klt: &str) -> Self {
        let dir = scratch(name);
        let write = |file: &str, text: &str| {
            let p = dir.join(file);
            std::fs::write(&p, text).unwrap();
            p
        };
        Self {
            layout: repo("examples/layout/fixture.gds"),
            stack: write("stack.toml", STACK),
            base: write("base.toml", BASE),
            top: None,
            klt: klt.to_owned(),
            dir,
        }
    }

    fn out(&self) -> PathBuf {
        self.dir.join("imported.toml")
    }

    fn import(&self, region: &str) -> Output {
        Command::new(BIN)
            .arg("import-layout")
            .arg(&self.layout)
            .arg("--stack")
            .arg(&self.stack)
            .arg("--base")
            .arg(&self.base)
            .arg("--out")
            .arg(self.out())
            .arg(format!("--region={region}"))
            .args(self.top.iter().flat_map(|top| ["--top", top]))
            .args(["--klt", &self.klt])
            .output()
            .unwrap()
    }

    /// The import must fail before anything is written, saying `what`.
    fn refused(&self, region: &str, what: &[&str]) {
        let o = self.import(region);
        let t = text(&o);
        assert!(!o.status.success(), "{t}");
        for w in what {
            assert!(t.contains(w), "expected {w:?} in:\n{t}");
        }
        assert!(!self.out().exists(), "an output was written:\n{t}");
    }

    fn imported(&self) -> (String, Resolved) {
        let text = std::fs::read_to_string(self.out()).unwrap();
        let r = Input::from_toml_str(&text).unwrap().resolve().unwrap();
        (text, r)
    }
}

/// A stand-in for `klt` that replays files of its own directory: `version`
/// for `--version`; for `polygons`, `survey.json` when the call caps the
/// polygons at one per layer and `export.json` otherwise, or the matching
/// `.error` on standard error with exit status 1. Every call is appended to
/// `calls`. It is run as `sh <script>`, so nothing written by a test is
/// executed directly.
#[cfg(unix)]
mod replay {
    use super::*;

    const SCRIPT: &str = r#"dir=$(dirname "$0")
echo "$*" >> "$dir/calls"
case "$1" in
  --version) cat "$dir/version" ;;
  polygons)
    case " $* " in
      *" --max-polygons 1 "*) f=survey ;;
      *) f=export ;;
    esac
    printf '%s' "$2" > "$dir/$f.path"
    cat "$2" > "$dir/$f.gds" || exit 1
    if [ "$f" = export ] && [ -f "$dir/replacement.gds" ]; then
      mv "$dir/replacement.gds" "$dir/original.gds" || exit 1
    fi
    if [ -f "$dir/$f.error" ]; then cat "$dir/$f.error" >&2; exit 1; fi
    cat "$dir/$f.json" ;;
  *) echo "replay: unexpected arguments: $*" >&2; exit 2 ;;
esac
"#;

    /// A case whose tool replays `export` and `survey` as the pinned release.
    pub(super) fn case(name: &str, export: &str, survey: &str) -> Case {
        let c = Case::new(name, "");
        let script = c.dir.join("klt.sh");
        std::fs::write(&script, SCRIPT).unwrap();
        set(&c, "version", &format!("klt {}\n", pin()));
        set(&c, "export.json", export);
        set(&c, "survey.json", survey);
        Case {
            klt: format!("sh {}", script.display()),
            ..c
        }
    }

    pub(super) fn set(c: &Case, file: &str, text: &str) {
        std::fs::write(c.dir.join(file), text).unwrap();
    }

    pub(super) fn calls(c: &Case) -> Vec<String> {
        std::fs::read_to_string(c.dir.join("calls"))
            .unwrap_or_default()
            .lines()
            .map(str::to_owned)
            .collect()
    }
}

/// The footprint of a generated solid in um2: the `y` by `z` extent of its
/// cuboids. The fixture is rectilinear, so a solid is a cuboid or a union
/// of cuboids that do not overlap.
fn footprint_um2(solid: &SolidSpec) -> f64 {
    let cuboid = |lo: &[f64; 3], hi: &[f64; 3]| (hi[1] - lo[1]) * (hi[2] - lo[2]) * 1e-6;
    match solid {
        SolidSpec::Cuboid { lo_nm, hi_nm, .. } => cuboid(lo_nm, hi_nm),
        SolidSpec::Union { of, .. } => of
            .iter()
            .map(|s| match s {
                SolidShape::Cuboid { lo_nm, hi_nm } => cuboid(lo_nm, hi_nm),
                other => panic!("not a cuboid: {other:?}"),
            })
            .sum(),
        other => panic!("not a cuboid or a union: {other:?}"),
    }
}

/// `merged_area_um2` of a layer in `klt stats --per-layer --format json`.
fn stats_area(stats: &Value, layer: [u64; 2]) -> f64 {
    stats["layers"]
        .as_array()
        .unwrap()
        .iter()
        .find(|l| l["layer"] == layer[0] && l["datatype"] == layer[1])
        .unwrap_or_else(|| panic!("no layer {layer:?} in {stats}"))["merged_area_um2"]
        .as_f64()
        .unwrap()
}

/// Area in um2 where the target holds `material` at depth `x_nm`, counted
/// on a lattice of 0.05 um cells over the window `[l, b, r, t]` (um).
fn sampled_um2(r: &Resolved, x_nm: f64, window: [f64; 4], material: &str) -> f64 {
    const CELL_UM: f64 = 0.05;
    let [l, b, right, t] = window;
    let centre = [0.5 * (l + right), 0.5 * (b + t)];
    let n = |span: f64| (span / CELL_UM).round() as usize;
    let mut hits = 0;
    for i in 0..n(right - l) {
        for j in 0..n(t - b) {
            let at = [
                l + (i as f64 + 0.5) * CELL_UM,
                b + (j as f64 + 0.5) * CELL_UM,
            ];
            let pos = [
                x_nm * 1e-9,
                (at[0] - centre[0]) * 1e-6,
                (at[1] - centre[1]) * 1e-6,
            ];
            let found = r
                .geometry()
                .locate(pos)
                .map(|i| r.layers[i].source.as_str());
            hits += usize::from(found == Some(material));
        }
    }
    hits as f64 * CELL_UM * CELL_UM
}

/// The area check of #434: for each layer, the area of the target that was
/// built against `merged_area_um2` of `klt stats --per-layer` for the same
/// extent.
///
/// The area is taken from the imported geometry twice, and neither number
/// comes from the tool: from the cuboids written to the input file, and
/// from where the resolved target, the one the transport runs on, holds the
/// film's material.
///
/// Tolerance, 1e-9 um2: the fixture's vertices are integers on its 1 nm
/// grid, so every cuboid footprint is a whole number of grid squares (1e-6
/// um2 each) and the lattice cells (50 nm) lie wholly inside or outside
/// every shape. Both areas are therefore exact up to the rounding of the
/// nm2-to-um2 conversion, about 1e-15 um2. The tolerance is a thousandth of
/// one grid square, while the smallest shape that could be lost on this
/// grid has half a square.
fn assert_areas_match_stats(c: &Case, window: [f64; 4], stats: &Value) {
    const TOL_UM2: f64 = 1e-9;
    let (text, r) = c.imported();
    let solids = Input::from_toml_str(&text).unwrap().target.solids;
    // STACK: cap, 1/0 in SiO2 (x 10 to 30 nm), 1/1 in C (30 to 50 nm),
    // substrate.
    assert_eq!(solids.len(), 4, "{text}");
    for (layer, solid, mid_nm, material) in [
        ([1, 0], &solids[1], 20.0, "SiO2"),
        ([1, 1], &solids[2], 40.0, "C"),
    ] {
        let expected = stats_area(stats, layer);
        let written = footprint_um2(solid);
        let located = sampled_um2(&r, mid_nm, window, material);
        assert!(expected > 0.0);
        assert!(
            (written - expected).abs() <= TOL_UM2,
            "layer {layer:?}: solids {written} um2, klt stats {expected} um2"
        );
        assert!(
            (located - expected).abs() <= TOL_UM2,
            "layer {layer:?}: target {located} um2, klt stats {expected} um2"
        );
    }
}

/// The checks on the imported example: the materials of the cross-section,
/// and a run of the requested histories.
fn assert_example_runs(c: &Case) {
    let (text, r) = c.imported();
    assert_eq!(r.geometry().entry_point(), [0.0; 3]);
    assert!(text.contains(&format!("reader:  klt {}", pin())), "{text}");
    // Window 1.5,0.5,2.5,1.5 um: its centre (2, 1) um is the corner of the
    // trench, which is the quarter with y < 0 and z < 0.
    let at = |x_nm: f64, y_nm: f64, z_nm: f64| {
        let pos = [x_nm * 1e-9, y_nm * 1e-9, z_nm * 1e-9];
        r.geometry()
            .locate(pos)
            .map(|i| r.layers[i].source.as_str())
    };
    // Inside and outside the pattern.
    assert_eq!(at(30.0, -250.0, -250.0), Some("SiO2"));
    assert_eq!(at(30.0, 250.0, -250.0), Some("Si"));
    assert_eq!(at(30.0, -250.0, 250.0), Some("Si"));
    // Across the film boundaries: screen oxide, trench, substrate.
    assert_eq!(at(4.9, 250.0, 250.0), Some("SiO2"));
    assert_eq!(at(5.1, 250.0, 250.0), Some("Si"));
    assert_eq!(at(64.9, -250.0, -250.0), Some("SiO2"));
    assert_eq!(at(65.1, -250.0, -250.0), Some("Si"));
    // Outside the window and behind the stack.
    assert_eq!(at(30.0, 501.0, 0.0), None);
    assert_eq!(at(565.1, 0.0, 0.0), None);

    let out = c.out();
    ok(&Command::new(BIN).arg("check").arg(&out).output().unwrap());
    let run = c.dir.join("run");
    ok(&Command::new(BIN)
        .arg("run")
        .arg(&out)
        .arg("--out")
        .arg(&run)
        .args(["--ions", "300"])
        .output()
        .unwrap());
    let summary: Value =
        serde_json::from_str(&std::fs::read_to_string(run.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["results"]["histories"], 300);
    common::assert_budget_closes(&summary);
    // The window is far wider than the cascade: nothing leaves sideways.
    assert_eq!(
        summary["results"]["energy_budget_ev_per_ion"]["lateral"],
        0.0
    );
}

fn example_case(c: Case) -> Case {
    Case {
        stack: repo("examples/layout/stack.toml"),
        base: repo("examples/layout/b_5keV_base.toml"),
        ..c
    }
}

const FULL: &str = "0,0,3,3";
const CLIP: &str = "0.5,0,1.5,0.5";
const EXAMPLE: &str = "1.5,0.5,2.5,1.5";

#[cfg(unix)]
#[test]
fn the_example_layout_and_stack_import_check_and_run() {
    let c = example_case(replay::case(
        "example",
        &recorded("polygons_example.json"),
        &recorded("survey_example.json"),
    ));
    ok(&c.import(EXAMPLE));
    assert_example_runs(&c);

    // What was asked of the tool: its version, the complete polygons of the
    // mapped layer in the window, then every layer with geometry there.
    let layout = std::fs::read_to_string(c.dir.join("export.path")).unwrap();
    assert_eq!(
        replay::calls(&c),
        [
            "--version".to_owned(),
            format!(
                "polygons {layout} --layer 1/0 --region=1.5,0.5,2.5,1.5 --max-polygons 0 \
                 --max-vertices 0 --format json"
            ),
            format!(
                "polygons {layout} --region=1.5,0.5,2.5,1.5 --max-polygons 1 --max-vertices 0 \
                 --format json"
            ),
        ]
    );
}

#[cfg(unix)]
#[test]
fn both_calls_read_the_hashed_bytes_when_the_layout_path_is_replaced() {
    let full = recorded("polygons_full.json");
    let mut c = replay::case("replaced", &full, &full);
    let original = std::fs::read(&c.layout).unwrap();
    c.layout = c.dir.join("original.gds");
    std::fs::write(&c.layout, &original).unwrap();
    replay::set(&c, "replacement.gds", "replacement");
    c.top = Some("-TEST");

    // The stand-in replaces the original path just before the survey.
    ok(&c.import("-1,0,3,3"));
    assert_eq!(std::fs::read(&c.layout).unwrap(), b"replacement");
    for call in ["export", "survey"] {
        let bytes = std::fs::read(c.dir.join(format!("{call}.gds"))).unwrap();
        assert_eq!(bytes, original);
        let snapshot = std::fs::read_to_string(c.dir.join(format!("{call}.path"))).unwrap();
        assert!(!Path::new(&snapshot).exists(), "snapshot left behind");
    }
    let (input, _) = c.imported();
    let digest = lindhard_cli::table_cache::sha256_hex(&original);
    assert!(input.contains(&format!("{} (sha256 {digest})", c.layout.display())));
    let calls = replay::calls(&c);
    assert_eq!(calls.len(), 3);
    for call in &calls[1..] {
        // Values that start with a hyphen stay joined to their option.
        assert!(call.contains(" --top=-TEST "), "{call}");
        assert!(call.contains(" --region=-1,0,3,3 "), "{call}");
    }
}

#[cfg(unix)]
#[test]
fn ion_and_electron_imports_require_the_window_front_centre() {
    const MASK: &str = r#"
ignore = [[1, 1]]
[[stack]]
layer = [1, 0]
rule = "mask"
material = "Si"
thickness_nm = 100.0
"#;
    const ELECTRON: &str = r#"
[electron.beam]
energy_ev = 1000.0
[electron.transport]
cutoff_ev = 20.0
[electron.elastic]
potential = "thomas-fermi-yukawa"
[electron.materials.Si]
optical_elf = "elf.toml"
[run]
histories = 10
seed = 1
"#;
    let full = recorded("polygons_full.json");
    let empty = r#"{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP","truncated":false,
        "layers":[{"layer":1,"datatype":0,"polygon_count":0,"merged_area_um2":0,"polygons":[]}]}"#;
    for kind in ["ion", "electron"] {
        let c = replay::case(&format!("entry-{kind}"), &full, &full);
        if kind == "electron" {
            std::fs::write(&c.base, ELECTRON).unwrap();
            std::fs::copy(
                repo("examples/electron/synthetic_plasmon_elf.toml"),
                c.dir.join("elf.toml"),
            )
            .unwrap();
        } else {
            std::fs::copy(repo("examples/layout/b_5keV_base.toml"), &c.base).unwrap();
        }
        // A lone off-centre mask would move the beam laterally.
        std::fs::write(&c.stack, MASK).unwrap();
        c.refused(FULL, &["beam entry point", "front centre"]);

        // An empty front mask would move it 100 nm into the stack.
        let blanket = "[[stack]]\nmaterial = \"Si\"\nthickness_nm = 200.0\n";
        std::fs::write(&c.stack, format!("{MASK}{blanket}")).unwrap();
        replay::set(&c, "export.json", empty);
        replay::set(&c, "survey.json", empty);
        c.refused("0,2,3,3", &["beam entry point", "front centre"]);

        // Filling the empty front film fixes the origin for either beam.
        std::fs::write(&c.stack, format!("{MASK}fill = \"Si\"\n")).unwrap();
        ok(&c.import("0,2,3,3"));
        let input = std::fs::read_to_string(c.out()).unwrap();
        let target = if kind == "electron" {
            ElectronInput::from_toml_str(&input)
                .unwrap()
                .resolve_in(&c.dir)
                .unwrap()
                .target
        } else {
            Input::from_toml_str(&input)
                .unwrap()
                .resolve()
                .unwrap()
                .target
        };
        assert_eq!(target.geometry().entry_point(), [0.0; 3]);

        // A point beam may land off the centre, but not where a mask without
        // a fill leaves vacuum: here y < 0.
        if kind == "electron" {
            let square = r#"{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP",
                "truncated":false,"layers":[{"layer":1,"datatype":0,"polygon_count":1,
                "merged_area_um2":1.0,
                "polygons":[{"hull_um":[[0,0],[0,1],[1,1],[1,0]],"holes_um":[]}]}]}"#;
            replay::set(&c, "export.json", square);
            replay::set(&c, "survey.json", square);
            std::fs::write(&c.stack, format!("{MASK}{blanket}")).unwrap();
            std::fs::remove_file(c.out()).unwrap();
            let landing = |y: &str| {
                let energy = "energy_ev = 1000.0";
                let base = ELECTRON.replace(energy, &format!("{energy}\nlanding_nm = [{y}, 0.0]"));
                std::fs::write(&c.base, base).unwrap();
            };
            landing("-200.0");
            c.refused("-1,0,1,1", &["electron.beam.landing_nm", "-200", "vacuum"]);
            landing("200.0");
            ok(&c.import("-1,0,1,1"));
        }
    }
}

/// The window is centred on an edge of the mask, or on its corner, and the
/// beam is tilted away from the mask: the first flight is in the oxide next to
/// it, and no ion stops outside the film.
#[cfg(unix)]
#[test]
fn a_beam_on_a_pattern_edge_starts_in_the_material_it_heads_into() {
    const FILM: &str = r#"
ignore = [[1, 1]]
[[stack]]
layer = [1, 0]
rule = "mask"
material = "Si"
fill = "SiO2"
thickness_nm = 10.0
"#;
    // What the pin exports for 1/0 in both windows: the square from the
    // origin to (1, 1) um.
    let square = r#"{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP","truncated":false,
        "layers":[{"layer":1,"datatype":0,"polygon_count":1,"merged_area_um2":1.0,
        "polygons":[{"hull_um":[[0,0],[0,1],[1,1],[1,0]],"holes_um":[]}]}]}"#;
    // The same for a layout whose 1/0 is the triangle below its diagonal.
    let triangle = r#"{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP","truncated":false,
        "layers":[{"layer":1,"datatype":0,"polygon_count":1,"merged_area_um2":0.5,
        "polygons":[{"hull_um":[[0,0],[1,1],[1,0]],"holes_um":[]}]}]}"#;
    // At azimuth 315 degrees the beam leaves the corner with y > 0 > z. At
    // 270 degrees it runs along the edge, out of the mask by rounding. At 90
    // degrees it touches the triangle only at its corner.
    for (name, export, region, azimuth) in [
        ("edge", square, "-1,0,1,1", 180.0_f64),
        ("corner", square, "-1,-1,1,1", 315.0),
        ("along-edge", square, "-1,0,1,1", 270.0),
        ("slanted-corner", triangle, "-1,-1,1,1", 90.0),
    ] {
        let c = replay::case(&format!("launch-{name}"), export, export);
        std::fs::write(&c.stack, FILM).unwrap();
        std::fs::write(&c.base, base_at_azimuth(azimuth)).unwrap();
        ok(&c.import(region));

        let (_, r) = c.imported();
        let g = r.geometry();
        let material = |region: usize| r.layers[region].source.as_str();
        let start = g.entry_point();
        let dir = tilted_beam(azimuth);
        let first = g.exit(g.locate(start).unwrap(), start, dir, 1.0).unwrap();
        let ExitOutcome::Enter { region, pos } = first.outcome else {
            panic!("{name}: {first:?}");
        };
        assert_eq!((first.distance, material(region)), (0.0, "SiO2"), "{name}");
        // Through the oxide and out of the back of the film.
        let second = g.exit(region, pos, dir, 1.0).unwrap();
        assert!((second.distance - 10e-9 / dir[0]).abs() < 1e-15);
        assert!(matches!(
            second.outcome,
            ExitOutcome::Escape {
                face: Face::Back,
                ..
            }
        ));

        let run = c.dir.join("run");
        ok(&Command::new(BIN)
            .arg("run")
            .arg(c.out())
            .arg("--out")
            .arg(&run)
            .args(["--ions", "200"])
            .output()
            .unwrap());
        let ions = std::fs::read_to_string(run.join("ions.csv")).unwrap();
        let mut lines = ions.lines().filter(|l| !l.starts_with('#'));
        let header: Vec<&str> = lines.next().unwrap().split(',').collect();
        let column = |name: &str| header.iter().position(|h| *h == name).unwrap();
        let (fate, x) = (column("fate"), column("x_nm"));
        let mut stopped = 0;
        for line in lines {
            let row: Vec<&str> = line.split(',').collect();
            if row[fate] == "stopped" {
                let depth: f64 = row[x].parse().unwrap();
                assert!((0.0..=10.0).contains(&depth), "{name}: {line}");
                stopped += 1;
            }
        }
        assert!(stopped > 0, "{name}: no ion stopped\n{ions}");
    }
}

/// The unit vector of a beam tilted by 7 degrees at this azimuth.
fn tilted_beam(azimuth_deg: f64) -> [f64; 3] {
    let (tilt, azimuth) = (7f64.to_radians(), azimuth_deg.to_radians());
    [
        tilt.cos(),
        tilt.sin() * azimuth.cos(),
        tilt.sin() * azimuth.sin(),
    ]
}

/// The example's base run description with this beam azimuth.
fn base_at_azimuth(azimuth_deg: f64) -> String {
    let base = std::fs::read_to_string(repo("examples/layout/b_5keV_base.toml")).unwrap();
    let tilted = base.replace(
        "tilt_deg = 7.0",
        &format!("tilt_deg = 7.0\nazimuth_deg = {azimuth_deg:?}"),
    );
    assert_ne!(tilted, base);
    tilted
}

#[cfg(unix)]
#[test]
fn a_distant_polygon_of_the_same_layer_does_not_hold_a_beam_that_leaves_at_an_edge() {
    // The square from the origin, and a triangle whose slanted side lies on a
    // line through the origin. The beam heads along that line, and is 25.95 nm
    // away from the triangle's nearest corner.
    let layers = r#"{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP","truncated":false,
        "layers":[{"layer":1,"datatype":0,"polygon_count":2,"merged_area_um2":1.000073,
        "polygons":[{"hull_um":[[0,0],[0,1],[1,1],[1,0]],"holes_um":[]},
        {"hull_um":[[-0.008,-0.024],[-0.008,-0.003],[-0.001,-0.003]],"holes_um":[]}]}]}"#;
    let c = replay::case("launch-distant-polygon", layers, layers);
    std::fs::write(
        &c.stack,
        r#"
[[stack]]
layer = [1, 0]
rule = "mask"
material = "Si"
fill = "SiO2"
thickness_nm = 500.0
"#,
    )
    .unwrap();
    let azimuth = 251.56505117707798;
    std::fs::write(&c.base, base_at_azimuth(azimuth)).unwrap();
    ok(&c.import("-1,-1,1,1"));

    let (_, r) = c.imported();
    let g = r.geometry();
    let (start, dir) = (g.entry_point(), tilted_beam(azimuth));
    let own = g.locate(start).unwrap();
    assert_eq!(r.layers[own].source, "Si");
    // Also on a flight of 1 nm, far too short to reach the triangle.
    for limit in [1e-9, 1.0] {
        let e = g.exit(own, start, dir, limit).unwrap();
        let ExitOutcome::Enter { region, .. } = e.outcome else {
            panic!("{e:?}");
        };
        assert_eq!(
            (e.distance, r.layers[region].source.as_str()),
            (0.0, "SiO2")
        );
    }
}

#[cfg(unix)]
const UNFILLED_MASK: &str = r#"
[[stack]]
layer = [1, 0]
rule = "mask"
material = "Si"
thickness_nm = 10.0
[[stack]]
material = "Si"
thickness_nm = 30.0
"#;

#[cfg(unix)]
#[test]
fn a_beam_along_an_unfilled_edge_leaves_by_the_side_at_any_window_width() {
    // Without a fill the beam runs along the edge of both films, out of them
    // by rounding: a lateral exit, or a reflection where there is a barrier.
    for half in ["0.15", "0.151"] {
        let square = format!(
            r#"{{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP","truncated":false,
            "layers":[{{"layer":1,"datatype":0,"polygon_count":1,"merged_area_um2":{half},
            "polygons":[{{"hull_um":[[0,0],[0,1],[{half},1],[{half},0]],"holes_um":[]}}]}}]}}"#
        );
        let c = replay::case(&format!("launch-unfilled-{half}"), &square, &square);
        std::fs::write(&c.stack, format!("ignore = [[1, 1]]\n{UNFILLED_MASK}")).unwrap();
        let base = base_at_azimuth(270.0);
        for barrier in [0.0, 2.0] {
            let physics = format!("[physics]\nprimary_surface_binding_ev = {barrier:?}");
            let with = base.replace("[physics]", &physics);
            assert_ne!(with, base);
            std::fs::write(&c.base, with).unwrap();
            let _ = std::fs::remove_file(c.out());
            ok(&c.import(&format!("-{half},0,{half},1")));

            let (_, r) = c.imported();
            let g = r.geometry();
            let (start, dir) = (g.entry_point(), tilted_beam(270.0));
            let e = g.exit(g.locate(start).unwrap(), start, dir, 1.0).unwrap();
            let ExitOutcome::Escape { face, normal } = e.outcome else {
                panic!("{half}: {e:?}");
            };
            assert_eq!(
                (e.distance, face, normal),
                (0.0, Face::Side, [0.0, -1.0, 0.0]),
                "{half}"
            );

            let run = c.dir.join(format!("run-{barrier}"));
            ok(&Command::new(BIN)
                .arg("run")
                .arg(c.out())
                .arg("--out")
                .arg(&run)
                .args(["--ions", "50"])
                .output()
                .unwrap());
            let ions = std::fs::read_to_string(run.join("ions.csv")).unwrap();
            let mut lines = ions.lines().filter(|l| !l.starts_with('#'));
            let header: Vec<&str> = lines.next().unwrap().split(',').collect();
            let column = |name: &str| header.iter().position(|h| *h == name).unwrap();
            let (fate, x) = (column("fate"), column("x_nm"));
            let (mut rows, mut stopped) = (0, 0);
            for line in lines {
                let row: Vec<&str> = line.split(',').collect();
                let depth: f64 = row[x].parse().unwrap();
                if barrier == 0.0 {
                    assert_eq!((row[fate], depth), ("lateral", 0.0), "{half}: {line}");
                } else {
                    // Turned round at the edge, so the ions go into the films;
                    // one that is transmitted leaves at 40 nm depth.
                    assert!(
                        row[fate] != "transmitted" || (depth - 40.0).abs() < 1e-6,
                        "{half}: {line}"
                    );
                    stopped += usize::from(row[fate] == "stopped");
                }
                rows += 1;
            }
            assert_eq!(rows, 50);
            assert!(barrier == 0.0 || stopped > 0, "{half}: no ion stopped");
        }
    }
}

/// Trace the launch directly so a trapped ray fails a bounded test. Each
/// side reflection must be below the 2 eV barrier. After the last one the
/// flight must pass through the film and substrate.
#[cfg(unix)]
fn corner_reflections(name: &str, export: &str, azimuth: f64, count: usize) -> Vec<[f64; 3]> {
    use lindhard::ion::bca::kinematics::refract_out_normal;

    let c = replay::case(&format!("corner-{name}-{azimuth}"), export, export);
    std::fs::write(&c.stack, UNFILLED_MASK).unwrap();
    let base = base_at_azimuth(azimuth)
        .replace("energy_ev = 5000.0", "energy_ev = 200.0")
        .replace("[physics]", "[physics]\nprimary_surface_binding_ev = 2.0");
    std::fs::write(&c.base, base).unwrap();
    ok(&c.import("-0.2,-0.2,0.2,0.2"));

    let (_, r) = c.imported();
    let g = r.geometry();
    let start = g.entry_point();
    let own = g.locate(start).unwrap();
    let mut d = r.beam.direction();
    let barrier = r.config.primary_surface_binding_ev;
    let mut normals = Vec::new();
    for _ in 0..count {
        let e = g.exit(own, start, d, 1.0).unwrap();
        let ExitOutcome::Escape { face, normal } = e.outcome else {
            panic!("{e:?}");
        };
        assert_eq!((e.distance, face), (0.0, Face::Side));
        assert!(
            refract_out_normal(r.beam.energy_ev, d, normal, barrier).is_none(),
            "{name} at {azimuth}°: {e:?}"
        );
        match normal {
            [0.0, -1.0, 0.0] => d[1] = -d[1],
            [0.0, 0.0, -1.0] => d[2] = -d[2],
            _ => panic!("unexpected side normal: {e:?}"),
        }
        normals.push(normal);
    }
    let next = g.exit(own, start, d, 1.0).unwrap();
    assert!((next.at[0] - 40e-9).abs() < 1e-15, "{next:?}");
    assert_eq!(g.locate(d.map(|v| v * 1e-9)), Some(own));
    normals
}

/// The two side faces each reflect a 200 eV beam at the 2 eV barrier.
/// A single diagonal normal would let it escape at the origin.
#[cfg(unix)]
#[test]
fn a_distant_rectangle_does_not_change_reflection_at_a_mask_corner() {
    let single = r#"{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP","truncated":false,
        "layers":[{"layer":1,"datatype":0,"polygon_count":1,"merged_area_um2":0.01,
        "polygons":[{"hull_um":[[0,0],[0,0.1],[0.1,0.1],[0.1,0]],"holes_um":[]}]}]}"#;
    let pair = r#"{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP","truncated":false,
        "layers":[{"layer":1,"datatype":0,"polygon_count":2,"merged_area_um2":0.0101,
        "polygons":[{"hull_um":[[0,0],[0,0.1],[0.1,0.1],[0.1,0]],"holes_um":[]},
        {"hull_um":[[0.15,0.15],[0.15,0.16],[0.16,0.16],[0.16,0.15]],"holes_um":[]}]}]}"#;
    for azimuth in [225.0, 230.0] {
        let expected = corner_reflections("single", single, azimuth, 2);
        assert_ne!(expected[0], expected[1]);
        assert_eq!(corner_reflections("pair", pair, azimuth, 2), expected);
    }
}

/// Two triangular prisms meet at the beam position. At 225 degrees the
/// beam heads out through z = 0. The plane y = 0 touches the right prism
/// only at its tip and would reflect the ion into the gap.
#[cfg(unix)]
#[test]
fn a_reflection_at_touching_mask_corners_enters_the_film() {
    let export = r#"{"schema_version":1,"dbu_um":0.001,"top_cell":"TOP","truncated":false,
        "layers":[{"layer":1,"datatype":0,"polygon_count":1,"merged_area_um2":0.006,
        "polygons":[{"hull_um":[[-0.04,0],[0,0.15],[0,0],[0.04,0.15],[0.04,0]],"holes_um":[]}]}]}"#;
    assert_eq!(
        corner_reflections("touching", export, 225.0, 1),
        [[0.0, 0.0, -1.0]]
    );
}

#[cfg(unix)]
#[test]
fn imported_areas_match_klt_stats_for_overlaps_a_hole_and_a_clipped_window() {
    // The whole layout: 1/0 is two overlapping rectangles (3 um2 drawn, 2
    // um2 merged) and 1/1 a frame with a hole (8 um2). The survey call
    // prints the same layers as the export here (one polygon per layer), so
    // one recorded file is replayed for both.
    let full = recorded("polygons_full.json");
    let c = replay::case("areas-full", &full, &full);
    ok(&c.import(FULL));
    let stats: Value = serde_json::from_str(&recorded("stats_full.json")).unwrap();
    assert_eq!(stats_area(&stats, [1, 0]), 2.0);
    assert_eq!(stats_area(&stats, [1, 1]), 8.0);
    assert_areas_match_stats(&c, [0.0, 0.0, 3.0, 3.0], &stats);

    // A window that cuts both layers, against `klt stats` of the same
    // window written out by `klt clip`.
    let clip = recorded("polygons_clip.json");
    let c = replay::case("areas-clip", &clip, &clip);
    ok(&c.import(CLIP));
    let stats: Value = serde_json::from_str(&recorded("stats_clip.json")).unwrap();
    assert_eq!(stats_area(&stats, [1, 0]), 0.5);
    assert_areas_match_stats(&c, [0.5, 0.0, 1.5, 0.5], &stats);
}

#[cfg(unix)]
#[test]
fn an_unsupported_tool_or_export_is_refused_before_anything_is_written() {
    let full = recorded("polygons_full.json");

    // Even releases with the same verb must match the single pin.
    for version in ["0.10.14", "0.10.16", "0.10.15.dev3"] {
        let c = replay::case(&format!("tool-{version}"), &full, &full);
        replay::set(&c, "version", &format!("klt {version}\n"));
        c.refused(
            FULL,
            &[
                &format!("unsupported klayout-tools {version}"),
                &format!("requires klayout-tools=={}", pin()),
            ],
        );
        assert_eq!(replay::calls(&c), ["--version"]);
    }

    let newer = full.replace("\"schema_version\": 1", "\"schema_version\": 2");
    assert_ne!(newer, full);
    let c = replay::case("schema", &newer, &full);
    c.refused(FULL, &["unsupported `klt polygons` schema_version 2"]);

    // The pin's own output under `--max-vertices 4`: the frame is left out
    // and the export says so.
    let capped = recorded("polygons_truncated.json");
    let c = replay::case("truncated", &capped, &full);
    c.refused(FULL, &["incomplete (truncated: true)"]);

    // The same export with the flag cleared still lists too few polygons.
    let unflagged = capped.replace("\"truncated\": true", "\"truncated\": false");
    assert_ne!(unflagged, capped);
    let c = replay::case("short", &unflagged, &full);
    c.refused(FULL, &["layer 1/1: the export lists 0 of its 1 polygons"]);
}

#[cfg(unix)]
#[test]
fn a_stack_that_does_not_fit_the_layout_names_the_entry_or_the_layer() {
    let full = recorded("polygons_full.json");

    // An invalid thickness: the stack is refused before the tool is run.
    let c = replay::case("thickness", &full, &full);
    std::fs::write(
        &c.stack,
        STACK.replace("thickness_nm = 20.0", "thickness_nm = -20.0"),
    )
    .unwrap();
    c.refused(FULL, &["invalid process stack", "stack[1].thickness_nm"]);
    assert!(replay::calls(&c).is_empty());

    // A film on a layer the layout does not carry: the pin's error for
    // `--layer 2/0`, with the entry that asked for it.
    let c = replay::case("absent", &full, &full);
    std::fs::write(&c.stack, STACK.replace("layer = [1, 1]", "layer = [2, 0]")).unwrap();
    replay::set(&c, "export.error", &recorded("error_absent_layer.json"));
    c.refused(
        FULL,
        &["stack[2].layer = [2, 0]", "the layout has no layer 2/0"],
    );

    // A layer with geometry in the window that no film maps: 1/0 here.
    let c = replay::case("unmapped", &full, &full);
    let only_frame = STACK.replace(
        "[[stack]]\nlayer = [1, 0]\nrule = \"mask\"\nmaterial = \"SiO2\"\nthickness_nm = 20.0\n",
        "",
    );
    assert_ne!(only_frame, STACK);
    std::fs::write(&c.stack, &only_frame).unwrap();
    c.refused(
        FULL,
        &["layer 1/0 has geometry in the region but no [[stack]] entry maps it"],
    );
    // Listing it in `ignore` is the other way to account for it.
    std::fs::write(&c.stack, format!("ignore = [[1, 0]]\n{only_frame}")).unwrap();
    ok(&c.import(FULL));
}

/// The pinned release as a command: `LINDHARD_TEST_KLT`, or `uvx` with the
/// version of `tools/klayout-tools.pin`.
fn pinned_klt() -> String {
    std::env::var("LINDHARD_TEST_KLT")
        .unwrap_or_else(|_| format!("uvx --from klayout-tools=={} klt", pin()))
}

/// Run the pinned `klt` in `dir` and return its standard output.
fn klt(dir: &Path, args: &[&str]) -> Output {
    let words: Vec<String> = pinned_klt().split_whitespace().map(str::to_owned).collect();
    Command::new(&words[0])
        .args(&words[1..])
        .args(args)
        .current_dir(dir)
        .output()
        .unwrap_or_else(|e| panic!("cannot run {words:?}: {e}"))
}

fn klt_json(dir: &Path, args: &[&str]) -> Value {
    let o = klt(dir, args);
    ok(&o);
    serde_json::from_slice(&o.stdout).unwrap()
}

/// The pinned reader truncates each ring area to whole grid squares. Check
/// single and repeated triangles, and a triangle cut out of a square.
#[test]
#[ignore = "runs the klayout-tools release of tools/klayout-tools.pin"]
fn the_pin_quantizes_each_ring_but_the_import_keeps_half_squares() {
    let mut c = Case::new("pinned-triangles", &pinned_klt());
    let shapes = r#"{"shapes":[
        {"layer":[1,0],"polygon_um":[[0,0],[1.001,0],[0,1.001]]},
        {"layer":[1,1],"polygon_um":[[0,0],[1.001,0],[0,1.001]]},
        {"layer":[1,1],"polygon_um":[[2,0],[3.001,0],[2,1.001]]},
        {"layer":[1,2],"polygon_um":[[0,0],[3,0],[3,3],[0,3],[0,1],
            [1,1],[1,2.001],[2.001,1],[1,1],[0,1]]}
    ]}"#;
    ok(&klt(
        &c.dir,
        &["draw", "--params", shapes, "-o", "triangles.gds"],
    ));
    // The import reads an OASIS copy whose cell name looks like an option.
    ok(&klt(
        &c.dir,
        &[
            "draw",
            "--params",
            shapes,
            "--cell-name=-TEST",
            "-o",
            "triangles.oas",
        ],
    ));
    c.layout = c.dir.join("triangles.oas");
    c.top = Some("-TEST");
    let frame = r#"
[[stack]]
layer = [1, 2]
rule = "mask"
material = "Si"
thickness_nm = 20.0
"#;
    std::fs::write(&c.stack, format!("{STACK}{frame}")).unwrap();
    let stats = klt_json(
        &c.dir,
        &["stats", "triangles.gds", "--per-layer", "--format", "json"],
    );
    // A negative left edge must survive both calls through the CLI.
    ok(&c.import("-1,0,4,3"));
    let (input, r) = c.imported();
    for (datatype, reported, exact) in [
        (0, 0.501, 0.5010005),
        (1, 1.002, 1.002001),
        (2, 8.499, 8.4989995),
    ] {
        assert!((stats_area(&stats, [1, datatype]) - reported).abs() < 1e-12);
        let line = input
            .lines()
            .find(|s| s.starts_with(&format!("#   layer 1/{datatype}:")))
            .unwrap();
        let area = line
            .split_once("polygon(s), ")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<f64>()
            .unwrap();
        assert!((area - exact).abs() < 1e-12, "{line}");
    }
    // Probe either side of x + y = 1001 nm in the second copy at X = 2 um.
    let at = |x_nm: f64| {
        r.geometry()
            .locate([40e-9, (500.0 + x_nm) * 1e-9, -1000e-9])
    };
    assert!(at(500.75).is_some());
    assert!(at(501.25).is_none());
}

/// The whole seam against the pinned release itself (needs `uvx` and the
/// network, or `LINDHARD_TEST_KLT`; see the module docs).
#[test]
#[ignore = "runs the klayout-tools release of tools/klayout-tools.pin"]
fn the_pinned_klayout_tools_imports_the_fixture() {
    let examples = repo("examples/layout");
    let version = klt(&examples, &["--version"]);
    ok(&version);
    assert_eq!(
        String::from_utf8_lossy(&version.stdout).trim(),
        format!("klt {}", pin())
    );

    // The recorded files are what the pin prints for the checked-in layout.
    let complete = [
        "--max-polygons",
        "0",
        "--max-vertices",
        "0",
        "--format",
        "json",
    ];
    let both = ["--layer", "1/0", "--layer", "1/1"];
    for (file, selection, region, caps) in [
        ("polygons_full.json", &both[..], FULL, complete),
        ("polygons_clip.json", &both[..], CLIP, complete),
        ("polygons_example.json", &both[..2], EXAMPLE, complete),
        (
            "polygons_truncated.json",
            &both[..],
            FULL,
            [
                "--max-polygons",
                "0",
                "--max-vertices",
                "4",
                "--format",
                "json",
            ],
        ),
        (
            "survey_example.json",
            &[][..],
            EXAMPLE,
            [
                "--max-polygons",
                "1",
                "--max-vertices",
                "0",
                "--format",
                "json",
            ],
        ),
    ] {
        let mut args = vec!["polygons", "fixture.gds"];
        args.extend_from_slice(selection);
        args.extend_from_slice(&["--region", region]);
        args.extend_from_slice(&caps);
        let expected: Value = serde_json::from_str(&recorded(file)).unwrap();
        assert_eq!(klt_json(&examples, &args), expected, "{file}");
    }
    let absent = klt(
        &examples,
        &[
            "polygons",
            "fixture.gds",
            "--layer",
            "2/0",
            "--format",
            "json",
        ],
    );
    assert_eq!(absent.status.code(), Some(1));
    let expected: Value = serde_json::from_str(&recorded("error_absent_layer.json")).unwrap();
    let printed: Value = serde_json::from_slice(&absent.stderr).unwrap();
    assert_eq!(printed, expected);

    // The fixture is what `klt draw` writes from its description, as GDSII
    // and as OASIS.
    let dir = scratch("pinned");
    let drawn = |name: &str| {
        let out = dir.join(name);
        let o = klt(
            &examples,
            &[
                "draw",
                "--params",
                "fixture.json",
                "-o",
                out.to_str().unwrap(),
            ],
        );
        ok(&o);
        out
    };
    assert_eq!(
        std::fs::read(drawn("fixture.gds")).unwrap(),
        std::fs::read(examples.join("fixture.gds")).unwrap()
    );
    let oasis = drawn("fixture.oas");

    // Areas against `klt stats --per-layer`, live: the whole layout, then a
    // window against the same window written by `klt clip`.
    let stats = klt_json(
        &examples,
        &["stats", "fixture.gds", "--per-layer", "--format", "json"],
    );
    let recorded_stats: Value = serde_json::from_str(&recorded("stats_full.json")).unwrap();
    assert_eq!(stats["layers"], recorded_stats["layers"]);
    let c = Case::new("pinned-full", &pinned_klt());
    ok(&c.import(FULL));
    assert_areas_match_stats(&c, [0.0, 0.0, 3.0, 3.0], &stats);
    let full = std::fs::read_to_string(c.out()).unwrap();

    let clipped = dir.join("clipped.gds");
    ok(&klt(
        &examples,
        &[
            "clip",
            "fixture.gds",
            "--region",
            "[0.5, 0, 1.5, 0.5]",
            "-o",
            clipped.to_str().unwrap(),
        ],
    ));
    let stats = klt_json(
        &dir,
        &["stats", "clipped.gds", "--per-layer", "--format", "json"],
    );
    let recorded_stats: Value = serde_json::from_str(&recorded("stats_clip.json")).unwrap();
    assert_eq!(stats["layers"], recorded_stats["layers"]);
    let c = Case::new("pinned-clip", &pinned_klt());
    ok(&c.import(CLIP));
    assert_areas_match_stats(&c, [0.5, 0.0, 1.5, 0.5], &stats);

    // The OASIS copy gives the same target.
    let c = Case {
        layout: oasis,
        ..Case::new("pinned-oasis", &pinned_klt())
    };
    ok(&c.import(FULL));
    let solids = |text: &str| Input::from_toml_str(text).unwrap().target.solids;
    assert_eq!(
        solids(&std::fs::read_to_string(c.out()).unwrap()),
        solids(&full)
    );

    // A layer the layout does not carry, and the example end to end.
    let c = Case::new("pinned-absent", &pinned_klt());
    std::fs::write(&c.stack, STACK.replace("layer = [1, 1]", "layer = [2, 0]")).unwrap();
    c.refused(
        FULL,
        &["stack[2].layer = [2, 0]", "the layout has no layer 2/0"],
    );
    let c = example_case(Case::new("pinned-example", &pinned_klt()));
    ok(&c.import(EXAMPLE));
    assert_example_runs(&c);
}
