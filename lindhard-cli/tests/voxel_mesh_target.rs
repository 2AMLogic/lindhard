//! `[target.voxels]` and `[[target.meshes]]` through the `lindhard` binary
//! (#1114): `check` and `run` for ion and electron inputs, `ions.csv` lateral
//! rows, damage-export masses, mesh provenance, `export-srim`, and the
//! `docs/cli.md` examples.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use lindhard::input::Input;
use lindhard::tally::VoxelReport;
use serde_json::Value;
use sha2::{Digest, Sha256};

mod common;
use common::{assert_budget_closes, scratch};

fn lindhard(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_lindhard"))
        .args(args)
        .output()
        .unwrap()
}

fn ok(args: &[&str]) -> String {
    let o = lindhard(args);
    assert!(
        o.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    String::from_utf8(o.stdout).unwrap()
}

/// An OBJ box `[lo, hi]`, outward-oriented.
fn obj_box(lo: [f64; 3], hi: [f64; 3]) -> String {
    let mut s = String::new();
    for i in 0..8 {
        let c = |a: usize| if i >> a & 1 == 0 { lo[a] } else { hi[a] };
        s.push_str(&format!("v {} {} {}\n", c(0), c(1), c(2)));
    }
    // Vertex `1 + x + 2 y + 4 z`, counter-clockwise seen from outside.
    for f in [
        "1 5 7 3", "2 4 8 6", "1 2 6 5", "3 7 8 4", "1 3 4 2", "5 6 8 7",
    ] {
        s.push_str(&format!("f {f}\n"));
    }
    s
}

fn ion_toml(target: &str, ions: u32) -> String {
    format!(
        r#"
[beam]
ion = "B"
energy_ev = 5000.0
tilt_deg = 30.0

{target}

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
[physics.energies.Si]
e_d_ev = 15.0
[physics.energies.C]
e_d_ev = 28.0

[run]
ions = {ions}
seed = 3
"#
    )
}

/// `target` with carbon in it too, so `[physics.energies.C]` is used.
fn voxels(boundary: &str) -> String {
    format!(
        "[target.voxels]\ndims = [6, 2, 2]\nspacing_nm = [10.0, 3.0, 3.0]\n\
         boundary_y = \"{boundary}\"\nboundary_z = \"{boundary}\"\nmaterials = [\"Si\", \"C\"]\n\
         [[target.voxels.boxes]]\nmaterial = 1\nlo = [0, 0, 0]\nhi = [1, 1, 2]\n"
    )
}

fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p
}

fn run(dir: &Path, name: &str, text: &str) -> PathBuf {
    let input = write(dir, &format!("{name}.toml"), text);
    let out = dir.join(name);
    ok(&["check", input.to_str().unwrap()]);
    ok(&[
        "run",
        input.to_str().unwrap(),
        "--out",
        out.to_str().unwrap(),
    ]);
    out
}

fn lateral_rows(out: &Path) -> usize {
    std::fs::read_to_string(out.join("ions.csv"))
        .unwrap()
        .lines()
        .filter(|l| l.split(',').nth(1) == Some("lateral"))
        .count()
}

#[test]
fn vacuum_lateral_faces_give_lateral_ions_and_periodic_ones_none() {
    let dir = scratch("lateral");
    let vacuum = run(&dir, "vacuum", &ion_toml(&voxels("vacuum"), 300));
    let periodic = run(&dir, "periodic", &ion_toml(&voxels("periodic"), 300));
    assert!(lateral_rows(&vacuum) > 0);
    assert_eq!(lateral_rows(&periodic), 0);

    // The side escapes' energy closes the budget of the summary (#1121).
    for (out, escapes) in [(&vacuum, true), (&periodic, false)] {
        let text = std::fs::read_to_string(out.join("summary.json")).unwrap();
        let summary: Value = serde_json::from_str(&text).unwrap();
        assert_budget_closes(&summary);
        let lateral = summary["results"]["energy_budget_ev_per_ion"]["lateral"]
            .as_f64()
            .unwrap();
        assert_eq!(lateral > 0.0, escapes, "{lateral}");
    }
}

#[test]
fn damage_export_masses_are_volume_times_density() {
    let dir = scratch("mass");
    // A 60 x 6 x 6 nm target whose first 10 nm slice is carbon for y < 3 nm,
    // tallied on a grid that is aligned with neither.
    let tally = "\n[tally.voxel]\norigin_nm = [0.0, 0.0, 0.0]\n\
                 spacing_nm = [7.0, 4.0, 6.0]\ndims = [8, 2, 1]\n";
    let text = ion_toml(&voxels("periodic"), 200) + tally;
    let out = run(&dir, "mass", &text);
    let csv = std::fs::read_to_string(out.join("damage_export.csv")).unwrap();
    assert!(csv.starts_with("# damage export v2\n"));
    let (report, _) = VoxelReport::read_export_csv(&csv).unwrap();

    let r = Input::from_toml_str(&text).unwrap().resolve().unwrap();
    // Regions 0 and 1 are the first x slice at (j = 0) and the next one.
    let density = |source: &str| {
        r.layers
            .iter()
            .find(|l| l.source == source)
            .unwrap()
            .material
            .mass_density()
    };
    let (si, c) = (density("Si"), density("C"));
    let overlap = |a: (f64, f64), b: (f64, f64)| (a.1.min(b.1) - a.0.max(b.0)).max(0.0);
    assert!(!report.voxels.is_empty());
    let nm = 1e-9;
    let mut straddling = 0;
    for v in &report.voxels {
        let [i, j, _] = v.index.map(|x| x as f64);
        let x = (7.0 * i, 7.0 * i + 7.0);
        let y = (4.0 * j, 4.0 * j + 4.0);
        let total = overlap(x, (0.0, 60.0)) * overlap(y, (0.0, 6.0)) * 6.0;
        let carbon = overlap(x, (0.0, 10.0)) * overlap(y, (0.0, 3.0)) * 6.0;
        straddling += usize::from(carbon > 0.0 && carbon < total);
        let expected = (carbon * c + (total - carbon) * si) * nm * nm * nm;
        let got = v.mass_kg.expect("a voxel target has masses");
        assert!(
            (got - expected).abs() <= 1e-9 * expected.max(1e-30),
            "voxel {:?}: {got} vs {expected}",
            v.index
        );
    }
    assert!(straddling > 0, "no voxel straddles the two materials");
}

#[test]
fn mesh_runs_record_the_file_hash_and_export_srim_sees_no_layer_stack() {
    let dir = scratch("mesh");
    let obj = obj_box([0.0, -500.0, -500.0], [200.0, 500.0, 500.0]);
    write(&dir, "block.obj", &obj);
    let mesh = "[[target.meshes]]\nmaterial = \"Si\"\nfile = \"block.obj\"\nunit_nm = 1.0\n";
    let text = ion_toml(mesh, 100).replace("[physics.energies.C]\ne_d_ev = 28.0\n", "");
    let hash: String = Sha256::digest(obj.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let out = run(&dir, "mesh", &text);
    let summary: Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["physics"]["mesh_files"][0]["path"], "block.obj");
    assert_eq!(summary["physics"]["mesh_files"][0]["sha256"], hash.as_str());
    assert_eq!(summary["physics"]["target"][0]["back_nm"], 200.0);

    for (name, out) in [
        ("mesh", out),
        (
            "voxels",
            run(&dir, "voxels", &ion_toml(&voxels("periodic"), 100)),
        ),
    ] {
        ok(&["export-srim", out.to_str().unwrap()]);
        let range = std::fs::read_to_string(out.join("RANGE.TXT")).unwrap();
        assert!(range.contains("into solid target"), "{name}: {range}");
        assert!(!range.contains("Layer"), "{name}: {range}");
    }
}

#[test]
fn electron_voxel_and_mesh_runs_write_their_outputs() {
    let dir = scratch("electron");
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/electron");
    std::fs::copy(
        ex.join("synthetic_plasmon_elf.toml"),
        dir.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    write(
        &dir,
        "block.obj",
        &obj_box([0.0, -500.0, -500.0], [1000.0, 500.0, 500.0]),
    );
    let base = std::fs::read_to_string(ex.join("e_10keV_si.toml"))
        .unwrap()
        .replace("points_per_decade = 8.0", "points_per_decade = 3.0")
        .replace("histories = 1000", "histories = 20");
    let substrate = "substrate = \"Si\"";
    assert!(base.contains(substrate));
    let voxel_target = "[target.voxels]\ndims = [4, 1, 1]\nspacing_nm = [50.0, 100.0, 100.0]\n\
                        boundary_y = \"periodic\"\nmaterials = [\"Si\"]";
    let mesh_target = "[[target.meshes]]\nmaterial = \"Si\"\nfile = \"block.obj\"\nunit_nm = 1.0";
    let tally = "\n[electron.tally.voxel]\norigin_nm = [0.0, 0.0, 0.0]\n\
                 spacing_nm = [70.0, 100.0, 100.0]\ndims = [3, 1, 1]\n";
    for (name, target, has_mass) in [
        ("voxels", voxel_target, true),
        ("meshes", mesh_target, false),
    ] {
        let text = base
            .replace("boundary = \"step-barrier\"", "boundary = \"transparent\"")
            .replace("[target]\n", "")
            .replace(substrate, target)
            + tally;
        let out = run(&dir, name, &text);
        let summary: Value = serde_json::from_str(
            &std::fs::read_to_string(out.join("electron_summary.json")).unwrap(),
        )
        .unwrap();
        let regions = summary["physics"]["target"].as_array().unwrap().len();
        assert_eq!(regions, if has_mass { 4 } else { 1 });
        assert_eq!(summary["physics"]["mesh_files"].is_array(), !has_mass);
        let csv = std::fs::read_to_string(out.join("damage_export.csv")).unwrap();
        let (report, _) = VoxelReport::read_export_csv(&csv).unwrap();
        assert!(!report.voxels.is_empty());
        assert!(report
            .voxels
            .iter()
            .all(|v| v.mass_kg.is_some() == has_mass));
    }
}

/// The TOML block after `<!-- tested: NAME -->` in `docs/cli.md`.
fn doc_block(name: &str) -> String {
    let docs = include_str!("../../docs/cli.md");
    let marker = format!("<!-- tested: {name} -->\n```toml\n");
    let start = docs.find(&marker).expect("marker") + marker.len();
    let len = docs[start..].find("\n```").expect("closing fence");
    docs[start..start + len].to_string() + "\n"
}

#[test]
fn documented_target_examples_resolve() {
    let dir = scratch("docs");
    write(&dir, "pillar.stl", &{
        // An ASCII STL tetrahedron, outward-oriented, around no beam entry.
        let v = [
            [0.0, 0.0, 0.0],
            [20.0, 0.0, 0.0],
            [0.0, 20.0, 0.0],
            [0.0, 0.0, 20.0],
        ];
        let mut s = String::from("solid t\n");
        for f in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]] {
            s.push_str("facet normal 0 0 0\nouter loop\n");
            for i in f {
                let p: [f64; 3] = v[i];
                s.push_str(&format!("vertex {} {} {}\n", p[0], p[1], p[2]));
            }
            s.push_str("endloop\nendfacet\n");
        }
        s + "endsolid t\n"
    });
    // In micrometres, per the example's `unit_nm = 1000.0`.
    write(
        &dir,
        "block.obj",
        &obj_box([0.0, -0.5, -0.5], [0.3, 0.5, 0.5]),
    );
    for name in ["target-voxels", "target-meshes"] {
        let mut text = ion_toml(&doc_block(name), 10);
        if name == "target-meshes" {
            // The meshes are SiO2 and Si: no carbon, and oxygen needs E_d.
            text = text.replace(
                "[physics.energies.C]\ne_d_ev = 28.0",
                "[physics.energies.O]\ne_d_ev = 20.0\ne_s_ev = 2.0",
            );
            text.push_str(
                "\n[materials.SiO2]\ndensity_g_cm3 = 2.2\nelements = [\n\
                 { symbol = \"Si\", atom_fraction = 1.0 },\n\
                 { symbol = \"O\", atom_fraction = 2.0 },\n]\n",
            );
        }
        let p = write(&dir, &format!("{name}.toml"), &text);
        ok(&["check", p.to_str().unwrap()]);
    }
}

#[test]
fn an_escaping_ion_is_recorded_in_the_voxel_on_the_exit_face() {
    // One material throughout, so flights cross voxel faces without events.
    let dir = scratch("exit_voxel");
    let text = ion_toml(
        "[target.voxels]\ndims = [10, 1, 1]\nspacing_nm = [0.2, 10.0, 10.0]\n\
         boundary_y = \"periodic\"\nboundary_z = \"periodic\"\nmaterials = [\"Si\"]\n",
        100,
    )
    .replace("ion = \"B\"", "ion = \"Ar\"")
    .replace("tilt_deg = 30.0", "tilt_deg = 0.0")
    .replace("[physics.energies.C]\ne_d_ev = 28.0\n", "")
    .replace("seed = 3", "seed = 42");
    let out = run(&dir, "exit", &text);
    let csv = std::fs::read_to_string(out.join("ions.csv")).unwrap();
    let voxel_of = |fate: &str| -> Vec<String> {
        csv.lines()
            .filter(|l| l.split(',').nth(1) == Some(fate))
            .map(|l| l.rsplit(',').next().unwrap().to_string())
            .collect()
    };
    let back = voxel_of("transmitted");
    assert!(!back.is_empty());
    assert!(back.iter().all(|v| v == "9"), "{back:?}");
    assert!(voxel_of("backscattered").iter().all(|v| v == "0"));
}
