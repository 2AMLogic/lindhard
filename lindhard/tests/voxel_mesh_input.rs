//! `[target.voxels]` and `[[target.meshes]]` inputs (#1114): resolution and its
//! refusals, the mesh loaders, one finite slab described four ways for ions
//! and electrons, and determinism across thread counts.

use std::path::{Path, PathBuf};

use lindhard::input::electron::{assemble, ElectronInput, ResolvedElectron};
use lindhard::input::{Input, InputError, Resolved, Target, MAX_TARGET_VOXELS};
use lindhard::tally::{ElectronReport, IonReport, IonTally};

mod common;
use common::with_threads;

/// A directory holding the slab `[0, 30] x [-5000, 5000]^2` nm as binary STL,
/// ASCII STL and OBJ, and the electron example's ELF.
fn scratch(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("voxel_mesh_input")
        .join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    let tris = box_triangles([0.0, -5000.0, -5000.0], [30.0, 5000.0, 5000.0]);
    std::fs::write(d.join("slab.stl"), binary_stl(&tris)).unwrap();
    std::fs::write(d.join("ascii.stl"), ascii_stl(&tris)).unwrap();
    std::fs::write(d.join("slab.obj"), obj(&tris)).unwrap();
    std::fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../examples/electron/synthetic_plasmon_elf.toml"),
        d.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    d
}

/// The 12 outward-facing triangles of an axis-aligned box.
fn box_triangles(lo: [f64; 3], hi: [f64; 3]) -> Vec<[[f64; 3]; 3]> {
    let p =
        |i: usize, j: usize, k: usize| [[lo[0], hi[0]][i], [lo[1], hi[1]][j], [lo[2], hi[2]][k]];
    let quads = [
        [p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)],
        [p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1)],
        [p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1)],
        [p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0)],
        [p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0)],
        [p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)],
    ];
    quads
        .iter()
        .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
        .collect()
}

fn binary_stl(tris: &[[[f64; 3]; 3]]) -> Vec<u8> {
    let mut out = vec![0u8; 80];
    out.extend((tris.len() as u32).to_le_bytes());
    for t in tris {
        out.extend([0u8; 12]);
        for v in t {
            for &c in v {
                out.extend((c as f32).to_le_bytes());
            }
        }
        out.extend([0u8; 2]);
    }
    out
}

fn ascii_stl(tris: &[[[f64; 3]; 3]]) -> String {
    let mut s = String::from("solid box\n");
    for t in tris {
        s.push_str("facet normal 0 0 0\nouter loop\n");
        for v in t {
            s.push_str(&format!("vertex {} {} {}\n", v[0], v[1], v[2]));
        }
        s.push_str("endloop\nendfacet\n");
    }
    s + "endsolid box\n"
}

fn obj(tris: &[[[f64; 3]; 3]]) -> String {
    let mut s = String::new();
    for t in tris {
        for v in t {
            s.push_str(&format!("v {} {} {}\n", v[0], v[1], v[2]));
        }
        s.push_str("f -3 -2 -1\n");
    }
    s
}

const LAYERS: &str = "[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = 30.0\n";
const SOLIDS: &str = "[[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Si\"\n\
                      lo_nm = [0.0, -5000.0, -5000.0]\nhi_nm = [30.0, 5000.0, 5000.0]\n";
const VOXELS: &str = "[target.voxels]\ndims = [3, 2, 2]\nspacing_nm = [10.0, 20.0, 20.0]\n\
                      boundary_y = \"periodic\"\nboundary_z = \"periodic\"\nmaterials = [\"Si\"]\n";

fn mesh(file: &str) -> String {
    format!("[[target.meshes]]\nmaterial = \"Si\"\nfile = \"{file}\"\nunit_nm = 1.0\n")
}

fn ion_toml(target: &str) -> String {
    format!(
        r#"
[beam]
ion = "B"
energy_ev = 5000.0
tilt_deg = 7.0

{target}

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 4000
seed = 42

[tally]
depth_bin_nm = 1.0
depth_bins = 30
"#
    )
}

fn electron_toml(target: &str) -> String {
    format!(
        r#"
[electron.beam]
energy_ev = 10000.0

[electron.transport]
cutoff_ev = 20.0

[electron.elastic]
potential = "thomas-fermi-yukawa"

[electron.tables]
min_energy_ev = 20.0
points_per_decade = 3.0

[electron.materials.Si]
optical_elf = "synthetic_plasmon_elf.toml"

{target}

[run]
histories = 10
seed = 1
"#
    )
}

fn ion(dir: &Path, text: &str) -> Result<Resolved, InputError> {
    Input::from_toml_str(text).and_then(|i| i.resolve_in(dir))
}

fn electron(dir: &Path, text: &str) -> Result<ResolvedElectron, InputError> {
    ElectronInput::from_toml_str(text).and_then(|i| i.resolve_in(dir))
}

fn ion_report(r: &Resolved, threads: usize) -> IonReport {
    let table = r.scattering_table();
    let stopping = r.stopping_model();
    let bca = r.bca(&*stopping, &table).unwrap();
    let proto = IonTally::new(
        r.geometry(),
        &bca.species_z(),
        r.ion_tally_config().unwrap(),
    )
    .unwrap();
    with_threads(threads, || bca.run(|| proto.clone()))
        .unwrap()
        .report(false)
}

fn electron_report(r: &ResolvedElectron, n: u64, threads: usize) -> ElectronReport {
    let tables = assemble::material_tables(r).unwrap();
    let e = assemble::transport(r, &tables).unwrap();
    let proto = e.tally(r.tally.clone()).unwrap();
    with_threads(threads, || {
        e.run(7, n, 16, &r.primary, || proto.clone())
            .unwrap()
            .tally
            .report()
    })
}

/// `|a - b|` within four standard deviations of two independent counts.
fn counts_agree(what: &str, a: f64, b: f64) {
    assert!(
        (a - b).abs() <= 4.0 * (a + b).max(1.0).sqrt(),
        "{what}: {a} vs {b}"
    );
}

#[test]
fn one_slab_described_four_ways_agrees_for_ions() {
    let dir = scratch("ions");
    let stack = ion_report(&ion(&dir, &ion_toml(LAYERS)).unwrap(), 2);
    assert!(stack.budget.transmitted > 0.0);
    let mean = |r: &IonReport| r.range.depth.as_ref().unwrap().mean;
    for (name, target) in [
        ("solids", SOLIDS.to_string()),
        ("voxels", VOXELS.to_string()),
        ("meshes", mesh("slab.stl")),
    ] {
        let r = ion_report(&ion(&dir, &ion_toml(&target)).unwrap(), 2);
        assert_eq!(r.budget.lateral, 0.0, "{name}: side escape");
        // Standard error of the mean depth is well below 0.2 nm here.
        assert!(
            (mean(&r) - mean(&stack)).abs() <= 0.5e-9,
            "{name}: depth {} vs {}",
            mean(&r),
            mean(&stack)
        );
        counts_agree(
            &format!("{name} stopped"),
            r.range.stopped as f64,
            stack.range.stopped as f64,
        );
        counts_agree(
            &format!("{name} backscattered"),
            r.escapes.backscatter_coefficient * 4000.0,
            stack.escapes.backscatter_coefficient * 4000.0,
        );
        counts_agree(
            &format!("{name} transmitted"),
            r.escapes.transmission_coefficient * 4000.0,
            stack.escapes.transmission_coefficient * 4000.0,
        );
    }
}

#[test]
fn one_slab_described_four_ways_agrees_for_electrons() {
    let dir = scratch("electrons");
    let n = 3_000;
    let stack = electron_report(&electron(&dir, &electron_toml(LAYERS)).unwrap(), n, 2);
    assert!(stack.front.count > 0 && stack.back.count > 0);
    for (name, target) in [
        ("solids", SOLIDS.to_string()),
        ("voxels", VOXELS.to_string()),
        ("meshes", mesh("slab.stl")),
    ] {
        let r = electron_report(&electron(&dir, &electron_toml(&target)).unwrap(), n, 2);
        assert_eq!(r.fates.escaped_side, 0, "{name}: side escape");
        counts_agree(
            &format!("{name} front"),
            r.front.count as f64,
            stack.front.count as f64,
        );
        counts_agree(
            &format!("{name} back"),
            r.back.count as f64,
            stack.back.count as f64,
        );
        let (a, b) = (r.budget.deposited_ev, stack.budget.deposited_ev);
        assert!((a - b).abs() <= 0.02 * b, "{name}: deposited {a} vs {b}");
        // Where the energy went in depth: independent runs of 3000 histories,
        // so 3 % is a statistical margin, far below a shift of one bin.
        let (a, b) = (mean_depth(&r), mean_depth(&stack));
        assert!((a - b).abs() <= 0.03 * b, "{name}: mean depth {a} vs {b}");
        assert!(r.budget.relative_imbalance < 1e-12, "{name}");
    }
}

#[test]
fn results_are_identical_at_one_and_four_threads() {
    let dir = scratch("threads");
    // Periodic and vacuum lateral faces, two materials, and a mesh.
    let voxels = "[target.voxels]\ndims = [4, 3, 3]\nspacing_nm = [8.0, 4.0, 4.0]\n\
                  boundary_y = \"periodic\"\nmaterials = [\"Si\", \"C\"]\n\
                  [[target.voxels.boxes]]\nmaterial = 1\nlo = [0, 0, 0]\nhi = [2, 2, 3]\n";
    let carbon_ion = "e_d_ev = 15.0\n[physics.energies.C]\ne_d_ev = 28.0";
    let carbon_electron = "[electron.materials.C]\n\
                           optical_elf = \"synthetic_plasmon_elf.toml\"\n\
                           [electron.materials.Si]";
    for (ion_text, electron_text) in [
        (
            ion_toml(voxels).replace("e_d_ev = 15.0", carbon_ion),
            electron_toml(voxels).replace("[electron.materials.Si]", carbon_electron),
        ),
        (
            ion_toml(&mesh("slab.obj")),
            electron_toml(&mesh("slab.obj")),
        ),
    ] {
        let r = ion(&dir, &ion_text).unwrap();
        assert_eq!(ion_report(&r, 1), ion_report(&r, 4));
        let r = electron(&dir, &electron_text).unwrap();
        assert_eq!(electron_report(&r, 500, 1), electron_report(&r, 500, 4));
    }
}

#[test]
fn voxel_cells_and_boxes_fill_the_grid_in_order() {
    let dir = scratch("fill");
    let text = ion_toml(
        "[target.voxels]\ndims = [2, 2, 1]\nspacing_nm = [10.0, 10.0, 10.0]\n\
         materials = [\"Si\", \"C\", \"Cu\"]\ncells = [1, 0, 0, 1]\n\
         [[target.voxels.boxes]]\nmaterial = 0\nlo = [0, 0, 0]\nhi = [1, 1, 1]\n",
    )
    .replace(
        "e_d_ev = 15.0",
        "e_d_ev = 15.0\n[physics.energies.C]\ne_d_ev = 28.0\n\
         [physics.energies.Cu]\ne_d_ev = 30.0",
    );
    let r = ion(&dir, &text).unwrap();
    let Target::Voxels(g) = &r.target else {
        panic!("expected voxels")
    };
    let sources: Vec<&str> = r.layers.iter().map(|l| l.source.as_str()).collect();
    assert_eq!(sources, ["Si", "Si", "Si", "C"]);
    // The unused palette entry is not a material of the geometry.
    assert_eq!(lindhard::geometry::Geometry::n_materials(g), 2);
}

#[test]
fn every_mesh_format_loads_and_is_recorded_by_hash() {
    let dir = scratch("formats");
    let mut volumes = Vec::new();
    for file in ["slab.stl", "ascii.stl", "slab.obj"] {
        let r = ion(&dir, &ion_toml(&mesh(file))).unwrap();
        let Target::Mesh(g) = &r.target else {
            panic!("expected a mesh")
        };
        volumes.push(g.mesh(0).volume_m3());
        assert_eq!(r.mesh_files.len(), 1);
        assert_eq!(r.mesh_files[0].path, file);
        assert_eq!(r.mesh_files[0].sha256.len(), 64);
        // The same bytes from memory resolve to the same target and record.
        let bytes = std::fs::read(dir.join(file)).unwrap();
        let files = [(file.to_string(), bytes)].into_iter().collect();
        let m = Input::from_toml_str(&ion_toml(&mesh(file)))
            .unwrap()
            .resolve_with_files(&files)
            .unwrap();
        assert_eq!(m.mesh_files[0].sha256, r.mesh_files[0].sha256);
        let e = electron(&dir, &electron_toml(&mesh(file))).unwrap();
        assert_eq!(e.mesh_files[0].sha256, r.mesh_files[0].sha256);
    }
    let v = 30e-9 * 1e-5 * 1e-5;
    assert!(
        volumes.iter().all(|x| (x - v).abs() <= 1e-6 * v),
        "{volumes:?}"
    );
}

/// The key of an `Invalid` error and its message, from both inputs.
fn refusals(dir: &Path, target: &str) -> [(String, String); 2] {
    let parts = |e: InputError| match e {
        InputError::Invalid { field, message } => (field, message),
        other => panic!("expected Invalid, got {other}"),
    };
    [
        parts(ion(dir, &ion_toml(target)).unwrap_err()),
        parts(electron(dir, &electron_toml(target)).unwrap_err()),
    ]
}

#[test]
fn invalid_targets_are_refused_naming_the_key() {
    let dir = scratch("refusals");
    std::fs::write(dir.join("broken.stl"), "solid x\nvertex 0 0\n").unwrap();
    let mut open = box_triangles([0.0; 3], [1.0; 3]);
    open.pop();
    std::fs::write(dir.join("open.obj"), obj(&open)).unwrap();

    let grid = |dims: &str, rest: &str| {
        format!(
            "[target.voxels]\ndims = {dims}\nspacing_nm = [1.0, 1.0, 1.0]\n\
             materials = [\"Si\"]\n{rest}"
        )
    };
    let cases: Vec<(String, &str, &str)> = vec![
        (
            format!("{LAYERS}{VOXELS}"),
            "target.voxels",
            "one target kind",
        ),
        (
            format!("{LAYERS}{}", mesh("slab.stl")),
            "target.meshes",
            "one target kind",
        ),
        (
            format!("{VOXELS}{}", mesh("slab.stl")),
            "target.meshes",
            "[target.voxels]",
        ),
        (
            format!("{SOLIDS}{VOXELS}"),
            "target.voxels",
            "[[target.solids]]",
        ),
        (grid("[0, 1, 1]", ""), "target.voxels.dims", "at least 1"),
        (
            grid(&format!("[{}, 1, 1]", MAX_TARGET_VOXELS + 1), ""),
            "target.voxels.dims",
            "limit",
        ),
        (
            // The product overflows `usize`.
            grid("[4294967296, 4294967296, 4294967296]", ""),
            "target.voxels.dims",
            "limit",
        ),
        (
            grid("[2, 1, 1]", "cells = [0]\n"),
            "target.voxels.cells",
            "needs 2",
        ),
        (
            grid("[2, 1, 1]", "cells = [0, 1]\n"),
            "target.voxels.cells[1]",
            "palette",
        ),
        (
            grid(
                "[2, 1, 1]",
                "[[target.voxels.boxes]]\nmaterial = 0\nlo = [0, 0, 0]\nhi = [3, 1, 1]\n",
            ),
            "target.voxels.boxes[0]",
            "lo < hi <= dims",
        ),
        (mesh("missing.stl"), "target.meshes[0].file", "missing.stl"),
        (mesh("broken.stl"), "target.meshes[0].file", "broken.stl"),
        (mesh("open.obj"), "target.meshes[0].file", "open.obj"),
        (mesh("slab.ply"), "target.meshes[0].file", "slab.ply"),
        (
            mesh("slab.stl").replace("unit_nm = 1.0", "unit_nm = 0.0"),
            "target.meshes[0].unit_nm",
            "positive",
        ),
    ];
    for (target, field, needle) in cases {
        for (got, message) in refusals(&dir, &target) {
            assert_eq!(got, field, "{target}: {message}");
            assert!(message.contains(needle), "{field}: {message}");
        }
    }

    for target in [VOXELS.to_string(), mesh("slab.stl")] {
        // Unknown keys.
        let extra = format!("{target}surprise = 1\n");
        assert!(ion(&dir, &ion_toml(&extra)).is_err());
        assert!(electron(&dir, &electron_toml(&extra)).is_err());

        let field = |r: Result<Resolved, InputError>| match r.unwrap_err() {
            InputError::Invalid { field, .. } => field,
            other => panic!("{other}"),
        };
        let crystal = "\n[[crystal]]\nlayers = [0]\npreset = \"Si\"\nnormal = [0, 0, 1]\n\
                       reference = [0, 1, 0]\n";
        assert_eq!(field(ion(&dir, &(ion_toml(&target) + crystal))), "crystal");
        let dynamic = "\n[dynamic]\nfluence_cm2 = 1e15\nions_per_step = 100\nslab_nm = 5.0\n";
        let key = if target.contains("meshes") {
            "target.meshes"
        } else {
            "target.voxels"
        };
        assert_eq!(field(ion(&dir, &(ion_toml(&target) + dynamic))), key);

        for (key, text) in [
            (
                "electron.transport.boundary",
                electron_toml(&target).replace(
                    "cutoff_ev = 20.0",
                    "cutoff_ev = 20.0\nboundary = \"step-barrier\"",
                ),
            ),
            (
                "electron.tally.dose",
                electron_toml(&target) + "\n[electron.tally.dose]\ndepth_bins_per_layer = 3\n",
            ),
            (
                "electron.tally.exposure",
                electron_toml(&target)
                    + "\n[electron.tally.exposure]\nlambda = 5.0\n\
                       beam = { kind = \"gaussian\", sigma_nm = 2.0 }\n\
                       [[electron.tally.exposure.volumes]]\nname = \"a\"\nshape = \"cylinder\"\n\
                       radius_nm = 10.0\ndepth_lo_nm = 0.0\ndepth_hi_nm = 5.0\n",
            ),
        ] {
            match electron(&dir, &text) {
                Err(InputError::Invalid { field, .. }) => assert_eq!(field, key),
                other => panic!("{key}: {other:?}"),
            }
        }
    }
}

#[test]
fn bremsstrahlung_input_names_the_unsupported_target_kind() {
    let dir = scratch("bremsstrahlung");
    for (target, name) in [
        (VOXELS.to_string(), "[target.voxels]"),
        (mesh("slab.stl"), "[[target.meshes]]"),
    ] {
        let text = electron_toml(&target) + "\n[electron.bremsstrahlung]\n";
        match electron(&dir, &text) {
            Err(InputError::Invalid { field, message }) => {
                assert_eq!(field, "electron.bremsstrahlung");
                assert!(message.contains(name), "{message}");
            }
            other => panic!("{name}: {other:?}"),
        }
    }
}

#[test]
fn the_voxel_limit_accounts_for_the_depth_bins() {
    let dir = scratch("cost");
    let text = ion_toml(
        "[target.voxels]\ndims = [10000, 1, 1]\nspacing_nm = [1.0, 1.0, 1.0]\n\
         materials = [\"Si\"]\n",
    );
    ion(&dir, &text).unwrap();
    let e = ion(&dir, &text.replace("depth_bins = 30", "depth_bins = 1000")).unwrap_err();
    assert!(e.to_string().contains("tally.depth_bins"), "{e}");
}

fn mean_depth(r: &ElectronReport) -> f64 {
    r.generation_volume.as_ref().expect("deposits").mean_m[0]
}

/// Reverse the winding of triangles.
fn inverted(tris: &[[[f64; 3]; 3]]) -> Vec<[[f64; 3]; 3]> {
    tris.iter().map(|t| [t[0], t[2], t[1]]).collect()
}

#[test]
fn every_shell_of_a_mesh_must_face_away_from_the_solid() {
    let dir = scratch("shells");
    let outer = box_triangles([0.0, -50.0, -50.0], [30.0, 50.0, 50.0]);
    let apart = box_triangles([0.0, 60.0, 60.0], [1.0, 70.0, 70.0]);
    let cavity = box_triangles([10.0, -5.0, -5.0], [20.0, 5.0, 5.0]);
    for (name, second, good) in [
        ("apart", apart.clone(), true),
        ("apart-inverted", inverted(&apart), false),
        ("cavity", inverted(&cavity), true),
        ("cavity-outward", cavity.clone(), false),
    ] {
        let file = format!("{name}.obj");
        let tris = [outer.clone(), second].concat();
        std::fs::write(dir.join(&file), obj(&tris)).unwrap();
        let got = ion(&dir, &ion_toml(&mesh(&file)));
        if good {
            got.unwrap_or_else(|e| panic!("{name}: {e}"));
        } else {
            let e = got.expect_err(name).to_string();
            assert!(
                e.contains("target.meshes[0].file") && e.contains(&file) && e.contains("shell 1"),
                "{name}: {e}"
            );
        }
    }
}

#[test]
fn tuning_is_reported_per_voxel() {
    let dir = scratch("tuning");
    let text = ion_toml(
        "[target.voxels]\ndims = [3, 1, 1]\nspacing_nm = [10.0, 10.0, 10.0]\n\
         materials = [\"Si\", \"Cu\"]\ncells = [1, 1, 0]\n",
    )
    .replace("ion = \"B\"", "ion = \"Ar\"")
    .replace("tilt_deg = 7.0", "tilt_deg = 0.0")
    .replace(
        "e_d_ev = 15.0",
        "e_d_ev = 15.0\n[physics.energies.Cu]\ne_d_ev = 30.0",
    )
    .replace("[physics]\n", "[physics]\ntuning = \"es-sputter-ar-v1\"\n");
    let r = ion(&dir, &text).unwrap();
    let c = &r.tuning.as_ref().unwrap().components;
    let got: Vec<(usize, &str)> = c.iter().map(|c| (c.layer, c.element.as_str())).collect();
    assert_eq!(got, [(0, "Cu"), (1, "Cu"), (2, "Si")]);
    for (c, l) in c.iter().zip(&r.layers) {
        let z = l.material.components()[0].z();
        assert_eq!(
            l.material.surface_binding_energy_ev(z),
            Ok(c.e_s_effective_ev)
        );
    }
}

#[test]
fn a_voxel_region_names_its_palette_entry() {
    let dir = scratch("palette-key");
    // The first voxel takes the last palette entry; Al is unused.
    let text = electron_toml(
        "[target.voxels]\ndims = [2, 1, 1]\nspacing_nm = [10.0, 10.0, 10.0]\n\
         materials = [\"Si\", \"Al\", \"Cu\"]\n\
         [[target.voxels.boxes]]\nmaterial = 2\nlo = [0, 0, 0]\nhi = [1, 1, 1]\n",
    );
    match electron(&dir, &text) {
        Err(InputError::Invalid { field, message }) => {
            assert_eq!(field, "target.voxels.materials[2]");
            assert!(message.contains("\"Cu\""), "{message}");
        }
        other => panic!("{other:?}"),
    }
    let supplied = text + "[electron.materials.Cu]\noptical_elf = \"synthetic_plasmon_elf.toml\"\n";
    let r = electron(&dir, &supplied).unwrap();
    let names: Vec<&str> = r.materials.iter().map(|m| m.name.as_str()).collect();
    assert_eq!(names, ["Cu", "Si"]);
    assert_eq!(r.layer_material, [0, 1]);
}

#[test]
fn material_records_repeated_per_voxel_are_bounded() {
    let dir = scratch("bytes");
    let voxels = "[target.voxels]\ndims = [10000, 1, 1]\nspacing_nm = [1.0, 1.0, 1.0]\n\
                  materials = [\"Si\"]\n";
    // Ion: a long material name, copied into every voxel.
    let name = "m".repeat(4000);
    let text = ion_toml(&voxels.replace("\"Si\"", &format!("\"{name}\"")))
        + &format!(
            "[materials.{name}]\ndensity_g_cm3 = 2.329\n\
             elements = [{{ symbol = \"Si\", atom_fraction = 1.0 }}]\n"
        );
    let e = ion(&dir, &text).unwrap_err().to_string();
    assert!(e.contains("target.voxels") && e.contains("bytes"), "{e}");
    // Electron: long table provenance, copied into every voxel's row.
    let elf = dir.join("synthetic_plasmon_elf.toml");
    let long = std::fs::read_to_string(&elf).unwrap().replacen(
        "provenance = \"",
        &format!("provenance = \"{}", "p".repeat(20_000)),
        1,
    );
    std::fs::write(&elf, long).unwrap();
    let r = electron(&dir, &electron_toml(voxels)).unwrap();
    let tables = assemble::material_tables(&r).unwrap();
    let Err(e) = assemble::transport(&r, &tables) else {
        panic!("over budget")
    };
    assert!(
        matches!(e, assemble::ElectronAssemblyError::RegionMetadata { .. }),
        "{e}"
    );
}
