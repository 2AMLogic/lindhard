//! `[[target.meshes]]` in both WebAssembly sessions: mesh files come from the
//! registered bytes (there is no file system), and a missing one is an error
//! naming the key. `[target.voxels]` needs no files.

use lindhard_wasm::{ElectronSimulation, Simulation};

const OBJ: &str = "v 0 -500 -500\nv 30 -500 -500\nv 0 500 -500\nv 30 500 -500\n\
v 0 -500 500\nv 30 -500 500\nv 0 500 500\nv 30 500 500\n\
f 1 5 7 3\nf 2 4 8 6\nf 1 2 6 5\nf 3 7 8 4\nf 1 3 4 2\nf 5 6 8 7\n";

const MESH: &str =
    "[[target.meshes]]\nmaterial = \"Si\"\nfile = \"wasm-slab.obj\"\nunit_nm = 1.0\n";

const VOXELS: &str = "[target.voxels]\ndims = [3, 1, 1]\nspacing_nm = [10.0, 50.0, 50.0]\n\
boundary_y = \"periodic\"\nmaterials = [\"Si\"]\n";

fn ion(target: &str) -> String {
    format!(
        "[beam]\nion = \"B\"\nenergy_ev = 2000.0\n{target}\n[physics]\n\
         primary_cutoff_ev = 5.0\nrecoil_cutoff_ev = 5.0\n\
         [physics.energies.Si]\ne_d_ev = 15.0\n[run]\nions = 20\nseed = 1\n"
    )
}

#[test]
fn ion_session_runs_meshes_from_registered_bytes_and_voxels_without_files() {
    let e = Simulation::new(&ion(MESH), 0, 10).unwrap_err();
    assert!(
        e.contains("target.meshes[0].file") && e.contains("wasm-slab.obj"),
        "{e}"
    );
    ElectronSimulation::set_data_file("wasm-slab.obj", OBJ.as_bytes());
    for target in [MESH, VOXELS] {
        let mut sim = Simulation::new(&ion(target), 0, 10).unwrap();
        while !sim.done() {
            sim.step(7).unwrap();
        }
        let report: serde_json::Value = serde_json::from_str(&sim.report_json().unwrap()).unwrap();
        assert_eq!(report["histories"], 20);
    }
    ElectronSimulation::clear_data_files();
}

#[test]
fn electron_session_runs_meshes_and_voxels() {
    // The golden input without its stack target and its dose tally.
    let base = include_str!("electron.toml");
    let (head, rest) = base.split_once("[electron.tally.dose]").unwrap();
    let (_, rest) = rest.split_once("[electron.tally.psf]").unwrap();
    let (psf, _) = rest.split_once("[target]").unwrap();
    let text = |target: &str| {
        format!("{head}[electron.tally.psf]{psf}{target}\n[run]\nhistories = 20\nseed = 11\n")
    };
    ElectronSimulation::set_data_file("wasm-slab.obj", OBJ.as_bytes());
    ElectronSimulation::set_data_file(
        "synthetic_plasmon_elf.toml",
        include_bytes!("../../examples/electron/synthetic_plasmon_elf.toml"),
    );
    for target in [MESH, VOXELS] {
        let mut sim = ElectronSimulation::new(&text(target), 0, 10).unwrap();
        while !sim.done() {
            sim.step(7).unwrap();
        }
        let report: serde_json::Value = serde_json::from_str(&sim.report_json().unwrap()).unwrap();
        assert_eq!(report["histories"], 20);
    }
    ElectronSimulation::clear_data_files();
}
