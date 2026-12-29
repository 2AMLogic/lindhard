//! The sparse voxel tally (`lindhard::tally::voxel`): conservation against the
//! engine's 1D tallies on a laterally uniform target, bit-identical results at
//! any thread count, sparse storage, segment splitting, and the CSV and VTK
//! exporters (including the checked-in example files).

use std::path::PathBuf;

use lindhard::geometry::{Boundary, Stack, VoxelGrid};
use lindhard::ion::bca::{
    Bca, BcaConfig, BcaTally, ElectronicChannel, EnergyBudget, Particle, SummaryTally,
};
use lindhard::ion::stopping::lindhard_scharff::LindhardScharff;
use lindhard::tally::Binning;
use lindhard::tally::{
    ExportProvenance, IonTally, IonTallyConfig, SpeciesDefects, VoxelCell, VoxelRecord,
    VoxelReport, VoxelTally, VoxelTallyError, VoxelTallyGrid,
};

const NM: f64 = 1e-9;

mod common;
use common::boron_2kev as beam;
use common::si_with_surface_binding as si;
use common::with_threads;
use common::zbl_si_table as table;

/// `nx` voxels of 1 nm along depth in front of vacuum, `2 x 2` transverse
/// voxels of 20 nm with periodic sides: laterally uniform.
fn column(nx: usize) -> VoxelGrid {
    VoxelGrid::new(
        vec![si()],
        [nx, 2, 2],
        [NM, 20.0 * NM, 20.0 * NM],
        vec![0; nx * 4],
        [Boundary::Vacuum, Boundary::Periodic, Boundary::Periodic],
    )
    .unwrap()
}

/// A voxel tally and a 1D summary fed by the same events of one run.
#[derive(Clone)]
struct Both {
    voxel: VoxelTally,
    summary: SummaryTally,
}

impl BcaTally for Both {
    fn begin_history(&mut self, i: u64) {
        self.voxel.begin_history(i);
        self.summary.begin_history(i);
    }
    fn electronic(&mut self, p: &Particle, from: [f64; 3], c: ElectronicChannel, e: f64) {
        self.voxel.electronic(p, from, c, e);
        self.summary.electronic(p, from, c, e);
    }
    fn lattice(
        &mut self,
        at: [f64; 3],
        l: usize,
        k: lindhard::ion::bca::LatticeDeposit,
        e: f64,
        g: u32,
    ) {
        self.voxel.lattice(at, l, k, e, g);
        self.summary.lattice(at, l, k, e, g);
    }
    fn recoil(&mut self, r: &Particle) {
        self.voxel.recoil(r);
        self.summary.recoil(r);
    }
    fn stopped(&mut self, p: &Particle) {
        self.voxel.stopped(p);
        self.summary.stopped(p);
    }
    fn escaped(&mut self, p: &Particle, f: lindhard::ion::bca::Face) {
        self.voxel.escaped(p, f);
        self.summary.escaped(p, f);
    }
    fn end_history(&mut self, i: u64, b: &EnergyBudget) {
        self.voxel.end_history(i, b);
        self.summary.end_history(i, b);
    }
    fn merge(&mut self, o: Self) {
        self.voxel.merge(o.voxel);
        self.summary.merge(o.summary);
    }
}

fn run_both(grid: &VoxelGrid, count: u64, chunk: u64) -> Both {
    let ls = LindhardScharff::new();
    let mut cfg = BcaConfig::new(5.0, 2.0);
    cfg.seed = 33;
    cfg.chunk_size = chunk;
    let bca = Bca::new(beam(count), grid, cfg, &ls, table()).unwrap();
    let tally_grid = VoxelTallyGrid::from_voxel_grid(grid);
    bca.run(|| Both {
        voxel: VoxelTally::new(tally_grid),
        // Depth bins of one voxel; the last bin collects overflow.
        summary: SummaryTally::new(NM, grid.dims()[0]),
    })
    .unwrap()
}

fn rel_close(a: f64, b: f64, what: &str) {
    let scale = a.abs().max(b.abs()).max(1e-300);
    assert!((a - b).abs() <= 1e-9 * scale, "{what}: {a} vs {b}");
}

#[test]
fn totals_equal_the_one_dimensional_tallies() {
    let grid = column(40);
    let both = run_both(&grid, 3000, 64);
    let r = both.voxel.report();
    let s = &both.summary;
    let b = &s.budget;
    assert_eq!(r.histories, s.histories);
    assert!(s.primaries_stopped > 1000 && s.recoils > 1000);

    // Nothing leaves the grid on the periodic sides, and the beam enters at
    // x = 0: every event of a stopped particle is inside the grid, except
    // transmission through the back face, which deposits only inside.
    assert_eq!(r.outside.implanted, 0);
    let t = r.totals();
    assert_eq!(t.implanted, s.primaries_stopped);
    assert_eq!(t.displacements, s.recoils);
    rel_close(
        t.electronic_ev,
        b.electronic_nonlocal + b.electronic_local,
        "electronic",
    );
    rel_close(t.lattice_ev, b.lattice, "lattice");
    rel_close(t.rest_ev, b.rest, "rest");
    rel_close(
        r.grand_totals().deposited_ev(),
        b.electronic_nonlocal + b.electronic_local + b.lattice + b.rest,
        "deposited",
    );

    // The laterally integrated depth profile is the 1D depth histogram bin
    // for bin (voxel depth = histogram bin; the grid's last voxel and the
    // histogram's overflow bin both take everything deeper).
    let profile = r.profile(0);
    let implanted: Vec<u64> = profile.iter().map(|c| c.implanted).collect();
    assert_eq!(implanted, s.depth_hist);
    // The profile is genuinely non-trivial and the tally is sparse.
    assert!(implanted.iter().filter(|&&n| n > 0).count() > 5);
    assert!(r.voxels.len() <= grid.dims().iter().product::<usize>());
}

#[test]
fn matches_the_ion_tally_of_the_layer_engine() {
    // The same laterally uniform target as a stack of one semi-infinite
    // layer: the voxel tally totals agree with `IonTally`, within the
    // statistics of independent runs (the engines draw equivalent but not
    // identical histories).
    let ls = LindhardScharff::new();
    let mut cfg = BcaConfig::new(5.0, 2.0);
    cfg.seed = 44;
    let n = 6000;
    let stack = Stack::new(vec![], Some(si())).unwrap();
    let ion_cfg = IonTallyConfig {
        depth: Binning::new(0.0, 200.0 * NM, 40).unwrap(),
        lateral: Binning::new(-100.0 * NM, 100.0 * NM, 20).unwrap(),
        radial: Binning::new(0.0, 100.0 * NM, 20).unwrap(),
        escape_energy: Binning::new(0.0, 2.0e3, 20).unwrap(),
        escape_polar: Binning::new(0.0, 1.6, 8).unwrap(),
    };
    let bca = Bca::new(beam(n), &stack, cfg, &ls, table()).unwrap();
    let proto = IonTally::new(&stack, &bca.species_z(), ion_cfg).unwrap();
    let ion = bca.run(|| proto.clone()).unwrap().report(false);

    // Deep voxels (2 um) so nothing is transmitted.
    let grid = column(2000);
    let both = run_both(&grid, n, 64);
    let t = both.voxel.report().totals();
    let stopped = ion.range.stopped as f64;
    assert!((t.implanted as f64 - stopped).abs() < 0.02 * stopped);
    let disp = ion.damage.cascade.displacements as f64;
    assert!((t.displacements as f64 - disp).abs() < 0.05 * disp);
}

#[test]
fn results_are_bit_identical_across_thread_counts() {
    let grid = column(12);
    let run = |threads: usize| with_threads(threads, || run_both(&grid, 400, 16).voxel.report());
    let r1 = run(1);
    assert!(r1.voxels.len() > 10 && r1.totals().displacements > 0);
    for n in [2, 8] {
        let rn = run(n);
        assert_eq!(r1.voxels.len(), rn.voxels.len());
        for (a, b) in r1.voxels.iter().zip(&rn.voxels) {
            assert_eq!(a.index, b.index);
            assert_eq!(a.cell.implanted, b.cell.implanted);
            assert_eq!(a.cell.displacements, b.cell.displacements);
            for (x, y) in [
                (a.cell.electronic_ev, b.cell.electronic_ev),
                (a.cell.lattice_ev, b.cell.lattice_ev),
                (a.cell.rest_ev, b.cell.rest_ev),
            ] {
                assert_eq!(x.to_bits(), y.to_bits(), "differs on {n} threads");
            }
        }
        assert_eq!(r1.to_csv(), rn.to_csv());
    }
}

fn particle(pos: [f64; 3], energy_ev: f64, generation: u32) -> Particle {
    Particle {
        species: 0,
        z: 14,
        mass_amu: 28.0,
        energy_ev,
        pos,
        dir: [1.0, 0.0, 0.0],
        layer: 0,
        origin_layer: 0,
        generation,
    }
}

#[test]
fn empty_voxels_cost_no_memory() {
    // 10^12 voxels: a dense array would need terabytes.
    let grid = VoxelTallyGrid::new([0.0; 3], [NM; 3], [10_000; 3]).unwrap();
    assert_eq!(grid.n_voxels(), 1_000_000_000_000);
    let mut t = VoxelTally::new(grid);
    t.stopped(&particle([5.5 * NM, 1.5 * NM, 9_999.5 * NM], 3.0, 0));
    t.stopped(&particle([5.5 * NM, 1.5 * NM, 9_999.5 * NM], 3.0, 0));
    assert_eq!(t.occupied(), 1);
    let r = t.report();
    assert_eq!(r.voxels.len(), 1);
    assert_eq!(r.voxels[0].index, [5, 1, 9_999]);
    assert_eq!(r.voxels[0].cell.implanted, 2);
    assert_eq!(
        grid.unflatten(grid.flat_index([5, 1, 9_999])),
        [5, 1, 9_999]
    );
}

#[test]
fn flight_segments_split_between_voxels_and_conserve_energy() {
    let grid = VoxelTallyGrid::new([0.0; 3], [NM; 3], [4, 4, 1]).unwrap();
    let mut t = VoxelTally::new(grid);
    // Along x through voxels 0..3 at 0.5 nm: 0.25, 1, 1, 0.5 nm.
    let p = particle([2.5 * NM, 0.5 * NM, 0.5 * NM], 100.0, 0);
    t.electronic(
        &p,
        [0.25 * NM, 0.5 * NM, 0.5 * NM],
        ElectronicChannel::NonLocal,
        9.0,
    );
    let r = t.report();
    let by_x: Vec<(usize, f64)> = r
        .voxels
        .iter()
        .map(|v| (v.index[0], v.cell.electronic_ev))
        .collect();
    assert_eq!(by_x.len(), 3);
    // 2.25 nm total: 0.75/2.25, 1/2.25 and 0.5/2.25 of 9 eV.
    for (i, want) in [(0, 3.0), (1, 4.0), (2, 2.0)] {
        let got = by_x.iter().find(|(x, _)| *x == i).unwrap().1;
        assert!((got - want).abs() < 1e-12, "voxel {i}: {got} vs {want}");
    }

    // A diagonal segment through a corner, and one that leaves the grid: the
    // part beyond the grid goes to `outside`, and the sum is conserved.
    let mut t = VoxelTally::new(grid);
    let p = particle([5.0 * NM, 5.0 * NM, 0.5 * NM], 100.0, 0);
    t.electronic(&p, [-NM, -NM, 0.5 * NM], ElectronicChannel::NonLocal, 12.0);
    let r = t.report();
    rel_close(r.grand_totals().electronic_ev, 12.0, "conserved");
    // 6 nm diagonal, of which the middle 4 nm (x = 0..4) is inside.
    rel_close(r.totals().electronic_ev, 8.0, "inside");
    rel_close(r.outside.electronic_ev, 4.0, "outside");
    assert_eq!(r.voxels.len(), 4);
    assert!(r.voxels.iter().all(|v| v.index[0] == v.index[1]));
}

#[test]
fn point_events_go_to_the_voxel_that_owns_them() {
    let grid = VoxelTallyGrid::new([0.0; 3], [NM; 3], [2, 2, 2]).unwrap();
    // Half-open voxels: an interior face belongs to the higher index; the
    // far end of the grid, a negative coordinate and NaN are outside.
    assert_eq!(grid.locate([NM, 0.0, 0.0]), Some([1, 0, 0]));
    assert_eq!(grid.locate([2.0 * NM, 0.0, 0.0]), None);
    assert_eq!(grid.locate([-1e-30, 0.0, 0.0]), None);
    assert_eq!(grid.locate([f64::NAN, 0.0, 0.0]), None);
    let mut t = VoxelTally::new(grid);
    t.recoil(&particle([1.5 * NM, 0.5 * NM, 0.5 * NM], 20.0, 1));
    t.recoil(&particle([3.0 * NM, 0.5 * NM, 0.5 * NM], 20.0, 1));
    let r = t.report();
    assert_eq!(r.totals().displacements, 1);
    assert_eq!(r.outside.displacements, 1);
}

#[test]
fn invalid_grids_are_rejected() {
    assert_eq!(
        VoxelTallyGrid::new([0.0; 3], [NM; 3], [1, 0, 1]),
        Err(VoxelTallyError::ZeroDimension { axis: 1 })
    );
    assert!(matches!(
        VoxelTallyGrid::new([0.0; 3], [NM, -NM, NM], [1; 3]),
        Err(VoxelTallyError::InvalidSpacing { axis: 1, .. })
    ));
    assert!(matches!(
        VoxelTallyGrid::new([0.0, f64::NAN, 0.0], [NM; 3], [1; 3]),
        Err(VoxelTallyError::InvalidOrigin { axis: 1, .. })
    ));
    assert!(matches!(
        VoxelTallyGrid::new([0.0; 3], [NM; 3], [usize::MAX; 3]),
        Err(VoxelTallyError::TooManyVoxels { .. })
    ));
}

#[test]
#[should_panic(expected = "different grids")]
fn merging_tallies_of_different_grids_panics() {
    let a = VoxelTallyGrid::new([0.0; 3], [NM; 3], [2; 3]).unwrap();
    let b = VoxelTallyGrid::new([0.0; 3], [2.0 * NM; 3], [2; 3]).unwrap();
    VoxelTally::new(a).merge(VoxelTally::new(b));
}

/// A fixed, engine-independent report: the checked-in example files are its
/// exports, so they do not change with the physics.
fn fixture() -> VoxelReport {
    let grid = VoxelTallyGrid::new([0.0; 3], [5.0 * NM; 3], [4, 2, 2]).unwrap();
    let rec = |index: [usize; 3], implanted, displacements, e, l, r| VoxelRecord {
        index,
        cell: VoxelCell {
            implanted,
            displacements,
            electronic_ev: e,
            lattice_ev: l,
            rest_ev: r,
        },
        defects: Vec::new(),
        mass_kg: None,
    };
    VoxelReport {
        grid,
        histories: 100,
        voxels: vec![
            rec([0, 0, 0], 0, 12, 1800.5, 96.25, 0.0),
            rec([1, 0, 0], 3, 41, 5210.125, 310.5, 4.75),
            rec([2, 0, 0], 9, 17, 2410.0, 120.0, 21.5),
            rec([1, 1, 0], 1, 5, 640.25, 33.0, 2.5),
            rec([2, 1, 1], 0, 2, 0.1, 0.2, 0.0),
        ],
        outside: VoxelCell {
            implanted: 0,
            displacements: 1,
            electronic_ev: 3.5,
            lattice_ev: 0.0,
            rest_ev: 0.0,
        },
        species_z: Vec::new(),
        outside_defects: Vec::new(),
    }
}

fn example(name: &str) -> String {
    let path: PathBuf = [
        env!("CARGO_MANIFEST_DIR"),
        "..",
        "examples",
        "voxel-tally",
        name,
    ]
    .iter()
    .collect();
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

#[test]
fn the_checked_in_examples_are_the_exports_and_read_back() {
    let r = fixture();
    // The files are the exports of the fixture (to regenerate them, write
    // `fixture().to_csv()` and `.to_vtk()` over the files).
    assert_eq!(example("example.csv"), r.to_csv());
    assert_eq!(example("example.vtk"), r.to_vtk());

    // Read back the checked-in files themselves.
    assert_eq!(VoxelReport::read_csv(&example("example.csv")).unwrap(), r);
    let from_vtk = VoxelReport::read_vtk(&example("example.vtk")).unwrap();
    assert_eq!(from_vtk.voxels, r.voxels);
    assert_eq!(from_vtk.grid, r.grid);
    assert_eq!(from_vtk.histories, r.histories);
}

#[test]
fn engine_reports_round_trip_through_csv_and_vtk() {
    let report = run_both(&column(12), 300, 16).voxel.report();
    assert!(report.voxels.len() > 10);
    // Floats survive bit for bit.
    assert_eq!(VoxelReport::read_csv(&report.to_csv()).unwrap(), report);
    let vtk = VoxelReport::read_vtk(&report.to_vtk()).unwrap();
    assert_eq!(vtk.voxels, report.voxels);
    assert_eq!(vtk.grid, report.grid);
    assert_eq!(vtk.histories, report.histories);
}

#[test]
fn vtk_file_has_the_legacy_ascii_layout() {
    let vtk = fixture().to_vtk();
    let lines: Vec<&str> = vtk.lines().collect();
    assert_eq!(lines[0], "# vtk DataFile Version 3.0");
    assert!(lines[1].len() <= 255);
    assert_eq!(&lines[2..4], ["ASCII", "DATASET UNSTRUCTURED_GRID"]);
    assert_eq!(lines[4], "POINTS 40 double");
    assert!(vtk.contains("CELLS 5 45\n8 0 1 2 3 4 5 6 7\n"));
    assert!(vtk.contains("CELL_TYPES 5\n11\n"));
    assert!(vtk
        .contains("CELL_DATA 5\nSCALARS implanted unsigned_long 1\nLOOKUP_TABLE default\n0\n3\n"));
    // First cell: the voxel [0, 0, 0], corners in VTK_VOXEL order.
    assert_eq!(lines[5], "0e0 0e0 0e0");
    assert_eq!(lines[6], "5e-9 0e0 0e0");
    assert_eq!(lines[7], "0e0 5e-9 0e0");
    assert_eq!(lines[9], "0e0 0e0 5e-9");
}

#[test]
fn malformed_files_are_rejected_with_a_line() {
    let csv = fixture().to_csv();
    assert!(VoxelReport::read_csv("").is_err());
    // Out-of-order rows.
    let swapped = csv.replacen("1,0,0,", "9,0,0,", 1);
    assert!(matches!(
        VoxelReport::read_csv(&swapped),
        Err(VoxelTallyError::Parse { .. })
    ));
    let truncated: String = csv.lines().take(9).collect::<Vec<_>>().join("\n") + "\n1,2";
    assert!(matches!(
        VoxelReport::read_csv(&truncated),
        Err(VoxelTallyError::Parse { line: 10, .. })
    ));
    let vtk = fixture().to_vtk();
    assert!(VoxelReport::read_vtk("not vtk").is_err());
    assert!(VoxelReport::read_vtk(&vtk[..vtk.len() / 2]).is_err());
}

// ---- per-element defects (vacancies, interstitials, replacements) ----

/// An ion tally and a species-aware voxel tally fed by the same events.
#[derive(Clone)]
struct IonAndVoxel {
    ion: IonTally,
    voxel: VoxelTally,
}

impl BcaTally for IonAndVoxel {
    fn begin_history(&mut self, i: u64) {
        self.ion.begin_history(i);
        self.voxel.begin_history(i);
    }
    fn lattice(
        &mut self,
        at: [f64; 3],
        l: usize,
        k: lindhard::ion::bca::LatticeDeposit,
        e: f64,
        g: u32,
    ) {
        self.ion.lattice(at, l, k, e, g);
        self.voxel.lattice(at, l, k, e, g);
    }
    fn recoil(&mut self, r: &Particle) {
        self.ion.recoil(r);
        self.voxel.recoil(r);
    }
    fn stopped(&mut self, p: &Particle) {
        self.ion.stopped(p);
        self.voxel.stopped(p);
    }
    fn escaped(&mut self, p: &Particle, f: lindhard::ion::bca::Face) {
        self.ion.escaped(p, f);
        self.voxel.escaped(p, f);
    }
    fn end_history(&mut self, i: u64, b: &EnergyBudget) {
        self.ion.end_history(i, b);
        self.voxel.end_history(i, b);
    }
    fn merge(&mut self, o: Self) {
        self.ion.merge(o.ion);
        self.voxel.merge(o.voxel);
    }
}

/// A SiO2 film on Si (several species), tallied on a grid that covers only
/// part of the target so that some events fall outside it.
fn run_defects(
    follow_recoils: bool,
    count: u64,
    chunk: u64,
) -> (VoxelReport, lindhard::tally::IonReport) {
    let ls = LindhardScharff::new();
    let mut cfg = BcaConfig::new(5.0, 2.0);
    cfg.seed = 55;
    cfg.chunk_size = chunk;
    cfg.follow_recoils = follow_recoils;
    let stack = Stack::new(vec![(common::sio2(), 30.0 * NM)], Some(si())).unwrap();
    let ion_cfg = IonTallyConfig {
        depth: Binning::new(0.0, 200.0 * NM, 40).unwrap(),
        lateral: Binning::new(-100.0 * NM, 100.0 * NM, 20).unwrap(),
        radial: Binning::new(0.0, 100.0 * NM, 20).unwrap(),
        escape_energy: Binning::new(0.0, 2.0e3, 20).unwrap(),
        escape_polar: Binning::new(0.0, 1.6, 8).unwrap(),
    };
    let bca = Bca::new(beam(count), &stack, cfg, &ls, table()).unwrap();
    let z = bca.species_z();
    let ion = IonTally::new(&stack, &z, ion_cfg).unwrap();
    let grid = VoxelTallyGrid::new([0.0, -4.0 * NM, -4.0 * NM], [2.0 * NM; 3], [15, 4, 4]).unwrap();
    let voxel = VoxelTally::new(grid).with_species(&z);
    let t = bca
        .run(|| IonAndVoxel {
            ion: ion.clone(),
            voxel: voxel.clone(),
        })
        .unwrap();
    (t.voxel.report(), t.ion.report(false))
}

fn assert_matches_cascade(r: &VoxelReport, ion: &lindhard::tally::IonReport) {
    let c = ion.damage.cascade;
    let mut sum = SpeciesDefects::default();
    for d in r.grand_defect_totals() {
        sum.add(&d);
    }
    assert_eq!(sum.vacancies, c.vacancies);
    assert_eq!(sum.interstitials, c.interstitials);
    assert_eq!(sum.replacements, c.replacements);
    // The aggregate column keeps its meaning.
    assert_eq!(r.grand_totals().displacements, c.displacements);
    assert_eq!(sum.vacancies + sum.replacements, c.displacements);
}

#[test]
fn per_element_defects_sum_to_the_cascade_totals() {
    let (r, ion) = run_defects(true, 1500, 64);
    assert_eq!(r.species_z, vec![5, 14, 8]);
    assert!(ion.damage.cascade.replacements > 0 && ion.damage.cascade.interstitials > 0);
    assert_matches_cascade(&r, &ion);
    // Several species carry defects, and some events fall outside the grid.
    let per = r.grand_defect_totals();
    assert!(per[1].vacancies > 0 && per[2].vacancies > 0);
    assert!(r.outside_defects.iter().any(|d| d.vacancies > 0));
    assert!(r.defect_totals().iter().any(|d| d.vacancies > 0));
    // Per voxel: vacancies + replacements = displacements.
    for v in &r.voxels {
        let n: u64 = v.defects.iter().map(|d| d.vacancies + d.replacements).sum();
        assert_eq!(n, v.cell.displacements);
    }
}

#[test]
fn without_following_recoils_there_are_no_replacements() {
    let (r, ion) = run_defects(false, 800, 64);
    assert_eq!(ion.damage.cascade.replacements, 0);
    assert!(r.grand_defect_totals().iter().all(|d| d.replacements == 0));
    assert_matches_cascade(&r, &ion);
}

#[test]
fn per_element_defects_are_identical_across_thread_counts() {
    let run = |threads: usize| with_threads(threads, || run_defects(true, 300, 16).0);
    let r1 = run(1);
    assert!(r1.grand_defect_totals().iter().any(|d| d.vacancies > 0));
    for n in [2, 8] {
        assert_eq!(r1, run(n));
    }
}

#[test]
fn v2_files_round_trip_and_v1_files_still_read() {
    let (r, _) = run_defects(true, 300, 64);
    let csv = r.to_csv();
    assert!(csv.starts_with("# lindhard voxel tally v2\n"));
    assert!(csv.contains("# species = 0:B,1:Si,2:O"));
    assert!(csv.contains("vacancies_1_Si,interstitials_1_Si,replacements_1_Si"));
    assert_eq!(VoxelReport::read_csv(&csv).unwrap(), r);

    // VTK drops the outside sums only.
    let back = VoxelReport::read_vtk(&r.to_vtk()).unwrap();
    assert_eq!(back.species_z, r.species_z);
    assert_eq!(back.voxels, r.voxels);

    // A tally without species still writes the v1 files byte for byte.
    let v1 = fixture();
    assert!(v1.to_csv().starts_with("# lindhard voxel tally v1\n"));
    assert_eq!(VoxelReport::read_csv(&v1.to_csv()).unwrap(), v1);
    assert!(v1
        .to_vtk()
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("lindhard voxel tally v1 "));
}

fn provenance(engine: &str) -> ExportProvenance {
    ExportProvenance::new(engine, 0xD0C, &"ab".repeat(32))
}

#[test]
fn damage_export_round_trips_with_provenance_for_species_and_plain_reports() {
    // Per-species ion map, a species-free map (the electron layout) and an
    // empty one: each reads back unchanged, bit for bit, with its provenance.
    let (species, _) = run_defects(true, 300, 64);
    let plain = fixture();
    let mut empty = fixture();
    empty.voxels.clear();
    empty.outside = VoxelCell::default();
    for (engine, r) in [("ion", species), ("electron", plain), ("ion", empty)] {
        let p = provenance(engine);
        let text = r.to_export_csv(&p);
        assert!(text.starts_with("# damage export v2\n"));
        assert!(!text.contains("units"), "v2 has no units key");
        assert!(text.contains(",deposited_ev,mass_kg"));
        for key in [
            "# format_version = 2",
            "# producer = lindhard",
            "# engine = ",
            "# lindhard_version = ",
            "# seed = 3340",
            "# input_sha256 = ",
        ] {
            assert!(text.contains(key), "{key}");
        }
        let (back, p2) = VoxelReport::read_export_csv(&text).unwrap();
        assert_eq!(back, r);
        assert_eq!(p2, p);
        // Deterministic.
        assert_eq!(text, r.to_export_csv(&p));
    }
}

#[test]
fn damage_export_reader_refuses_files_without_provenance() {
    let r = fixture();
    // A plain voxel CSV is not an export file.
    assert!(VoxelReport::read_export_csv(&r.to_csv()).is_err());
    let text = r.to_export_csv(&provenance("ion"));
    let no_seed = text.replace("# seed = 3340\n", "");
    assert!(VoxelReport::read_export_csv(&no_seed).is_err());
    let v9 = text.replace("format_version = 2", "format_version = 9");
    let err = VoxelReport::read_export_csv(&v9).unwrap_err().to_string();
    assert!(err.contains("unsupported damage-export version 9"), "{err}");
    let no_producer = text.replace("# producer = lindhard\n", "");
    assert!(VoxelReport::read_export_csv(&no_producer).is_err());
}

#[test]
fn damage_export_reader_refuses_v1_files_and_unknown_versions() {
    // An authentic v1 file: v1 banner and header (with `units`), v1 columns.
    let v1 = "# lindhard damage export v1\n# format_version = 1\n# engine = electron\n\
        # lindhard_version = 0.0.1\n# seed = 3\n# input_sha256 = ab\n\
        # units = length=m; energy=eV; counts=1\n# origin_m = 0e0,0e0,0e0\n\
        # spacing_m = 1e-9,1e-9,1e-9\n# dims = 1,1,1\n# histories = 1\n\
        # outside = 0,0,0e0,0e0,0e0\n\
        i,j,k,x_m,y_m,z_m,implanted,displacements,electronic_ev,lattice_ev,rest_ev,deposited_ev\n\
        0,0,0,5e-10,5e-10,5e-10,0,0,1e0,0e0,0e0,1e0\n";
    let err = VoxelReport::read_export_csv(v1).unwrap_err().to_string();
    assert!(err.contains("unsupported damage-export version 1"), "{err}");
    // A future banner is refused as unsupported, not misparsed.
    let v3 = v1.replace("# lindhard damage export v1", "# damage export v3");
    let err = VoxelReport::read_export_csv(&v3).unwrap_err().to_string();
    assert!(err.contains("unsupported damage-export version 3"), "{err}");
    // A v2 banner over a v1 version key is refused before the rows are read.
    let mixed = v1.replace("# lindhard damage export v1", "# damage export v2");
    let err = VoxelReport::read_export_csv(&mixed)
        .unwrap_err()
        .to_string();
    assert!(err.contains("unsupported damage-export version 1"), "{err}");
}

#[test]
fn damage_export_distinguishes_zero_mass_from_unavailable() {
    let mut r = fixture();
    assert!(r.voxels.len() >= 2);
    r.voxels[0].mass_kg = Some(0.0);
    r.voxels[1].mass_kg = Some(1.25e-21);
    for v in r.voxels.iter_mut().skip(2) {
        v.mass_kg = None;
    }
    let text = r.to_export_csv(&provenance("electron"));
    let (back, _) = VoxelReport::read_export_csv(&text).unwrap();
    assert_eq!(back.voxels[0].mass_kg, Some(0.0));
    assert_eq!(back.voxels[1].mass_kg, Some(1.25e-21));
    assert!(back.voxels.iter().skip(2).all(|v| v.mass_kg.is_none()));
    assert_eq!(back, r);
    // The standalone CSV has no mass column.
    assert!(!r.to_csv().contains("mass_kg"));
}

// ---- per-voxel mass (#903) ----

mod mass {
    use super::*;
    use lindhard::geometry::{Csg, CsgGeometry};
    use lindhard::material::Material;

    fn carbon() -> Material {
        Material::from_atom_fractions(&[(6, 1.0)], None).unwrap()
    }

    /// A report whose occupied voxels are the given indices.
    fn report_at(grid: VoxelTallyGrid, indices: &[[usize; 3]]) -> VoxelReport {
        let mut r = fixture();
        r.grid = grid;
        r.voxels = indices
            .iter()
            .map(|&index| VoxelRecord {
                index,
                cell: VoxelCell::default(),
                defects: Vec::new(),
                mass_kg: None,
            })
            .collect();
        r
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * b.abs().max(f64::MIN_POSITIVE)
    }

    #[test]
    fn single_material_slab_is_density_times_volume() {
        let stack = Stack::semi_infinite(si());
        let grid = VoxelTallyGrid::new([0.0; 3], [NM; 3], [4, 2, 2]).unwrap();
        let mut r = report_at(grid, &[[1, 0, 0], [3, 1, 1]]);
        r.attach_masses(&stack).unwrap();
        let expect = si().mass_density() * NM * NM * NM;
        for v in &r.voxels {
            assert!(close(v.mass_kg.unwrap(), expect));
        }
    }

    #[test]
    fn straddling_voxel_is_volume_weighted() {
        let c = carbon();
        let stack = Stack::new(vec![(si(), 1.5 * NM)], Some(c.clone())).unwrap();
        let grid = VoxelTallyGrid::new([0.0; 3], [NM; 3], [4, 1, 1]).unwrap();
        let r = report_at(grid, &[[1, 0, 0]]);
        let m = r.voxel_masses_kg(&stack).unwrap()[0];
        let expect = (0.5 * si().mass_density() + 0.5 * c.mass_density()) * NM * NM * NM;
        assert!(close(m, expect), "{m} vs {expect}");
        // Same on a VoxelGrid whose own voxels are offset from the tally's.
        let g = VoxelGrid::new(
            vec![si(), c.clone()],
            [3, 1, 1],
            [2.0 * NM, NM, NM],
            vec![0, 1, 1],
            [Boundary::Vacuum, Boundary::Vacuum, Boundary::Vacuum],
        )
        .unwrap();
        // Tally voxel x in [1, 2] nm lies wholly in grid voxel 0 (silicon).
        let m0 = r.voxel_masses_kg(&g).unwrap()[0];
        assert!(close(m0, si().mass_density() * NM * NM * NM));
        // Tally voxel x in [1.5, 2.5] nm straddles silicon and carbon.
        let grid = VoxelTallyGrid::new([0.5 * NM, 0.0, 0.0], [NM; 3], [4, 1, 1]).unwrap();
        let r = report_at(grid, &[[1, 0, 0]]);
        let m1 = r.voxel_masses_kg(&g).unwrap()[0];
        assert!(close(
            m1,
            (0.5 * si().mass_density() + 0.5 * c.mass_density()) * NM * NM * NM
        ));
    }

    #[test]
    fn voxel_outside_or_partly_outside_the_target() {
        let stack = Stack::new(vec![(si(), 1.5 * NM)], None).unwrap();
        let grid = VoxelTallyGrid::new([-0.5 * NM, 0.0, 0.0], [NM; 3], [5, 1, 1]).unwrap();
        // x in [-0.5, 0.5] (half inside), [1.5, 2.5] (outside), [3.5, 4.5].
        let r = report_at(grid, &[[0, 0, 0], [2, 0, 0], [4, 0, 0]]);
        let m = r.voxel_masses_kg(&stack).unwrap();
        let full = si().mass_density() * NM * NM * NM;
        assert!(close(m[0], 0.5 * full));
        assert_eq!(m[1], 0.0);
        assert_eq!(m[2], 0.0);
    }

    #[test]
    fn csg_target_is_a_named_error_and_changes_nothing() {
        let csg = CsgGeometry::new(vec![si()], vec![(Csg::cuboid([0.0; 3], [NM; 3]), 0)]).unwrap();
        let grid = VoxelTallyGrid::new([0.0; 3], [NM; 3], [1, 1, 1]).unwrap();
        let mut r = report_at(grid, &[[0, 0, 0]]);
        assert_eq!(
            r.attach_masses(&csg).unwrap_err(),
            VoxelTallyError::MassUnsupported
        );
        assert_eq!(r.voxels[0].mass_kg, None);
    }

    #[test]
    fn masses_do_not_depend_on_thread_count() {
        let stack = Stack::new(vec![(si(), 2.3 * NM)], Some(carbon())).unwrap();
        let grid = VoxelTallyGrid::new([0.0; 3], [0.7 * NM; 3], [8, 2, 2]).unwrap();
        let idx: Vec<[usize; 3]> = (0..8).map(|i| [i, 1, 0]).collect();
        let r = report_at(grid, &idx);
        let a = with_threads(1, || r.voxel_masses_kg(&stack).unwrap());
        let b = with_threads(4, || r.voxel_masses_kg(&stack).unwrap());
        assert_eq!(a, b);
    }
}
