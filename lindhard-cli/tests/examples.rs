//! End-to-end tests of the `lindhard` binary: every example runs at small N
//! and writes parseable output; output is byte-identical across thread counts
//! (apart from the timing block); invalid input fails naming the field.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const BIN: &str = env!("CARGO_BIN_EXE_lindhard");

mod common;
use common::{assert_budget_closes, scratch};

#[path = "examples/table_cache.rs"]
mod table_cache;

fn examples_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples")
}

fn examples() -> Vec<PathBuf> {
    let mut v: Vec<_> = std::fs::read_dir(examples_dir())
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "toml"))
        .collect();
    v.sort();
    assert!(v.len() >= 3, "expected the example inputs, found {v:?}");
    v
}

fn lindhard(args: &[&str]) -> Output {
    Command::new(BIN).args(args).output().unwrap()
}

fn ok(o: &Output) {
    assert!(
        o.status.success(),
        "exit {:?}\nstdout:\n{}\nstderr:\n{}",
        o.status,
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
}

fn run(input: &Path, out: &Path, extra: &[&str]) {
    let mut args = vec![
        "run",
        input.to_str().unwrap(),
        "--out",
        out.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    ok(&lindhard(&args));
}

fn json(path: &Path) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

#[test]
fn version_includes_git_describe() {
    let o = lindhard(&["--version"]);
    ok(&o);
    let s = String::from_utf8(o.stdout).unwrap();
    assert!(
        s.starts_with(&format!("lindhard {} (", lindhard::VERSION)),
        "{s}"
    );
}

#[test]
fn every_example_checks_and_runs_at_small_n() {
    const N: u64 = 200;
    for ex in examples() {
        ok(&lindhard(&["check", ex.to_str().unwrap()]));
        let stem = ex.file_stem().unwrap().to_str().unwrap();
        let out = scratch(&format!("example-{stem}"));
        run(&ex, &out, &["--ions", &N.to_string()]);

        let s = json(&out.join("summary.json"));
        assert_eq!(s["format"]["name"], "lindhard-summary");
        assert_eq!(s["software"]["version"], lindhard::VERSION);
        assert_eq!(s["input"]["run"]["ions"], N, "{stem}: override echoed");
        assert!(s["input"]["run"].get("threads").is_none());
        // The echoed input is a complete input: it deserializes and resolves.
        let echo: lindhard::input::Input = serde_json::from_value(s["input"].clone()).unwrap();
        assert_eq!(echo.run.ions, N);
        echo.resolve().unwrap();
        assert!(!s["physics"]["models"].as_array().unwrap().is_empty());
        let r = &s["results"];
        assert_eq!(r["histories"], N);
        let p = &r["primaries"];
        let total = p["stopped"].as_u64().unwrap()
            + p["backscattered"].as_u64().unwrap()
            + p["transmitted"].as_u64().unwrap();
        assert_eq!(total, N, "{stem}");
        assert!(
            r["energy_budget_ev_per_ion"]["max_relative_residual"]
                .as_f64()
                .unwrap()
                < 1e-9
        );

        let depth = std::fs::read_to_string(out.join("depth_profile.csv")).unwrap();
        let bins = s["input"]["tally"]["depth_bins"].as_u64().unwrap() as usize;
        assert_eq!(depth.lines().count(), bins + 1, "{stem}: header + bins");
        let hist: u64 = depth
            .lines()
            .skip(1)
            .map(|l| l.split(',').nth(2).unwrap().parse::<u64>().unwrap())
            .sum();
        assert_eq!(hist, p["stopped"].as_u64().unwrap());

        check_tally_outputs(&out, &s, stem);

        let ions = std::fs::read_to_string(out.join("ions.csv")).unwrap();
        let rows: Vec<_> = ions.lines().skip(1).collect();
        assert_eq!(rows.len() as u64, N, "{stem}: one row per primary");
        for (i, row) in rows.iter().enumerate() {
            let f: Vec<_> = row.split(',').collect();
            assert_eq!(f.len(), 10);
            assert_eq!(f[0].parse::<u64>().unwrap(), i as u64, "sorted by index");
            for x in &f[2..9] {
                x.parse::<f64>().unwrap();
            }
        }
    }
}

/// The range, damage, sputtering and escape sections and their CSVs agree
/// with the older summary counters and with each other.
fn check_tally_outputs(out: &Path, s: &serde_json::Value, stem: &str) {
    let r = &s["results"];
    let p = &r["primaries"];
    let n = r["histories"].as_u64().unwrap();
    for f in [
        "lateral_profile",
        "damage_profile",
        "energy_profile",
        "energy_split_profile",
        "damage_by_element",
        "escape_spectra",
    ] {
        let name = s["files"][f].as_str().unwrap();
        assert!(out.join(name).exists(), "{stem}: {name}");
    }

    // Range: the legacy depth keys are the same quantity.
    let range = &r["range"];
    assert_eq!(range["stopped"], p["stopped"], "{stem}");
    if !range["depth"].is_null() {
        assert_eq!(range["depth"]["mean_nm"], p["stopped_depth_mean_nm"]);
        assert_eq!(range["depth"]["std_dev_nm"], p["stopped_depth_std_nm"]);
    }
    let by_layer: u64 = range["layers"]
        .as_array()
        .unwrap()
        .iter()
        .map(|l| l["stopped"].as_u64().unwrap())
        .sum();
    assert_eq!(by_layer, p["stopped"].as_u64().unwrap(), "{stem}");
    // The fit is reported (as a result or an error) only when requested.
    let want_fit = s["input"]["tally"]["dual_pearson"] == true;
    assert_eq!(
        range.get("dual_pearson").is_some() || range.get("dual_pearson_error").is_some(),
        want_fit,
        "{stem}"
    );

    // Sputtering and escapes against the summary counters.
    let sputtered = r["recoils"]["sputtered"].as_u64().unwrap();
    let by_element: u64 = r["sputtering"]["by_element"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["count"].as_u64().unwrap())
        .sum();
    assert_eq!(by_element, sputtered, "{stem}");
    let y = r["sputtering"]["yield_per_ion"].as_f64().unwrap();
    assert!((y - sputtered as f64 / n as f64).abs() < 1e-12, "{stem}");
    let e = &r["escapes"];
    let beam = &e["species"][0];
    assert_eq!(beam["beam"], true);
    assert_eq!(beam["front"]["count"], p["backscattered"], "{stem}");
    assert_eq!(beam["back"]["count"], p["transmitted"], "{stem}");

    // Damage: the cascade identity and per-layer sums.
    let d = &r["damage"];
    let c = &d["cascade"];
    assert_eq!(
        c["vacancies"].as_u64().unwrap(),
        c["displacements"].as_u64().unwrap() - c["replacements"].as_u64().unwrap()
    );
    assert_eq!(c["displacements"], r["recoils"]["displaced"], "{stem}");
    let layer_disp: u64 = d["layers"]
        .as_array()
        .unwrap()
        .iter()
        .map(|l| l["cascade"]["displacements"].as_u64().unwrap())
        .sum();
    assert_eq!(layer_disp, c["displacements"].as_u64().unwrap());

    // CSV totals match.
    let csv = |f: &str| std::fs::read_to_string(out.join(s["files"][f].as_str().unwrap())).unwrap();
    let col_sum = |text: &str, col: usize| -> u64 {
        text.lines()
            .skip(1)
            .map(|l| l.split(',').nth(col).unwrap().parse::<u64>().unwrap())
            .sum()
    };
    let dmg = csv("damage_profile");
    assert_eq!(col_sum(&dmg, 2), c["vacancies"].as_u64().unwrap(), "{stem}");
    assert_eq!(col_sum(&dmg, 3), c["interstitials"].as_u64().unwrap());
    assert_eq!(col_sum(&dmg, 4), c["replacements"].as_u64().unwrap());
    // The per-element defect profile keeps the elements apart: its header
    // names the four defects of each target element and the primary
    // knock-ons, its columns add up to `damage_profile.csv` row by row,
    // and summed over the elements and every row they are the cascade
    // counts and the `pka_count` of the summary. The beam species has no
    // columns.
    let by_element = csv("damage_by_element");
    let mut lines = by_element.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    assert_eq!(
        (&header[0], &header[1]),
        (&"depth_lo_nm", &"depth_hi_nm"),
        "{stem}"
    );
    let species = &e["species"];
    let mut expected = Vec::new();
    for sp in species
        .as_array()
        .unwrap()
        .iter()
        .filter(|sp| sp["beam"] == false)
    {
        for kind in [
            "displacements",
            "vacancies",
            "interstitials",
            "replacements",
        ] {
            expected.push(format!(
                "{kind}_{}_{}",
                sp["species"].as_u64().unwrap(),
                sp["symbol"].as_str().unwrap()
            ));
        }
    }
    expected.push("primary_knock_ons".to_string());
    let columns = expected.len();
    let bins = s["input"]["tally"]["depth_bins"].as_u64().unwrap() as usize;
    let names: Vec<&str> = header[..2 + 2 * columns].to_vec();
    let densities: Vec<String> = expected
        .iter()
        .map(|c| format!("{c}_per_ion_per_nm"))
        .collect();
    assert_eq!(names[2..2 + columns], expected, "{stem}: count columns");
    assert_eq!(names[2 + columns..], densities, "{stem}: density columns");
    assert_eq!(header.len(), 2 + 2 * columns, "{stem}");
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    assert_eq!(rows.len(), bins + 2, "{stem}: bins, underflow and overflow");
    assert_eq!(rows[bins][0], "-inf", "{stem}");
    assert_eq!(rows[bins + 1][1], "inf", "{stem}");
    for row in &rows[bins..] {
        assert!(
            row[2 + columns..].iter().all(|f| f.is_empty()),
            "{stem}: {row:?}"
        );
    }
    // The body bins against `damage_profile.csv`, whose rows are the same
    // bins followed by its overflow row; then every row against the summary.
    let dmg_rows: Vec<Vec<&str>> = dmg
        .lines()
        .skip(1)
        .map(|l| l.split(',').collect())
        .collect();
    assert_eq!(
        dmg_rows.len(),
        bins + 1,
        "{stem}: bins and the overflow row"
    );
    let elements = species.as_array().unwrap().len() - 1;
    let over = |row: &[&str], kind: usize| -> u64 {
        (0..elements)
            .map(|el| row[2 + 4 * el + kind].parse::<u64>().unwrap())
            .sum()
    };
    for (row, all) in rows[..bins].iter().zip(&dmg_rows[..bins]) {
        assert_eq!((row[0], row[1]), (all[0], all[1]), "{stem}: {row:?}");
        for (kind, col) in [(1, 2), (2, 3), (3, 4)] {
            assert_eq!(
                over(row, kind),
                all[col].parse::<u64>().unwrap(),
                "{stem}: {row:?}"
            );
        }
    }
    for (kind, col) in [(1, 2), (2, 3), (3, 4)] {
        assert_eq!(
            over(&rows[bins + 1], kind),
            dmg_rows[bins][col].parse::<u64>().unwrap(),
            "{stem}: the overflow row"
        );
    }
    let all_rows: u64 = rows.iter().map(|row| over(row, 1)).sum();
    assert_eq!(all_rows, c["vacancies"].as_u64().unwrap(), "{stem}");
    let knock_ons: u64 = rows
        .iter()
        .map(|row| row[1 + columns].parse::<u64>().unwrap())
        .sum();
    assert_eq!(knock_ons, d["nrt"]["pka_count"].as_u64().unwrap(), "{stem}");
    // Densities are per ion per nm in the body rows.
    let w = s["input"]["tally"]["depth_bin_nm"].as_f64().unwrap();
    for row in &rows[..bins] {
        for k in 0..columns {
            let count: f64 = row[2 + k].parse().unwrap();
            let density: f64 = row[2 + columns + k].parse().unwrap();
            assert!(
                (density - count / (n as f64 * w)).abs() <= 1e-12 * density.max(1e-9),
                "{stem}: {row:?}"
            );
        }
    }
    // The energy profiles are listed in the summary and sum to the budget.
    let en = csv("energy_profile");
    let f_sum = |col: usize| -> f64 {
        en.lines()
            .skip(1)
            .map(|l| l.split(',').nth(col).unwrap().parse::<f64>().unwrap())
            .sum()
    };
    let b = &r["energy_budget_ev_per_ion"];
    let per_ion = |k: &str| b[k].as_f64().unwrap() * n as f64;
    let close = |got: f64, want: f64, what: &str| {
        let tol = 1e-9 * per_ion("incident").abs().max(want.abs());
        assert!((got - want).abs() <= tol, "{stem}: {what}: {got} vs {want}");
    };
    close(
        f_sum(2),
        per_ion("electronic_nonlocal") + per_ion("electronic_local"),
        "electronic",
    );
    close(f_sum(3), per_ion("lattice") + per_ion("rest"), "lattice");
    close(
        f_sum(4),
        r["damage"]["nrt"]["pka_energy_ev"].as_f64().unwrap(),
        "recoil",
    );
    // The ion and recoil parts of the split profile add up to the
    // all-particle columns of `energy_profile.csv` in every row, including
    // the underflow and the overflow, and their densities are per ion per nm.
    let sp = csv("energy_split_profile");
    assert_eq!(
        sp.lines().next().unwrap(),
        "depth_lo_nm,depth_hi_nm,electronic_by_ions_ev,electronic_by_recoils_ev,\
         lattice_by_ions_ev,lattice_by_recoils_ev,electronic_by_ions_ev_per_ion_per_nm,\
         electronic_by_recoils_ev_per_ion_per_nm,lattice_by_ions_ev_per_ion_per_nm,\
         lattice_by_recoils_ev_per_ion_per_nm",
        "{stem}: header"
    );
    let cols = |text: &str| -> Vec<Vec<f64>> {
        text.lines()
            .skip(1)
            .map(|l| {
                l.split(',')
                    .map(|f| {
                        if f.is_empty() {
                            f64::NAN
                        } else {
                            f.parse().unwrap()
                        }
                    })
                    .collect()
            })
            .collect()
    };
    let split = cols(&sp);
    let whole = cols(&en);
    assert_eq!(split.len(), whole.len(), "{stem}");
    for (row, all) in split.iter().zip(&whole) {
        assert_eq!((&row[0], &row[1]), (&all[0], &all[1]), "{stem}: {row:?}");
        close(row[2] + row[3], all[2], "electronic split");
        close(row[4] + row[5], all[3], "lattice split");
        if row[0].is_finite() && row[1].is_finite() {
            let w = row[1] - row[0];
            for part in 0..4 {
                close(
                    row[6 + part],
                    row[2 + part] / (n as f64 * w),
                    "split density",
                );
            }
        } else {
            assert!(row[6..].iter().all(|d| d.is_nan()), "{stem}: {row:?}");
        }
    }
    let lat = csv("lateral_profile");
    for q in ["y", "z", "radial"] {
        let rows: Vec<_> = lat
            .lines()
            .filter(|l| l.starts_with(&format!("{q},")))
            .collect();
        let total: u64 = rows
            .iter()
            .map(|l| l.split(',').nth(3).unwrap().parse::<u64>().unwrap())
            .sum();
        assert_eq!(total, p["stopped"].as_u64().unwrap(), "{stem}: {q}");
    }
    let esc = csv("escape_spectra");
    for (face, want) in [
        ("front", &beam["front"]["count"]),
        ("back", &beam["back"]["count"]),
    ] {
        for spec in ["energy_ev", "polar_deg"] {
            let tag = format!(",true,{face},{spec},");
            let total: u64 = esc
                .lines()
                .filter(|l| l.contains(&tag))
                .map(|l| l.split(',').nth(7).unwrap().parse::<u64>().unwrap())
                .sum();
            assert_eq!(total, want.as_u64().unwrap(), "{stem}: {face} {spec}");
        }
    }
}

/// Everything before the trailing `run` (timing) block.
fn deterministic_part(summary: &str) -> &str {
    let i = summary
        .find("\n  \"run\": {")
        .expect("run block is the last key");
    &summary[..i]
}

/// Two runs that differ only in their thread count wrote byte-identical
/// output: `summary` matches up to the trailing `run` (timing) block, and
/// each listed CSV matches in full. Both directories and the file name go
/// into every failure message, so a mismatch names the example, the two
/// runs and the file.
fn assert_runs_match(a: &Path, b: &Path, summary: &str, csvs: &[&str]) {
    let read = |d: &Path, f: &str| std::fs::read_to_string(d.join(f)).unwrap();
    assert_eq!(
        deterministic_part(&read(a, summary)),
        deterministic_part(&read(b, summary)),
        "{summary}: {} vs {}",
        a.display(),
        b.display()
    );
    for f in csvs {
        assert_eq!(
            read(a, f),
            read(b, f),
            "{f}: {} vs {}",
            a.display(),
            b.display()
        );
    }
}

#[test]
fn output_is_byte_identical_across_thread_counts() {
    // The layered example exercises an interface, cascades and sputtering;
    // 300 ions are five chunks of 64, so threads really interleave. The
    // masked CSG example covers the same for a `[[target.solids]]` input.
    for name in [
        "as_50keV_si_sio2.toml",
        "ar_1keV_cu.toml",
        "b_5keV_si_masked.toml",
    ] {
        let ex = examples_dir().join(name);
        let mut outs = Vec::new();
        for threads in ["1", "4"] {
            let out = scratch(&format!("det-{name}-{threads}"));
            run(&ex, &out, &["--ions", "300", "--threads", threads]);
            outs.push(out);
        }
        assert_runs_match(
            &outs[0],
            &outs[1],
            "summary.json",
            &[
                "depth_profile.csv",
                "ions.csv",
                "lateral_profile.csv",
                "damage_profile.csv",
                "energy_profile.csv",
                "energy_split_profile.csv",
                "damage_by_element_profile.csv",
                "escape_spectra.csv",
            ],
        );
        assert_eq!(json(&outs[0].join("summary.json"))["run"]["threads"], 1);
        assert_eq!(json(&outs[1].join("summary.json"))["run"]["threads"], 4);
    }
}

#[test]
fn seed_override_changes_results() {
    let ex = examples_dir().join("b_5keV_si.toml");
    let (a, b) = (scratch("seed-a"), scratch("seed-b"));
    run(&ex, &a, &["--ions", "100", "--seed", "1"]);
    run(&ex, &b, &["--ions", "100", "--seed", "2"]);
    let ions = |d: &Path| std::fs::read_to_string(d.join("ions.csv")).unwrap();
    assert_ne!(ions(&a), ions(&b));
    assert_eq!(json(&b.join("summary.json"))["input"]["run"]["seed"], 2);
}

/// The masked example with the y and z bounds of both solids narrowed from
/// ±500 nm to ±5 nm.
fn narrow_masked() -> String {
    let example = std::fs::read_to_string(examples_dir().join("b_5keV_si_masked.toml")).unwrap();
    let mut narrow = example.clone();
    for (wide, thin) in [
        ("[0.0, 0.0, -500.0]", "[0.0, 0.0, -5.0]"),
        ("[40.0, 500.0, 500.0]", "[40.0, 5.0, 5.0]"),
        ("[0.0, -500.0, -500.0]", "[0.0, -5.0, -5.0]"),
        ("[500.0, 500.0, 500.0]", "[500.0, 5.0, 5.0]"),
    ] {
        assert!(example.contains(wide), "the example's bounds moved: {wide}");
        narrow = narrow.replace(wide, thin);
    }
    narrow
}

/// A primary that leaves a `[[target.solids]]` target through a side face
/// is `lateral` in `ions.csv`, the fourth fate (#121). The masked example
/// with the y and z bounds of both solids narrowed from ±500 nm to ±5 nm
/// sends nearly every primary out of a side face: each such row sits on one
/// of the side faces, with the energy and the direction it has outside the
/// target, and the primaries in none of the summary's three counts are
/// exactly the `lateral` rows.
#[test]
fn side_escapes_of_a_solids_target_are_lateral_in_ions_csv() {
    let dir = scratch("lateral-fate");
    let narrow = narrow_masked();
    let input = dir.join("input.toml");
    std::fs::write(&input, narrow).unwrap();
    ok(&lindhard(&["check", input.to_str().unwrap()]));
    const N: u64 = 100;
    let out = dir.join("out");
    run(&input, &out, &["--ions", &N.to_string()]);

    let ions = std::fs::read_to_string(out.join("ions.csv")).unwrap();
    assert_eq!(
        ions.lines().next(),
        Some("index,fate,x_nm,y_nm,z_nm,energy_ev,dir_x,dir_y,dir_z,layer")
    );
    let rows: Vec<Vec<&str>> = ions
        .lines()
        .skip(1)
        .map(|l| l.split(',').collect())
        .collect();
    assert_eq!(rows.len() as u64, N, "one row per primary");
    let lateral: Vec<&Vec<&str>> = rows.iter().filter(|r| r[1] == "lateral").collect();
    assert!(!lateral.is_empty(), "a side escape is `lateral`");

    // Side escapes are in none of the three counts of the summary, so those
    // counts and the `lateral` rows share the primaries between them.
    let p = &json(&out.join("summary.json"))["results"]["primaries"];
    let counted: u64 = ["stopped", "backscattered", "transmitted"]
        .iter()
        .map(|k| p[k].as_u64().unwrap())
        .sum();
    assert_eq!(counted + lateral.len() as u64, N);

    // The side faces of the narrowed scene are y = ±5 nm and z = ±5 nm: a
    // `lateral` row is on one of them and points out of the target, with
    // the energy it carries away.
    for r in &lateral {
        let f: Vec<f64> = r[2..9].iter().map(|x| x.parse().unwrap()).collect();
        let (_, y, z, e, _, dy, dz) = (f[0], f[1], f[2], f[3], f[4], f[5], f[6]);
        let on_y = (y.abs() - 5.0).abs() < 1e-9;
        let on_z = (z.abs() - 5.0).abs() < 1e-9;
        assert!(on_y || on_z, "{r:?}: not on a side face");
        assert!(
            !(on_y && dy * y <= 0.0) && !(on_z && dz * z <= 0.0),
            "{r:?}: inward"
        );
        assert!(e > 0.0 && e < 5000.0, "{r:?}: energy outside the target");
    }
}

/// Side escapes carry energy that `results.energy_budget_ev_per_ion`
/// reports as `lateral` (#1121): the library's total over all primaries,
/// recoils included, per primary. The console counts the lateral primaries,
/// and `export-srim` reads the summary with the field and without it.
#[test]
fn side_escape_energy_is_in_the_summary_budget() {
    let dir = scratch("lateral-budget");
    let narrow = narrow_masked();
    let input = dir.join("input.toml");
    std::fs::write(&input, &narrow).unwrap();
    let out = dir.join("out");
    let o = lindhard(&[
        "run",
        input.to_str().unwrap(),
        "--out",
        out.to_str().unwrap(),
        "--ions",
        "100",
        "--seed",
        "1",
    ]);
    ok(&o);

    let mut lib = lindhard::input::Input::from_toml_str(&narrow).unwrap();
    lib.run.ions = 100;
    lib.run.seed = 1;
    let sim = lindhard_cli::sim::simulate(&lib.resolve().unwrap(), None).unwrap();
    let t = &sim.tally.summary;
    assert!(t.lateral > 0 && t.recoils_lateral > 0);
    let summary = json(&out.join("summary.json"));
    let got = summary["results"]["energy_budget_ev_per_ion"]["lateral"]
        .as_f64()
        .unwrap();
    let want = t.budget.lateral / 100.0;
    assert!((got - want).abs() <= 1e-12 * want, "{got} != {want}");
    assert_budget_closes(&summary);

    let console = String::from_utf8_lossy(&o.stderr);
    let count = format!("{} transmitted, {} lateral,", t.transmitted, t.lateral);
    assert!(console.contains(&count), "{console}");

    let export = || lindhard(&["export-srim", out.to_str().unwrap()]);
    let with = export();
    ok(&with);
    let notes = format!(
        "{}{}",
        String::from_utf8_lossy(&with.stdout),
        String::from_utf8_lossy(&with.stderr)
    );
    let note = format!("{} beam particles left through a lateral face", t.lateral);
    assert!(notes.contains(&note), "{notes}");

    // A summary written before the field was added.
    let mut old = summary;
    old["results"]["energy_budget_ev_per_ion"]
        .as_object_mut()
        .unwrap()
        .remove("lateral");
    std::fs::write(out.join("summary.json"), old.to_string()).unwrap();
    ok(&export());
}

/// A layer stack has no side face: its budget closes with `lateral` zero.
#[test]
fn a_layered_run_reports_zero_lateral_energy() {
    let dir = scratch("lateral-layers");
    let input = dir.join("input.toml");
    std::fs::write(&input, GOOD).unwrap();
    let out = dir.join("out");
    run(&input, &out, &[]);
    let summary = json(&out.join("summary.json"));
    assert_eq!(
        summary["results"]["energy_budget_ev_per_ion"]["lateral"].as_f64(),
        Some(0.0)
    );
    assert_budget_closes(&summary);
}

/// Write `text` as an input file and return the failing command's stderr.
fn fails(name: &str, text: &str) -> String {
    let dir = scratch(&format!("bad-{name}"));
    let input = dir.join("input.toml");
    std::fs::write(&input, text).unwrap();
    let checked = lindhard(&["check", input.to_str().unwrap()]);
    assert!(!checked.status.success(), "check {name} should fail");
    let run = run_raw(&input, &dir, &[]);
    assert!(!run.status.success(), "run {name} should fail");
    assert!(
        !dir.join("summary.json").exists(),
        "{name}: no output on error"
    );
    String::from_utf8(checked.stderr).unwrap()
}

const GOOD: &str = r#"
[beam]
ion = "B"
energy_ev = 5000.0

[target]
substrate = "Si"

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0
[physics.energies.Si]
e_d_ev = 15.0

[run]
ions = 10
seed = 1
"#;

#[test]
fn invalid_input_fails_naming_the_field() {
    let e = fails("unknown-key", &GOOD.replace("energy_ev", "energy_kev"));
    assert!(e.contains("energy_kev"), "{e}");

    let e = fails(
        "missing-ed",
        &GOOD.replace("[physics.energies.Si]\ne_d_ev = 15.0\n", ""),
    );
    assert!(
        e.contains("target.substrate") && e.contains("e_d_ev"),
        "{e}"
    );

    let e = fails(
        "negative-thickness",
        &GOOD.replace(
            "substrate = \"Si\"",
            "[[target.layers]]\nmaterial = \"Si\"\nthickness_nm = -5.0",
        ),
    );
    assert!(e.contains("target.layers[0].thickness_nm"), "{e}");

    let e = fails(
        "bad-model",
        &GOOD.replace("[physics]", "[physics]\nstopping = \"srim\""),
    );
    assert!(e.contains("srim"), "{e}");
}

#[test]
fn dual_pearson_toggle_and_tally_settings_are_honoured() {
    let dir = scratch("tally-settings");
    let input = dir.join("input.toml");
    let text = format!(
        "{GOOD}\n[tally]\ndual_pearson = true\nlateral_bin_nm = 2.0\nlateral_bins = 10\n\
         escape_energy_max_ev = 1000.0\nescape_energy_bins = 5\nescape_polar_bins = 3\n"
    );
    std::fs::write(&input, text).unwrap();
    let out = dir.join("out");
    run(&input, &out, &["--ions", "400"]);
    let s = json(&out.join("summary.json"));
    let range = &s["results"]["range"];
    assert!(
        !range["dual_pearson"].is_null() || !range["dual_pearson_error"].is_null(),
        "the requested fit is reported, as a result or an error"
    );
    assert_eq!(s["input"]["tally"]["lateral_bins"], 10);
    let lat = std::fs::read_to_string(out.join("lateral_profile.csv")).unwrap();
    // y, z: 20 bins each; radial: 10; each plus underflow and overflow rows.
    assert_eq!(lat.lines().count(), 1 + 2 * 22 + 12);
    let esc = std::fs::read_to_string(out.join("escape_spectra.csv")).unwrap();
    let beam_front_energy = esc
        .lines()
        .filter(|l| l.contains(",true,front,energy_ev,"))
        .count();
    assert_eq!(beam_front_energy, 5 + 2);
}

/// A table for boron in silicon sampled from lindhard's own Lindhard-Scharff
/// model (no external data), as TOML text.
fn b_in_si_ls_table() -> String {
    use lindhard::ion::stopping::lindhard_scharff::LindhardScharff;
    use lindhard::ion::stopping::{to_ev_1e15_cm2, ElectronicStopping, Ion};
    let (ls, ion) = (LindhardScharff::new(), Ion::new(5).unwrap());
    let (lo, hi, n) = (1.0f64, 1.0e4f64, 80);
    let grid: Vec<f64> = (0..=n)
        .map(|i| lo * (hi / lo).powf(f64::from(i) / f64::from(n)))
        .collect();
    let list = |f: &dyn Fn(f64) -> f64| {
        grid.iter()
            .map(|&e| format!("{:e}", f(e)))
            .collect::<Vec<_>>()
            .join(", ")
    };
    format!(
        "provenance = \"Lindhard-Scharff model of this repository sampled on a grid (test)\"\n\
         ion_z = 5\ntarget_z = 14\nenergy_ev = [{}]\nstopping_ev_1e15_cm2 = [{}]\n",
        list(&|e| e),
        list(&|e| to_ev_1e15_cm2(ls.stopping(&ion, 14, e).unwrap()))
    )
}

#[test]
fn user_stopping_table_runs_deterministically_and_is_recorded() {
    let dir = scratch("table-run");
    std::fs::create_dir_all(dir.join("tables")).unwrap();
    let table_text = b_in_si_ls_table();
    std::fs::write(dir.join("tables/b_in_si.toml"), &table_text).unwrap();
    let input = dir.join("input.toml");
    // The table path is relative: it resolves against the input file's
    // directory, not the current directory.
    std::fs::write(
        &input,
        format!("{GOOD}\n[stopping]\ntables = [\"tables/b_in_si.toml\"]\n"),
    )
    .unwrap();
    ok(&lindhard(&["check", input.to_str().unwrap()]));

    let mut outs = Vec::new();
    for threads in ["1", "4"] {
        let out = dir.join(format!("out-{threads}"));
        run(&input, &out, &["--ions", "300", "--threads", threads]);
        outs.push(out);
    }
    assert_runs_match(
        &outs[0],
        &outs[1],
        "summary.json",
        &["depth_profile.csv", "ions.csv", "damage_profile.csv"],
    );

    let s = json(&outs[0].join("summary.json"));
    assert_eq!(
        s["input"]["stopping"]["tables"][0], "tables/b_in_si.toml",
        "echoed input carries the table path"
    );
    let rec = &s["physics"]["stopping_tables"][0];
    // Exact key set: the record's wire format is pinned (issue #774) — no
    // key added, renamed or dropped without a `format.version` step.
    let mut keys: Vec<_> = rec.as_object().unwrap().keys().cloned().collect();
    keys.sort();
    assert_eq!(
        keys,
        [
            "energy_max_ev",
            "energy_min_ev",
            "ion_mass_amu",
            "ion_z",
            "path",
            "provenance",
            "resolved_path",
            "sha256",
            "target_z"
        ],
        "stopping_tables[0] wire format moved"
    );
    assert_eq!(rec["path"], "tables/b_in_si.toml");
    assert!(rec["resolved_path"]
        .as_str()
        .unwrap()
        .ends_with("tables/b_in_si.toml"));
    assert!(rec["provenance"]
        .as_str()
        .unwrap()
        .contains("Lindhard-Scharff"));
    let sha = rec["sha256"].as_str().unwrap();
    assert_eq!(sha.len(), 64);
    // Recompute independently: `shasum` ships with macOS and most Linux
    // systems; skip the cross-check where it is missing.
    if let Ok(o) = Command::new("shasum")
        .args([
            "-a",
            "256",
            dir.join("tables/b_in_si.toml").to_str().unwrap(),
        ])
        .output()
    {
        if o.status.success() {
            assert!(String::from_utf8_lossy(&o.stdout).starts_with(sha));
        }
    }
    let models = s["physics"]["models"].as_array().unwrap();
    assert!(models.iter().any(|m| m["name"] == "user-table"
        && m["citation"].as_str().unwrap().contains("Lindhard-Scharff")));
}

// Synthetic coefficients made up for tests, not book values: enough rows for
// a B-into-Si run with its Si-into-Si cascade (an SRIM query for a pair with
// no row is an error, never an extrapolation).
const SRIM_COEFFICIENTS: &str = r#"
format = "lindhard-srim-coefficients/1"

[[row]]
ion_z = 5
target_z = 14
a1 = 2.0
a2 = 3.0
a3 = 400.0
a4 = 5.0
a5 = 0.01
e_min_kev_per_u = 1.0e-6
e_max_kev_per_u = 1.0e4
citation = "synthetic test data, made up for integration tests"

[[row]]
ion_z = 14
target_z = 14
a1 = 4.0
a2 = 5.0
a3 = 600.0
a4 = 6.0
a5 = 0.02
e_min_kev_per_u = 1.0e-6
e_max_kev_per_u = 1.0e4
citation = "synthetic test data, made up for integration tests"
"#;

/// `physics.stopping = "srim"` records the coefficient file the way
/// `[stopping]` tables are recorded: path as written, resolved path, and the
/// SHA-256 of the bytes that produced the result (issue #752).
#[test]
fn srim_coefficient_file_is_recorded_in_the_summary() {
    let dir = scratch("srim-run");
    std::fs::create_dir_all(dir.join("data")).unwrap();
    let coeff = dir.join("data/srim.toml");
    std::fs::write(&coeff, SRIM_COEFFICIENTS).unwrap();
    let input = dir.join("input.toml");
    // The path is relative: it resolves against the input file's directory.
    std::fs::write(
        &input,
        format!(
            "{}\n[stopping]\nsrim_data = \"data/srim.toml\"\n",
            GOOD.replace("[physics]", "[physics]\nstopping = \"srim\"")
        ),
    )
    .unwrap();
    ok(&lindhard(&["check", input.to_str().unwrap()]));

    let out = dir.join("out");
    run(&input, &out, &["--ions", "50"]);
    let s = json(&out.join("summary.json"));
    assert_eq!(
        s["input"]["stopping"]["srim_data"], "data/srim.toml",
        "echoed input carries the coefficient file path"
    );
    let rec = &s["physics"]["srim_data"];
    // Exact key set: the record's wire format is pinned (issue #774).
    let mut keys: Vec<_> = rec.as_object().unwrap().keys().cloned().collect();
    keys.sort();
    assert_eq!(
        keys,
        ["path", "resolved_path", "sha256"],
        "srim_data wire format moved"
    );
    assert_eq!(rec["path"], "data/srim.toml");
    assert!(
        rec["resolved_path"]
            .as_str()
            .unwrap()
            .ends_with("data/srim.toml"),
        "{rec}"
    );
    let sha = rec["sha256"].as_str().unwrap();
    assert_eq!(sha.len(), 64, "{rec}");
    assert!(sha.bytes().all(|b| b.is_ascii_hexdigit()), "{rec}");
    // Recompute independently where `shasum` is available.
    if let Ok(o) = Command::new("shasum")
        .args(["-a", "256", coeff.to_str().unwrap()])
        .output()
    {
        if o.status.success() {
            assert!(String::from_utf8_lossy(&o.stdout).starts_with(sha));
        }
    }
    // The hash identifies the bytes: one more byte in the file changes it,
    // although the coefficients, and so the result, are the same.
    std::fs::write(&coeff, format!("{SRIM_COEFFICIENTS}\n# edited\n")).unwrap();
    let out2 = dir.join("out-edited");
    run(&input, &out2, &["--ions", "50"]);
    let s2 = json(&out2.join("summary.json"));
    assert_ne!(
        s2["physics"]["srim_data"]["sha256"], *sha,
        "an edited coefficient file gets a different hash"
    );

    // Without `stopping = "srim"` the key is absent (no `[stopping]` file).
    let plain = dir.join("plain.toml");
    std::fs::write(&plain, GOOD).unwrap();
    let out3 = dir.join("out-plain");
    run(&plain, &out3, &["--ions", "10"]);
    assert!(json(&out3.join("summary.json"))["physics"]["srim_data"].is_null());
}

#[test]
fn ls_equivalent_table_matches_the_builtin_model() {
    let dir = scratch("table-equiv");
    std::fs::write(dir.join("t.toml"), b_in_si_ls_table()).unwrap();
    let plain = dir.join("plain.toml");
    let tabled = dir.join("tabled.toml");
    std::fs::write(&plain, GOOD).unwrap();
    std::fs::write(
        &tabled,
        format!("{GOOD}\n[stopping]\ntables = [\"t.toml\"]\n"),
    )
    .unwrap();
    let mean = |input: &Path, name: &str| {
        let out = dir.join(name);
        run(input, &out, &["--ions", "2000"]);
        json(&out.join("summary.json"))["results"]["range"]["depth"]["mean_nm"]
            .as_f64()
            .unwrap()
    };
    let (a, b) = (mean(&plain, "o-plain"), mean(&tabled, "o-tabled"));
    // Same seed and the same stopping up to interpolation: nearly identical.
    assert!((a / b - 1.0).abs() < 0.01, "plain {a} nm, table {b} nm");
}

#[test]
fn stopping_table_errors_fail_naming_the_field() {
    let e = fails(
        "table-missing",
        &format!("{GOOD}\n[stopping]\ntables = [\"no/such.toml\"]\n"),
    );
    assert!(
        e.contains("stopping.tables[0]") && e.contains("no/such.toml"),
        "{e}"
    );
    let e = fails(
        "table-unknown-key",
        &format!("{GOOD}\n[stopping]\ntable = \"x\"\n"),
    );
    assert!(e.contains("table"), "{e}");
}

/// A Si->Si table sampled from our own Lindhard-Scharff model on [lo, 1e4] eV.
fn si_in_si_ls_table(lo: f64) -> String {
    use lindhard::ion::stopping::lindhard_scharff::LindhardScharff;
    use lindhard::ion::stopping::{to_ev_1e15_cm2, ElectronicStopping, Ion};
    let (ls, ion) = (LindhardScharff::new(), Ion::new(14).unwrap());
    let (hi, n) = (1.0e4f64, 60);
    let grid: Vec<f64> = (0..=n)
        .map(|i| lo * (hi / lo).powf(f64::from(i) / f64::from(n)))
        .collect();
    let list = |f: &dyn Fn(f64) -> f64| {
        grid.iter()
            .map(|&e| format!("{:e}", f(e)))
            .collect::<Vec<_>>()
            .join(", ")
    };
    format!(
        "provenance = \"Lindhard-Scharff model of this repository sampled on a grid (test)\"\n\
         ion_z = 14\ntarget_z = 14\nenergy_ev = [{}]\nstopping_ev_1e15_cm2 = [{}]\n",
        list(&|e| e),
        list(&|e| to_ev_1e15_cm2(ls.stopping(&ion, 14, e).unwrap()))
    )
}

#[test]
fn recoil_species_tables_are_checked_before_the_run() {
    let dir = scratch("table-recoil");
    let input = dir.join("input.toml");
    std::fs::write(
        &input,
        format!("{GOOD}\n[stopping]\ntables = [\"si.toml\"]\n"),
    )
    .unwrap();

    // Starts above recoil_cutoff_ev: `check` now fails, naming the field.
    std::fs::write(dir.join("si.toml"), si_in_si_ls_table(100.0)).unwrap();
    let o = lindhard(&["check", input.to_str().unwrap()]);
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(
        e.contains("stopping.tables[0]") && e.contains("recoil_cutoff_ev"),
        "{e}"
    );

    // Down to the cutoff: `check` lists the table by path, and a run in
    // which the table serves every Si recoil completes.
    std::fs::write(dir.join("si.toml"), si_in_si_ls_table(2.0)).unwrap();
    let o = lindhard(&["check", input.to_str().unwrap()]);
    ok(&o);
    let s = String::from_utf8_lossy(&o.stdout);
    assert!(s.contains("user-table (si.toml: Lindhard-Scharff"), "{s}");
    run(&input, &dir.join("out"), &["--ions", "50"]);
}

/// `[physics] stopping = "none"` (issue #58): echoed, listed, no electronic
/// loss in the energy budget, and byte-identical across thread counts. With a
/// `[stopping]` table the tabled pair loses energy to electrons again.
#[test]
fn stopping_none_runs_deterministically_with_zero_electronic_loss() {
    let dir = scratch("stopping-none");
    let text = GOOD.replace("[physics]", "[physics]\nstopping = \"none\"");
    let input = dir.join("input.toml");
    std::fs::write(&input, &text).unwrap();
    let o = lindhard(&["check", input.to_str().unwrap()]);
    ok(&o);
    let stdout = String::from_utf8_lossy(&o.stdout);
    assert!(stdout.contains("none"), "{stdout}");

    let mut outs = Vec::new();
    for threads in ["1", "4"] {
        let out = dir.join(format!("out-{threads}"));
        run(&input, &out, &["--ions", "300", "--threads", threads]);
        outs.push(out);
    }
    assert_runs_match(
        &outs[0],
        &outs[1],
        "summary.json",
        &["depth_profile.csv", "ions.csv", "damage_profile.csv"],
    );

    let s = json(&outs[0].join("summary.json"));
    assert_eq!(s["input"]["physics"]["stopping"], "none");
    let models = s["physics"]["models"].as_array().unwrap();
    assert!(models
        .iter()
        .any(|m| m["role"] == "electronic stopping" && m["name"] == "none"));
    assert_eq!(s["physics"]["engine"]["electronic_loss"], "nonlocal");
    let budget = &s["results"]["energy_budget_ev_per_ion"];
    assert_eq!(budget["electronic_nonlocal"].as_f64().unwrap(), 0.0);
    assert_eq!(budget["electronic_local"].as_f64().unwrap(), 0.0);

    // With a B->Si table the beam loses energy to electrons through it.
    std::fs::write(dir.join("t.toml"), b_in_si_ls_table()).unwrap();
    let tabled = dir.join("tabled.toml");
    std::fs::write(
        &tabled,
        format!("{text}\n[stopping]\ntables = [\"t.toml\"]\n"),
    )
    .unwrap();
    let out = dir.join("out-tabled");
    run(&tabled, &out, &["--ions", "50"]);
    let s = json(&out.join("summary.json"));
    assert!(
        s["results"]["energy_budget_ev_per_ion"]["electronic_nonlocal"]
            .as_f64()
            .unwrap()
            > 0.0
    );
}

// ---- [dynamic] ---------------------------------------------------------------

fn dynamic_example() -> PathBuf {
    examples_dir().join("dynamic/as_1keV_si_film.toml")
}

#[test]
fn dynamic_csv_write_failure_publishes_no_summary() {
    for (name, file) in [
        ("dynamic-fail-steps", "dynamic_steps.csv"),
        ("dynamic-fail-composition", "dynamic_composition.csv"),
    ] {
        let out = scratch(name);
        std::fs::create_dir(out.join(file)).unwrap();
        let ex = dynamic_example();
        let o = lindhard(&[
            "run",
            ex.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
            "--ions",
            "50",
        ]);
        assert!(!o.status.success(), "{file}: expected failure");
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(e.contains(&out.join(file).display().to_string()), "{e}");
        assert!(!out.join("dynamic_summary.json").exists(), "{file}");
    }
}

#[test]
fn dynamic_example_checks_runs_and_writes_a_time_series() {
    let ex = dynamic_example();
    ok(&lindhard(&["check", ex.to_str().unwrap()]));
    let out = scratch("dynamic-example");
    run(&ex, &out, &["--ions", "600"]);

    let s = json(&out.join("dynamic_summary.json"));
    assert_eq!(s["format"]["name"], "lindhard-dynamic-summary");
    assert_eq!(s["input"]["run"]["ions"], 600);
    assert!(s["input"]["dynamic"]["fluence_cm2"].as_f64().unwrap() > 0.0);
    let echo: lindhard::input::Input = serde_json::from_value(s["input"].clone()).unwrap();
    echo.resolve().unwrap();
    assert!(!out.join("summary.json").exists(), "no static outputs");

    let steps = std::fs::read_to_string(out.join("dynamic_steps.csv")).unwrap();
    let header: Vec<_> = steps.lines().next().unwrap().split(',').collect();
    let col = |n: &str| header.iter().position(|h| *h == n).unwrap();
    let rows: Vec<Vec<&str>> = steps
        .lines()
        .skip(1)
        .map(|l| l.split(',').collect())
        .collect();
    assert_eq!(rows[0][col("step")], "0");
    assert_eq!(
        rows.len() as u64 - 1,
        s["totals"]["steps"].as_u64().unwrap()
    );
    // Accepted steps tile the global primary indices 0..ions.
    let mut next = 0u64;
    for r in &rows[1..] {
        assert_eq!(r[col("first_index")].parse::<u64>().unwrap(), next);
        next += r[col("ions")].parse::<u64>().unwrap();
        assert_eq!(r[col("ions_done")].parse::<u64>().unwrap(), next);
        assert_eq!(r[col("surface_nm")], "0.0");
    }
    assert_eq!(next, 600);
    // Cumulative sputtering by element adds up to the total.
    let last = rows.last().unwrap();
    let by_el: u64 = header
        .iter()
        .enumerate()
        .filter(|(_, h)| h.starts_with("cum_sputtered_"))
        .map(|(i, _)| last[i].parse::<u64>().unwrap())
        .sum();
    assert_eq!(by_el, last[col("cum_sputtered")].parse::<u64>().unwrap());

    let comp = std::fs::read_to_string(out.join("dynamic_composition.csv")).unwrap();
    let n_steps = rows.len();
    assert!(comp.lines().count() > n_steps, "at least one slab per step");
    let h: Vec<_> = comp.lines().next().unwrap().split(',').collect();
    assert!(h.contains(&"fraction_As") && h.contains(&"atoms_per_cm2_Si"));
    // The retention columns exist only with a limit set.
    assert!(!steps.lines().next().unwrap().contains("re_emitted"));
}

#[test]
fn dynamic_retention_limit_caps_the_implanted_species_and_reports_re_emission() {
    let text = std::fs::read_to_string(dynamic_example()).unwrap()
        + "\n[dynamic.retention_limit]\nAs = 0.02\n";
    let dir = scratch("dynamic-retention");
    let input = dir.join("input.toml");
    std::fs::write(&input, text).unwrap();
    ok(&lindhard(&["check", input.to_str().unwrap()]));
    let out = dir.join("out");
    run(&input, &out, &["--ions", "1500"]);

    let s = json(&out.join("dynamic_summary.json"));
    assert_eq!(s["input"]["dynamic"]["retention_limit"]["As"], 0.02);
    let comp = std::fs::read_to_string(out.join("dynamic_composition.csv")).unwrap();
    let h: Vec<_> = comp.lines().next().unwrap().split(',').collect();
    let fi = h.iter().position(|c| *c == "fraction_As").unwrap();
    for l in comp.lines().skip(1) {
        let f: f64 = l.split(',').nth(fi).unwrap().parse().unwrap();
        assert!(f <= 0.02 * (1.0 + 1e-9), "{l}");
    }
    let steps = std::fs::read_to_string(out.join("dynamic_steps.csv")).unwrap();
    let h: Vec<_> = steps.lines().next().unwrap().split(',').collect();
    let ci = h
        .iter()
        .position(|c| *c == "cum_re_emitted_atoms_per_cm2_As")
        .unwrap();
    let last: f64 = steps
        .lines()
        .last()
        .unwrap()
        .split(',')
        .nth(ci)
        .unwrap()
        .parse()
        .unwrap();
    assert!(last > 0.0, "the limit was meant to bind");
}

#[test]
fn dynamic_output_is_byte_identical_across_thread_counts() {
    let ex = dynamic_example();
    let mut outs = Vec::new();
    for threads in ["1", "2", "8"] {
        let out = scratch(&format!("dynamic-det-{threads}"));
        run(&ex, &out, &["--ions", "500", "--threads", threads]);
        outs.push(out);
    }
    for o in &outs[1..] {
        assert_runs_match(
            &outs[0],
            o,
            "dynamic_summary.json",
            &["dynamic_steps.csv", "dynamic_composition.csv"],
        );
    }
}

#[test]
fn static_runs_are_unchanged_without_a_dynamic_section() {
    let out = scratch("static-no-dynamic");
    run(
        &examples_dir().join("b_5keV_si.toml"),
        &out,
        &["--ions", "100"],
    );
    let s = json(&out.join("summary.json"));
    assert!(s["input"].get("dynamic").is_none());
    assert!(!out.join("dynamic_steps.csv").exists());
}

#[test]
fn invalid_dynamic_settings_fail_naming_the_field() {
    let base = format!("{GOOD}\n[dynamic]\nfluence_cm2 = 1.0e15\nions_per_step = 5\n");
    let e = fails("dyn-fluence", &base.replace("1.0e15", "-1.0"));
    assert!(e.contains("dynamic.fluence_cm2"), "{e}");
    let e = fails("dyn-key", &base.replace("ions_per_step", "ions_each"));
    assert!(e.contains("ions_each"), "{e}");
    let e = fails("dyn-min", &format!("{base}min_ions_per_step = 2\n"));
    assert!(e.contains("dynamic.min_ions_per_step"), "{e}");
    let e = fails(
        "dyn-density",
        &format!("{base}relaxation = \"fixed-number-density\"\n"),
    );
    assert!(e.contains("dynamic.number_density_cm3"), "{e}");
    let e = fails("dyn-erosion", &format!("{base}erosion = 1\n"));
    assert!(e.contains("erosion"), "{e}");
    for (name, tail) in [
        ("dyn-ret-frac", "[dynamic.retention_limit]\nAs = 1.5\n"),
        ("dyn-ret-zero", "[dynamic.retention_limit]\nAs = 0.0\n"),
        ("dyn-ret-sym", "[dynamic.retention_limit]\nXx = 0.1\n"),
    ] {
        let e = fails(name, &format!("{base}{tail}"));
        assert!(e.contains("dynamic.retention_limit"), "{e}");
    }
}

// ---- electron runs -------------------------------------------------------------

/// The committed inputs of the level-3 backscatter comparison (#148,
/// `validation/experiments/backscatter/`) stay valid: `check` resolves them,
/// including the measured optical ELFs they name (no run: their tables take
/// minutes to build).
#[test]
fn backscatter_validation_inputs_check() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../validation/experiments/backscatter");
    let mut inputs: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "toml"))
        .collect();
    inputs.sort();
    assert_eq!(
        inputs.len(),
        5,
        "expected eta_{{al,au,c,cu,si}}.toml, found {inputs:?}"
    );
    for input in &inputs {
        let o = lindhard(&["check", input.to_str().unwrap()]);
        ok(&o);
        let stdout = String::from_utf8_lossy(&o.stdout);
        assert!(stdout.contains("electron run"), "{input:?}: {stdout}");
        assert!(stdout.contains("salvat-2003"), "{input:?}: corrections on");
        assert!(
            stdout.contains("elastic potential: salvat-dhfs"),
            "{input:?}: DHFS potential (#169)"
        );
        // Al, Au, C, Cu: Hagemann et al. (1975); Si: Yang et al. (2019).
        let si = input.file_name().is_some_and(|n| n == "eta_si.toml");
        let elf = if si { "Yang" } else { "Hagemann" };
        assert!(stdout.contains(elf), "{input:?}: measured ELF");
    }
}

fn electron_example() -> PathBuf {
    examples_dir().join("electron/e_10keV_si.toml")
}

/// Sum of column `col` of a CSV text's data rows whose first columns start
/// with `prefix`.
fn csv_sum(text: &str, prefix: &str, col: usize) -> f64 {
    text.lines()
        .skip(1)
        .filter(|l| l.starts_with(prefix))
        .map(|l| l.split(',').nth(col).unwrap().parse::<f64>().unwrap())
        .sum()
}

#[test]
fn electron_example_checks_runs_and_reports() {
    let ex = electron_example();
    let o = lindhard(&["check", ex.to_str().unwrap()]);
    ok(&o);
    assert!(String::from_utf8_lossy(&o.stdout).contains("electron run"));
    let out = scratch("electron-example");
    run(&ex, &out, &["--histories", "40"]);
    assert!(!out.join("summary.json").exists(), "no ion outputs");

    let s = json(&out.join("electron_summary.json"));
    assert_eq!(s["format"]["name"], "lindhard-electron-summary");
    assert_eq!(s["software"]["version"], lindhard::VERSION);
    assert_eq!(s["input"]["run"]["histories"], 40, "override echoed");
    assert!(s["input"]["run"].get("threads").is_none());
    // The echoed input is complete: it deserializes and resolves (data paths
    // against the example's directory).
    let echo: lindhard::input::electron::ElectronInput =
        serde_json::from_value(s["input"].clone()).unwrap();
    assert_eq!(echo.run.histories, 40);
    echo.resolve_in(&examples_dir().join("electron")).unwrap();
    assert!(
        echo.electron.tables.max_energy_ev.is_some(),
        "defaults filled"
    );

    // Every model choice and every data provenance is in the header.
    let p = &s["physics"];
    let models = p["models"].as_array().unwrap();
    for name in [
        "thomas-fermi-yukawa",
        "penn-single-pole",
        "kieft-bosch",
        "step-barrier",
    ] {
        assert!(models.iter().any(|m| m["name"] == name), "{name}");
    }
    let mat = &p["materials"][0];
    assert!(mat["optical_elf"]["provenance"]
        .as_str()
        .unwrap()
        .contains("synthetic"));
    assert_eq!(mat["optical_elf"]["sha256"].as_str().unwrap().len(), 64);
    assert!(mat["band"]["provenance"]
        .as_str()
        .unwrap()
        .contains("SYNTHETIC"));
    assert!(mat["elastic_table"]["model"]
        .as_str()
        .unwrap()
        .contains("STAND-IN"));
    assert_eq!(p["transport"]["n_histories"], 40);
    assert_eq!(p["transport"]["chunk_size"], 16);

    // Results: fates add up, the energy balance closes, yields agree.
    let r = &s["results"];
    assert_eq!(r["histories"], 40);
    let fates: u64 = r["fates"]
        .as_object()
        .unwrap()
        .values()
        .map(|v| v.as_u64().unwrap())
        .sum();
    assert_eq!(fates, 40);
    // Event-cap diagnostics: counts of tracks and histories, present even
    // when nothing was capped, and consistent with the primaries' caps.
    let caps = &r["event_caps"];
    let tracks = caps["secondary_tracks"].as_u64().unwrap();
    let affected = caps["affected_histories"].as_u64().unwrap();
    let capped = r["fates"]["event_capped"].as_u64().unwrap();
    assert!(affected >= capped && affected <= 40);
    assert!(affected <= capped + tracks);
    assert!(r["budget"]["relative_imbalance"].as_f64().unwrap() < 1e-9);
    let front = &r["front"];
    let eta = r["yields"]["backscatter_eta"].as_f64().unwrap();
    assert!((eta - front["fast"]["count"].as_f64().unwrap() / 40.0).abs() < 1e-12);

    // Table coverage: one entry per layer, the bounds of the tables the
    // layer used, and as many elastic as inelastic rate evaluations.
    let cov = r["table_coverage"].as_array().unwrap();
    assert_eq!(cov.len(), p["target"].as_array().unwrap().len());
    for (i, l) in cov.iter().enumerate() {
        assert_eq!(l["layer"], i);
        let total = |ch: &str| {
            ["below", "within", "above"]
                .iter()
                .map(|k| l[ch][k].as_u64().unwrap())
                .sum::<u64>()
        };
        assert!(total("elastic") > 0);
        assert_eq!(total("elastic"), total("inelastic"));
        for ch in ["elastic", "inelastic"] {
            let t = &mat[format!("{ch}_table")];
            assert_eq!(l[ch]["energy_min_ev"], t["energy_min_ev"], "{ch}");
            assert_eq!(l[ch]["energy_max_ev"], t["energy_max_ev"], "{ch}");
        }
    }

    // CSV files against the summary.
    let csv = |key: &str| {
        let name = s["files"][key].as_str().unwrap();
        std::fs::read_to_string(out.join(name)).unwrap()
    };
    let spectra = csv("escape_spectra");
    for face in ["front", "back"] {
        let n = r[face]["count"].as_f64().unwrap();
        assert_eq!(csv_sum(&spectra, &format!("{face},energy_ev,all,"), 5), n);
        for class in ["slow", "fast"] {
            assert_eq!(
                csv_sum(&spectra, &format!("{face},polar_deg,{class},"), 5),
                r[face][class]["count"].as_f64().unwrap(),
                "{face} {class}"
            );
        }
    }
    let cyl = csv("deposition_cylindrical");
    let inside = r["deposition"]["cylindrical"]["inside_ev"]
        .as_f64()
        .unwrap();
    assert!((csv_sum(&cyl, "", 6) / inside - 1.0).abs() < 1e-9);
    assert!(s["files"]["deposition_cartesian"].is_null());
    // The channel columns add up to the total column, and the damage block
    // agrees with the budget.
    let split = csv_sum(&cyl, "", 8) + csv_sum(&cyl, "", 9);
    assert!((split / csv_sum(&cyl, "", 6) - 1.0).abs() < 1e-12);
    let dmg = &r["damage"];
    assert_eq!(dmg["residual_channel"], "ionisation");
    let layer = &dmg["layers"][0];
    let (ion, lat) = (
        layer["ionisation_ev"].as_f64().unwrap(),
        layer["lattice_ev"].as_f64().unwrap(),
    );
    let dep = r["budget"]["deposited_ev"].as_f64().unwrap();
    assert!(((ion + lat) / dep - 1.0).abs() < 1e-12);
    // No `e_pair` in the example: ionisation energy only, no pair count. Si
    // has no default `E_d`, so the knock-on report says "not set".
    assert!(layer.get("pairs_per_primary").is_none() && dmg.get("pairs_per_primary").is_none());
    let k = &layer["knock_on"][0];
    assert_eq!(k["element"], "Si");
    assert_eq!(k["e_d_ev"], "not set");
    assert_eq!(k["can_displace"], "not set");
    assert!(k["t_max_ev"].as_f64().unwrap() > 0.0);
    assert!(s["files"]["charge_cartesian"].is_null());

    // Charge: the integer balance closes, and the CSV and the summary agree.
    let ch = &r["charge"];
    assert_eq!(ch["imbalance"], 0);
    assert_eq!(ch["incident"], r["histories"]);
    let esc = |f: &str| ch[f]["primary"].as_u64().unwrap() + ch[f]["secondary"].as_u64().unwrap();
    let (stopped, created) = ["stopped_primary", "stopped_secondary"]
        .iter()
        .zip(["created_by_primary", "created_by_secondary"])
        .fold((0, 0), |(s, c), (a, b)| {
            (
                s + ch["total"][*a].as_u64().unwrap(),
                c + ch["total"][b].as_u64().unwrap(),
            )
        });
    assert_eq!(
        r["histories"].as_u64().unwrap() + created,
        stopped + esc("escaped_front") + esc("escaped_back")
    );
    let cc = csv("charge_cylindrical");
    let cells = &ch["cylindrical"]["cells"];
    let col = |i| csv_sum(&cc, "", i) as u64;
    assert_eq!(
        col(6)
            + col(7)
            + cells["outside"]["stopped_primary"].as_u64().unwrap()
            + cells["outside"]["stopped_secondary"].as_u64().unwrap(),
        stopped
    );
    assert_eq!(col(6) + col(7), cells["inside_stopped"].as_u64().unwrap());
    assert_eq!(col(8) + col(9), cells["inside_created"].as_u64().unwrap());
    let tables = csv("tables");
    let n_grid = mat["inelastic_table"]["energies"].as_u64().unwrap() as usize;
    assert_eq!(tables.lines().count(), 1 + n_grid);
}

/// The gallery's layered electron example (a resist layer on Si, synthetic
/// data) checks, runs, and deposits energy in both layers.
#[test]
fn electron_resist_on_si_example_checks_and_runs() {
    let ex = examples_dir().join("electron/e_10keV_resist_on_si.toml");
    let o = lindhard(&["check", ex.to_str().unwrap()]);
    ok(&o);
    assert!(String::from_utf8_lossy(&o.stdout).contains("electron run"));
    let out = scratch("electron-resist-on-si");
    run(&ex, &out, &["--histories", "20"]);

    let s = json(&out.join("electron_summary.json"));
    assert_eq!(s["results"]["histories"], 20);
    let echo: lindhard::input::electron::ElectronInput =
        serde_json::from_value(s["input"].clone()).unwrap();
    echo.resolve_in(&examples_dir().join("electron")).unwrap();
    let r = &s["results"];
    assert!(r["budget"]["relative_imbalance"].as_f64().unwrap().abs() < 1e-9);
    let layers = r["deposition"]["per_layer_ev"].as_array().unwrap();
    assert_eq!(layers.len(), 2, "resist layer and Si substrate");
    assert!(layers.iter().all(|e| e.as_f64().unwrap() > 0.0));
    // Both materials say their data are synthetic.
    let mats = s["physics"]["materials"].as_array().unwrap();
    assert_eq!(mats.len(), 2);
    for m in mats {
        let prov = m["optical_elf"]["provenance"].as_str().unwrap();
        assert!(prov.contains("not physical data"), "{prov}");
    }
}

/// The `[[target.solids]]` electron example (a patterned resist on Si,
/// #1049) checks, naming its regions, runs on the CSG scene with the energy
/// balance closed and the regions where a stack has layers, and is
/// byte-identical at 1, 2 and 8 threads.
#[test]
fn electron_solids_example_checks_runs_and_is_byte_identical_across_thread_counts() {
    let ex = examples_dir().join("electron/e_10keV_si_masked.toml");
    let o = lindhard(&["check", ex.to_str().unwrap()]);
    ok(&o);
    let stdout = String::from_utf8_lossy(&o.stdout);
    assert!(stdout.contains("electron run"));
    assert!(stdout.contains("solid 0: Resist, x 0 to 40 nm"), "{stdout}");
    assert!(stdout.contains("solid 1: Si, x 0 to 3000 nm"), "{stdout}");

    let mut outs = Vec::new();
    for threads in ["1", "2", "8"] {
        let out = scratch(&format!("electron-solids-det-{threads}"));
        run(&ex, &out, &["--histories", "96", "--threads", threads]);
        outs.push(out);
    }
    for o in &outs[1..] {
        assert_runs_match(
            &outs[0],
            o,
            "electron_summary.json",
            &[
                "electron_escape_spectra.csv",
                "electron_deposition_cartesian.csv",
                "electron_charge_cartesian.csv",
                "electron_tables.csv",
            ],
        );
    }
    assert_eq!(
        json(&outs[0].join("electron_summary.json"))["run"]["threads"],
        1
    );
    assert_eq!(
        json(&outs[2].join("electron_summary.json"))["run"]["threads"],
        8
    );

    let s = json(&outs[0].join("electron_summary.json"));
    assert_eq!(s["results"]["histories"], 96);
    let echo: lindhard::input::electron::ElectronInput =
        serde_json::from_value(s["input"].clone()).unwrap();
    echo.resolve_in(&examples_dir().join("electron")).unwrap();

    // The target names the two regions (the solids, in listing order) where
    // a stack names its layers; the per-layer reports are per region.
    let target = s["physics"]["target"].as_array().unwrap();
    assert_eq!(target.len(), 2);
    assert_eq!(target[0]["source"], "Resist");
    assert_eq!(target[0]["front_nm"], 0.0);
    assert_eq!(target[0]["back_nm"], 40.0);
    assert_eq!(target[1]["source"], "Si");
    let r = &s["results"];
    assert_eq!(r["deposition"]["per_layer_ev"].as_array().unwrap().len(), 2);
    let damage = r["damage"]["layers"].as_array().unwrap();
    assert_eq!(damage.len(), 2);
    assert_eq!(damage[0]["material"], "Resist");
    assert_eq!(damage[1]["material"], "Si");
    assert_eq!(r["table_coverage"].as_array().unwrap().len(), 2);

    // The scene is wide enough: no side escape, and the budget closes.
    assert_eq!(r["fates"]["escaped_side"], 0);
    assert_eq!(r["budget"]["escaped_side_ev"], 0.0);
    assert!(r["budget"]["relative_imbalance"].as_f64().unwrap().abs() < 1e-9);
    // Both regions hold energy, and the cells of the Cartesian grid sum to
    // its `inside_ev`.
    for e in r["deposition"]["per_layer_ev"].as_array().unwrap() {
        assert!(e.as_f64().unwrap() > 0.0);
    }
    let cart =
        std::fs::read_to_string(outs[0].join(s["files"]["deposition_cartesian"].as_str().unwrap()))
            .unwrap();
    let inside = r["deposition"]["cartesian"]["inside_ev"].as_f64().unwrap();
    assert!((csv_sum(&cart, "", 9) / inside - 1.0).abs() < 1e-9);
    // 20 depth, 40 lateral and 1 bin along z.
    assert_eq!(cart.lines().count(), 1 + 20 * 40);
    assert!(s["files"]["deposition_cylindrical"].is_null());
    assert!(s["files"]["depth_dose"].is_null());
    assert!(s["files"]["interface_transmission"].is_null());
}

/// `[[target.solids]]` together with a substrate, or with the step barrier,
/// is refused at `check` naming the key, and `run` writes nothing.
#[test]
fn electron_solids_refuse_a_substrate_and_the_step_barrier_naming_the_key() {
    let ex = examples_dir().join("electron/e_10keV_si_masked.toml");
    let text = std::fs::read_to_string(&ex).unwrap();
    let dir = scratch("electron-solids-refused");
    std::fs::copy(
        examples_dir().join("electron/synthetic_plasmon_elf.toml"),
        dir.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    let resist = "[[target.solids]]\nshape = \"cuboid\"\nmaterial = \"Resist\"";
    let cases = [
        (
            "substrate",
            text.replace(resist, &format!("[target]\nsubstrate = \"Si\"\n\n{resist}")),
            "target.solids",
        ),
        (
            "barrier",
            text.replace("boundary = \"transparent\"", "boundary = \"step-barrier\""),
            "electron.transport.boundary",
        ),
        (
            "dose",
            text.replace(
                "[electron.tally.cartesian]",
                "[electron.tally.dose]\ntransmission = true\n\n[electron.tally.cartesian]",
            ),
            "electron.tally.dose",
        ),
        (
            "exposure",
            format!(
                r#"{text}
[electron.tally.exposure]
lambda = 5.0
beam = {{ model = "rectangle", width_y_nm = 240.0, width_z_nm = 240.0 }}
[[electron.tally.exposure.volumes]]
name = "offset"
shape = "box"
offset_y_nm = 100.0
half_y_nm = 40.0
half_z_nm = 40.0
depth_lo_nm = 0.0
depth_hi_nm = 5.0
"#
            ),
            "electron.tally.exposure",
        ),
    ];
    for (name, text, key) in cases {
        let input = dir.join(format!("{name}.toml"));
        std::fs::write(&input, text).unwrap();
        let e = refused(&dir, &input);
        assert!(e.contains(key), "{name}: {e}");
    }
}

#[test]
fn electron_output_is_byte_identical_across_thread_counts() {
    // 80 histories are five chunks of 16, so the threads really interleave.
    let ex = electron_example();
    let mut outs = Vec::new();
    for threads in ["1", "4"] {
        let out = scratch(&format!("electron-det-{threads}"));
        run(&ex, &out, &["--histories", "80", "--threads", threads]);
        outs.push(out);
    }
    assert_runs_match(
        &outs[0],
        &outs[1],
        "electron_summary.json",
        &[
            "electron_escape_spectra.csv",
            "electron_deposition_cylindrical.csv",
            "electron_tables.csv",
        ],
    );
    assert_eq!(
        json(&outs[0].join("electron_summary.json"))["run"]["threads"],
        1
    );
    assert_eq!(
        json(&outs[1].join("electron_summary.json"))["run"]["threads"],
        4
    );
}

#[test]
fn electron_data_without_provenance_is_refused() {
    let dir = scratch("electron-noprov");
    let elf = std::fs::read_to_string(examples_dir().join("electron/synthetic_plasmon_elf.toml"))
        .unwrap();
    let stripped: String = elf
        .lines()
        .filter(|l| !l.starts_with("provenance"))
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(dir.join("synthetic_plasmon_elf.toml"), stripped).unwrap();
    let input = dir.join("input.toml");
    std::fs::copy(electron_example(), &input).unwrap();
    for cmd in ["check", "run"] {
        let mut args = vec![cmd, input.to_str().unwrap()];
        if cmd == "run" {
            args.extend(["--out", dir.to_str().unwrap()]);
        }
        let o = lindhard(&args);
        assert!(!o.status.success(), "{cmd} must refuse the ELF");
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(
            e.contains("electron.materials.Si.optical_elf") && e.contains("provenance"),
            "{e}"
        );
    }
    assert!(!dir.join("electron_summary.json").exists());

    // Band parameters without a source are refused the same way.
    std::fs::write(dir.join("synthetic_plasmon_elf.toml"), elf).unwrap();
    let text = std::fs::read_to_string(electron_example()).unwrap();
    let start = text.find("provenance = \"SYNTHETIC").unwrap();
    let end = start + text[start..].find(" }").unwrap();
    std::fs::write(
        &input,
        format!("{}provenance = \"\"{}", &text[..start], &text[end..]),
    )
    .unwrap();
    let o = lindhard(&["check", input.to_str().unwrap()]);
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("electron.materials.Si.band"), "{e}");
}

/// A scratch directory with the Si electron example as `input.toml`, its
/// ELF beside it, and `extra` appended to the input (#156).
fn inner_shell_input(name: &str, extra: &str) -> (PathBuf, PathBuf) {
    let dir = scratch(name);
    std::fs::copy(
        examples_dir().join("electron/synthetic_plasmon_elf.toml"),
        dir.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    let mut text = std::fs::read_to_string(electron_example()).unwrap();
    text.push_str(extra);
    let input = dir.join("input.toml");
    std::fs::write(&input, text).unwrap();
    (dir, input)
}

/// `check` and `run` both refuse `input`; the `check` message.
fn refused(dir: &Path, input: &Path) -> String {
    let checked = lindhard(&["check", input.to_str().unwrap()]);
    assert!(!checked.status.success(), "check must refuse");
    assert!(
        !run_raw(input, dir, &[]).status.success(),
        "run must refuse"
    );
    assert!(!dir.join("electron_summary.json").exists());
    String::from_utf8_lossy(&checked.stderr).into_owned()
}

const SI_K_L: &str =
    "\n[electron.materials.Si.inner_shells]\nsubshells = [\"K\", \"L1\", \"L2\", \"L3\"]\n";

/// The exported citation states the cross section the module implements: the
/// log is `ln[(1 + s)/(1 - s)]`, `s = sqrt(1 - k/T)`.
#[test]
fn bremsstrahlung_model_entry_states_the_implemented_cross_section() {
    let (dir, input) = inner_shell_input("electron-brems-model", "\n[electron.bremsstrahlung]\n");
    let out = dir.join("out");
    run(&input, &out, &["--histories", "20", "--threads", "1"]);
    let s = json(&out.join("electron_summary.json"));
    let models = s["physics"]["models"].as_array().unwrap();
    let entry = models
        .iter()
        .find(|x| x["name"] == "kramers-born")
        .expect("the generation model");
    let citation = entry["citation"].as_str().unwrap();
    assert!(
        citation.contains("(8/3) alpha Z^2 r_e^2 (mc^2/(T k)) ln[(1+sqrt(1-k/T))/(1-sqrt(1-k/T))]"),
        "{citation}"
    );
}

#[test]
fn inner_shells_run_is_recorded_deterministic_and_leaves_other_runs_alone() {
    let (dir, input) = inner_shell_input("electron-shells", SI_K_L);
    let o = lindhard(&["check", input.to_str().unwrap()]);
    ok(&o);
    let mut sums = Vec::new();
    for threads in ["1", "2"] {
        let out = dir.join(format!("t{threads}"));
        run(&input, &out, &["--histories", "48", "--threads", threads]);
        sums.push(std::fs::read_to_string(out.join("electron_summary.json")).unwrap());
    }
    assert_eq!(deterministic_part(&sums[0]), deterministic_part(&sums[1]));
    let s: serde_json::Value = serde_json::from_str(&sums[0]).unwrap();
    let m = &s["physics"]["materials"][0]["inner_shells"];
    assert_eq!(m["subshells"], serde_json::json!(["K", "L1", "L2", "L3"]));
    assert_eq!(m["binding_source"], "embedded EADL2017");
    assert!(m.get("binding_file").is_none());
    assert!(m["binding_provenance"].as_str().unwrap().contains("EADL"));
    let models = s["physics"]["models"].as_array().unwrap();
    assert!(
        models.iter().any(|x| x["role"] == "inner-shell ionisation"
            && x["citation"].as_str().unwrap().contains("de Vera")),
        "{models:?}"
    );
    // The layer metadata of the run lists the channels.
    let layer = &s["physics"]["transport"]["layers"][0];
    assert!(
        layer.to_string().contains("inner_shells"),
        "no inner-shell metadata: {layer}"
    );

    // Without the table: no key anywhere in the physics block, and the
    // results differ from a run with the channels.
    let plain = dir.join("plain");
    run(
        &electron_example(),
        &plain,
        &["--histories", "48", "--threads", "1"],
    );
    let p = json(&plain.join("electron_summary.json"));
    assert!(p["physics"]["materials"][0].get("inner_shells").is_none());
    assert!(!p["physics"]["models"]
        .to_string()
        .contains("inner-shell ionisation"));
    assert_ne!(p["results"], s["results"]);
}

#[test]
fn inner_shells_binding_override_equal_to_the_embedded_table_gives_the_same_run() {
    use lindhard::electron::data::SubshellBindingTable;
    let (dir, input) = inner_shell_input("electron-shells-override", SI_K_L);
    std::fs::write(
        dir.join("binding.toml"),
        SubshellBindingTable::eadl2017().to_toml_string().unwrap(),
    )
    .unwrap();
    let with_file = dir.join("with_binding.toml");
    std::fs::write(
        &with_file,
        std::fs::read_to_string(&input)
            .unwrap()
            .replace(SI_K_L, &format!("{SI_K_L}binding = \"binding.toml\"\n")),
    )
    .unwrap();
    let (a, b) = (dir.join("a"), dir.join("b"));
    run(&input, &a, &["--histories", "32", "--threads", "2"]);
    run(&with_file, &b, &["--histories", "32", "--threads", "2"]);
    let (sa, sb) = (
        json(&a.join("electron_summary.json")),
        json(&b.join("electron_summary.json")),
    );
    assert_eq!(sa["results"], sb["results"]);
    assert_eq!(sa["physics"]["transport"], sb["physics"]["transport"]);
    let i = &sb["physics"]["materials"][0]["inner_shells"];
    assert_eq!(i["binding_source"], "file");
    assert_eq!(i["binding_file"]["path"], "binding.toml");
    assert_eq!(i["binding_file"]["sha256"].as_str().unwrap().len(), 64);
}

#[test]
fn inner_shells_binding_without_provenance_or_coverage_is_refused() {
    use lindhard::electron::data::{AtomBindings, ShellBinding, Subshell, SubshellBindingTable};
    let with_binding = format!("{SI_K_L}binding = \"binding.toml\"\n");

    // No provenance.
    let (dir, input) = inner_shell_input("electron-shells-noprov", &with_binding);
    let stripped: String = SubshellBindingTable::eadl2017()
        .to_toml_string()
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("provenance"))
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(dir.join("binding.toml"), stripped).unwrap();
    let e = refused(&dir, &input);
    assert!(
        e.contains("electron.materials.Si.inner_shells.binding") && e.contains("provenance"),
        "{e}"
    );

    // A table without the material's element.
    let sub = |d| Subshell::new(d).unwrap();
    let h = AtomBindings::new(1, vec![ShellBinding::new(sub(1), 13.6, 1.0).unwrap()]).unwrap();
    let table = SubshellBindingTable::new("synthetic test table", vec![h]).unwrap();
    let (dir, input) = inner_shell_input("electron-shells-noelement", &with_binding);
    std::fs::write(dir.join("binding.toml"), table.to_toml_string().unwrap()).unwrap();
    let e = refused(&dir, &input);
    assert!(
        e.contains("electron.materials.Si.inner_shells.binding") && e.contains("Si"),
        "{e}"
    );

    // Si without its L1 shell, asked for L1.
    let shell = |d, b, n| ShellBinding::new(sub(d), b, n).unwrap();
    let si = AtomBindings::new(
        14,
        vec![
            shell(1, 1839.0, 2.0),
            shell(3, 99.8, 2.0),
            shell(4, 99.2, 4.0),
            shell(5, 13.0, 2.0),
            shell(6, 8.0, 2.0),
            shell(7, 8.0, 2.0),
        ],
    )
    .unwrap();
    let table = SubshellBindingTable::new("synthetic test table", vec![si]).unwrap();
    let (dir, input) = inner_shell_input(
        "electron-shells-nosubshell",
        "\n[electron.materials.Si.inner_shells]\nsubshells = [\"K\", \"L1\"]\nbinding = \"binding.toml\"\n",
    );
    std::fs::write(dir.join("binding.toml"), table.to_toml_string().unwrap()).unwrap();
    let e = refused(&dir, &input);
    assert!(
        e.contains("electron.materials.Si.inner_shells.subshells") && e.contains("L1"),
        "{e}"
    );
}

#[test]
fn inner_shells_bad_subshells_and_model_are_refused_naming_the_field() {
    let cases = [
        ("m", "subshells = [\"M1\"]\n", "inner_shells.subshells"),
        ("bogus", "subshells = [\"Z9\"]\n", "inner_shells.subshells"),
        ("empty", "subshells = []\n", "inner_shells.subshells"),
        (
            "twice",
            "subshells = [\"K\", \"K\"]\n",
            "inner_shells.subshells",
        ),
        ("key", "subshells = [\"K\"]\nshells = 1\n", "shells"),
    ];
    for (name, body, field) in cases {
        let (dir, input) = inner_shell_input(
            &format!("electron-shells-bad-{name}"),
            &format!("\n[electron.materials.Si.inner_shells]\n{body}"),
        );
        let e = refused(&dir, &input);
        assert!(e.contains(field), "{name}: {e}");
    }
    // Shell channels are single-pole only.
    let (dir, input) = inner_shell_input("electron-shells-bad-model", SI_K_L);
    let text = std::fs::read_to_string(&input)
        .unwrap()
        .replace("penn-single-pole", "penn-full");
    std::fs::write(&input, text).unwrap();
    let e = refused(&dir, &input);
    assert!(e.contains("electron.materials.Si.inner_shells"), "{e}");
}

#[test]
fn tuning_none_is_bit_identical_and_unknown_sets_are_rejected() {
    // `tuning = "none"` is the default: same physical output, same echo, and
    // no `physics.tuning` block.
    let text = std::fs::read_to_string(examples_dir().join("ar_1keV_cu.toml")).unwrap();
    let tuned = text.replace("[physics]", "[physics]\ntuning = \"none\"");
    assert_ne!(text, tuned, "example has a [physics] table");
    let mut summaries = Vec::new();
    for (name, body) in [("plain", &text), ("none", &tuned)] {
        let dir = scratch(&format!("tuning-{name}"));
        let input = dir.join("input.toml");
        std::fs::write(&input, body).unwrap();
        run(&input, &dir, &["--ions", "100", "--threads", "2"]);
        summaries.push(std::fs::read_to_string(dir.join("summary.json")).unwrap());
        assert!(json(&dir.join("summary.json"))["physics"]
            .get("tuning")
            .is_none());
    }
    assert_eq!(
        deterministic_part(&summaries[0]),
        deterministic_part(&summaries[1])
    );

    // A name the registry does not know is rejected.
    let e = fails(
        "unknown-tuning",
        &GOOD.replace("[physics]", "[physics]\ntuning = \"made-up\""),
    );
    assert!(e.contains("physics.tuning") && e.contains("made-up"), "{e}");
}

#[test]
fn shipped_tuning_set_is_deterministic_and_equals_an_explicit_override() {
    // The shipped pilot set on the Ar -> Cu example: identical physical output
    // on 1, 2 and 8 threads; the same results as an untuned run with the
    // effective E_s given explicitly (the set multiplies the resolved E_s once
    // and changes nothing else); and the metadata in summary.json.
    let set = lindhard::input::ES_SPUTTER_AR_V1;
    let text = std::fs::read_to_string(examples_dir().join("ar_1keV_cu.toml")).unwrap();
    let tuned = replaced(
        &text,
        "[physics]",
        &format!("[physics]\ntuning = \"{}\"", set.name),
    );
    let mut outs = Vec::new();
    for threads in ["1", "2", "8"] {
        let dir = scratch(&format!("tuning-set-{threads}"));
        let input = dir.join("input.toml");
        std::fs::write(&input, &tuned).unwrap();
        run(&input, &dir, &["--ions", "300", "--threads", threads]);
        outs.push(dir);
    }
    for o in &outs[1..] {
        assert_runs_match(
            &outs[0],
            o,
            "summary.json",
            &["depth_profile.csv", "ions.csv", "escape_spectra.csv"],
        );
    }
    let s = json(&outs[0].join("summary.json"));
    let t = &s["physics"]["tuning"];
    assert_eq!(t["set"], set.name);
    assert_eq!(t["version"], set.version);
    assert_eq!(t["quantity"], "surface-binding-energy");
    let c = &t["components"][0];
    let k = set.e_s_factors.iter().find(|p| p.0 == "Cu").unwrap().1;
    assert_eq!(c["element"], "Cu");
    assert_eq!(c["factor"].as_f64().unwrap(), k);
    let original = c["e_s_original_ev"].as_f64().unwrap();
    // summary.json rounds floats when written, so compare within that; the
    // explicit run below uses the unrounded product the engine applies.
    let effective = original * k;
    let reported = c["e_s_effective_ev"].as_f64().unwrap();
    assert!(
        (reported - effective).abs() < 1e-9 * effective,
        "{reported} vs {effective}"
    );
    assert_eq!(s["input"]["physics"]["tuning"], set.name);

    // The same run untuned, with E_s = the effective value set explicitly.
    // Its summary is allowed to differ (it echoes the explicit E_s, not a
    // tuning block); only its physical CSVs must match.
    let explicit = format!("{text}\n[physics.energies.Cu]\ne_s_ev = {effective:?}\n");
    let dir = scratch("tuning-set-explicit");
    let input = dir.join("input.toml");
    std::fs::write(&input, explicit).unwrap();
    run(&input, &dir, &["--ions", "300", "--threads", "2"]);
    let e = json(&dir.join("summary.json"));
    assert!(e["physics"].get("tuning").is_none());
    assert_eq!(s["results"], e["results"]);
    for f in ["depth_profile.csv", "ions.csv", "escape_spectra.csv"] {
        let x = std::fs::read_to_string(dir.join(f)).unwrap();
        assert_eq!(std::fs::read_to_string(outs[0].join(f)).unwrap(), x, "{f}");
    }

    // Other beams and unlisted elements are rejected.
    let e = fails(
        "tuning-other-ion",
        &replaced(&tuned, "ion = \"Ar\"", "ion = \"Xe\""),
    );
    assert!(
        e.contains("physics.tuning") && e.contains("beam ion"),
        "{e}"
    );
    let e = fails(
        "tuning-other-target",
        &replaced(&tuned, "substrate = \"Cu\"", "substrate = \"Ni\""),
    );
    assert!(
        e.contains("physics.tuning") && e.contains("no factor for Ni"),
        "{e}"
    );
}

/// Rewrites `text` with `from` replaced by `to`, asserting it was present.
fn replaced(text: &str, from: &str, to: &str) -> String {
    assert!(text.contains(from), "{from:?} not in input");
    text.replacen(from, to, 1)
}

fn sentinel(out: &Path) -> PathBuf {
    let p = out.join("user_notes.txt");
    std::fs::write(&p, "keep").unwrap();
    p
}

#[test]
fn rerun_removes_stale_per_ion_csv_and_keeps_unrelated_files() {
    let dir = scratch("reuse-ions");
    let out = dir.join("out");
    let mk = |per_ion: bool| {
        let input = dir.join(format!("in-{per_ion}.toml"));
        std::fs::write(&input, format!("{GOOD}\n[tally]\nper_ion = {per_ion}\n")).unwrap();
        input
    };
    run(&mk(true), &out, &["--ions", "50"]);
    let note = sentinel(&out);
    let ions = out.join("ions.csv");
    assert!(ions.exists());
    run(&mk(false), &out, &["--ions", "50"]);
    assert!(!ions.exists(), "stale ions.csv survived");
    assert!(json(&out.join("summary.json"))["files"]["ions"].is_null());
    assert!(note.exists());
    // A missing optional file is harmless on a further disabled rerun.
    run(&mk(false), &out, &["--ions", "50"]);
    assert!(note.exists());
    run(&mk(true), &out, &["--ions", "50"]);
    let text = std::fs::read_to_string(&ions).unwrap();
    assert_eq!(text.lines().count(), 51);
    assert!(!json(&out.join("summary.json"))["files"]["ions"].is_null());
    assert!(note.exists());
}

#[test]
fn rerun_removes_stale_electron_deposition_csvs() {
    let dir = scratch("reuse-electron");
    let out = dir.join("out");
    let ex_dir = electron_example().parent().unwrap().to_path_buf();
    let src = std::fs::read_to_string(electron_example()).unwrap();
    let src = replaced(
        &src,
        "\"synthetic_plasmon_elf.toml\"",
        &format!("{:?}", ex_dir.join("synthetic_plasmon_elf.toml")),
    );
    let cyl = "[electron.tally.cylindrical]\nr = { lo_nm = 0.0, hi_nm = 1000.0, bins = 20 }\n\
               depth = { lo_nm = 0.0, hi_nm = 2000.0, bins = 40 }\n";
    let cart = "[electron.tally.cartesian]\nx = { lo_nm = 0.0, hi_nm = 2000.0, bins = 4 }\n\
                y = { lo_nm = -500.0, hi_nm = 500.0, bins = 2 }\n\
                z = { lo_nm = -500.0, hi_nm = 500.0, bins = 2 }\n";
    let without = replaced(&src, cyl, "");
    let input = |name: &str, with_cyl: bool, with_cart: bool| {
        let mut t = without.clone();
        if with_cyl {
            t = replaced(&t, "[target]", &format!("{cyl}\n[target]"));
        }
        if with_cart {
            t = replaced(&t, "[target]", &format!("{cart}\n[target]"));
        }
        let p = dir.join(format!("{name}.toml"));
        std::fs::write(&p, t).unwrap();
        p
    };
    let both = input("both", true, true);
    let only_cyl = input("cyl", true, false);
    let only_cart = input("cart", false, true);
    let none = input("none", false, false);
    let cy = out.join("electron_deposition_cylindrical.csv");
    let ca = out.join("electron_deposition_cartesian.csv");
    let (qy, qa) = (
        out.join("electron_charge_cylindrical.csv"),
        out.join("electron_charge_cartesian.csv"),
    );
    let summary = out.join("electron_summary.json");
    let args = ["--histories", "32"];
    let steps: [(&Path, bool, bool); 6] = [
        (&both, true, true),
        (&only_cyl, true, false),
        (&only_cart, false, true),
        (&none, false, false),
        (&none, false, false),
        (&both, true, true),
    ];
    let mut note = None;
    for (inp, want_cyl, want_cart) in steps {
        run(inp, &out, &args);
        let note = note.get_or_insert_with(|| sentinel(&out));
        assert_eq!(cy.exists(), want_cyl, "cylindrical for {inp:?}");
        assert_eq!(ca.exists(), want_cart, "cartesian for {inp:?}");
        assert_eq!(qy.exists(), want_cyl, "charge cylindrical for {inp:?}");
        assert_eq!(qa.exists(), want_cart, "charge cartesian for {inp:?}");
        let s = json(&summary);
        assert_eq!(!s["files"]["deposition_cylindrical"].is_null(), want_cyl);
        assert_eq!(!s["files"]["deposition_cartesian"].is_null(), want_cart);
        assert!(note.exists());
    }
}

#[test]
fn stale_file_that_cannot_be_removed_is_a_contextual_error() {
    let dir = scratch("reuse-undeletable");
    let out = dir.join("out");
    let input = dir.join("in.toml");
    std::fs::write(&input, format!("{GOOD}\n[tally]\nper_ion = false\n")).unwrap();
    // A directory under the reserved name cannot be removed as a file.
    std::fs::create_dir_all(out.join("ions.csv")).unwrap();
    let o = lindhard(&[
        "run",
        input.to_str().unwrap(),
        "--out",
        out.to_str().unwrap(),
        "--ions",
        "20",
    ]);
    assert!(!o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("removing stale") && err.contains("ions.csv"),
        "{err}"
    );
}

/// Minimal RFC 4180 parser: records of fields, quoted fields may contain
/// commas, CR, LF and doubled quotes.
fn parse_csv(text: &str) -> Vec<Vec<String>> {
    let (mut rows, mut row, mut f) = (Vec::new(), Vec::new(), String::new());
    let (mut quoted, mut chars) = (false, text.chars().peekable());
    while let Some(c) = chars.next() {
        match (quoted, c) {
            (true, '"') if chars.peek() == Some(&'"') => {
                chars.next();
                f.push('"');
            }
            (true, '"') => quoted = false,
            (true, _) => f.push(c),
            (false, '"') => quoted = true,
            (false, ',') => row.push(std::mem::take(&mut f)),
            (false, '\n') => {
                row.push(std::mem::take(&mut f));
                rows.push(std::mem::take(&mut row));
            }
            (false, _) => f.push(c),
        }
    }
    assert!(!quoted, "unterminated quoted field");
    assert!(f.is_empty() && row.is_empty(), "missing final newline");
    rows
}

#[test]
fn electron_tables_csv_encodes_material_names() {
    let dir = scratch("electron-csv-names");
    let src = std::fs::read_to_string(electron_example()).unwrap();
    std::fs::copy(
        examples_dir().join("electron/synthetic_plasmon_elf.toml"),
        dir.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    // Two quoted TOML keys: a comma, and commas with embedded quotes. (Line
    // breaks are rejected by the material-identity check, so they cannot
    // reach the table; the encoder's unit test covers them.)
    let film = "Si,film";
    let sub = "Si \"q\", \"\"r\"\"";
    let mat = |name: &str| {
        let m = "[electron.materials.Si]";
        let body = src.split(m).nth(1).unwrap();
        let body = body.split("\n\n").next().unwrap();
        let key = name.replace('\\', "\\\\").replace('"', "\\\"");
        let key = key.replace('\r', "\\r").replace('\n', "\\n");
        format!("[electron.materials.\"{key}\"]{body}\n\n")
    };
    let key = |name: &str| {
        let k = name.replace('"', "\\\"").replace('\r', "\\r");
        k.replace('\n', "\\n")
    };
    let head = src.split("[electron.materials.Si]").next().unwrap();
    let tail = src.split("[electron.tally]").nth(1).unwrap();
    let tail = tail.split("[target]").next().unwrap();
    let text = format!(
        "{head}{}{}[electron.tally]{tail}\n\
         [materials.\"{}\"]\ndensity_g_cm3 = 2.33\nelements = [{{ symbol = \"Si\", atom_fraction = 1.0 }}]\n\n\
         [materials.\"{}\"]\ndensity_g_cm3 = 2.33\nelements = [{{ symbol = \"Si\", atom_fraction = 1.0 }}]\n\n\
         [target]\nsubstrate = \"{}\"\n\n[[target.layers]]\nmaterial = \"{}\"\nthickness_nm = 20.0\n\n\
         [run]\nhistories = 10\nseed = 1\n",
        mat(film),
        mat(sub),
        key(film),
        key(sub),
        key(sub),
        key(film),
    );
    let input = dir.join("in.toml");
    std::fs::write(&input, text).unwrap();
    let out = dir.join("out");
    run(&input, &out, &[]);
    let csv = std::fs::read_to_string(out.join("electron_tables.csv")).unwrap();
    let rows = parse_csv(&csv);
    assert_eq!(rows[0].len(), 6);
    assert_eq!(rows[0][0], "material");
    let mut seen = std::collections::BTreeSet::new();
    for r in &rows[1..] {
        assert_eq!(r.len(), 6, "{r:?}");
        seen.insert(r[0].clone());
        assert!(r[1].parse::<f64>().unwrap() > 0.0);
        for c in [3, 4, 5] {
            assert!(r[c].parse::<f64>().unwrap().is_finite(), "{r:?}");
        }
        assert!(r[2].is_empty() || r[2].parse::<f64>().unwrap().is_finite());
    }
    let want: std::collections::BTreeSet<String> =
        [film, sub].iter().map(|s| s.to_string()).collect();
    assert_eq!(seen, want);
    // Both materials share the Si data, so their numeric columns agree.
    let n = (rows.len() - 1) / 2;
    for i in 1..=n {
        assert_eq!(rows[i][1..], rows[i + n][1..]);
    }
}

/// The electron example with a `[electron.tally.psf]` table appended and its
/// data files copied beside the input.
fn electron_psf_input(name: &str, psf: &str) -> (PathBuf, PathBuf) {
    let dir = scratch(name);
    let src = examples_dir().join("electron");
    for f in std::fs::read_dir(&src).unwrap() {
        let f = f.unwrap().path();
        if f.is_file() && f.extension().is_some_and(|e| e == "toml") {
            std::fs::copy(&f, dir.join(f.file_name().unwrap())).unwrap();
        }
    }
    let text = std::fs::read_to_string(electron_example()).unwrap();
    let input = dir.join("input.toml");
    std::fs::write(&input, format!("{text}\n[electron.tally.psf]\n{psf}\n")).unwrap();
    (dir, input)
}

const PSF_SLAB: &str =
    "depth_lo_nm = 0.0\ndepth_hi_nm = 300.0\nr_min_nm = 5.0\nr_max_nm = 2000.0\nbins = 12";

#[test]
fn electron_psf_writes_profile_parameters_and_summary() {
    let (dir, input) = electron_psf_input("electron-psf", PSF_SLAB);
    let out = dir.join("out");
    run(&input, &out, &["--histories", "160"]);
    let profile = std::fs::read_to_string(out.join("electron_psf_profile.csv")).unwrap();
    let params = std::fs::read_to_string(out.join("electron_psf_parameters.csv")).unwrap();
    assert!(params.starts_with("model,parameter,value,std_error\n"));
    // Central disc plus 12 log bins, and a header.
    assert_eq!(profile.lines().count(), 1 + 13);
    let s = json(&out.join("electron_summary.json"));
    assert_eq!(s["files"]["psf_profile"], "electron_psf_profile.csv");
    assert_eq!(s["files"]["psf_parameters"], "electron_psf_parameters.csv");
    let p = &s["results"]["psf"];
    assert_eq!(p["histories"], 160);
    assert_eq!(p["bins"], 13);
    assert!(s["results"]["deposition"].get("psf").is_none());
    // Totals: the profile energies plus what lies beyond r_max.
    let inside = csv_sum(&profile, "", 4);
    let total = p["total_ev"].as_f64().unwrap();
    let beyond = p["beyond_ev"].as_f64().unwrap();
    assert!(total > 0.0);
    assert!(
        ((inside + beyond) - total).abs() <= 1e-9 * total,
        "{inside} + {beyond} vs {total}"
    );
    // Echoed with defaults, and the echo resolves.
    assert_eq!(s["input"]["electron"]["tally"]["psf"]["fits"][0], "double");
    assert_eq!(
        s["input"]["electron"]["tally"]["psf"]["normalization"],
        "slab-total"
    );
    let echo: lindhard::input::electron::ElectronInput =
        serde_json::from_value(s["input"].clone()).unwrap();
    echo.resolve_in(&dir).unwrap();
    // Every requested fit is either reported or recorded as an error.
    let fits = p["fits"].as_array().unwrap().len() + p["fit_errors"].as_array().unwrap().len();
    assert_eq!(fits, 2);
    for f in p["fits"].as_array().unwrap() {
        assert!(f["converged"].is_boolean() && f["dof"].is_u64());
    }
}

#[test]
fn electron_psf_output_is_byte_identical_across_thread_counts() {
    let (dir, input) = electron_psf_input("electron-psf-det", PSF_SLAB);
    let mut outs = Vec::new();
    for threads in ["1", "4"] {
        let out = dir.join(format!("out-{threads}"));
        run(&input, &out, &["--histories", "80", "--threads", threads]);
        outs.push(out);
    }
    assert_runs_match(
        &outs[0],
        &outs[1],
        "electron_summary.json",
        &["electron_psf_profile.csv", "electron_psf_parameters.csv"],
    );
}

#[test]
fn electron_psf_fit_error_is_reported_and_does_not_abort() {
    // A slab far below anything the electrons reach: an empty profile.
    let (dir, input) = electron_psf_input(
        "electron-psf-empty",
        "depth_lo_nm = 100000.0\ndepth_hi_nm = 200000.0\nr_min_nm = 5.0\nr_max_nm = 2000.0\nbins = 12",
    );
    let out = dir.join("out");
    run(&input, &out, &["--histories", "32"]);
    let s = json(&out.join("electron_summary.json"));
    let p = &s["results"]["psf"];
    assert_eq!(p["total_ev"], 0.0);
    assert!(p["fits"].as_array().unwrap().is_empty());
    let errs = p["fit_errors"].as_array().unwrap();
    assert_eq!(errs.len(), 2);
    assert!(errs
        .iter()
        .all(|e| !e["error"].as_str().unwrap().is_empty()));
    let profile = std::fs::read_to_string(out.join("electron_psf_profile.csv")).unwrap();
    assert_eq!(profile.lines().count(), 1 + 13);
}

#[test]
fn electron_psf_input_errors_name_the_field() {
    for (name, psf, field) in [
        (
            "slab",
            "depth_lo_nm = 5.0\ndepth_hi_nm = 5.0\nr_min_nm = 5.0\nr_max_nm = 50.0\nbins = 4",
            "electron.tally.psf.depth_hi_nm",
        ),
        (
            "radii",
            "depth_lo_nm = 0.0\ndepth_hi_nm = 5.0\nr_min_nm = 50.0\nr_max_nm = 5.0\nbins = 4",
            "electron.tally.psf.r_max_nm",
        ),
        (
            "bins",
            "depth_lo_nm = 0.0\ndepth_hi_nm = 5.0\nr_min_nm = 5.0\nr_max_nm = 50.0\nbins = 0",
            "electron.tally.psf.bins",
        ),
    ] {
        let (_, input) = electron_psf_input(&format!("electron-psf-bad-{name}"), psf);
        let o = lindhard(&["check", input.to_str().unwrap()]);
        assert!(!o.status.success(), "{name}");
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(e.contains(field), "{name}: {e}");
    }
    let (_, input) = electron_psf_input(
        "electron-psf-bad-fit",
        &format!("{PSF_SLAB}\nfits = [\"quadruple\"]"),
    );
    let o = lindhard(&["check", input.to_str().unwrap()]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("quadruple"));
}

#[test]
fn rerun_removes_stale_electron_psf_csvs() {
    let (dir, with) = electron_psf_input("reuse-electron-psf", PSF_SLAB);
    let without = dir.join("without.toml");
    std::fs::write(
        &without,
        std::fs::read_to_string(electron_example()).unwrap(),
    )
    .unwrap();
    let out = dir.join("out");
    let files = ["electron_psf_profile.csv", "electron_psf_parameters.csv"];
    run(&with, &out, &["--histories", "32"]);
    let note = sentinel(&out);
    assert!(files.iter().all(|f| out.join(f).exists()));
    run(&without, &out, &["--histories", "32"]);
    assert!(files.iter().all(|f| !out.join(f).exists()));
    let s = json(&out.join("electron_summary.json"));
    assert!(s["files"]["psf_profile"].is_null() && s["files"]["psf_parameters"].is_null());
    assert!(s["results"].get("psf").is_none());
    // The existing key stays, as null, so the format version is unchanged.
    assert!(s["results"]["deposition"].get("psf").is_some());
    assert!(s["results"]["deposition"]["psf"].is_null());
    assert!(note.exists());
    run(&without, &out, &["--histories", "32"]);
    run(&with, &out, &["--histories", "32"]);
    assert!(files.iter().all(|f| out.join(f).exists()));
}

// ---- summary invalidation on rerun (#321) ------------------------------------

/// Runs `input` into `out` with the given extra args; returns the output.
fn run_raw(input: &Path, out: &Path, extra: &[&str]) -> Output {
    let mut args = vec![
        "run",
        input.to_str().unwrap(),
        "--out",
        out.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    lindhard(&args)
}

/// Replaces `out/name` (a file) with a non-empty directory.
fn obstruct(out: &Path, name: &str) {
    let p = out.join(name);
    let _ = std::fs::remove_file(&p);
    std::fs::create_dir_all(p.join("inner")).unwrap();
}

fn assert_fails_naming(o: &Output, path: &Path) {
    assert!(!o.status.success(), "expected failure");
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains(&path.display().to_string()), "{e}");
}

#[test]
fn dynamic_rerun_failure_leaves_no_old_summary() {
    let out = scratch("rerun-dynamic-composition");
    let ex = dynamic_example();
    run(&ex, &out, &["--ions", "50", "--seed", "1"]);
    let steps_before = std::fs::read_to_string(out.join("dynamic_steps.csv")).unwrap();
    assert!(out.join("dynamic_summary.json").exists());
    std::fs::write(out.join("unrelated.txt"), "keep").unwrap();
    obstruct(&out, "dynamic_composition.csv");
    let o = run_raw(&ex, &out, &["--ions", "50", "--seed", "2"]);
    assert_fails_naming(&o, &out.join("dynamic_composition.csv"));
    assert!(!out.join("dynamic_summary.json").exists());
    let steps_after = std::fs::read_to_string(out.join("dynamic_steps.csv")).unwrap();
    assert_ne!(steps_before, steps_after, "first CSV was replaced");
    assert_eq!(std::fs::read(out.join("unrelated.txt")).unwrap(), b"keep");
}

#[test]
fn undeletable_old_summary_aborts_before_any_csv_changes() {
    let out = scratch("rerun-dynamic-summary-stuck");
    let ex = dynamic_example();
    run(&ex, &out, &["--ions", "50", "--seed", "1"]);
    let steps_before = std::fs::read(out.join("dynamic_steps.csv")).unwrap();
    let comp_before = std::fs::read(out.join("dynamic_composition.csv")).unwrap();
    obstruct(&out, "dynamic_summary.json");
    let o = run_raw(&ex, &out, &["--ions", "50", "--seed", "2"]);
    assert_fails_naming(&o, &out.join("dynamic_summary.json"));
    assert_eq!(
        std::fs::read(out.join("dynamic_steps.csv")).unwrap(),
        steps_before
    );
    assert_eq!(
        std::fs::read(out.join("dynamic_composition.csv")).unwrap(),
        comp_before
    );
}

#[test]
fn ion_rerun_failures_leave_no_old_summary_and_spare_other_modes() {
    let ex = examples_dir().join("b_5keV_si.toml");
    // A required write fails, then an optional removal fails.
    for (name, file) in [
        ("rerun-ion-required", "damage_profile.csv"),
        ("rerun-ion-optional", "ions.csv"),
    ] {
        let out = scratch(name);
        run(&ex, &out, &["--ions", "50", "--seed", "1"]);
        std::fs::write(out.join("dynamic_summary.json"), "other mode").unwrap();
        std::fs::write(out.join("electron_summary.json"), "other mode").unwrap();
        std::fs::write(out.join("unrelated.txt"), "keep").unwrap();
        obstruct(&out, file);
        let o = run_raw(&ex, &out, &["--ions", "50", "--seed", "2"]);
        assert_fails_naming(&o, &out.join(file));
        assert!(!out.join("summary.json").exists(), "{file}");
        for keep in ["dynamic_summary.json", "electron_summary.json"] {
            assert_eq!(std::fs::read(out.join(keep)).unwrap(), b"other mode");
        }
        assert_eq!(std::fs::read(out.join("unrelated.txt")).unwrap(), b"keep");
    }
}

#[test]
fn electron_rerun_failures_leave_no_old_summary_and_spare_other_modes() {
    let ex = electron_example();
    for (name, file) in [
        ("rerun-electron-required", "electron_tables.csv"),
        ("rerun-electron-optional", "electron_psf_profile.csv"),
    ] {
        let out = scratch(name);
        run(&ex, &out, &["--histories", "32", "--seed", "1"]);
        assert!(out.join("electron_summary.json").exists());
        std::fs::write(out.join("summary.json"), "other mode").unwrap();
        std::fs::write(out.join("unrelated.txt"), "keep").unwrap();
        obstruct(&out, file);
        let o = run_raw(&ex, &out, &["--histories", "32", "--seed", "2"]);
        assert_fails_naming(&o, &out.join(file));
        assert!(!out.join("electron_summary.json").exists(), "{file}");
        assert_eq!(
            std::fs::read(out.join("summary.json")).unwrap(),
            b"other mode"
        );
        assert_eq!(std::fs::read(out.join("unrelated.txt")).unwrap(), b"keep");
    }
}

#[test]
fn successful_rerun_publishes_summary_without_temp_files() {
    let out = scratch("rerun-success");
    let ex = dynamic_example();
    run(&ex, &out, &["--ions", "50", "--seed", "1"]);
    run(&ex, &out, &["--ions", "50", "--seed", "2"]);
    json(&out.join("dynamic_summary.json"));
    let mut names: Vec<String> = std::fs::read_dir(&out)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(
        names,
        [
            "dynamic_composition.csv",
            "dynamic_steps.csv",
            "dynamic_summary.json"
        ]
    );
}

#[test]
fn electron_solids_score_separate_regions_with_shared_tables_and_named_bands() {
    let ex = examples_dir().join("electron/e_10keV_si_masked.toml");
    let dir = scratch("electron-solids-shared-material");
    std::fs::copy(
        ex.with_file_name("synthetic_plasmon_elf.toml"),
        dir.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    let text = std::fs::read_to_string(&ex).unwrap();
    let (head, _) = text.split_once("[materials.Resist]").unwrap();
    let mut input = head.to_owned();
    // The same chemical material and display name, with the two example bands.
    for key in ["Si", "Resist"] {
        input.push_str(&format!(
            r#"
[materials.{key}]
name = "silicon"
elements = [{{ symbol = "Si", atom_fraction = 1.0 }}]
"#
        ));
    }
    // The two edge strips share tables. Only the middle solid is irradiated.
    for (key, lo, hi) in [
        ("Si", -5000, -4000),
        ("Si", 4000, 5000),
        ("Resist", -4000, 4000),
    ] {
        input.push_str(&format!(
            r#"
[[target.solids]]
shape = "cuboid"
material = "{key}"
lo_nm = [0, {lo}, -5000]
hi_nm = [3000, {hi}, 5000]
"#
        ));
    }
    input.push_str("\n[run]\nhistories = 16\nseed = 1\n");
    let path = dir.join("regions.toml");
    std::fs::write(&path, input).unwrap();
    run(&path, &dir, &[]);
    let summary = json(&dir.join("electron_summary.json"));
    let results = &summary["results"];
    let energy = results["budget"]["deposited_ev"].as_f64().unwrap();
    assert!(energy > 0.0);
    let deposits = results["deposition"]["per_layer_ev"].as_array().unwrap();
    assert_eq!(deposits.len(), 3);
    assert_eq!(
        (deposits[0].as_f64(), deposits[1].as_f64()),
        (Some(0.0), Some(0.0))
    );
    assert!((deposits[2].as_f64().unwrap() / energy - 1.0).abs() < 1e-10);
    assert_eq!(
        results["damage"]["layers"][2]["ionisation_ev"],
        results["deposition"]["per_layer_ionisation_ev"][2]
    );
    assert_eq!(results["damage"]["layers"][2]["material"], "Resist");
    let coverage = results["table_coverage"].as_array().unwrap();
    let charge = results["charge"]["per_layer"]["counts"].as_array().unwrap();
    assert_eq!((coverage.len(), charge.len()), (3, 3));
    for i in [0, 1] {
        assert_eq!(coverage[i]["elastic"]["within"], 0);
        assert_eq!(charge[i]["stopped_primary"], 0);
    }
    assert!(coverage[2]["elastic"]["within"].as_u64().unwrap() > 0);
    assert!(charge[2]["stopped_primary"].as_u64().unwrap() > 0);
    let layers = summary["physics"]["transport"]["layers"]
        .as_array()
        .unwrap();
    assert_eq!(layers.len(), 3);
    assert_eq!(layers[0]["band_structure"], layers[1]["band_structure"]);
    assert_ne!(layers[1]["band_structure"], layers[2]["band_structure"]);
}

#[test]
fn electron_solids_report_a_missed_landing_as_a_run_error() {
    let ex = examples_dir().join("electron/e_10keV_si_masked.toml");
    let dir = scratch("electron-solids-miss");
    std::fs::copy(
        ex.with_file_name("synthetic_plasmon_elf.toml"),
        dir.join("synthetic_plasmon_elf.toml"),
    )
    .unwrap();
    let path = dir.join("miss.toml");
    let text = std::fs::read_to_string(ex).unwrap().replace(
        "[electron.beam]",
        "[electron.beam]\nlanding_nm = [2000.0, 0.0]",
    );
    std::fs::write(&path, text).unwrap();
    let o = run_raw(&path, &dir, &["--histories", "1"]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("beam landing point"));
    assert!(!dir.join("electron_summary.json").exists());
}
