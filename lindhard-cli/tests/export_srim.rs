//! `lindhard export-srim` through the binary: the files a real run holds are
//! written in the documented layout and the others are named in one note, the
//! export is a function of the run directory alone, a stale file is removed,
//! and what is not a completed ion run is refused with nothing written.

use std::path::Path;
use std::process::{Command, Output};

mod common;
use common::scratch;

/// B at 5 keV on a free-standing 10 nm nickel film: it backscatters,
/// transmits and sputters, and its 4 nm depth grid is shorter than the
/// projected range, so the overflow row of `depth_profile.csv` is not empty.
fn film(per_ion: bool) -> String {
    format!(
        "[beam]
ion = \"B\"
energy_ev = 5000.0
tilt_deg = 7.0

[target]
[[target.layers]]
material = \"Ni\"
thickness_nm = 10.0

[physics]
potential = \"zbl\"
stopping = \"lindhard-scharff\"
free_path = \"constant\"
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0

[physics.energies.Ni]
e_d_ev = 20.0

[run]
ions = 600
seed = 3

[tally]
depth_bin_nm = 0.5
depth_bins = 8
per_ion = {per_ion}
"
    )
}

fn run(dir: &Path, input: &str, threads: usize) -> Output {
    let toml = dir.join("input.toml");
    std::fs::write(&toml, input).unwrap();
    Command::new(env!("CARGO_BIN_EXE_lindhard"))
        .arg("run")
        .arg(&toml)
        .arg("--out")
        .arg(dir)
        .args(["--threads", &threads.to_string()])
        .output()
        .unwrap()
}

fn export(dir: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_lindhard"))
        .arg("export-srim")
        .arg(dir)
        .output()
        .unwrap()
}

fn text(o: &Output) -> String {
    format!(
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    )
}

fn summary(dir: &Path) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join("summary.json")).unwrap()).unwrap()
}

/// The rows of a kinetics file: the lines that begin with the file's letter.
fn kinetics_rows(dir: &Path, file: &str, letter: char) -> Vec<Vec<String>> {
    std::fs::read_to_string(dir.join(file))
        .unwrap()
        .lines()
        .filter(|l| l.starts_with(letter))
        .map(|l| l.split_whitespace().map(str::to_string).collect())
        .collect()
}

/// The `-.44030E-07` notation of the chapter's data rows.
fn is_e_format(field: &str) -> bool {
    let body = field.strip_prefix('-').unwrap_or(field);
    let Some((mantissa, exponent)) = body.strip_prefix('.').and_then(|m| m.split_once('E')) else {
        return false;
    };
    mantissa.len() == 5
        && mantissa.bytes().all(|b| b.is_ascii_digit())
        && exponent.len() == 3
        && matches!(exponent.as_bytes()[0], b'+' | b'-')
        && exponent[1..].bytes().all(|b| b.is_ascii_digit())
}

/// The rows of the `RANGE.TXT` table, depth in Å and the ion density in
/// atoms per Å per ion, parsed back.
fn range_rows(dir: &Path) -> Vec<(f64, f64)> {
    let text = std::fs::read_to_string(dir.join("RANGE.TXT")).unwrap();
    let table = text.split("-----------  ----------\n").nth(1).unwrap();
    table
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            assert_eq!(f.len(), 2, "{l}");
            assert!(is_e_format(f[0]) && is_e_format(f[1]), "{l}");
            (f[0].parse().unwrap(), f[1].parse().unwrap())
        })
        .collect()
}

/// Every SRIM-style file that exists in `dir`, by name.
fn srim_files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
        .filter(|n| n.to_ascii_lowercase().ends_with(".txt"))
        .collect();
    names.sort();
    names
}

/// The rows of the `IONIZ.txt` table, depth in Å and the ionization by
/// ions and by recoils in eV per Å per ion, parsed back.
fn ioniz_rows(dir: &Path) -> Vec<(f64, f64, f64)> {
    let text = std::fs::read_to_string(dir.join("IONIZ.txt")).unwrap();
    let table = text
        .split("  (Ang)        IONS         RECOILS\n----------- ----------- -----------\n")
        .nth(1)
        .unwrap();
    table
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            assert_eq!(f.len(), 3, "{l}");
            assert!(f.iter().all(|x| is_e_format(x)), "{l}");
            (
                f[0].parse().unwrap(),
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
            )
        })
        .collect()
}

/// The bin bottom in nm and ionization by ions and recoils in eV per ion
/// per nm for each finite row of `energy_split_profile.csv`.
fn split_rows(dir: &Path) -> Vec<(f64, f64, f64)> {
    std::fs::read_to_string(dir.join("energy_split_profile.csv"))
        .unwrap()
        .lines()
        .skip(1)
        .filter(|l| !l.contains("inf"))
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            assert_eq!(f.len(), 10, "{l}");
            (
                f[1].parse().unwrap(),
                f[6].parse().unwrap(),
                f[7].parse().unwrap(),
            )
        })
        .collect()
}

#[test]
fn writes_what_the_run_holds_and_names_the_rest() {
    let dir = scratch("export-film");
    assert!(run(&dir, &film(true), 2).status.success());
    let s = summary(&dir);
    let primaries = &s["results"]["primaries"];
    assert!(primaries["backscattered"].as_u64().unwrap() > 0);
    assert!(primaries["transmitted"].as_u64().unwrap() > 0);
    assert!(s["results"]["recoils"]["sputtered"].as_u64().unwrap() > 0);

    let o = export(&dir);
    assert!(o.status.success(), "{}", text(&o));
    let err = text(&o);
    assert!(
        err.contains(&format!(
            "{}: wrote RANGE.TXT, LATERAL.txt, IONIZ.txt, VACANCY.txt, BACKSCAT.txt, TRANSMIT.txt\n",
            dir.display()
        )),
        "{err}"
    );
    let note = err.split_once("note: left out").expect("one note").1;
    for file in ["PHONON.txt", "SPUTTER.txt"] {
        assert!(note.contains(&format!("{file}: not written")), "{note}");
        assert!(!dir.join(file).exists(), "{file} must not exist");
    }
    assert!(!note.contains("IONIZ.txt: not written"), "{note}");
    assert!(!note.contains("VACANCY.txt: not written"), "{note}");
    assert!(note.contains("recoil-atom columns"), "{note}");
    assert!(dir.join("LATERAL.txt").is_file());
    assert!(!note.contains("Ion Lateral Range"), "{note}");
    assert!(
        note.contains("stopped primaries lie beyond the depth grid"),
        "{note}"
    );
    assert!(
        note.contains("target atoms left through the back face"),
        "{note}"
    );

    // The kinetics files: one row per backscattered or transmitted beam
    // particle, ten fields each, Z = 5, and cos(X) negative for B and
    // positive for T, as the chapter notes (pp. 9-19 and 9-20).
    for (file, letter, key) in [
        ("BACKSCAT.txt", 'B', "backscattered"),
        ("TRANSMIT.txt", 'T', "transmitted"),
    ] {
        let text = std::fs::read_to_string(dir.join(file)).unwrap();
        assert!(text.contains(
            "=  Col.#8-10: Cosines of final trajectory.                               =\n"
        ));
        assert!(text.contains(&format!("= {file} : File of ")));
        assert!(text.ends_with('\n') && !text.contains('\r'));
        let rows = kinetics_rows(&dir, file, letter);
        assert_eq!(
            rows.len() as u64,
            primaries[key].as_u64().unwrap(),
            "{file}"
        );
        for row in &rows {
            assert_eq!(row.len(), 10, "{row:?}");
            assert_eq!(row[2], "5");
            assert!(row[3..7].iter().all(|f| is_e_format(f)), "{row:?}");
            for field in &row[7..10] {
                let body = field.strip_prefix('-').unwrap_or(field);
                assert!(
                    body.strip_prefix('.').is_some_and(|d| d.len() == 4),
                    "{row:?}"
                );
            }
        }
        if letter == 'B' {
            assert!(
                rows.iter().all(|r| r[7].starts_with('-')),
                "cos(X) < 0 when backscattered"
            );
        } else {
            assert!(
                rows.iter().all(|r| !r[7].starts_with('-')),
                "cos(X) > 0 when transmitted"
            );
        }
    }

    // RANGE.TXT: the chapter's header lines and one row per finite depth bin.
    let range = std::fs::read_to_string(dir.join("RANGE.TXT")).unwrap();
    assert!(range.starts_with("====== B into Ni =======\n"));
    assert!(range.contains(" Ion    =  B   Energy = 5    keV\n"));
    assert!(range
        .contains("Layer Width=.10000E+03A  Layer #1- Density=9.134E22 atoms/cm3 = 8.902 g/cm3\n"));
    assert!(range.contains("  Layer # 1- Ni = 100  Atomic Percent = 100  Mass Percent\n"));
    assert!(range.contains(&format!(
        " Total Ions calculated = {}\n",
        s["results"]["histories"].as_u64().unwrap()
    )));
    assert!(range.contains("  Table Distribution Units are >>>  Atoms / Angstrom / Ion  <<<\n"));
    assert!(
        range.contains("\n   DEPTH          B\n   (Ang.)       Ions\n-----------  ----------\n")
    );
    let rows = range_rows(&dir);
    assert_eq!(rows.len(), 7, "eight bins, the overflow row left out");
    assert!(!range.contains("inf"), "the overflow bin is not a row");
    assert!(
        (rows[0].0 - 0.0).abs() < 1e-9 && (rows[1].0 - 5.0).abs() < 1e-9,
        "{rows:?}"
    );

    // The table integrates to the stopped primaries inside the grid and the
    // note names those beyond it: nothing is dropped and nothing zero-filled.
    let depth_csv = std::fs::read_to_string(dir.join("depth_profile.csv")).unwrap();
    let overflow: u64 = depth_csv
        .lines()
        .find(|l| l.contains(",inf,"))
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap()
        .parse()
        .unwrap();
    let stopped = primaries["stopped"].as_u64().unwrap();
    assert!(overflow > 0, "the fixture run stops beyond its grid");
    let histories = s["results"]["histories"].as_u64().unwrap() as f64;
    let inside: f64 = rows.iter().map(|(_, d)| d * 5.0 * histories).sum();
    assert!(
        (inside - (stopped - overflow) as f64).abs() < 1e-3 * stopped as f64,
        "{inside}"
    );
    assert!(
        note.contains(&format!("{overflow} stopped primaries lie beyond")),
        "{note}"
    );

    // IONIZ.txt: the lines of Table 9-14 (p. 9-26) and one row per depth
    // bin, the ionization per ion per Å, which is the run's per nm
    // divided by ten.
    let ioniz = std::fs::read_to_string(dir.join("IONIZ.txt")).unwrap();
    assert!(ioniz.starts_with("====== B into Ni =======\n"));
    assert!(ioniz.ends_with('\n') && !ioniz.contains('\r'));
    for line in [
        "===========================================================\n",
        &format!(
            "Total Ions calculated = {}\n",
            s["results"]["histories"].as_u64().unwrap()
        ),
        "Ionization Units are >>>> eV / Angstrom / Ion <<<<\n",
        "===============================================================\n",
        "  TARGET       IONIZ.       IONIZ.\n",
        "  DEPTH         by           by\n",
        "  (Ang)        IONS         RECOILS\n",
        "----------- ----------- -----------\n",
    ] {
        assert!(ioniz.contains(line), "{line}");
    }
    let rows = ioniz_rows(&dir);
    let csv = split_rows(&dir);
    assert_eq!(rows.len(), 8, "one row per depth bin");
    assert_eq!(rows.len(), csv.len());
    for ((depth, ions, recoils), (hi_nm, ion_density, recoil_density)) in rows.iter().zip(&csv) {
        assert!(
            (depth - hi_nm * 10.0).abs() < 1e-9,
            "{depth} Å for bin ending at {hi_nm} nm"
        );
        // Five significant digits against the run's own file.
        assert!(
            (ions - ion_density / 10.0).abs() <= 1e-4 * ion_density / 10.0,
            "{rows:?}"
        );
        assert!(
            (recoils - recoil_density / 10.0).abs() <= 1e-4 * recoil_density / 10.0,
            "{rows:?}"
        );
    }
    // The grid ends inside the range: the ionization beyond it is in no
    // row, and the note says so.
    assert!(!ioniz.contains("inf"), "the overflow is not a row");
    assert!(
        note.contains("IONIZ.txt: ionization of")
            && note.contains("lies outside the depth grid")
            && note.contains("`energy_split_profile.csv`"),
        "{note}"
    );

    // VACANCY.txt: the lines of Table 9-16 (p. 9-30) and one row per depth
    // bin, the primary knock-ons of the ion and the vacancies of the one
    // target element per ion per Å: the run's per nm divided by ten.
    let vacancy = std::fs::read_to_string(dir.join("VACANCY.txt")).unwrap();
    assert!(vacancy.starts_with("====== B into Ni =======\n"));
    assert!(vacancy.ends_with('\n') && !vacancy.contains('\r'));
    for line in [
        "  Ion and Target VACANCY production\n",
        " See file :  summary.json for calculation data\n",
        " Ion    =  B   Energy = 5    keV\n",
        "===========================================\n",
        &format!(
            " Total Ions calculated = {}\n",
            s["results"]["histories"].as_u64().unwrap()
        ),
        "!! NOTE : 2nd Column below is number of Primary Knock-Ons !!\n",
        "  ( PKO are number of Target Atoms Recoiling from the Ion.)\n",
        "==========================================================\n",
        "  Table Units are  >>>> Vacancies / (Angstrom \u{2013} Ion)  <<<<\n",
        "==========================================================\n",
        "   DEPTH          B            Ni\n",
        "   (Ang.)     Knock-Ons    Vacancies\n",
        "-----------  -----------  -----------\n",
    ] {
        assert!(vacancy.contains(line), "{line}");
    }
    // The three per-ion totals are the summary's cascade counts.
    let cascade = &s["results"]["damage"]["cascade"];
    let histories = s["results"]["histories"].as_u64().unwrap() as f64;
    for (label, key) in [
        ("Total Target Vacancies     = ", "vacancies"),
        ("Total Target Displacements = ", "displacements"),
        ("Total Target Replacement Collisions = ", "replacements"),
    ] {
        let line = vacancy
            .lines()
            .find(|l| l.starts_with(&format!(" {label}")))
            .unwrap();
        let value: f64 = line
            .trim_start_matches(&format!(" {label}"))
            .trim_end_matches(" /Ion")
            .parse()
            .unwrap();
        assert!(
            (value - cascade[key].as_u64().unwrap() as f64 / histories).abs()
                <= 1e-4 * value.max(1e-9),
            "{line}"
        );
    }
    let (elements, rows) = vacancy_rows(&dir);
    assert_eq!(elements, ["Ni"], "one column per target element");
    let csv = by_element_rows(&dir);
    assert_eq!(rows.len(), 8, "one row per depth bin");
    assert_eq!(rows.len(), csv.len());
    for ((depth, values), (hi_nm, densities)) in rows.iter().zip(&csv) {
        assert!(
            (depth - hi_nm * 10.0).abs() < 1e-9,
            "{depth} Å for bin ending at {hi_nm} nm"
        );
        assert_eq!(values.len(), 2, "{values:?}");
        // Five significant digits against the run's own file: the knock-ons
        // and the vacancies of each element, per Å.
        for (shown, want) in values.iter().zip(densities) {
            assert!(
                (shown - want / 10.0).abs() <= 1e-4 * want / 10.0,
                "{shown} vs {want}"
            );
        }
    }
    // The grid ends inside the range: the knock-ons and vacancies beyond it
    // are in no row, and the note counts them.
    assert!(!vacancy.contains("inf"), "the overflow is not a row");
    assert!(
        note.contains("VACANCY.txt:")
            && note.contains("primary knock-on atoms")
            && note.contains("lie outside the depth grid")
            && note.contains("`damage_by_element_profile.csv`"),
        "{note}"
    );
}

/// The `VACANCY.txt` table of `dir`: the element symbols of its vacancy
/// columns, and each row parsed back, the depth in Å followed by the primary
/// knock-ons and then the vacancies of each element, per Å per ion.
fn vacancy_rows(dir: &Path) -> (Vec<String>, Vec<(f64, Vec<f64>)>) {
    let text = std::fs::read_to_string(dir.join("VACANCY.txt")).unwrap();
    let mut lines = text.lines();
    let titles = lines
        .by_ref()
        .skip_while(|l| !l.starts_with("   DEPTH"))
        .take(3)
        .map(str::to_string)
        .collect::<Vec<_>>();
    assert!(
        titles[1].split_whitespace().collect::<Vec<_>>()[2..]
            .iter()
            .all(|t| *t == "Vacancies"),
        "{}",
        titles[1]
    );
    let elements: Vec<String> = titles[0]
        .split_whitespace()
        .skip(2)
        .map(str::to_string)
        .collect();
    assert!(
        titles[2].starts_with("-----------  -----------"),
        "{}",
        titles[2]
    );
    let rows = lines
        .take_while(|l| !l.is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            assert!(f.iter().all(|x| is_e_format(x)), "{l}");
            assert_eq!(f.len(), 2 + elements.len(), "{l}");
            (
                f[0].parse().unwrap(),
                f[1..].iter().map(|x| x.parse().unwrap()).collect(),
            )
        })
        .collect();
    (elements, rows)
}

/// For each finite row of `damage_by_element_profile.csv`, the bin's deeper
/// edge in nm and the primary knock-ons and the vacancies of each target
/// element per ion per nm.
fn by_element_rows(dir: &Path) -> Vec<(f64, Vec<f64>)> {
    let text = std::fs::read_to_string(dir.join("damage_by_element_profile.csv")).unwrap();
    let header: Vec<&str> = text.lines().next().unwrap().split(',').collect();
    let wanted: Vec<String> = std::iter::once("primary_knock_ons".to_string())
        .chain(
            header
                .iter()
                .filter(|c| c.starts_with("vacancies_") && !c.ends_with("_per_ion_per_nm"))
                .map(|c| c.to_string()),
        )
        .map(|c| format!("{c}_per_ion_per_nm"))
        .collect();
    let picked: Vec<usize> = wanted
        .iter()
        .map(|w| header.iter().position(|h| *h == w).unwrap())
        .collect();
    text.lines()
        .skip(1)
        .filter(|l| !l.contains("inf"))
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            (
                f[1].parse().unwrap(),
                picked.iter().map(|&k| f[k].parse().unwrap()).collect(),
            )
        })
        .collect()
}

#[test]
fn export_is_a_function_of_the_run_directory() {
    let one = scratch("export-threads-1");
    let four = scratch("export-threads-4");
    assert!(run(&one, &film(true), 1).status.success());
    assert!(run(&four, &film(true), 4).status.success());
    assert!(export(&one).status.success());
    let files = [
        "RANGE.TXT",
        "LATERAL.txt",
        "IONIZ.txt",
        "VACANCY.txt",
        "BACKSCAT.txt",
        "TRANSMIT.txt",
    ];
    let bytes = |dir: &Path| -> Vec<Vec<u8>> {
        files
            .iter()
            .map(|f| std::fs::read(dir.join(f)).unwrap())
            .collect()
    };
    let before = bytes(&one);
    assert!(export(&one).status.success());
    assert_eq!(bytes(&one), before, "a second export of the same run");
    assert!(export(&four).status.success());
    assert_eq!(
        bytes(&four),
        before,
        "the thread count of the run does not reach the export"
    );
}

#[test]
fn a_run_without_per_ion_leaves_out_the_kinetics_files_and_removes_stale_ones() {
    let dir = scratch("export-no-per-ion");
    assert!(run(&dir, &film(true), 2).status.success());
    assert!(export(&dir).status.success());
    assert!(dir.join("BACKSCAT.txt").exists() && dir.join("TRANSMIT.txt").exists());

    assert!(run(&dir, &film(false), 2).status.success());
    let o = export(&dir);
    assert!(o.status.success(), "{}", text(&o));
    assert!(
        !dir.join("BACKSCAT.txt").exists(),
        "the stale file is removed"
    );
    assert!(!dir.join("TRANSMIT.txt").exists());
    assert_eq!(srim_files(&dir), ["IONIZ.txt", "RANGE.TXT", "VACANCY.txt"]);
    let err = text(&o);
    assert!(
        err.contains("BACKSCAT.txt, TRANSMIT.txt: not written"),
        "{err}"
    );
    assert!(err.contains("`tally.per_ion = false`"), "{err}");
    assert!(err.contains("LATERAL.txt") && err.contains("Ion Lateral Range"));
    let range = std::fs::read_to_string(dir.join("RANGE.TXT")).unwrap();
    assert!(range.contains(" Ion Lateral Range =           A   Straggling =           A"));
}

#[test]
fn a_run_made_before_the_energy_profile_was_split_leaves_out_ioniz_txt() {
    let dir = scratch("export-no-split");
    assert!(run(&dir, &film(true), 2).status.success());
    assert!(export(&dir).status.success());
    assert!(dir.join("IONIZ.txt").is_file());

    // The directory of a run made before the split existed: its summary
    // lists no split profile and the file is not there.
    std::fs::remove_file(dir.join("energy_split_profile.csv")).unwrap();
    let mut s = summary(&dir);
    s["files"]
        .as_object_mut()
        .unwrap()
        .remove("energy_split_profile");
    std::fs::write(dir.join("summary.json"), serde_json::to_string(&s).unwrap()).unwrap();
    let o = export(&dir);
    assert!(o.status.success(), "{}", text(&o));
    assert!(!dir.join("IONIZ.txt").exists(), "the stale file is removed");
    assert!(dir.join("RANGE.TXT").is_file());
    let err = text(&o);
    assert!(
        err.contains("wrote RANGE.TXT, LATERAL.txt, VACANCY.txt, BACKSCAT.txt"),
        "{err}"
    );
    assert!(err.contains("IONIZ.txt: not written"), "{err}");
    assert!(err.contains("`energy_split_profile.csv`"), "{err}");
    assert!(!err.contains("lies outside the depth grid"), "{err}");
}

#[test]
fn a_run_made_before_the_defects_were_tallied_per_element_leaves_out_vacancy_txt() {
    let dir = scratch("export-no-by-element");
    assert!(run(&dir, &film(true), 2).status.success());
    assert!(export(&dir).status.success());
    assert!(dir.join("VACANCY.txt").is_file());

    // The directory of a run made before the per-element profile existed:
    // its summary lists none and the file is not there.
    std::fs::remove_file(dir.join("damage_by_element_profile.csv")).unwrap();
    let mut s = summary(&dir);
    s["files"]
        .as_object_mut()
        .unwrap()
        .remove("damage_by_element");
    std::fs::write(dir.join("summary.json"), serde_json::to_string(&s).unwrap()).unwrap();
    let o = export(&dir);
    assert!(o.status.success(), "{}", text(&o));
    assert!(
        !dir.join("VACANCY.txt").exists(),
        "the stale file is removed"
    );
    assert!(dir.join("RANGE.TXT").is_file());
    let err = text(&o);
    assert!(
        err.contains("wrote RANGE.TXT, LATERAL.txt, IONIZ.txt, BACKSCAT.txt"),
        "{err}"
    );
    assert!(err.contains("VACANCY.txt: not written"), "{err}");
    assert!(err.contains("`damage_by_element_profile.csv`"), "{err}");
}

#[test]
fn a_per_element_profile_that_is_not_the_run_s_is_refused() {
    let dir = scratch("export-other-by-element");
    assert!(run(&dir, &film(true), 2).status.success());
    let path = dir.join("damage_by_element_profile.csv");
    let original = std::fs::read_to_string(&path).unwrap();
    let header: Vec<&str> = original.lines().next().unwrap().split(',').collect();
    let n = header.len() / 2 - 1;
    // The last count column and its density: the primary knock-ons.
    let (count, density) = (n + 1, 2 * n + 1);
    assert_eq!(header[count], "primary_knock_ons");

    // The first body row with primary knock-ons, doubled: the densities
    // still agree with their counts, but the file no longer adds up to
    // the `pka_count` of the summary, as a file from another run would not.
    let mut lines: Vec<String> = original.lines().map(str::to_string).collect();
    let row = 1 + lines
        .iter()
        .skip(1)
        .position(|l| l.split(',').nth(count).is_some_and(|c| c != "0"))
        .expect("a row with knock-ons");
    let mut f: Vec<String> = lines[row].split(',').map(str::to_string).collect();
    f[count] = (2 * f[count].parse::<u64>().unwrap()).to_string();
    f[density] = (2.0 * f[density].parse::<f64>().unwrap()).to_string();
    lines[row] = f.join(",");
    std::fs::write(&path, lines.join("\n") + "\n").unwrap();
    let o = export(&dir);
    assert!(!o.status.success(), "{}", text(&o));
    assert!(
        text(&o).contains("primary knock-on atoms, the summary says"),
        "{}",
        text(&o)
    );
    assert!(srim_files(&dir).is_empty(), "nothing is written");

    // A missing row.
    std::fs::write(
        &path,
        original.lines().take(4).collect::<Vec<_>>().join("\n") + "\n",
    )
    .unwrap();
    let o = export(&dir);
    assert!(!o.status.success());
    assert!(text(&o).contains("expected 8 bins"), "{}", text(&o));

    // A density that disagrees with its count.
    let mut lines: Vec<String> = original.lines().map(str::to_string).collect();
    let mut f: Vec<String> = lines[1].split(',').map(str::to_string).collect();
    let last = f.len() - 1;
    f[last] = "1000000".to_string();
    lines[1] = f.join(",");
    std::fs::write(&path, lines.join("\n") + "\n").unwrap();
    let o = export(&dir);
    assert!(!o.status.success());
    assert!(
        text(&o).contains(&format!("density 1000000 in column {}", last + 1)),
        "{}",
        text(&o)
    );

    // A listed file that is missing makes the output set incomplete.
    std::fs::remove_file(&path).unwrap();
    let o = export(&dir);
    assert!(!o.status.success());
    assert!(
        text(&o).contains("listed in summary.json but not readable"),
        "{}",
        text(&o)
    );
}

#[test]
fn rejects_each_inconsistent_split_density_before_writing() {
    let dir = scratch("export-split-density");
    assert!(run(&dir, &film(true), 2).status.success());
    let path = dir.join("energy_split_profile.csv");
    let original = std::fs::read_to_string(&path).unwrap();
    let first_bin = original.lines().nth(1).unwrap();
    for column in 6..10 {
        let mut fields: Vec<_> = first_bin.split(',').collect();
        fields[column] = "1000000";
        std::fs::write(&path, original.replacen(first_bin, &fields.join(","), 1)).unwrap();
        let o = export(&dir);
        assert!(!o.status.success(), "accepted density in column {column}");
        let err = text(&o);
        assert!(
            err.contains(&format!("line 2: density 1000000 in column {}", column + 1)),
            "{err}"
        );
        assert!(srim_files(&dir).is_empty());
    }
}

#[test]
fn a_split_profile_that_is_not_the_run_s_is_refused() {
    let dir = scratch("export-other-split");
    assert!(run(&dir, &film(true), 2).status.success());
    let split = std::fs::read_to_string(dir.join("energy_split_profile.csv")).unwrap();
    let mut lines: Vec<String> = split.lines().map(str::to_string).collect();
    // The first body row: twice the ionization of the run, as a file from
    // another run would read.
    let f: Vec<&str> = lines[1].split(',').collect();
    lines[1] = format!(
        "{},{},{},{},{},{},{},{},{},{}",
        f[0],
        f[1],
        2.0 * f[2].parse::<f64>().unwrap(),
        f[3],
        f[4],
        f[5],
        2.0 * f[6].parse::<f64>().unwrap(),
        f[7],
        f[8],
        f[9]
    );
    std::fs::write(
        dir.join("energy_split_profile.csv"),
        lines.join("\n") + "\n",
    )
    .unwrap();
    let o = export(&dir);
    assert!(!o.status.success(), "{}", text(&o));
    assert!(
        text(&o).contains("the split energy profile holds"),
        "{}",
        text(&o)
    );
    assert!(srim_files(&dir).is_empty(), "nothing is written");

    // A listed file that is missing makes the output set incomplete.
    std::fs::remove_file(dir.join("energy_split_profile.csv")).unwrap();
    let o = export(&dir);
    assert!(!o.status.success());
    assert!(text(&o).contains("listed in summary.json but not readable"));
}

#[test]
fn a_layered_run_without_escapes_writes_empty_kinetics_files() {
    let dir = scratch("export-layers");
    let toml = dir.join("input.toml");
    let example = Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/as_50keV_si_sio2.toml");
    std::fs::write(&toml, std::fs::read(example).unwrap()).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_lindhard"))
        .arg("run")
        .arg(&toml)
        .arg("--out")
        .arg(&dir)
        .args(["--ions", "200", "--threads", "2"])
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", text(&o));
    let primaries = &summary(&dir)["results"]["primaries"];
    assert_eq!(primaries["backscattered"].as_u64().unwrap(), 0);
    assert_eq!(primaries["transmitted"].as_u64().unwrap(), 0);

    let o = export(&dir);
    assert!(o.status.success(), "{}", text(&o));
    let range = std::fs::read_to_string(dir.join("RANGE.TXT")).unwrap();
    assert!(range.starts_with("====== As into SiO2/Si =======\n"));
    assert!(range.contains(" Ion    = As   Energy = 50   keV\n"));
    assert!(range
        .contains("Layer Width=.10000E+03A  Layer #1- Density=6.615E22 atoms/cm3 = 2.2 g/cm3\n"));
    assert!(range.contains("  Layer # 1- Si = 33.3 Atomic Percent = 46.7 Mass Percent\n"));
    assert!(range.contains("  Layer # 1-  O = 66.7 Atomic Percent = 53.3 Mass Percent\n"));
    assert!(range
        .contains("Layer Width=substrate  Layer #2- Density=4.994E22 atoms/cm3 = 2.329 g/cm3\n"));
    assert!(range.contains("  Table Distribution Units are >>>  Atoms / Angstrom / Ion  <<<\n"));
    assert!(
        range.contains("\n   DEPTH         As\n   (Ang.)       Ions\n-----------  ----------\n")
    );
    for (file, letter) in [("BACKSCAT.txt", 'B'), ("TRANSMIT.txt", 'T')] {
        let text = std::fs::read_to_string(dir.join(file)).unwrap();
        assert!(
            text.contains("==> SiO2+Si( .10000E+03 A + substrate )"),
            "{text}"
        );
        assert!(
            kinetics_rows(&dir, file, letter).is_empty(),
            "{file}: no row without escapes"
        );
        assert_eq!(text.lines().count(), 11, "{file}: the titles only");
    }
    // 150 depth bins: 149 finite rows, and the last, which also collects
    // everything deeper, is not a row even when it is empty.
    assert_eq!(range_rows(&dir).len(), 149);
    assert!(range.contains(" Ion Lateral Range =     95.68 A   Straggling =     96.47 A"));

    // VACANCY.txt of the compound target: the knock-ons of As, then one
    // vacancy column per target element, Si and O, and a row for each of
    // the 150 finite bins.
    let vacancy = std::fs::read_to_string(dir.join("VACANCY.txt")).unwrap();
    assert!(vacancy.starts_with("====== As into SiO2/Si =======\n"));
    assert!(vacancy.contains(" Ion    = As   Energy = 50   keV\n"));
    assert!(
        vacancy.contains(
            "\n   DEPTH          As           Si           O\n   (Ang.)     Knock-Ons    Vacancies    Vacancies\n-----------  -----------  -----------  -----------\n"
        ),
        "{vacancy}"
    );
    let (elements, rows) = vacancy_rows(&dir);
    assert_eq!(elements, ["Si", "O"]);
    let csv = by_element_rows(&dir);
    assert_eq!(rows.len(), 150, "one row per finite depth bin");
    assert_eq!(rows.len(), csv.len());
    for ((depth, values), (hi_nm, want)) in rows.iter().zip(&csv) {
        assert!((depth - hi_nm * 10.0).abs() < 1e-9, "{depth} vs {hi_nm}");
        for (shown, want) in values.iter().zip(want) {
            assert!(
                (shown - want / 10.0).abs() <= 1e-4 * want / 10.0,
                "{shown} vs {want}"
            );
        }
    }
    // Both elements of the compound layer are displaced, so both columns
    // carry vacancies.
    for k in 1..=2 {
        assert!(rows.iter().any(|(_, v)| v[k] > 0.0), "column {k}");
    }

    // Losing only empty tail bins preserves the stopped total. Refuse the
    // truncation before replacing any output that the previous export wrote.
    let depth = std::fs::read_to_string(dir.join("depth_profile.csv")).unwrap();
    let mut lines: Vec<_> = depth.lines().collect();
    let tail = lines.split_off(lines.len() - 3);
    assert!(tail.iter().all(|line| line.split(',').nth(2) == Some("0")));
    std::fs::write(dir.join("depth_profile.csv"), lines.join("\n")).unwrap();
    std::fs::write(dir.join("RANGE.TXT"), "keep existing export").unwrap();
    let o = export(&dir);
    assert!(!o.status.success(), "{}", text(&o));
    assert!(text(&o).contains("depth_profile.csv"), "{}", text(&o));
    assert_eq!(
        std::fs::read_to_string(dir.join("RANGE.TXT")).unwrap(),
        "keep existing export"
    );
}

#[test]
fn refuses_what_is_not_a_completed_ion_run() {
    let missing = scratch("export-missing").join("never");
    let o = export(&missing);
    assert!(!o.status.success());
    assert!(text(&o).contains("not a completed ion run"), "{}", text(&o));
    assert!(!missing.exists(), "nothing is created");

    let empty = scratch("export-empty");
    let o = export(&empty);
    assert!(!o.status.success());
    assert!(text(&o).contains("summary.json not found"), "{}", text(&o));
    assert!(srim_files(&empty).is_empty());

    for (name, kind) in [
        ("electron_summary.json", "an electron run"),
        ("dynamic_summary.json", "a dynamic run"),
        ("exposure_summary.json", "an exposure run"),
    ] {
        let dir = scratch(&format!("export-{}", name.trim_end_matches(".json")));
        std::fs::write(dir.join(name), "{}").unwrap();
        let o = export(&dir);
        assert!(!o.status.success());
        let err = text(&o);
        assert!(err.contains(&format!("holds {name}, {kind}")), "{err}");
        assert!(srim_files(&dir).is_empty(), "nothing is written");
    }

    let dir = scratch("export-bad-summary");
    for (body, complaint) in [
        ("{", "not a summary the export can read"),
        ("{}", "not a summary the export can read"),
        (
            r#"{"format": {"name": "lindhard-summary", "version": 2}}"#,
            "format lindhard-summary version 2",
        ),
        (
            r#"{"format": {"name": "lindhard-dynamic-summary", "version": 1}}"#,
            "format lindhard-dynamic-summary version 1",
        ),
    ] {
        std::fs::write(dir.join("summary.json"), body).unwrap();
        let o = export(&dir);
        assert!(!o.status.success(), "{body}");
        assert!(text(&o).contains(complaint), "{}", text(&o));
        assert!(srim_files(&dir).is_empty(), "nothing is written");
    }
}

#[test]
fn refuses_a_directory_whose_files_are_not_one_run() {
    // A file the summary lists is missing.
    let dir = scratch("export-missing-csv");
    assert!(run(&dir, &film(true), 2).status.success());
    std::fs::remove_file(dir.join("depth_profile.csv")).unwrap();
    let o = export(&dir);
    assert!(!o.status.success());
    let err = text(&o);
    assert!(
        err.contains("depth_profile.csv")
            && err.contains("listed in summary.json but not readable"),
        "{err}"
    );
    assert!(srim_files(&dir).is_empty(), "nothing is written");
    assert!(
        !dir.join("depth_profile.csv").exists(),
        "the run's own files are not touched"
    );

    // A truncated per-ion table.
    let dir = scratch("export-torn-ions");
    assert!(run(&dir, &film(true), 2).status.success());
    let ions = std::fs::read_to_string(dir.join("ions.csv")).unwrap();
    let torn: String = ions.lines().take(4).map(|l| format!("{l}\n")).collect();
    std::fs::write(dir.join("ions.csv"), torn).unwrap();
    let o = export(&dir);
    assert!(!o.status.success());
    assert!(
        text(&o).contains("does not match the primary counts of the summary"),
        "{}",
        text(&o)
    );
    assert!(srim_files(&dir).is_empty(), "nothing is written");

    // A fate the export does not know.
    std::fs::write(dir.join("ions.csv"), ions.replacen("stopped", "lost", 1)).unwrap();
    let o = export(&dir);
    assert!(!o.status.success());
    assert!(text(&o).contains("unknown fate `lost`"), "{}", text(&o));
    assert!(srim_files(&dir).is_empty(), "nothing is written");

    // A depth profile that disagrees with the summary.
    let dir = scratch("export-edited-depth");
    assert!(run(&dir, &film(true), 2).status.success());
    let lines: Vec<String> = std::fs::read_to_string(dir.join("depth_profile.csv"))
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    let first: Vec<&str> = lines[1].split(',').collect();
    let count: u64 = first[2].parse().unwrap();
    let mut edited = lines.clone();
    edited[1] = format!("{},{},{},{}", first[0], first[1], count + 1, first[3]);
    std::fs::write(dir.join("depth_profile.csv"), edited.join("\n") + "\n").unwrap();
    let o = export(&dir);
    assert!(!o.status.success());
    assert!(
        text(&o).contains("stopped primaries, the summary says"),
        "{}",
        text(&o)
    );
    assert!(srim_files(&dir).is_empty(), "nothing is written");
}

#[test]
fn overlapping_solids_use_the_scene_depth_in_both_kinetics_headers() {
    let dir = scratch("export-masked");
    let input =
        include_str!("../../examples/b_5keV_si_masked.toml").replace("ions = 2000", "ions = 100");
    let o = run(&dir, &input, 2);
    assert!(o.status.success(), "{}", text(&o));
    let o = export(&dir);
    assert!(o.status.success(), "{}", text(&o));
    assert!(text(&o).contains("layer stack"));
    for file in ["BACKSCAT.txt", "TRANSMIT.txt"] {
        let contents = std::fs::read_to_string(dir.join(file)).unwrap();
        assert!(contents.contains("solid target( .50000E+04 A )"), "{file}");
    }
    let range = std::fs::read_to_string(dir.join("RANGE.TXT")).unwrap();
    assert!(range.contains("B into solid target"));
    assert!(!range.contains("Layer Width="));
}

/// B into a Si block centred on `(y, z) = (y0, 0)` nm (#1117).
fn block(y0: f64) -> String {
    let solids = format!(
        "[target]
[[target.solids]]
shape = \"cuboid\"
material = \"Ni\"
lo_nm = [0.0, {:?}, -500.0]
hi_nm = [10.0, {:?}, 500.0]
",
        y0 - 500.0,
        y0 + 500.0
    );
    film(true).replace(
        "[target]\n[[target.layers]]\nmaterial = \"Ni\"\nthickness_nm = 10.0\n",
        &solids,
    )
}

/// The lateral table and the two lateral lines of `RANGE.TXT`.
fn lateral_output(dir: &Path) -> (String, Vec<String>) {
    let lateral = std::fs::read_to_string(dir.join("LATERAL.txt")).unwrap();
    let range = std::fs::read_to_string(dir.join("RANGE.TXT")).unwrap();
    let lines = range
        .lines()
        .filter(|l| l.contains("Lateral Range") || l.contains("Radial  Range"))
        .map(str::to_string)
        .collect();
    (lateral, lines)
}

/// `summary.json` as a run made before the beam axis was recorded wrote it.
fn drop_beam_axis(dir: &Path) {
    let mut s = summary(dir);
    let range = s["results"]["range"].as_object_mut().unwrap();
    assert!(range.remove("beam_axis_nm").is_some());
    std::fs::write(dir.join("summary.json"), s.to_string()).unwrap();
}

#[test]
fn lateral_columns_do_not_depend_on_where_the_scene_sits() {
    let centred = scratch("export-axis-centred");
    let shifted = scratch("export-axis-shifted");
    for (dir, y0) in [(&centred, 0.0), (&shifted, 300.0)] {
        let o = run(dir, &block(y0), 2);
        assert!(o.status.success(), "{}", text(&o));
        let o = export(dir);
        assert!(o.status.success(), "{}", text(&o));
    }
    assert_eq!(
        summary(&shifted)["results"]["range"]["beam_axis_nm"][0]
            .as_f64()
            .unwrap()
            .round(),
        300.0
    );
    assert_eq!(lateral_output(&centred), lateral_output(&shifted));
}

#[test]
fn a_run_without_a_beam_axis_omits_lateral_values_unless_it_is_a_stack() {
    let solid = scratch("export-axis-old-solid");
    let o = run(&solid, &block(300.0), 2);
    assert!(o.status.success(), "{}", text(&o));
    drop_beam_axis(&solid);
    let o = export(&solid);
    assert!(o.status.success(), "{}", text(&o));
    assert!(
        text(&o).contains("does not record its beam axis"),
        "{}",
        text(&o)
    );
    assert!(!solid.join("LATERAL.txt").exists());
    let range = std::fs::read_to_string(solid.join("RANGE.TXT")).unwrap();
    for line in range
        .lines()
        .filter(|l| l.contains("Lateral Range") || l.contains("Radial  Range"))
    {
        assert!(!line.chars().any(|c| c.is_ascii_digit()), "{line}");
    }

    let stack = scratch("export-axis-old-stack");
    let o = run(&stack, &film(true), 2);
    assert!(o.status.success(), "{}", text(&o));
    assert!(export(&stack).status.success());
    let new = lateral_output(&stack);
    drop_beam_axis(&stack);
    assert!(export(&stack).status.success());
    assert_eq!(lateral_output(&stack), new);
}
