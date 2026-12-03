//! The table cache (`--table-cache`) of electron runs through the binary: a
//! run that reads its tables from the cache gives the same results, bit for
//! bit, as one that builds them, at any thread count; a run whose physics
//! differs is not served another run's table, and a cache file that does not
//! match its key or its recorded SHA-256 is refused naming the field or file;
//! and the flag is refused for ion runs.
//!
//! A child module of the `examples` target, so Cargo builds one test binary
//! for both; the helpers that invoke the CLI and read its outputs are the
//! parent's.

use std::path::{Path, PathBuf};
use std::process::Output;

use crate::common::scratch;

use super::{deterministic_part, electron_example, examples_dir, json, lindhard, ok, run};

const ELECTRON_FILES: [&str; 3] = [
    "electron_escape_spectra.csv",
    "electron_deposition_cylindrical.csv",
    "electron_tables.csv",
];

/// The summary without the parts a table cache is allowed to change: the
/// `run` block (timings, threads) and each table's `source` and `cache`.
fn summary_without_cache_echo(dir: &Path) -> serde_json::Value {
    let mut s = json(&dir.join("electron_summary.json"));
    s.as_object_mut().unwrap().remove("run");
    for m in s["physics"]["materials"].as_array_mut().unwrap() {
        for t in ["elastic_table", "inelastic_table"] {
            let o = m[t].as_object_mut().unwrap();
            assert!(o.remove("source").is_some(), "{t}.source echoed");
            assert!(o.remove("cache").is_some(), "{t}.cache echoed");
        }
    }
    s
}

fn table_sources(dir: &Path) -> (String, String) {
    let s = json(&dir.join("electron_summary.json"));
    let m = &s["physics"]["materials"][0];
    (
        m["elastic_table"]["source"].as_str().unwrap().to_string(),
        m["inelastic_table"]["source"].as_str().unwrap().to_string(),
    )
}

fn cache_files(cache: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(cache)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    v.sort();
    v
}

/// A run that reads its tables from the cache gives the same results, bit
/// for bit, as one that builds them, at any thread count.
#[test]
fn electron_table_cache_reuse_is_bit_identical() {
    let ex = electron_example();
    let dir = scratch("electron-cache-reuse");
    let cache = dir.join("cache");
    let c = cache.to_str().unwrap();
    let out = |name: &str| dir.join(name);

    run(&ex, &out("plain"), &["--histories", "80", "--threads", "4"]);
    run(
        &ex,
        &out("miss"),
        &["--histories", "80", "--threads", "4", "--table-cache", c],
    );
    let files = cache_files(&cache);
    assert_eq!(
        files.len(),
        8,
        "two tables, two hashes, two keys and two lock files: {files:?}"
    );
    assert_eq!(
        files.iter().filter(|f| f.ends_with(".lock")).count(),
        2,
        "{files:?}"
    );
    assert!(
        !files.iter().any(|f| f.contains(".tmp.")),
        "no temporary file is left: {files:?}"
    );
    assert!(files
        .iter()
        .any(|f| f.starts_with("elastic-") && f.ends_with(".toml")));
    assert!(files
        .iter()
        .any(|f| f.starts_with("inelastic-") && f.ends_with(".key.json")));
    assert!(files
        .iter()
        .any(|f| f.starts_with("elastic-") && f.ends_with(".sha256")));
    for threads in ["1", "8"] {
        let o = lindhard(&[
            "run",
            ex.to_str().unwrap(),
            "--out",
            out(&format!("hit-{threads}")).to_str().unwrap(),
            "--histories",
            "80",
            "--threads",
            threads,
            "--table-cache",
            c,
        ]);
        ok(&o);
        assert!(
            String::from_utf8_lossy(&o.stderr).contains("tables: 2 read from the cache, 0 built"),
            "{}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
    assert_eq!(cache_files(&cache), files, "a hit writes nothing");

    assert_eq!(
        table_sources(&out("plain")),
        ("built".into(), "built".into())
    );
    assert_eq!(
        table_sources(&out("miss")),
        ("built".into(), "built".into())
    );
    assert_eq!(
        table_sources(&out("hit-1")),
        ("cache".into(), "cache".into())
    );
    let plain = json(&out("plain").join("electron_summary.json"));
    assert!(plain["physics"]["materials"][0]["inelastic_table"]["cache"].is_null());
    // The example's material has a band, so its inelastic table holds the
    // rows of the rate refinement (#339) as well: a refined table read back
    // from the cache gives the same results, bit for bit (below).
    let energies = |t: &str| {
        plain["physics"]["materials"][0][t]["energies"]
            .as_u64()
            .unwrap()
    };
    assert!(
        energies("inelastic_table") > energies("elastic_table"),
        "{} vs {}",
        energies("inelastic_table"),
        energies("elastic_table")
    );
    let miss = json(&out("miss").join("electron_summary.json"));
    let hit = json(&out("hit-1").join("electron_summary.json"));
    for t in ["elastic_table", "inelastic_table"] {
        let (a, b) = (
            &miss["physics"]["materials"][0][t]["cache"],
            &hit["physics"]["materials"][0][t]["cache"],
        );
        assert_eq!(a, b, "{t}: same file, same SHA-256");
        assert_eq!(a["sha256"].as_str().unwrap().len(), 64);
        let path = PathBuf::from(a["path"].as_str().unwrap());
        assert!(path.starts_with(std::fs::canonicalize(&cache).unwrap()));
        let key = a["key_sha256"].as_str().unwrap();
        assert!(path.file_name().unwrap().to_str().unwrap().contains(key));
    }

    let want = summary_without_cache_echo(&out("plain"));
    for name in ["miss", "hit-1", "hit-8"] {
        assert_eq!(summary_without_cache_echo(&out(name)), want, "{name}");
        for f in ELECTRON_FILES {
            assert_eq!(
                std::fs::read(out("plain").join(f)).unwrap(),
                std::fs::read(out(name).join(f)).unwrap(),
                "{name}: {f}"
            );
        }
    }
    // Two cached runs differ only in the run block.
    let read = |d: &str| std::fs::read_to_string(out(d).join("electron_summary.json")).unwrap();
    assert_eq!(
        deterministic_part(&read("hit-1")),
        deterministic_part(&read("hit-8"))
    );
}

/// Writes `text` as the cached table at `path` and records its SHA-256 in the
/// entry's hash file, as a store would: an edit the hash check cannot see,
/// to reach the checks behind it.
fn write_table_and_hash(path: &Path, text: &str) {
    std::fs::write(path, text).unwrap();
    std::fs::write(
        path.with_extension("sha256"),
        format!(
            "{}\n",
            lindhard_cli::table_cache::sha256_hex(text.as_bytes())
        ),
    )
    .unwrap();
}

/// A run whose physics differs is not served another run's table, and a
/// cache file that does not match its key or its recorded SHA-256 is refused
/// with the field or file named.
#[test]
fn electron_table_cache_misses_on_changed_physics_and_refuses_bad_files() {
    let dir = scratch("electron-cache-keys");
    let ex_dir = electron_example().parent().unwrap().to_path_buf();
    let src = std::fs::read_to_string(electron_example())
        .unwrap()
        .replace(
            "optical_elf = \"synthetic_plasmon_elf.toml\"",
            &format!(
                "optical_elf = {:?}",
                ex_dir.join("synthetic_plasmon_elf.toml").to_str().unwrap()
            ),
        );
    let input = dir.join("in.toml");
    let cache = dir.join("cache");
    let c = cache.to_str().unwrap();
    let go = |text: &str, name: &str| -> Output {
        std::fs::write(&input, text).unwrap();
        lindhard(&[
            "run",
            input.to_str().unwrap(),
            "--out",
            dir.join(name).to_str().unwrap(),
            "--histories",
            "16",
            "--table-cache",
            c,
        ])
    };
    ok(&go(&src, "a"));
    // Per entry: table, hash, key and lock file.
    assert_eq!(cache_files(&cache).len(), 8);

    // The inelastic table of the example's band material holds the rows of
    // its rate refinement (#339) besides the run's grid. One whose grid no
    // longer contains the run's grid (an energy of the grid edited, the
    // hash with it) is refused; restored, it is read.
    let ikey = cache_files(&cache)
        .into_iter()
        .find(|f| f.starts_with("inelastic-") && f.ends_with(".key.json"))
        .unwrap();
    let itable_path = cache.join(ikey.replace(".key.json", ".toml"));
    let itable = std::fs::read_to_string(&itable_path).unwrap();
    let first = itable.find("energy_ev = [").unwrap() + "energy_ev = [".len();
    let end = first + itable[first..].find(',').unwrap();
    write_table_and_hash(
        &itable_path,
        &format!("{}10.5{}", &itable[..first], &itable[end..]),
    );
    let o = go(&src, "i");
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(
        e.contains("field `energy_ev` does not contain this run's grid"),
        "{e}"
    );
    write_table_and_hash(&itable_path, &itable);
    ok(&go(&src, "j"));
    assert_eq!(
        table_sources(&dir.join("j")),
        ("cache".into(), "cache".into())
    );

    // Another band with the same inner potential (so the same table grid):
    // the inelastic table, built on the band-bottom axis with the band's
    // minimum excitation energy (#241), is built and stored beside the
    // first; the elastic table is reused.
    let fermi = src.replace(
        "valence_band_width_ev = 10.0, band_gap_ev = 2.0, affinity_ev = 3.0",
        "valence_band_width_ev = 10.5, band_gap_ev = 2.0, affinity_ev = 2.5",
    );
    assert_ne!(fermi, src);
    ok(&go(&fermi, "b"));
    assert_eq!(
        table_sources(&dir.join("b")),
        ("cache".into(), "built".into())
    );
    assert_eq!(cache_files(&cache).len(), 12);

    // A key file edited under its hash name is refused, naming the field.
    let key = cache_files(&cache)
        .into_iter()
        .find(|f| f.starts_with("elastic-") && f.ends_with(".key.json"))
        .unwrap();
    let key_path = cache.join(&key);
    let good = std::fs::read_to_string(&key_path).unwrap();
    let bad = good.replace("\"kind\":\"elastic\"", "\"kind\":\"inelastic\"");
    assert_ne!(bad, good);
    std::fs::write(&key_path, bad).unwrap();
    let o = go(&src, "c");
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("field `kind` differs"), "{e}");
    std::fs::write(&key_path, &good).unwrap();

    let table_path = cache.join(key.replace(".key.json", ".toml"));
    let hash_path = cache.join(key.replace(".key.json", ".sha256"));
    let table = std::fs::read_to_string(&table_path).unwrap();
    let hash = std::fs::read_to_string(&hash_path).unwrap();

    // One cross-section value edited so the table still parses and
    // validates: refused by its SHA-256, naming the file.
    let first = table.find("inverse_mfp_per_m = [").unwrap() + "inverse_mfp_per_m = [".len();
    let end = first + table[first..].find(',').unwrap();
    let value: f64 = table[first..end].trim().parse().unwrap();
    assert!(value > 0.0);
    let edited = format!("{}{:?}{}", &table[..first], value * 1.5, &table[end..]);
    lindhard::electron::data::CrossSectionTable::from_toml_str(&edited)
        .expect("the edited table is still a valid table");
    std::fs::write(&table_path, &edited).unwrap();
    let o = go(&src, "g");
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("SHA-256"), "{e}");
    assert!(
        e.contains(table_path.file_name().unwrap().to_str().unwrap()),
        "{e}"
    );
    std::fs::write(&table_path, &table).unwrap();

    // A missing hash file is an error naming it, not a silent reuse.
    std::fs::remove_file(&hash_path).unwrap();
    let o = go(&src, "h");
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(
        e.contains(hash_path.file_name().unwrap().to_str().unwrap()),
        "{e}"
    );
    assert!(e.contains("missing"), "{e}");
    std::fs::write(&hash_path, &hash).unwrap();

    // A table of another cache format version under the key is an error,
    // not a silent rebuild (its hash rewritten to reach the loader).
    let line = format!(
        "format_version = {}",
        lindhard::electron::data::CACHE_FORMAT_VERSION
    );
    assert!(table.contains(&line));
    write_table_and_hash(&table_path, &table.replace(&line, "format_version = 0"));
    let o = go(&src, "d");
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("version"), "{e}");

    // A table whose grid was edited (and its hash with it) is refused.
    let first = table.find("energy_ev = [").unwrap() + "energy_ev = [".len();
    let end = first + table[first..].find(',').unwrap();
    let edited = format!("{}10.5{}", &table[..first], &table[end..]);
    write_table_and_hash(&table_path, &edited);
    let o = go(&src, "e");
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("field `energy_ev`"), "{e}");

    // Restored, it is read again.
    write_table_and_hash(&table_path, &table);
    assert_eq!(std::fs::read_to_string(&hash_path).unwrap(), hash);
    ok(&go(&src, "f"));
    assert_eq!(
        table_sources(&dir.join("f")),
        ("cache".into(), "cache".into())
    );
}

#[test]
fn table_cache_is_refused_for_ion_runs() {
    let dir = scratch("ion-table-cache");
    let o = lindhard(&[
        "run",
        examples_dir().join("ar_1keV_cu.toml").to_str().unwrap(),
        "--out",
        dir.to_str().unwrap(),
        "--table-cache",
        dir.join("cache").to_str().unwrap(),
    ]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("electron runs only"));
}
