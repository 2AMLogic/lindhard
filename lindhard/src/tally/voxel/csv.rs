//! The CSV text codecs of the voxel tally: the standalone CSV export and
//! the `damage_export.csv` exchange format (`docs/damage-export-format.md`),
//! the header, column and species helpers the VTK codec ([`super::vtk`])
//! shares, and the provenance of a damage-export file. A private submodule
//! of `tally::voxel`: its public items are re-exported at
//! `lindhard::tally::voxel`.

use std::io::{self, Write};

use serde::{Deserialize, Serialize};

use super::parse_err;
use super::{SpeciesDefects, VoxelCell, VoxelRecord, VoxelReport, VoxelTallyError, VoxelTallyGrid};
use crate::elements::{element_by_symbol, symbol};

const CSV_COLUMNS: [&str; 12] = [
    "i",
    "j",
    "k",
    "x_m",
    "y_m",
    "z_m",
    "implanted",
    "displacements",
    "electronic_ev",
    "lattice_ev",
    "rest_ev",
    "deposited_ev",
];

pub(super) fn join3(v: [f64; 3]) -> String {
    format!("{:e},{:e},{:e}", v[0], v[1], v[2])
}

pub(super) fn parse3<T: std::str::FromStr>(
    s: &str,
    line: usize,
) -> Result<[T; 3], VoxelTallyError> {
    let v: Vec<T> = s
        .split(',')
        .map(|t| t.trim().parse::<T>())
        .collect::<Result<_, _>>()
        .map_err(|_| parse_err(line, format!("cannot parse the triple {s:?}")))?;
    v.try_into()
        .map_err(|_| parse_err(line, format!("expected three values in {s:?}")))
}

pub(super) fn num<T: std::str::FromStr>(s: &str, line: usize) -> Result<T, VoxelTallyError> {
    s.trim()
        .parse::<T>()
        .map_err(|_| parse_err(line, format!("cannot parse the number {s:?}")))
}

/// `0:Ar,1:Si`: the species of a v2 file, named by element symbol.
pub(super) fn species_list(species_z: &[u8]) -> String {
    let v: Vec<String> = species_z
        .iter()
        .enumerate()
        .map(|(i, &z)| format!("{i}:{}", symbol(z)))
        .collect();
    v.join(",")
}

pub(super) fn parse_species(s: &str, line: usize) -> Result<Vec<u8>, VoxelTallyError> {
    let mut out = Vec::new();
    for (i, item) in s.split(',').enumerate() {
        let item = item.trim();
        let z = item
            .split_once(':')
            .filter(|(idx, _)| idx.parse::<usize>() == Ok(i))
            .and_then(|(_, sym)| element_by_symbol(sym))
            .ok_or_else(|| parse_err(line, format!("cannot parse the species {item:?}")))?
            .z;
        out.push(z);
    }
    Ok(out)
}

/// Names of the defect columns: per species `vacancies_<i>_<symbol>`,
/// `interstitials_<i>_<symbol>`, `replacements_<i>_<symbol>`.
pub(super) fn defect_columns(species_z: &[u8]) -> Vec<String> {
    let mut out = Vec::new();
    for (i, &z) in species_z.iter().enumerate() {
        for kind in ["vacancies", "interstitials", "replacements"] {
            out.push(format!("{kind}_{i}_{}", symbol(z)));
        }
    }
    out
}

pub(super) fn defect_values(d: &[SpeciesDefects]) -> impl Iterator<Item = u64> + '_ {
    d.iter()
        .flat_map(|s| [s.vacancies, s.interstitials, s.replacements])
}

pub(super) fn defects_from_values(v: &[u64]) -> Vec<SpeciesDefects> {
    v.chunks(3)
        .map(|c| SpeciesDefects {
            vacancies: c[0],
            interstitials: c[1],
            replacements: c[2],
        })
        .collect()
}

/// The banner line of a damage-export file (see `docs/damage-export-format.md`).
pub const EXPORT_BANNER: &str = "# damage export v2";

/// Banner text shared by every version of the format, used to recognise a
/// file of another version and refuse it with a clear error.
const EXPORT_BANNER_PREFIX: &str = "# damage export v";

/// Banner of the retired version 1 (written by earlier releases).
const EXPORT_BANNER_V1: &str = "# lindhard damage export v1";

/// Version of the damage-export format, the `format_version` header key.
pub const EXPORT_FORMAT_VERSION: u32 = 2;

/// Name of the per-voxel mass column of the damage export.
const MASS_COLUMN: &str = "mass_kg";

/// The `producer` header value written by this library.
pub const EXPORT_PRODUCER: &str = "lindhard";

/// Where a damage-export file came from: the header keys beyond the grid and
/// the tallies. The CSV is an exchange format; these fields let a reader tie
/// a file to the run that made it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ExportProvenance {
    /// The program that wrote the file ([`EXPORT_PRODUCER`] for this library).
    pub producer: String,
    /// The engine that produced the map: `"ion"` or `"electron"`.
    pub engine: String,
    /// `lindhard` version that wrote the file ([`crate::VERSION`]).
    pub lindhard_version: String,
    /// Root seed of the run.
    pub seed: u64,
    /// SHA-256 (lower-case hex) of the resolved input echo, or of whatever
    /// canonical input the caller defines; it must not be empty.
    pub input_sha256: String,
}

impl ExportProvenance {
    /// Provenance for a run of `engine` with the given seed and input hash,
    /// stamped with this library's version.
    pub fn new(engine: &str, seed: u64, input_sha256: &str) -> Self {
        Self {
            producer: EXPORT_PRODUCER.to_string(),
            engine: engine.to_string(),
            lindhard_version: crate::VERSION.to_string(),
            seed,
            input_sha256: input_sha256.to_string(),
        }
    }
}

impl VoxelReport {
    /// Write the CSV export: a `# key = value` header, a column row, then one
    /// row per occupied voxel (indices, centre in m, tallies; energies in
    /// eV). See the [module docs](super).
    pub fn write_csv<W: Write>(&self, w: W) -> io::Result<()> {
        self.write_csv_inner(w, None)
    }

    /// Write the damage-export file: the [`Self::write_csv`] layout under the
    /// [`EXPORT_BANNER`], with the provenance keys in the header and a
    /// `mass_kg` column after `deposited_ev` (empty where the mass was not
    /// attached; `docs/damage-export-format.md`). Floats are the shortest text that
    /// reads back to the same bits, so [`Self::read_export_csv`] returns the
    /// report unchanged.
    pub fn write_export_csv<W: Write>(&self, w: W, p: &ExportProvenance) -> io::Result<()> {
        self.write_csv_inner(w, Some(p))
    }

    /// The damage-export file as a string.
    pub fn to_export_csv(&self, p: &ExportProvenance) -> String {
        let mut buf = Vec::new();
        self.write_export_csv(&mut buf, p)
            .expect("writing to a Vec");
        String::from_utf8(buf).expect("the CSV is ASCII")
    }

    fn write_csv_inner<W: Write>(
        &self,
        mut w: W,
        export: Option<&ExportProvenance>,
    ) -> io::Result<()> {
        let g = &self.grid;
        let o = &self.outside;
        let v2 = !self.species_z.is_empty();
        if let Some(p) = export {
            writeln!(w, "{EXPORT_BANNER}")?;
            writeln!(w, "# format_version = {EXPORT_FORMAT_VERSION}")?;
            writeln!(w, "# producer = {}", p.producer)?;
            writeln!(w, "# engine = {}", p.engine)?;
            writeln!(w, "# lindhard_version = {}", p.lindhard_version)?;
            writeln!(w, "# seed = {}", p.seed)?;
            writeln!(w, "# input_sha256 = {}", p.input_sha256)?;
        } else {
            writeln!(w, "# lindhard voxel tally v{}", if v2 { 2 } else { 1 })?;
        }
        writeln!(w, "# origin_m = {}", join3(g.origin_m))?;
        writeln!(w, "# spacing_m = {}", join3(g.spacing_m))?;
        writeln!(w, "# dims = {},{},{}", g.dims[0], g.dims[1], g.dims[2])?;
        writeln!(w, "# histories = {}", self.histories)?;
        writeln!(
            w,
            "# outside = {},{},{:e},{:e},{:e}",
            o.implanted, o.displacements, o.electronic_ev, o.lattice_ev, o.rest_ev
        )?;
        let mut columns: Vec<String> = CSV_COLUMNS.iter().map(|c| (*c).to_string()).collect();
        if export.is_some() {
            columns.push(MASS_COLUMN.to_string());
        }
        if v2 {
            writeln!(w, "# species = {}", species_list(&self.species_z))?;
            let od: Vec<String> = defect_values(&self.outside_defects)
                .map(|n| n.to_string())
                .collect();
            writeln!(w, "# outside_defects = {}", od.join(","))?;
            columns.extend(defect_columns(&self.species_z));
        }
        writeln!(w, "{}", columns.join(","))?;
        for v in &self.voxels {
            let c = g.center_m(v.index);
            let t = &v.cell;
            write!(
                w,
                "{},{},{},{:e},{:e},{:e},{},{},{:e},{:e},{:e},{:e}",
                v.index[0],
                v.index[1],
                v.index[2],
                c[0],
                c[1],
                c[2],
                t.implanted,
                t.displacements,
                t.electronic_ev,
                t.lattice_ev,
                t.rest_ev,
                t.deposited_ev()
            )?;
            if export.is_some() {
                match v.mass_kg {
                    Some(m) => write!(w, ",{m:e}")?,
                    None => write!(w, ",")?,
                }
            }
            for n in defect_values(&v.defects) {
                write!(w, ",{n}")?;
            }
            writeln!(w)?;
        }
        Ok(())
    }

    /// The CSV export as a string.
    pub fn to_csv(&self) -> String {
        let mut buf = Vec::new();
        self.write_csv(&mut buf).expect("writing to a Vec");
        String::from_utf8(buf).expect("the CSV is ASCII")
    }

    /// Read back a file written by [`Self::write_csv`].
    pub fn read_csv(text: &str) -> Result<Self, VoxelTallyError> {
        Self::parse_csv(text, false).map(|(r, _)| r)
    }

    /// Read back a file written by [`Self::write_export_csv`], with its
    /// provenance. Errors if the banner, the format version or any
    /// provenance key is missing, and refuses any version but
    /// [`EXPORT_FORMAT_VERSION`] (including the retired version 1) before
    /// reading the rows.
    pub fn read_export_csv(text: &str) -> Result<(Self, ExportProvenance), VoxelTallyError> {
        let first = text.lines().map(str::trim).find(|l| !l.is_empty());
        let unsupported = |what: &str| {
            parse_err(
                1,
                format!(
                    "unsupported damage-export version {what} (this reader reads only \
                     version {EXPORT_FORMAT_VERSION})"
                ),
            )
        };
        match first {
            Some(EXPORT_BANNER) => {}
            Some(EXPORT_BANNER_V1) => return Err(unsupported("1")),
            Some(l) if l.starts_with(EXPORT_BANNER_PREFIX) => {
                return Err(unsupported(&l[EXPORT_BANNER_PREFIX.len()..]))
            }
            _ => return Err(parse_err(1, "not a damage-export file (banner missing)")),
        }
        // The version key decides the row layout, so check it before parsing.
        let declared = text
            .lines()
            .map(str::trim)
            .take_while(|l| l.is_empty() || l.starts_with('#'))
            .find_map(|l| {
                let (k, v) = l.strip_prefix('#')?.split_once('=')?;
                (k.trim() == "format_version").then(|| v.trim().to_string())
            })
            .ok_or_else(|| parse_err(1, "header is missing `format_version`"))?;
        if declared != EXPORT_FORMAT_VERSION.to_string() {
            return Err(unsupported(&declared));
        }
        let (report, keys) = Self::parse_csv(text, true)?;
        let get = |k: &str| {
            keys.get(k)
                .cloned()
                .ok_or_else(|| parse_err(1, format!("header is missing `{k}`")))
        };
        let seed = get("seed")?;
        let prov = ExportProvenance {
            producer: get("producer")?,
            engine: get("engine")?,
            lindhard_version: get("lindhard_version")?,
            seed: seed
                .parse()
                .map_err(|_| parse_err(1, format!("cannot parse the seed {seed:?}")))?,
            input_sha256: get("input_sha256")?,
        };
        Ok((report, prov))
    }

    fn parse_csv(
        text: &str,
        export: bool,
    ) -> Result<(Self, std::collections::BTreeMap<String, String>), VoxelTallyError> {
        let mut extra = std::collections::BTreeMap::new();
        let mut origin = None;
        let mut spacing = None;
        let mut dims = None;
        let mut histories = None;
        let mut outside = None;
        let mut species_z: Vec<u8> = Vec::new();
        let mut outside_defects: Option<Vec<u64>> = None;
        let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l.trim()));
        let mut header_row = None;
        for (n, line) in lines.by_ref() {
            if line.is_empty() {
                continue;
            }
            let Some(meta) = line.strip_prefix('#') else {
                header_row = Some((n, line));
                break;
            };
            let Some((key, value)) = meta.split_once('=') else {
                continue; // the format banner
            };
            match key.trim() {
                "origin_m" => origin = Some(parse3::<f64>(value, n)?),
                "spacing_m" => spacing = Some(parse3::<f64>(value, n)?),
                "dims" => dims = Some(parse3::<usize>(value, n)?),
                "histories" => histories = Some(num::<u64>(value, n)?),
                "outside" => {
                    let f: Vec<&str> = value.split(',').collect();
                    if f.len() != 5 {
                        return Err(parse_err(n, "outside needs five values"));
                    }
                    outside = Some(VoxelCell {
                        implanted: num(f[0], n)?,
                        displacements: num(f[1], n)?,
                        electronic_ev: num(f[2], n)?,
                        lattice_ev: num(f[3], n)?,
                        rest_ev: num(f[4], n)?,
                    });
                }
                "species" => species_z = parse_species(value, n)?,
                "outside_defects" => {
                    outside_defects = Some(
                        value
                            .split(',')
                            .map(|t| num::<u64>(t, n))
                            .collect::<Result<_, _>>()?,
                    );
                }
                k @ ("format_version" | "producer" | "engine" | "lindhard_version" | "seed"
                | "input_sha256")
                    if export =>
                {
                    extra.insert(k.to_string(), value.trim().to_string());
                }
                other => return Err(parse_err(n, format!("unknown header key {other:?}"))),
            }
        }
        let missing = |what: &str| parse_err(1, format!("header is missing `{what}`"));
        let grid = VoxelTallyGrid::new(
            origin.ok_or_else(|| missing("origin_m"))?,
            spacing.ok_or_else(|| missing("spacing_m"))?,
            dims.ok_or_else(|| missing("dims"))?,
        )?;
        let (hn, header_row) = header_row.ok_or_else(|| parse_err(1, "no column row"))?;
        let mut expected: Vec<String> = CSV_COLUMNS.iter().map(|c| (*c).to_string()).collect();
        if export {
            expected.push(MASS_COLUMN.to_string());
        }
        // Columns before the defect columns.
        let fixed = expected.len();
        expected.extend(defect_columns(&species_z));
        if header_row != expected.join(",") {
            return Err(parse_err(hn, "unexpected column row"));
        }
        let outside_defects = match outside_defects {
            Some(v) if v.len() == 3 * species_z.len() => defects_from_values(&v),
            Some(_) => {
                return Err(parse_err(
                    1,
                    "outside_defects needs three values per species",
                ))
            }
            None if species_z.is_empty() => Vec::new(),
            None => return Err(parse_err(1, "header is missing `outside_defects`")),
        };
        let mut voxels: Vec<VoxelRecord> = Vec::new();
        for (n, line) in lines {
            if line.is_empty() {
                continue;
            }
            let f: Vec<&str> = line.split(',').collect();
            if f.len() != expected.len() {
                return Err(parse_err(n, "wrong number of columns"));
            }
            let index = [num(f[0], n)?, num(f[1], n)?, num(f[2], n)?];
            if (0..3).any(|a| index[a] >= grid.dims[a]) {
                return Err(parse_err(n, "voxel index outside the grid"));
            }
            let record = VoxelRecord {
                index,
                mass_kg: if export && !f[CSV_COLUMNS.len()].trim().is_empty() {
                    Some(num(f[CSV_COLUMNS.len()], n)?)
                } else {
                    None
                },
                cell: VoxelCell {
                    implanted: num(f[6], n)?,
                    displacements: num(f[7], n)?,
                    electronic_ev: num(f[8], n)?,
                    lattice_ev: num(f[9], n)?,
                    rest_ev: num(f[10], n)?,
                },
                defects: defects_from_values(
                    &f[fixed..]
                        .iter()
                        .map(|t| num::<u64>(t, n))
                        .collect::<Result<Vec<_>, _>>()?,
                ),
            };
            if let Some(last) = voxels.last() {
                if grid.flat_index(last.index) >= grid.flat_index(index) {
                    return Err(parse_err(
                        n,
                        "voxels must be in increasing flat-index order",
                    ));
                }
            }
            voxels.push(record);
        }
        let report = Self {
            grid,
            histories: histories.ok_or_else(|| missing("histories"))?,
            voxels,
            outside: outside.ok_or_else(|| missing("outside"))?,
            species_z,
            outside_defects,
        };
        Ok((report, extra))
    }
}
