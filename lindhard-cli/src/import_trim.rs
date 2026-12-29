//! Layout source: Ziegler, Biersack and Ziegler, SRIM (2008), chapter 8
//! (pp. 8-3, 8-5, 8-8 and 8-27–8-29, Tables 8-5 and 8-6) and chapter 9
//! (pp. 9-5–9-7, Table 9-1), in the chapters published on srim.org.
//! The text headings occupy fixed lines. In the book the disk heading wraps
//! for printing but takes one line in the file (p. 9-6).

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::ops::RangeInclusive;
use std::path::Path;

use anyhow::{anyhow, ensure, Context, Result};
use lindhard::elements::{element, Element};
use lindhard::input::{BeamSpec, Input, LayerSpec, MaterialRef, RunSpec, TargetSpec};
use lindhard::material::{ElementSpec, Material, MaterialSpec};
use lindhard_cli::publish::publish_text;
use serde::Serialize;

#[derive(Serialize)]
struct Imported {
    beam: BeamSpec,
    materials: BTreeMap<String, MaterialSpec>,
    target: TargetSpec,
    physics: Physics,
    run: RunSpec,
}

#[derive(Serialize)]
struct Physics {
    follow_recoils: bool,
    primary_cutoff_ev: f64,
    recoil_cutoff_ev: f64,
}

pub(super) fn run(path: &Path, out: Option<&Path>) -> Result<()> {
    let bytes = std::fs::read(path).with_context(|| format!("reading {}", path.display()))?;
    let text = std::str::from_utf8(&bytes).map_err(|err| {
        let line = bytes[..err.valid_up_to()].split(|&b| b == b'\n').count();
        anyhow!("{} line {line}: invalid UTF-8", path.display())
    })?;
    let (toml, warnings) = convert(text).with_context(|| format!("reading {}", path.display()))?;
    for warning in warnings {
        eprintln!("warning: {} {warning}", path.display());
    }
    match out {
        Some(path) => publish_text(path, &toml),
        None => io::stdout()
            .lock()
            .write_all(toml.as_bytes())
            .context("writing TOML to stdout"),
    }
}

fn convert(text: &str) -> Result<(String, Vec<String>)> {
    let mut rows = Rows::new(text);
    let mut warnings = Vec::new();
    let banner = rows.next("TRIM version banner")?;
    banner.warn(&mut warnings, "version banner", "no TOML field");

    let row = rows.labelled("projectile")?;
    let [z, mass, kev, angle, histories, bragg, autosave] = row.columns()?;
    let ion = row.element(z)?;
    let mass_amu = row.positive(mass, "projectile mass")?;
    let energy_ev = row.positive(kev, "beam energy")? * 1000.0;
    let primary_cutoff_ev = 5.0_f64.min(energy_ev / 2.0);
    ensure!(
        energy_ev.is_finite() && primary_cutoff_ev > 0.0,
        row.error("beam energy is outside the representable range in eV")
    );
    let tilt_deg = row.number(angle, "incident angle")?;
    ensure!(
        (0.0..90.0).contains(&tilt_deg),
        row.error("incident angle must be in [0, 90) degrees")
    );
    let ions = row.integer_in(histories, "number of ions", 1..=9_999_999)?;
    row.ignored_number(bragg, "beam Bragg correction", &mut warnings)?;
    row.ignored_control(autosave, "autosave interval", 1..=32_000, &mut warnings)?;

    let row = rows.labelled("calculation settings")?;
    let calculation: Vec<_> = row.text.split_whitespace().collect();
    let (mode, seed) = match calculation.as_slice() {
        [mode, seed] => (*mode, *seed),
        [mode, seed, reminders] => {
            row.ignored_number(reminders, "reminders", &mut warnings)?;
            (*mode, *seed)
        }
        _ => return Err(row.error("expected calculation type, seed and optional reminders")),
    };
    let mode = row.integer_in(mode, "calculation type", 1..=7)?;
    if !matches!(mode, 1 | 2) {
        row.warn(
            &mut warnings,
            "calculation type",
            format_args!("{mode} has no equivalent; using a full ion cascade"),
        );
    }
    let seed = match row.integer_in(seed, "random seed", 0..=999_999_999)? {
        0 => {
            const DEFAULT_SEED: u64 = 716_381;
            row.warn(
                &mut warnings,
                "random seed",
                format_args!("using TRIM's default seed {DEFAULT_SEED}"),
            );
            DEFAULT_SEED
        }
        seed => seed,
    };

    let disk = rows.labelled("disk output controls")?;
    let [ranges, backscattered, transmitted, sputtered, collisions, exyz] = disk.columns()?;
    for (field, token, max) in [
        ("ranges disk output", ranges, 1),
        ("backscattered ions disk output", backscattered, 1),
        ("transmitted ions disk output", transmitted, 1),
        ("sputtered atoms disk output", sputtered, 1),
        ("collisions disk output", collisions, 2),
    ] {
        disk.ignored_control(token, field, 0..=max, &mut warnings)?;
    }
    disk.nonnegative(exyz, "EXYZ disk output")?;
    disk.warn_unmapped(&mut warnings, "EXYZ disk output", exyz);

    let target = rows.labelled("target description and counts")?;
    let (before, _, counts) = target.quoted()?;
    ensure!(
        before.is_empty(),
        target.error("expected a quoted target description")
    );
    target.warn(&mut warnings, "target description", "no TOML field");
    let [atom_count, layer_count] = counts.columns()?;
    let atom_count = counts.count(atom_count, "target atom count")?;
    let layer_count = counts.count(layer_count, "layer count")?;

    let plot = rows.labelled("plot controls")?;
    let [kind, min, max] = plot.columns()?;
    plot.ignored_control(kind, "plot type", 0..=5, &mut warnings)?;
    plot.ignored_number(min, "plot minimum depth", &mut warnings)?;
    plot.ignored_number(max, "plot maximum depth", &mut warnings)?;

    rows.next("target atom heading")?;
    let mut elements = Vec::new();
    for index in 1..=atom_count {
        let row = rows.next("target atom")?;
        let [z, mass] = row.atom_columns()?;
        elements.push((row, row.element(z)?));
        row.positive(mass, "target atom mass")?;
        row.warn(
            &mut warnings,
            format_args!("target atom {index} mass"),
            "using the element's standard atomic weight",
        );
    }

    rows.next("layer heading")?;
    rows.next("layer units")?;
    let raw_layers = (1..=layer_count)
        .map(|index| read_layer(rows.next("layer")?, index, atom_count))
        .collect::<Result<Vec<_>>>()?;
    let used: Vec<_> = (0..atom_count)
        .map(|i| raw_layers.iter().any(|layer| layer.fractions[i] > 0.0))
        .collect();
    let mut first_recoil_atom = BTreeMap::new();
    for (i, (row, atom)) in elements.iter().enumerate() {
        let index = i + 1;
        if !used[i] {
            row.warn(
                &mut warnings,
                format_args!("target atom {index} atomic number"),
                format_args!("{} has zero concentration in all layers", atom.symbol),
            );
            continue;
        }
        let (first, line) = *first_recoil_atom
            .entry(atom.z)
            .or_insert((index, row.number));
        if first != index {
            row.warn(
                &mut warnings,
                format_args!("target atom {index} recoil population"),
                format_args!(
                    "lindhard combines {} recoils with target atom {first} (line {line})",
                    atom.symbol
                ),
            );
        }
    }

    let phase = rows.labelled("layer phases")?;
    for (index, token) in phase.fields(layer_count)?.into_iter().enumerate() {
        let flag = phase.integer(token, "layer phase")?;
        ensure!(
            flag <= 1,
            phase.error("layer phase must be 0 (solid) or 1 (gas)")
        );
        if flag == 1 {
            phase.warn(
                &mut warnings,
                format_args!("layer {} gas phase", index + 1),
                "TRIM gives no gas state; using the supplied density as a solid",
            );
        }
    }
    let compound = rows.labelled("target compound corrections")?;
    for (index, token) in compound.fields(layer_count)?.into_iter().enumerate() {
        compound.ignored_number(
            token,
            format_args!("layer {} compound correction", index + 1),
            &mut warnings,
        )?;
    }
    let displacement = rows.energies("displacement energy", &used, &mut warnings)?;
    let lattice = rows.energies("lattice binding energy", &used, &mut warnings)?;
    let surface = rows.energies("surface binding energy", &used, &mut warnings)?;
    let version = rows.labelled("stopping power version")?;
    let [selector] = version.columns()?;
    version.ignored_control(selector, "stopping power version", 0..=1, &mut warnings)?;
    rows.end()?;

    let mut materials = BTreeMap::new();
    let mut layers = Vec::new();
    for (index, layer) in raw_layers.into_iter().enumerate() {
        let key = format!("layer_{}", index + 1);
        let components = layer
            .fractions
            .into_iter()
            .enumerate()
            .filter(|&(_, fraction)| fraction > 0.0)
            .map(|(i, fraction)| ElementSpec {
                z: Some(elements[i].1.z),
                atom_fraction: Some(fraction),
                e_d_ev: Some(displacement[i]),
                e_b_ev: Some(lattice[i]),
                e_s_ev: Some(surface[i]),
                ..ElementSpec::default()
            })
            .collect();
        let material = MaterialSpec {
            name: Some(layer.name.to_owned()),
            density_g_cm3: Some(layer.density),
            elements: components,
            gas: None,
        };
        Material::try_from(material.clone()).map_err(|err| layer.row.error(err))?;
        materials.insert(key.clone(), material);
        layers.push(LayerSpec {
            material: MaterialRef::Name(key),
            thickness_nm: layer.thickness_nm,
        });
    }
    let imported = Imported {
        beam: BeamSpec {
            ion: ion.symbol.to_owned(),
            mass_amu: Some(mass_amu),
            energy_ev: Some(energy_ev),
            tilt_deg,
            azimuth_deg: 0.0,
            spectrum: None,
            divergence: None,
        },
        materials,
        target: TargetSpec {
            layers,
            substrate: None,
            solids: Vec::new(),
            voxels: None,
            meshes: Vec::new(),
        },
        physics: Physics {
            follow_recoils: mode != 1,
            primary_cutoff_ev,
            recoil_cutoff_ev: 2.0,
        },
        run: RunSpec {
            ions,
            seed,
            threads: None,
        },
    };
    let toml = toml::to_string_pretty(&imported)?;
    Input::from_toml_str(&toml)?
        .resolve()
        .map_err(|err| target.error(format_args!("invalid imported input: {err}")))?;
    Ok((toml, warnings))
}

struct Layer<'a> {
    row: Row<'a>,
    name: &'a str,
    thickness_nm: f64,
    density: f64,
    fractions: Vec<f64>,
}

fn read_layer(row: Row<'_>, index: usize, atom_count: usize) -> Result<Layer<'_>> {
    let (number, name, fields) = row.quoted()?;
    ensure!(
        row.integer(number, "layer number")? == index as u64,
        row.error(format_args!("expected layer number {index}"))
    );
    let values = fields.fields(atom_count.checked_add(2).context("too many target atoms")?)?;
    let thickness_nm = row.positive(values[0], "layer width")? / 10.0;
    ensure!(
        thickness_nm > 0.0,
        row.error("layer width is too small in nm")
    );
    let density = row.positive(values[1], "layer density")?;
    let fractions = values[2..]
        .iter()
        .map(|token| row.nonnegative(token, "layer stoichiometry"))
        .collect::<Result<Vec<_>>>()?;
    Ok(Layer {
        row,
        name,
        thickness_nm,
        density,
        fractions,
    })
}

struct Rows<'a> {
    lines: std::str::Lines<'a>,
    number: usize,
}

impl<'a> Rows<'a> {
    fn new(text: &'a str) -> Self {
        Self {
            lines: text.lines(),
            number: 0,
        }
    }

    fn next(&mut self, field: &str) -> Result<Row<'a>> {
        self.number += 1;
        let text = self
            .lines
            .next()
            .with_context(|| format!("line {}: missing {field}", self.number))?;
        Ok(Row {
            number: self.number,
            text,
        })
    }

    fn labelled(&mut self, field: &str) -> Result<Row<'a>> {
        self.next(field)?;
        self.next(field)
    }

    fn energies(
        &mut self,
        field: &str,
        used: &[bool],
        warnings: &mut Vec<String>,
    ) -> Result<Vec<f64>> {
        let row = self.labelled(field)?;
        row.fields(used.len())?
            .into_iter()
            .enumerate()
            .map(|(i, token)| {
                if !used[i] {
                    row.warn(
                        warnings,
                        format_args!("target atom {} {field}", i + 1),
                        "the atom has zero concentration in all layers",
                    );
                }
                row.nonnegative(token, field)
            })
            .collect()
    }

    fn end(self) -> Result<()> {
        if let Some(offset) = self
            .lines
            .into_iter()
            .position(|line| !line.trim().is_empty())
        {
            anyhow::bail!(
                "line {}: unexpected data after stopping power version",
                self.number + 1 + offset
            );
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct Row<'a> {
    number: usize,
    text: &'a str,
}

impl<'a> Row<'a> {
    fn error(self, message: impl std::fmt::Display) -> anyhow::Error {
        anyhow!("line {}: {message}", self.number)
    }

    fn fields(self, count: usize) -> Result<Vec<&'a str>> {
        let fields: Vec<_> = self.text.split_whitespace().collect();
        ensure!(
            fields.len() == count,
            self.error(format_args!(
                "expected {count} fields, found {}",
                fields.len()
            ))
        );
        Ok(fields)
    }

    fn columns<const N: usize>(self) -> Result<[&'a str; N]> {
        self.fields(N)?
            .try_into()
            .map_err(|_| self.error("wrong number of fields"))
    }

    fn quoted(self) -> Result<(&'a str, &'a str, Self)> {
        let (before, rest) = self
            .text
            .split_once('"')
            .ok_or_else(|| self.error("expected a quoted description"))?;
        let (description, after) = rest
            .split_once('"')
            .ok_or_else(|| self.error("unterminated quoted description"))?;
        Ok((
            before.trim(),
            description,
            Self {
                text: after,
                ..self
            },
        ))
    }

    fn atom_columns(self) -> Result<[&'a str; 2]> {
        // In a hand-spaced "Atom N = symbol = Z mass" row the first numeric
        // token can straddle column 15. Keep that token whole.
        let words: Vec<_> = self.text.split_whitespace().collect();
        if let ["Atom", _, "=", _, "=", z, mass] = words.as_slice() {
            if z.parse::<f64>().is_ok() {
                return Ok([z, mass]);
            }
        }
        // Ignore all 14 label characters, including any embedded '=' signs.
        let fixed = self
            .text
            .char_indices()
            .nth(14)
            .map(|(i, _)| &self.text[i..]);
        let data = match fixed {
            Some(text) if text.split_whitespace().count() == 2 => text,
            _ => self
                .text
                .splitn(3, '=')
                .nth(2)
                .or(fixed)
                .ok_or_else(|| self.error("missing target atomic number and mass"))?,
        };
        Self { text: data, ..self }.columns()
    }

    fn number(self, token: &str, field: &str) -> Result<f64> {
        token
            .parse::<f64>()
            .ok()
            .filter(|n| n.is_finite())
            .ok_or_else(|| {
                self.error(format_args!(
                    "{field} must be a finite number (found {token:?})"
                ))
            })
    }

    fn positive(self, token: &str, field: &str) -> Result<f64> {
        let value = self.number(token, field)?;
        ensure!(
            value > 0.0,
            self.error(format_args!("{field} must be positive"))
        );
        Ok(value)
    }

    fn nonnegative(self, token: &str, field: &str) -> Result<f64> {
        let value = self.number(token, field)?;
        ensure!(
            value >= 0.0,
            self.error(format_args!("{field} must be non-negative"))
        );
        Ok(value)
    }

    fn integer(self, token: &str, field: &str) -> Result<u64> {
        if let Ok(value) = token.parse::<i64>() {
            if value >= 0 {
                return Ok(value as u64);
            }
        } else {
            // The book permits decimal and scientific notation for numbers.
            let value = self.number(token, field)?;
            if (0.0..i64::MAX as f64).contains(&value) && value.fract() == 0.0 {
                return Ok(value as u64);
            }
        }
        Err(self.error(format_args!(
            "{field} must be a non-negative TOML integer (found {token:?})"
        )))
    }

    fn count(self, token: &str, field: &str) -> Result<usize> {
        usize::try_from(self.integer(token, field)?)
            .ok()
            .filter(|&count| count != 0)
            .ok_or_else(|| self.error(format_args!("{field} must be a positive count")))
    }

    fn integer_in(self, token: &str, field: &str, range: RangeInclusive<u64>) -> Result<u64> {
        let value = self.integer(token, field)?;
        ensure!(
            range.contains(&value),
            self.error(format_args!(
                "{field} must be in {range:?} (found {token:?})"
            ))
        );
        Ok(value)
    }

    fn element(self, token: &str) -> Result<&'static Element> {
        u8::try_from(self.integer(token, "atomic number")?)
            .ok()
            .and_then(element)
            .ok_or_else(|| self.error(format_args!("unsupported atomic number {token:?}")))
    }

    fn warn(
        self,
        warnings: &mut Vec<String>,
        field: impl std::fmt::Display,
        reason: impl std::fmt::Display,
    ) {
        warnings.push(format!("line {}: {field}: {reason}", self.number));
    }

    fn ignored_number(
        self,
        token: &str,
        field: impl std::fmt::Display,
        warnings: &mut Vec<String>,
    ) -> Result<()> {
        let field = field.to_string();
        self.number(token, &field)?;
        self.warn_unmapped(warnings, &field, token);
        Ok(())
    }

    fn ignored_control(
        self,
        token: &str,
        field: &str,
        range: RangeInclusive<u64>,
        warnings: &mut Vec<String>,
    ) -> Result<()> {
        self.integer_in(token, field, range)?;
        self.warn_unmapped(warnings, field, token);
        Ok(())
    }

    fn warn_unmapped(self, warnings: &mut Vec<String>, field: &str, token: &str) {
        self.warn(
            warnings,
            field,
            format_args!("{token} has no TOML equivalent"),
        );
    }
}
