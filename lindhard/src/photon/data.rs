//! Photon interaction data: NIST XCOM cross sections and EPDL2017 angular data.
//!
//! The data come from two committed files, each embedded in the library:
//!
//! * `xcom.toml`: for each element `Z = 1..=92`, the photoelectric absorption,
//!   incoherent and coherent cross sections in barns per atom against photon
//!   energy in eV, generated mechanically from the output of NIST XCOM
//!   (M. J. Berger et al., XCOM: Photon Cross Sections Database, NIST SRD 8,
//!   doi:10.18434/T48G6X) by [`CrossSectionTable::from_xcom_pages`]. XCOM
//!   prints cm²/g; the conversion to barns per atom uses the standard atomic
//!   weight of [`crate::elements`] and the Avogadro constant (see
//!   [`CrossSectionTable::from_xcom_pages`]).
//! * `epdl2017_angular.toml`: for each element, the two angular curves that
//!   XCOM does not publish, read from the Evaluated Photon Data Library (EPDL97,
//!   as distributed in EPICS2017; D. E. Cullen, IAEA-NDS-225 Rev. 1 (February
//!   2018)) file `EPDL2017.ALL`, in ENDF-6 format:
//!
//! | Curve | ENDF-6 section | Axes |
//! |---|---|---|
//! | `form_factor` | MF=27, MT=502 (atomic form factor `F(x, Z)`) | `x`, 1/Å; dimensionless |
//! | `scattering_function` | MF=27, MT=504 (incoherent scattering function `S(x, Z)`) | `x`, 1/Å; dimensionless |
//!
//! [`PhotonTable::standard`] joins the two. The transport uses the XCOM curves
//! for the probability of each process and the EPDL curves only for the
//! scattering angle (the Rayleigh angle and the Compton binding correction), so
//! the narrow-beam attenuation follows XCOM exactly.
//!
//! `x = sin(θ/2)/λ` with `λ` the photon wavelength in Å (checked against the
//! hydrogenic form factor `1/(1 + (2π a₀ x)²)²`, which the hydrogen table
//! reproduces to 4 digits).
//!
//! Format read from the ENDF-6 Formats Manual, CSEWG Document ENDF-102,
//! BNL-203218-2018-INRE (2018): a `TAB1` record is a HEAD card `[ZA, AWR, ..]`,
//! a card `[0, 0, 0, 0, NR, NP]`, `NR` interpolation pairs, then `NP` pairs
//! `(x, y)`, three per card. The EPDL2017 file tabulates every curve with one
//! interpolation region of law 2 (linear-linear) on a dense grid; the reader
//! refuses any other record.
//!
//! # What is kept
//!
//! XCOM curves keep every point XCOM printed in `1 keV ..= 1 MeV` (below the
//! 1.022 MeV pair-production threshold, which is not modelled), including its
//! absorption-edge rows, as equal-energy pairs; XCOM's own interpolation is
//! log-log. The EPDL angular curves are restricted to `x` from `1e-3` to `100`
//! 1/Å (which covers `E ≤ 1 MeV` at every angle) and thinned: a source point is
//! dropped when log-log interpolation between its kept neighbours reproduces it
//! within [`THIN_TOLERANCE`] (relative). The window ends are the source's own
//! linear interpolation there. Nothing is typed by hand.

use crate::endf6::parse_float;
use serde::{Deserialize, Serialize};
use std::path::Path;

/// Lowest photon energy of the committed tables, eV.
pub const ENERGY_MIN_EV: f64 = 1.0e3;
/// Highest photon energy of the committed tables, eV (below the 1.022 MeV
/// pair-production threshold).
pub const ENERGY_MAX_EV: f64 = 1.0e6;
/// Lowest `x` of the committed form-factor and scattering-function curves, 1/Å.
pub const X_MIN: f64 = 1.0e-3;
/// Highest `x` of the committed curves, 1/Å (`E/hc` at 1 MeV is 80.7).
pub const X_MAX: f64 = 100.0;
/// Relative error allowed when a source point is dropped by the thinning.
pub const THIN_TOLERANCE: f64 = 1.0e-3;
/// Highest element number in the table.
pub const Z_MAX: u8 = 92;

const XCOM_TOML: &str = include_str!("xcom.toml");
const EPDL2017_ANGULAR_TOML: &str = include_str!("epdl2017_angular.toml");
/// Avogadro constant in units of 1e24 per mole, so that
/// `barns = (cm²/g) · A / AVOGADRO_E24` (CODATA 2018 exact value).
const AVOGADRO_E24: f64 = 0.602_214_076;

/// Errors from reading or validating photon data.
#[derive(Debug, thiserror::Error)]
pub enum PhotonDataError {
    /// The text is not a valid table.
    #[error("photon data parse error: {0}")]
    Parse(String),
    /// A value is out of range or inconsistent.
    #[error("invalid photon data: {0}")]
    Invalid(String),
    /// A file could not be read.
    #[error("cannot read {path}: {reason}")]
    Io {
        /// The file.
        path: String,
        /// The OS error.
        reason: String,
    },
}

fn invalid(what: impl std::fmt::Display) -> PhotonDataError {
    PhotonDataError::Invalid(what.to_string())
}

/// A positive curve `y(x)` on strictly increasing `x`, except that a pair of
/// equal `x` is allowed (a discontinuity, as at an absorption edge). Evaluated
/// by log-log interpolation.
///
/// Below the first point the curve continues as the power law of its first
/// segment (for a scattering function, `S ∝ x²`; for a flat start it stays
/// constant); above the last point it stays at the last value.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "RawCurve", into = "RawCurve")]
pub struct Curve {
    x: Vec<f64>,
    y: Vec<f64>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct RawCurve {
    x: Vec<f64>,
    y: Vec<f64>,
}

impl TryFrom<RawCurve> for Curve {
    type Error = PhotonDataError;
    fn try_from(r: RawCurve) -> Result<Self, PhotonDataError> {
        Curve::new(r.x, r.y)
    }
}

impl From<Curve> for RawCurve {
    fn from(c: Curve) -> Self {
        RawCurve { x: c.x, y: c.y }
    }
}

impl Curve {
    /// Validate and build a curve: equal lengths, at least two points, all
    /// values finite, `x > 0` and `y > 0`, `x` non-decreasing with the first
    /// two points distinct and no value of `x` repeated three times.
    pub fn new(x: Vec<f64>, y: Vec<f64>) -> Result<Self, PhotonDataError> {
        if x.len() != y.len() || x.len() < 2 {
            return Err(invalid("a curve needs at least two (x, y) pairs"));
        }
        if x.iter().chain(&y).any(|v| !(v.is_finite() && *v > 0.0)) {
            return Err(invalid("curve values must be finite and positive"));
        }
        if x.windows(2).any(|w| w[1] < w[0]) || x[1] == x[0] {
            return Err(invalid(
                "curve x must not decrease and the first two points must differ",
            ));
        }
        if x.windows(3).any(|w| w[0] == w[2]) {
            return Err(invalid("curve x repeated more than twice"));
        }
        Ok(Self { x, y })
    }

    /// The abscissae.
    pub fn x(&self) -> &[f64] {
        &self.x
    }

    /// The values.
    pub fn y(&self) -> &[f64] {
        &self.y
    }

    /// Number of points.
    pub fn len(&self) -> usize {
        self.x.len()
    }

    /// Always false: a curve has at least two points.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// The value at `x > 0`: log-log interpolation; at an `x` equal to a
    /// repeated abscissa, the upper value.
    pub fn eval(&self, x: f64) -> f64 {
        let n = self.x.len();
        let i = self.x.partition_point(|&v| v <= x);
        let (a, b) = match i {
            0 => (0, 1),
            _ if i == n => return self.y[n - 1],
            _ => (i - 1, i),
        };
        loglog(self.x[a], self.y[a], self.x[b], self.y[b], x)
    }
}

/// Power law through `(xa, ya)` and `(xb, yb)` evaluated at `x`.
fn loglog(xa: f64, ya: f64, xb: f64, yb: f64, x: f64) -> f64 {
    let slope = (yb / ya).ln() / (xb / xa).ln();
    ya * (x / xa).powf(slope)
}

/// The photon data of one element.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AtomPhotonData {
    /// Atomic number.
    pub z: u8,
    /// Photoelectric (total photoionization) cross section, barns per atom
    /// against photon energy in eV.
    pub photoelectric: Curve,
    /// Incoherent (Compton) cross section, barns per atom against eV.
    pub incoherent: Curve,
    /// Coherent (Rayleigh) cross section, barns per atom against eV.
    pub coherent: Curve,
    /// Atomic form factor `F(x, Z)` against `x` in 1/Å.
    pub form_factor: Curve,
    /// Incoherent scattering function `S(x, Z)` against `x` in 1/Å.
    pub scattering_function: Curve,
}

impl AtomPhotonData {
    /// The three cross sections at `energy_ev`, barns per atom:
    /// `[photoelectric, incoherent, coherent]`.
    pub(super) fn cross_sections_barns(&self, energy_ev: f64) -> [f64; 3] {
        [
            self.photoelectric.eval(energy_ev),
            self.incoherent.eval(energy_ev),
            self.coherent.eval(energy_ev),
        ]
    }

    /// Sum of the three cross sections at `energy_ev`, barns per atom.
    pub fn total_barns(&self, energy_ev: f64) -> f64 {
        let [photoelectric, incoherent, coherent] = self.cross_sections_barns(energy_ev);
        photoelectric + incoherent + coherent
    }
}

/// Photon data for a set of elements, with its provenance.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PhotonTable {
    provenance: String,
    atoms: Vec<AtomPhotonData>,
}

impl PhotonTable {
    /// Build a table; atoms in strictly increasing `Z`, `1..=92`, and a
    /// non-blank provenance.
    pub fn new(
        provenance: impl Into<String>,
        atoms: Vec<AtomPhotonData>,
    ) -> Result<Self, PhotonDataError> {
        let provenance = provenance.into();
        if provenance.trim().is_empty() {
            return Err(invalid("provenance must not be blank"));
        }
        if atoms.is_empty() {
            return Err(invalid("photon table has no atoms"));
        }
        if atoms.iter().any(|a| a.z == 0 || a.z > Z_MAX)
            || atoms.windows(2).any(|w| w[1].z <= w[0].z)
        {
            return Err(invalid(
                "atoms must have strictly increasing Z within 1..=92",
            ));
        }
        Ok(Self { provenance, atoms })
    }

    /// Provenance string (copied into run metadata).
    pub fn provenance(&self) -> &str {
        &self.provenance
    }

    /// All atoms, increasing `Z`.
    pub fn atoms(&self) -> &[AtomPhotonData] {
        &self.atoms
    }

    /// The data of element `z`, if tabulated.
    pub fn atom(&self, z: u8) -> Option<&AtomPhotonData> {
        self.atoms
            .binary_search_by_key(&z, |a| a.z)
            .ok()
            .map(|i| &self.atoms[i])
    }

    /// Parse the TOML form.
    pub fn from_toml_str(text: &str) -> Result<Self, PhotonDataError> {
        let t: PhotonTable =
            toml::from_str(text).map_err(|e| PhotonDataError::Parse(e.to_string()))?;
        Self::new(t.provenance, t.atoms)
    }

    /// Serialize to the TOML form.
    pub fn to_toml_string(&self) -> Result<String, PhotonDataError> {
        toml::to_string(self).map_err(|e| PhotonDataError::Parse(e.to_string()))
    }

    /// The committed table: XCOM cross sections joined with EPDL2017 angular
    /// data, `Z = 1..=92`, 1 keV to 1 MeV (see the module docs; the provenance
    /// rows are in `docs/data-provenance.md`).
    ///
    /// # Panics
    ///
    /// Never in a correct build: the embedded files are validated by the tests.
    pub fn standard() -> Self {
        let xs =
            CrossSectionTable::from_toml_str(XCOM_TOML).expect("the embedded XCOM table is valid");
        let ang = AngularTable::from_toml_str(EPDL2017_ANGULAR_TOML)
            .expect("the embedded EPDL2017 angular table is valid");
        Self::from_parts(&xs, &ang).expect("the embedded tables cover the same elements")
    }

    /// Join cross sections and angular data; both must list the same elements.
    pub fn from_parts(xs: &CrossSectionTable, ang: &AngularTable) -> Result<Self, PhotonDataError> {
        if xs.atoms.len() != ang.atoms.len()
            || xs.atoms.iter().zip(&ang.atoms).any(|(a, b)| a.z != b.z)
        {
            return Err(invalid(
                "cross-section and angular tables list different elements",
            ));
        }
        let atoms = xs
            .atoms
            .iter()
            .zip(&ang.atoms)
            .map(|(x, a)| AtomPhotonData {
                z: x.z,
                photoelectric: x.photoelectric.clone(),
                incoherent: x.incoherent.clone(),
                coherent: x.coherent.clone(),
                form_factor: a.form_factor.clone(),
                scattering_function: a.scattering_function.clone(),
            })
            .collect();
        Self::new(format!("{}; {}", xs.provenance, ang.provenance), atoms)
    }
}

/// The three cross-section curves of one element (XCOM).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AtomCrossSections {
    /// Atomic number.
    pub z: u8,
    /// Photoelectric absorption, barns per atom against photon energy in eV.
    pub photoelectric: Curve,
    /// Incoherent (Compton) cross section, barns per atom against eV.
    pub incoherent: Curve,
    /// Coherent (Rayleigh) cross section, barns per atom against eV.
    pub coherent: Curve,
}

/// The two angular curves of one element (EPDL2017).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AtomAngularData {
    /// Atomic number.
    pub z: u8,
    /// Atomic form factor `F(x, Z)` against `x` in 1/Å.
    pub form_factor: Curve,
    /// Incoherent scattering function `S(x, Z)` against `x` in 1/Å.
    pub scattering_function: Curve,
}

fn check_z_sequence(zs: impl Iterator<Item = u8> + Clone) -> Result<(), PhotonDataError> {
    if zs.clone().ne(1..=Z_MAX) {
        return Err(invalid(
            "a table must list every element Z = 1..=92 in order",
        ));
    }
    Ok(())
}

/// XCOM cross sections, `Z = 1..=92`, with provenance.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrossSectionTable {
    provenance: String,
    atoms: Vec<AtomCrossSections>,
}

impl CrossSectionTable {
    /// Provenance string.
    pub fn provenance(&self) -> &str {
        &self.provenance
    }

    /// All atoms, increasing `Z`.
    pub fn atoms(&self) -> &[AtomCrossSections] {
        &self.atoms
    }

    /// Parse the TOML form.
    pub fn from_toml_str(text: &str) -> Result<Self, PhotonDataError> {
        let t: Self = toml::from_str(text).map_err(|e| PhotonDataError::Parse(e.to_string()))?;
        t.validated()
    }

    /// Serialize to the TOML form.
    pub fn to_toml_string(&self) -> Result<String, PhotonDataError> {
        toml::to_string(self).map_err(|e| PhotonDataError::Parse(e.to_string()))
    }

    fn validated(self) -> Result<Self, PhotonDataError> {
        if self.provenance.trim().is_empty() {
            return Err(invalid("provenance must not be blank"));
        }
        check_z_sequence(self.atoms.iter().map(|a| a.z))?;
        Ok(self)
    }

    /// Build the table from the saved XCOM result pages of `Z = 1..=92`
    /// (`pages[z - 1]` is the HTML of the "Photon Cross Sections" page XCOM
    /// returns for a single element, standard energy grid plus absorption
    /// edges, 1 keV to 1 MeV, "Hand" output).
    ///
    /// Each table row has the shell label (edge rows only), the photon energy
    /// in MeV and the coherent, incoherent, photoelectric, nuclear-field pair,
    /// electron-field pair, total-with-coherent and total-without-coherent
    /// cross sections in cm²/g. The first three cross-section columns are kept;
    /// the pair-production and total columns are not read. Energy goes to eV.
    /// A cross section in cm²/g becomes barns per atom as `σ = (μ/ρ) · A / N_A`
    /// with `A` the standard atomic weight of `crate::elements` (g/mol; our
    /// choice: XCOM's page does not print the weights it used, so the result
    /// can differ from XCOM's barns by the difference between the two weight
    /// tables, below 1e-3 relative for these elements).
    /// An edge row repeats the energy of the row before it; the pair is kept. An
    /// unlabelled grid row at the energy of the row before it is dropped.
    pub fn from_xcom_pages(pages: &[&str], provenance: &str) -> Result<Self, PhotonDataError> {
        if pages.len() != usize::from(Z_MAX) {
            return Err(invalid("need one XCOM page per element, Z = 1..=92"));
        }
        let mut atoms = Vec::with_capacity(pages.len());
        for (i, page) in pages.iter().enumerate() {
            let z = (i + 1) as u8;
            let weight = crate::elements::element(z)
                .ok_or_else(|| invalid(format!("no atomic weight for Z = {z}")))?
                .atomic_weight;
            let rows = parse_xcom_rows(page, z)?;
            let barns = |col: usize| -> Result<Curve, PhotonDataError> {
                Curve::new(
                    rows.iter().map(|r| r[0] * 1.0e6).collect(),
                    rows.iter()
                        .map(|r| r[col] * weight / AVOGADRO_E24)
                        .collect(),
                )
                .map_err(|e| invalid(format!("Z = {z}: {e}")))
            };
            atoms.push(AtomCrossSections {
                z,
                coherent: barns(1)?,
                incoherent: barns(2)?,
                photoelectric: barns(3)?,
            });
        }
        Self {
            provenance: provenance.to_string(),
            atoms,
        }
        .validated()
    }
}

/// EPDL2017 angular curves, `Z = 1..=92`, with provenance.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AngularTable {
    provenance: String,
    atoms: Vec<AtomAngularData>,
}

impl AngularTable {
    /// Provenance string.
    pub fn provenance(&self) -> &str {
        &self.provenance
    }

    /// All atoms, increasing `Z`.
    pub fn atoms(&self) -> &[AtomAngularData] {
        &self.atoms
    }

    /// Parse the TOML form.
    pub fn from_toml_str(text: &str) -> Result<Self, PhotonDataError> {
        let t: Self = toml::from_str(text).map_err(|e| PhotonDataError::Parse(e.to_string()))?;
        if t.provenance.trim().is_empty() {
            return Err(invalid("provenance must not be blank"));
        }
        check_z_sequence(t.atoms.iter().map(|a| a.z))?;
        Ok(t)
    }

    /// Serialize to the TOML form.
    pub fn to_toml_string(&self) -> Result<String, PhotonDataError> {
        toml::to_string(self).map_err(|e| PhotonDataError::Parse(e.to_string()))
    }

    /// Read the form factor and scattering function of every element
    /// `Z = 1..=92` from an `EPDL2017.ALL` file's text (ENDF-6; see the module
    /// docs) and thin them. `provenance` names the file, edition and retrieval.
    pub fn from_epdl_endf6_str(text: &str, provenance: &str) -> Result<Self, PhotonDataError> {
        let sections = read_sections(text)?;
        let mut atoms = Vec::new();
        for z in 1..=Z_MAX {
            let get = |mt: u32| -> Result<Curve, PhotonDataError> {
                let pts = sections.get(&(z, 27, mt)).ok_or_else(|| {
                    invalid(format!("Z = {z}: no section MF=27 MT={mt} in the file"))
                })?;
                windowed_thinned(pts, X_MIN, X_MAX)
                    .map_err(|e| invalid(format!("Z = {z}, MF=27 MT={mt}: {e}")))
            };
            atoms.push(AtomAngularData {
                z,
                form_factor: get(502)?,
                scattering_function: get(504)?,
            });
        }
        let t = Self {
            provenance: provenance.to_string(),
            atoms,
        };
        if t.provenance.trim().is_empty() {
            return Err(invalid("provenance must not be blank"));
        }
        Ok(t)
    }

    /// [`AngularTable::from_epdl_endf6_str`] on a file.
    pub fn from_epdl_endf6_file(
        path: impl AsRef<Path>,
        provenance: &str,
    ) -> Result<Self, PhotonDataError> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path).map_err(|e| PhotonDataError::Io {
            path: path.display().to_string(),
            reason: e.to_string(),
        })?;
        Self::from_epdl_endf6_str(&text, provenance)
    }
}

/// The numeric rows of an XCOM page: `[E_MeV, coherent, incoherent,
/// photoelectric]` in cm²/g, in page order. A row is a `<tr>` with nine cells
/// whose last eight parse as numbers (the first is the edge label or empty).
fn parse_xcom_rows(page: &str, z: u8) -> Result<Vec<[f64; 4]>, PhotonDataError> {
    let check = format!("Atomic Number : {z}");
    if !page.contains(&check) {
        return Err(invalid(format!("page is not XCOM's page for Z = {z}")));
    }
    let mut rows: Vec<[f64; 4]> = Vec::new();
    for tr in page.split("<tr").skip(1) {
        let tr = tr.split("</tr>").next().unwrap_or("");
        let cells: Vec<&str> = tr
            .split("<td")
            .skip(1)
            .map(|c| {
                let c = c.split_once('>').map_or("", |p| p.1);
                c.split("</td>").next().unwrap_or("").trim()
            })
            .collect();
        if cells.len() != 9 {
            continue;
        }
        let nums: Option<Vec<f64>> = cells[1..].iter().map(|c| c.parse::<f64>().ok()).collect();
        let Some(n) = nums else { continue };
        let row = [n[0], n[1], n[2], n[3]];
        // A standard-grid point (no shell label) that lands on the energy of
        // the row before it is the edge row's own energy on the grid; the
        // labelled edge row carries the value just above the edge, so the grid
        // point is dropped.
        if cells[0].is_empty() && rows.last().is_some_and(|r| r[0] == row[0]) {
            continue;
        }
        rows.push(row);
    }
    if rows.len() < 20 {
        return Err(invalid(format!(
            "Z = {z}: only {} XCOM rows found",
            rows.len()
        )));
    }
    Ok(rows)
}

type SectionKey = (u8, u32, u32);
type Sections = std::collections::BTreeMap<SectionKey, Vec<(f64, f64)>>;
/// The cards of one section being collected: (line number, first 66 columns).
type OpenSection<'a> = Option<(SectionKey, Vec<(usize, &'a str)>)>;

/// Every `TAB1` section of MF 27 (MT 502, 504),
/// keyed by `(Z, MF, MT)`, for `Z <= 92`.
fn read_sections(text: &str) -> Result<Sections, PhotonDataError> {
    const WANTED: [(u32, u32); 2] = [(27, 502), (27, 504)];
    let mut out = Sections::new();
    let mut cur: OpenSection<'_> = None;
    let mut flush = |cur: &mut OpenSection<'_>| match cur.take() {
        Some((key, cards)) => parse_tab1(&cards).map(|pts| {
            out.insert(key, pts);
        }),
        None => Ok(()),
    };
    for (i, line) in text.lines().enumerate() {
        let line = line.trim_end_matches('\r');
        if line.len() < 75 || !line.is_ascii() {
            continue;
        }
        let num = |a: usize, b: usize| line[a..b].trim().parse::<u32>().ok();
        let (Some(mat), Some(mf), Some(mt)) = (num(66, 70), num(70, 72), num(72, 75)) else {
            continue;
        };
        let key = (mat / 100, mf, mt);
        let wanted = WANTED.contains(&(mf, mt)) && (1..=u32::from(Z_MAX)).contains(&key.0);
        if !wanted {
            flush(&mut cur)?;
            continue;
        }
        let key = (key.0 as u8, mf, mt);
        match &mut cur {
            Some((k, cards)) if *k == key => cards.push((i + 1, &line[..66])),
            _ => {
                flush(&mut cur)?;
                cur = Some((key, vec![(i + 1, &line[..66])]));
            }
        }
    }
    flush(&mut cur)?;
    Ok(out)
}

fn parse_tab1(cards: &[(usize, &str)]) -> Result<Vec<(f64, f64)>, PhotonDataError> {
    let perr =
        |line: usize, what: &str| PhotonDataError::Parse(format!("ENDF line {line}: {what}"));
    if cards.len() < 4 {
        return Err(perr(cards[0].0, "TAB1 record too short"));
    }
    let field = |k: usize, f: usize| -> Result<f64, PhotonDataError> {
        let (ln, c) = cards[k];
        let raw = c.get(11 * f..11 * (f + 1)).unwrap_or("");
        parse_float(raw).ok_or_else(|| perr(ln, &format!("field {} is not a number", f + 1)))
    };
    let (nr, np) = (field(1, 4)?, field(1, 5)?);
    if nr != 1.0 {
        return Err(perr(cards[1].0, "more than one interpolation region"));
    }
    if field(2, 1)? != 2.0 || field(2, 0)? != np {
        return Err(perr(
            cards[2].0,
            "interpolation law is not 2 (linear-linear) over the whole table",
        ));
    }
    let np = np as usize;
    if cards.len() != 3 + np.div_ceil(3) {
        return Err(perr(
            cards[0].0,
            "TAB1 point count does not match its cards",
        ));
    }
    let mut pts = Vec::with_capacity(np);
    for k in 0..np {
        let (card, f) = (3 + k / 3, 2 * (k % 3));
        pts.push((field(card, f)?, field(card, f + 1)?));
    }
    Ok(pts)
}

/// Source linear-linear value at `x` between points (the law of the file).
fn lin_at(pts: &[(f64, f64)], x: f64) -> f64 {
    let i = pts.partition_point(|p| p.0 <= x).clamp(1, pts.len() - 1);
    let ((xa, ya), (xb, yb)) = (pts[i - 1], pts[i]);
    ya + (yb - ya) * (x - xa) / (xb - xa)
}

/// Clip to `[lo, hi]` (ends from the source's own interpolation) and thin.
fn windowed_thinned(pts: &[(f64, f64)], lo: f64, hi: f64) -> Result<Curve, PhotonDataError> {
    if pts.first().is_none_or(|p| p.0 > lo) || pts.last().is_none_or(|p| p.0 < hi) {
        return Err(invalid("source does not cover the window"));
    }
    let mut w = vec![(lo, lin_at(pts, lo))];
    w.extend(pts.iter().copied().filter(|p| p.0 > lo && p.0 < hi));
    w.push((hi, lin_at(pts, hi)));
    let kept = thin(&w, THIN_TOLERANCE);
    Curve::new(
        kept.iter().map(|p| p.0).collect(),
        kept.iter().map(|p| p.1).collect(),
    )
}

/// Greedy thinning: keep a point only when log-log interpolation between the
/// kept neighbours misses it by more than `tol` (relative). Equal-`x` pairs
/// and the ends are always kept.
fn thin(w: &[(f64, f64)], tol: f64) -> Vec<(f64, f64)> {
    let n = w.len();
    let mut must = vec![false; n];
    must[0] = true;
    must[n - 1] = true;
    for k in 0..n - 1 {
        if w[k].0 == w[k + 1].0 {
            must[k] = true;
            must[k + 1] = true;
        }
    }
    let mut out = vec![w[0]];
    let mut a = 0;
    while a < n - 1 {
        let mut b = a + 1;
        while b + 1 < n && !must[b] && segment_ok(w, a, b + 1, tol) {
            b += 1;
        }
        out.push(w[b]);
        a = b;
    }
    out
}

/// Whether the power law through `w[a]` and `w[b]` reproduces `w[a+1..b]`.
fn segment_ok(w: &[(f64, f64)], a: usize, b: usize, tol: f64) -> bool {
    if w[b].0 == w[a].0 {
        return false;
    }
    (a + 1..b).all(|k| {
        let v = loglog(w[a].0, w[a].1, w[b].0, w[b].1, w[k].0);
        (v - w[k].1).abs() <= tol * w[k].1
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curve_interpolates_log_log_and_keeps_edges() {
        // y = x^2 exactly, then a jump at x = 4 (equal-x pair).
        let c = Curve::new(
            vec![1.0, 2.0, 4.0, 4.0, 8.0],
            vec![1.0, 4.0, 16.0, 32.0, 128.0],
        )
        .unwrap();
        assert!((c.eval(3.0) - 9.0).abs() < 1e-12);
        assert_eq!(c.eval(4.0), 32.0); // upper value at the edge
        assert!((c.eval(3.999_999) / 16.0 - 1.0).abs() < 1e-5); // lower side of the edge
        assert!((c.eval(0.5) - 0.25).abs() < 1e-12); // first-segment power law
        assert_eq!(c.eval(100.0), 128.0); // clamped above
    }

    #[test]
    fn curve_validation() {
        assert!(Curve::new(vec![1.0], vec![1.0]).is_err());
        assert!(Curve::new(vec![1.0, 2.0], vec![1.0, 0.0]).is_err());
        assert!(Curve::new(vec![2.0, 1.0], vec![1.0, 1.0]).is_err());
        assert!(Curve::new(vec![1.0, 1.0], vec![1.0, 1.0]).is_err());
        assert!(Curve::new(vec![1.0, 2.0, 2.0, 2.0], vec![1.0; 4]).is_err());
    }

    #[test]
    fn thinning_keeps_edges_and_bounds_the_error() {
        let mut w = Vec::new();
        for i in 0..400 {
            let e = 1.0e3 * 10f64.powf(3.0 * f64::from(i) / 399.0);
            // A K-like edge at 1e4 with a different power law on each side.
            let y = if e < 1.0e4 {
                e.powf(-2.5)
            } else {
                20.0 * e.powf(-2.8)
            };
            w.push((e, y));
            if i == 133 {
                w.push((e, 7.0 * y)); // equal-x pair
            }
        }
        let kept = thin(&w, 1e-3);
        assert!(kept.len() < w.len() / 10, "kept {}", kept.len());
        assert!(kept.windows(2).any(|p| p[0].0 == p[1].0), "edge pair lost");
        let c = Curve::new(
            kept.iter().map(|p| p.0).collect(),
            kept.iter().map(|p| p.1).collect(),
        )
        .unwrap();
        for p in w.windows(2).filter(|p| p[0].0 != p[1].0).map(|p| p[0]) {
            assert!((c.eval(p.0) / p.1 - 1.0).abs() < 2e-3, "at {}", p.0);
        }
    }

    #[test]
    fn tab1_parser_reads_a_record() {
        let card = |s: &str, ln: u32| format!("{s:<66} 10027502{ln:>5}\n");
        let mut text = String::new();
        text += &card(
            " 1000.00000 .999242000          0          0          0          0",
            1,
        );
        text += &card(
            " 0.0        0.0                 0          0          1          2",
            2,
        );
        text += &card("          2          2", 3);
        text += &card(" 1.00000000 4.52522E-6 2.00000000 7.39734-5", 4);
        let s = read_sections(&text).unwrap();
        assert_eq!(s[&(1, 27, 502)], vec![(1.0, 4.52522e-6), (2.0, 7.39734e-5)]);
    }

    #[test]
    fn tab1_parser_refuses_other_interpolation() {
        let card = |s: &str, ln: u32| format!("{s:<66} 10027502{ln:>5}\n");
        let mut text = String::new();
        text += &card(
            " 1000.00000 .999242000          0          0          0          0",
            1,
        );
        text += &card(
            " 0.0        0.0                 0          0          1          2",
            2,
        );
        text += &card("          2          5", 3);
        text += &card(" 1.00000000 4.52522E-6 2.00000000 7.39734-5", 4);
        assert!(read_sections(&text).is_err());
    }
}
