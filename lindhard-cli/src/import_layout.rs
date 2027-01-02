//! `lindhard import-layout`: a `[[target.solids]]` target built from a layout
//! region and a process stack (docs/cli.md, "Import: `lindhard
//! import-layout`"; the book's "Layout cross-section import" page).
//!
//! lindhard does not read GDSII or OASIS. The layout is read by the
//! `klayout-tools` package (MIT licensed) through its `klt polygons`
//! command, whose JSON output is the seam: for each `(layer, datatype)` the
//! flattened, merged polygons of a window as a hull plus holes in
//! micrometres, with the database unit and a `schema_version`. The fields
//! read here and their meaning are those of that command's documented
//! contract (`klayout_tools/data/cli/polygons.md` in the release named by
//! `tools/klayout-tools.pin`). Everything past the seam is this module:
//!
//! 1. the process stack ([`StackFile`]) and its validation;
//! 2. the checks on the export (tool version, schema version, completeness,
//!    grid, window, area);
//! 3. the cut of each merged polygon into convex pieces ([`decompose`]) and
//!    the solids built from them ([`build`]);
//! 4. the run description written out, validated by resolving it.
//!
//! **Model.** The stack is a list of planar films, front surface first. A
//! film with a `layer` is patterned by that layer's merged geometry: `mask`
//! keeps the material where the layer is drawn, `etch` removes it there, and
//! `fill` names what occupies the rest of the film (vacuum without it). A
//! film without a `layer` is a blanket over the whole window. Films are flat
//! slabs: no conformal deposition, no sidewall angle.
//!
//! **Frame.** Depth `x` runs from the front surface into the stack. Layout
//! `X` maps to target `y` and layout `Y` to target `z`, both measured from
//! the centre of the window and converted from micrometres to nm, so the
//! beam (which enters at the centre of the scene's front face) is on the
//! axis `y = z = 0`.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{Read, Write as _};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use anyhow::{anyhow, bail, ensure, Context, Result};
use lindhard::electron::beam::BeamProfile;
use lindhard::input::electron::ElectronInput;
use lindhard::input::{Input, MaterialRef, SolidShape, SolidSpec};
use lindhard_cli::publish::publish_text;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

/// The same file as `tools/klayout-tools.pin`, included in the CLI crate.
const KLT_PIN: &str = include_str!("import_layout/klayout-tools.pin");

/// The `schema_version` of `klt polygons` output this module reads.
const POLYGONS_SCHEMA_VERSION: u64 = 1;

/// How far a coordinate may be from the layout grid, in database units,
/// before it is refused. The export's coordinates are grid integers times
/// `dbu_um`, so the division only has to absorb binary rounding.
const GRID_TOL_DBU: f64 = 1e-3;

/// Absolute tolerance in squared database units, well below the smallest
/// grid triangle (half a square). The relative term covers interpolation
/// and summation of the trapezoids of one polygon.
const AREA_TOL_DBU2: f64 = 0.01;
const AREA_TOL_REL: f64 = 1e-9;

/// The most convex pieces the solids of one import may have, counted once per
/// film they are extruded into. Every flight tests every piece and the output
/// file lists each, so a target this large is already slow to run.
const MAX_PIECES: usize = 100_000;

/// Arguments of `lindhard import-layout`.
#[derive(clap::Args, Debug)]
pub(super) struct ImportLayoutArgs {
    /// GDSII or OASIS layout. It is read by klayout-tools, never by lindhard.
    layout: PathBuf,
    /// Process stack TOML: `[[stack]]` films, front surface first
    /// (docs/cli.md).
    #[arg(long)]
    stack: PathBuf,
    /// Window of the layout to import, in micrometres, in the top cell's
    /// frame. Its edges must lie on the layout's database-unit grid.
    #[arg(long, value_name = "LEFT,BOTTOM,RIGHT,TOP", allow_hyphen_values = true)]
    region: String,
    /// Top cell to read when the layout has more than one.
    #[arg(long, value_name = "CELL", allow_hyphen_values = true)]
    top: Option<String>,
    /// Run description without a `[target]` table (beam, materials, physics,
    /// run, tallies). It is copied into the output, followed by the
    /// generated `[[target.solids]]`.
    #[arg(long)]
    base: PathBuf,
    /// Output TOML file: a complete input for `lindhard run`. Relative data
    /// paths of the base are resolved against this file's directory.
    #[arg(long, short)]
    out: PathBuf,
    /// The klayout-tools command, split on whitespace, for example
    /// "uvx --from klayout-tools==VERSION klt".
    #[arg(long, value_name = "COMMAND", default_value = "klt")]
    klt: String,
}

/// A `(layer, datatype)` pair of the layout.
type LayerKey = [u32; 2];

fn name(k: LayerKey) -> String {
    format!("{}/{}", k[0], k[1])
}

/// The process-stack file.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct StackFile {
    /// Layers of the layout that are left out on purpose. A layer with
    /// geometry in the window must be mapped by a film or listed here.
    #[serde(default)]
    ignore: Vec<LayerKey>,
    /// The films, front surface first.
    #[serde(default)]
    stack: Vec<Film>,
}

/// One `[[stack]]` entry: a planar film.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Film {
    /// The `[layer, datatype]` that patterns the film. Without it the film
    /// is a blanket over the window.
    #[serde(default)]
    layer: Option<LayerKey>,
    /// What the drawn shapes mean; required with `layer`.
    #[serde(default)]
    rule: Option<Rule>,
    /// The film's material, as in a `[[target.layers]]` entry.
    material: MaterialRef,
    /// Film thickness, nm.
    thickness_nm: f64,
    /// The material of the rest of a patterned film. Default: vacuum.
    #[serde(default)]
    fill: Option<MaterialRef>,
}

/// The mask/etch rule of a patterned film.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "kebab-case")]
enum Rule {
    /// The material stays where the layer is drawn.
    Mask,
    /// The material is removed where the layer is drawn.
    Etch,
}

impl StackFile {
    fn parse(text: &str) -> Result<Self> {
        let s: Self = toml::from_str(text)?;
        s.validate()?;
        Ok(s)
    }

    /// Errors name the offending key as `stack[i].key` (entries counted
    /// from 0, front surface first) or `ignore[j]`.
    fn validate(&self) -> Result<()> {
        ensure!(!self.stack.is_empty(), "stack: no [[stack]] entry");
        for (i, f) in self.stack.iter().enumerate() {
            ensure!(
                f.thickness_nm.is_finite() && f.thickness_nm > 0.0,
                "stack[{i}].thickness_nm must be finite and positive, in nm (got {})",
                f.thickness_nm
            );
            match (f.layer, f.rule) {
                (Some(_), None) => bail!(
                    "stack[{i}].rule is required with `layer`: \"mask\" (the material stays \
                     where the layer is drawn) or \"etch\" (it is removed there)"
                ),
                (None, Some(_)) => {
                    bail!("stack[{i}].rule needs a `layer`: an entry without one is a blanket film")
                }
                _ => {}
            }
            ensure!(
                f.layer.is_some() || f.fill.is_none(),
                "stack[{i}].fill needs a `layer`: a blanket film has no pattern to fill around"
            );
        }
        ensure!(
            self.stack.iter().any(|f| f.layer.is_some()),
            "stack: no entry names a layout `layer`; a stack of blanket films needs no layout \
             (use [[target.layers]])"
        );
        for (j, k) in self.ignore.iter().enumerate() {
            if let Some(i) = self.stack.iter().position(|f| f.layer == Some(*k)) {
                bail!(
                    "ignore[{j}] = [{}, {}] is also mapped by stack[{i}].layer",
                    k[0],
                    k[1]
                );
            }
        }
        Ok(())
    }

    /// The distinct layers the films name, sorted.
    fn mapped(&self) -> Vec<LayerKey> {
        let mut v: Vec<LayerKey> = self.stack.iter().filter_map(|f| f.layer).collect();
        v.sort_unstable();
        v.dedup();
        v
    }

    /// The first film patterned by `k`, for error messages.
    fn film_of(&self, k: LayerKey) -> Option<usize> {
        self.stack.iter().position(|f| f.layer == Some(k))
    }
}

/// The imported window `[left, bottom, right, top]`, micrometres.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Region([f64; 4]);

impl Region {
    fn parse(s: &str) -> Result<Self> {
        let edges: Option<Vec<f64>> = s.split(',').map(|t| t.trim().parse().ok()).collect();
        let r = match edges.as_deref() {
            Some(&[l, b, r, t]) if [l, b, r, t].iter().all(|v| v.is_finite()) => [l, b, r, t],
            _ => bail!("--region: expected LEFT,BOTTOM,RIGHT,TOP in micrometres, got {s:?}"),
        };
        ensure!(
            r[0] < r[2] && r[1] < r[3],
            "--region: needs LEFT < RIGHT and BOTTOM < TOP, got {s:?}"
        );
        Ok(Self(r))
    }

    /// The spelling `klt polygons --region` takes.
    fn arg(self) -> String {
        let [l, b, r, t] = self.0;
        format!("{l},{b},{r},{t}")
    }
}

/// `klt polygons --format json`, the fields this module reads. Unknown
/// fields are ignored, as the command's contract asks of a consumer.
#[derive(Debug, Deserialize)]
struct Export {
    dbu_um: f64,
    top_cell: String,
    truncated: bool,
    layers: Vec<ExportLayer>,
}

#[derive(Debug, Deserialize)]
struct ExportLayer {
    layer: u32,
    datatype: u32,
    merged_area_um2: f64,
    polygon_count: u64,
    polygons: Vec<ExportPolygon>,
}

#[derive(Debug, Deserialize)]
struct ExportPolygon {
    hull_um: Vec<[f64; 2]>,
    holes_um: Vec<Vec<[f64; 2]>>,
}

/// Parse the output of `klt polygons --format json`. The `schema_version`
/// is checked before any other field is read, so an unsupported version is
/// reported as such and not as a missing or mistyped field.
fn parse_export(text: &str) -> Result<Export> {
    let v: serde_json::Value =
        serde_json::from_str(text).context("`klt polygons` did not print a JSON document")?;
    match v.get("schema_version").and_then(serde_json::Value::as_u64) {
        Some(POLYGONS_SCHEMA_VERSION) => {}
        Some(other) => bail!(
            "unsupported `klt polygons` schema_version {other}: this lindhard reads \
             schema_version {POLYGONS_SCHEMA_VERSION}"
        ),
        None => bail!("`klt polygons` output has no integer schema_version"),
    }
    if let Some(message) = v.pointer("/error/message").and_then(|m| m.as_str()) {
        bail!("klt polygons: {message}");
    }
    serde_json::from_value(v).with_context(|| {
        format!("`klt polygons` output does not match schema_version {POLYGONS_SCHEMA_VERSION}")
    })
}

/// The klayout-tools command.
#[derive(Debug)]
struct Klt {
    words: Vec<String>,
}

impl Klt {
    fn parse(command: &str) -> Result<Self> {
        let words: Vec<String> = command.split_whitespace().map(str::to_owned).collect();
        ensure!(!words.is_empty(), "--klt: empty command");
        Ok(Self { words })
    }

    /// Run the command with `args`. `Ok(Ok(stdout))` on success,
    /// `Ok(Err(message))` when the tool ran and reported a failure.
    fn call(&self, args: &[String]) -> Result<Result<String, String>> {
        let o = Command::new(&self.words[0])
            .args(&self.words[1..])
            .args(args)
            .stdin(Stdio::null())
            .output()
            .with_context(|| {
                format!(
                    "--klt: cannot run {:?} (is klayout-tools installed?)",
                    self.words.join(" ")
                )
            })?;
        let stdout = String::from_utf8_lossy(&o.stdout).into_owned();
        if o.status.success() {
            return Ok(Ok(stdout));
        }
        // With `--format json` a failure is the tool's JSON error envelope.
        let stderr = String::from_utf8_lossy(&o.stderr);
        let envelope = [stderr.as_ref(), stdout.as_str()]
            .into_iter()
            .find_map(|t| {
                let v: serde_json::Value = serde_json::from_str(t.trim()).ok()?;
                Some(v.pointer("/error/message")?.as_str()?.to_owned())
            });
        Ok(Err(envelope.unwrap_or_else(|| {
            format!("{} ({})", stderr.trim(), o.status)
        })))
    }

    /// The tool's version line, after checking that the release is
    /// supported.
    fn version(&self) -> Result<String> {
        let line = self
            .call(&["--version".to_owned()])?
            .map_err(|e| anyhow!("`klt --version` failed: {e}"))?;
        let line = line.trim().to_owned();
        check_version(&line)?;
        Ok(line)
    }

    /// `klt polygons` on `layout`, cut to `region`: the complete export of
    /// `layers`, or with `layers` empty a survey of every layer with
    /// geometry in the window (one polygon each; the counts stay exact).
    fn polygons(
        &self,
        layout: &Path,
        top: Option<&str>,
        region: Region,
        layers: &[LayerKey],
    ) -> Result<Result<String, String>> {
        let mut args = vec!["polygons".to_owned(), layout.display().to_string()];
        // One argument each for the cell name and the region: a leading
        // hyphen in a value of its own would be read as another option.
        if let Some(top) = top {
            args.push(format!("--top={top}"));
        }
        for k in layers {
            args.extend(["--layer".to_owned(), name(*k)]);
        }
        let cap = if layers.is_empty() { "1" } else { "0" };
        args.push(format!("--region={}", region.arg()));
        args.extend(
            [
                "--max-polygons",
                cap,
                "--max-vertices",
                "0",
                "--format",
                "json",
            ]
            .map(str::to_owned),
        );
        self.call(&args)
    }
}

fn check_version(line: &str) -> Result<()> {
    let pin = KLT_PIN.trim();
    let version = line.strip_prefix("klt ").ok_or_else(|| {
        anyhow!("cannot read a klayout-tools version from `klt --version`: {line:?}")
    })?;
    ensure!(
        version == pin,
        "unsupported klayout-tools {version}: this lindhard requires klayout-tools=={pin}"
    );
    Ok(())
}

/// Every layer with geometry in the window must be mapped by a film or
/// listed in `ignore`, so that nothing drawn there is left out unnoticed.
fn check_survey(stack: &StackFile, survey: &Export) -> Result<()> {
    let mapped = stack.mapped();
    let unmapped: Vec<String> = survey
        .layers
        .iter()
        .filter(|l| l.polygon_count > 0)
        .map(|l| [l.layer, l.datatype])
        .filter(|k| !mapped.contains(k) && !stack.ignore.contains(k))
        .map(name)
        .collect();
    ensure!(
        unmapped.is_empty(),
        "layer {} has geometry in the region but no [[stack]] entry maps it: give it a film, \
         or list it in `ignore`",
        unmapped.join(", ")
    );
    Ok(())
}

/// One convex piece of a layer's footprint, in database units: the
/// trapezoid between the horizontal lines `y[0] < y[1]`, whose left and
/// right edges are at `left[k]` and `right[k]` on line `y[k]`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Piece {
    y: [i64; 2],
    left: [f64; 2],
    right: [f64; 2],
    /// The [`side`]s that the left and right edges lie on. Their ends are on
    /// the grid, while `left` and `right` are rounded where a line cuts a
    /// slanted edge.
    sides: [Edge; 2],
}

impl Piece {
    fn is_rectangle(&self) -> bool {
        self.sides.iter().all(|[lo, hi]| lo[0] == hi[0])
    }

    /// Area, squared database units.
    fn area(&self) -> f64 {
        let widths = (self.right[0] - self.left[0]) + (self.right[1] - self.left[1]);
        0.5 * (self.y[1] - self.y[0]) as f64 * widths
    }
}

/// Twice the area of a grid ring by the shoelace formula. Keeping the sum
/// integral preserves half squares even for polygons far from the origin.
fn twice_area(ring: &[[i64; 2]]) -> i128 {
    ring.iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(&[x, y], &[u, v])| i128::from(x) * i128::from(v) - i128::from(y) * i128::from(u))
        .sum::<i128>()
        .abs()
}

/// A polygon edge that is not horizontal, lower end first.
type Edge = [[i64; 2]; 2];

/// The name of the side of a piece that lies on `edge`. A vertical side is
/// named by its abscissa alone: it continues from one edge into another
/// above it.
fn side(edge: Edge) -> Edge {
    let [lo, hi] = edge;
    if lo[0] == hi[0] {
        [[lo[0], 0]; 2]
    } else {
        edge
    }
}

/// Where `edge` crosses the line `y`, which it reaches.
fn x_at([lo, hi]: Edge, y: i64) -> f64 {
    if y == lo[1] {
        lo[0] as f64
    } else if y == hi[1] {
        hi[0] as f64
    } else {
        lo[0] as f64 + (hi[0] - lo[0]) as f64 * (y - lo[1]) as f64 / (hi[1] - lo[1]) as f64
    }
}

/// Cut the region enclosed by `loops` (a hull and its holes, as closed
/// vertex loops on the grid) into non-overlapping convex pieces.
///
/// This is the scan-line decomposition with the odd-parity rule (J. D.
/// Foley, A. van Dam, S. K. Feiner and J. F. Hughes, *Computer Graphics:
/// Principles and Practice*, 2nd ed., Addison-Wesley 1990, chapter 3, on
/// filling polygons), applied to the strips between consecutive vertex
/// ordinates instead of to pixel rows. No two edges cross inside such a
/// strip, so the edges that span it, sorted by abscissa, bound the interior
/// in pairs, and each pair is one trapezoid. The parity rule needs neither
/// the orientation of a loop nor which loop is the hull: a point is inside
/// when a ray from it crosses an odd number of edges, so a hole is left out
/// and a hull that passes twice through a vertex (two shapes touching at a
/// corner) is handled without a special case.
///
/// A piece whose two sides continue into the next strip is extended instead
/// of repeated. A new piece therefore starts only next to a vertex, and the
/// number of pieces grows with the number of vertices, not with the number of
/// strips times the number of edges in each.
fn decompose(loops: &[Vec<[i64; 2]>]) -> Result<Vec<Piece>> {
    let mut ys: Vec<i64> = loops.iter().flatten().map(|p| p[1]).collect();
    ys.sort_unstable();
    ys.dedup();
    let mut edges: Vec<Edge> = loops
        .iter()
        .flat_map(|l| l.iter().zip(l.iter().cycle().skip(1)))
        .filter(|(p, q)| p[1] != q[1])
        .map(|(&p, &q)| if p[1] < q[1] { [p, q] } else { [q, p] })
        .collect();
    edges.sort_unstable_by_key(|[lo, _]| lo[1]);
    let mut edges = edges.into_iter().peekable();
    // The edges that span the current strip.
    let mut active: Vec<Edge> = Vec::new();
    let mut pieces: Vec<Piece> = Vec::new();
    // Indices into `pieces` of those that end on the current line, by their
    // sides.
    let mut open: HashMap<[Edge; 2], usize> = HashMap::new();
    for w in ys.windows(2) {
        let (ya, yb) = (w[0], w[1]);
        active.retain(|[_, hi]| hi[1] > ya);
        while let Some(e) = edges.next_if(|[lo, _]| lo[1] == ya) {
            active.push(e);
        }
        ensure!(
            active.len().is_multiple_of(2),
            "a polygon loop is not closed between y = {ya} and {yb} database units"
        );
        let mut crossings: Vec<([f64; 2], Edge)> = active
            .iter()
            .map(|&e| ([x_at(e, ya), x_at(e, yb)], side(e)))
            .collect();
        crossings.sort_by(|(a, _), (b, _)| (a[0] + a[1]).total_cmp(&(b[0] + b[1])));
        let mut still_open = HashMap::new();
        for &[(left, l), (right, r)] in crossings.as_chunks::<2>().0 {
            if left == right {
                continue;
            }
            let i = match open.get(&[l, r]) {
                Some(&i) => {
                    let p = &mut pieces[i];
                    (p.y[1], p.left[1], p.right[1]) = (yb, left[1], right[1]);
                    i
                }
                None => {
                    pieces.push(Piece {
                        y: [ya, yb],
                        left,
                        right,
                        sides: [l, r],
                    });
                    pieces.len() - 1
                }
            };
            still_open.insert([l, r], i);
        }
        open = still_open;
    }
    Ok(pieces)
}

/// The window on the layout grid and the map from grid coordinates to
/// target nm.
#[derive(Debug, Clone, Copy)]
struct Frame {
    /// `[left, bottom, right, top]`, database units.
    window: [i64; 4],
    /// One database unit, nm.
    dbu_nm: f64,
}

impl Frame {
    fn new(region: Region, dbu_um: f64) -> Result<Self> {
        ensure!(
            dbu_um.is_finite() && dbu_um > 0.0,
            "`klt polygons` reports an invalid database unit dbu_um = {dbu_um}"
        );
        let mut window = [0; 4];
        for (w, &edge) in window.iter_mut().zip(&region.0) {
            *w = to_grid(edge, dbu_um).ok_or_else(|| {
                anyhow!(
                    "--region: the edge {edge} um is not on the layout's database-unit grid \
                     ({dbu_um} um); the tool would round the window and the target would \
                     not match it"
                )
            })?;
        }
        Ok(Self {
            window,
            dbu_nm: dbu_um * 1000.0,
        })
    }

    /// Target `y` (nm) of layout abscissa `x` (database units).
    fn y_nm(&self, x: f64) -> f64 {
        (x - 0.5 * (self.window[0] + self.window[2]) as f64) * self.dbu_nm
    }

    /// Target `z` (nm) of layout ordinate `y` (database units).
    fn z_nm(&self, y: f64) -> f64 {
        (y - 0.5 * (self.window[1] + self.window[3]) as f64) * self.dbu_nm
    }

    fn contains(&self, p: [i64; 2]) -> bool {
        let [l, b, r, t] = self.window;
        (l..=r).contains(&p[0]) && (b..=t).contains(&p[1])
    }

    /// The whole window between depths `x`, nm.
    fn slab(&self, x: [f64; 2]) -> SolidShape {
        let [l, b, r, t] = self.window.map(|v| v as f64);
        SolidShape::Cuboid {
            lo_nm: [x[0], self.y_nm(l), self.z_nm(b)],
            hi_nm: [x[1], self.y_nm(r), self.z_nm(t)],
        }
    }

    /// `piece` extruded between depths `x`, nm: a cuboid for a rectangle,
    /// otherwise its bounding cuboid cut by the half-space of each slanted
    /// side.
    fn prism(&self, piece: &Piece, x: [f64; 2]) -> SolidShape {
        let z = piece.y.map(|v| self.z_nm(v as f64));
        let left = piece.left.map(|v| self.y_nm(v));
        let right = piece.right.map(|v| self.y_nm(v));
        let cuboid = SolidShape::Cuboid {
            lo_nm: [x[0], left[0].min(left[1]), z[0]],
            hi_nm: [x[1], right[0].max(right[1]), z[1]],
        };
        if piece.is_rectangle() {
            return cuboid;
        }
        let mut of = vec![cuboid];
        // The piece lies to the right of its left side and to the left of
        // its right side.
        for (side, sign) in piece.sides.into_iter().zip([1, -1]) {
            if side[0][0] != side[1][0] {
                of.push(self.half_space(side, sign));
            }
        }
        SolidShape::Intersection { of }
    }

    /// The half-space bounded by the line through `side`, to the right of it
    /// for `sign` 1 and to the left for -1.
    ///
    /// The signed distance of the line from the window's centre is taken from
    /// the grid in integers (the centre is on the grid in half units) and
    /// rounded only once. A line through the centre, where the beam enters,
    /// therefore has offset 0 whatever the window, and any other has not. A
    /// flight along the line would otherwise be on either side of it by
    /// rounding. The direction is reduced to lowest terms, so a side has the
    /// same normal wherever a window or a vertex cuts it.
    fn half_space(&self, [lo, hi]: Edge, sign: i128) -> SolidShape {
        let [l, b, r, t] = self.window.map(i128::from);
        let (dx, dy) = (
            i128::from(hi[0]) - i128::from(lo[0]),
            i128::from(hi[1]) - i128::from(lo[1]),
        );
        let g = gcd(dx, dy);
        // The normal towards smaller x is (-dy, dx).
        let (nx, ny) = (-sign * dy / g, sign * dx / g);
        let twice_offset =
            nx * (2 * i128::from(lo[0]) - (l + r)) + ny * (2 * i128::from(lo[1]) - (b + t));
        let (nx, ny) = (nx as f64, ny as f64);
        let len = nx.hypot(ny);
        SolidShape::HalfSpace {
            normal: [0.0, nx / len, ny / len],
            offset_nm: 0.5 * twice_offset as f64 / len * self.dbu_nm,
        }
    }
}

/// The greatest common divisor of two integers that are not both 0, by
/// Euclid's algorithm.
fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// `um` as a grid coordinate, or `None` when it is off the grid.
fn to_grid(um: f64, dbu_um: f64) -> Option<i64> {
    let q = um / dbu_um;
    let r = q.round();
    // 2^52: beyond it an f64 cannot hold a half-integer window centre.
    (q.is_finite() && (q - r).abs() <= GRID_TOL_DBU && r.abs() < 4.5e15).then_some(r as i64)
}

/// What was imported from one layer.
#[derive(Debug, Clone, PartialEq)]
struct LayerReport {
    key: LayerKey,
    polygons: usize,
    pieces: usize,
    /// Area of the pieces the solids are built from, um2.
    area_um2: f64,
}

/// The generated target: each solid with the comment that goes above it.
#[derive(Debug)]
struct Built {
    solids: Vec<(String, SolidSpec)>,
    layers: Vec<LayerReport>,
    frame: Frame,
    depth_nm: f64,
}

/// `shape` as a top-level solid of `material`.
fn solid(shape: SolidShape, material: &MaterialRef) -> SolidSpec {
    let material = material.clone();
    match shape {
        SolidShape::Cuboid { lo_nm, hi_nm } => SolidSpec::Cuboid {
            material,
            lo_nm,
            hi_nm,
        },
        SolidShape::Cylinder {
            base_nm,
            axis,
            radius_nm,
            height_nm,
        } => SolidSpec::Cylinder {
            material,
            base_nm,
            axis,
            radius_nm,
            height_nm,
        },
        SolidShape::HalfSpace { normal, offset_nm } => SolidSpec::HalfSpace {
            material,
            normal,
            offset_nm,
        },
        SolidShape::Intersection { of } => SolidSpec::Intersection { material, of },
        SolidShape::Difference { keep, cut } => SolidSpec::Difference {
            material,
            keep,
            cut,
        },
        SolidShape::Union { of } => SolidSpec::Union { material, of },
    }
}

fn material_name(m: &MaterialRef) -> &str {
    match m {
        MaterialRef::Name(n) => n,
        MaterialRef::Inline(_) => "inline material",
    }
}

/// Build the solids of `stack` from `export`, the complete export of the
/// stack's layers cut to `region`.
///
/// The export is refused when it is marked `truncated`, when a layer lists
/// fewer polygons than its `polygon_count`, when a vertex is off the grid
/// or outside the window, or when the pieces disagree with the grid rings
/// or the rings disagree with the tool's independent `merged_area_um2`.
fn build(stack: &StackFile, region: Region, export: &Export) -> Result<Built> {
    ensure!(
        !export.truncated,
        "the `klt polygons` export is incomplete (truncated: true): polygons were left out, \
         so no target is built from it"
    );
    let frame = Frame::new(region, export.dbu_um)?;
    let dbu2_um2 = export.dbu_um * export.dbu_um;

    let mut layers: Vec<LayerReport> = Vec::new();
    let mut footprints: Vec<Vec<Piece>> = Vec::new();
    let mut total_pieces = 0;
    for key in stack.mapped() {
        let tag = name(key);
        let film = stack.film_of(key).expect("a mapped layer has a film");
        let films = stack.stack.iter().filter(|f| f.layer == Some(key)).count();
        let l = export
            .layers
            .iter()
            .find(|l| [l.layer, l.datatype] == key)
            .ok_or_else(|| {
                anyhow!(
                    "stack[{film}].layer: layer {tag} is missing from the `klt polygons` export"
                )
            })?;
        ensure!(
            l.polygons.len() as u64 == l.polygon_count,
            "layer {tag}: the export lists {} of its {} polygons; it is incomplete",
            l.polygons.len(),
            l.polygon_count
        );
        let mut pieces = Vec::new();
        let mut tool_area_dbu2 = 0_i128;
        for p in &l.polygons {
            let mut loops = Vec::with_capacity(1 + p.holes_um.len());
            for ring in std::iter::once(&p.hull_um).chain(&p.holes_um) {
                ensure!(
                    ring.len() >= 3,
                    "layer {tag}: a polygon loop has fewer than three vertices"
                );
                let mut grid = Vec::with_capacity(ring.len());
                for &[x, y] in ring {
                    let q = to_grid(x, export.dbu_um)
                        .zip(to_grid(y, export.dbu_um))
                        .map(|(x, y)| [x, y])
                        .ok_or_else(|| {
                            anyhow!(
                                "layer {tag}: the vertex ({x}, {y}) um is not on the layout's \
                                 database-unit grid ({} um)",
                                export.dbu_um
                            )
                        })?;
                    ensure!(
                        frame.contains(q),
                        "layer {tag}: the vertex ({x}, {y}) um lies outside the region; the \
                         export was not cut to it"
                    );
                    grid.push(q);
                }
                loops.push(grid);
            }
            // The pin drops a half square from each ring *before* subtracting
            // holes and summing polygons. Reproduce that only for the tool
            // comparison. Each polygon's pieces must retain its full area.
            let hull = twice_area(&loops[0]);
            let mut twice = hull;
            tool_area_dbu2 += hull / 2;
            for hole in &loops[1..] {
                let area = twice_area(hole);
                twice -= area;
                tool_area_dbu2 -= area / 2;
            }
            let polygon = decompose(&loops).with_context(|| format!("layer {tag}"))?;
            let actual: f64 = polygon.iter().map(Piece::area).sum();
            let expected = twice as f64 * 0.5;
            ensure!(
                twice > 0 && (actual - expected).abs() <= AREA_TOL_DBU2 + AREA_TOL_REL * expected,
                "layer {tag}: the pieces cover {actual} grid squares but the polygon covers \
                 {expected}; geometry was lost or duplicated"
            );
            total_pieces += polygon.len() * films;
            ensure!(
                total_pieces <= MAX_PIECES,
                "layer {tag}: with this layer, patterning {films} film(s), the target has more \
                 than {MAX_PIECES} convex pieces; import a smaller --region"
            );
            pieces.extend(polygon);
        }
        // Only unit conversion and JSON rounding remain in this comparison.
        let reported = l.merged_area_um2 / dbu2_um2;
        let expected = tool_area_dbu2 as f64;
        ensure!(
            (reported - expected).abs() <= AREA_TOL_DBU2 + 8.0 * f64::EPSILON * expected,
            "layer {tag}: the grid rings give {} um2 after rounding but the export reports \
             merged_area_um2 = {}; geometry was lost or duplicated",
            expected * dbu2_um2,
            l.merged_area_um2
        );
        layers.push(LayerReport {
            key,
            polygons: l.polygons.len(),
            pieces: pieces.len(),
            area_um2: pieces.iter().map(Piece::area).sum::<f64>() * dbu2_um2,
        });
        footprints.push(pieces);
    }

    let mut solids = Vec::new();
    let mut front = 0.0;
    for (i, f) in stack.stack.iter().enumerate() {
        let x = [front, front + f.thickness_nm];
        front = x[1];
        let span = format!("x {} to {} nm", x[0], x[1]);
        let material = material_name(&f.material);
        let Some(key) = f.layer else {
            solids.push((
                format!("stack[{i}]: blanket {material}, {span}"),
                solid(frame.slab(x), &f.material),
            ));
            continue;
        };
        let tag = name(key);
        let at = layers.iter().position(|l| l.key == key).expect("reported");
        let mut drawn: Vec<SolidShape> = footprints[at].iter().map(|p| frame.prism(p, x)).collect();
        let drawn = match drawn.len() {
            0 => None,
            1 => drawn.pop(),
            _ => Some(SolidShape::Union { of: drawn }),
        };
        let rest = |what: &str, m: &MaterialRef| {
            (
                format!(
                    "stack[{i}]: {what} of layer {tag}, {}, {span}",
                    material_name(m)
                ),
                solid(frame.slab(x), m),
            )
        };
        // Listing order is priority order: the solid listed first owns the
        // drawn region, and the slab listed after it gets the rest.
        match (f.rule.expect("validated"), drawn) {
            (Rule::Mask, drawn) => {
                if let Some(d) = drawn {
                    solids.push((
                        format!("stack[{i}]: layer {tag} (mask), {material}, {span}"),
                        solid(d, &f.material),
                    ));
                }
                if let Some(fill) = &f.fill {
                    solids.push(rest("fill outside", fill));
                }
            }
            (Rule::Etch, None) => solids.push(rest("nothing etched", &f.material)),
            (Rule::Etch, Some(d)) => match &f.fill {
                Some(fill) => {
                    solids.push((
                        format!(
                            "stack[{i}]: fill of layer {tag} (etch), {}, {span}",
                            material_name(fill)
                        ),
                        solid(d, fill),
                    ));
                    solids.push(rest("outside the etch", &f.material));
                }
                None => solids.push((
                    format!("stack[{i}]: outside layer {tag} (etch), {material}, {span}"),
                    SolidSpec::Difference {
                        material: f.material.clone(),
                        keep: Box::new(frame.slab(x)),
                        cut: Box::new(d),
                    },
                )),
            },
        }
    }
    ensure!(
        !solids.is_empty(),
        "the stack leaves the region empty: no film has material in it"
    );
    Ok(Built {
        solids,
        layers,
        frame,
        depth_nm: front,
    })
}

/// What the header of the output records about the import.
#[derive(Debug)]
struct Provenance<'a> {
    layout: &'a Path,
    layout_sha256: String,
    stack: &'a Path,
    base: &'a Path,
    region: Region,
    tool: &'a str,
    top_cell: &'a str,
    dbu_um: f64,
}

#[derive(Serialize)]
struct Document<'a> {
    target: TargetTable<'a>,
}

#[derive(Serialize)]
struct TargetTable<'a> {
    solids: [&'a SolidSpec; 1],
}

/// `s` on one line. Paths, the top cell's name and the tool's version line
/// are written into comments of the output; a line break in one of them
/// would end the comment and turn the rest into TOML.
fn one_line(s: impl std::fmt::Display) -> String {
    s.to_string()
        .chars()
        .map(|c| if c.is_control() { ' ' } else { c })
        .collect()
}

/// The output file: a comment header with the provenance of the import,
/// the base run description as written, and the generated solids.
fn render(p: &Provenance<'_>, base: &str, built: &Built) -> Result<String> {
    let f = &built.frame;
    let [l, b, r, t] = f.window.map(|v| v as f64);
    let mut s = String::new();
    let _ = writeln!(
        s,
        "# Generated by `lindhard import-layout` ({}). Do not edit the target below: change\n\
         # the stack or the region and import again.\n\
         #   layout:  {} (sha256 {}), top cell {}, database unit {} um\n\
         #   region:  [{}] um\n\
         #   stack:   {}\n\
         #   base:    {}\n\
         #   reader:  {}, `klt polygons` schema_version {POLYGONS_SCHEMA_VERSION}",
        env!("CARGO_PKG_VERSION"),
        one_line(p.layout.display()),
        p.layout_sha256,
        one_line(p.top_cell),
        p.dbu_um,
        p.region.arg(),
        one_line(p.stack.display()),
        one_line(p.base.display()),
        one_line(p.tool),
    );
    for l in &built.layers {
        let _ = writeln!(
            s,
            "#   layer {}: {} merged polygon(s), {} um2, as {} convex piece(s)",
            name(l.key),
            l.polygons,
            l.area_um2,
            l.pieces
        );
    }
    let _ = writeln!(
        s,
        "# Frame: x is depth from the front surface (0 to {} nm); y is layout X and z is\n\
         # layout Y, in nm from the centre of the region (y {} to {} nm, z {} to {} nm).\n",
        built.depth_nm,
        f.y_nm(l),
        f.y_nm(r),
        f.z_nm(b),
        f.z_nm(t),
    );
    s.push_str(base);
    if !base.ends_with('\n') {
        s.push('\n');
    }
    for (comment, spec) in &built.solids {
        let table = toml::to_string(&Document {
            target: TargetTable { solids: [spec] },
        })
        .context("writing the generated target as TOML")?;
        let _ = write!(s, "\n# {}\n{table}", one_line(comment));
    }
    Ok(s)
}

/// The base run description must leave the target to the import.
fn check_base(base: &str) -> Result<()> {
    let table: toml::Table = base.parse().context("not a TOML document")?;
    ensure!(
        !table.contains_key("target"),
        "the base run description has a [target] table; the target is generated from the \
         layout, so remove it"
    );
    Ok(())
}

/// Resolve the generated input as `lindhard check` would, with relative
/// data paths taken from `dir`.
fn validate(text: &str, dir: &Path) -> Result<()> {
    // The CSG scene bounds come from the solids that remain after masking.
    // Resolution checks for vacuum at the scene's entry point, but that
    // point can itself have moved away from the window's front centre.
    let (target, landing) = if ElectronInput::is_electron_toml(text) {
        let r = ElectronInput::from_toml_str(text)?.resolve_in(dir)?;
        let point = matches!(r.beam.profile, BeamProfile::Point);
        (r.target, point.then_some(r.beam.landing_m))
    } else {
        (Input::from_toml_str(text)?.resolve_in(dir)?.target, None)
    };
    let entry = target.geometry().entry_point();
    ensure!(
        entry == [0.0; 3],
        "target.solids: the beam entry point would be {:?} nm instead of the window's \
         front centre [0, 0, 0] nm. Adjust --region or add a fill or blanket film",
        entry.map(|m| m * 1e9)
    );
    // An electron beam may land away from the entry point. Where a point beam
    // lands is known here; the other profiles are sampled by the run.
    if let Some([y, z]) = landing {
        ensure!(
            target.geometry().locate([0.0, y, z]).is_some(),
            "electron.beam.landing_nm: the beam would land at y = {} nm, z = {} nm, in vacuum \
             on the front surface. Move it, change --region or add a fill",
            y * 1e9,
            z * 1e9
        );
    }
    Ok(())
}

fn read(path: &Path) -> Result<String> {
    std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))
}

/// Hash the bytes copied to a private file. Both tool calls use this path
/// even if the original is replaced. KLayout detects the format by content.
fn snapshot(layout: &Path) -> Result<(tempfile::TempPath, String)> {
    let mut input = std::fs::File::open(layout)?;
    let mut file = tempfile::NamedTempFile::new()?;
    let mut hash = Sha256::new();
    let mut buf = [0; 64 * 1024];
    loop {
        let n = input.read(&mut buf)?;
        if n == 0 {
            break;
        }
        file.write_all(&buf[..n])?;
        hash.update(&buf[..n]);
    }
    let digest = hash.finalize().iter().map(|b| format!("{b:02x}")).collect();
    Ok((file.into_temp_path(), digest))
}

pub(super) fn run(a: &ImportLayoutArgs) -> Result<()> {
    let region = Region::parse(&a.region)?;
    let stack = StackFile::parse(&read(&a.stack)?)
        .with_context(|| format!("{}: invalid process stack", a.stack.display()))?;
    let base = read(&a.base)?;
    check_base(&base).with_context(|| format!("{}: invalid base", a.base.display()))?;
    let klt = Klt::parse(&a.klt)?;
    let tool = klt.version()?;
    let (layout, layout_sha256) =
        snapshot(&a.layout).with_context(|| format!("snapshotting {}", a.layout.display()))?;
    let top = a.top.as_deref();
    let mapped = stack.mapped();
    let export = match klt.polygons(&layout, top, region, &mapped)? {
        Ok(text) => parse_export(&text)?,
        Err(message) => {
            // The tool names a layer the stream does not carry.
            let absent = mapped
                .iter()
                .find(|k| message.contains(&format!("layer {} not found", name(**k))));
            match absent.and_then(|k| Some((k, stack.film_of(*k)?))) {
                Some((k, film)) => bail!(
                    "stack[{film}].layer = [{}, {}]: the layout has no layer {} (klt polygons: \
                     {message})",
                    k[0],
                    k[1],
                    name(*k)
                ),
                None => bail!("klt polygons: {message}"),
            }
        }
    };
    let survey = klt
        .polygons(&layout, top, region, &[])?
        .map_err(|message| anyhow!("klt polygons: {message}"))?;
    drop(layout);
    check_survey(&stack, &parse_export(&survey)?)
        .with_context(|| format!("{}: incomplete process stack", a.stack.display()))?;

    let built = build(&stack, region, &export)?;
    let provenance = Provenance {
        layout: &a.layout,
        layout_sha256,
        stack: &a.stack,
        base: &a.base,
        region,
        tool: &tool,
        top_cell: &export.top_cell,
        dbu_um: export.dbu_um,
    };
    let text = render(&provenance, &base, &built)?;
    let dir = a
        .out
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    validate(&text, dir).with_context(|| {
        format!(
            "{} with the generated target is not a valid input",
            a.base.display()
        )
    })?;
    publish_text(&a.out, &text)?;
    for l in &built.layers {
        eprintln!(
            "layer {}: {} merged polygon(s), {} um2, as {} convex piece(s)",
            name(l.key),
            l.polygons,
            l.area_um2,
            l.pieces
        );
    }
    eprintln!(
        "{} solid(s) from {} film(s), read with {tool}; wrote {}",
        built.solids.len(),
        stack.stack.len(),
        a.out.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests;
