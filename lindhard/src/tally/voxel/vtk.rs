//! The legacy ASCII VTK 3.0 `UNSTRUCTURED_GRID` codec of the voxel tally:
//! one `VTK_VOXEL` cell per occupied voxel with the tallies as cell scalars,
//! the line-numbered token scanner its reader uses, and the `VoxelReport`
//! methods that write and read the file. The header and species helpers live
//! in [`super::csv`]. A private submodule of `tally::voxel`; nothing here is
//! public.

use std::io::{self, Write};

use super::csv::{
    defect_columns, defect_values, defects_from_values, join3, num, parse3, parse_species,
    species_list,
};
use super::parse_err;
use super::{SpeciesDefects, VoxelCell, VoxelRecord, VoxelReport, VoxelTallyError, VoxelTallyGrid};

const VTK_SCALARS: [(&str, &str); 6] = [
    ("implanted", "unsigned_long"),
    ("displacements", "unsigned_long"),
    ("electronic_ev", "double"),
    ("lattice_ev", "double"),
    ("rest_ev", "double"),
    ("deposited_ev", "double"),
];

/// Corner offsets of a `VTK_VOXEL` cell, in VTK point order (x fastest).
const VOXEL_CORNERS: [[usize; 3]; 8] = [
    [0, 0, 0],
    [1, 0, 0],
    [0, 1, 0],
    [1, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [0, 1, 1],
    [1, 1, 1],
];

const VTK_VOXEL: u8 = 11;

/// Whitespace-separated tokens of a VTK file with their 1-based lines.
struct Tokens<'a> {
    iter: Box<dyn Iterator<Item = (usize, &'a str)> + 'a>,
    last_line: usize,
}

impl<'a> Tokens<'a> {
    fn next(&mut self, what: &str) -> Result<(usize, &'a str), VoxelTallyError> {
        self.iter
            .next()
            .ok_or_else(|| parse_err(self.last_line, format!("expected {what}")))
    }

    fn expect(&mut self, word: &str) -> Result<(), VoxelTallyError> {
        let (n, t) = self.next(word)?;
        if t == word {
            Ok(())
        } else {
            Err(parse_err(n, format!("expected `{word}`, found `{t}`")))
        }
    }
}

impl VoxelReport {
    /// Write the legacy ASCII VTK export: an `UNSTRUCTURED_GRID` with one
    /// `VTK_VOXEL` cell per occupied voxel and the tallies as cell scalars.
    /// The grid and the history count are in the title line. See the
    /// [module docs](super).
    pub fn write_vtk<W: Write>(&self, mut w: W) -> io::Result<()> {
        let g = &self.grid;
        let v2 = !self.species_z.is_empty();
        let mut title = format!(
            "lindhard voxel tally v{} origin={} spacing={} dims={},{},{} histories={}",
            if v2 { 2 } else { 1 },
            join3(g.origin_m),
            join3(g.spacing_m),
            g.dims[0],
            g.dims[1],
            g.dims[2],
            self.histories
        );
        if v2 {
            title.push_str(&format!(" species={}", species_list(&self.species_z)));
        }
        if title.len() > 255 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the VTK title line would exceed 255 characters",
            ));
        }
        let n = self.voxels.len();
        writeln!(w, "# vtk DataFile Version 3.0")?;
        writeln!(w, "{title}")?;
        writeln!(w, "ASCII")?;
        writeln!(w, "DATASET UNSTRUCTURED_GRID")?;
        writeln!(w, "POINTS {} double", 8 * n)?;
        for v in &self.voxels {
            for c in VOXEL_CORNERS {
                let p = g.corner_m(std::array::from_fn(|a| v.index[a] + c[a]));
                writeln!(w, "{:e} {:e} {:e}", p[0], p[1], p[2])?;
            }
        }
        writeln!(w, "CELLS {} {}", n, 9 * n)?;
        for i in 0..n {
            let b = 8 * i;
            writeln!(
                w,
                "8 {} {} {} {} {} {} {} {}",
                b,
                b + 1,
                b + 2,
                b + 3,
                b + 4,
                b + 5,
                b + 6,
                b + 7
            )?;
        }
        writeln!(w, "CELL_TYPES {n}")?;
        for _ in 0..n {
            writeln!(w, "{VTK_VOXEL}")?;
        }
        writeln!(w, "CELL_DATA {n}")?;
        for (name, kind) in VTK_SCALARS {
            writeln!(w, "SCALARS {name} {kind} 1")?;
            writeln!(w, "LOOKUP_TABLE default")?;
            for v in &self.voxels {
                let c = &v.cell;
                match name {
                    "implanted" => writeln!(w, "{}", c.implanted)?,
                    "displacements" => writeln!(w, "{}", c.displacements)?,
                    "electronic_ev" => writeln!(w, "{:e}", c.electronic_ev)?,
                    "lattice_ev" => writeln!(w, "{:e}", c.lattice_ev)?,
                    "rest_ev" => writeln!(w, "{:e}", c.rest_ev)?,
                    _ => writeln!(w, "{:e}", c.deposited_ev())?,
                }
            }
        }
        for (col, name) in defect_columns(&self.species_z).iter().enumerate() {
            writeln!(w, "SCALARS {name} unsigned_long 1")?;
            writeln!(w, "LOOKUP_TABLE default")?;
            for v in &self.voxels {
                writeln!(w, "{}", defect_values(&v.defects).nth(col).unwrap_or(0))?;
            }
        }
        Ok(())
    }

    /// The VTK export as a string.
    pub fn to_vtk(&self) -> String {
        let mut buf = Vec::new();
        self.write_vtk(&mut buf).expect("writing to a Vec");
        String::from_utf8(buf).expect("the VTK file is ASCII")
    }

    /// Read back a file written by [`Self::write_vtk`]. The result has an
    /// empty [`Self::outside`], which the VTK file does not carry.
    pub fn read_vtk(text: &str) -> Result<Self, VoxelTallyError> {
        let mut lines = text.lines();
        if lines.next().map(str::trim) != Some("# vtk DataFile Version 3.0") {
            return Err(parse_err(1, "not a legacy VTK 3.0 file"));
        }
        let title = lines.next().ok_or_else(|| parse_err(2, "no title line"))?;
        let mut fields = title.split_whitespace();
        let head = fields.by_ref().take(4).collect::<Vec<_>>();
        if head[..head.len().min(3)] != ["lindhard", "voxel", "tally"]
            || !matches!(head.get(3), Some(&"v1" | &"v2"))
        {
            return Err(parse_err(2, "not a lindhard voxel tally"));
        }
        let (mut origin, mut spacing, mut dims, mut histories) = (None, None, None, None);
        let mut species_z: Vec<u8> = Vec::new();
        for f in fields {
            match f.split_once('=') {
                Some(("origin", v)) => origin = Some(parse3::<f64>(v, 2)?),
                Some(("spacing", v)) => spacing = Some(parse3::<f64>(v, 2)?),
                Some(("dims", v)) => dims = Some(parse3::<usize>(v, 2)?),
                Some(("histories", v)) => histories = Some(num::<u64>(v, 2)?),
                Some(("species", v)) => species_z = parse_species(v, 2)?,
                _ => return Err(parse_err(2, format!("unexpected title field {f:?}"))),
            }
        }
        let missing = |what: &str| parse_err(2, format!("title is missing `{what}`"));
        let grid = VoxelTallyGrid::new(
            origin.ok_or_else(|| missing("origin"))?,
            spacing.ok_or_else(|| missing("spacing"))?,
            dims.ok_or_else(|| missing("dims"))?,
        )?;
        let histories = histories.ok_or_else(|| missing("histories"))?;

        // The rest is a token stream; each token remembers its line.
        let mut tk = Tokens {
            iter: Box::new(
                text.lines()
                    .enumerate()
                    .skip(2)
                    .flat_map(|(i, l)| l.split_whitespace().map(move |w| (i + 1, w))),
            ),
            last_line: text.lines().count().max(1),
        };
        tk.expect("ASCII")?;
        tk.expect("DATASET")?;
        tk.expect("UNSTRUCTURED_GRID")?;
        tk.expect("POINTS")?;
        let (n, t) = tk.next("a point count")?;
        let n_points: usize = num(t, n)?;
        if !n_points.is_multiple_of(8) {
            return Err(parse_err(n, "the point count must be a multiple of 8"));
        }
        tk.expect("double")?;
        let n_cells = n_points / 8;
        let mut corners = Vec::with_capacity(n_cells);
        for _ in 0..n_cells {
            let mut lo = [0.0f64; 3];
            for p in 0..8 {
                for coord in &mut lo {
                    let (n, t) = tk.next("a coordinate")?;
                    let v: f64 = num(t, n)?;
                    if p == 0 {
                        *coord = v;
                    }
                }
            }
            corners.push(lo);
        }
        tk.expect("CELLS")?;
        for want in [n_cells, 9 * n_cells] {
            let (n, t) = tk.next("a cell count")?;
            if num::<usize>(t, n)? != want {
                return Err(parse_err(n, "inconsistent cell counts"));
            }
        }
        for _ in 0..9 * n_cells {
            tk.next("a connectivity entry")?;
        }
        tk.expect("CELL_TYPES")?;
        let (n, t) = tk.next("a cell count")?;
        if num::<usize>(t, n)? != n_cells {
            return Err(parse_err(n, "inconsistent cell counts"));
        }
        for _ in 0..n_cells {
            let (n, t) = tk.next("a cell type")?;
            if num::<u8>(t, n)? != VTK_VOXEL {
                return Err(parse_err(n, "only VTK_VOXEL (11) cells are supported"));
            }
        }
        tk.expect("CELL_DATA")?;
        let (n, t) = tk.next("a cell count")?;
        if num::<usize>(t, n)? != n_cells {
            return Err(parse_err(n, "inconsistent cell counts"));
        }
        let mut cells = vec![VoxelCell::default(); n_cells];
        for (name, kind) in VTK_SCALARS {
            tk.expect("SCALARS")?;
            tk.expect(name)?;
            tk.expect(kind)?;
            tk.expect("1")?;
            tk.expect("LOOKUP_TABLE")?;
            tk.expect("default")?;
            for cell in &mut cells {
                let (n, t) = tk.next("a scalar")?;
                match name {
                    "implanted" => cell.implanted = num(t, n)?,
                    "displacements" => cell.displacements = num(t, n)?,
                    "electronic_ev" => cell.electronic_ev = num(t, n)?,
                    "lattice_ev" => cell.lattice_ev = num(t, n)?,
                    "rest_ev" => cell.rest_ev = num(t, n)?,
                    _ => {} // deposited_ev is derived
                }
            }
        }
        let mut counts = vec![vec![0u64; n_cells]; 3 * species_z.len()];
        for (name, col) in defect_columns(&species_z).iter().zip(&mut counts) {
            tk.expect("SCALARS")?;
            tk.expect(name)?;
            tk.expect("unsigned_long")?;
            tk.expect("1")?;
            tk.expect("LOOKUP_TABLE")?;
            tk.expect("default")?;
            for slot in col.iter_mut() {
                let (n, t) = tk.next("a scalar")?;
                *slot = num(t, n)?;
            }
        }
        let voxels = corners
            .iter()
            .zip(cells)
            .enumerate()
            .map(|(vi, (lo, cell))| {
                let mut index = [0usize; 3];
                for a in 0..3 {
                    let s = ((lo[a] - grid.origin_m[a]) / grid.spacing_m[a]).round();
                    if !(s >= 0.0 && s < grid.dims[a] as f64) {
                        return Err(parse_err(1, "a cell lies outside the grid"));
                    }
                    index[a] = s as usize;
                }
                let row: Vec<u64> = counts.iter().map(|c| c[vi]).collect();
                Ok(VoxelRecord {
                    index,
                    cell,
                    defects: defects_from_values(&row),
                    mass_kg: None,
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            grid,
            histories,
            voxels,
            outside: VoxelCell::default(),
            outside_defects: vec![SpeciesDefects::default(); species_z.len()],
            species_z,
        })
    }
}
