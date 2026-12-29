//! The transport geometry of a 2-D dynamic step: [`ColumnTarget`], the
//! faceted height-field surface over columns of flat layers, its
//! [`Geometry`] implementation and the straight-line vacuum trace of the
//! redeposition rule. A private submodule of `ion::dynamic::grid2d`; the
//! surface, local-angle and redeposition conventions are in the [`super`]
//! module docs.

use crate::geometry::{Boundary, Exit, ExitOutcome, Face, Flight, Geometry};
use crate::material::Material;

use super::super::{CompositionGrid, DynamicError};

/// The transport geometry of one step: faceted height-field surface over
/// columns of flat layers. See the [`super`] module docs.
#[derive(Debug)]
pub(super) struct ColumnTarget {
    h: f64,
    n_cols: usize,
    boundary: Boundary,
    /// Surface depth at the column centres.
    surface: Vec<f64>,
    /// Region-indexed materials (region = column offset + layer).
    materials: Vec<Material>,
    /// First region of each column; one extra entry at the end.
    offset: Vec<usize>,
    /// Number of finite slabs per column (the substrate, if any, is the layer
    /// after them).
    pub(super) n_slabs: Vec<usize>,
    /// `tops[j][k]`: depth of the upper boundary of layer `k` of column `j`
    /// (entry 0 is the nominal front and not used for lookups).
    tops: Vec<Vec<f64>>,
    /// Depth of the back face of each column without a substrate.
    back: Vec<Option<f64>>,
    min_surface: f64,
}

impl ColumnTarget {
    pub(super) fn new(
        grids: &[CompositionGrid],
        surface: &[f64],
        h: f64,
        boundary: Boundary,
    ) -> Result<Self, DynamicError> {
        let n_cols = grids.len();
        let mut materials = Vec::new();
        let mut offset = Vec::with_capacity(n_cols + 1);
        let mut n_slabs = Vec::with_capacity(n_cols);
        let mut tops = Vec::with_capacity(n_cols);
        let mut back = Vec::with_capacity(n_cols);
        for (j, g) in grids.iter().enumerate() {
            offset.push(materials.len());
            let stack = g.to_stack()?;
            let mut x = surface[j];
            let mut t = Vec::new();
            let mut ns = 0;
            let mut bk = None;
            for (k, layer) in stack.layers().iter().enumerate() {
                t.push(x);
                materials.push(layer.material().clone());
                if layer.thickness_m().is_finite() {
                    x += layer.thickness_m();
                    ns += 1;
                } else {
                    debug_assert_eq!(k + 1, stack.layers().len());
                }
            }
            if ns == stack.layers().len() {
                bk = Some(x);
            }
            n_slabs.push(ns);
            tops.push(t);
            back.push(bk);
        }
        offset.push(materials.len());
        let min_surface = surface.iter().copied().fold(f64::INFINITY, f64::min);
        Ok(Self {
            h,
            n_cols,
            boundary,
            surface: surface.to_vec(),
            materials,
            offset,
            n_slabs,
            tops,
            back,
            min_surface,
        })
    }

    fn width(&self) -> f64 {
        self.n_cols as f64 * self.h
    }

    /// Column and layer of a region index.
    pub(super) fn split(&self, region: usize) -> (usize, usize) {
        let j = self.offset.partition_point(|&o| o <= region) - 1;
        (j, region - self.offset[j])
    }

    fn col_of(&self, y: f64) -> Option<usize> {
        let l = self.width();
        if !(y >= 0.0 && y <= l) {
            return None;
        }
        if y == l {
            return match self.boundary {
                Boundary::Vacuum => None,
                Boundary::Periodic => Some(0),
            };
        }
        Some(((y / self.h) as usize).min(self.n_cols - 1))
    }

    /// Layer of column `j` at depth `x` (`None` beyond the back face of a
    /// column without substrate). The top layer extends up to the surface.
    fn layer_of(&self, j: usize, x: f64) -> Option<usize> {
        if let Some(b) = self.back[j] {
            if x >= b {
                return None;
            }
        }
        let t = &self.tops[j];
        Some(t[1..].partition_point(|&b| b <= x))
    }

    /// Surface depths at the two neighbouring centres of column `j`.
    fn neighbours(&self, j: usize) -> (f64, f64) {
        let n = self.n_cols;
        let left = if j > 0 {
            self.surface[j - 1]
        } else if self.boundary == Boundary::Periodic {
            self.surface[n - 1]
        } else {
            self.surface[0]
        };
        let right = if j + 1 < n {
            self.surface[j + 1]
        } else if self.boundary == Boundary::Periodic {
            self.surface[0]
        } else {
            self.surface[n - 1]
        };
        (left, right)
    }

    /// Surface depth and slope at lateral position `y` in column `j`.
    fn surface_at(&self, j: usize, y: f64) -> (f64, f64) {
        let yc = (j as f64 + 0.5) * self.h;
        let (l, r) = self.neighbours(j);
        let rj = self.surface[j];
        let m = if y < yc {
            (rj - l) / self.h
        } else {
            (r - rj) / self.h
        };
        (rj + (y - yc) * m, m)
    }

    /// First crossing of the surface from inside (material) to outside within
    /// path length `tmax`, with the outward unit normal there.
    fn surface_crossing(
        &self,
        j: usize,
        pos: [f64; 3],
        dir: [f64; 3],
        tmax: f64,
    ) -> Option<(f64, [f64; 3])> {
        let (x0, y0) = (pos[0], pos[1]);
        let (dx, dy) = (dir[0], dir[1]);
        let yc = (j as f64 + 0.5) * self.h;
        let (left, right) = self.neighbours(j);
        let rj = self.surface[j];
        let t_c = if dy != 0.0 {
            (yc - y0) / dy
        } else {
            f64::INFINITY
        };
        let mut lower = y0 < yc || (y0 == yc && dy < 0.0);
        let mut t0 = 0.0;
        loop {
            let m = if lower {
                (rj - left) / self.h
            } else {
                (right - rj) / self.h
            };
            let switches = (lower && dy > 0.0) || (!lower && dy < 0.0);
            let t1 = if switches && t_c > t0 && t_c < tmax {
                t_c
            } else {
                tmax
            };
            let g0 = x0 + t0 * dx - (rj + (y0 + t0 * dy - yc) * m);
            let slope = dx - m * dy;
            let g1 = g0 + slope * (t1 - t0);
            if slope < 0.0 && g1 < 0.0 {
                let t = if g0 <= 0.0 { t0 } else { t0 - g0 / slope };
                let norm = (1.0 + m * m).sqrt();
                return Some((t.min(tmax), [-1.0 / norm, m / norm, 0.0]));
            }
            if t1 >= tmax {
                return None;
            }
            t0 = t1;
            lower = !lower;
        }
    }

    /// Column that a sputtered atom leaving `pos` along `dir` meets first, if
    /// any (straight line in vacuum; see "Redeposition" in the [`super`]
    /// module docs).
    pub(super) fn trace_to_surface(&self, pos: [f64; 3], dir: [f64; 3]) -> Option<usize> {
        let (x0, dx, dy) = (pos[0], dir[0], dir[1]);
        if !(x0.is_finite() && dx.is_finite() && dy.is_finite()) {
            return None;
        }
        let mut j = self.col_of(pos[1].clamp(0.0, self.width()))?;
        let y_start = pos[1];
        let mut t0 = 0.0;
        // `y` at the start of the current piece.
        let mut y = y_start;
        let mut first = true;
        for _ in 0..(16 * self.n_cols + 16) {
            let yc = (j as f64 + 0.5) * self.h;
            let lower = y < yc || (y == yc && dy < 0.0);
            let (l, r) = self.neighbours(j);
            let rj = self.surface[j];
            let m = if lower {
                (rj - l) / self.h
            } else {
                (r - rj) / self.h
            };
            let (y_edge, at_centre) = if dy > 0.0 {
                if lower {
                    (yc, true)
                } else {
                    ((j as f64 + 1.0) * self.h, false)
                }
            } else if dy < 0.0 {
                if lower {
                    (j as f64 * self.h, false)
                } else {
                    (yc, true)
                }
            } else {
                (y, true)
            };
            let t1 = if dy == 0.0 {
                f64::INFINITY
            } else {
                t0 + ((y_edge - y) / dy).max(0.0)
            };
            let mut g0 = x0 + t0 * dx - (rj + (y - yc) * m);
            if first {
                g0 = g0.min(0.0);
                first = false;
            }
            let slope = dx - m * dy;
            if slope > 0.0 {
                let t_hit = t0 + (-g0).max(0.0) / slope;
                if t_hit <= t1 {
                    return Some(j);
                }
            }
            if !t1.is_finite() {
                return None;
            }
            // The ray rises above every surface point and keeps rising.
            if dx < 0.0 && x0 + t1 * dx < self.min_surface {
                return None;
            }
            t0 = t1;
            y = y_edge;
            if !at_centre {
                if dy > 0.0 {
                    if j + 1 == self.n_cols {
                        match self.boundary {
                            Boundary::Vacuum => return None,
                            Boundary::Periodic => {
                                j = 0;
                                y = 0.0;
                            }
                        }
                    } else {
                        j += 1;
                    }
                } else if j == 0 {
                    match self.boundary {
                        Boundary::Vacuum => return None,
                        Boundary::Periodic => {
                            j = self.n_cols - 1;
                            y = self.width();
                        }
                    }
                } else {
                    j -= 1;
                }
            }
        }
        None
    }
}

impl Geometry for ColumnTarget {
    fn n_materials(&self) -> usize {
        self.materials.len()
    }

    fn material(&self, index: usize) -> &Material {
        &self.materials[index]
    }

    fn n_regions(&self) -> usize {
        self.materials.len()
    }

    fn material_index(&self, region: usize) -> usize {
        region
    }

    fn locate(&self, pos: [f64; 3]) -> Option<usize> {
        if !pos.iter().all(|c| c.is_finite()) {
            return None;
        }
        let j = self.col_of(pos[1])?;
        let (s, _) = self.surface_at(j, pos[1].min(self.width()));
        if pos[0] < s {
            return None;
        }
        let k = self.layer_of(j, pos[0])?;
        Some(self.offset[j] + k)
    }

    fn entry_point(&self) -> [f64; 3] {
        [self.surface[0] + 1.0e-6 * self.h, 0.5 * self.h, 0.0]
    }

    fn exit(&self, region: usize, pos: [f64; 3], dir: [f64; 3], limit: f64) -> Option<Exit> {
        match self.flight(region, pos, dir, limit) {
            Flight::Event(e) => Some(e),
            Flight::Clear { .. } => None,
        }
    }

    fn flight(&self, region: usize, pos: [f64; 3], dir: [f64; 3], limit: f64) -> Flight {
        if !dir.iter().all(|d| d.is_finite()) || dir == [0.0; 3] {
            return Flight::Clear { region };
        }
        #[derive(Clone, Copy)]
        enum Kind {
            Lateral(bool),
            Interface(bool),
            Back,
        }
        let (j, k) = self.split(region);
        let (dx, dy) = (dir[0], dir[1]);
        let mut t_end = f64::INFINITY;
        let mut kind = None;
        let mut consider = |t: f64, kd: Kind| {
            if t < t_end {
                t_end = t;
                kind = Some(kd);
            }
        };
        if dy > 0.0 {
            consider(
                (((j as f64 + 1.0) * self.h - pos[1]) / dy).max(0.0),
                Kind::Lateral(true),
            );
        } else if dy < 0.0 {
            consider(
                ((j as f64 * self.h - pos[1]) / dy).max(0.0),
                Kind::Lateral(false),
            );
        }
        if dx > 0.0 {
            let n_layers = self.offset[j + 1] - self.offset[j];
            if k + 1 < n_layers {
                consider(
                    ((self.tops[j][k + 1] - pos[0]) / dx).max(0.0),
                    Kind::Interface(true),
                );
            } else if let Some(b) = self.back[j] {
                consider(((b - pos[0]) / dx).max(0.0), Kind::Back);
            }
        } else if dx < 0.0 && k > 0 {
            consider(
                ((self.tops[j][k] - pos[0]) / dx).max(0.0),
                Kind::Interface(false),
            );
        }
        let tmax = t_end.min(limit);
        let point = |t: f64| [pos[0] + t * dx, pos[1] + t * dy, pos[2] + t * dir[2]];
        if let Some((t, normal)) = self.surface_crossing(j, pos, dir, tmax) {
            return Flight::Event(Exit {
                from_region: region,
                distance: t,
                at: point(t),
                outcome: ExitOutcome::Escape {
                    face: Face::Front,
                    normal,
                },
            });
        }
        let Some(kind) = kind.filter(|_| t_end <= limit) else {
            return Flight::Clear { region };
        };
        let mut at = point(t_end);
        let outcome = match kind {
            Kind::Interface(down) => ExitOutcome::Enter {
                region: if down { region + 1 } else { region - 1 },
                pos: at,
            },
            Kind::Back => ExitOutcome::Escape {
                face: Face::Back,
                normal: [1.0, 0.0, 0.0],
            },
            Kind::Lateral(up) => {
                at[1] = if up {
                    (j as f64 + 1.0) * self.h
                } else {
                    j as f64 * self.h
                };
                let mut new_pos = at;
                let next = if up {
                    if j + 1 == self.n_cols {
                        (self.boundary == Boundary::Periodic).then(|| {
                            new_pos[1] = 0.0;
                            0
                        })
                    } else {
                        Some(j + 1)
                    }
                } else if j == 0 {
                    (self.boundary == Boundary::Periodic).then(|| {
                        new_pos[1] = self.width();
                        self.n_cols - 1
                    })
                } else {
                    Some(j - 1)
                };
                let normal = [0.0, if up { 1.0 } else { -1.0 }, 0.0];
                match next {
                    None => ExitOutcome::Escape {
                        face: Face::Side,
                        normal,
                    },
                    Some(nj) => match self.layer_of(nj, at[0]) {
                        Some(nk) => ExitOutcome::Enter {
                            region: self.offset[nj] + nk,
                            pos: new_pos,
                        },
                        // Beyond the back face of the neighbouring column.
                        None => ExitOutcome::Escape {
                            face: Face::Back,
                            normal,
                        },
                    },
                }
            }
        };
        Flight::Event(Exit {
            from_region: region,
            distance: t_end,
            at,
            outcome,
        })
    }

    fn in_vacuum(&self, pos: [f64; 3]) -> bool {
        match self.col_of(pos[1]) {
            None => true,
            Some(j) => pos[0] < self.surface_at(j, pos[1].min(self.width())).0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Stack;
    use crate::ion::dynamic::Relaxation;

    const NM: f64 = 1e-9;

    fn si() -> Material {
        let mut m = Material::from_atom_fractions(&[(14, 1.0)], None).unwrap();
        m.set_displacement_energy_ev(14, 15.0).unwrap();
        m.set_lattice_binding_energy_ev(14, 2.0).unwrap();
        m.set_surface_binding_energy_ev(14, 2.0).unwrap();
        m
    }

    fn target(surface: &[f64], boundary: Boundary) -> ColumnTarget {
        let stack = Stack::new(vec![(si(), 10.0 * NM)], Some(si())).unwrap();
        let g =
            CompositionGrid::from_stack(&stack, Relaxation::ideal_mixing_elemental(&[14]).unwrap())
                .unwrap();
        let grids = vec![g; surface.len()];
        ColumnTarget::new(&grids, surface, 10.0 * NM, boundary).unwrap()
    }

    #[test]
    fn flat_surface_escape_is_vertical_and_exact() {
        let t = target(&[0.0; 3], Boundary::Periodic);
        let r = t.locate([2.0 * NM, 5.0 * NM, 0.0]).unwrap();
        // Straight up, 2 nm to the surface.
        let f = t.flight(r, [2.0 * NM, 5.0 * NM, 0.0], [-1.0, 0.0, 0.0], 1.0);
        let Flight::Event(e) = f else { panic!("{f:?}") };
        assert!((e.distance - 2.0 * NM).abs() < 1e-18);
        match e.outcome {
            ExitOutcome::Escape { face, normal } => {
                assert_eq!(face, Face::Front);
                assert_eq!(normal, [-1.0, 0.0, 0.0]);
            }
            o => panic!("{o:?}"),
        }
        // Down through the layer boundary at 10 nm.
        let f = t.flight(r, [2.0 * NM, 5.0 * NM, 0.0], [1.0, 0.0, 0.0], 1.0);
        let Flight::Event(e) = f else { panic!("{f:?}") };
        assert!((e.distance - 8.0 * NM).abs() < 1e-18);
        assert!(matches!(e.outcome, ExitOutcome::Enter { region, .. } if region == r + 1));
    }

    #[test]
    fn sloped_surface_normal_follows_the_neighbours() {
        // Surface deepens by 10 nm per column: slope 1 (45 degrees).
        let t = target(&[0.0, 10.0 * NM, 20.0 * NM], Boundary::Vacuum);
        // Between centres 0 and 1 (y in [5, 15] nm) the surface is x = y - 5.
        let pos = [12.0 * NM, 10.0 * NM, 0.0];
        let r = t.locate(pos).unwrap();
        let f = t.flight(r, pos, [-1.0, 0.0, 0.0], 1.0);
        let Flight::Event(e) = f else { panic!("{f:?}") };
        assert!((e.distance - 7.0 * NM).abs() < 1e-18, "{}", e.distance);
        let ExitOutcome::Escape { normal, .. } = e.outcome else {
            panic!()
        };
        let s = std::f64::consts::FRAC_1_SQRT_2;
        assert!((normal[0] + s).abs() < 1e-12 && (normal[1] - s).abs() < 1e-12);
        // Above the surface is outside.
        assert_eq!(t.locate([2.0 * NM, 10.0 * NM, 0.0]), None);
        assert!(t.in_vacuum([2.0 * NM, 10.0 * NM, 0.0]));
    }

    #[test]
    fn periodic_wrap_and_vacuum_side() {
        let p = target(&[0.0; 2], Boundary::Periodic);
        let pos = [3.0 * NM, 19.0 * NM, 0.0];
        let r = p.locate(pos).unwrap();
        let Flight::Event(e) = p.flight(r, pos, [0.0, 1.0, 0.0], 1.0) else {
            panic!()
        };
        let ExitOutcome::Enter { region, pos } = e.outcome else {
            panic!()
        };
        assert_eq!(p.split(region).0, 0);
        assert_eq!(pos[1], 0.0);
        let v = target(&[0.0; 2], Boundary::Vacuum);
        let r = v.locate([3.0 * NM, 19.0 * NM, 0.0]).unwrap();
        let Flight::Event(e) = v.flight(r, [3.0 * NM, 19.0 * NM, 0.0], [0.0, 1.0, 0.0], 1.0) else {
            panic!()
        };
        assert!(matches!(
            e.outcome,
            ExitOutcome::Escape {
                face: Face::Side,
                ..
            }
        ));
    }

    #[test]
    fn redeposition_trace_hits_the_far_wall_of_a_groove() {
        // A groove: depths 0, 40, 0 nm at the centres 5, 15, 25 nm (vacuum
        // ends). The right flank is x = 40 - 4 (y - 15) for y in [15, 25].
        // A ray from the floor, 4 nm left of the flank at 36 nm depth,
        // going up and right meets it at y = 16.2 nm: column 1.
        let t = target(&[0.0, 40.0 * NM, 0.0], Boundary::Vacuum);
        let hit = t.trace_to_surface([36.0 * NM, 15.0 * NM, 0.0], [-0.6, 0.8, 0.0]);
        assert_eq!(hit, Some(1));
        // Straight up: lost.
        assert_eq!(
            t.trace_to_surface([40.0 * NM, 15.0 * NM, 0.0], [-1.0, 0.0, 0.0]),
            None
        );
        // Going up and out over the flat rim (vacuum end): lost.
        assert_eq!(
            t.trace_to_surface([0.0, 25.0 * NM, 0.0], [-0.5, 0.866, 0.0]),
            None
        );
    }
}
