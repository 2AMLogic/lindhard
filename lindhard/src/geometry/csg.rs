//! Constructive solid geometry: box, cylinder and half-space primitives,
//! combined by union, intersection and difference, and the [`CsgGeometry`]
//! target built from them.
//!
//! # Solids and regions
//!
//! A [`Csg`] is a tree whose leaves are [`Primitive`]s and whose inner nodes
//! are [`Csg::Union`], [`Csg::Intersection`] and [`Csg::Difference`]; the
//! operators nest freely. A [`CsgGeometry`] is an ordered list of top-level
//! solids, each tagged with an index into a shared material list. **One region
//! per top-level solid**, in the order listed. Space outside every solid is
//! vacuum ([`Geometry::locate`] returns `None`).
//!
//! # Ownership rules
//!
//! CSG and [triangle meshes](super::mesh) share the overlap priority,
//! tolerance, point offset and crossing walk in the private `ownership`
//! module. Their treatment of the starting region differs. Meshes count it
//! as inside at the start. CSG also checks the direction against that
//! region's surface (rule 2).
//!
//! 1. **Overlap.** Where solids overlap, the first listed solid owns the
//!    space, so a mask listed before a substrate cuts into it. No overlap
//!    search is needed.
//! 2. **Surface points, directional.** A flight is owned, at each point, by
//!    the solid it is heading into: the state of a solid at the start of a
//!    flight is its state at `pos + tol * dir`. [`Geometry::locate`] has no
//!    direction; it uses the fixed offset `tol * (1, 1, 1) / sqrt(3)`, so the
//!    lower faces (and edges, vertices) of an axis-aligned box belong to it and
//!    the upper ones do not, exactly as voxel faces do. Where that offset does
//!    not move a point off a surface (a plane containing the diagonal
//!    `(1, 1, 1)`), and for a flight lying exactly in a surface, the point
//!    belongs to the side that `(1, 1, 1)` points into, and for a plane
//!    containing the diagonal to the side its normal's first non-zero
//!    component points away from. Each plane thus gives its points to exactly
//!    one side. The region a flight is said to start in follows the same rule:
//!    when the flight starts on that region's surface and heads out of it, it
//!    leaves at distance 0, also where its line only touches the solid, at an
//!    edge or a corner. Only faces within `tol` of the start count, not other
//!    parts of the solid further along. A start rounded to just outside a face
//!    that heads in through it is in the region, and so is one that lies in a
//!    face, to rounding, with vacuum on the other side.
//! 3. **No re-hit.** Crossings at `t <= tol` along the flight are ignored, so
//!    a particle that has just crossed a surface and sits on it (to rounding)
//!    does not cross it again.
//! 4. **Coincident and tangent surfaces.** Along a flight every primitive and
//!    every boolean node is a sorted list of inside spans (below). At each
//!    node, spans no longer than `tol` are removed and gaps no longer than
//!    `tol` are closed. So a ray that grazes a cylinder or clips a box corner
//!    within `tol` does not enter it; a hole cut flush with a face leaves no
//!    sliver; and two boxes united along a shared face are one span with no
//!    crossing at the face. Crossings of different top-level solids within
//!    `tol` of each other are one event, so a flight through a surface shared
//!    by two solids passes directly from one to the other and never through
//!    vacuum between them. This is the CSG form of the mesh rule that two
//!    crossings of one solid closer than `tol` cancel.
//!
//! The tolerance is `tol = 1e-10 x` the diagonal of the bounding box of all
//! solids, the same constant as the mesh target (see
//! [`CsgGeometry::tolerance_m`]).
//!
//! # Bounded solids
//!
//! A half-space is unbounded, so it may only appear where a combination
//! bounds it: every top-level solid must have a finite axis-aligned bounding
//! box, otherwise [`CsgGeometry::new`] returns
//! [`GeometryError::CsgUnbounded`]. Bounds are taken conservatively: a box's
//! own; a cylinder's exact box (its end discs, each of which extends
//! `r sqrt(1 - a_k^2)` along axis `k` for a unit axis `a`); a half-space whose
//! normal is a coordinate axis is bounded on that one side, any other is
//! unbounded; a union takes the hull of its operands, an intersection their
//! overlap, a difference the bounds of what it cuts from. So a box cut by an
//! oblique half-space, or six axis-aligned half-spaces intersected, are
//! bounded, but a lone half-space or a union containing one is not. A
//! top-level bounding box that is empty on some axis is rejected as
//! [`GeometryError::CsgInvalid`]. The scene bounding box (for `tol` and
//! [`Geometry::entry_point`]) is the hull of the top-level boxes.
//!
//! # Events
//!
//! As for meshes: [`Geometry::exit`] reports `Enter { region, pos }` when the
//! owner changes to a solid of a *different material* (a change between
//! solids of the same material is not an event), and `Escape` when the flight
//! leaves every solid. [`Geometry::flight`] is overridden to report the solid
//! a clear flight ends in. The `Face` of an escape comes from the outward
//! unit normal `n` of the surface crossed (for the subtracted operand of a
//! difference, its inward normal): [`Face::Front`](super::Face::Front) if
//! `n_x` is negative and the largest component in magnitude,
//! [`Face::Back`](super::Face::Back) if positive and largest,
//! [`Face::Side`](super::Face::Side) otherwise.
//!
//! At a corner there may be no unique normal. For a zero-distance escape,
//! a reflection must allow the flight to leave the corner. At a rectangular
//! corner the barrier acts on each perpendicular face in turn, even when
//! the corner is part of a larger solid. Where parts meet, a face that would
//! reflect into a gap can trap a flight at the same point. In that case CSG
//! looks for a local face that reflects into the solid. If no single face
//! works, it uses the plane that reflects the flight towards a nearby point
//! inside the solid. It tries directions that preserve the depth component
//! first, preferring points clear of the local faces.
//!
//! # Ray classification
//!
//! The ray-casting method of S. D. Roth, "Ray casting for modeling solids",
//! Computer Graphics and Image Processing 18 (1982) 109-144: each primitive
//! is classified along the (whole, unbounded) line of the flight into the
//! parameter spans where the line is inside it, and the span lists are
//! combined up the tree by the set operation of each node. Every span end
//! carries the outward normal of the surface it lies on; a difference
//! negates the normals of the subtracted operand. Here union and difference
//! are built from intersection and complement (`A u B` is the complement of
//! `A' n B'`, `A - B` is `A n B'`), and the rule 4 clean-up is applied at
//! every node. Each primitive is convex, so its classification is a single
//! span:
//!
//! * **Box**, axis aligned: the intersection of the three slab intervals of
//!   T. L. Kay and J. T. Kajiya, "Ray tracing complex scenes", Computer
//!   Graphics (Proc. SIGGRAPH '86) 20 (4) (1986) 269-278.
//! * **Cylinder**, finite and capped: the slab interval of its two end planes
//!   (as for the box) intersected with the interval inside the infinite
//!   cylinder, whose ends are the roots of `|w + t v|^2 = r^2` (`w`, `v` the
//!   components of the offset from the base and of the direction normal to
//!   the axis). The roots use the cancellation-free form of the quadratic
//!   formula, `q = -(b + sgn(b) sqrt(b^2 - a c))`, `t = q / a` and `t = c / q`
//!   (W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P. Flannery,
//!   *Numerical Recipes*, 3rd ed., Cambridge University Press 2007, section
//!   5.6). A tangent line (zero discriminant) does not enter.
//! * **Half-space** `{p : n . p <= offset}`: the half-line on the inside of
//!   the plane crossing.
//!
//! [`Geometry::locate`] classifies the offset point directly: a union holds it
//! if any operand does, an intersection if all do, a difference if the first
//! operand does and the second does not.
//!
//! A flight classifies every primitive along its ray. A start on a surface
//! can require additional rays through the starting solid. Nothing is cached
//! between queries and no query depends on thread count or evaluation order.

use super::ownership::{self, Segment, TOL_REL};
use super::{Exit, Flight, Geometry, GeometryError};
use crate::material::Material;
use crate::vec3::{dot, norm, normalize, scale, sub, V3};

fn neg(a: V3) -> V3 {
    [-a[0], -a[1], -a[2]]
}

fn axis(k: usize) -> V3 {
    let mut e = [0.0; 3];
    e[k] = 1.0;
    e
}

/// Whether a point exactly on a surface with outward normal `n` belongs to
/// the solid (rule 2 of the module docs): yes if the diagonal `(1, 1, 1)`
/// points inward; for a surface containing the diagonal, yes if the first
/// non-zero component of `n` is negative. `owns(n)` and `owns(-n)` always
/// differ for a non-zero `n` (negation is exact, so the sum flips sign
/// exactly).
fn owns(n: V3) -> bool {
    let e = n[0] + n[1] + n[2];
    if e != 0.0 {
        return e < 0.0;
    }
    n.iter().find(|c| **c != 0.0).is_some_and(|c| *c < 0.0)
}

/// Whether the coordinate `x` lies in the slab `[lo, hi]` measured along the
/// unit vector `u` (outward normals `-u` at `lo`, `u` at `hi`), with rule-2
/// ownership of the two planes.
fn in_slab(x: f64, lo: f64, hi: f64, u: V3) -> bool {
    (x > lo || (x == lo && owns(neg(u)))) && (x < hi || (x == hi && owns(u)))
}

/// One axis-aligned primitive solid. Lengths in metres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Primitive {
    /// The axis-aligned box `[lo, hi]` (each `lo[k] < hi[k]`).
    Cuboid {
        /// Lower corner, m.
        lo: [f64; 3],
        /// Upper corner, m.
        hi: [f64; 3],
    },
    /// A finite cylinder with flat end caps: the points `base + s a + w` with
    /// `0 <= s <= height` and `w` normal to `a`, `|w| <= radius`, where `a` is
    /// `axis` normalised.
    Cylinder {
        /// Centre of the first end cap, m.
        base: [f64; 3],
        /// Direction of the axis (any non-zero length; normalised on build).
        axis: [f64; 3],
        /// Radius, m.
        radius: f64,
        /// Length along the axis, m.
        height: f64,
    },
    /// The half-space `{p : normal . p <= offset}`, with `normal` its outward
    /// normal. Scaling `normal` and `offset` together describes the same
    /// half-space (normalised on build). Unbounded: see the module docs.
    HalfSpace {
        /// Outward normal (any non-zero length).
        normal: [f64; 3],
        /// Offset, in units of `|normal|` m.
        offset: f64,
    },
}

/// A constructive-solid-geometry tree. See the module docs.
#[derive(Debug, Clone, PartialEq)]
pub enum Csg {
    /// A single primitive.
    Primitive(Primitive),
    /// Points inside any operand (at least one operand).
    Union(Vec<Csg>),
    /// Points inside every operand (at least one operand).
    Intersection(Vec<Csg>),
    /// Points inside the first operand and not inside the second.
    Difference(Box<Csg>, Box<Csg>),
}

impl Csg {
    /// The axis-aligned box `[lo, hi]`, m.
    pub fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Self {
        Self::Primitive(Primitive::Cuboid { lo, hi })
    }

    /// A capped cylinder from the centre of its first end cap along `axis`,
    /// m.
    pub fn cylinder(base: [f64; 3], axis: [f64; 3], radius: f64, height: f64) -> Self {
        Self::Primitive(Primitive::Cylinder {
            base,
            axis,
            radius,
            height,
        })
    }

    /// The half-space `{p : normal . p <= offset}`.
    pub fn half_space(normal: [f64; 3], offset: f64) -> Self {
        Self::Primitive(Primitive::HalfSpace { normal, offset })
    }

    /// `self` united with `other`.
    pub fn union(self, other: Csg) -> Self {
        Self::Union(vec![self, other])
    }

    /// `self` intersected with `other`.
    pub fn intersect(self, other: Csg) -> Self {
        Self::Intersection(vec![self, other])
    }

    /// `self` with `other` removed.
    pub fn minus(self, other: Csg) -> Self {
        Self::Difference(Box::new(self), Box::new(other))
    }

    /// Check every primitive and normalise cylinder axes and half-space
    /// normals in place.
    fn validate(&mut self) -> Result<(), &'static str> {
        let finite = |v: &V3| v.iter().all(|c| c.is_finite());
        match self {
            Self::Primitive(Primitive::Cuboid { lo, hi }) => {
                if !finite(lo) || !finite(hi) {
                    return Err("a box corner is not finite");
                }
                if (0..3).any(|k| lo[k] >= hi[k]) {
                    return Err("a box needs lo < hi on every axis");
                }
            }
            Self::Primitive(Primitive::Cylinder {
                base,
                axis,
                radius,
                height,
            }) => {
                if !finite(base) {
                    return Err("a cylinder base is not finite");
                }
                let l = norm(*axis);
                if !finite(axis) || !(l > 0.0 && l.is_finite()) {
                    return Err("a cylinder axis must be finite and non-zero");
                }
                if !(radius.is_finite() && *radius > 0.0) {
                    return Err("a cylinder radius must be finite and positive");
                }
                if !(height.is_finite() && *height > 0.0) {
                    return Err("a cylinder height must be finite and positive");
                }
                *axis = scale(*axis, 1.0 / l);
            }
            Self::Primitive(Primitive::HalfSpace { normal, offset }) => {
                let l = norm(*normal);
                if !finite(normal) || !(l > 0.0 && l.is_finite()) {
                    return Err("a half-space normal must be finite and non-zero");
                }
                if !offset.is_finite() {
                    return Err("a half-space offset is not finite");
                }
                // Divide, not multiply by 1/l: x / sqrt(x*x) is exactly ±1 for an axis normal.
                *normal = [normal[0] / l, normal[1] / l, normal[2] / l];
                *offset /= l;
            }
            Self::Union(v) | Self::Intersection(v) => {
                if v.is_empty() {
                    return Err("a union or intersection needs at least one operand");
                }
                for c in v {
                    c.validate()?;
                }
            }
            Self::Difference(a, b) => {
                a.validate()?;
                b.validate()?;
            }
        }
        Ok(())
    }

    /// Conservative axis-aligned bounds `(lo, hi)` (module docs), possibly
    /// infinite. Requires a validated tree; a solid of a built
    /// [`CsgGeometry`] is validated and bounded.
    pub fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        match self {
            Self::Primitive(Primitive::Cuboid { lo, hi }) => (*lo, *hi),
            Self::Primitive(Primitive::Cylinder {
                base,
                axis,
                radius,
                height,
            }) => {
                let top = [
                    base[0] + height * axis[0],
                    base[1] + height * axis[1],
                    base[2] + height * axis[2],
                ];
                let mut lo = [0.0; 3];
                let mut hi = [0.0; 3];
                for k in 0..3 {
                    let e = radius * (1.0 - axis[k] * axis[k]).max(0.0).sqrt();
                    lo[k] = base[k].min(top[k]) - e;
                    hi[k] = base[k].max(top[k]) + e;
                }
                (lo, hi)
            }
            Self::Primitive(Primitive::HalfSpace { normal, offset }) => {
                let mut lo = [f64::NEG_INFINITY; 3];
                let mut hi = [f64::INFINITY; 3];
                for k in 0..3 {
                    if normal[k] == 1.0 {
                        hi[k] = *offset;
                    } else if normal[k] == -1.0 {
                        lo[k] = -*offset;
                    }
                }
                (lo, hi)
            }
            Self::Union(v) => v.iter().map(Csg::bounds).fold(
                ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
                |(lo, hi), (l, h)| {
                    (
                        [lo[0].min(l[0]), lo[1].min(l[1]), lo[2].min(l[2])],
                        [hi[0].max(h[0]), hi[1].max(h[1]), hi[2].max(h[2])],
                    )
                },
            ),
            Self::Intersection(v) => v.iter().map(Csg::bounds).fold(
                ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3]),
                |(lo, hi), (l, h)| {
                    (
                        [lo[0].max(l[0]), lo[1].max(l[1]), lo[2].max(l[2])],
                        [hi[0].min(h[0]), hi[1].min(h[1]), hi[2].min(h[2])],
                    )
                },
            ),
            Self::Difference(a, _) => a.bounds(),
        }
    }

    /// Whether `p` is inside, with rule-2 ownership of points exactly on a
    /// surface. Requires a validated tree.
    pub fn contains(&self, p: [f64; 3]) -> bool {
        match self {
            Self::Primitive(prim) => prim.contains(p),
            Self::Union(v) => v.iter().any(|c| c.contains(p)),
            Self::Intersection(v) => v.iter().all(|c| c.contains(p)),
            Self::Difference(a, b) => a.contains(p) && !b.contains(p),
        }
    }

    /// The inside spans of the line `o + t d` (`t` over all reals), sorted,
    /// with the rule-4 clean-up at tolerance `tol`. Requires a validated tree.
    fn spans(&self, o: V3, d: V3, tol: f64) -> Vec<Span> {
        let out = match self {
            Self::Primitive(prim) => prim.span(o, d).into_iter().collect(),
            Self::Union(v) => {
                let mut it = v.iter().map(|c| c.spans(o, d, tol));
                let first = it.next().unwrap_or_default();
                it.fold(first, |a, b| union(&a, &b))
            }
            Self::Intersection(v) => {
                let mut it = v.iter().map(|c| c.spans(o, d, tol));
                let first = it.next().unwrap_or_default();
                it.fold(first, |a, b| intersect(&a, &b))
            }
            Self::Difference(a, b) => {
                intersect(&a.spans(o, d, tol), &complement(&b.spans(o, d, tol)))
            }
        };
        clean(out, tol)
    }
}

impl Primitive {
    fn contains(&self, p: V3) -> bool {
        match *self {
            Self::Cuboid { lo, hi } => (0..3).all(|k| in_slab(p[k], lo[k], hi[k], axis(k))),
            Self::Cylinder {
                base,
                axis: a,
                radius,
                height,
            } => {
                let rel = sub(p, base);
                let z = dot(rel, a);
                if !in_slab(z, 0.0, height, a) {
                    return false;
                }
                let w = sub(rel, scale(a, z));
                let c = dot(w, w) - radius * radius;
                c < 0.0 || (c == 0.0 && owns(w))
            }
            Self::HalfSpace { normal, offset } => {
                let s = dot(normal, p) - offset;
                s < 0.0 || (s == 0.0 && owns(normal))
            }
        }
    }

    /// The single inside span of the line `o + t d`, if any.
    fn span(&self, o: V3, d: V3) -> Option<Span> {
        match *self {
            Self::Cuboid { lo, hi } => (0..3).try_fold(Span::ALL, |s, k| {
                clip(s, slab(o[k], d[k], lo[k], hi[k], axis(k))?)
            }),
            Self::Cylinder {
                base,
                axis: a,
                radius,
                height,
            } => {
                let rel = sub(o, base);
                let (z0, dz) = (dot(rel, a), dot(d, a));
                let caps = slab(z0, dz, 0.0, height, a)?;
                let w = sub(rel, scale(a, z0));
                let v = sub(d, scale(a, dz));
                let qa = dot(v, v);
                let qb = dot(w, v);
                let qc = dot(w, w) - radius * radius;
                let side = if qa == 0.0 {
                    // Parallel to the axis: inside the tube or not, all along.
                    if qc < 0.0 || (qc == 0.0 && owns(w)) {
                        Span::ALL
                    } else {
                        return None;
                    }
                } else {
                    let disc = qb * qb - qa * qc;
                    if disc.is_nan() || disc <= 0.0 {
                        return None;
                    }
                    // Numerical Recipes (3rd ed.) section 5.6.
                    let q = -(qb + disc.sqrt().copysign(qb));
                    let (r1, r2) = (q / qa, qc / q);
                    let (t0, t1) = if r1 <= r2 { (r1, r2) } else { (r2, r1) };
                    let radial = |t: f64| {
                        let n = [w[0] + t * v[0], w[1] + t * v[1], w[2] + t * v[2]];
                        scale(n, 1.0 / norm(n))
                    };
                    Span {
                        t0,
                        n0: radial(t0),
                        t1,
                        n1: radial(t1),
                    }
                };
                clip(caps, side)
            }
            Self::HalfSpace { normal, offset } => {
                let s0 = dot(normal, o) - offset;
                let ds = dot(normal, d);
                if ds == 0.0 {
                    (s0 < 0.0 || (s0 == 0.0 && owns(normal))).then_some(Span::ALL)
                } else {
                    let t = -s0 / ds;
                    Some(if ds > 0.0 {
                        Span {
                            t0: f64::NEG_INFINITY,
                            n0: [0.0; 3],
                            t1: t,
                            n1: normal,
                        }
                    } else {
                        Span {
                            t0: t,
                            n0: normal,
                            t1: f64::INFINITY,
                            n1: [0.0; 3],
                        }
                    })
                }
            }
        }
    }
}

/// An inside span `[t0, t1]` of a line, with the outward unit normals of the
/// surfaces at its ends (unused at an infinite end).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Span {
    t0: f64,
    n0: V3,
    t1: f64,
    n1: V3,
}

impl Span {
    const ALL: Span = Span {
        t0: f64::NEG_INFINITY,
        n0: [0.0; 3],
        t1: f64::INFINITY,
        n1: [0.0; 3],
    };
}

/// The span of the slab `[lo, hi]` along the unit vector `u`, for a line at
/// coordinate `x0` moving at rate `dx` (Kay and Kajiya 1986).
fn slab(x0: f64, dx: f64, lo: f64, hi: f64, u: V3) -> Option<Span> {
    if dx == 0.0 {
        return in_slab(x0, lo, hi, u).then_some(Span::ALL);
    }
    let (ta, tb) = ((lo - x0) / dx, (hi - x0) / dx);
    Some(if dx > 0.0 {
        Span {
            t0: ta,
            n0: neg(u),
            t1: tb,
            n1: u,
        }
    } else {
        Span {
            t0: tb,
            n0: u,
            t1: ta,
            n1: neg(u),
        }
    })
}

/// The overlap of two spans, if not empty. Ties in either end go to `a`.
fn clip(a: Span, b: Span) -> Option<Span> {
    let (t0, n0) = if b.t0 > a.t0 {
        (b.t0, b.n0)
    } else {
        (a.t0, a.n0)
    };
    let (t1, n1) = if b.t1 < a.t1 {
        (b.t1, b.n1)
    } else {
        (a.t1, a.n1)
    };
    (t0 < t1).then_some(Span { t0, n0, t1, n1 })
}

/// The intersection of two sorted, disjoint span lists.
fn intersect(a: &[Span], b: &[Span]) -> Vec<Span> {
    let mut out = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if let Some(s) = clip(a[i], b[j]) {
            out.push(s);
        }
        if a[i].t1 < b[j].t1 {
            i += 1;
        } else {
            j += 1;
        }
    }
    out
}

/// The complement of a sorted, disjoint span list; the normals are negated so
/// they stay outward.
fn complement(a: &[Span]) -> Vec<Span> {
    let mut out = Vec::with_capacity(a.len() + 1);
    let (mut t, mut n) = (f64::NEG_INFINITY, [0.0; 3]);
    for s in a {
        if s.t0 > t {
            out.push(Span {
                t0: t,
                n0: n,
                t1: s.t0,
                n1: neg(s.n0),
            });
        }
        (t, n) = (s.t1, neg(s.n1));
    }
    if t < f64::INFINITY {
        out.push(Span {
            t0: t,
            n0: n,
            t1: f64::INFINITY,
            n1: [0.0; 3],
        });
    }
    out
}

/// The union of two sorted, disjoint span lists (De Morgan).
fn union(a: &[Span], b: &[Span]) -> Vec<Span> {
    complement(&intersect(&complement(a), &complement(b)))
}

/// Rule 4: drop spans no longer than `tol`, then close gaps no longer than
/// `tol`.
fn clean(spans: Vec<Span>, tol: f64) -> Vec<Span> {
    let mut out: Vec<Span> = Vec::with_capacity(spans.len());
    for s in spans.into_iter().filter(|s| s.t1 - s.t0 > tol) {
        match out.last_mut() {
            Some(last) if s.t0 - last.t1 <= tol => {
                last.t1 = s.t1;
                last.n1 = s.n1;
            }
            _ => out.push(s),
        }
    }
    out
}

/// A target of CSG solids, each tagged with a material. See the module docs
/// for the ownership rules.
#[derive(Debug, Clone, PartialEq)]
pub struct CsgGeometry {
    materials: Vec<Material>,
    solids: Vec<(Csg, u32)>,
    tol: f64,
    lo: V3,
    hi: V3,
}

impl CsgGeometry {
    /// Build from the material list and `(solid, material index)` pairs, in
    /// priority order (the first listed owns overlaps). Lengths in metres.
    /// Cylinder axes and half-space normals are normalised.
    pub fn new(materials: Vec<Material>, solids: Vec<(Csg, u32)>) -> Result<Self, GeometryError> {
        if materials.is_empty() {
            return Err(GeometryError::NoMaterials);
        }
        if solids.is_empty() {
            return Err(GeometryError::NoSolids);
        }
        let mut solids = solids;
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for (i, (csg, m)) in solids.iter_mut().enumerate() {
            if *m as usize >= materials.len() {
                return Err(GeometryError::SolidMaterialOutOfRange {
                    solid: i,
                    index: *m,
                    n_materials: materials.len(),
                });
            }
            csg.validate()
                .map_err(|reason| GeometryError::CsgInvalid { solid: i, reason })?;
            let (l, h) = csg.bounds();
            if !l.iter().chain(&h).all(|c| c.is_finite()) {
                return Err(GeometryError::CsgUnbounded { solid: i });
            }
            if (0..3).any(|k| l[k] > h[k]) {
                return Err(GeometryError::CsgInvalid {
                    solid: i,
                    reason: "the solid's bounding box is empty",
                });
            }
            for k in 0..3 {
                lo[k] = lo[k].min(l[k]);
                hi[k] = hi[k].max(h[k]);
            }
        }
        let tol = TOL_REL * norm(sub(hi, lo));
        Ok(Self {
            materials,
            solids,
            tol,
            lo,
            hi,
        })
    }

    /// The solid of `region` (validated: unit cylinder axes and half-space
    /// normals).
    pub fn solid(&self, region: usize) -> &Csg {
        &self.solids[region].0
    }

    /// The geometric tolerance of the ownership rules, m.
    pub fn tolerance_m(&self) -> f64 {
        self.tol
    }

    /// Axis-aligned bounds of all solids, `(min, max)`, m.
    pub fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        (self.lo, self.hi)
    }

    /// [`Geometry::locate`] with the offset of rule 2 applied with the given
    /// sign on each axis (all +1 for `locate`).
    fn locate_shifted(&self, pos: V3, sign: V3) -> Option<usize> {
        let p = ownership::shifted(pos, sign, self.tol)?;
        self.solids.iter().position(|(c, _)| c.contains(p))
    }

    /// Find the first exit when the starting region has no span at `tol`.
    /// A barrier can reflect the particle at the very same point without
    /// using any of its free path. Where parts of a solid touch, the steepest
    /// face can send it into a gap and back again indefinitely.
    fn start_on_surface(&self, region: usize, pos: V3, dir: V3, covered: bool) -> (f64, V3) {
        let csg = self.solid(region);
        let exit = self.probe_start(region, pos, dir, covered);
        if covered {
            // A change of material uses no surface normal.
            return exit.unwrap_or((0.0, [0.0; 3]));
        }
        // Use the next flight's span test, including its tolerance. Testing
        // containment of a single point can round to the other side of a face.
        let enters = |d| {
            csg.spans(pos, d, self.tol)
                .iter()
                .any(|s| s.t0 <= self.tol && s.t1 > self.tol)
        };
        let reflected = |n| sub(dir, scale(n, 2.0 * dot(dir, n)));
        if let Some((t, n)) = exit {
            if t > 0.0 {
                return (t, n);
            }
            let back = reflected(n);
            if enters(back)
                || self
                    .probe_start(region, pos, back, false)
                    .is_some_and(|(t, _)| t > self.tol)
            {
                // Includes grazing flights rounded to just outside the solid.
                return (0.0, n);
            }
        }

        let returns = |n| outward(n, dir) > 0.0 && enters(reflected(n));
        let normal = self.corner_normal(csg, pos, dir, returns);
        // Preserve the original exit only if no local interior is resolvable.
        (0.0, normal.or_else(|| exit.map(|(_, n)| n)).unwrap_or(dir))
    }

    /// Probe the twelve edges joining the eight offsets. A narrow wedge can
    /// intersect an edge without containing either endpoint. The cuts supply
    /// both local faces and interior directions even when the original probe
    /// hit a tie at the tip of a bounding box.
    fn corner_normal(
        &self,
        csg: &Csg,
        pos: V3,
        dir: V3,
        returns: impl Fn(V3) -> bool,
    ) -> Option<V3> {
        let radius = self.tol / 3f64.sqrt();
        let mut offsets = Vec::new();
        let mut faces = Vec::new();
        let mut rectangular = true;
        for k in 0..3 {
            for m in 0..8 {
                let mut offset = scale(ownership::octant(m), radius);
                if offset[k] < 0.0 {
                    continue; // each edge once, along its positive axis
                }
                offset[k] = 0.0;
                let mid = [0, 1, 2].map(|i| pos[i] + offset[i]);
                for s in csg.spans(mid, axis(k), 0.0) {
                    let (lo, hi) = (s.t0.max(-radius), s.t1.min(radius));
                    if lo >= hi {
                        continue;
                    }
                    for (t, n) in [(s.t0, s.n0), (s.t1, s.n1)] {
                        // At a diagonal face the multiply and divide in
                        // the plane crossing can round an endpoint one
                        // step beyond the edge.
                        if t.abs() > radius.next_up() {
                            continue;
                        }
                        if returns(n) {
                            return Some(n);
                        }
                        // Only exposed faces count. A bounding plane can
                        // meet a wedge just at its tip.
                        if !faces.contains(&n) {
                            rectangular &= faces.iter().all(|&f| outward(f, n) == 0.0);
                            faces.push(n);
                        }
                    }
                    offset[k] = 0.5 * (lo + hi);
                    offsets.push(offset);
                }
            }
        }
        // At a rectangular corner each reflection turns one independent
        // component inward. Apply the barrier to the steepest face first
        // so every face is tested with its own normal energy.
        if rectangular && faces.len() > 1 {
            let mut steepest = 0.0;
            let mut face = None;
            for &n in &faces {
                let out = outward(n, dir);
                if out > steepest {
                    steepest = out;
                    face = Some(n);
                }
            }
            if face.is_some() {
                return face;
            }
        }

        // An entire probe edge can lie in a face (e.g. y = z). Prefer
        // interior midpoints before testing any reflection, so rounding
        // in the reflected ray cannot select a grazing aim at some azimuths.
        offsets.sort_by_key(|&p| faces.iter().any(|&n| outward(n, p) == 0.0));
        // For unit d and u the normal along d - u reflects d into u.
        // Try every aim that preserves the depth velocity before changing it.
        let lateral = offsets.iter().map(|p| {
            let r = dir[1].hypot(dir[2]) / p[1].hypot(p[2]);
            [dir[0], p[1] * r, p[2] * r]
        });
        lateral
            .chain(offsets.iter().copied().map(normalize))
            .filter(|&u| u != dir)
            .map(|u| normalize(sub(dir, u)))
            .find(|&n| returns(n))
    }

    /// How a flight goes on that starts in `region` but is not in it at
    /// `t = tol`. `covered` says whether another solid is there.
    ///
    /// On an edge or a corner the line of the flight may only touch the solid,
    /// or run along one of its faces, so it need not cross the face it leaves
    /// by. A segment from a point of the solid next to `pos` (one of the eight
    /// offsets of [`Geometry::in_vacuum`]) to the point `tol` along the flight
    /// does: it starts inside and ends outside, or on the surface to rounding,
    /// so its crossing is accepted up to `tol` past its end. Of the faces found
    /// this way the flight leaves by the one it heads out of most steeply.
    ///
    /// If it heads out of none of them, the start was rounded to outside, and
    /// the flight stays in the region up to the face by which its parallel
    /// through such a point leaves.
    fn probe_start(&self, region: usize, pos: V3, dir: V3, covered: bool) -> Option<(f64, V3)> {
        let csg = &self.solids[region].0;
        let ahead = [0, 1, 2].map(|k| pos[k] + self.tol * dir[k]);
        let mut face: Option<(f64, V3)> = None;
        let mut parallel: Option<(f64, V3)> = None;
        for m in 0..8 {
            let Some(p) = ownership::shifted(pos, ownership::octant(m), self.tol) else {
                continue;
            };
            if !csg.contains(p) {
                continue;
            }
            let span_at_p = |d: V3| {
                let spans = csg.spans(p, d, 0.0);
                spans.into_iter().find(|s| s.t0 <= self.tol && s.t1 >= 0.0)
            };
            if let Some(s) = span_at_p(dir) {
                // From the crossing of the parallel to that of the flight, in
                // the plane of the face.
                let shift = dot(sub(p, pos), s.n1) / dot(dir, s.n1);
                let t = (s.t1 + if shift.is_finite() { shift } else { 0.0 }).max(0.0);
                if parallel.is_none_or(|(u, _)| t > u) {
                    parallel = Some((t, s.n1));
                }
            }
            let d = sub(ahead, p);
            let len = norm(d);
            if len == 0.0 {
                continue;
            }
            if let Some(s) = span_at_p(scale(d, 1.0 / len)).filter(|s| s.t1 <= len + self.tol) {
                let out = outward(s.n1, dir);
                if face.is_none_or(|(o, _)| out > o) {
                    face = Some((out, s.n1));
                }
            }
        }
        match face {
            Some((out, n)) if out > 0.0 || (out == 0.0 && covered) => Some((0.0, n)),
            _ => parallel,
        }
    }
}

/// The component of the vector `dir` along the unit normal `n`, or 0 where it
/// is within the rounding error of the scalar product: the flight then lies in
/// the face, and reflecting it in the face would not turn it round. A
/// component along a coordinate axis is exact, however small.
fn outward(n: V3, dir: V3) -> f64 {
    let c = dot(n, dir);
    let size: f64 = (0..3).map(|k| (n[k] * dir[k]).abs()).sum();
    if c.abs() <= 4.0 * f64::EPSILON * size {
        0.0
    } else {
        c
    }
}

impl Geometry for CsgGeometry {
    fn n_materials(&self) -> usize {
        self.materials.len()
    }

    fn material(&self, index: usize) -> &Material {
        &self.materials[index]
    }

    fn n_regions(&self) -> usize {
        self.solids.len()
    }

    fn material_index(&self, region: usize) -> usize {
        self.solids[region].1 as usize
    }

    fn locate(&self, pos: [f64; 3]) -> Option<usize> {
        self.locate_shifted(pos, [1.0; 3])
    }

    fn entry_point(&self) -> [f64; 3] {
        ownership::entry_point(self.lo, self.hi)
    }

    fn exit(&self, region: usize, pos: [f64; 3], dir: [f64; 3], limit: f64) -> Option<Exit> {
        ownership::exit_of(self.flight(region, pos, dir, limit))
    }

    fn flight(&self, region: usize, pos: [f64; 3], dir: [f64; 3], limit: f64) -> Flight {
        let Some(seg) = Segment::new(pos, dir, limit, self.tol) else {
            return Flight::Clear { region };
        };
        let tol = self.tol;
        let n = self.solids.len();

        // Span ends (t, solid, entering, normal) in (tol, limit + tol], and
        // the state of every solid at t = tol (rules 2 and 3).
        let mut events: Vec<(f64, u32, bool, V3)> = Vec::new();
        let mut inside = vec![false; n];
        // Where the flight next enters its own region.
        let mut own_entry = f64::INFINITY;
        for (j, (csg, _)) in self.solids.iter().enumerate() {
            for s in csg.spans(pos, dir, tol) {
                if s.t0 <= tol && s.t1 > tol {
                    inside[j] = true;
                }
                if j == region && s.t0 > tol {
                    own_entry = own_entry.min(s.t0);
                }
                for (t, entering, normal) in [(s.t0, true, s.n0), (s.t1, false, s.n1)] {
                    if t > tol && t <= limit + tol {
                        events.push((t, j as u32, entering, normal));
                    }
                }
            }
        }
        // The walk starts in the flight's own region. If that region is not
        // inside, the flight leaves it at once or, where only rounding put the
        // start outside, stays. Its line may then never cross into the region,
        // so the region ends where the parallel just inside it does.
        if !inside[region] {
            let covered = inside.contains(&true);
            let (t, normal) = self.start_on_surface(region, pos, dir, covered);
            if t < own_entry && t <= limit + tol {
                events.push((t, region as u32, false, normal));
            }
            inside[region] = true;
        }
        events.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));

        ownership::walk(
            &seg,
            region,
            &events,
            &mut inside,
            |i| self.solids[i].1,
            // The leaving end of the solid being left, else any end of the
            // cluster; for an empty cluster (a start mismatch) the reversed
            // flight direction.
            |cluster: &[(f64, u32, bool, V3)], current| {
                cluster
                    .iter()
                    .find(|e| e.1 as usize == current && !e.2)
                    .or_else(|| cluster.first())
                    .map_or(neg(dir), |e| e.3)
            },
        )
    }

    /// A point on the surface of a solid is not in vacuum, whichever of the
    /// eight diagonal offsets (the one of [`Geometry::locate`] and its mirror
    /// images) would put it outside.
    fn in_vacuum(&self, pos: [f64; 3]) -> bool {
        ownership::in_vacuum(|sign| self.locate_shifted(pos, sign))
    }
}

#[cfg(test)]
mod tests {
    use super::super::test_util::{c, enter, si, unit};
    use super::*;

    const TOL: f64 = 1e-12;

    fn spans(c: &Csg, o: V3, d: V3) -> Vec<(f64, f64)> {
        let mut c = c.clone();
        c.validate().unwrap();
        c.spans(o, d, TOL).iter().map(|s| (s.t0, s.t1)).collect()
    }

    fn close(a: f64, b: f64) -> bool {
        a == b || (a - b).abs() <= 1e-12 * (1.0 + a.abs().max(b.abs()))
    }

    fn same(got: &[(f64, f64)], want: &[(f64, f64)]) -> bool {
        got.len() == want.len()
            && got
                .iter()
                .zip(want)
                .all(|(g, w)| close(g.0, w.0) && close(g.1, w.1))
    }

    const INF: f64 = f64::INFINITY;

    #[test]
    fn box_span_and_containment() {
        let b = Csg::cuboid([0.0; 3], [2.0, 1.0, 1.0]);
        let s = spans(&b, [-1.0, 0.5, 0.5], [1.0, 0.0, 0.0]);
        assert!(same(&s, &[(1.0, 3.0)]), "{s:?}");
        let mut b2 = b.clone();
        b2.validate().unwrap();
        let sp = b2.spans([-1.0, 0.5, 0.5], [1.0, 0.0, 0.0], TOL);
        assert_eq!(sp[0].n0, [-1.0, 0.0, 0.0]);
        assert_eq!(sp[0].n1, [1.0, 0.0, 0.0]);
        // Oblique.
        let d = unit([1.0, 1.0, 0.0]);
        let s = spans(&b, [0.0, 0.0, 0.5], d);
        assert!(same(&s, &[(0.0, 2f64.sqrt())]), "{s:?}");
        // Misses, and parallel outside a slab.
        assert!(spans(&b, [-1.0, 2.0, 0.5], [1.0, 0.0, 0.0]).is_empty());
        // Parallel inside: unbounded in that direction only via other axes.
        let s = spans(&b, [1.0, 0.5, 0.5], [0.0, 0.0, 1.0]);
        assert!(same(&s, &[(-0.5, 0.5)]), "{s:?}");
        // A ray lying in the lower face is inside, in the upper face outside.
        assert_eq!(spans(&b, [-1.0, 0.0, 0.5], [1.0, 0.0, 0.0]).len(), 1);
        assert!(spans(&b, [-1.0, 1.0, 0.5], [1.0, 0.0, 0.0]).is_empty());
        // Containment: half-open, lower faces own.
        assert!(b.contains([0.0, 0.0, 0.0]));
        assert!(b.contains([1.0, 0.5, 0.5]));
        assert!(!b.contains([2.0, 0.5, 0.5]));
        assert!(!b.contains([1.0, 1.0, 0.5]));
    }

    #[test]
    fn cylinder_span_caps_and_tangent() {
        // Axis z, radius 1, from z = 0 to 2.
        let cyl = Csg::cylinder([0.0; 3], [0.0, 0.0, 5.0], 1.0, 2.0);
        // Across the axis.
        let s = spans(&cyl, [-3.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        assert!(same(&s, &[(2.0, 4.0)]), "{s:?}");
        // Off-centre chord 2 sqrt(1 - b^2).
        let b = 0.6;
        let s = spans(&cyl, [-3.0, b, 1.0], [1.0, 0.0, 0.0]);
        let h = (1.0 - b * b).sqrt();
        assert!(same(&s, &[(3.0 - h, 3.0 + h)]), "{s:?}");
        // Along the axis: through both caps.
        let s = spans(&cyl, [0.5, 0.0, -1.0], [0.0, 0.0, 1.0]);
        assert!(same(&s, &[(1.0, 3.0)]), "{s:?}");
        let mut v = cyl.clone();
        v.validate().unwrap();
        let sp = v.spans([0.5, 0.0, -1.0], [0.0, 0.0, 1.0], TOL);
        assert_eq!((sp[0].n0, sp[0].n1), ([0.0, 0.0, -1.0], [0.0, 0.0, 1.0]));
        // Oblique, through a cap and the side: enters the bottom cap at
        // (0, 0, 0), leaves the side at x = 1, z = 1.
        let d = unit([1.0, 0.0, 1.0]);
        let s = spans(&cyl, [-1.0, 0.0, -1.0], d);
        assert!(same(&s, &[(2f64.sqrt(), 2.0 * 2f64.sqrt())]), "{s:?}");
        // Tangent: no span.
        assert!(spans(&cyl, [-3.0, 1.0, 1.0], [1.0, 0.0, 0.0]).is_empty());
        // Parallel to the axis outside: none.
        assert!(spans(&cyl, [1.5, 0.0, -1.0], [0.0, 0.0, 1.0]).is_empty());
        // Containment (on the validated, unit-axis tree) and a tilted axis.
        let mut cyl = cyl;
        cyl.validate().unwrap();
        assert!(cyl.contains([0.0, 0.0, 0.0]));
        assert!(cyl.contains([0.5, 0.5, 1.0]));
        assert!(!cyl.contains([0.0, 0.0, 2.0]));
        assert!(!cyl.contains([0.8, 0.8, 1.0]));
        let tilted = Csg::cylinder([0.0; 3], [1.0, 1.0, 0.0], 0.5, 3.0);
        let s = spans(&tilted, [0.0, 0.0, 0.0], unit([1.0, 1.0, 0.0]));
        assert!(same(&s, &[(0.0, 3.0)]), "{s:?}");
    }

    #[test]
    fn half_space_span_and_parallel() {
        // x <= 2.
        let h = Csg::half_space([2.0, 0.0, 0.0], 4.0);
        assert!(same(&spans(&h, [0.0; 3], [1.0, 0.0, 0.0]), &[(-INF, 2.0)]));
        assert!(same(&spans(&h, [0.0; 3], [-1.0, 0.0, 0.0]), &[(-2.0, INF)]));
        // Parallel to the plane: all or nothing.
        assert!(same(
            &spans(&h, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            &[(-INF, INF)]
        ));
        assert!(spans(&h, [3.0, 0.0, 0.0], [0.0, 1.0, 0.0]).is_empty());
        // In the plane: its outward normal +x points along the diagonal, so
        // the plane is outside.
        assert!(spans(&h, [2.0, 0.0, 0.0], [0.0, 1.0, 0.0]).is_empty());
        assert!(!h.contains([2.0, 0.0, 0.0]));
        assert!(h.contains([1.999, 5.0, 5.0]));
        // A plane containing the diagonal: exactly one side owns it.
        let a = Csg::half_space([1.0, -1.0, 0.0], 0.0);
        let b = Csg::half_space([-1.0, 1.0, 0.0], 0.0);
        let p = [1.0, 1.0, 7.0];
        assert_ne!(a.contains(p), b.contains(p));
    }

    #[test]
    fn boolean_spans() {
        let x = [1.0, 0.0, 0.0];
        let o = [-10.0, 0.5, 0.5];
        let a = Csg::cuboid([0.0; 3], [2.0, 1.0, 1.0]);
        let b = Csg::cuboid([1.0, 0.0, 0.0], [3.0, 1.0, 1.0]);
        let far = Csg::cuboid([5.0, 0.0, 0.0], [6.0, 1.0, 1.0]);
        // Overlapping union: one span; disjoint union: two.
        let s = spans(&a.clone().union(b.clone()), o, x);
        assert!(same(&s, &[(10.0, 13.0)]), "{s:?}");
        let s = spans(&a.clone().union(far.clone()), o, x);
        assert!(same(&s, &[(10.0, 12.0), (15.0, 16.0)]), "{s:?}");
        // Abutting: merged (rule 4).
        let ab = Csg::cuboid([2.0, 0.0, 0.0], [3.0, 1.0, 1.0]);
        let s = spans(&a.clone().union(ab), o, x);
        assert!(same(&s, &[(10.0, 13.0)]), "{s:?}");
        // Intersection and difference.
        let s = spans(&a.clone().intersect(b.clone()), o, x);
        assert!(same(&s, &[(11.0, 12.0)]), "{s:?}");
        let s = spans(&a.clone().minus(b.clone()), o, x);
        assert!(same(&s, &[(10.0, 11.0)]), "{s:?}");
        let s = spans(&b.clone().minus(a.clone()), o, x);
        assert!(same(&s, &[(12.0, 13.0)]), "{s:?}");
        // A hole in the middle splits the span; its normals are inward to
        // the hole.
        let hole = Csg::cuboid([0.5, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let mut d = a.clone().minus(hole);
        d.validate().unwrap();
        let sp = d.spans(o, x, TOL);
        assert_eq!(sp.len(), 2);
        assert!(close(sp[0].t1, 10.5) && close(sp[1].t0, 11.0));
        assert_eq!(sp[0].n1, [1.0, 0.0, 0.0]);
        assert_eq!(sp[1].n0, [-1.0, 0.0, 0.0]);
        // Nested: (A u B) - C with C in the middle of the union.
        let cc = Csg::cuboid([1.5, 0.0, 0.0], [2.5, 1.0, 1.0]);
        let s = spans(&a.clone().union(b.clone()).minus(cc), o, x);
        assert!(same(&s, &[(10.0, 11.5), (12.5, 13.0)]), "{s:?}");
        // A flush cut leaves no sliver (rule 4).
        let flush = Csg::cuboid([1.0 - 1e-14, 0.0, 0.0], [5.0, 1.0, 1.0]);
        let s = spans(&b.clone().minus(flush), o, x);
        assert!(s.is_empty(), "{s:?}");
        // Six axis-aligned half-spaces equal the box.
        let six = Csg::Intersection(vec![
            Csg::half_space([-1.0, 0.0, 0.0], 0.0),
            Csg::half_space([1.0, 0.0, 0.0], 2.0),
            Csg::half_space([0.0, -1.0, 0.0], 0.0),
            Csg::half_space([0.0, 1.0, 0.0], 1.0),
            Csg::half_space([0.0, 0.0, -1.0], 0.0),
            Csg::half_space([0.0, 0.0, 1.0], 1.0),
        ]);
        let d = unit([0.3, 0.2, 0.1]);
        assert!(same(
            &spans(&six, [0.1, 0.1, 0.1], d),
            &spans(&a, [0.1, 0.1, 0.1], d)
        ));
        let mut v = six.clone();
        v.validate().unwrap();
        assert_eq!(v.bounds(), ([0.0; 3], [2.0, 1.0, 1.0]));
    }

    #[test]
    fn non_unit_axis_normals_stay_axis_aligned() {
        // 49 * (1/49) != 1 in f64, so normalising must divide, not scale.
        for k in [49.0, 98.0, 103.0, 107.0, 161.0, 187.0] {
            let six = Csg::Intersection(vec![
                Csg::half_space([-k, 0.0, 0.0], 0.0),
                Csg::half_space([k, 0.0, 0.0], 2.0 * k),
                Csg::half_space([0.0, -k, 0.0], 0.0),
                Csg::half_space([0.0, k, 0.0], k),
                Csg::half_space([0.0, 0.0, -k], 0.0),
                Csg::half_space([0.0, 0.0, k], k),
            ]);
            let mut v = six.clone();
            v.validate().unwrap();
            assert_eq!(v.bounds(), ([0.0; 3], [2.0, 1.0, 1.0]), "k = {k}");
        }
    }

    #[test]
    fn validation_and_bounds() {
        let ok = |c: Csg| CsgGeometry::new(vec![si()], vec![(c, 0)]);
        assert!(matches!(
            ok(Csg::cuboid([0.0; 3], [0.0, 1.0, 1.0])),
            Err(GeometryError::CsgInvalid { solid: 0, .. })
        ));
        assert!(matches!(
            ok(Csg::cylinder([0.0; 3], [0.0; 3], 1.0, 1.0)),
            Err(GeometryError::CsgInvalid { .. })
        ));
        assert!(matches!(
            ok(Csg::cylinder([0.0; 3], [0.0, 0.0, 1.0], -1.0, 1.0)),
            Err(GeometryError::CsgInvalid { .. })
        ));
        assert!(matches!(
            ok(Csg::Union(vec![])),
            Err(GeometryError::CsgInvalid { .. })
        ));
        assert_eq!(
            ok(Csg::half_space([1.0, 0.0, 0.0], 1.0)),
            Err(GeometryError::CsgUnbounded { solid: 0 })
        );
        assert_eq!(
            ok(Csg::cuboid([0.0; 3], [1.0; 3]).union(Csg::half_space([1.0, 1.0, 0.0], 1.0))),
            Err(GeometryError::CsgUnbounded { solid: 0 })
        );
        assert!(matches!(
            ok(Csg::cuboid([0.0; 3], [1.0; 3]).intersect(Csg::cuboid([2.0; 3], [3.0; 3]))),
            Err(GeometryError::CsgInvalid { .. })
        ));
        // A box cut by an oblique plane is bounded by the box.
        let g = ok(Csg::cuboid([0.0; 3], [1.0; 3]).minus(Csg::half_space([1.0, 1.0, 1.0], 0.5)))
            .unwrap();
        assert_eq!(g.bounds(), ([0.0; 3], [1.0; 3]));
        // A tilted cylinder's exact box.
        let s = 0.5f64.sqrt();
        let g = ok(Csg::cylinder([0.0; 3], [1.0, 1.0, 0.0], 1.0, 2.0)).unwrap();
        let (lo, hi) = g.bounds();
        let want_lo = [-s, -s, -1.0];
        let want_hi = [2.0 * s + s, 2.0 * s + s, 1.0];
        for k in 0..3 {
            assert!(
                close(lo[k], want_lo[k]) && close(hi[k], want_hi[k]),
                "{lo:?} {hi:?}"
            );
        }
        // Validation normalises the half-space.
        let g =
            ok(Csg::cuboid([0.0; 3], [4.0; 3]).intersect(Csg::half_space([2.0, 0.0, 0.0], 6.0)))
                .unwrap();
        assert_eq!(g.bounds(), ([0.0; 3], [3.0, 4.0, 4.0]));
        assert!(CsgGeometry::new(vec![], vec![(Csg::cuboid([0.0; 3], [1.0; 3]), 0)]).is_err());
        assert_eq!(
            CsgGeometry::new(vec![si()], vec![]),
            Err(GeometryError::NoSolids)
        );
        assert_eq!(
            CsgGeometry::new(vec![si()], vec![(Csg::cuboid([0.0; 3], [1.0; 3]), 1)]),
            Err(GeometryError::SolidMaterialOutOfRange {
                solid: 0,
                index: 1,
                n_materials: 1
            })
        );
    }

    #[test]
    fn mask_listed_first_cuts_into_substrate() {
        // A mask block over part of a substrate, listed first.
        let g = CsgGeometry::new(
            vec![si(), c()],
            vec![
                (Csg::cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]), 1),
                (Csg::cuboid([0.0, 0.0, 0.0], [4.0, 4.0, 4.0]), 0),
            ],
        )
        .unwrap();
        assert_eq!(g.locate([0.5, 0.5, 0.5]), Some(0));
        assert_eq!(g.locate([2.0, 0.5, 0.5]), Some(1));
        let e = g.exit(0, [0.5, 0.5, 0.5], [1.0, 0.0, 0.0], 1e9).unwrap();
        assert!(close(e.distance, 0.5));
        assert_eq!(enter(&e).0, 1);
    }
}
