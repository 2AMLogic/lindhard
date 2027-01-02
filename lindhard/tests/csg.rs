//! Constructive-solid-geometry targets (`lindhard::geometry::CsgGeometry`):
//! analytic chords through a box, a cylinder and a box with a cylindrical
//! hole; agreement with the voxel grid and the triangle mesh on the same
//! boxes; one test per ownership rule; rejection of unbounded solids; and
//! determinism across threads.

use lindhard::geometry::{
    Boundary, Csg, CsgGeometry, Exit, ExitOutcome, Face, Flight, Geometry, GeometryError,
    MeshGeometry, VoxelGrid,
};

mod common;
use common::{
    bare_si as si, box_chord, box_mesh, carbon, close_geom as close, enter, escape, trace, Rng, V3,
};

fn one(c: Csg) -> CsgGeometry {
    CsgGeometry::new(vec![si()], vec![(c, 0)]).unwrap()
}

/// The box `[lo, hi]` as the intersection of six half-spaces.
fn six_planes(lo: V3, hi: V3) -> Csg {
    let mut v = Vec::new();
    for k in 0..3 {
        let mut n = [0.0; 3];
        n[k] = -1.0;
        v.push(Csg::half_space(n, -lo[k]));
        n[k] = 1.0;
        v.push(Csg::half_space(n, hi[k]));
    }
    Csg::Intersection(v)
}

fn same_trace(a: &[(char, f64, V3, usize)], b: &[(char, f64, V3, usize)]) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(x, y)| {
            (x.0, x.3) == (y.0, y.3) && close(x.1, y.1) && (0..3).all(|k| close(x.2[k], y.2[k]))
        })
}

// ---------------------------------------------------------------- chords ----

#[test]
fn box_gives_exact_chords() {
    let (lo, hi) = ([0.0, 0.0, 0.0], [3.0, 2.0, 1.0]);
    let g = one(Csg::cuboid(lo, hi));
    assert_eq!(g.n_regions(), 1);
    assert_eq!(g.n_materials(), 1);
    assert_eq!(g.material_index(0), 0);
    assert_eq!(g.entry_point(), [0.0, 1.0, 0.5]);
    let e = g.exit(0, [0.0, 1.0, 0.5], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert_eq!(e.distance, 3.0);
    assert_eq!(escape(&e), (Face::Back, [1.0, 0.0, 0.0]));
    let e = g.exit(0, [1.0, 1.0, 0.5], [-1.0, 0.0, 0.0], 1e9).unwrap();
    assert_eq!(e.distance, 1.0);
    assert_eq!(escape(&e), (Face::Front, [-1.0, 0.0, 0.0]));
    let e = g.exit(0, [1.0, 1.0, 0.25], [0.0, 1.0, 0.0], 1e9).unwrap();
    assert_eq!(e.distance, 1.0);
    assert_eq!(escape(&e), (Face::Side, [0.0, 1.0, 0.0]));
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    for _ in 0..2000 {
        let o = [3.0 * rng.next(), 2.0 * rng.next(), rng.next()];
        let d = rng.dir();
        let e = g.exit(0, o, d, 1e9).unwrap();
        assert!(close(e.distance, box_chord(o, d, lo, hi)), "{o:?} {d:?}");
    }
    // A limit short of the face: no event.
    assert!(g.exit(0, [1.0, 1.0, 0.5], [1.0, 0.0, 0.0], 1.9).is_none());
    assert!(g.exit(0, [1.0, 1.0, 0.5], [1.0, 0.0, 0.0], 2.0).is_some());
    assert_eq!(
        g.flight(0, [1.0, 1.0, 0.5], [1.0, 0.0, 0.0], 1.0),
        Flight::Clear { region: 0 }
    );
    // Degenerate directions are ignored.
    assert!(g.exit(0, [1.0, 1.0, 0.5], [0.0; 3], 1e9).is_none());
    assert!(g
        .exit(0, [1.0, 1.0, 0.5], [f64::NAN, 0.0, 0.0], 1e9)
        .is_none());
    // Locate and vacuum, voxel convention.
    assert_eq!(g.locate([0.0, 0.0, 0.0]), Some(0));
    assert_eq!(g.locate([3.0, 1.0, 0.5]), None);
    assert_eq!(g.locate([1.0, 1.0, f64::NAN]), None);
    assert!(g.in_vacuum([5.0, 0.0, 0.0]));
    assert!(!g.in_vacuum([3.0, 1.0, 0.5]));
}

/// Analytic exit distance from inside the cylinder of radius `r` about the
/// `x` axis, `0 <= x <= len`, and whether it is through a cap.
fn cylinder_exit(o: V3, d: V3, r: f64, len: f64) -> (f64, bool) {
    let a = d[1] * d[1] + d[2] * d[2];
    let b = o[1] * d[1] + o[2] * d[2];
    let c = o[1] * o[1] + o[2] * o[2] - r * r;
    let side = if a > 0.0 {
        (-b + (b * b - a * c).sqrt()) / a
    } else {
        f64::INFINITY
    };
    let cap = if d[0] > 0.0 {
        (len - o[0]) / d[0]
    } else if d[0] < 0.0 {
        -o[0] / d[0]
    } else {
        f64::INFINITY
    };
    if cap < side {
        (cap, true)
    } else {
        (side, false)
    }
}

#[test]
fn cylinder_gives_analytic_chords() {
    let (r, len) = (0.5, 3.0);
    let g = one(Csg::cylinder([0.0; 3], [1.0, 0.0, 0.0], r, len));
    assert_eq!(g.bounds(), ([0.0, -r, -r], [len, r, r]));
    // Along the axis: the height.
    let e = g.exit(0, [0.0, 0.1, 0.0], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert_eq!(e.distance, len);
    assert_eq!(escape(&e), (Face::Back, [1.0, 0.0, 0.0]));
    // Across the axis: the diameter, then an offset chord 2 sqrt(r^2 - b^2).
    let e = g.exit(0, [1.0, -r, 0.0], [0.0, 1.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 2.0 * r));
    assert_eq!(escape(&e), (Face::Side, [0.0, 1.0, 0.0]));
    let b = 0.3;
    let h = (r * r - b * b).sqrt();
    let e = g.exit(0, [1.0, -h, b], [0.0, 1.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 2.0 * h), "{e:?}");
    let (_, n) = escape(&e);
    assert!(close(n[1], h / r) && close(n[2], b / r));
    // Oblique, from inside.
    let mut rng = Rng(31337);
    for _ in 0..2000 {
        let (rho, phi) = (r * rng.next().sqrt(), std::f64::consts::TAU * rng.next());
        let o = [len * rng.next(), rho * phi.cos(), rho * phi.sin()];
        let d = rng.dir();
        let e = g.exit(0, o, d, 1e9).unwrap();
        let (t, cap) = cylinder_exit(o, d, r, len);
        assert!(close(e.distance, t), "{o:?} {d:?} {e:?} {t}");
        let (face, _) = escape(&e);
        if cap {
            assert_ne!(face, Face::Side);
        }
    }
    // A tangent line does not enter.
    let tangent = one(Csg::cuboid([-1.0; 3], [4.0, 1.0, 1.0]).minus(Csg::cylinder(
        [0.0; 3],
        [1.0, 0.0, 0.0],
        r,
        len,
    )));
    let e = tangent
        .exit(0, [1.0, -1.0, r], [0.0, 1.0, 0.0], 1e9)
        .unwrap();
    assert!(close(e.distance, 2.0), "{e:?}");
}

#[test]
fn box_minus_cylinder_hole() {
    // A 2 x 2 x 2 box with a hole of radius 0.5 drilled along z through
    // its centre.
    let r = 0.5;
    let drill = || Csg::cylinder([1.0, 1.0, -1.0], [0.0, 0.0, 1.0], r, 4.0);
    let block = || Csg::cuboid([0.0; 3], [2.0; 3]);
    let g = one(block().minus(drill()));
    // Bounded by the box it is cut from.
    assert_eq!(g.bounds(), ([0.0; 3], [2.0; 3]));
    for b in [0.0, 0.2, 0.45] {
        let h = (r * r - b * b).sqrt();
        let o = [0.0, 1.0 + b, 1.0];
        assert_eq!(g.locate(o), Some(0));
        // Into the hole: an escape at the hole wall, whose outward normal (of
        // the drilled solid) points into the hole.
        let e = g.exit(0, o, [1.0, 0.0, 0.0], 1e9).unwrap();
        assert!(close(e.distance, 1.0 - h), "{b} {e:?}");
        let (face, n) = escape(&e);
        assert!(close(n[0], h / r) && close(n[1], -b / r), "{n:?}");
        assert_eq!(face, if h > b { Face::Back } else { Face::Side });
        // The hole is vacuum.
        assert!(g.in_vacuum([1.0, 1.0 + b, 1.0]));
        assert_eq!(g.locate([1.0, 1.0 + b, 1.0]), None);
        // From the far wall to the back face.
        let far = [1.0 + h, 1.0 + b, 1.0];
        assert_eq!(g.locate(far), Some(0));
        let e = g.exit(0, far, [1.0, 0.0, 0.0], 1e9).unwrap();
        assert!(close(e.distance, 1.0 - h));
    }
    // Missing the hole: the full chord.
    let e = g.exit(0, [0.0, 1.6, 1.0], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 2.0));
    // Parallel to the hole, beside it.
    let e = g.exit(0, [0.2, 0.2, 0.0], [0.0, 0.0, 1.0], 1e9).unwrap();
    assert!(close(e.distance, 2.0));
    // The same hole filled with a plug of another material listed first:
    // the plug owns the overlap, so the events are the hole walls.
    let plugged = CsgGeometry::new(vec![si(), carbon()], vec![(drill(), 1), (block(), 0)]).unwrap();
    let b = 0.2;
    let h = (r * r - b * b).sqrt();
    let t = trace(&plugged, [0.0, 1.0 + b, 1.0], [1.0, 0.0, 0.0]);
    let want = [('E', 1.0 - h, 1), ('E', 1.0 + h, 0), ('X', 2.0, 0)];
    assert_eq!(t.len(), want.len(), "{t:?}");
    for (x, w) in t.iter().zip(&want) {
        assert_eq!((x.0, x.3), (w.0, w.2));
        assert!(close(x.1, w.1), "{t:?}");
    }
}

// ----------------------------------------------------------- equivalence ----

#[test]
fn csg_box_matches_voxel_grid_and_mesh() {
    let h = 0.5;
    let extent = [4.0 * h, 2.0 * h, 2.0 * h];
    let voxel = VoxelGrid::new(
        vec![si()],
        [4, 2, 2],
        [h; 3],
        vec![0; 16],
        [Boundary::Vacuum; 3],
    )
    .unwrap();
    let mesh = MeshGeometry::new(vec![si()], vec![(box_mesh([0.0; 3], extent), 0)]).unwrap();
    let csg = one(Csg::cuboid([0.0; 3], extent));
    let planes = one(six_planes([0.0; 3], extent));
    assert_eq!(csg.tolerance_m(), mesh.tolerance_m());
    assert_eq!(planes.bounds(), csg.bounds());
    for g in [&csg as &dyn Geometry, &planes] {
        assert_eq!(g.entry_point(), voxel.entry_point());
        assert_eq!(g.entry_point(), mesh.entry_point());
    }
    let mut rng = Rng(12345);
    for _ in 0..3000 {
        let o = [
            extent[0] * rng.next(),
            extent[1] * rng.next(),
            extent[2] * rng.next(),
        ];
        let d = rng.dir();
        let ev = voxel.exit(voxel.locate(o).unwrap(), o, d, 1e9).unwrap();
        let em = mesh.exit(mesh.locate(o).unwrap(), o, d, 1e9).unwrap();
        for g in [&csg as &dyn Geometry, &planes] {
            let ec = g.exit(g.locate(o).unwrap(), o, d, 1e9).unwrap();
            for other in [&ev, &em] {
                assert!(close(ec.distance, other.distance), "{ec:?} {other:?}");
                for k in 0..3 {
                    assert!(close(ec.at[k], other.at[k]));
                }
                assert_eq!(escape(&ec), escape(other));
            }
        }
    }
    // Points on and beside faces agree in `locate` and `in_vacuum`.
    for x in [0.0, 0.5, 1.0, 2.0, 2.5, -0.5] {
        for y in [0.0, 0.5, 1.0, 1.5] {
            for z in [0.0, 0.25, 1.0] {
                let p = [x, y, z];
                for g in [&csg as &dyn Geometry, &planes] {
                    assert_eq!(g.locate(p).is_some(), voxel.locate(p).is_some(), "{p:?}");
                    assert_eq!(g.locate(p).is_some(), mesh.locate(p).is_some(), "{p:?}");
                    assert_eq!(g.in_vacuum(p), voxel.in_vacuum(p), "{p:?}");
                    assert_eq!(g.in_vacuum(p), mesh.in_vacuum(p), "{p:?}");
                }
            }
        }
    }
}

#[test]
fn two_material_csg_matches_voxel_grid_and_mesh() {
    let h = 0.5;
    let cells: Vec<u32> = (0..16).map(|c| u32::from(c % 4 >= 2)).collect();
    let voxel = VoxelGrid::new(
        vec![si(), carbon()],
        [4, 2, 2],
        [h; 3],
        cells,
        [Boundary::Vacuum; 3],
    )
    .unwrap();
    let (a, b) = (([0.0; 3], [1.0; 3]), ([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]));
    let mesh = MeshGeometry::new(
        vec![si(), carbon()],
        vec![(box_mesh(a.0, a.1), 0), (box_mesh(b.0, b.1), 1)],
    )
    .unwrap();
    let csg = CsgGeometry::new(
        vec![si(), carbon()],
        vec![(Csg::cuboid(a.0, a.1), 0), (Csg::cuboid(b.0, b.1), 1)],
    )
    .unwrap();
    let mut rng = Rng(777);
    for _ in 0..3000 {
        let o = [2.0 * rng.next(), rng.next(), rng.next()];
        let d = rng.dir();
        let c = trace(&csg, o, d);
        assert!(same_trace(&c, &trace(&voxel, o, d)), "{o:?} {d:?}");
        assert!(same_trace(&c, &trace(&mesh, o, d)), "{o:?} {d:?}");
    }
    // Start on the shared face, either way: the same events as the grid and
    // the mesh.
    let p = [1.0, 0.3, 0.3];
    let rc = csg.locate(p).unwrap();
    assert_eq!(csg.material_index(rc), 1);
    for dx in [1.0, -1.0] {
        let d = [dx, 0.0, 0.0];
        let ec = csg.exit(rc, p, d, 1e9).unwrap();
        let ev = voxel.exit(voxel.locate(p).unwrap(), p, d, 1e9).unwrap();
        let em = mesh.exit(mesh.locate(p).unwrap(), p, d, 1e9).unwrap();
        assert!(close(ec.distance, ev.distance) && close(ec.distance, em.distance));
        let mat = |g: &dyn Geometry, e: &Exit| match e.outcome {
            ExitOutcome::Enter { region, .. } => Some(g.material_index(region)),
            ExitOutcome::Escape { .. } => None,
        };
        assert_eq!(mat(&csg, &ec), mat(&voxel, &ev));
        assert_eq!(mat(&csg, &ec), mat(&mesh, &em));
    }
}

// ----------------------------------------------------------------- rules ----

fn two_boxes(first_a: bool) -> CsgGeometry {
    // A = [0,2]^3 material 0; B = [1,3] x [0,2] x [0,2] material 1.
    let a = (Csg::cuboid([0.0; 3], [2.0; 3]), 0);
    let b = (Csg::cuboid([1.0, 0.0, 0.0], [3.0, 2.0, 2.0]), 1);
    let solids = if first_a { vec![a, b] } else { vec![b, a] };
    CsgGeometry::new(vec![si(), carbon()], solids).unwrap()
}

#[test]
fn rule_overlap_first_listed_owns() {
    let p = [1.5, 1.0, 1.0];
    let g = two_boxes(true);
    assert_eq!(g.material_index(g.locate(p).unwrap()), 0);
    let g2 = two_boxes(false);
    assert_eq!(g2.material_index(g2.locate(p).unwrap()), 1);
    // A first: B's face at x = 1 is not an event; at x = 2 B takes over.
    let e = g.exit(0, [0.5, 1.0, 1.0], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 1.5));
    assert_eq!(enter(&e).0, 1);
    // B first: the event is at x = 1, and B's end at x = 3 is an escape.
    let ra = g2.locate([0.5, 1.0, 1.0]).unwrap();
    let e = g2.exit(ra, [0.5, 1.0, 1.0], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 0.5));
    assert_eq!(g2.material_index(enter(&e).0), 1);
    let rb = g2.locate([2.5, 1.0, 1.0]).unwrap();
    let e = g2.exit(rb, [2.5, 1.0, 1.0], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 0.5));
    assert_eq!(escape(&e).0, Face::Back);
}

fn abutting() -> CsgGeometry {
    CsgGeometry::new(
        vec![si(), carbon()],
        vec![
            (Csg::cuboid([0.0; 3], [1.0; 3]), 0),
            (Csg::cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]), 1),
        ],
    )
    .unwrap()
}

#[test]
fn rule_surface_belongs_to_the_solid_being_entered() {
    let g = abutting();
    let on_face = [1.0, 0.5, 0.5];
    // `locate` on the shared face: the upper solid (lower faces own).
    assert_eq!(g.locate(on_face), Some(1));
    // On A's lower face it is A; on A's upper (outer) face, vacuum.
    assert_eq!(g.locate([0.0, 0.5, 0.5]), Some(0));
    assert_eq!(g.locate([2.0, 0.5, 0.5]), None);
    // Heading +x: stays in B, leaves at x = 2.
    let e = g.exit(1, on_face, [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 1.0));
    assert_eq!(escape(&e).0, Face::Back);
    // Heading -x from the same point the flight is entering A: an
    // immediate event, with no vacuum between the solids.
    let e = g.exit(1, on_face, [-1.0, 0.0, 0.0], 1e9).unwrap();
    assert_eq!(e.distance, 0.0);
    assert_eq!(enter(&e).0, 0);
    // From inside A through the face: one Enter, at the face.
    let e = g.exit(0, [0.25, 0.5, 0.5], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 0.75));
    let (r, p) = enter(&e);
    assert_eq!(r, 1);
    assert!(close(p[0], 1.0));
}

#[test]
fn rule_surface_start_heading_out_of_its_own_region_leaves_at_once() {
    // From A, listed first, into B: an event at the start, as from B into A.
    let g = abutting();
    let on_face = [1.0, 0.5, 0.5];
    let e = g.exit(0, on_face, [1.0, 0.0, 0.0], 1e9).unwrap();
    assert_eq!((e.distance, e.from_region, enter(&e).0), (0.0, 0, 1));

    // A mask on the quadrant y > 0, z > 0, listed before the slab that fills
    // the rest. `locate` gives the corner line to the mask.
    let (mask, slab) = (
        Csg::cuboid([0.0; 3], [1.0; 3]),
        Csg::cuboid([0.0, -1.0, -1.0], [1.0; 3]),
    );
    let filled = CsgGeometry::new(
        vec![si(), carbon()],
        vec![(mask.clone(), 0), (slab.clone(), 1)],
    )
    .unwrap();
    // The same mask alone, in a scene of the same size.
    let bare = CsgGeometry::new(
        vec![si(), carbon()],
        vec![
            (mask, 0),
            (Csg::cuboid([2.0, -1.0, -1.0], [3.0, 1.0, 1.0]), 1),
        ],
    )
    .unwrap();
    let mut rng = Rng(7);
    for _ in 0..500 {
        let mut d = rng.dir();
        d[0] = d[0].abs();
        // On the corner line, and on each of the two faces next to it.
        for o in [[0.0; 3], [0.5, 0.0, 0.0], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]] {
            assert_eq!(filled.locate(o), Some(0));
            let stays = (o[1] > 0.0 || d[1] > 0.0) && (o[2] > 0.0 || d[2] > 0.0);
            let e = filled.exit(0, o, d, 1e9).unwrap();
            if stays {
                assert!(e.distance > 1e-3, "{o:?} {d:?}: {e:?}");
                continue;
            }
            assert_eq!(e.distance, 0.0, "{o:?} {d:?}");
            assert_eq!(enter(&e), (1, o));
            // The next flight is in the fill and does not return at once.
            let next = filled.exit(1, o, d, 1e9).unwrap();
            assert!(next.distance > 1e-3, "{o:?} {d:?}: {next:?}");

            // Without a fill it escapes, by a face it is heading out of.
            let e = bare.exit(0, o, d, 1e9).unwrap();
            assert_eq!(e.distance, 0.0, "{o:?} {d:?}");
            let (face, n) = escape(&e);
            assert_eq!(face, Face::Side);
            assert!(n == [0.0, -1.0, 0.0] || n == [0.0, 0.0, -1.0], "{n:?}");
            assert!(n[1] * d[1] + n[2] * d[2] > 0.0, "{n:?} {d:?}");
        }
    }

    // A start rounded to just outside and heading in at grazing incidence
    // stays in its region, although it meets the face beyond `tol`.
    let b = one(Csg::cuboid([0.0; 3], [2.0; 3]));
    let tol = b.tolerance_m();
    let o = [1.0, -0.1 * tol, 1.0];
    let e = b.exit(0, o, [1.0, 1e-3, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 1.0), "{e:?}");
    // The same start heading out leaves.
    let e = b.exit(0, o, [1.0, -1e-3, 0.0], 1e9).unwrap();
    assert_eq!((e.distance, escape(&e).1), (0.0, [0.0, -1.0, 0.0]));
}

#[test]
fn reflection_at_a_box_corner_uses_each_face_in_any_csg_tree() {
    let cube = Csg::cuboid([0.0; 3], [1.0; 3]);
    let far = Csg::cuboid([2.0; 3], [3.0; 3]);
    for solid in [
        cube.clone(),
        Csg::Union(vec![cube.clone()]),
        far.clone().union(cube.clone()),
        cube.minus(far),
        six_planes([0.0; 3], [1.0; 3]),
    ] {
        let g = one(solid);
        // Start at a vertex heading out of all three faces. With an
        // unlimited barrier each reflection turns one component inward.
        for (start, sign) in [([0.0; 3], -1.0), ([1.0; 3], 1.0)] {
            let mut d = [6.0, 3.0, 2.0].map(|v| sign * v / 7.0);
            for k in 0..3 {
                let e = g.exit(0, start, d, 10.0).unwrap();
                let mut n = [0.0; 3];
                n[k] = sign;
                assert_eq!((e.distance, escape(&e).1), (0.0, n), "{start:?} {d:?}");
                d[k] = -d[k];
            }
            assert!(close(
                g.exit(0, start, d, 10.0).unwrap().distance,
                7.0 / 6.0
            ));
        }
    }
}

/// The part of the slab `0 <= x <= 1` between the angles `a` and `b` (radians,
/// `a < b < a + pi`) about the `x` axis, measured from `y` towards `z`.
fn wedge(a: f64, b: f64) -> Csg {
    Csg::Intersection(vec![
        Csg::cuboid([0.0, -1.0, -1.0], [1.0; 3]),
        Csg::half_space([0.0, a.sin(), -a.cos()], 0.0),
        Csg::half_space([0.0, -b.sin(), b.cos()], 0.0),
    ])
}

/// Reflect on every escape from the start, however large the normal energy.
/// A barrier that never lets the ion through must still let it travel.
fn reflect_at_corner(g: &CsgGeometry, azimuth: f64, max_reflections: usize) -> usize {
    let (sin, cos) = 7f64.to_radians().sin_cos();
    let (s, c) = azimuth.to_radians().sin_cos();
    let mut dir = [cos, sin * c, sin * s];
    let start = [0.0; 3];
    for reflections in 0..=max_reflections {
        let e = g.exit(0, start, dir, 1e9).unwrap();
        if e.distance > g.tolerance_m() {
            assert_eq!(escape(&e).0, Face::Back, "{azimuth}°: {e:?}");
            assert!(close(dir[0], cos), "{azimuth}°: {dir:?}");
            return reflections;
        }
        let (face, n) = escape(&e);
        let dn = dir[0] * n[0] + dir[1] * n[1] + dir[2] * n[2];
        assert_eq!(face, Face::Side, "{azimuth}°: {dir:?} {n:?}");
        assert!(dn > 0.0 && close(n.iter().map(|x| x * x).sum(), 1.0));
        dir = [0, 1, 2].map(|k| dir[k] - 2.0 * dn * n[k]);
    }
    panic!("still at the corner after {max_reflections} reflections at {azimuth}°: {dir:?}");
}

#[test]
fn reflection_at_a_rotated_right_angle_uses_both_faces() {
    // The sides y = ±z pass through the diagonal probes. Only the cuts
    // between those probes reveal the inside of this corner.
    let g = one(Csg::Intersection(vec![
        Csg::cuboid([0.0, -1.0, -1.0], [1.0; 3]),
        Csg::half_space([0.0, 1.0, 1.0], 0.0),
        Csg::half_space([0.0, 1.0, -1.0], 0.0),
    ]));
    assert_eq!(reflect_at_corner(&g, 0.0, 2), 2);
}

#[test]
fn reflection_at_a_45_degree_tip_keeps_depth_and_varies_smoothly_with_azimuth() {
    // The imported triangular mask 0 <= z <= y, its mirror in y = z,
    // and the other diagonal. Turn the beam with each triangle.
    let (sin, cos) = 7f64.to_radians().sin_cos();
    for (swap, sign) in [(false, 1.0), (true, 1.0), (false, -1.0)] {
        let orient = |x, y, z| if swap { [x, z, y] } else { [x, y, sign * z] };
        let end = orient(10e-9, 100e-9, 100e-9);
        let mask = Csg::cuboid(end.map(|v: f64| v.min(0.0)), end.map(|v| v.max(0.0)))
            .intersect(Csg::half_space(orient(0.0, -1.0, 1.0), 0.0));
        // Changing the window can round a cut at a probe endpoint just
        // beyond it. The same two sides must still be found.
        for w in [200e-9, 241e-9] {
            let slab = Csg::cuboid([10e-9, -w, -w], [40e-9, w, w]);
            let g = CsgGeometry::new(vec![si()], vec![(mask.clone(), 0), (slab, 0)]).unwrap();
            let mut previous: Option<f64> = None;
            for tenth in 0..3600 {
                let azimuth = f64::from(tenth) / 10.0;
                let (s, c) = azimuth.to_radians().sin_cos();
                let d = orient(cos, sin * c, sin * s);
                let e = g.exit(0, [0.0; 3], d, 1.0).unwrap();
                if e.distance > 0.0 {
                    assert!(azimuth <= 45.0);
                    continue;
                }
                let (face, n) = escape(&e);
                assert_eq!((face, n[0]), (Face::Side, 0.0), "{azimuth}°: {e:?}");
                let dn = d[1] * n[1] + d[2] * n[2];
                let back = [0, 1, 2].map(|k| d[k] - 2.0 * dn * n[k]);
                let next = g.exit(0, [0.0; 3], back, 1.0).unwrap();
                assert!(close(next.at[0], 40e-9), "{azimuth}°: {next:?}");

                // Between 90 and 315 degrees neither side alone can
                // reflect into the mask. For a fixed interior aim angle a,
                // E_normal = E_lateral sin²((azimuth - a) / 2), so its
                // slope is at most E_lateral / 2 per radian.
                if tenth > 900 && tenth < 3150 {
                    let energy = 200.0 * dn * dn;
                    if let Some(last) = previous {
                        let bound = 0.5 * 200.0 * sin * sin * 0.1_f64.to_radians();
                        assert!(
                            (energy - last).abs() <= bound,
                            "{azimuth}°: {last} to {energy}"
                        );
                    }
                    previous = Some(energy);
                }
            }
        }
    }
}

#[test]
fn reflection_at_two_touching_triangles() {
    // The two prisms of an imported 10 nm mask. The second meets the
    // y = 0 plane of its bounding box only at the tip of its slanted face.
    let cut = [0.0, -150.0, 40.0];
    let left = Csg::cuboid([0.0, -40e-9, 0.0], [10e-9, 0.0, 150e-9])
        .intersect(Csg::half_space(cut, 150.0 * 40e-9));
    let right = Csg::cuboid([0.0; 3], [10e-9, 40e-9, 150e-9]).intersect(Csg::half_space(cut, 0.0));
    let slab = Csg::cuboid([10e-9, -200e-9, -200e-9], [40e-9, 200e-9, 200e-9]);
    // The bounding plane touches the tip without forming a face there.
    // Both masks must admit the reflected ray after at most one bounce.
    for mask in [left.union(right.clone()), right] {
        let g = CsgGeometry::new(vec![si()], vec![(mask, 0), (slab.clone(), 0)]).unwrap();
        assert_eq!(g.locate([0.0; 3]), Some(0));
        assert_eq!(reflect_at_corner(&g, 225.0, 1), 1);
        for tenth in 0..3600 {
            reflect_at_corner(&g, f64::from(tenth) / 10.0, 1);
        }
    }
}

#[test]
fn reflection_at_three_touching_wedges() {
    let sector = |a: f64, b: f64| wedge(a.to_radians(), b.to_radians());
    let g = one(Csg::Union(vec![
        sector(20.0, 60.0),
        sector(120.0, 165.0),
        sector(200.0, 260.0),
    ]));
    assert_eq!(g.locate([0.0; 3]), Some(0));
    for tenth in 0..3600 {
        reflect_at_corner(&g, f64::from(tenth) / 10.0, 1);
    }
}

#[test]
fn reflection_at_a_wedge_between_diagonal_offsets() {
    let g = one(wedge(0.1, 0.11));
    assert_eq!(reflect_at_corner(&g, 90.0, 1), 1);
}

#[test]
fn rule_surface_start_at_a_slanted_corner_goes_to_the_solid_ahead() {
    let slab = || Csg::cuboid([0.0, -1.0, -1.0], [1.0; 3]);
    let filled =
        |mask: Csg| CsgGeometry::new(vec![si(), carbon()], vec![(mask, 0), (slab(), 1)]).unwrap();
    // The wedge alone, in a scene of the same size.
    let bare = |mask: Csg| {
        let far = Csg::cuboid([2.0, -1.0, -1.0], [3.0, 1.0, 1.0]);
        CsgGeometry::new(vec![si(), carbon()], vec![(mask, 0), (far, 1)]).unwrap()
    };
    let o = [0.0; 3];
    let (sin, cos) = 7f64.to_radians().sin_cos();
    let towards = |phi: f64| [cos, sin * phi.cos(), sin * phi.sin()];

    // Wedges and directions on multiples of 45 degrees, so that flights also
    // run in the faces, exactly or to rounding (cos 270 degrees is -2e-16).
    // Wherever the flight starts, it ends at the back of the slab.
    let eighth = std::f64::consts::FRAC_PI_4;
    for a in 0..8 {
        for width in 1..4 {
            let g = filled(wedge(f64::from(a) * eighth, f64::from(a + width) * eighth));
            for k in 0..8 {
                let mut d = towards(f64::from(k) * eighth);
                for exact in [false, true] {
                    if exact {
                        d = d.map(|c| if c.abs() < 1e-12 { 0.0 } else { c });
                    }
                    for start in 0..2 {
                        let what = format!("{a} {width} {k} {exact} {start}");
                        let (mut region, mut pos, mut events) = (start, o, 0);
                        let e = loop {
                            let e = g.exit(region, pos, d, 1e9).expect(&what);
                            if matches!(e.outcome, ExitOutcome::Escape { .. }) {
                                break e;
                            }
                            (region, pos) = enter(&e);
                            events += 1;
                            assert!(events <= 2, "{what}: {e:?}");
                        };
                        assert!(close(e.at[0], 1.0), "{what}: {e:?}");
                        assert_eq!(escape(&e).0, Face::Back, "{what}");
                    }
                }
            }
        }
    }

    // The mask z <= y of a slanted polygon, and a flight along z.
    let g = filled(Csg::Intersection(vec![
        Csg::cuboid([0.0; 3], [1.0; 3]),
        Csg::half_space([0.0, -1.0, 1.0], 0.0),
    ]));
    assert_eq!(g.locate(o), Some(0));
    let d = [cos, 0.0, sin];
    let e = g.exit(0, o, d, 1e9).unwrap();
    assert_eq!((e.distance, enter(&e)), (0.0, (1, o)));
    assert!(close(g.exit(1, o, d, 1e9).unwrap().distance, 1.0 / cos));

    // Any wedge, also one too thin to hold a diagonal offset, and any
    // direction.
    let mut rng = Rng(11);
    let mut turn = || {
        let d = rng.dir();
        d[2].atan2(d[1]) + std::f64::consts::PI
    };
    for _ in 0..2000 {
        let (a, width, phi) = (turn(), 0.02 + 0.49 * turn(), turn());
        let ahead = (phi - a).rem_euclid(std::f64::consts::TAU);
        let edges = [0.0, width, std::f64::consts::TAU];
        if edges.iter().any(|edge| (ahead - edge).abs() < 1e-3) {
            continue;
        }
        let d = towards(phi);
        let what = format!("{a} {width} {phi}");
        let e = filled(wedge(a, a + width)).exit(0, o, d, 1e9).unwrap();
        let alone = bare(wedge(a, a + width)).exit(0, o, d, 1e9).unwrap();
        if ahead < width {
            assert!(close(e.at[0], 1.0) && close(alone.at[0], 1.0), "{what}");
            continue;
        }
        assert_eq!((e.distance, enter(&e)), (0.0, (1, o)), "{what}");
        // Without a fill it escapes at once, by a surface it heads out of.
        assert_eq!(alone.distance, 0.0, "{what}");
        let n = escape(&alone).1;
        assert!(close(n[0] * n[0] + n[1] * n[1] + n[2] * n[2], 1.0));
        assert!(n[0] * d[0] + n[1] * d[1] + n[2] * d[2] > 0.0, "{what}");
    }
}

#[test]
fn rule_surface_start_ignores_other_parts_of_its_solid_further_along() {
    // One solid of two parts: a square with a corner at the origin, and a
    // triangle elsewhere with a slanted side whose plane holds the origin. The
    // flight leaves the square at the origin along that plane.
    let square = Csg::cuboid([0.0; 3], [500.0, 1000.0, 1000.0]);
    let (sin, cos) = 7f64.to_radians().sin_cos();
    for (near, far) in [(1.0, 8.0), (3.0, 40.0), (0.01, 900.0)] {
        for slope in [3.0, 1.0, 0.3, 1.7] {
            let side = Csg::half_space([0.0, slope, -1.0], 0.0);
            let triangle = Csg::Intersection(vec![
                Csg::cuboid([0.0, -far, -slope * far], [500.0, -near, -slope * near]),
                side,
            ]);
            let mask = Csg::Union(vec![square.clone(), triangle]);
            let slab = Csg::cuboid([0.0, -1000.0, -3000.0], [500.0, 1000.0, 1000.0]);
            let g = CsgGeometry::new(vec![si(), carbon()], vec![(mask, 0), (slab, 1)]).unwrap();
            let o = [0.0; 3];
            assert_eq!(g.locate(o), Some(0));
            let w = 1f64.hypot(slope);
            // Along the side to rounding, and turned a little either way.
            for turn in [0.0, 1e-15, -1e-15, 1e-12, -1e-12, 1e-6, -1e-6] {
                let d = [
                    cos,
                    sin * (-1.0 / w + turn),
                    sin * (-slope / w - turn / slope),
                ];
                let what = format!("{near} {far} {slope} {turn}");
                // Also on a flight far too short to reach the triangle.
                for limit in [1e-3 * near, 1e9] {
                    let e = g.exit(0, o, d, limit).expect(&what);
                    assert_eq!((e.distance, enter(&e)), (0.0, (1, o)), "{what}");
                }
                let next = g.exit(1, o, d, 1e9).unwrap();
                assert!(next.distance > near, "{what}: {next:?}");
            }

            // The side moved away from the origin by far less than `tol`, and a
            // flight that crosses it part of the way along.
            let (n, shift) = ([0.0, slope / w, -1.0 / w], 1e-3 * g.tolerance_m());
            let triangle = Csg::Intersection(vec![
                Csg::cuboid([0.0, -far, -slope * far], [500.0, -near, -slope * near]),
                Csg::half_space(n, -shift),
            ]);
            let mask = Csg::Union(vec![square.clone(), triangle]);
            let slab = Csg::cuboid([0.0, -1000.0, -3000.0], [500.0, 1000.0, 1000.0]);
            let g = CsgGeometry::new(vec![si(), carbon()], vec![(mask, 0), (slab, 1)]).unwrap();
            let crossing = (near + 1.0) * w / sin;
            let turn = -shift / crossing;
            let d = [cos, -sin / w + turn * n[1], -sin * slope / w + turn * n[2]];
            let next = g.exit(1, o, d, 1e9).unwrap();
            assert!((next.distance / crossing - 1.0).abs() < 1e-3, "{next:?}");
            assert_eq!(enter(&next).0, 0);
            for limit in [1e-3 * near, 1e9] {
                let e = g.exit(0, o, d, limit).expect("the flight leaves");
                assert_eq!(
                    (e.distance, enter(&e)),
                    (0.0, (1, o)),
                    "{near} {far} {slope}"
                );
            }

            // The square's own face still holds a start rounded to outside it.
            let tol = g.tolerance_m();
            let e = g.exit(0, [1.0, -0.1 * tol, 1.0], [1.0, 1e-3, 0.0], 1e9);
            assert!(close(e.unwrap().at[0], 500.0));
        }
    }
}

#[test]
fn rule_surface_start_leaves_by_the_face_it_runs_along_whatever_the_rounding() {
    // Along an edge of a film and out of it by 2e-17 only, for many widths: in
    // some of them the crossing rounds to just past the point `tol` ahead.
    let tilt = 7f64.to_radians();
    let azimuth = 270f64.to_radians();
    let along = [
        tilt.cos(),
        tilt.sin() * azimuth.cos(),
        tilt.sin() * azimuth.sin(),
    ];
    assert!(along[1] < 0.0 && along[1] > -1e-15);
    for i in 0..400 {
        let w = 1.0 + 0.5 * f64::from(i);
        let g = CsgGeometry::new(
            vec![si()],
            vec![
                (Csg::cuboid([0.0, 0.0, -w], [10.0, 1000.0, w]), 0),
                (Csg::cuboid([10.0, 0.0, -w], [40.0, 1000.0, w]), 0),
            ],
        )
        .unwrap();
        // On the lower face, and mirrored on the upper one.
        for (o, sign) in [([0.0; 3], 1.0), ([0.0, 1000.0, 0.0], -1.0)] {
            let d = [along[0], sign * along[1], along[2]];
            for limit in [1e-3, 1e9] {
                let e = g.exit(0, o, d, limit).expect("the flight leaves");
                assert_eq!(e.distance, 0.0, "{w}");
                assert_eq!(escape(&e), (Face::Side, [0.0, -sign, 0.0]), "{w}");
            }
            // Turned round by a surface barrier, it stays in the film.
            let back = [d[0], -d[1], d[2]];
            let e = g.exit(0, o, back, 1e9).unwrap();
            assert!(e.distance > 0.5 && e.at[0] > 1.0, "{w}: {e:?}");
        }
    }
}

#[test]
fn rule_surface_start_along_a_slanted_face_neither_tunnels_nor_hangs() {
    // A flight along a slanted face to rounding, from a start rounded to
    // either side of it, with an unlimited surface barrier. It is turned round
    // at the face at most a few times, then follows the film to its back.
    let (sin, cos) = 7f64.to_radians().sin_cos();
    let mut rng = Rng(5);
    for i in 0..4000 {
        let angle = 2.0 * std::f64::consts::PI * rng.dir()[0];
        let (n, a) = (
            [0.0, angle.sin(), -angle.cos()],
            [0.0, angle.cos(), angle.sin()],
        );
        let g = one(Csg::Intersection(vec![
            Csg::cuboid([0.0, -1.0, -1.0], [1.0; 3]),
            Csg::half_space(n, 0.0),
        ]));
        let off = g.tolerance_m() * [0.0, 1e-7, -1e-7, 1e-3, -1e-3][i % 5];
        let o = [0.0, off * n[1], off * n[2]];
        let turn = [0.0, 1e-17, -1e-17, 1e-15, -1e-15, 1e-12, -1e-12][i % 7];
        let mut d = [cos, sin * a[1] + turn * n[1], sin * a[2] + turn * n[2]];
        let mut pos = o;
        let mut events = 0;
        loop {
            let e = g.exit(0, pos, d, 1e9).unwrap();
            let (face, m) = escape(&e);
            pos = e.at;
            if face == Face::Back {
                break;
            }
            // By the slanted face, at once or as soon as the line crosses it.
            assert!((0..3).all(|k| close(m[k], n[k])), "{i}: {e:?}");
            assert!((pos[1] * n[1] + pos[2] * n[2]).abs() <= g.tolerance_m());
            let dn = m[0] * d[0] + m[1] * d[1] + m[2] * d[2];
            assert!(dn > 0.0, "{i}: {dn}");
            d = [0, 1, 2].map(|k| d[k] - 2.0 * dn * m[k]);
            events += 1;
            assert!(events <= 3, "{i}: {d:?}");
        }
        assert!(close(pos[0], 1.0), "{i}: left the back at {pos:?}");
    }
}

#[test]
fn rule_surface_just_crossed_is_not_hit_again() {
    let g = abutting();
    let mut rng = Rng(99);
    for _ in 0..500 {
        let mut d = rng.dir();
        d[0] = d[0].abs() + 0.2;
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let d = d.map(|c| c / l);
        let o = [0.5, 0.25 + 0.5 * rng.next(), 0.25 + 0.5 * rng.next()];
        let e = g.exit(0, o, d, 1e9).unwrap();
        if let ExitOutcome::Enter { region, pos } = e.outcome {
            let e2 = g.exit(region, pos, d, 1e9).unwrap();
            assert!(e2.distance > 1e-3, "{e2:?}");
            assert!(escape(&e2).1[0] != -1.0);
        }
    }
    // Crossings within `tol` of the start are ignored; just beyond, they
    // count.
    let b = one(Csg::cuboid([0.0; 3], [2.0; 3]));
    let tol = b.tolerance_m();
    assert!(close(tol, 1e-10 * 12f64.sqrt()));
    let e = b.exit(0, [0.0, 1.0, 1.0], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert_eq!(e.distance, 2.0);
    let e = b
        .exit(0, [2.0 - 0.5 * tol, 1.0, 1.0], [-1.0, 0.0, 0.0], 1e9)
        .unwrap();
    assert!(close(e.distance, 2.0 - 0.5 * tol));
    let e = b
        .exit(0, [2.0 - 3.0 * tol, 1.0, 1.0], [1.0, 0.0, 0.0], 1e9)
        .unwrap();
    assert!(e.distance > tol && e.distance < 4.0 * tol, "{e:?}");
}

#[test]
fn rule_shared_face_passes_directly_and_coincident_surfaces_cancel() {
    // Two solids sharing a face: straight through, at an edge too.
    let g = CsgGeometry::new(
        vec![si(), carbon()],
        vec![
            (Csg::cuboid([0.0; 3], [2.0; 3]), 0),
            (Csg::cuboid([2.0, 0.0, 0.0], [4.0, 2.0, 2.0]), 1),
        ],
    )
    .unwrap();
    let c = [1.0, 1.0, 1.0];
    let e = g.exit(0, c, [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 1.0));
    let (r, p) = enter(&e);
    assert_eq!(r, 1);
    let e = g.exit(1, p, [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 2.0));
    assert_eq!(escape(&e).0, Face::Back);
    let s = 0.5f64.sqrt();
    let e = g.exit(0, [1.0, 1.0, 1.0], [s, s, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 2f64.sqrt()), "{e:?}");
    // Two halves of one solid united along a face: no event inside, even
    // with the second half cut a hair short of the first.
    let u = one(Csg::cuboid([0.0; 3], [1.0; 3])
        .union(Csg::cuboid([1.0 + 1e-14, 0.0, 0.0], [2.0, 1.0, 1.0])));
    let e = u.exit(0, [0.5, 0.5, 0.5], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 1.5));
    // A cut that stops within `tol` of the far face leaves no sliver: the
    // flight out of the neighbouring solid escapes instead of entering it.
    let f = CsgGeometry::new(
        vec![si(), carbon()],
        vec![
            (
                Csg::cuboid([0.0; 3], [2.0; 3])
                    .minus(Csg::cuboid([-1.0; 3], [2.0 - 1e-14, 3.0, 3.0])),
                1,
            ),
            (Csg::cuboid([2.0, 0.0, 0.0], [4.0, 2.0, 2.0]), 0),
        ],
    )
    .unwrap();
    let e = f.exit(1, [3.0, 1.0, 1.0], [-1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 1.0));
    assert_eq!(escape(&e).0, Face::Front);
}

#[test]
fn same_material_solids_are_not_an_event() {
    let g = CsgGeometry::new(
        vec![si()],
        vec![
            (Csg::cuboid([0.0; 3], [1.0; 3]), 0),
            (Csg::cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]), 0),
        ],
    )
    .unwrap();
    let e = g.exit(0, [0.5, 0.5, 0.5], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 1.5));
    assert_eq!(escape(&e).0, Face::Back);
    assert_eq!(
        g.flight(0, [0.5, 0.5, 0.5], [1.0, 0.0, 0.0], 1.0),
        Flight::Clear { region: 1 }
    );
    // A vacuum gap between same-material solids is an escape.
    let gap = CsgGeometry::new(
        vec![si()],
        vec![
            (Csg::cuboid([0.0; 3], [1.0; 3]), 0),
            (Csg::cuboid([1.5, 0.0, 0.0], [2.5, 1.0, 1.0]), 0),
        ],
    )
    .unwrap();
    let e = gap.exit(0, [0.5, 0.5, 0.5], [1.0, 0.0, 0.0], 1e9).unwrap();
    assert!(close(e.distance, 0.5));
    escape(&e);
}

// ------------------------------------------------------------- rejection ----

#[test]
fn unbounded_and_invalid_solids_are_rejected() {
    // z <= 0.5 (normalised on build).
    let hs = || Csg::half_space([0.0, 0.0, 2.0], 1.0);
    assert_eq!(
        CsgGeometry::new(vec![si()], vec![(hs(), 0)]),
        Err(GeometryError::CsgUnbounded { solid: 0 })
    );
    // Second solid unbounded: named by its index.
    assert_eq!(
        CsgGeometry::new(
            vec![si()],
            vec![(Csg::cuboid([0.0; 3], [1.0; 3]), 0), (hs(), 0)]
        ),
        Err(GeometryError::CsgUnbounded { solid: 1 })
    );
    // Bounded by an intersection: accepted (a half box).
    let g = one(Csg::cuboid([0.0; 3], [1.0; 3]).intersect(hs()));
    assert_eq!(g.bounds(), ([0.0; 3], [1.0, 1.0, 0.5]));
    let g = one(Csg::cuboid([0.0, 0.0, -1.0], [1.0; 3]).intersect(hs()));
    let e = g.exit(0, [0.5, 0.5, -0.5], [0.0, 0.0, 1.0], 1e9).unwrap();
    assert!(close(e.distance, 1.0));
    assert_eq!(escape(&e).1, [0.0, 0.0, 1.0]);
    let err = CsgGeometry::new(
        vec![si()],
        vec![(Csg::cylinder([0.0; 3], [0.0, 0.0, 1.0], 1.0, 0.0), 0)],
    )
    .unwrap_err();
    assert!(matches!(err, GeometryError::CsgInvalid { solid: 0, .. }));
    assert!(err.to_string().contains("height"), "{err}");
}

// ----------------------------------------------------------- determinism ----

#[test]
fn queries_are_deterministic_across_threads() {
    let build = || {
        CsgGeometry::new(
            vec![si(), carbon()],
            vec![
                (
                    Csg::cylinder([0.5, 0.5, -1.0], [0.1, 0.2, 1.0], 0.2, 3.0),
                    1,
                ),
                (
                    Csg::cuboid([0.0; 3], [1.0; 3])
                        .union(Csg::cuboid([0.5, 0.0, 0.0], [1.5, 1.0, 1.0]))
                        .intersect(Csg::half_space([1.0, 1.0, 1.0], 2.8))
                        .minus(Csg::cylinder([1.2, 0.5, 0.0], [0.0, 1.0, 0.0], 0.1, 1.0)),
                    0,
                ),
            ],
        )
        .unwrap()
    };
    let g = build();
    assert_eq!(g, build());
    let mut rng = Rng(2024);
    let rays: Vec<(V3, V3)> = (0..4000)
        .map(|_| ([0.2 + 0.6 * rng.next(), rng.next(), rng.next()], rng.dir()))
        .filter(|(o, _)| g.locate(*o).is_some())
        .collect();
    assert!(rays.len() > 1000);
    let run = |g: &CsgGeometry, rays: &[(V3, V3)]| -> Vec<Option<Exit>> {
        rays.iter()
            .map(|&(o, d)| g.exit(g.locate(o).unwrap(), o, d, 1e9))
            .collect()
    };
    let serial = run(&g, &rays);
    for threads in [2usize, 8] {
        let chunk = rays.len().div_ceil(threads);
        let parts: Vec<Vec<Option<Exit>>> = std::thread::scope(|s| {
            let handles: Vec<_> = rays
                .chunks(chunk)
                .map(|c| {
                    let g = &g;
                    s.spawn(move || run(g, c))
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let merged: Vec<_> = parts.into_iter().flatten().collect();
        assert_eq!(merged.len(), serial.len());
        for (a, b) in merged.iter().zip(&serial) {
            let (a, b) = (a.unwrap(), b.unwrap());
            assert_eq!(a.distance.to_bits(), b.distance.to_bits());
            assert_eq!(a, b);
        }
    }
}
