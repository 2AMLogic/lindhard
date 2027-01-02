//! Unit tests of the layout import past the tool seam: the process stack,
//! the checks on an export, the polygon decomposition and the target built
//! from it. The exports here are written by hand in the tool's documented
//! shape; the tests against the tool's own output are in
//! `lindhard-cli/tests/import_layout.rs`.

use super::*;
use lindhard::geometry::Flight;
use lindhard::input::Resolved;

/// A cap, a film patterned by 1/1 (mask), one patterned by 1/0 (etch, with
/// a fill) and a substrate.
const STACK: &str = r#"
[[stack]]
material = "C"
thickness_nm = 10.0

[[stack]]
layer = [1, 1]
rule = "mask"
material = "SiO2"
thickness_nm = 40.0

[[stack]]
layer = [1, 0]
rule = "etch"
material = "Si"
fill = "SiO2"
thickness_nm = 20.0

[[stack]]
material = "Si"
thickness_nm = 500.0
"#;

const BASE: &str = r#"
[beam]
ion = "B"
energy_ev = 5000.0

# Every energy is set in the material, so a stack may use any subset.
[materials.Si]
density_g_cm3 = 2.33
elements = [{ symbol = "Si", atom_fraction = 1.0, e_d_ev = 15.0 }]

[materials.C]
density_g_cm3 = 2.2
elements = [{ symbol = "C", atom_fraction = 1.0, e_d_ev = 28.0 }]

[materials.SiO2]
density_g_cm3 = 2.2
elements = [
  { symbol = "Si", atom_fraction = 1.0, e_d_ev = 15.0 },
  { symbol = "O", atom_fraction = 2.0, e_d_ev = 20.0, e_s_ev = 2.0 },
]

[physics]
primary_cutoff_ev = 5.0
recoil_cutoff_ev = 2.0

[run]
ions = 10
seed = 1
"#;

/// An export in the shape of `klt polygons --format json`.
fn export(layers: &str) -> String {
    format!(
        r#"{{"schema_version": 1, "file": "f.gds", "dbu_um": 0.001, "top_cell": "TOP",
            "region_um": null, "max_polygons": 0, "max_vertices": 0, "truncated": false,
            "layers": [{layers}]}}"#
    )
}

/// 1/0: the 2 x 1 um rectangle two overlapping rectangles merge into.
const RECTANGLE: &str = r#"{"layer": 1, "datatype": 0, "merged_area_um2": 2.0,
    "polygon_count": 1, "vertex_count": 4, "polygons": [
    {"hull_um": [[0, 0], [0, 1], [2, 1], [2, 0]], "holes_um": []}]}"#;

/// 1/1: a 3 um square frame with a 1 um square hole.
const FRAME: &str = r#"{"layer": 1, "datatype": 1, "merged_area_um2": 8.0,
    "polygon_count": 1, "vertex_count": 8, "polygons": [
    {"hull_um": [[0, 0], [0, 3], [3, 3], [3, 0]],
     "holes_um": [[[1, 1], [2, 1], [2, 2], [1, 2]]]}]}"#;

fn full() -> String {
    export(&format!("{RECTANGLE}, {FRAME}"))
}

fn import(stack: &str, region: &str, export: &str) -> Result<(Built, String)> {
    let stack = StackFile::parse(stack)?;
    let region = Region::parse(region)?;
    let export = parse_export(export)?;
    let built = build(&stack, region, &export)?;
    let provenance = Provenance {
        layout: Path::new("f.gds"),
        layout_sha256: "0".repeat(64),
        stack: Path::new("stack.toml"),
        base: Path::new("base.toml"),
        region,
        tool: "klt 0.10.15",
        top_cell: &export.top_cell,
        dbu_um: export.dbu_um,
    };
    let text = render(&provenance, BASE, &built)?;
    Ok((built, text))
}

fn resolved(stack: &str, region: &str, export: &str) -> (Built, Resolved) {
    let (built, text) = import(stack, region, export).unwrap();
    validate(&text, Path::new(".")).unwrap();
    let r = Input::from_toml_str(&text).unwrap().resolve().unwrap();
    (built, r)
}

fn error(stack: &str, region: &str, export: &str) -> String {
    format!("{:#}", import(stack, region, export).unwrap_err())
}

/// The material at depth `x_nm` under the layout point `(x_um, y_um)` of a
/// target imported from the window whose centre is `centre_um`.
fn material(r: &Resolved, centre_um: [f64; 2], x_nm: f64, at_um: [f64; 2]) -> Option<&str> {
    let pos = [
        x_nm * 1e-9,
        (at_um[0] - centre_um[0]) * 1e-6,
        (at_um[1] - centre_um[1]) * 1e-6,
    ];
    r.geometry()
        .locate(pos)
        .map(|region| r.layers[region].source.as_str())
}

/// Area in um2 where `material` is found at depth `x_nm`, from the centres
/// of an `n` x `n` lattice over the window `[lo, hi]^2` (um).
fn sampled_area(r: &Resolved, x_nm: f64, window: [f64; 2], n: usize, name: &str) -> f64 {
    let [lo, hi] = window;
    let h = (hi - lo) / n as f64;
    let centre = [0.5 * (lo + hi); 2];
    let mut hits = 0;
    for i in 0..n {
        for j in 0..n {
            let at = [lo + (i as f64 + 0.5) * h, lo + (j as f64 + 0.5) * h];
            hits += usize::from(material(r, centre, x_nm, at) == Some(name));
        }
    }
    hits as f64 * h * h
}

#[test]
fn materials_inside_and_outside_a_pattern_and_across_a_thickness_boundary() {
    let (_, r) = resolved(STACK, "0,0,3,3", &full());
    let at = |x_nm, p| material(&r, [1.5, 1.5], x_nm, p);
    let (bar, hole) = ([2.5, 0.5], [1.5, 1.5]);

    // The cap covers the window; outside the window there is nothing.
    assert_eq!(at(5.0, bar), Some("C"));
    assert_eq!(at(5.0, hole), Some("C"));
    assert_eq!(at(5.0, [3.1, 0.5]), None);
    assert_eq!(at(5.0, [0.5, -0.1]), None);

    // 1/1 as a mask: oxide on the frame, vacuum in its hole.
    assert_eq!(at(30.0, bar), Some("SiO2"));
    assert_eq!(at(30.0, [0.5, 2.5]), Some("SiO2"));
    assert_eq!(at(30.0, hole), None);

    // 1/0 as an etch with a fill: oxide where the layer is drawn, silicon
    // elsewhere.
    assert_eq!(at(60.0, [1.0, 0.5]), Some("SiO2"));
    assert_eq!(at(60.0, bar), Some("Si"));
    assert_eq!(at(60.0, hole), Some("Si"));

    // Across each film boundary, under one layout point.
    assert_eq!(at(9.9, bar), Some("C"));
    assert_eq!(at(10.1, bar), Some("SiO2"));
    assert_eq!(at(49.9, bar), Some("SiO2"));
    assert_eq!(at(50.1, bar), Some("Si"));
    assert_eq!(at(49.9, hole), None);
    assert_eq!(at(50.1, hole), Some("Si"));
    assert_eq!(at(69.9, [1.0, 0.5]), Some("SiO2"));
    assert_eq!(at(70.1, [1.0, 0.5]), Some("Si"));
    assert_eq!(at(569.9, hole), Some("Si"));
    assert_eq!(at(570.1, hole), None);
}

#[test]
fn the_built_target_has_the_area_of_each_layer() {
    let (built, r) = resolved(STACK, "0,0,3,3", &full());
    assert_eq!(
        built.layers,
        [
            LayerReport {
                key: [1, 0],
                polygons: 1,
                pieces: 1,
                area_um2: 2.0
            },
            LayerReport {
                key: [1, 1],
                polygons: 1,
                pieces: 4,
                area_um2: 8.0
            },
        ]
    );
    // The fixture's edges are multiples of 0.5 um and the lattice cells are
    // 0.05 um, so every cell is wholly inside or outside and the counts are
    // exact: only the rounding of the sum is allowed for.
    let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
    assert!(near(sampled_area(&r, 30.0, [0.0, 3.0], 60, "SiO2"), 8.0));
    assert!(near(sampled_area(&r, 60.0, [0.0, 3.0], 60, "SiO2"), 2.0));
    assert!(near(sampled_area(&r, 60.0, [0.0, 3.0], 60, "Si"), 7.0));
}

#[test]
fn an_etch_without_a_fill_leaves_vacuum_where_the_layer_is_drawn() {
    let stack = "[[stack]]\nlayer = [1, 1]\nrule = \"etch\"\nmaterial = \"Si\"\n\
                 thickness_nm = 30.0\n";
    let (built, r) = resolved(stack, "0,0,3,3", &export(FRAME));
    assert_eq!(built.solids.len(), 1);
    assert_eq!(material(&r, [1.5, 1.5], 15.0, [1.5, 1.5]), Some("Si"));
    assert_eq!(material(&r, [1.5, 1.5], 15.0, [0.5, 0.5]), None);
    assert!((sampled_area(&r, 15.0, [0.0, 3.0], 60, "Si") - 1.0).abs() < 1e-9);
}

#[test]
fn a_layer_without_geometry_in_the_region_is_all_fill_or_all_film() {
    let empty = export(
        r#"{"layer": 1, "datatype": 0, "merged_area_um2": 0.0, "polygon_count": 0,
            "vertex_count": 0, "polygons": []}"#,
    );
    let film = |rule: &str| {
        format!(
            "[[stack]]\nlayer = [1, 0]\nrule = \"{rule}\"\nmaterial = \"Si\"\n\
             fill = \"C\"\nthickness_nm = 30.0\n"
        )
    };
    let (_, r) = resolved(&film("mask"), "0,0,3,3", &empty);
    assert_eq!(material(&r, [1.5, 1.5], 15.0, [1.0, 1.0]), Some("C"));
    let (_, r) = resolved(&film("etch"), "0,0,3,3", &empty);
    assert_eq!(material(&r, [1.5, 1.5], 15.0, [1.0, 1.0]), Some("Si"));

    let bare = "[[stack]]\nlayer = [1, 0]\nrule = \"mask\"\nmaterial = \"Si\"\n\
                thickness_nm = 30.0\n";
    assert!(error(bare, "0,0,3,3", &empty).contains("leaves the region empty"));
}

#[test]
fn slanted_edges_become_half_spaces_on_the_right_side() {
    // A diamond with a square hole, in um: 32 - 4 = 28 um2.
    let diamond = export(
        r#"{"layer": 2, "datatype": 0, "merged_area_um2": 28.0, "polygon_count": 1,
            "vertex_count": 8, "polygons": [
            {"hull_um": [[0, 4], [4, 8], [8, 4], [4, 0]],
             "holes_um": [[[3, 3], [5, 3], [5, 5], [3, 5]]]}]}"#,
    );
    let stack = "[[stack]]\nmaterial = \"C\"\nthickness_nm = 10.0\n\
                 [[stack]]\nlayer = [2, 0]\nrule = \"mask\"\nmaterial = \"Si\"\n\
                 thickness_nm = 30.0\n";
    let (built, r) = resolved(stack, "0,0,8,8", &diamond);
    assert!((built.layers[0].area_um2 - 28.0).abs() < 1e-9);
    // Lattice points off the grid by different amounts in x and y, so that
    // none lies on an edge: x + y and y - x are never a multiple of 0.1.
    let mut inside = 0;
    for i in 0..80 {
        for j in 0..80 {
            let (x, y) = (0.025 + 0.1 * f64::from(i), 0.06 + 0.1 * f64::from(j));
            let in_hole = (3.0..5.0).contains(&x) && (3.0..5.0).contains(&y);
            let expected = (x - 4.0).abs() + (y - 4.0).abs() < 4.0 && !in_hole;
            let got = material(&r, [4.0, 4.0], 25.0, [x, y]) == Some("Si");
            assert_eq!(got, expected, "at ({x}, {y}) um");
            inside += usize::from(got);
        }
    }
    assert!(inside > 2000, "{inside}");
}

/// The half of the window `[left, bottom, right, top]` (database units)
/// above a side from `p` to `q` on its left and right edges, as silicon in
/// oxide. Its vertical edge facing the side is set back by one unit from a
/// third of the side's height upwards, which cuts the side in two at a point
/// off the grid.
fn half_window([l, b, r, t]: [i64; 4], p: i64, q: i64) -> (Built, Resolved) {
    let um = |v: i64| v as f64 * 1e-3;
    let step = p.min(q) + (p - q).abs() / 3 + 1;
    let hull = if p < q {
        vec![[l, p], [r, q], [r, t], [l + 1, t], [l + 1, step], [l, step]]
    } else {
        vec![[l, p], [r, q], [r, step], [r - 1, step], [r - 1, t], [l, t]]
    };
    let area = (r - l) * (2 * t - p - q) / 2 - (t - step);
    let hull: Vec<_> = hull.iter().map(|v| v.map(um)).collect();
    let data = export(&format!(
        r#"{{"layer": 1, "datatype": 0, "merged_area_um2": {}, "polygon_count": 1,
            "polygons": [{{"hull_um": {hull:?}, "holes_um": []}}]}}"#,
        area as f64 * 1e-6
    ));
    let stack = "[[stack]]\nlayer = [1, 0]\nrule = \"mask\"\nmaterial = \"Si\"\n\
                 fill = \"SiO2\"\nthickness_nm = 100.0\n";
    let region = [l, b, r, t].map(|v| um(v).to_string()).join(",");
    resolved(stack, &region, &data)
}

#[test]
fn a_side_through_the_window_centre_stays_there_when_the_window_is_resized() {
    /// The material of a flight straight down from the window's centre,
    /// which must stay in it through the whole film.
    fn beam(r: &Resolved) -> &str {
        let region = r.geometry().locate([0.0; 3]).unwrap();
        for limit in [1e-9, 99e-9] {
            let flight = r
                .geometry()
                .flight(region, [0.0; 3], [1.0, 0.0, 0.0], limit);
            assert_eq!(flight, Flight::Clear { region }, "{limit}");
        }
        &r.layers[region].source
    }
    let half_spaces = |b: &Built| -> Vec<([f64; 3], f64)> {
        fn walk(s: &SolidShape, out: &mut Vec<([f64; 3], f64)>) {
            match s {
                SolidShape::HalfSpace { normal, offset_nm } => out.push((*normal, *offset_nm)),
                SolidShape::Intersection { of } | SolidShape::Union { of } => {
                    of.iter().for_each(|s| walk(s, out));
                }
                _ => {}
            }
        }
        let mut out = Vec::new();
        for (_, s) in &b.solids {
            if let SolidSpec::Intersection { of, .. } | SolidSpec::Union { of, .. } = s {
                of.iter().for_each(|s| walk(s, &mut out));
            }
        }
        out
    };
    // Rises of 2 in 3 and 7 in 5, up and down, in windows of several sizes
    // around the layout's origin and around a distant point, and with the
    // centre between two grid points (odd `k`).
    for (run, rise) in [(3, 2), (3, -2), (5, 7), (5, -7)] {
        for centre in [[0, 0], [123_457, -98_765]] {
            let mut normals: Option<Vec<[f64; 3]>> = None;
            for k in [7, 40, 61, 120, 124, 128] {
                // The window is twice as high as the side, so the side also
                // ends on its left and right edges.
                let (w, h) = (run * k, 2 * i64::abs(rise) * k);
                let [l, b] = [centre[0] - w / 2, centre[1] - h / 2];
                let window = [l, b, l + w, b + h];
                let p = b + (h - rise * k) / 2;
                let at = format!("rise {rise} in {run}, centre {centre:?}, k = {k}");
                if (h - rise * k) % 2 != 0 {
                    continue;
                }
                let (built, r) = half_window(window, p, p + rise * k);
                let found = half_spaces(&built);
                assert_eq!(found.len(), 2, "{at}");
                assert!(found.iter().all(|(_, o)| *o == 0.0), "{at}: {found:?}");
                // The same side in every window, to the last bit.
                let found: Vec<_> = found.into_iter().map(|(n, _)| n).collect();
                assert_eq!(normals.get_or_insert_with(|| found.clone()), &found, "{at}");
                // Rule 2 of the CSG module: (1, 1, 1) points from the side
                // into silicon unless the side rises by more than 1 in 1.
                let silicon = if rise > run { "SiO2" } else { "Si" };
                assert_eq!(beam(&r), silicon, "{at}");

                // One grid unit up or down is off the centre.
                for (shift, name) in [(1, "SiO2"), (-1, "Si")] {
                    let (built, r) = half_window(window, p + shift, p + shift + rise * k);
                    assert!(
                        half_spaces(&built).iter().all(|(_, o)| o.abs() > 0.1),
                        "{at}"
                    );
                    assert_eq!(beam(&r), name, "{at}, shifted by {shift}");
                }
            }
        }
    }
}

#[test]
fn half_grid_squares_are_kept_in_the_pieces_and_dropped_per_ring_only_for_klt() {
    // Two disjoint 1001 by 1001 grid triangles. Losing half a square
    // twice is a full square in the tool's total.
    let triangles = r#"{"layer": 1, "datatype": 0, "merged_area_um2": 1.002,
        "polygon_count": 2, "polygons": [
        {"hull_um": [[0,0],[0,1.001],[1.001,0]], "holes_um": []},
        {"hull_um": [[2,0],[2,1.001],[3.001,0]], "holes_um": []}]}"#;
    // Subtracting a triangle as a hole shifts the tool's total in the
    // opposite direction. The exact area here is 9 - 0.5010005 um2.
    let frame = r#"{"layer": 1, "datatype": 1, "merged_area_um2": 8.499,
        "polygon_count": 1, "polygons": [
        {"hull_um": [[0,0],[0,3],[3,3],[3,0]],
         "holes_um": [[[1,1],[2.001,1],[1,2.001]]]}]}"#;
    let data = export(&format!("{triangles}, {frame}"));
    let (built, _) = resolved(STACK, "0,0,4,3", &data);
    assert!((built.layers[0].area_um2 - 1.002001).abs() < 1e-12);
    assert!((built.layers[1].area_um2 - 8.4989995).abs() < 1e-12);

    // Even the exact total is wrong for the pin's quantized field. A
    // blanket tolerance per polygon would accept this extra grid square.
    let wrong = data.replace("1.002,", "1.002001,");
    let e = error(STACK, "0,0,4,3", &wrong);
    assert!(
        e.contains("layer 1/0") && e.contains("merged_area_um2"),
        "{e}"
    );
}

fn area(pieces: &[Piece]) -> f64 {
    pieces.iter().map(Piece::area).sum()
}

#[test]
fn decomposition_keeps_the_area_of_holes_corners_and_slants() {
    // A frame: one piece below the hole, two beside it, one above.
    let frame = decompose(&[
        vec![[0, 0], [0, 3], [3, 3], [3, 0]],
        vec![[1, 1], [2, 1], [2, 2], [1, 2]],
    ])
    .unwrap();
    assert_eq!(frame.len(), 4);
    assert_eq!(area(&frame), 8.0);
    assert!(frame.iter().all(Piece::is_rectangle));

    // Two squares that touch at (1, 1): the hull passes through it twice.
    let touching = decompose(&[vec![
        [0, 0],
        [0, 1],
        [1, 1],
        [1, 2],
        [2, 2],
        [2, 1],
        [1, 1],
        [1, 0],
    ]])
    .unwrap();
    assert_eq!(touching.len(), 2);
    assert_eq!(area(&touching), 2.0);

    // A triangle and an L: slanted sides, and a reflex corner.
    let triangle = decompose(&[vec![[0, 0], [2, 4], [6, 0]]]).unwrap();
    assert_eq!(area(&triangle), 12.0);
    assert!(!triangle[0].is_rectangle());
    let l = decompose(&[vec![[0, 0], [0, 4], [1, 4], [1, 1], [5, 1], [5, 0]]]).unwrap();
    assert_eq!(l.len(), 2);
    assert_eq!(area(&l), 8.0);
}

#[test]
fn a_rectangle_is_one_piece_whatever_other_vertices_cut_the_strips() {
    let pieces = decompose(&[
        vec![[0, 0], [0, 3], [1, 3], [1, 0]],
        vec![[5, 1], [5, 2], [6, 2], [6, 1]],
    ])
    .unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(area(&pieces), 4.0);
    assert!(pieces.contains(&Piece {
        y: [0, 3],
        left: [0.0; 2],
        right: [1.0; 2],
        sides: [[[0, 0]; 2], [[1, 0]; 2]],
    }));
}

/// `n` tapered fingers of different heights on a common base, in grid units:
/// every finger top is a line of its own.
fn comb(n: i64) -> Vec<[i64; 2]> {
    let mut hull = vec![[0, 0], [0, 100]];
    for i in 0..n {
        let (x, h) = (100 * i, 1000 + 2 * i);
        hull.extend([[x, 100], [x + 10, h], [x + 50, h], [x + 60, 100]]);
    }
    hull.extend([[100 * n, 100], [100 * n, 0]]);
    hull.dedup();
    hull
}

#[test]
fn a_slanted_piece_is_extended_through_the_lines_of_other_vertices() {
    // One piece per finger and one for the base, although the lines through
    // the other finger tops cut each finger into up to 40 strips.
    let hull = comb(40);
    let pieces = decompose(std::slice::from_ref(&hull)).unwrap();
    assert_eq!(pieces.len(), 41);
    let exact = twice_area(&hull) as f64 / 2.0;
    assert!((area(&pieces) - exact).abs() < 1e-6, "{}", area(&pieces));
    assert!(pieces.contains(&Piece {
        y: [100, 1078],
        left: [3900.0, 3910.0],
        right: [3960.0, 3950.0],
        sides: [[[3900, 100], [3910, 1078]], [[3960, 100], [3950, 1078]]],
    }));

    // A side that bends is not one side: a hexagon is two pieces.
    let hexagon = decompose(&[vec![[1, 0], [0, 2], [1, 4], [3, 4], [4, 2], [3, 0]]]).unwrap();
    assert_eq!(hexagon.len(), 2);
    assert_eq!(area(&hexagon), 12.0);
}

#[test]
fn a_target_with_too_many_pieces_is_refused_naming_the_layer() {
    // Four pieces per film of the frame, one film past the limit.
    let film = "[[stack]]\nlayer = [1, 1]\nrule = \"mask\"\nmaterial = \"Si\"\n\
                thickness_nm = 1.0\n";
    let films = MAX_PIECES / 4 + 1;
    let stack = StackFile::parse(&film.repeat(films)).unwrap();
    let region = Region::parse("0,0,3,3").unwrap();
    let export = parse_export(&export(FRAME)).unwrap();
    let e = build(&stack, region, &export).unwrap_err().to_string();
    assert!(
        e.contains("layer 1/1") && e.contains(&format!("{films} film(s)")),
        "{e}"
    );
    assert!(e.contains("smaller --region"), "{e}");
}

#[test]
fn an_invalid_stack_names_the_offending_key() {
    let with = |from: &str, to: &str| {
        let text = STACK.replacen(from, to, 1);
        assert_ne!(text, STACK, "{from}");
        format!("{:#}", StackFile::parse(&text).unwrap_err())
    };
    for bad in ["-40.0", "0.0", "nan", "inf"] {
        let e = with("thickness_nm = 40.0", &format!("thickness_nm = {bad}"));
        assert!(e.contains("stack[1].thickness_nm"), "{bad}: {e}");
    }
    assert!(with("rule = \"mask\"\n", "").contains("stack[1].rule is required"));
    assert!(with("layer = [1, 1]\n", "").contains("stack[1].rule needs a `layer`"));
    assert!(
        with("thickness_nm = 10.0", "thickness_nm = 10.0\nfill = \"Si\"")
            .contains("stack[0].fill needs a `layer`")
    );
    assert!(with("rule = \"mask\"", "rule = \"lift-off\"").contains("lift-off"));
    assert!(with("thickness_nm = 40.0", "thickness_um = 0.04").contains("thickness_um"));
    let e = format!("{:#}", StackFile::parse("ignore = [[1, 0]]\n").unwrap_err());
    assert!(e.contains("no [[stack]] entry"), "{e}");
    let blanket = "[[stack]]\nmaterial = \"Si\"\nthickness_nm = 5.0\n";
    let e = format!("{:#}", StackFile::parse(blanket).unwrap_err());
    assert!(e.contains("no entry names a layout `layer`"), "{e}");
    let e = format!(
        "{:#}",
        StackFile::parse(&format!("ignore = [[7, 0], [1, 0]]\n{STACK}")).unwrap_err()
    );
    assert!(
        e.contains("ignore[1] = [1, 0]") && e.contains("stack[2].layer"),
        "{e}"
    );
}

#[test]
fn an_unsupported_or_incomplete_export_is_refused() {
    let e = error(
        STACK,
        "0,0,3,3",
        &full().replace("\"schema_version\": 1", "\"schema_version\": 2"),
    );
    assert!(
        e.contains("unsupported `klt polygons` schema_version 2"),
        "{e}"
    );
    let e = error(
        STACK,
        "0,0,3,3",
        &full().replace("\"schema_version\": 1,", ""),
    );
    assert!(e.contains("no integer schema_version"), "{e}");
    let e = error(STACK, "0,0,3,3", "klt: not json");
    assert!(e.contains("did not print a JSON document"), "{e}");
    let e = error(
        STACK,
        "0,0,3,3",
        r#"{"schema_version": 1, "error": {"command": "polygons", "message": "no top cell"}}"#,
    );
    assert!(e.contains("klt polygons: no top cell"), "{e}");

    let e = error(
        STACK,
        "0,0,3,3",
        &full().replace("\"truncated\": false", "\"truncated\": true"),
    );
    assert!(e.contains("incomplete (truncated: true)"), "{e}");
    // The frame left out by a vertex cap, as the tool reports it.
    let capped = full().replace(
        &FRAME[FRAME.find("\"polygons\"").unwrap()..],
        "\"polygons\": []}",
    );
    let e = error(STACK, "0,0,3,3", &capped);
    assert!(
        e.contains("layer 1/1: the export lists 0 of its 1 polygons"),
        "{e}"
    );
    let e = error(STACK, "0,0,3,3", &export(RECTANGLE));
    assert!(e.contains("stack[1].layer: layer 1/1 is missing"), "{e}");
}

#[test]
fn geometry_that_disagrees_with_the_export_is_refused() {
    // The ring areas still agree with the reported 8 um2, but this "hole"
    // is outside the hull and the scan lines would add it as material.
    let outside = full().replace(
        "[1, 1], [2, 1], [2, 2], [1, 2]",
        "[3, 1], [4, 1], [4, 2], [3, 2]",
    );
    let e = error(STACK, "0,0,4,3", &outside);
    assert!(e.contains("layer 1/1: the pieces cover"), "{e}");

    // A polygon dropped from the list, with the counts adjusted to match.
    let lost = full().replace("\"merged_area_um2\": 8.0", "\"merged_area_um2\": 9.0");
    let e = error(STACK, "0,0,3,3", &lost);
    assert!(
        e.contains("layer 1/1") && e.contains("lost or duplicated"),
        "{e}"
    );
    let e = error(
        STACK,
        "0,0,3,3",
        &full().replace("[2, 1], [2, 0]", "[2, 1], [2.0004, 0]"),
    );
    assert!(
        e.contains("layer 1/0") && e.contains("not on the layout's"),
        "{e}"
    );
    let e = error(STACK, "0,0,2.5,3", &full());
    assert!(
        e.contains("layer 1/1") && e.contains("outside the region"),
        "{e}"
    );
}

#[test]
fn the_region_must_be_a_window_on_the_grid() {
    let e = error(STACK, "0,0,3.0005,3", &full());
    assert!(e.contains("--region") && e.contains("3.0005"), "{e}");
    for bad in ["0,0,3", "0,0,3,x", "0,0,inf,3", "3,0,0,3", "0,0,3,0", ""] {
        let e = format!("{:#}", Region::parse(bad).unwrap_err());
        assert!(e.contains("--region"), "{bad:?}: {e}");
    }
    assert_eq!(
        Region::parse("-1.5, 0,2,3.25").unwrap().arg(),
        "-1.5,0,2,3.25"
    );
}

#[test]
fn a_layer_with_geometry_in_the_region_needs_a_film_or_an_ignore_entry() {
    let stray = r#"{"layer": 7, "datatype": 2, "merged_area_um2": 1.0, "polygon_count": 3,
                    "vertex_count": 12, "polygons": []}"#;
    let empty = r#"{"layer": 9, "datatype": 0, "merged_area_um2": 0.0, "polygon_count": 0,
                    "vertex_count": 0, "polygons": []}"#;
    let survey = parse_export(&export(&format!("{RECTANGLE}, {FRAME}, {stray}, {empty}"))).unwrap();
    let stack = StackFile::parse(STACK).unwrap();
    let e = format!("{:#}", check_survey(&stack, &survey).unwrap_err());
    assert!(e.contains("layer 7/2 has geometry in the region"), "{e}");
    assert!(!e.contains("9/0") && !e.contains("1/0"), "{e}");
    let ignoring = StackFile::parse(&format!("ignore = [[7, 2]]\n{STACK}")).unwrap();
    check_survey(&ignoring, &survey).unwrap();
}

#[test]
fn the_tool_version_is_checked() {
    let pin = KLT_PIN.trim();
    check_version(&format!("klt {pin}")).unwrap();
    for bad in [
        "0.7.0",
        "0.10",
        "1.0.0",
        &format!("{pin}.dev3+g1b91a1d"),
        &format!("{pin}rc1"),
    ] {
        let e = check_version(&format!("klt {bad}"))
            .unwrap_err()
            .to_string();
        assert!(e.contains(&format!("requires klayout-tools=={pin}")), "{e}");
    }
    assert!(check_version("usage: klt").is_err());
}

#[test]
fn the_output_is_the_base_followed_by_the_generated_solids() {
    let (built, text) = import(STACK, "0,0,3,3", &full()).unwrap();
    assert!(text.starts_with("# Generated by `lindhard import-layout`"));
    assert!(text.contains(BASE));
    assert!(text.contains("#   layer 1/1: 1 merged polygon(s), 8 um2, as 4 convex piece(s)"));
    assert!(text.contains("y -1500 to 1500 nm, z -1500 to 1500 nm"));
    let input = Input::from_toml_str(&text).unwrap();
    let solids: Vec<&SolidSpec> = built.solids.iter().map(|(_, s)| s).collect();
    assert_eq!(input.target.solids.iter().collect::<Vec<_>>(), solids);
    // cap; mask; fill of the etch, then the film; substrate.
    assert_eq!(solids.len(), 5);

    // A name from the layout or the tool cannot break out of its comment.
    let export = parse_export(&full().replace("\"TOP\"", "\"T\\n[run]\\nions = 7\"")).unwrap();
    assert_eq!(export.top_cell, "T\n[run]\nions = 7");
    let provenance = Provenance {
        layout: Path::new("f.gds"),
        layout_sha256: String::new(),
        stack: Path::new("stack.toml"),
        base: Path::new("base.toml"),
        region: Region::parse("0,0,3,3").unwrap(),
        tool: "klt 0.10.15\n[run]\nseed = 9",
        top_cell: &export.top_cell,
        dbu_um: export.dbu_um,
    };
    let hostile = render(&provenance, BASE, &built).unwrap();
    assert!(hostile.contains("top cell T [run] ions = 7,"), "{hostile}");
    assert!(hostile.contains("klt 0.10.15 [run] seed = 9,"), "{hostile}");
    assert_eq!(Input::from_toml_str(&hostile).unwrap().run, input.run);

    let e = format!(
        "{:#}",
        check_base("[target]\nsubstrate = \"Si\"\n").unwrap_err()
    );
    assert!(e.contains("has a [target] table"), "{e}");
    check_base(BASE).unwrap();
}
