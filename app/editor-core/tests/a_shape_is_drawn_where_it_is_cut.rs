//! **A shape stated by its dimensions, drawn where its cells are.**
//!
//! The viewport shows a `shapes` entry as a surface, which the solver never sees — it takes cells
//! from the shape's exact test. So what is held here is what a picture can get wrong: where the
//! surface is, that it is closed and faces out, that a hole is not drawn as a rod of metal, and
//! that a scene which cannot build does not guess which of its cells a hole emptied.

use editor_core::{check, surface, PlacedMesh};
use pantometry_world::Parts;

/// No files: these scenes name none.
struct Nothing;

impl Parts for Nothing {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        Err(format!("{name}: no such part"))
    }
}

/// A 24 mm block at 1 mm, a copper ball, a turned copper bar and a hole, and `extra` spliced into
/// the block's object.
fn scene(extra: &str) -> String {
    format!(
        r#"{{
  "title": "shapes", "duration_s": 0.001, "frames": 2,
  "domains": [
    {{ "kind": "block", "name": "b", "cells": [24, 24, 24], "cell_mm": 1.0, "initial_c": 20.0,{extra}
       "shapes": [
         {{ "shape": "sphere", "radius_mm": 5.0, "at_mm": [7.0, 8.0, 9.0], "material": "copper" }},
         {{ "shape": "cuboid", "size_mm": [2.0, 3.0, 10.0], "at_mm": [16.0, 16.0, 12.0],
            "turns": [{{ "axis": [1.0, 1.0, 0.0], "degrees": 30.0 }}], "material": "copper" }},
         {{ "shape": "cylinder", "radius_mm": 2.0, "length_mm": 40.0, "at_mm": [12.0, 12.0, 12.0],
            "material": "void" }}
       ] }}
  ]
}}"#
    )
}

/// The volume a closed, outward-wound surface encloses, by the divergence theorem: the sum of
/// `a · (b × c) / 6`. Negative for one wound inward, and not the volume for one that is open.
fn enclosed(triangles: &[[[f64; 3]; 3]]) -> f64 {
    triangles
        .iter()
        .map(|[a, b, c]| {
            let x = [
                b[1] * c[2] - b[2] * c[1],
                b[2] * c[0] - b[0] * c[2],
                b[0] * c[1] - b[1] * c[0],
            ];
            (a[0] * x[0] + a[1] * x[1] + a[2] * x[2]) / 6.0
        })
        .sum()
}

/// **Every edge is met by its reverse**, compared by bits: a surface with a seam a hairline open
/// draws, and encloses a volume within rounding of the right one, so neither of those sees it.
fn assert_closed(what: &str, triangles: &[[[f64; 3]; 3]]) {
    let key = |p: [f64; 3]| p.map(f64::to_bits);
    let mut edges = std::collections::BTreeMap::<_, i64>::new();
    for t in triangles {
        let [a, b, c] = t.map(key);
        // A triangle with two corners on one point — the ring at a pole — has no area and no
        // edge worth matching.
        if a == b || b == c || c == a {
            continue;
        }
        for (p, q) in [(a, b), (b, c), (c, a)] {
            *edges.entry((p, q)).or_default() += 1;
            *edges.entry((q, p)).or_default() -= 1;
        }
    }
    let open = edges.values().filter(|n| **n != 0).count();
    assert_eq!(open, 0, "{what}: {open} directed edges have no reverse");
}

#[test]
fn a_filled_shape_is_drawn_where_its_cells_are_and_a_hole_is_not_drawn() {
    let c = check(&scene(""), &Nothing);
    assert!(c.error.is_none(), "the scene did not build: {:?}", c.error);
    let sites: Vec<&str> = c.meshes.iter().map(|m| m.site.as_str()).collect();
    assert_eq!(
        sites,
        ["b/shapes[0]", "b/shapes[1]"],
        "the ball and the bar are drawn, and the hole is not"
    );
    let ball: &PlacedMesh = &c.meshes[0];
    assert_eq!(ball.stl, "sphere");
    assert_eq!(c.meshes[1].stl, "cuboid");

    // Every vertex on the sphere, about the centre the file states — in the grid's frame, which
    // with no parts is the block's corner at the origin.
    let (centre, r) = ([7e-3, 8e-3, 9e-3], 5e-3);
    for t in &ball.triangles {
        for p in t {
            let (x, y, z) = (p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]);
            let d = (x * x + y * y + z * z).sqrt();
            assert!(
                (d - r).abs() < 1e-15,
                "a vertex {d} m from the centre, not {r}"
            );
        }
    }
    assert_closed("the ball", &ball.triangles);
    // Inscribed in the sphere, so less than its volume, and by no more than a polygon of 48 sides
    // loses in each of the two directions it is cut: `cos²(π/48)` of the radius at worst, cubed.
    let exact = 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
    let v = enclosed(&ball.triangles);
    let cos = (std::f64::consts::PI / 48.0).cos();
    let floor = exact * (cos * cos) * (cos * cos) * (cos * cos);
    assert!(
        v < exact && v > floor,
        "the ball's surface encloses {v:e} m³, against {exact:e} and no less than {floor:e}"
    );

    // A cuboid is exact: its surface encloses its volume, turned or not.
    let bar = &c.meshes[1].triangles;
    assert_closed("the bar", bar);
    let v = enclosed(bar);
    assert!(
        (v - 60e-9).abs() < 1e-21,
        "the turned bar encloses {v:e} m³, not 6e-8"
    );
}

/// **Each of the three is closed and faces out**, on its own — `surface` is public, and the
/// exporters reach it.
#[test]
fn every_shape_is_a_closed_outward_surface() {
    use pantometry::prelude::{Length, LengthVec};
    use pantometry::shape::Primitive;
    let mm = |v: f64| Length::mm(v);
    let shapes = [
        Primitive::cylinder(mm(3.0), mm(10.0)).expect("a cylinder"),
        Primitive::sphere(mm(3.0)).expect("a sphere"),
        Primitive::cuboid(LengthVec::from_si([3e-3, 4e-3, 5e-3].into())).expect("a cuboid"),
    ];
    let exact = [
        std::f64::consts::PI * 9e-6 * 10e-3,
        4.0 / 3.0 * std::f64::consts::PI * 27e-9,
        60e-9,
    ];
    for (shape, exact) in shapes.iter().zip(exact) {
        let t = surface(shape);
        assert_closed(&format!("{:?}", shape.form()), &t);
        let v = enclosed(&t);
        // A cylinder's polygon loses `1 − sin(2π/48)·48/(2π)` of its section: 0.29%.
        assert!(
            v > 0.0 && v <= exact * (1.0 + 1e-12) && v > 0.99 * exact,
            "{:?}: encloses {v:e} m³ against {exact:e}",
            shape.form()
        );
    }
}

/// A binary STL of a cube, `at .. at + side` millimetres on every axis, wound outward.
fn cube_stl(at: f32, side: f32) -> Vec<u8> {
    let v = |i: usize| [0, 1, 2].map(|a| at + if i & (1 << a) == 0 { 0.0 } else { side });
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut out = vec![0u8; 80];
    out.extend(12u32.to_le_bytes());
    for q in quads {
        for t in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
            out.extend([0u8; 12]); // the normal, which the reader recomputes
            for c in t {
                for x in v(c) {
                    out.extend(x.to_le_bytes());
                }
            }
            out.extend(0u16.to_le_bytes());
        }
    }
    out
}

/// A 40 mm cube whose lowest corner is 10 mm off the origin on every axis.
struct Cube;

impl Parts for Cube {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        match name {
            "cube.stl" => Ok(cube_stl(10.0, 40.0)),
            _ => Err(format!("{name}: no such part")),
        }
    }
}

/// **Beside a part, a shape is drawn in the grid's frame**, as the part is: its `at_mm` is in the
/// part's coordinates and the grid's corner is the part's lowest, 10 mm off, so a ball stated at
/// 30 mm is drawn about 20 mm — where its cells are. Drawn at 30 it would float 10 mm from them on
/// every axis.
#[test]
fn beside_a_part_a_shape_is_drawn_in_the_grids_frame() {
    let text = r#"{
  "title": "a ball in a cube", "duration_s": 0.001, "frames": 2,
  "domains": [
    { "kind": "block", "name": "b", "cells": [20, 20, 20], "cell_mm": 2.0, "initial_c": 20.0,
      "parts": [{ "stl": "cube.stl", "material": "aluminium" }], "grid_origin": "parts",
      "shapes": [{ "shape": "sphere", "radius_mm": 8.0, "at_mm": [30.0, 30.0, 30.0],
                   "material": "copper" }] }
  ]
}"#;
    let c = check(text, &Cube);
    assert!(c.error.is_none(), "the scene did not build: {:?}", c.error);
    let ball = c
        .meshes
        .iter()
        .find(|m| m.site == "b/shapes[0]")
        .expect("the ball is drawn");
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for t in &ball.triangles {
        for p in t {
            for a in 0..3 {
                low[a] = low[a].min(p[a]);
                high[a] = high[a].max(p[a]);
            }
        }
    }
    for a in 0..3 {
        let middle = 0.5 * (low[a] + high[a]);
        assert!(
            (middle - 20e-3).abs() < 1e-12,
            "axis {a}: the ball is drawn about {middle} m, not 0.020"
        );
    }
}

/// **A scene that cannot build does not guess what a hole emptied.**
///
/// The face lists of the editor's pick share a face's area among its *solid* cells, and with a
/// `void` shape in the file those are known only from a build. A face cooled twice is refused, so
/// this scene does not build; with the hole in it the void map is unknown, and without one it is
/// all solid, which holds whether or not the scene builds.
#[test]
fn a_hole_in_a_scene_that_does_not_build_leaves_its_cells_unknown() {
    let twice = r#"
       "cooling": [
         { "face": "z-max", "ambient_c": 20.0, "convection_w_per_m2_k": 10.0, "area_cm2": 5.76 },
         { "face": "z-max", "ambient_c": 20.0, "convection_w_per_m2_k": 10.0, "area_cm2": 5.76 }
       ],"#;
    let c = check(&scene(twice), &Nothing);
    assert!(c.error.is_some(), "a face cooled twice builds");
    let target = c.targets.iter().find(|t| t.name == "b").expect("the block");
    assert!(target.void.is_none(), "a hole's cells were guessed");

    let without = scene(twice).replace(r#""material": "void""#, r#""material": "copper""#);
    let c = check(&without, &Nothing);
    assert!(c.error.is_some(), "a face cooled twice builds");
    let target = c.targets.iter().find(|t| t.name == "b").expect("the block");
    assert_eq!(
        target
            .void
            .as_deref()
            .map(|v| v.iter().filter(|x| **x).count()),
        Some(0),
        "a block nothing can empty is solid throughout"
    );
}

/// **A placed part is drawn where it was placed.** The cube, `10..50` mm on every axis in its file,
/// turned a quarter about z — `(x, y) → (−y, x)`, so `−50..−10` along x and `10..50` along y —
/// then moved by `(50, −10, −10)` mm, which lands it on `0..40` on every axis, inside a 40 mm block
/// from the origin. Its drawn surface spans exactly that, where its cells are; drawn from the file
/// it would span `10..50`, and unturned and moved, `60..100` along x.
#[test]
fn a_placed_part_is_drawn_where_it_was_placed() {
    let text = r#"{
  "title": "a placed cube", "duration_s": 0.001, "frames": 2,
  "domains": [
    { "kind": "block", "name": "b", "cells": [20, 20, 20], "cell_mm": 2.0, "initial_c": 20.0,
      "parts": [{ "stl": "cube.stl", "material": "aluminium",
                  "turns": [{ "axis": [0.0, 0.0, 1.0], "degrees": 90.0 }],
                  "at_mm": [50.0, -10.0, -10.0] }] }
  ]
}"#;
    let c = check(text, &Cube);
    assert!(c.error.is_none(), "the scene did not build: {:?}", c.error);
    let part = c
        .meshes
        .iter()
        .find(|m| m.site == "b/parts[0]")
        .expect("the part is drawn");
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for t in &part.triangles {
        for p in t {
            for a in 0..3 {
                low[a] = low[a].min(p[a]);
                high[a] = high[a].max(p[a]);
            }
        }
    }
    for a in 0..3 {
        assert!(
            low[a].abs() < 1e-12 && (high[a] - 0.040).abs() < 1e-12,
            "axis {a}: drawn from {} to {} m, not 0 to 0.040",
            low[a],
            high[a]
        );
    }
}
