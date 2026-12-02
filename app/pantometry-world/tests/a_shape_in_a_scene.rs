//! A box, a cylinder or a ball in a scene's `block`, stated by its dimensions — `shapes`.
//!
//! What the format adds over `pantometry::shape::Primitive` is where a shape is, what it is made
//! of, and the one rule the library deliberately does not have: a **hole** may run past the block.
//! These hold each of those against a count made here by integers, never against the builder's
//! own arithmetic.
//!
//! # Not under `wasm32`
//!
//! One test reads a part off a disk, and a `wasm32` target has none.

#![cfg(not(target_family = "wasm"))]

use pantometry::thermal::Solid3D;
use pantometry_world::{Beside, Scene, World};

/// Where the shipped scenes and their parts are.
fn scenes() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("scenes")
}

/// A one-block scene of `cells` at 1 mm, its `shapes` and anything else the block states.
fn scene(cells: [usize; 3], block: serde_json::Value) -> serde_json::Value {
    let mut d = serde_json::json!({
        "kind": "block", "name": "b", "cells": cells, "cell_mm": 1.0, "initial_c": 20.0
    });
    for (k, v) in block.as_object().expect("an object") {
        d[k] = v.clone();
    }
    serde_json::json!({
        "title": "a shape", "duration_s": 0.001, "frames": 2, "domains": [d]
    })
}

fn build(value: &serde_json::Value) -> Result<World, String> {
    let text = serde_json::to_string(value).expect("serialises");
    let scene: Scene = serde_json::from_str(&text).map_err(|e| format!("parse: {e}"))?;
    World::build_with(scene, &Beside(scenes()))
}

fn block(world: &World) -> &Solid3D {
    world
        .simulation()
        .domain_as::<Solid3D>("b")
        .expect("the block is there")
}

/// The cells of `b` for which `which` holds.
fn count(b: &Solid3D, which: impl Fn(&Solid3D, usize, usize, usize) -> bool) -> usize {
    let (nx, ny, nz) = b.counts();
    let mut n = 0;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                if which(b, i, j, k) {
                    n += 1;
                }
            }
        }
    }
    n
}

/// **A hole may run past the block, and cuts exactly the cells inside it.**
///
/// A cylinder of radius 2 mm along z, through a 9 mm block, stated 15 mm long and then 1000 mm
/// long: both cut 12 cells a slice in all nine slices — the 12 odd half-millimetre pairs with
/// `a² + b² < 16` — and nothing else. The same cylinder **filled** with copper is refused for the
/// same overshoot, by the library's own words, because a part with a piece cropped off is a
/// different part.
#[test]
fn a_hole_may_run_past_the_block_and_a_part_may_not() {
    for length in [15.0, 1000.0] {
        let world = build(&scene(
            [9, 9, 9],
            serde_json::json!({ "shapes": [
                { "shape": "cylinder", "radius_mm": 2.0, "length_mm": length,
                  "at_mm": [4.0, 4.0, 4.5], "material": "void" }
            ]}),
        ))
        .unwrap_or_else(|e| panic!("a {length} mm hole: {e}"));
        let b = block(&world);
        let sq = |v: i64| v * v;
        for k in 0..9 {
            for j in 0..9 {
                for i in 0..9 {
                    let inside = sq(2 * i as i64 + 1 - 8) + sq(2 * j as i64 + 1 - 8) < 16;
                    assert_eq!(
                        b.is_void(i, j, k),
                        inside,
                        "a {length} mm hole at ({i}, {j}, {k})"
                    );
                }
            }
        }
        assert_eq!(b.void_cells(), 9 * 12, "a {length} mm hole");
    }

    let refused = build(&scene(
        [9, 9, 9],
        serde_json::json!({ "shapes": [
            { "shape": "cylinder", "radius_mm": 2.0, "length_mm": 15.0,
              "at_mm": [4.0, 4.0, 4.5], "material": "copper" }
        ]}),
    ))
    .err()
    .expect("a copper rod longer than the block is refused");
    assert!(
        refused.starts_with("b/shapes[0]: ") && refused.contains("would be cut off"),
        "the refusal names the entry and the overshoot: {refused}"
    );
}

/// **A shape that takes no cell is refused**, as a region that selects none is: a ball smaller
/// than a cell between four centres, and a hole entirely outside the block.
#[test]
fn a_shape_that_takes_no_cell_is_refused() {
    for (what, shape) in [
        (
            "a ball between centres",
            serde_json::json!({ "shape": "sphere", "radius_mm": 0.3, "at_mm": [2.0, 2.0, 2.0],
                                "material": "copper" }),
        ),
        (
            "a hole beside the block",
            serde_json::json!({ "shape": "sphere", "radius_mm": 2.0, "at_mm": [20.0, 2.0, 2.0],
                                "material": "void" }),
        ),
    ] {
        let why = build(&scene([5, 5, 5], serde_json::json!({ "shapes": [shape] })))
            .err()
            .unwrap_or_else(|| panic!("{what} builds"));
        assert!(
            why.starts_with("b/shapes[0]: ") && why.contains("takes no cell"),
            "{what}: {why}"
        );
    }
}

/// **Every key that does not belong to the shape is refused by name**, and every one it needs.
#[test]
fn a_key_another_shape_owns_is_refused_by_name() {
    let cases = [
        (
            serde_json::json!({ "shape": "cylinder", "radius_mm": 1.0, "length_mm": 2.0,
                                "size_mm": [1.0, 1.0, 1.0] }),
            "a cylinder has no `size_mm`",
        ),
        (
            serde_json::json!({ "shape": "cuboid", "size_mm": [1.0, 1.0, 1.0], "radius_mm": 1.0 }),
            "a cuboid has no `radius_mm`",
        ),
        (
            serde_json::json!({ "shape": "cuboid", "size_mm": [1.0, 1.0, 1.0], "length_mm": 1.0 }),
            "a cuboid has no `length_mm`",
        ),
        (
            serde_json::json!({ "shape": "sphere", "radius_mm": 1.0, "length_mm": 1.0 }),
            "a sphere has no `length_mm`",
        ),
        (
            serde_json::json!({ "shape": "sphere", "radius_mm": 1.0, "size_mm": [1.0, 1.0, 1.0] }),
            "a sphere has no `size_mm`",
        ),
        (
            serde_json::json!({ "shape": "cuboid" }),
            "a cuboid needs `size_mm`",
        ),
        (
            serde_json::json!({ "shape": "cylinder", "length_mm": 2.0 }),
            "a cylinder needs `radius_mm`",
        ),
        (
            serde_json::json!({ "shape": "cylinder", "radius_mm": 1.0 }),
            "a cylinder needs `length_mm`",
        ),
        (
            serde_json::json!({ "shape": "sphere" }),
            "a sphere needs `radius_mm`",
        ),
        (
            serde_json::json!({ "shape": "sphere", "radius_mm": -1.0 }),
            "radius must be finite and positive",
        ),
        (
            serde_json::json!({ "shape": "sphere", "radius_mm": 1.0,
                                "turns": [{ "axis": [0.0, 0.0, 1.0], "degrees": 10.0 },
                                          { "axis": [0.0, 0.0, 0.0], "degrees": 10.0 }] }),
            "b/shapes[0]/turns[1]: a turn's axis",
        ),
    ];
    for (mut shape, expected) in cases {
        shape["at_mm"] = serde_json::json!([2.5, 2.5, 2.5]);
        shape["material"] = serde_json::json!("copper");
        let why = build(&scene(
            [5, 5, 5],
            serde_json::json!({ "shapes": [shape.clone()] }),
        ))
        .err()
        .unwrap_or_else(|| panic!("{shape} builds"));
        assert!(
            why.starts_with("b/shapes[0]") && why.contains(expected),
            "{shape}: expected {expected:?}, got {why}"
        );
    }

    // A void shape has no temperature to start at. (A filled one at NaN or infinity is refused too,
    // but JSON cannot write either, so no scene reaches that line.)
    let why = build(&scene(
        [5, 5, 5],
        serde_json::json!({ "shapes": [
            { "shape": "sphere", "radius_mm": 2.0, "at_mm": [2.5, 2.5, 2.5],
              "material": "void", "initial_c": 50.0 }
        ]}),
    ))
    .err()
    .expect("a void that starts hot builds");
    assert!(
        why.starts_with("b/shapes[0]: ") && why.contains("cannot start at a temperature"),
        "{why}"
    );
}

/// **In order: parts, then shapes, then regions, the later winning where they overlap.**
///
/// A copper ball with a hole cut through it by the next entry, and a region after both that fills
/// one cell of the hole back with aluminium. Each cell is counted here from its own closed form.
#[test]
fn shapes_apply_in_order_between_parts_and_regions() {
    let world = build(&scene(
        [9, 9, 9],
        serde_json::json!({
            "shapes": [
                { "shape": "sphere", "radius_mm": 4.0, "at_mm": [4.0, 4.0, 4.0],
                  "material": "copper", "initial_c": 60.0 },
                { "shape": "cuboid", "size_mm": [1.0, 1.0, 9.0], "at_mm": [4.5, 4.5, 4.5],
                  "material": "void" }
            ],
            "regions": [
                { "material": "aluminium", "from": [4, 4, 4], "to": [5, 5, 5] }
            ]
        }),
    ))
    .expect("builds");
    let b = block(&world);
    let copper = pantometry::core::Substance::copper();
    let sq = |v: i64| v * v;
    let mut balls = 0;
    for k in 0..9 {
        for j in 0..9 {
            for i in 0..9 {
                let h = |n: usize| 2 * n as i64 + 1 - 8;
                let in_ball = sq(h(i)) + sq(h(j)) + sq(h(k)) < 64;
                let in_slot = i == 4 && j == 4;
                let refilled = in_slot && k == 4;
                assert_eq!(
                    b.is_void(i, j, k),
                    in_slot && !refilled,
                    "({i}, {j}, {k}) void"
                );
                if in_ball && !in_slot {
                    balls += 1;
                    assert_eq!(b.substance_at(i, j, k), &copper, "({i}, {j}, {k})");
                    let t = b.temperature_at(i, j, k).to_si();
                    assert!((t - 333.15).abs() < 1e-9, "({i}, {j}, {k}) starts at {t}");
                } else if !b.is_void(i, j, k) {
                    assert_ne!(b.substance_at(i, j, k), &copper, "({i}, {j}, {k})");
                }
            }
        }
    }
    // The half-integer points with `a² + b² + c² < 64` in half-millimetres, less the eight of
    // them on the slot's column — counted on paper as 280 and 8, and here by the loop.
    assert_eq!(balls, 272);
    assert_eq!(count(b, |b, i, j, k| b.is_void(i, j, k)), 8);
}

/// **Turns apply in the order written, each about a world axis.**
///
/// A 1 x 1 x 5 mm bar along z, turned a quarter about x and then a quarter about z, lies along x:
/// the first turn lays it along y and the second swings y onto x. The other order lies along y —
/// the turn about z does nothing to a bar along z — so the two orders take different cells, and
/// each takes the five a hand count says: centres `2.5 … 6.5` along the bar, `4.5` across it.
#[test]
fn turns_apply_in_the_order_written() {
    let bar = |turns: serde_json::Value| {
        let world = build(&scene(
            [9, 9, 9],
            serde_json::json!({ "shapes": [
                { "shape": "cuboid", "size_mm": [1.0, 1.0, 5.0], "at_mm": [4.5, 4.5, 4.5],
                  "turns": turns, "material": "copper" }
            ]}),
        ))
        .expect("builds");
        let copper = pantometry::core::Substance::copper();
        let b = block(&world);
        let mut cells = Vec::new();
        for k in 0..9 {
            for j in 0..9 {
                for i in 0..9 {
                    if *b.substance_at(i, j, k) == copper {
                        cells.push((i, j, k));
                    }
                }
            }
        }
        cells
    };
    let x = serde_json::json!({ "axis": [1.0, 0.0, 0.0], "degrees": 90.0 });
    let z = serde_json::json!({ "axis": [0.0, 0.0, 1.0], "degrees": 90.0 });
    assert_eq!(
        bar(serde_json::json!([x, z])),
        (2..7).map(|i| (i, 4, 4)).collect::<Vec<_>>(),
        "x then z lies along x"
    );
    assert_eq!(
        bar(serde_json::json!([z, x])),
        (2..7).map(|j| (4, j, 4)).collect::<Vec<_>>(),
        "z then x lies along y"
    );
}

/// **With parts, `at_mm` is in the parts' own coordinates.**
///
/// A 6 mm cube 10 mm off the origin on every axis, `(10..16)³`, in memory.
///
/// **Not a shipped part**, because every one of them starts at `(0, 0, 0)`: a test against one
/// could not tell the parts' corner from the origin, and a builder that placed shapes against the
/// origin passed it. A sabotage that did exactly that is how this was found.
struct Cube;

impl pantometry_world::Parts for Cube {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        if name != "cube.stl" {
            return Err(format!("{name}: no such part"));
        }
        let v = |i: usize| [0, 1, 2].map(|a| if i & (1 << a) == 0 { 10.0f32 } else { 16.0 });
        let mut out = vec![0u8; 80];
        out.extend(12u32.to_le_bytes());
        for q in [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ] {
            for t in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
                out.extend([0u8; 12]);
                for c in t {
                    for x in v(c) {
                        out.extend(x.to_le_bytes());
                    }
                }
                out.extend(0u16.to_le_bytes());
            }
        }
        Ok(out)
    }
}

/// The cube's corner is 10 mm off on every axis and `grid_origin: "parts"` puts the grid's corner
/// there. A 1 mm copper cube stated at that corner plus `(3.5, 2.5, 1.5)` mm is exactly cell
/// `(3, 2, 1)`: the one centre strictly inside it. Placed against the origin instead it would sit
/// outside the 6 mm grid and be refused.
#[test]
fn with_parts_a_shape_is_placed_among_them() {
    let value = scene(
        [6, 6, 6],
        serde_json::json!({
            "parts": [{ "stl": "cube.stl", "material": "aluminium" }],
            "grid_origin": "parts",
            "shapes": [
                { "shape": "cuboid", "size_mm": [1.0, 1.0, 1.0],
                  "at_mm": [13.5, 12.5, 11.5], "material": "copper" }
            ]
        }),
    );
    let scene: Scene =
        serde_json::from_str(&serde_json::to_string(&value).expect("serialises")).expect("parses");
    let world = World::build_with(scene, &Cube).expect("builds");
    let b = block(&world);
    let copper = pantometry::core::Substance::copper();
    assert_eq!(b.substance_at(3, 2, 1), &copper);
    assert_eq!(
        count(b, |b, i, j, k| !b.is_void(i, j, k)
            && *b.substance_at(i, j, k) == copper),
        1
    );
}

/// **A shape is a length, so the sweep lays the same shape onto the finer grid.**
///
/// The ball of the first test at 1 mm and at 0.5 mm: 280 cells, then the half-integer count at
/// twice the resolution — not 280 × 8, which is what doubling a region's bounds would give and
/// the reason a region cannot refine a curve. The finer count is nearer the ball's volume.
#[test]
fn a_finer_grid_holds_a_better_ball() {
    let coarse = scene(
        [9, 9, 9],
        serde_json::json!({ "shapes": [
            { "shape": "sphere", "radius_mm": 4.0, "at_mm": [4.0, 4.0, 4.0], "material": "copper" }
        ]}),
    );
    let text = serde_json::to_string(&coarse).expect("serialises");
    let scene: Scene = serde_json::from_str(&text).expect("parses");
    let fine = scene.refined().expect("a block refines");
    let fine = World::build_with(fine, &Beside(scenes())).expect("the finer scene builds");
    let coarse = build(&coarse).expect("builds");
    let copper = pantometry::core::Substance::copper();
    let balls = |w: &World| count(block(w), |b, i, j, k| *b.substance_at(i, j, k) == copper);
    // In quarter-millimetres at the finer grid every centre is odd, the radius is 16, and the
    // centre 16; a sum of three odd squares is never 256.
    let sq = |v: i64| v * v;
    let mut want = 0;
    for k in 0..18i64 {
        for j in 0..18i64 {
            for i in 0..18i64 {
                if sq(2 * i + 1 - 16) + sq(2 * j + 1 - 16) + sq(2 * k + 1 - 16) < 256 {
                    want += 1;
                }
            }
        }
    }
    assert_eq!(balls(&coarse), 280);
    assert_eq!(balls(&fine), want);
    // And what the grid cost is on the record `verify` judges, as a part's is — from the same
    // laying-on, so the count there is the count in the block.
    let record = coarse.rasterised();
    assert_eq!(record.len(), 1, "one filled shape, one record: {record:?}");
    assert_eq!(
        (
            record[0].site.as_str(),
            record[0].source.as_str(),
            record[0].filled
        ),
        ("b/shapes[0]", "sphere", 280)
    );
    let error = 280.0 / (4.0 / 3.0 * std::f64::consts::PI * 64.0) - 1.0;
    assert!((record[0].loss.volume_error - error).abs() < 1e-12);
    let exact = 4.0 / 3.0 * std::f64::consts::PI * 64.0;
    let (c, f) = (280.0, want as f64 / 8.0);
    assert!(
        (f - exact).abs() < (c - exact).abs(),
        "{f} mm³ at 0.5 mm is not nearer {exact:.2} than {c} at 1 mm"
    );
}
