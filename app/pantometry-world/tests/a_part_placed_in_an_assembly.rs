//! A part read from an STL and placed: `turns` and `at_mm` on a `parts` entry.
//!
//! Every part here is a box built in memory, so its cells can be counted from its corners: the
//! shipped parts all start at `(0, 0, 0)`, and a placement test against one cannot tell a part
//! that moved from one that did not.

use pantometry::thermal::Solid3D;
use pantometry_world::{Parts, Scene, World};

/// A closed, outward-wound box from `low` to `high` millimetres, as a binary STL.
fn brick(low: [f32; 3], high: [f32; 3]) -> Vec<u8> {
    let v = |i: usize| [0, 1, 2].map(|a| if i & (1 << a) == 0 { low[a] } else { high[a] });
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
    out
}

/// `cube.stl` is `(10..16)³` mm; `slab.stl` is `0..6 × 0..2 × 0..4` mm, which no turn maps onto
/// itself.
struct Files;

impl Parts for Files {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        match name {
            "cube.stl" => Ok(brick([10.0; 3], [16.0; 3])),
            "slab.stl" => Ok(brick([0.0; 3], [6.0, 2.0, 4.0])),
            _ => Err(format!("{name}: no such part")),
        }
    }
}

fn build(cells: [usize; 3], block: serde_json::Value) -> Result<World, String> {
    let mut d = serde_json::json!({
        "kind": "block", "name": "b", "cells": cells, "cell_mm": 1.0, "initial_c": 20.0
    });
    for (k, v) in block.as_object().expect("an object") {
        d[k] = v.clone();
    }
    let scene = serde_json::json!({
        "title": "an assembly", "duration_s": 0.001, "frames": 2, "domains": [d]
    });
    let scene: Scene = serde_json::from_str(&scene.to_string()).map_err(|e| e.to_string())?;
    World::build_with(scene, &Files)
}

/// The solid cells of `b`.
fn solid(w: &World) -> Vec<(usize, usize, usize)> {
    let b = w.simulation().domain_as::<Solid3D>("b").expect("the block");
    let (nx, ny, nz) = b.counts();
    let mut out = Vec::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                if !b.is_void(i, j, k) {
                    out.push((i, j, k));
                }
            }
        }
    }
    out
}

/// **One file, two parts.** The cube named twice, the second moved 8 mm along x: on a grid from the
/// first cube's corner, the first is cells `0..6` and the second `8..14`, and nothing between.
#[test]
fn one_file_is_two_parts_at_two_places() {
    let w = build(
        [14, 6, 6],
        serde_json::json!({
            "grid_origin": "parts",
            "parts": [
                { "stl": "cube.stl", "material": "aluminium" },
                { "stl": "cube.stl", "material": "aluminium", "at_mm": [8.0, 0.0, 0.0] }
            ]
        }),
    )
    .expect("builds");
    let mut want = Vec::new();
    for k in 0..6 {
        for j in 0..6 {
            for i in (0..6).chain(8..14) {
                want.push((i, j, k));
            }
        }
    }
    want.sort_by_key(|&(i, j, k)| (k, j, i));
    assert_eq!(solid(&w), want);
}

/// **A quarter turn lays the slab on its side, exactly.** About z, `0..6 × 0..2` becomes
/// `−2..0 × 0..6`; with the grid's corner at the placed part's, that is cells `0..2 × 0..6 × 0..4`
/// — 48, the slab's own count, transposed.
#[test]
fn a_quarter_turn_lays_a_part_on_its_side() {
    let w = build(
        [2, 6, 4],
        serde_json::json!({
            "grid_origin": "parts",
            "parts": [{ "stl": "slab.stl", "material": "aluminium",
                        "turns": [{ "axis": [0.0, 0.0, 1.0], "degrees": 90.0 }] }]
        }),
    )
    .expect("a slab on its side fills a 2 x 6 x 4 grid");
    assert_eq!(solid(&w).len(), 48);
}

/// **The grid's corner is the placed part's.** The cube moved 100 mm on every axis builds on a
/// 6-cell grid from its new corner; a corner taken from the file before the move would leave the
/// part 100 mm past the grid, and that is refused as cut off.
#[test]
fn the_grids_corner_is_taken_after_the_part_is_placed() {
    let w = build(
        [6, 6, 6],
        serde_json::json!({
            "grid_origin": "parts",
            "parts": [{ "stl": "cube.stl", "material": "aluminium",
                        "at_mm": [100.0, 100.0, 100.0] }]
        }),
    )
    .expect("the moved cube fills its own grid");
    assert_eq!(solid(&w).len(), 216);
}

/// **A turn that is no turn is refused, naming the part and the turn.**
#[test]
fn a_turn_that_is_not_one_is_refused_by_name() {
    let why = build(
        [6, 6, 6],
        serde_json::json!({
            "grid_origin": "parts",
            "parts": [{ "stl": "cube.stl", "material": "aluminium",
                        "turns": [{ "axis": [0.0, 0.0, 1.0], "degrees": 10.0 },
                                  { "axis": [0.0, 0.0, 0.0], "degrees": 10.0 }] }]
        }),
    )
    .err()
    .expect("a zero axis builds");
    assert!(
        why.starts_with("b/parts[0]: turns[1]: a turn's axis must be finite and not zero"),
        "{why}"
    );
}
