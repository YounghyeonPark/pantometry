//! A mesh read from a file, turned about its own origin and moved — where a part goes in an
//! assembly when the file was drawn about the part's own origin.
//!
//! # What is checked against what
//!
//! **A right angle is exact.** A quarter turn about `z` takes `(x, y, z)` to `(−y, x, z)`, every
//! vertex, bit for bit — and so the cells it lays onto are the original's with two indices swapped.
//!
//! **A move by whole cells is a shift.** The cell is `2⁻⁹ m`, so a move of three cells is exact in
//! binary and the cells are the original's three along, exactly.
//!
//! **Any turn keeps what a turn keeps.** Closed stays closed, matched by bits; the volume and the
//! area are the original's to rounding, because a rotation preserves both.
//!
//! **A file and a primitive turn alike.** One turn function serves both, and a unit vertex turned
//! is bit for bit the primitive's turned axis.

use glam::DVec3;
use pantometry_shape::{Mesh, Primitive, Triangle, Voxels};
use pantometry_units::{Length, LengthVec};

/// `2⁻⁹ m`: a power of two, so every product below is exact.
const DX: f64 = 1.0 / 512.0;

/// A closed box, outward-wound, from `low` to `high` in cells of [`DX`].
fn brick(low: [f64; 3], high: [f64; 3]) -> Mesh {
    let v = |i: usize| {
        DVec3::new(
            if i & 1 == 0 { low[0] } else { high[0] },
            if i & 2 == 0 { low[1] } else { high[1] },
            if i & 4 == 0 { low[2] } else { high[2] },
        ) * DX
    };
    let mut t = Vec::new();
    for q in [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ] {
        t.push(Triangle {
            a: v(q[0]),
            b: v(q[1]),
            c: v(q[2]),
        });
        t.push(Triangle {
            a: v(q[0]),
            b: v(q[2]),
            c: v(q[3]),
        });
    }
    Mesh::new(t)
}

/// Two bricks of different sizes with a gap between them, so nothing about the pair is symmetric
/// under the turns below. Two closed bodies are a closed mesh; two that shared a face would not be,
/// because that face's edges would each belong to four triangles.
fn ell() -> Mesh {
    let mut t = brick([-6.0, -4.0, -3.0], [6.0, -1.0, 3.0])
        .triangles()
        .to_vec();
    t.extend_from_slice(brick([-6.0, 1.0, -3.0], [-2.0, 5.0, 3.0]).triangles());
    let m = Mesh::new(t);
    assert!(
        m.is_closed(),
        "the fixture is closed before anything is done to it"
    );
    m
}

fn cells_of(m: &Mesh, origin: [f64; 3], n: usize) -> Vec<(usize, usize, usize)> {
    let v = Voxels::onto(
        m,
        LengthVec::from_si(DVec3::from(origin) * DX),
        (n, n, n),
        Length::from_si(DX),
    )
    .expect("the mesh fits");
    let mut out = Vec::new();
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                if v.contains(i, j, k) {
                    out.push((i, j, k));
                }
            }
        }
    }
    out
}

/// **A quarter turn about `z` is `(x, y, z) → (−y, x, z)`, exactly, and so are its cells.**
#[test]
fn a_quarter_turn_swaps_two_coordinates_exactly() {
    let before = brick([-6.0, -4.0, -3.0], [6.0, -1.0, 3.0]);
    let after = before
        .clone()
        .turned(DVec3::Z, 90.0)
        .expect("a quarter turn");
    for (b, a) in before.triangles().iter().zip(after.triangles()) {
        for (p, q) in [(b.a, a.a), (b.b, a.b), (b.c, a.c)] {
            assert_eq!(q, DVec3::new(-p.y, p.x, p.z), "{p:?} turned to {q:?}");
        }
    }
    assert!(after.is_closed());
    assert_eq!(after.volume(), before.volume());

    // On a grid centred on the turn, cell (i, j, k) of the original is cell (15 − j, i, k) of the
    // turned one: x' = −y, and the grid's cell j along y sits at j + ½ − 8 cells.
    let was = cells_of(&before, [-8.0; 3], 16);
    let mut want: Vec<_> = was.iter().map(|&(i, j, k)| (15 - j, i, k)).collect();
    want.sort_by_key(|&(i, j, k)| (k, j, i));
    assert!(!was.is_empty());
    assert_eq!(cells_of(&after, [-8.0; 3], 16), want);
}

/// **A move by whole cells shifts every cell by as many**, and nothing else.
#[test]
fn a_move_by_whole_cells_is_a_shift_of_the_cells() {
    let before = ell();
    let after = before
        .clone()
        .moved(LengthVec::from_si(DVec3::new(3.0, -2.0, 1.0) * DX))
        .expect("a move");
    assert!(after.is_closed());
    let was = cells_of(&before, [-10.0; 3], 20);
    let want: Vec<_> = was.iter().map(|&(i, j, k)| (i + 3, j - 2, k + 1)).collect();
    assert_eq!(cells_of(&after, [-10.0; 3], 20), want);
}

/// **At any angle a turn keeps the surface closed, and its volume and area**, to rounding: 37°
/// about `(1, 2, 3)`, applied twice and then a third time about another axis.
///
/// The bound is `64ε` of each: every vertex goes through three turns of a handful of operations
/// each, and the sums are over 24 triangles whose terms are each within a few ulps. **Measured on
/// this fixture: 0 ulps of either**, on 2026-12-02 — so the bound is the arithmetic's and not a
/// margin over a measurement, and the vertices are checked to have moved, because a turn that did
/// nothing would keep both exactly too.
#[test]
fn any_turn_keeps_closed_and_keeps_volume_and_area() {
    let before = ell();
    let after = before
        .clone()
        .turned(DVec3::new(1.0, 2.0, 3.0), 37.0)
        .and_then(|m| m.turned(DVec3::new(1.0, 2.0, 3.0), 37.0))
        .and_then(|m| m.turned(DVec3::new(-2.0, 0.5, 1.0), -113.0))
        .expect("three turns");
    let moved = before
        .triangles()
        .iter()
        .zip(after.triangles())
        .map(|(b, a)| (a.a - b.a).length())
        .fold(f64::INFINITY, f64::min);
    assert!(
        moved > DX,
        "every vertex should have moved, the least by {moved:e} m"
    );
    assert!(after.is_closed(), "a turn opened the mesh");
    let (v0, v1) = (before.volume().to_si(), after.volume().to_si());
    let (a0, a1) = (before.area().to_si(), after.area().to_si());
    assert!(
        (v1 - v0).abs() < 64.0 * f64::EPSILON * v0,
        "volume {v0:e} -> {v1:e}"
    );
    assert!(
        (a1 - a0).abs() < 64.0 * f64::EPSILON * a0,
        "area {a0:e} -> {a1:e}"
    );
}

/// **A mesh turns as a primitive does, to the bit**: a vertex at a unit distance along `x` turned
/// is the primitive's own `x` axis after the same turn.
#[test]
fn a_mesh_and_a_primitive_turn_alike() {
    let x = DVec3::X;
    let unit = Mesh::new(vec![Triangle { a: x, b: x, c: x }]);
    for (axis, degrees) in [
        (DVec3::new(1.0, 2.0, 3.0), 37.0),
        (DVec3::new(0.0, 1.0, 0.0), 90.0),
        (DVec3::new(-3.0, 0.5, 2.0), -200.0),
    ] {
        let mesh = unit.clone().turned(axis, degrees).expect("a turn");
        let prim = Primitive::sphere(Length::mm(1.0))
            .and_then(|p| p.turned(axis, degrees))
            .expect("a turn");
        assert_eq!(
            mesh.triangles()[0].a,
            prim.axes()[0],
            "{degrees}° about {axis:?}"
        );
    }
}

/// **What is no turn and no move is refused**, with the primitive's own words for a turn.
#[test]
fn a_turn_or_a_move_that_is_not_one_is_refused() {
    let m = ell();
    for (axis, degrees, says) in [
        (DVec3::ZERO, 10.0, "axis must be finite and not zero"),
        (
            DVec3::new(f64::NAN, 0.0, 1.0),
            10.0,
            "axis must be finite and not zero",
        ),
        (DVec3::Z, f64::INFINITY, "angle must be finite"),
    ] {
        let why = m.clone().turned(axis, degrees).expect_err("refused");
        assert!(why.contains(says), "{why}");
    }
    let why = m
        .moved(LengthVec::from_si(DVec3::new(0.0, f64::NAN, 0.0)))
        .expect_err("refused");
    assert!(why.contains("a move must be finite"), "{why}");
}
