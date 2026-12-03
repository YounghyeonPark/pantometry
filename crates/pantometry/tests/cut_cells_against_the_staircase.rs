//! Cut cells against the staircase, through one solver, against closed forms.
//!
//! The staircase is the usual scheme, `kA/dx` a face and `kA/(dx/2)` a wall: what
//! `pantometry_thermal::Solid3D` does with a part drawn in whole cells.

use glam::DVec3;
use pantometry::core::math::sin_cos_turns;
use pantometry::prelude::*;
use pantometry::shape::{Axis, CutCells, Mesh, Primitive, Triangle};
use pantometry::thermal::{CutGeometry, CutSolid, Wall, WallPiece};
use std::f64::consts::PI;

/// A cut handed to the solver: every array as `CutCells` gives it, in the grid's order.
fn from_cut(c: &CutCells) -> CutGeometry {
    let (nx, ny, nz) = c.counts();
    let n = [nx, ny, nz];
    let mut fraction = Vec::new();
    let mut solid = Vec::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                fraction.push(c.fraction(i, j, k));
                solid.push(
                    c.solid_centroid(i, j, k)
                        .unwrap_or(LengthVec::m(0.0, 0.0, 0.0)),
                );
            }
        }
    }
    let aperture = [Axis::X, Axis::Y, Axis::Z].map(|axis| {
        let a = axis as usize;
        let mut m = n;
        m[a] += 1;
        let mut v = Vec::new();
        for k in 0..m[2] {
            for j in 0..m[1] {
                for i in 0..m[0] {
                    v.push(c.aperture(axis, i, j, k));
                }
            }
        }
        v
    });
    let walls = c
        .walls()
        .map(|(cell, label, w)| WallPiece {
            cell,
            label,
            area: w.area,
            normal: w.normal,
            point: w.surface,
        })
        .collect();
    CutGeometry::new(c.counts(), c.cell(), fraction, aperture, solid, walls).expect("a geometry")
}

fn flipped(m: Mesh) -> Vec<Triangle> {
    m.triangles()
        .iter()
        .map(|t| Triangle {
            a: t.a,
            b: t.c,
            c: t.b,
        })
        .collect()
}

fn copper() -> Substance {
    Substance::copper()
}

const HOT: f64 = 400.0;
const COLD: f64 = 300.0;
const DX: f64 = 1e-3;

/// The largest magnitude, `NaN` if any is: `f64::max` drops a `NaN`, which in a check is a
/// failure reported as a pass.
fn worst(errors: impl IntoIterator<Item = f64>) -> f64 {
    errors.into_iter().fold(0.0, |a: f64, b: f64| {
        if a.is_nan() || b.is_nan() {
            f64::NAN
        } else {
            a.max(b.abs())
        }
    })
}

/// What a case gives: the heat out against its closed form, cut and as a staircase, and the heat
/// the cut scheme reads through each held surface with the closed form's own field put on its
/// nodes — each surface's flux alone, before a solve can trade one surface's error against the
/// other's.
#[derive(Debug)]
struct Run {
    cut: f64,
    stair: f64,
    hot: f64,
    cold: f64,
}

/// Sides a round mesh is drawn with: enough that its facets lie within about `7e-5` of a cell of
/// the true surface at any radius here. At a fixed 384 a ball's facets sank `r·1.3e-4` inside it,
/// 0.0024 of a cell at 18 cells, and the shell's outside stopped converging at 0.33% — the
/// polygon's error, not the scheme's: drawn with 1536 sides it fell to 0.13%.
fn sides(r: f64) -> usize {
    64 * r.ceil() as usize
}

/// A tube about `centre` along `z`, bore `r1`, outside `r2`, `long` from end to end, with flat
/// annular ends: each ring's points computed once, from the kernel's sine so the mesh is the same
/// bits everywhere, and shared by the sides and the ends so the mesh is closed. Not two
/// cylinders, one inside out: their ends would lie on each other across the bore, facing
/// opposite ways.
fn tube_mesh(centre: DVec3, r1: f64, r2: f64, long: f64, around: usize) -> Mesh {
    let ring = |r: f64, z: f64| -> Vec<DVec3> {
        (0..around)
            .map(|k| {
                let (s, c) = sin_cos_turns(k as f64 / around as f64);
                centre + DVec3::new(r * c, r * s, z)
            })
            .collect()
    };
    let (bottom, top) = (-0.5 * long, 0.5 * long);
    let (o0, o1, i0, i1) = (
        ring(r2, bottom),
        ring(r2, top),
        ring(r1, bottom),
        ring(r1, top),
    );
    let mut out = Vec::new();
    let mut quad = |a: DVec3, b: DVec3, c: DVec3, d: DVec3| {
        out.push(Triangle { a, b, c });
        out.push(Triangle { a, b: c, c: d });
    };
    for k in 0..around {
        let m = (k + 1) % around;
        quad(o0[k], o0[m], o1[m], o1[k]); // outside, facing out
        quad(i0[k], i1[k], i1[m], i0[m]); // the bore, facing in
        quad(o1[k], o1[m], i1[m], i1[k]); // the top, facing up
        quad(o0[k], i0[k], i0[m], o0[m]); // the bottom, facing down
    }
    let mesh = Mesh::new(out);
    assert!(mesh.is_closed() && mesh.volume().to_si() > 0.0);
    mesh
}

/// A tube of radii `r1` and `2 r1` cells, two cells long, its ends on the grid's planes and
/// insulated, the bore held hot and the outside cold: against `2πkLΔT / ln 2`.
fn tube(r1: f64) -> Run {
    let r2 = 2.0 * r1;
    let nz = 2;
    let side = (2.0 * r2 + 3.0).ceil() as usize;
    let centre = DVec3::new(
        0.5 * side as f64 + 0.13,
        0.5 * side as f64 - 0.21,
        0.5 * nz as f64,
    );
    let k = copper().thermal.unwrap().conductivity.to_si();
    let exact = 2.0 * PI * k * (nz as f64 * DX) * (HOT - COLD) / 2f64.ln();
    let mesh = tube_mesh(centre * DX, r1 * DX, r2 * DX, nz as f64 * DX, sides(r2));
    let middle = 0.5 * (r1 + r2) * DX;
    let flat = DVec3::new(1.0, 1.0, 0.0);
    let label = |p: DVec3, normal: DVec3| {
        if normal.z.abs() > 0.5 * normal.length() {
            0
        } else if ((p - centre * DX) * flat).length() < middle {
            1
        } else {
            2
        }
    };
    let walls = [
        Wall::Insulated,
        Wall::Held(Temperature::kelvin(HOT)),
        Wall::Held(Temperature::kelvin(COLD)),
    ];
    let counts = (side, side, nz);
    let cut = CutCells::onto_labelled(
        &mesh,
        LengthVec::m(0.0, 0.0, 0.0),
        counts,
        Length::m(DX),
        |t| label((t.a + t.b + t.c) / 3.0, t.normal_area()),
    )
    .expect("the tube cuts");
    let mut solid = CutSolid::new(
        &from_cut(&cut),
        &copper(),
        &walls,
        Temperature::kelvin(COLD),
    )
    .unwrap();
    // `T = HOT − ΔT ln(r/r1)/ln 2`.
    let c = centre * DX;
    solid
        .set_field(|p| {
            let r = ((p.to_si() - c) * flat).length() / (r1 * DX);
            Temperature::kelvin(HOT - (HOT - COLD) * r.ln() / 2f64.ln())
        })
        .unwrap();
    let hot = -solid.heat_out_through(1).to_si() / exact - 1.0;
    let cold = solid.heat_out_through(2).to_si() / exact - 1.0;
    solid.steady_state().unwrap();
    let cut_q = solid.heat_out_through(2).to_si();

    let inside = |i: usize, j: usize, _k: usize| {
        let p = DVec3::new(i as f64 + 0.5, j as f64 + 0.5, 0.0) - centre * flat;
        let r = p.length();
        r > r1 && r < r2
    };
    let stair = CutGeometry::staircase(
        counts,
        Length::m(DX),
        LengthVec::m(0.0, 0.0, 0.0),
        inside,
        |p, out| label(p.to_si(), out),
    );
    let mut solid = CutSolid::new(&stair, &copper(), &walls, Temperature::kelvin(COLD))
        .unwrap()
        .secant_walls();
    solid.steady_state().unwrap();
    let stair_q = solid.heat_out_through(2).to_si();
    Run {
        cut: cut_q / exact - 1.0,
        stair: stair_q / exact - 1.0,
        hot,
        cold,
    }
}

/// A shell's cut solid and its staircase, of radii `r1` and `2 r1` cells about a centre `offset`
/// from the middle of a cell, the inside hot and the outside cold; the closed form's heat and its
/// field, `T = HOT + a (1/r1 − 1/r)`.
fn shell_solids(
    r1: f64,
    offset: DVec3,
) -> (CutSolid, CutSolid, f64, impl Fn(LengthVec) -> Temperature) {
    let r2 = 2.0 * r1;
    let side = (2.0 * r2 + 3.0).ceil() as usize;
    let centre = DVec3::splat(0.5 * side as f64) + offset;
    let k = copper().thermal.unwrap().conductivity.to_si();
    let exact = 4.0 * PI * k * (HOT - COLD) / (1.0 / (r1 * DX) - 1.0 / (r2 * DX));
    let ball = |r: f64| {
        Primitive::sphere(Length::m(r * DX))
            .unwrap()
            .at(LengthVec::from_si(centre * DX))
            .unwrap()
            .mesh(sides(r2))
            .unwrap()
    };
    let mut triangles = ball(r2).triangles().to_vec();
    triangles.extend(flipped(ball(r1)));
    let mesh = Mesh::new(triangles);
    let middle = 0.5 * (r1 + r2) * DX;
    let label = move |p: DVec3| {
        if (p - centre * DX).length() < middle {
            0
        } else {
            1
        }
    };
    let walls = [
        Wall::Held(Temperature::kelvin(HOT)),
        Wall::Held(Temperature::kelvin(COLD)),
    ];
    let counts = (side, side, side);
    let cut = CutCells::onto_labelled(
        &mesh,
        LengthVec::m(0.0, 0.0, 0.0),
        counts,
        Length::m(DX),
        |t| label((t.a + t.b + t.c) / 3.0),
    )
    .expect("the shell cuts");
    let solid = CutSolid::new(
        &from_cut(&cut),
        &copper(),
        &walls,
        Temperature::kelvin(COLD),
    )
    .unwrap();
    let inside = |i: usize, j: usize, k: usize| {
        let r = (DVec3::new(i as f64, j as f64, k as f64) + 0.5 - centre).length();
        r > r1 && r < r2
    };
    let stair = CutGeometry::staircase(
        counts,
        Length::m(DX),
        LengthVec::m(0.0, 0.0, 0.0),
        inside,
        |p, _| label(p.to_si()),
    );
    let stair = CutSolid::new(&stair, &copper(), &walls, Temperature::kelvin(COLD))
        .unwrap()
        .secant_walls();
    let (big1, big2, c) = (r1 * DX, r2 * DX, centre * DX);
    let a = (COLD - HOT) / (1.0 / big1 - 1.0 / big2);
    let field = move |p: LengthVec| {
        Temperature::kelvin(HOT + a * (1.0 / big1 - 1.0 / (p.to_si() - c).length()))
    };
    (solid, stair, exact, field)
}

fn shell(r1: f64, offset: DVec3) -> Run {
    let (mut solid, mut stair, exact, field) = shell_solids(r1, offset);
    solid.set_field(field).unwrap();
    let hot = -solid.heat_out_through(0).to_si() / exact - 1.0;
    let cold = solid.heat_out_through(1).to_si() / exact - 1.0;
    solid.steady_state().unwrap();
    stair.steady_state().unwrap();
    Run {
        cut: solid.heat_out_through(1).to_si() / exact - 1.0,
        stair: stair.heat_out_through(1).to_si() / exact - 1.0,
        hot,
        cold,
    }
}

/// A slab `thick` cells through, turned 30° about `z`, one face hot and the other cold, its ends
/// and its top and bottom insulated: `kAΔT/L`. Returns the cut's error and the staircase's.
fn slab(thick: f64) -> (f64, f64) {
    let long = 3.0 * thick;
    let nz = 2;
    let side = (long + thick + 4.0).ceil() as usize;
    let centre = DVec3::new(
        0.5 * side as f64 + 0.13,
        0.5 * side as f64 - 0.21,
        0.5 * nz as f64,
    );
    let shape = Primitive::cuboid(LengthVec::from_si(DVec3::new(thick, long, nz as f64) * DX))
        .unwrap()
        .turned(DVec3::Z, 30.0)
        .unwrap()
        .at(LengthVec::from_si(centre * DX))
        .unwrap();
    let [across, along, _] = shape.axes();
    let k = copper().thermal.unwrap().conductivity.to_si();
    let exact = k * (long * DX) * (nz as f64 * DX) * (HOT - COLD) / (thick * DX);
    let label = |normal: DVec3| {
        let n = normal / normal.length();
        if n.dot(across) > 0.5 {
            1
        } else if n.dot(across) < -0.5 {
            2
        } else {
            0
        }
    };
    let walls = [
        Wall::Insulated,
        Wall::Held(Temperature::kelvin(HOT)),
        Wall::Held(Temperature::kelvin(COLD)),
    ];
    let counts = (side, side, nz);
    let cut = CutCells::onto_labelled(
        &shape.mesh(3).unwrap(),
        LengthVec::m(0.0, 0.0, 0.0),
        counts,
        Length::m(DX),
        |t| label(t.normal_area()),
    )
    .expect("the slab cuts");
    let mut solid = CutSolid::new(
        &from_cut(&cut),
        &copper(),
        &walls,
        Temperature::kelvin(COLD),
    )
    .unwrap();
    solid.steady_state().unwrap();
    let cut_q = solid.heat_out_through(2).to_si();
    let inside = |i: usize, j: usize, _k: usize| {
        let p =
            DVec3::new(i as f64 + 0.5, j as f64 + 0.5, 0.0) - centre * DVec3::new(1.0, 1.0, 0.0);
        p.dot(across).abs() < 0.5 * thick && p.dot(along).abs() < 0.5 * long
    };
    // A staircase face is hot or cold by which side of the slab's middle it is on, unless it is
    // at an end or on the top or bottom.
    let stair_label = |p: LengthVec, out: DVec3| {
        let q = p.to_si() / DX - centre;
        if out.z != 0.0 || q.dot(along).abs() > 0.5 * long - 1.0 {
            0
        } else if q.dot(across) > 0.0 {
            1
        } else {
            2
        }
    };
    let stair = CutGeometry::staircase(
        counts,
        Length::m(DX),
        LengthVec::m(0.0, 0.0, 0.0),
        inside,
        stair_label,
    );
    let mut solid = CutSolid::new(&stair, &copper(), &walls, Temperature::kelvin(COLD))
        .unwrap()
        .secant_walls();
    solid.steady_state().unwrap();
    let stair_q = solid.heat_out_through(2).to_si();
    (cut_q / exact - 1.0, stair_q / exact - 1.0)
}

/// A ball of radius `r` cells under a film, uniformly warm: its first step's loss gives its time
/// constant, against `ρcR / 3h` — the lumped body, at a Biot number of 1e-3. Returns the cut's
/// error, the staircase's, and how many cells the cut merged.
fn cooling(r: f64) -> (f64, f64, usize) {
    let side = (2.0 * r + 3.0).ceil() as usize;
    let centre = DVec3::splat(0.5 * side as f64) + DVec3::new(0.13, -0.21, 0.07);
    let substance = copper();
    let th = substance.thermal.unwrap();
    let (k, rho_c) = (
        th.conductivity.to_si(),
        substance.density.to_si() * th.specific_heat.to_si(),
    );
    let h = 1e-3 * k / (r * DX);
    let exact = rho_c * r * DX / (3.0 * h);
    let walls = [Wall::Film {
        ambient: Temperature::kelvin(COLD),
        w_per_m2_k: h,
    }];
    let tau = |solid: CutSolid| {
        let mut solid = solid;
        let before = solid.heat();
        let dt = solid.stable_step();
        let capacity = before / HOT;
        solid.step(dt).unwrap();
        let lost = before - solid.heat();
        capacity * (HOT - COLD) * dt.to_si() / lost
    };
    let ball = Primitive::sphere(Length::m(r * DX))
        .unwrap()
        .at(LengthVec::from_si(centre * DX))
        .unwrap();
    let counts = (side, side, side);
    let cut = CutCells::onto(
        &ball.mesh(384).unwrap(),
        LengthVec::m(0.0, 0.0, 0.0),
        counts,
        Length::m(DX),
    )
    .unwrap();
    let solid = CutSolid::new(
        &from_cut(&cut),
        &substance,
        &walls,
        Temperature::kelvin(HOT),
    )
    .unwrap();
    let merged = solid.merged();
    let cut_tau = tau(solid);
    let inside = |i: usize, j: usize, k: usize| {
        (DVec3::new(i as f64, j as f64, k as f64) + 0.5 - centre).length() < r
    };
    let stair = CutGeometry::staircase(
        counts,
        Length::m(DX),
        LengthVec::m(0.0, 0.0, 0.0),
        inside,
        |_, _| 0,
    );
    let stair = CutSolid::new(&stair, &substance, &walls, Temperature::kelvin(HOT))
        .unwrap()
        .secant_walls();
    let stair_tau = tau(stair);
    (cut_tau / exact - 1.0, stair_tau / exact - 1.0, merged)
}

/// The centres a shell is moved by from the middle of a cell, so that no one placement's luck
/// with the grid carries a result.
const OFFSETS: [DVec3; 3] = [
    DVec3::new(0.13, -0.21, 0.07),
    DVec3::new(0.41, 0.29, -0.37),
    DVec3::new(-0.33, 0.07, 0.46),
];

/// **A slab turned across the grid is exact cut, and not as a staircase.** The cut is exact for
/// a linear field by construction, so this is the arithmetic checked: measured 2.3e-10 at worst,
/// the solver's stopping point. The staircase is 0.82% to 22% off, least where the slab is
/// thickest.
#[test]
fn a_slab_across_the_grid_is_exact_cut_and_not_as_a_staircase() {
    for thick in [2.3, 4.6, 9.2] {
        let (cut, stair) = slab(thick);
        eprintln!("slab {thick}: cut {cut:+.3e}, staircase {stair:+.3e}");
        assert!(cut.abs() <= 1e-9, "slab {thick} cells: cut {cut:e}");
        assert!(
            stair.abs() >= 5e-3,
            "slab {thick} cells: the staircase {stair:e} is exact too, so this tells nothing"
        );
    }
}

/// **A tube beats its staircase at every size, and each of its surfaces converges**: with the
/// closed form's field on the nodes, the heat through the bore and through the outside, each
/// alone, against `2πkLΔT / ln 2`, at a bore of 3, 6 and 12 cells. Fourfold finer is 4 at first
/// order and 16 at second; measured, the bore's error fell 18.3-fold and the outside's 4.8-fold,
/// for the reason a shell's outside does — see the next test but one. Solved, the cut is 20 to 82
/// times nearer than the staircase.
#[test]
fn a_tube_beats_its_staircase_and_each_surface_converges() {
    let runs: Vec<Run> = [3.0, 6.0, 12.0].into_iter().map(tube).collect();
    for (r, run) in [3.0, 6.0, 12.0].iter().zip(&runs) {
        eprintln!("tube r1 {r}: {run:?}");
        assert!(run.cut.abs() < run.stair.abs(), "tube r1 {r}: {run:?}");
    }
    let (hot, cold) = (
        runs[0].hot.abs() / runs[2].hot.abs(),
        runs[0].cold.abs() / runs[2].cold.abs(),
    );
    eprintln!("tube, fourfold: bore {hot:.2}, outside {cold:.2}");
    assert!(
        hot >= 8.0,
        "the bore's error fell {hot}-fold over a fourfold cell"
    );
    assert!(
        cold >= 2.5,
        "the outside's error fell {cold}-fold over a fourfold cell"
    );
}

/// **A shell beats its staircase by four times at every size**, its bore 2.5 to 9 cells,
/// against `4πkΔT / (1/r1 − 1/r2)`. Measured 9.2 times nearer at the least, at 2.5 cells, and
/// 51 at the most; within 0.97% at 2.5 cells and 0.06% at 3, where the staircase is 8.8% and
/// 1.4% off.
#[test]
fn a_shell_beats_its_staircase_four_times_over() {
    for r1 in [2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 9.0] {
        let run = shell(r1, OFFSETS[0]);
        eprintln!(
            "shell r1 {r1}: {run:?}, staircase / cut {:.2}",
            run.stair.abs() / run.cut.abs()
        );
        assert!(
            4.0 * run.cut.abs() < run.stair.abs(),
            "shell r1 {r1}: {run:?}"
        );
    }
}

/// **A shell's heat converges at second order, and so does each surface's**: the error at a
/// bore of 3 cells against 9, a threefold cell, which is 3 at first order and 9 at second,
/// averaged over three placements so that no one placement's luck carries it. Measured: the
/// solved heat's error fell 6.6-fold and the bore's 9.4-fold.
///
/// The outside's alone falls by 3.95: its fit's error and its wall's are each about second
/// order and of opposite signs, and their sum, the difference of the two, looks like first
/// order over this range — measured, with the exact gradient and second derivatives put in
/// place of the fit's, the wall's alone fell from −1.21% to −0.11% and the fit's alone from
/// 1.62% to 0.23%.
#[test]
fn a_shell_converges_at_second_order() {
    let mean = |r1: f64, of: fn(&Run) -> f64| {
        OFFSETS
            .iter()
            .map(|o| of(&shell(r1, *o)).abs())
            .sum::<f64>()
            / OFFSETS.len() as f64
    };
    let mut ratios = Vec::new();
    for (name, of) in [
        ("solved", (|r: &Run| r.cut) as fn(&Run) -> f64),
        ("bore", |r: &Run| r.hot),
        ("outside", |r: &Run| r.cold),
    ] {
        let ratio = mean(3.0, of) / mean(9.0, of);
        eprintln!("shell, threefold, {name}: {ratio:.2}");
        ratios.push(ratio);
    }
    assert!(
        ratios[0] >= 4.5,
        "the solved heat's error fell {}-fold",
        ratios[0]
    );
    assert!(ratios[1] >= 6.0, "the bore's error fell {}-fold", ratios[1]);
    assert!(
        ratios[2] >= 2.5,
        "the outside's error fell {}-fold",
        ratios[2]
    );
}

/// **A ball cooling under a film loses heat at its area's rate, cut, and not as a staircase**,
/// whose surface is 3/2 of a ball's at any cell size; and some of its cells were merged, so the
/// first step is taken through merged cells. Measured within 4.2e-5 cut, drawn with 384 sides,
/// at 4, 8 and 16 cells; the staircase 32% to 33% fast; 191 to 2561 cells merged.
#[test]
fn a_ball_cools_at_its_areas_rate() {
    for r in [4.0, 8.0, 16.0] {
        let (cut, stair, merged) = cooling(r);
        eprintln!("cooling r {r}: cut {cut:+.3e}, staircase {stair:+.3e}, {merged} merged");
        assert!(cut.abs() <= 1e-4, "ball {r} cells: cut {cut:e}");
        assert!(stair <= -0.25, "ball {r} cells: staircase {stair:e}");
        assert!(
            merged > 0,
            "ball {r} cells: nothing merged, so merging is not under test"
        );
    }
}

/// **Explicit steps from cold reach the steady state the solver finds**, the correction in each
/// step included — a step without it would settle somewhere else — and every step's books
/// balance: the heat gained is the heat in through the walls. Measured: 700 steps to 1.5e-11 of
/// ΔT from a start nearly ΔT away, and the books within 3.2e-12 of the heat out a step.
#[test]
fn steps_reach_the_steady_state() {
    let (solid, _, exact, _) = shell_solids(3.0, OFFSETS[0]);
    let side = (4.0 * 3.0 + 3.0f64).ceil() as usize;
    let mut steady = solid.clone();
    steady.steady_state().unwrap();
    let gap = |m: &CutSolid| {
        let mut cells = 0;
        let mut g = 0.0;
        for k in 0..side {
            for j in 0..side {
                for i in 0..side {
                    if let (Some(x), Some(y)) =
                        (m.temperature_at(i, j, k), steady.temperature_at(i, j, k))
                    {
                        g = worst([g, x.to_si() - y.to_si()]);
                        cells += 1;
                    }
                }
            }
        }
        assert_eq!(cells, m.nodes() + m.merged(), "every cell compared");
        g / (HOT - COLD)
    };
    let mut marching = solid;
    let start = gap(&marching);
    assert!(
        start > 0.5,
        "starting {start} of ΔT from the steady state, so the gap is not seen"
    );
    let dt = marching.stable_step();
    let (mut books, mut steps) = (0.0, 0);
    let reached = loop {
        let before = marching.heat();
        let net_in = -marching.heat_out_where(|_| true).to_si();
        marching.step(dt).unwrap();
        books = worst([
            books,
            (marching.heat() - before - net_in * dt.to_si()) / (exact * dt.to_si()),
        ]);
        steps += 1;
        if steps % 100 == 0 {
            let g = gap(&marching);
            if g.is_nan() || g < 1e-10 || steps >= 10_000 {
                break g;
            }
        }
    };
    eprintln!("march: {steps} steps, gap {reached:.3e}, books {books:.3e}");
    assert!(
        reached < 1e-10,
        "after {steps} steps, {reached:e} of ΔT from the steady state"
    );
    assert!(
        books <= 1e-9,
        "the books are {books:e} of the heat out a step"
    );
}
