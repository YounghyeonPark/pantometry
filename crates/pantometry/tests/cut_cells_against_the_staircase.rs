//! Cut cells against the staircase, through one solver, against closed forms.
//!
//! The staircase is the usual scheme, `kA/dx` a face and `kA/(dx/2)` a wall: what
//! `pantometry_thermal::Solid3D` does with a part drawn in whole cells.

use glam::DVec3;
use pantometry::core::math::sin_cos_turns;
use pantometry::core::Lattice;
use pantometry::prelude::*;
use pantometry::shape::{CutCells, Mesh, Primitive, Triangle};
use pantometry::thermal::{CutGeometry, CutSolid, Wall};
use pantometry::units::STEFAN_BOLTZMANN;
use std::f64::consts::PI;

/// A cut handed to the solver, through the facade's own handover: the one a scene uses.
fn from_cut(c: &CutCells) -> CutGeometry {
    pantometry::cut::geometry(c).expect("a geometry")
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

/// The inside of a shell held hot and the outside cold.
fn held() -> [Wall; 2] {
    [
        Wall::Held(Temperature::kelvin(HOT)),
        Wall::Held(Temperature::kelvin(COLD)),
    ]
}

/// A shell's cut solid and its staircase, of radii `r1` and `2 r1` cells about a centre `offset`
/// from the middle of a cell, its inside wall and its outside as `walls` says; and, for [`held`],
/// the closed form's heat and its field, `T = HOT + a (1/r1 − 1/r)`.
fn shell_solids(
    r1: f64,
    offset: DVec3,
    walls: [Wall; 2],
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
    let (mut solid, mut stair, exact, field) = shell_solids(r1, offset, held());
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
        emissivity: 0.0,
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

/// The rise a source is sized to lift a body's hottest point by over its walls, K.
const RISE: f64 = 100.0;

/// Every node against `field` at its own point: the worst difference, as a share of [`RISE`].
fn worst_node(
    solid: &CutSolid,
    counts: (usize, usize, usize),
    field: impl Fn(DVec3) -> f64,
) -> f64 {
    let mut out = 0.0;
    let mut seen = 0;
    for k in 0..counts.2 {
        for j in 0..counts.1 {
            for i in 0..counts.0 {
                if let (Some(t), Some(p)) = (solid.temperature_at(i, j, k), solid.point_at(i, j, k))
                {
                    out = worst([out, (t.to_si() - field(p.to_si())) / RISE]);
                    seen += 1;
                }
            }
        }
    }
    assert_eq!(seen, solid.nodes() + solid.merged(), "every cell compared");
    // A body of nothing compares nothing and is nearest of all.
    assert!(seen > 0, "no cell compared");
    out
}

/// What a body generating heat gives: the worst node against the closed form at its own point,
/// cut and as a staircase.
#[derive(Debug)]
struct Heated {
    cut: f64,
    stair: f64,
}

/// A ball of radius `r` cells about a centre `offset` from the middle of a cell, generating heat
/// evenly, its surface held: `q (R² − r²)/(6k)` above it.
fn heated_ball(r: f64, offset: DVec3) -> Heated {
    let side = (2.0 * r + 3.0).ceil() as usize;
    let centre = DVec3::splat(0.5 * side as f64) + offset;
    let k = copper().thermal.unwrap().conductivity.to_si();
    let big = r * DX;
    let q = 6.0 * k * RISE / (big * big);
    let watts = Power::from_si(q * 4.0 / 3.0 * PI * big * big * big);
    let c = centre * DX;
    let field = |p: DVec3| COLD + q * (big * big - (p - c).length_squared()) / (6.0 * k);
    let walls = [Wall::Held(Temperature::kelvin(COLD))];
    let ball = Primitive::sphere(Length::m(big))
        .unwrap()
        .at(LengthVec::from_si(c))
        .unwrap();
    let counts = (side, side, side);
    let cut = CutCells::onto(
        &ball.mesh(sides(r)).unwrap(),
        LengthVec::m(0.0, 0.0, 0.0),
        counts,
        Length::m(DX),
    )
    .unwrap();
    let solved = |solid: CutSolid| {
        let mut solid = solid.dissipating(watts, |_, _, _| true).unwrap();
        solid.steady_state().unwrap();
        solid
    };
    let cut = solved(
        CutSolid::new(
            &from_cut(&cut),
            &copper(),
            &walls,
            Temperature::kelvin(COLD),
        )
        .unwrap(),
    );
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
    let stair = solved(
        CutSolid::new(&stair, &copper(), &walls, Temperature::kelvin(COLD))
            .unwrap()
            .secant_walls(),
    );
    Heated {
        cut: worst_node(&cut, counts, field),
        stair: worst_node(&stair, counts, field),
    }
}

/// A rod of radius `r` cells along `z`, its axis `offset` across from the middle of a cell, two
/// cells long, its ends on the grid's planes and insulated, generating heat evenly with its side
/// held: `q (R² − r²)/(4k)` above it.
fn heated_rod(r: f64, offset: DVec3) -> Heated {
    let nz = 2;
    let side = (2.0 * r + 3.0).ceil() as usize;
    let centre = DVec3::new(
        0.5 * side as f64 + offset.x,
        0.5 * side as f64 + offset.y,
        0.5 * nz as f64,
    );
    let k = copper().thermal.unwrap().conductivity.to_si();
    let big = r * DX;
    let long = nz as f64 * DX;
    let q = 4.0 * k * RISE / (big * big);
    let watts = Power::from_si(q * PI * big * big * long);
    let flat = DVec3::new(1.0, 1.0, 0.0);
    let c = centre * DX;
    let field = |p: DVec3| COLD + q * (big * big - ((p - c) * flat).length_squared()) / (4.0 * k);
    let walls = [Wall::Insulated, Wall::Held(Temperature::kelvin(COLD))];
    let label = |normal: DVec3| usize::from(normal.z.abs() <= 0.5 * normal.length());
    let rod = Primitive::cylinder(Length::m(big), Length::m(long))
        .unwrap()
        .at(LengthVec::from_si(c))
        .unwrap();
    let counts = (side, side, nz);
    let cut = CutCells::onto_labelled(
        &rod.mesh(sides(r)).unwrap(),
        LengthVec::m(0.0, 0.0, 0.0),
        counts,
        Length::m(DX),
        |t| label(t.normal_area()),
    )
    .expect("the rod cuts");
    let solved = |solid: CutSolid| {
        let mut solid = solid.dissipating(watts, |_, _, _| true).unwrap();
        solid.steady_state().unwrap();
        solid
    };
    let cut = solved(
        CutSolid::new(
            &from_cut(&cut),
            &copper(),
            &walls,
            Temperature::kelvin(COLD),
        )
        .unwrap(),
    );
    let inside = |i: usize, j: usize, _k: usize| {
        ((DVec3::new(i as f64 + 0.5, j as f64 + 0.5, 0.0) - centre) * flat).length() < r
    };
    let stair = CutGeometry::staircase(
        counts,
        Length::m(DX),
        LengthVec::m(0.0, 0.0, 0.0),
        inside,
        |_, out| label(out),
    );
    let stair = solved(
        CutSolid::new(&stair, &copper(), &walls, Temperature::kelvin(COLD))
            .unwrap()
            .secant_walls(),
    );
    Heated {
        cut: worst_node(&cut, counts, field),
        stair: worst_node(&stair, counts, field),
    }
}

/// A ball's shell of radii `r1` and `2 r1` cells generating heat evenly, both surfaces held at one
/// temperature: `T = −q r²/(6k) + A/r + B`, zero at both radii, which sends `4π (−q r1³/3 − kA)`
/// out through the bore — a share conservation does not decide, since only the total is the
/// source's. The worst node, and the bore's heat solved and read off the closed form's own field,
/// each as an error: cut, then as a staircase.
fn heated_shell(r1: f64, offset: DVec3) -> (Heated, [f64; 3]) {
    let walls = [
        Wall::Held(Temperature::kelvin(COLD)),
        Wall::Held(Temperature::kelvin(COLD)),
    ];
    let (solid, stair, _, _) = shell_solids(r1, offset, walls);
    let side = (4.0 * r1 + 3.0).ceil() as usize;
    let counts = (side, side, side);
    let c = (DVec3::splat(0.5 * side as f64) + offset) * DX;
    let k = copper().thermal.unwrap().conductivity.to_si();
    let (a1, a2) = (r1 * DX, 2.0 * r1 * DX);
    // Hottest where `dT/dr = 0`, `r³ = −3kA/q = 3 r1³` for `r2 = 2 r1`, and `T` there is
    // `(7/6 − 3^(2/3)/2) q r1²/k`, 0.127: sized so that is the rise. Sized as the ball, by `r2`,
    // its hottest point rose 0.19 of it.
    let cube_root = 3f64.cbrt();
    let q = RISE * k / ((7.0 / 6.0 - 0.5 * cube_root * cube_root) * a1 * a1);
    let watts = Power::from_si(q * 4.0 / 3.0 * PI * (a2 * a2 * a2 - a1 * a1 * a1));
    let a = q * (a1 * a1 - a2 * a2) / (6.0 * k * (1.0 / a1 - 1.0 / a2));
    let b = q * a1 * a1 / (6.0 * k) - a / a1;
    let field = move |p: DVec3| {
        let r = (p - c).length();
        COLD - q * r * r / (6.0 * k) + a / r + b
    };
    let exact = 4.0 * PI * (-q * a1 * a1 * a1 / 3.0 - k * a);
    let mut cut = solid.dissipating(watts, |_, _, _| true).unwrap();
    cut.set_field(|p| Temperature::kelvin(field(p.to_si())))
        .unwrap();
    let read = cut.heat_out_through(0).to_si() / exact - 1.0;
    cut.steady_state().unwrap();
    let mut stair = stair.dissipating(watts, |_, _, _| true).unwrap();
    stair.steady_state().unwrap();
    let bore = |s: &CutSolid| s.heat_out_through(0).to_si() / exact - 1.0;
    (
        Heated {
            cut: worst_node(&cut, counts, field),
            stair: worst_node(&stair, counts, field),
        },
        [bore(&cut), bore(&stair), read],
    )
}

/// **A ball and a rod generating heat evenly are nearer cut than as a staircase at every node,
/// and converge at second order**, against `q (R² − r²)/(6k)` and `/(4k)` at each node's own
/// point, over three placements. Measured, the worst node as a share of the rise: the ball 0.87% to
/// 1.36% at 3 cells and 0.133% to 0.141% at 9, against the staircase's 16% to 18% and 5.0% to 6.0%,
/// 12 to 44 times nearer; the rod 0.94% to 1.16% and 0.145% to 0.151% against 16% to 20% and 5.5%
/// to 6.8%, 16 to 45 times. Averaged over the placements, over the threefold cell the ball's fell
/// 7.95-fold and the rod's 7.05-fold: 9 is second order and 3 first.
///
/// At each node's point and not as a mean: the nodes' mean stood 8.1% above the closed form's at
/// three cells, nearly all of it `0.625/R²`, the gap between a quadratic at a cell's centre and its
/// mean over the cell — see [`CutSolid::temperature_at`].
#[test]
fn a_source_in_a_ball_and_a_rod_is_nearer_cut_at_every_node() {
    for (body, of) in [
        ("ball", heated_ball as fn(f64, DVec3) -> Heated),
        ("rod", heated_rod),
    ] {
        let mut mean = [0.0; 3];
        for (n, r) in [3.0, 6.0, 9.0].into_iter().enumerate() {
            for o in OFFSETS {
                let run = of(r, o);
                eprintln!("heated {body} r {r} {o:?}: {run:?}");
                assert!(
                    8.0 * run.cut < run.stair,
                    "heated {body} at {r} cells, {o:?}: {run:?}"
                );
                mean[n] += run.cut / OFFSETS.len() as f64;
            }
        }
        let ratio = mean[0] / mean[2];
        eprintln!("heated {body}, threefold: {ratio:.2}");
        assert!(
            ratio >= 6.0,
            "the heated {body}'s worst node fell {ratio}-fold over a threefold cell"
        );
    }
}

/// **A shell generating heat evenly, both surfaces held alike, is nearer cut at every node, and
/// the heat out through its bore converges at second order.** Over three placements at a bore of
/// 3 and 9 cells, measured: the worst node 8.1% to 8.6% and 1.5% to 1.8% of the rise, against the
/// staircase's 38% to 54% and 15% to 19% — 4.4 to 10.5 times nearer; it fell 4.9-fold on
/// average, between first order and second, its worst node beside the bore where `A/r` curves
/// most. The bore's heat, solved, fell 7.0-fold, 0.46% to 0.066% on average; read off the closed
/// form's own field, 9.4-fold.
///
/// Not the bore's heat against the staircase's: its errors cancel between its two surfaces by
/// the grid's luck, and on average it was as near as the cut at 6 and 9 cells, 0.17% and 0.060%,
/// and 0.024% at 4.5 cells placed once, where the cut was 0.33%.
#[test]
fn a_source_in_a_shell_is_nearer_cut_at_every_node() {
    let mean = |runs: &[(Heated, [f64; 3])], of: fn(&(Heated, [f64; 3])) -> f64| {
        runs.iter().map(|r| of(r).abs()).sum::<f64>() / runs.len() as f64
    };
    let at = |r1: f64| -> Vec<(Heated, [f64; 3])> {
        OFFSETS.iter().map(|o| heated_shell(r1, *o)).collect()
    };
    let (coarse, fine) = (at(3.0), at(9.0));
    for (r1, runs) in [(3.0, &coarse), (9.0, &fine)] {
        for (o, (run, bore)) in OFFSETS.iter().zip(runs.iter()) {
            eprintln!("heated shell r1 {r1} {o:?}: {run:?}, bore {bore:?}");
            assert!(
                3.0 * run.cut < run.stair,
                "heated shell at {r1} cells, {o:?}: {run:?}"
            );
        }
    }
    for (what, of, least) in [
        (
            "worst node",
            (|r: &(Heated, [f64; 3])| r.0.cut) as fn(&_) -> f64,
            4.0,
        ),
        ("bore, solved", |r| r.1[0], 5.0),
        ("bore, read", |r| r.1[2], 6.0),
    ] {
        let ratio = mean(&coarse, of) / mean(&fine, of);
        eprintln!("heated shell, threefold, {what}: {ratio:.2}");
        assert!(
            ratio >= least,
            "the heated shell's {what} fell {ratio}-fold over a threefold cell"
        );
    }
}

/// **Stepped as a domain under the conservation audit, a ball generating heat reaches the steady
/// state the solver finds**, and takes the same steps as [`CutSolid::step`], bit for bit. That
/// last says only that the schedule hands the domain each step whole and the domain adds nothing:
/// both sides run `CutSolid::step`. What checks the step is the steady state, which conjugate
/// gradients reach through a matrix and a right-hand side built apart from the step's flows. Measured:
/// 600 steps to 3.4e-11 of the rise, and the generated joules the watts times the time to 1.2e-14.
#[test]
fn a_source_stepped_as_a_domain_reaches_its_steady_state() {
    let r: f64 = 3.0;
    let side = (2.0 * r + 3.0).ceil() as usize;
    let centre = DVec3::splat(0.5 * side as f64) + OFFSETS[0];
    let k = copper().thermal.unwrap().conductivity.to_si();
    let big = r * DX;
    let q = 6.0 * k * RISE / (big * big);
    let watts = Power::from_si(q * 4.0 / 3.0 * PI * big * big * big);
    let ball = Primitive::sphere(Length::m(big))
        .unwrap()
        .at(LengthVec::from_si(centre * DX))
        .unwrap();
    let counts = (side, side, side);
    let cut = CutCells::onto(
        &ball.mesh(sides(r)).unwrap(),
        LengthVec::m(0.0, 0.0, 0.0),
        counts,
        Length::m(DX),
    )
    .unwrap();
    let solid = CutSolid::new(
        &from_cut(&cut),
        &copper(),
        &[Wall::Held(Temperature::kelvin(COLD))],
        Temperature::kelvin(COLD),
    )
    .unwrap()
    .dissipating(watts, |_, _, _| true)
    .unwrap()
    .named("ball");
    let mut steady = solid.clone();
    steady.steady_state().unwrap();
    let mut alone = solid.clone();
    let gap = |m: &CutSolid| {
        let mut g = 0.0;
        for k in 0..side {
            for j in 0..side {
                for i in 0..side {
                    if let (Some(x), Some(y)) =
                        (m.temperature_at(i, j, k), steady.temperature_at(i, j, k))
                    {
                        g = worst([g, (x.to_si() - y.to_si()) / RISE]);
                    }
                }
            }
        }
        g
    };
    let start = gap(&solid);
    assert!(
        start > 0.5,
        "starting {start} of the rise from the steady state"
    );
    let dt = solid.stable_step();
    let mut world = Simulation::new(Schedule::Multirate).with(solid);
    let mut steps = 0;
    let reached = loop {
        world
            .advance(dt)
            .unwrap_or_else(|v| panic!("step {steps}: {v}"));
        alone.step(dt).unwrap();
        steps += 1;
        if steps % 100 == 0 {
            let g = gap(world.domain_as::<CutSolid>("ball").unwrap());
            if g.is_nan() || g < 1e-10 || steps >= 10_000 {
                break g;
            }
        }
    };
    let ball = world.domain_as::<CutSolid>("ball").unwrap();
    let made = ball.generated_energy().to_si() / (watts.to_si() * dt.to_si() * steps as f64) - 1.0;
    eprintln!("heated ball as a domain: {steps} steps, gap {reached:.3e}, generated {made:+.3e}");
    assert!(
        reached < 1e-10,
        "after {steps} steps, {reached:e} of the rise from the steady state"
    );
    assert!(
        made.abs() < 1e-12,
        "generated {made:e} off the watts times the time"
    );
    for k in 0..side {
        for j in 0..side {
            for i in 0..side {
                assert_eq!(
                    ball.temperature_at(i, j, k).map(|t| t.to_si().to_bits()),
                    alone.temperature_at(i, j, k).map(|t| t.to_si().to_bits()),
                    "cell ({i}, {j}, {k}) stepped as a domain and alone"
                );
            }
        }
    }
}

/// The emissivity the radiating bodies here have, and the conductivity: low, so the surface is
/// hundreds of kelvin above the room and the loss far from linear in it.
const EMISSIVITY: f64 = 0.9;
const POOR: f64 = 1.0;

fn poor_conductor() -> Substance {
    let mut s = copper();
    s.thermal.as_mut().unwrap().conductivity = ThermalConductivity::w_per_m_k(POOR);
    s
}

/// A surface that only radiates.
fn radiating() -> Wall {
    Wall::Film {
        ambient: Temperature::kelvin(COLD),
        w_per_m2_k: 0.0,
        emissivity: EMISSIVITY,
    }
}

/// A surface that only convects, by `h`.
fn convecting(h: f64) -> Wall {
    Wall::Film {
        ambient: Temperature::kelvin(COLD),
        w_per_m2_k: h,
        emissivity: 0.0,
    }
}

/// The radius of a ball losing through a film, m: one ball, refined. A film's balance is not the
/// same at every size — `hR/k` grows with `R` — so a ball grown with its cells, as the held ones
/// are, would mix a change of problem into the convergence.
const BALL: f64 = 9e-3;

/// The cells a grid takes along each side to hold a ball of `r` cells with room around it.
fn side_for(r: f64) -> usize {
    (2.0 * r + 3.0).ceil() as usize
}

/// A ball [`BALL`] in radius and `r` cells across its radius, generating heat evenly, losing it
/// through `wall` alone, which either only radiates or only convects: the surface is where
/// `qR/3 = εσ(T_s⁴ − T∞⁴)`, or `h(T_s − T∞)`, and the inside `q (R² − r²)/(6k)` above it, the
/// source sized so that is [`RISE`]. With the solid that solved it, cut and not yet solved, for a
/// test that steps it.
fn ball_losing(r: f64, offset: DVec3, wall: Wall) -> (Heated, CutSolid) {
    let side = side_for(r);
    let centre = DVec3::splat(0.5 * side as f64) + offset;
    let big = BALL;
    let dx = big / r;
    let q = 6.0 * POOR * RISE / (big * big);
    let watts = Power::from_si(q * 4.0 / 3.0 * PI * big * big * big);
    let flux = q * big / 3.0;
    let surface = match wall {
        Wall::Film {
            w_per_m2_k: 0.0,
            emissivity,
            ..
        } => {
            let er = emissivity * STEFAN_BOLTZMANN.to_si();
            (flux / er + COLD * COLD * COLD * COLD).sqrt().sqrt()
        }
        Wall::Film {
            w_per_m2_k,
            emissivity: 0.0,
            ..
        } => COLD + flux / w_per_m2_k,
        _ => unreachable!("a ball here only radiates or only convects"),
    };
    let c = centre * dx;
    let field = |p: DVec3| surface + q * (big * big - (p - c).length_squared()) / (6.0 * POOR);
    let walls = [wall];
    let ball = Primitive::sphere(Length::m(big))
        .unwrap()
        .at(LengthVec::from_si(c))
        .unwrap();
    let counts = (side, side, side);
    let cut = CutCells::onto(
        &ball.mesh(sides(r)).unwrap(),
        LengthVec::m(0.0, 0.0, 0.0),
        counts,
        Length::m(dx),
    )
    .unwrap();
    let solved = |solid: CutSolid| {
        let mut solid = solid.dissipating(watts, |_, _, _| true).unwrap();
        solid.steady_state().unwrap();
        solid
    };
    let start = || Temperature::kelvin(COLD);
    let unsolved = CutSolid::new(&from_cut(&cut), &poor_conductor(), &walls, start()).unwrap();
    let cut = solved(unsolved.clone());
    let inside = |i: usize, j: usize, k: usize| {
        (DVec3::new(i as f64, j as f64, k as f64) + 0.5 - centre).length() < r
    };
    let stair = CutGeometry::staircase(
        counts,
        Length::m(dx),
        LengthVec::m(0.0, 0.0, 0.0),
        inside,
        |_, _| 0,
    );
    let stair = solved(
        CutSolid::new(&stair, &poor_conductor(), &walls, start())
            .unwrap()
            .secant_walls(),
    );
    (
        Heated {
            cut: worst_node(&cut, counts, field),
            stair: worst_node(&stair, counts, field),
        },
        unsolved.dissipating(watts, |_, _, _| true).unwrap(),
    )
}

/// Every node of a ball losing through `wall`, over three placements at 3, 6 and 9 cells: each
/// `nearer` times nearer than the staircase's, and the worst node falling at least `falls`-fold
/// on average over the threefold cell.
fn ball_converges(what: &str, wall: Wall, nearer: f64, falls: f64) {
    let mut mean = [0.0; 3];
    for (n, r) in [3.0, 6.0, 9.0].into_iter().enumerate() {
        for o in OFFSETS {
            let (run, _) = ball_losing(r, o, wall);
            eprintln!("{what} ball r {r} {o:?}: {run:?}");
            assert!(
                nearer * run.cut < run.stair,
                "{what} ball at {r} cells, {o:?}: {run:?}"
            );
            mean[n] += run.cut / OFFSETS.len() as f64;
        }
    }
    let ratio = mean[0] / mean[2];
    eprintln!("{what} ball, threefold: {ratio:.2}, means {mean:?}");
    assert!(
        ratio >= falls,
        "the {what} ball's worst node fell {ratio}-fold over a threefold cell"
    );
}

/// **A ball generating heat that only radiates is nearer cut at every node, and converges.**
/// Its surface at 816 K in a room at 300, where `εσT³` is twenty times what it is at the room,
/// so the loss is far from linear in the surface. Measured, the worst node 1.15% to 1.32% of the
/// rise at 3 cells and 0.17% to 0.20% at 9, falling 6.52-fold — the heated ball's held surface
/// gave 7.95 — against the staircase's 88% to 117%, whose surface is 3/2 of the ball's and sheds
/// the watts nearer the room: 79 times nearer at the least, at 3 cells, and 511 at 9.
/// The fold is held to 5.5, between first order's 3 and second's 9.
#[test]
fn a_radiating_ball_is_nearer_cut_at_every_node() {
    ball_converges("radiating", radiating(), 50.0, 5.5);
}

/// **A ball losing to a weak film settles in every placement, and converges.** `hR/k` is 0.27,
/// so the surface stands 7.4 times the inside's rise above the room. The steady state of this one
/// is what found `CutSolid::stiffening`: four placements of nine did not settle in the rounds
/// allowed without it. Measured, the worst node 1.32% to 1.48% of the rise at 3 cells and 0.20%
/// to 0.24% at 9, 6.42-fold, against the staircase's 261% to 306%: 187 times nearer at the least.
/// Grown with its cells instead, as the held balls are, it fell 8.26-fold, a third of it the
/// change of `hR/k`.
#[test]
fn a_ball_losing_to_a_weak_film_settles_in_every_placement() {
    ball_converges("convecting", convecting(30.0), 100.0, 5.5);
}

/// **A radiating cell stepped at the limit never passes the room**, from 3000 K in a room at 300,
/// from 30 K in a room at 3000, and from 3000 K with a film beside the radiation. The limit is
/// what keeps a node between its walls' temperatures, and a radiating wall's conductance at the
/// surface is its secant, which the tangent at the hotter of the node and the room bounds: each
/// step takes the cell nearer the room and not past it. A copper cell, so the wall's conduction
/// is 260 times the tangent at 3000 K and the limit is the tangent's. Read at the room when the
/// cell is the hotter, or at the cell when the room is, the tangent is a thousand times too
/// small; and near the room radiation's tangent is under a thousandth of the film's, so a
/// tangent without the film is a limit a thousand times too long.
/// Measured, within a microkelvin of the room at steps 12, 8 and 4.
#[test]
fn a_radiating_cell_stepped_at_the_limit_never_passes_the_room() {
    let one = CutGeometry::staircase(
        (1, 1, 1),
        Length::m(DX),
        LengthVec::m(0.0, 0.0, 0.0),
        |_, _, _| true,
        |_, _| 0,
    );
    // From, room, film: hot in a cool room; cold in a hot one, where the tangent must be read at
    // the room and not at the cell; and with a film beside the radiation, which the tangent must
    // carry too — near the room it is nearly all of it.
    for (from, room, h) in [
        (3000.0, COLD, 0.0),
        (30.0, 3000.0, 0.0),
        (3000.0, COLD, 5000.0),
    ] {
        let black = Wall::Film {
            ambient: Temperature::kelvin(room),
            w_per_m2_k: h,
            emissivity: 1.0,
        };
        let mut cell = CutSolid::new(&one, &copper(), &[black], Temperature::kelvin(from)).unwrap();
        let mut last: f64 = from;
        let mut within = None;
        for step in 1..=40 {
            let dt = cell.stable_step();
            cell.step(dt).unwrap();
            let t = cell.peak_temperature().to_si();
            // Between where it was and the room, whichever side the room is on.
            let between =
                (t - room) * (last - room) >= 0.0 && (t - room).abs() <= (last - room).abs();
            assert!(
                between,
                "from {from} K in a room at {room} K under {h} W/m²K, step {step} of {:e} s took \
                 the cell from {last} K to {t} K",
                dt.to_si()
            );
            if within.is_none() && (t - room).abs() < 1e-6 {
                within = Some(step);
            }
            last = t;
        }
        eprintln!("radiating cell from {from} K, room {room} K, film {h}: within a microkelvin at step {within:?}");
        assert!(within.is_some(), "{last} K after 40 steps");
    }
}

/// **Stepped as a domain under the conservation audit, a radiating ball reaches the steady state
/// the solver finds**, each step the limit at the temperatures it starts from, and radiates
/// what it makes. The steady state is Newton's on the walls and the steps are explicit, so the
/// two meet only if both read the surface alike — through the same `radiated_into`, so this says
/// nothing of whether it is right, which the closed form above does. The audit's books balance
/// by construction: what a step moves and what it counts lost come from one set of flows.
/// Measured: 600 steps over 2908 s to 1.0e-10 of the rise, the watts radiated to 3.6e-11; held to
/// 1e-9, since the steady state stops at a move of `1e-11` of 1000 K, `1e-10` of the rise.
#[test]
fn a_radiating_ball_stepped_as_a_domain_reaches_its_steady_state() {
    let (_, solid) = ball_losing(3.0, OFFSETS[0], radiating());
    let solid = solid.named("ball");
    let mut steady = solid.clone();
    steady.steady_state().unwrap();
    let side = side_for(3.0);
    let gap = |m: &CutSolid| {
        let mut g = 0.0;
        for k in 0..side {
            for j in 0..side {
                for i in 0..side {
                    if let (Some(x), Some(y)) =
                        (m.temperature_at(i, j, k), steady.temperature_at(i, j, k))
                    {
                        g = worst([g, (x.to_si() - y.to_si()) / RISE]);
                    }
                }
            }
        }
        g
    };
    let start = gap(&solid);
    assert!(
        start > 5.0,
        "starting {start} of the rise from the steady state"
    );
    let watts = solid.generated_power().to_si();
    let mut world = Simulation::new(Schedule::Multirate).with(solid);
    let mut steps = 0;
    let mut time = 0.0;
    let reached = loop {
        let dt = world.domain_as::<CutSolid>("ball").unwrap().stable_step();
        world
            .advance(dt)
            .unwrap_or_else(|v| panic!("step {steps}: {v}"));
        time += dt.to_si();
        steps += 1;
        if steps % 100 == 0 {
            let g = gap(world.domain_as::<CutSolid>("ball").unwrap());
            if g.is_nan() || g < 1e-9 || steps >= 100_000 {
                break g;
            }
        }
    };
    let ball = world.domain_as::<CutSolid>("ball").unwrap();
    let out = ball.heat_out_through(0).to_si() / watts - 1.0;
    eprintln!(
        "radiating ball as a domain: {steps} steps over {time:.1} s, gap {reached:.3e}, \
         radiated {out:+.3e} off the watts"
    );
    // The loop leaves at this or at 100 000 steps, so what this asserts is that it got here.
    assert!(
        reached < 1e-9,
        "after {steps} steps, {reached:e} of the rise from the steady state"
    );
    assert!(out.abs() < 1e-8, "radiating {out:e} off the watts it makes");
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
    let (solid, _, exact, _) = shell_solids(3.0, OFFSETS[0], held());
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

/// **A cut solid's field is its nodes over their cells**, on a grid whose corner is off the
/// origin, so a field that read a place against the wrong corner reads the wrong cell.
///
/// A ball of three cells, a linear field put on its nodes: every cell's samples, at its centre and
/// at two other places in it, are its node's temperature exactly, a merged cell's its host's;
/// every empty cell's are `NaN`; and the gradient at each node with a fit is the field's, which a
/// fit through a linear field is to rounding. Then solved with a source, and the hottest sample on
/// the field's own grid is the peak reading, to the bit.
#[test]
fn a_cut_solids_field_is_its_nodes_over_their_cells() {
    let corner = DVec3::new(-0.0123, 0.0047, 0.031);
    let dx = 1e-3;
    let side = side_for(3.0);
    let counts = (side, side, side);
    let centre = corner + (DVec3::splat(0.5 * side as f64) + OFFSETS[0]) * dx;
    let ball = Primitive::sphere(Length::m(3.0 * dx))
        .unwrap()
        .at(LengthVec::from_si(centre))
        .unwrap();
    let cut = CutCells::onto(
        &ball.mesh(sides(3.0)).unwrap(),
        LengthVec::from_si(corner),
        counts,
        Length::m(dx),
    )
    .unwrap();
    let start = Temperature::kelvin(COLD);
    let film = [convecting(30.0)];
    let mut solid = CutSolid::new(&from_cut(&cut), &poor_conductor(), &film, start).unwrap();
    assert!(
        solid.merged() > 0,
        "no cell is merged, so a host is never read"
    );
    let slope = DVec3::new(1000.0, -2000.0, 500.0);
    let linear = |p: DVec3| COLD + slope.dot(p - corner);
    solid
        .set_field(|p| Temperature::kelvin(linear(p.to_si())))
        .unwrap();

    let field: &dyn ScalarField = solid.as_field().expect("a cut solid is a field");
    assert_eq!(field.unit(), "K");
    assert_eq!(field.lattice(), Lattice::Centred);
    let now = Time::from_si(0.0);
    let (mut held, mut empty, mut hosted, mut fitted) = (0, 0, 0, 0);
    for k in 0..side {
        for j in 0..side {
            for i in 0..side {
                let low = corner + DVec3::new(i as f64, j as f64, k as f64) * dx;
                let places =
                    [0.5, 0.01, 0.99].map(|f| LengthVec::from_si(low + DVec3::splat(f * dx)));
                let node = solid.temperature_at(i, j, k);
                for p in places {
                    let got = field.at(p, now);
                    match node {
                        Some(t) => assert!(
                            got == t.to_si(),
                            "cell ({i}, {j}, {k}) sampled {got} K for its node's {} K",
                            t.to_si()
                        ),
                        None => assert!(got.is_nan(), "empty cell ({i}, {j}, {k}) sampled {got}"),
                    }
                }
                let Some(point) = solid.point_at(i, j, k) else {
                    empty += 1;
                    continue;
                };
                held += 1;
                let own = cut.solid_centroid(i, j, k).expect("a held cell holds some");
                // A cell merged into another, or one hosting some, reads a node centred off its
                // own solid.
                if (point.to_si() - own.to_si()).length() > 1e-12 {
                    hosted += 1;
                }
                let g = field.gradient(places[0], now, Length::m(dx));
                if g.is_nan() {
                    continue;
                }
                fitted += 1;
                assert!(
                    (g - slope).length() <= 1e-9 * slope.length(),
                    "cell ({i}, {j}, {k}): a gradient of {g:?} for {slope:?}"
                );
            }
        }
    }
    eprintln!(
        "{held} cells held, {} merged, {hosted} read off a node centred off their own solid, \
         {empty} empty, {fitted} fitted",
        solid.merged()
    );
    assert!(held > 0 && empty > 0 && hosted >= solid.merged() && fitted > 0);
    let nowhere = LengthVec::from_si(DVec3::new(f64::NAN, 0.0, 0.0));
    assert!(
        field.at(nowhere, now).is_nan(),
        "a place that is not one was read"
    );
    let middle = LengthVec::from_si(centre);
    let h = Length::m(dx);
    assert!(
        field.laplacian(middle, now, h).is_nan(),
        "a Laplacian was offered"
    );
    let dt = Time::from_si(1.0);
    assert!(field.rate(middle, now, dt).is_nan(), "a rate was offered");

    let mut solid = solid
        .dissipating(Power::from_si(0.05), |_, _, _| true)
        .unwrap();
    solid.steady_state().unwrap();
    let field = solid.as_field().unwrap();
    let mut hottest = f64::NEG_INFINITY;
    for k in 0..side {
        for j in 0..side {
            for i in 0..side {
                let p = corner + (DVec3::new(i as f64, j as f64, k as f64) + 0.5) * dx;
                let v = field.at(LengthVec::from_si(p), now);
                if v > hottest {
                    hottest = v;
                }
            }
        }
    }
    let peak = solid.peak_temperature().to_si();
    assert!(
        peak > COLD + 1.0,
        "the source warmed it by {} K",
        peak - COLD
    );
    assert!(
        hottest == peak,
        "the hottest sample is {hottest} K, the peak {peak} K"
    );
}

/// A ball three cells in radius off the grid's corner, cut, under `walls`.
fn small_ball(walls: &[Wall]) -> (CutSolid, usize) {
    let side = side_for(3.0);
    let centre = (DVec3::splat(0.5 * side as f64) + OFFSETS[1]) * DX;
    let ball = Primitive::sphere(Length::m(3.0 * DX))
        .unwrap()
        .at(LengthVec::from_si(centre))
        .unwrap();
    let cut = CutCells::onto(
        &ball.mesh(sides(3.0)).unwrap(),
        LengthVec::m(0.0, 0.0, 0.0),
        (side, side, side),
        Length::m(DX),
    )
    .unwrap();
    let start = Temperature::kelvin(COLD);
    let solid = CutSolid::new(&from_cut(&cut), &poor_conductor(), walls, start).unwrap();
    (solid, side)
}

/// Every held cell's temperature, in the grid's order.
fn held_temperatures(solid: &CutSolid, side: usize) -> Vec<f64> {
    let mut out = Vec::new();
    for k in 0..side {
        for j in 0..side {
            for i in 0..side {
                if let Some(t) = solid.temperature_at(i, j, k) {
                    out.push(t.to_si());
                }
            }
        }
    }
    out
}

#[test]
fn a_cut_solid_settles_where_its_steady_state_is_and_says_how_far() {
    let (solid, side) = small_ball(&[convecting(30.0)]);
    let mut solid = solid
        .dissipating(Power::from_si(0.05), |_, _, _| true)
        .unwrap();
    let mut asked = solid.clone();
    asked.steady_state().unwrap();

    let moved = solid.settle().unwrap();
    let there = held_temperatures(&solid, side);
    assert!(
        !there.is_empty() && there == held_temperatures(&asked, side),
        "settling left the solid somewhere its steady state is not"
    );
    // Every node started at the room and a source warms every one, so the largest move is the
    // peak's rise.
    let peak = solid.peak_temperature().to_si();
    assert!(
        peak > COLD + 1.0 && moved == peak - COLD,
        "settled {moved} K, the peak rising {} K",
        peak - COLD
    );

    let again = solid.settle().unwrap();
    eprintln!(
        "settled {moved} K, then {again} K, {:e} of the rise",
        again / moved
    );
    // What a solve stops at: its rounds end when they move by `1e-11` of the temperatures, so one
    // started where the last stopped moves by about that. Measured 4.3e-10 K at 315 K, a seventh
    // of it.
    assert!(
        again <= 1e-11 * peak,
        "a settled solid moved {again} K, past the solve's own stop at {} K",
        1e-11 * peak
    );

    // Insulated all round, the source's heat has nowhere to go and no steady state exists: refused,
    // and the temperatures are the ones it had.
    let (solid, side) = small_ball(&[Wall::Insulated]);
    let mut solid = solid
        .dissipating(Power::from_si(0.05), |_, _, _| true)
        .unwrap();
    solid.step(solid.stable_step()).unwrap();
    let before = held_temperatures(&solid, side);
    assert!(
        before.iter().any(|t| *t != COLD),
        "the step warmed nothing, so a refusal that reset it would not show"
    );
    let refused = solid.settle();
    assert!(refused.is_err(), "settled with nowhere for heat to go");
    assert!(
        held_temperatures(&solid, side) == before,
        "a refused settle moved the temperatures"
    );
}
