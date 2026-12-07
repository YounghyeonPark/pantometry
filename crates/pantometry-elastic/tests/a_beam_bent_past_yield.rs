//! A beam of a J2 metal bent past yield by a turned end, against the two closed forms pure bending
//! has in three dimensions: the elastic moment `E I κ`, and the limit moment `M_p = σy W D² / 4`,
//! one and a half times the moment at first yield.
//!
//! # The rig
//!
//! A prism of square section `D`, one element long, on a roller at `x = 0` and turned about `z` at
//! `x = L` by [`Block::turn`]. Both ends hold only the axial component, so the sides are free and
//! nothing stops the section changing shape: Saint-Venant's pure bending, a uniform curvature
//! `κ = angle / L` and no shear. Half the width is modelled, on a roller at `z = 0` — the section's
//! plane of symmetry — and one node on the neutral axis is pinned against sliding in `y`. Every
//! element is the same as the one beside it along `x`, so one is enough; the depth is `n` elements
//! and the neutral axis is on an element boundary.
//!
//! # What is exact and what is not
//!
//! Elastically the stress is `σxx = E κ y` and nothing else, exactly, so `M = E I κ`. At the limit
//! the moment is `σy W D² / 4` exactly as well, by both bounds of limit analysis: `σxx = ±σy` and
//! nothing else is in equilibrium and on the yield surface, a lower bound; and a flow `ε̇xx = κ̇ y`,
//! `ε̇yy = ε̇zz = −κ̇ y / 2` is compatible — linear in `y` — and dissipates `σy |κ̇ y|` a volume,
//! which is the same moment, an upper bound. Between the two the beam-theory curve
//! `M_y (3/2 − (κ_y/κ)² / 2)` is **not** exact in three dimensions: a fibre that has flowed narrows
//! by an amount that is not linear in its height, the section cannot take that shape without stress
//! in its own plane, and so the curve is printed here and not held to anything. That is for
//! `ν ≠ ½`: at ½ the core narrows as the flow does, the kink goes, and the curve is exact.

use pantometry_elastic::{Axis, Block, Elastic, Face, Yield};
use pantometry_units::{Density, Length, Pressure};

const E: f64 = 200e9;
const NU: f64 = 0.3;
const SY: f64 = 250e6;
/// The section's depth and width.
const D: f64 = 8e-3;
const TOL: f64 = 1e-10;

/// The moment at first yield, `σy W D² / 6`.
fn first_yield_moment() -> f64 {
    SY * D * D * D / 6.0
}

/// The curvature at first yield, where the outer fibre's strain is `σy / E`.
fn first_yield_curvature() -> f64 {
    2.0 * SY / (E * D)
}

/// A beam `n` elements deep, its material flowing past `σy` with hardening `hardening`, on its
/// rollers and its pin and not yet turned.
fn beam(n: usize, hardening: f64) -> Block {
    let steel = Elastic::new(Pressure::from_si(E), NU, Density::from_si(7850.0)).expect("steel");
    let mut b = Block::new("beam", (1, n, n / 2), Length::from_si(D / n as f64), steel);
    let metal = Yield::new(Pressure::from_si(SY), Pressure::from_si(hardening)).expect("a yield");
    assert!(b.set_yield(steel, metal));
    b.roller(Face::XLow);
    b.roller(Face::ZLow);
    b.pin(0, n / 2, 0);
    b
}

/// Turn the end to curvature `kappa`, solve, and read the whole section's moment: twice the half
/// that is modelled.
fn bend(b: &mut Block, kappa: f64) -> f64 {
    let length = b.cell().to_si() * b.elements().0 as f64;
    assert!(b.turn(Face::XHigh, Axis::Z, kappa * length));
    assert!(
        b.solve_within(TOL, 4096),
        "curvature {kappa:.4e}: residual {:.3e} after {} passes",
        b.residual(),
        b.iterations()
    );
    2.0 * b.moment(Face::XHigh).z
}

/// **Elastic bending is `E I κ`, to within the element's `h²`.**
///
/// A trilinear element cannot represent the quadratic sag of a bent beam, so it bends with a little
/// shear that is not there and is stiffer for it, by an amount that is second order in the cell:
/// measured, `M / (E I κ) − 1` is `6.73e-3`, `1.94e-3`, `5.06e-4` and `1.28e-4` at `n` of 4, 8, 16
/// and 32. The rate is two with an `h⁴` term behind it, so it approaches two from below, the
/// shortfall shrinking by about four a mesh — `0.203`, `0.063`, `0.019` measured. The line is drawn
/// at the last shortfall under `0.03` and every one at least three times the next.
///
/// And the rig is what it says: the end carries a couple and no force, and the turned face takes
/// the sign the right hand gives it.
#[test]
fn a_turned_end_bends_a_beam_by_e_i_kappa() {
    let kappa = 0.5 * first_yield_curvature();
    let inertia = D * D * D * D / 12.0;
    let errors: Vec<f64> = [4usize, 8, 16, 32]
        .iter()
        .map(|&n| {
            let mut b = beam(n, 0.0);
            let m = bend(&mut b, kappa);
            assert_eq!(
                b.iterations(),
                1,
                "n {n}: half of first yield does not flow"
            );
            assert!(
                m > 0.0,
                "n {n}: a right-handed turn about z pushes the high face's top in and takes a \
                 positive couple, {m:.6e} N m"
            );
            // No net force to the solve's own tolerance, on the scale of the fibre forces the
            // couple is made of: measured `8.3e-10` N at `n = 4` against `m / D` of `1.3e3` N.
            let force = b.reaction(Face::XHigh).x;
            assert!(
                force.abs() <= TOL * m.abs() / D,
                "n {n}: the turned end carries no net force, {force:.3e} N"
            );
            let error = m / (E * inertia * kappa) - 1.0;
            println!("  n {n:2}: M / (E I kappa) - 1 = {error:+.6e}");
            error
        })
        .collect();
    let shortfalls: Vec<f64> = errors
        .windows(2)
        .map(|pair| {
            let rate = (pair[0] / pair[1]).log2();
            println!("    rate {rate:.6}");
            2.0 - rate
        })
        .collect();
    for pair in shortfalls.windows(2) {
        assert!(
            pair[0] > 0.0 && pair[0] >= 3.0 * pair[1],
            "the rate approaches two from below: shortfalls {shortfalls:?}"
        );
    }
    let last = shortfalls[shortfalls.len() - 1];
    assert!(
        last > 0.0 && last < 0.03,
        "converges at h^2: {shortfalls:?}"
    );
}

/// **Bent far past yield, a beam carries one and a half times its first-yield moment.**
///
/// Each mesh is bent to `κ_y`, then twice that, and so on to `128 κ_y`, where the elastic core is
/// a hundred-and-twenty-eighth of the depth. Measured at `128 κ_y`, `M / M_y − 3/2` is `4.73e-2`,
/// `1.45e-2` and `4.32e-3` at `n` of 4, 8 and 16, and times `n²` that is `0.757`, `0.931` and
/// `1.105` — growing by `0.174` a mesh, and from `0.583` at `n = 2` by the same. The error is
/// `(A + B log₂ n) / n²`.
///
/// The logarithm is the neutral axis. The flow a beam takes at its limit narrows each fibre in
/// proportion to its height and sags it along its length, and a trilinear element follows neither:
/// across a row `j` rows from the axis the flow it cannot follow is `1/j` of the flow it can. A
/// displacement model dissipates more than the true flow, never less — it is an upper bound — and
/// the excess is second order in what it misses: `σy / j²` over a row of area `h` at a lever of
/// `j h`, so `σy h² / j` a row and `σy h² log n` summed, and positive, as every mesh measures.
///
/// So the limit is the three-term fit `M∞ + (A + B log₂ n) / n²` through 4, 8 and 16, and it is a
/// closed form's: `3/2`, by limit analysis. It was `1.5 − 5.8e-6`. The line at `2e-5` is the sum of
/// what is left out:
///
/// - **The curvature.** The fit is `0.111 M₄ − 0.889 M₈ + 1.778 M₁₆`, so the finest mesh's distance
///   from its own limit counts nearly twice. The last doubling, `64` to `128 κ_y`, moved the moment
///   by `8.7e-8`, `1.8e-6` and `8.3e-6` of itself at 4, 8 and 16, each doubling about a fifth of the
///   one before, so what remains past `128` is under a third of the last. That last is held here to
///   `1e-5` of the moment, which leaves at most `5e-6` of `M_y` at 16 and as much at 8: `1.3e-5`
///   through the weights.
/// - **The next term.** The same fit through 2, 4 and 8 misses by `+2.26e-5`, and a term at least
///   second order shrinks it by `16` over the two meshes it moves: `1.4e-6`.
///
/// A plain `h²` extrapolation from 8 and 16 misses by `9e-4`, so the logarithm is not decoration;
/// and the model is checked where it was not fitted — the coarsest mesh, `n = 2`, a single element
/// each side of the axis, is predicted to `2.6e-4` of `M_y`, `0.18 %` of its own error. A shape the
/// three terms do not span would leave more there than at the meshes it was fitted through; the
/// line is at twice what was measured.
#[test]
fn a_beam_bent_far_past_yield_carries_its_limit_moment() {
    let my = first_yield_moment();
    let ky = first_yield_curvature();
    let limit_of = |n: usize| -> f64 {
        let mut b = beam(n, 0.0);
        let mut before = 0.0;
        let mut last = 0.0;
        for doubling in 0..8 {
            let ratio = f64::from(1u32 << doubling);
            let m = bend(&mut b, ratio * ky) / my;
            let theory = 1.5 - 0.5 / (ratio * ratio);
            println!(
                "  n {n:2} kappa/ky {ratio:5}: M/My {m:.9}, beam theory {theory:.6}, {} passes",
                b.iterations()
            );
            // Never less, to within what a solve to TOL can tell apart.
            assert!(
                m >= last - TOL * m,
                "n {n}: bending further never carries less, {last:.9} then {m:.9}"
            );
            before = last;
            last = m;
        }
        assert!(
            (last - before).abs() <= 1e-5 * last,
            "n {n}: the moment has stopped moving, {before:.9} then {last:.9}"
        );
        last
    };
    let meshes = [4usize, 8, 16];
    let rows: Vec<[f64; 4]> = meshes
        .iter()
        .map(|&n| {
            let m = limit_of(n);
            let n = n as f64;
            [1.0, 1.0 / (n * n), n.log2() / (n * n), m]
        })
        .collect();
    // M(n) = M∞ + (A + B log₂ n) / n², solved through the three meshes.
    let [limit, a, b] = solve3(&rows);
    println!("  extrapolated M_p / M_y = {limit:.9}; A {a:.6}, B {b:.6}");
    assert!(
        (limit - 1.5).abs() <= 2e-5,
        "the limit moment is 3/2 of first yield: {limit:.9}"
    );
    let coarse = limit_of(2);
    let predicted = limit + (a + b * 1.0) / 4.0;
    println!("  n 2: {coarse:.9}, the fit says {predicted:.9}");
    assert!(
        (coarse - predicted).abs() <= 5e-4,
        "the error's shape holds at the coarsest mesh: {coarse:.9} against {predicted:.9}"
    );
}

/// The three unknowns of three equations `row[0..3] · x = row[3]`, by Cramer's rule.
fn solve3(rows: &[[f64; 4]]) -> [f64; 3] {
    let det = |c: [usize; 3]| -> f64 {
        let m = |r: usize, k: usize| rows[r][c[k]];
        m(0, 0) * (m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1))
            - m(0, 1) * (m(1, 0) * m(2, 2) - m(1, 2) * m(2, 0))
            + m(0, 2) * (m(1, 0) * m(2, 1) - m(1, 1) * m(2, 0))
    };
    let whole = det([0, 1, 2]);
    [
        det([3, 1, 2]) / whole,
        det([0, 3, 2]) / whole,
        det([0, 1, 3]) / whole,
    ]
}

/// **A turn about a face's own normal is a twist, and is refused** — the face held as it was, which
/// a solve made after shows: the refused turn left nothing behind for it to find.
#[test]
fn a_turn_about_the_faces_own_normal_is_refused() {
    let mut b = beam(4, 0.0);
    let kappa = 0.5 * first_yield_curvature();
    let m = bend(&mut b, kappa);
    assert!(!b.turn(Face::XHigh, Axis::X, 1.0));
    assert!(b.converged(), "a refused turn changes nothing");
    assert_eq!(2.0 * b.moment(Face::XHigh).z, m);
    // Ask for a solve anyway — a roller already there, held again — and the face is still turned.
    b.roller(Face::ZLow);
    assert!(b.solve_within(TOL, 4096));
    let again = 2.0 * b.moment(Face::XHigh).z;
    assert!(
        (again - m).abs() <= 1e-8 * m.abs(),
        "the turn survives a refused one: {m:.12e} then {again:.12e}"
    );
}

/// **Every face turns about either axis in its plane, as the doc's own formula says, and about its
/// normal it does not.**
///
/// The beam above only ever turns its `x`-high face about `z`. Here each of the six faces is turned
/// about each of the three axes on an unequal block with its opposite face clamped, and every node
/// of the turned face is read back: its normal displacement is `n · (θ a × (r − c))` with `c` the
/// face's centre, written out below component by component rather than through a cross product, and
/// the other two components are whatever the solve made them.
#[test]
fn every_face_turns_about_the_axes_in_its_plane() {
    let steel = Elastic::new(Pressure::from_si(E), NU, Density::from_si(7850.0)).expect("steel");
    let cell = 1e-3;
    let counts = (2usize, 3, 4);
    let centre = [
        counts.0 as f64 * cell / 2.0,
        counts.1 as f64 * cell / 2.0,
        counts.2 as f64 * cell / 2.0,
    ];
    let theta = 1e-4;
    let faces = [
        (Face::XLow, Face::XHigh),
        (Face::XHigh, Face::XLow),
        (Face::YLow, Face::YHigh),
        (Face::YHigh, Face::YLow),
        (Face::ZLow, Face::ZHigh),
        (Face::ZHigh, Face::ZLow),
    ];
    let mut turned = 0;
    for (face, opposite) in faces {
        for about in Axis::ALL {
            let mut b = Block::new("turned", counts, Length::from_si(cell), steel);
            b.clamp(opposite);
            let normal = face.axis();
            if about.index() == normal {
                assert!(
                    !b.turn(face, about, theta),
                    "{face:?} about {about:?} is a twist"
                );
                continue;
            }
            assert!(b.turn(face, about, theta), "{face:?} about {about:?}");
            assert!(b.solve(TOL), "{face:?} about {about:?}");
            let (nx, ny, nz) = b.node_counts();
            let fixed = if face.is_high() {
                [nx - 1, ny - 1, nz - 1][normal]
            } else {
                0
            };
            let mut nodes = 0;
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        if [i, j, k][normal] != fixed {
                            continue;
                        }
                        let d = [
                            i as f64 * cell - centre[0],
                            j as f64 * cell - centre[1],
                            k as f64 * cell - centre[2],
                        ];
                        // (θ a × d) along the normal: a right-handed turn about x carries +y to
                        // +z, about y carries +z to +x, about z carries +x to +y.
                        let want = match (about, normal) {
                            (Axis::X, 1) => -theta * d[2],
                            (Axis::X, 2) => theta * d[1],
                            (Axis::Y, 0) => theta * d[2],
                            (Axis::Y, 2) => -theta * d[0],
                            (Axis::Z, 0) => -theta * d[1],
                            (Axis::Z, 1) => theta * d[0],
                            _ => unreachable!("a twist was refused above"),
                        };
                        let got = b.displacement_at(i, j, k).to_si()[normal];
                        assert!(
                            (got - want).abs() <= 1e-15,
                            "{face:?} about {about:?} at ({i}, {j}, {k}): {got:.6e} against {want:.6e}"
                        );
                        nodes += 1;
                    }
                }
            }
            assert!(
                nodes >= 6,
                "{face:?}: every node of the face was read, {nodes}"
            );
            turned += 1;
        }
    }
    assert_eq!(turned, 12, "six faces, two axes in each");
}

/// **A face pulled straight carries no moment about its own centre**, so the centre is the one
/// [`Block::moment`] says. A pure couple, which is all the beam above asks of it, is the same about
/// every point and cannot tell; a net force can, and a centre wrong by `d` reads `d × F`. The pull
/// is uniform, so the moment about the face's centre is zero to the solve's tolerance, on the scale
/// of the force times the face's size. It pins the centre's two coordinates in the face's plane;
/// the third, along the normal, would need a support force in the face's own plane, which a face
/// held only along its normal does not have.
#[test]
fn a_face_pulled_straight_carries_no_moment_about_its_centre() {
    let mut b = beam(4, 0.0);
    b.displace(Face::XHigh, Length::from_si(1e-7));
    assert!(b.solve(TOL));
    let force = b.reaction(Face::XHigh);
    let moment = b.moment(Face::XHigh);
    println!("  force {force:?} N, moment {moment:?} N m");
    assert!(
        force.x > 0.0,
        "the grip pulls outward to hold a stretch: {force:?}"
    );
    assert!(
        moment.length() <= TOL * force.length() * D,
        "about its centre a uniform pull has no moment: {moment:?} against {:.3e} N",
        force.length()
    );
}
