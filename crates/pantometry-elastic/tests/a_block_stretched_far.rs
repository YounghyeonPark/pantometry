//! A neo-Hookean block, stretched, pressed and turned far past where small strain means anything,
//! against the closed forms of the uniform states a test machine drives.
//!
//! Each of those is a **uniform** deformation gradient, which a trilinear element reproduces
//! exactly, so every Gauss point is the material point `finite.rs` checks, and what is left to
//! measure is the structural solve: that dynamic relaxation finds the state, that the reaction is
//! the first Piola stress times the area it was built with, that the body stores `W` times its
//! volume, and that a body turned by a quarter turn carries nothing.
//!
//! Every expected number is derived in the comment above it from `E` and `ν` alone.

use pantometry_core::{Domain, Exchange, Violation};
use pantometry_elastic::{Block, Creep, Elastic, Face, Formulation, Kinematics, Yield};
use pantometry_units::{Density, Length, LengthVec, Pressure, Time};

use glam::{DMat3, DVec3};

const E: f64 = 2.0e8;
const NU: f64 = 0.3;
const CELL: f64 = 1.0e-3;
const TOL: f64 = 1.0e-10;

fn rubberlike() -> Elastic {
    Elastic::new(Pressure::from_si(E), NU, Density::from_si(1100.0)).expect("a material")
}

fn lame() -> (f64, f64) {
    let mu = E / (2.0 * (1.0 + NU));
    let lambda = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU));
    (lambda, mu)
}

fn finite(counts: (usize, usize, usize)) -> Block {
    finite_as(counts, Formulation::Full)
}

/// Both formulations, for a state each must answer alike. A uniform `F` has every point's volume
/// change the element's mean already, so the mean dilatation's `F̄` is `F` and its answer is the
/// same closed form — which is what an F-bar that moved a uniform state would fail.
const BOTH: [Formulation; 2] = [Formulation::Full, Formulation::MeanDilatation];

fn finite_as(counts: (usize, usize, usize), formulation: Formulation) -> Block {
    let mut b = Block::new("block", counts, Length::from_si(CELL), rubberlike());
    b.set_formulation(formulation);
    assert!(b.set_kinematics(Kinematics::Finite));
    b
}

/// `|got − want| ≤ tol · scale`, with a message naming it.
fn close(label: &str, got: f64, want: f64, scale: f64, tol: f64) {
    let off = (got - want).abs();
    assert!(
        off <= tol * scale,
        "{label}: {got:.15e} against {want:.15e}, off {:.3e} of {scale:.3e}",
        off / scale
    );
}

/// Every element's Cauchy stress against one uniform state, and the worst gap, relative to `scale`.
fn uniform(b: &Block, label: &str, stress: [f64; 6], scale: f64, tol: f64) -> f64 {
    let (ex, ey, ez) = b.elements();
    let mut worst = 0.0f64;
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                let s = b.stress_at(i, j, k).expect("an element");
                let got = [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy].map(|p| p.to_si());
                for (c, (g, w)) in got.iter().zip(&stress).enumerate() {
                    worst = worst.max((g - w).abs() / scale);
                    close(
                        &format!("{label} σ[{c}] at ({i},{j},{k})"),
                        *g,
                        *w,
                        scale,
                        tol,
                    );
                }
            }
        }
    }
    worst
}

/// **Uniaxial strain, stretched to 1.5 and pressed to 0.6 of its length**: rollers on all four
/// sides and the low end, the high end moved. `F = diag(a, 1, 1)`, so
///
/// ```text
///   σxx = (μ(a² − 1) + λ ln a) / a        σyy = σzz = λ ln a / a
///   P₁₁ = μ(a − 1/a) + λ ln a / a          the grip's force over the area it was built with
///   U   = (½μ(a² − 1) − μ ln a + ½λ(ln a)²) · V
/// ```
///
/// And to `0.66668`, which is no harder: it is where a residual read against the out-of-balance
/// force a step started from stopped early, its stress `1.5e-5` from these at a tolerance of
/// `1e-10`, measured. The stresses are held to `1e-8`, a hundred times the tolerance — the
/// residual is of the force, and the stress it leaves is that over the stiffness — and land within
/// `1.1e-10` of them, measured.
#[test]
fn a_held_block_stretched_and_pressed_is_its_closed_form() {
    let (lambda, mu) = lame();
    let (nx, ny, nz) = (3, 2, 2);
    for (a, formulation) in [1.5, 0.6, 0.66668]
        .into_iter()
        .flat_map(|a| BOTH.map(|f| (a, f)))
    {
        let mut b = finite_as((nx, ny, nz), formulation);
        for face in [Face::XLow, Face::YLow, Face::YHigh, Face::ZLow, Face::ZHigh] {
            b.roller(face);
        }
        b.displace(Face::XHigh, Length::from_si((a - 1.0) * nx as f64 * CELL));
        assert!(
            b.solve(TOL),
            "{formulation:?}, a = {a}: residual {:e}",
            b.residual()
        );
        let ln_a: f64 = a.ln();
        let sxx = (mu * (a * a - 1.0) + lambda * ln_a) / a;
        let syy = lambda * ln_a / a;
        let scale = sxx.abs().max(syy.abs());
        let worst = uniform(
            &b,
            &format!("{formulation:?}, a = {a}"),
            [sxx, syy, syy, 0.0, 0.0, 0.0],
            scale,
            1e-8,
        );
        let area = (ny * nz) as f64 * CELL * CELL;
        let p11 = mu * (a - 1.0 / a) + lambda * ln_a / a;
        let grip = b.normal_reaction(Face::XHigh).to_si();
        close(
            &format!("{formulation:?}, a = {a}: grip"),
            grip,
            p11 * area,
            p11.abs() * area,
            1e-8,
        );
        let volume = (nx * ny * nz) as f64 * CELL * CELL * CELL;
        let w = 0.5 * mu * (a * a - 1.0) - mu * ln_a + 0.5 * lambda * ln_a * ln_a;
        let stored = b.strain_energy().to_si();
        close(
            &format!("{formulation:?}, a = {a}: energy"),
            stored,
            w * volume,
            w * volume,
            1e-8,
        );
        println!(
            "{formulation:?}, a = {a}: {} relaxation steps, worst stress {worst:.2e}, grip {:.2e}, energy {:.2e}",
            b.iterations(),
            (grip / (p11 * area) - 1.0).abs(),
            (stored / (w * volume) - 1.0).abs()
        );
        assert!(b.energy_balance().is_nan(), "Clapeyron is a linear body's");
        close(
            &format!("{formulation:?}, a = {a}: volume"),
            b.volumetric_strain(),
            a - 1.0,
            1.0,
            1e-9,
        );
        // The `z`-high roller pushes along `z` at nodes that have moved along `x` to `aX`, and a
        // moment is taken about the face's centre as built, `x = L/2`. Under a uniform `P` each
        // node's `F_z` is `P₃₃ ∫N dA` over the face, and the shape functions interpolate `X`
        // exactly, so `Σ X F_z = P₃₃ ∫X dA = (L/2) R_z` on any mesh, edges and corners included.
        // Hence `M_y = −Σ (aX − L/2) F_z = −(a − 1)(L/2) R_z` — zero, were the forces placed where
        // the nodes were built.
        let length = nx as f64 * CELL;
        // The roller's own force first, `P₃₃ = λ ln a` over the face as built, so the moment's
        // expected value does not lean on a reaction nobody checked.
        let r_z = b.normal_reaction(Face::ZHigh).to_si();
        let top = (nx * ny) as f64 * CELL * CELL;
        let p33 = lambda * ln_a;
        close(
            &format!("{formulation:?}, a = {a}: roller"),
            r_z,
            p33 * top,
            (p33 * top).abs(),
            1e-8,
        );
        let m_y = b.moment(Face::ZHigh).y;
        let want = -(a - 1.0) * 0.5 * length * r_z;
        close(
            &format!("{formulation:?}, a = {a}: moment"),
            m_y,
            want,
            want.abs(),
            1e-8,
        );
    }
}

/// **Uniaxial stress, stretched to 1.6**: rollers on the three low faces only, so the sides draw
/// in. `F = diag(a, t, t)` with the side stretch `t` fixed by `σyy = 0`:
///
/// ```text
///   μ(t² − 1) + λ ln(a t²) = 0                      solved for t by bisection below
///   σxx = μ(a² − t²) / (a t²)                       σyy less the zero it is
/// ```
///
/// The bisection is the closed form's own arithmetic, not a second solver of the body: it finds
/// the root of one scalar function this test writes out.
#[test]
fn a_free_bar_stretched_draws_in_by_the_closed_form() {
    let (lambda, mu) = lame();
    let (nx, ny, nz) = (3, 2, 2);
    let a: f64 = 1.6;
    let side = |t: f64| mu * (t * t - 1.0) + lambda * (a * t * t).ln();
    let (mut lo, mut hi) = (0.5f64, 1.0f64);
    assert!(side(lo) < 0.0 && side(hi) > 0.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if side(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let t = 0.5 * (lo + hi);
    let j = a * t * t;
    let sxx = mu * (a * a - t * t) / j;

    for formulation in BOTH {
        let mut b = finite_as((nx, ny, nz), formulation);
        b.roller(Face::XLow);
        b.roller(Face::YLow);
        b.roller(Face::ZLow);
        b.displace(Face::XHigh, Length::from_si((a - 1.0) * nx as f64 * CELL));
        assert!(b.solve(TOL), "{formulation:?}: residual {:e}", b.residual());
        let label = format!("{formulation:?} free bar");
        let worst = uniform(&b, &label, [sxx, 0.0, 0.0, 0.0, 0.0, 0.0], sxx, 1e-8);
        // `J − 1`, where a first-order sum of the three strains would read `a + 2t − 3`.
        close(
            &format!("{label}: volume"),
            b.volumetric_strain(),
            j - 1.0,
            1.0,
            1e-9,
        );
        let drawn = b.displacement_at(0, ny, 0).to_si().y;
        close(
            &format!("{label}: side"),
            drawn,
            (t - 1.0) * ny as f64 * CELL,
            ny as f64 * CELL,
            1e-9,
        );
        // `P₁₁ = J σxx / a`: the Cauchy stress on the shrunken face, carried back to the face as built.
        let area = (ny * nz) as f64 * CELL * CELL;
        let p11 = j * sxx / a;
        close(
            &format!("{label}: grip"),
            b.normal_reaction(Face::XHigh).to_si(),
            p11 * area,
            p11 * area,
            1e-8,
        );
        println!(
            "{label}, t = {t:.12}: {} relaxation steps, worst stress {worst:.2e}",
            b.iterations()
        );
    }
}

/// **A quarter turn stresses nothing.** Every surface node is carried by a rotation of 90° about
/// `z`. The rigid turn is the only state of that boundary that stores nothing — `W = 0` only where
/// `C = I` — so it is the global minimum, though not provably the only equilibrium of an energy
/// that is not convex; the test asks for it by position: stress and energy at the solver's
/// tolerance, every interior node where the rotation put it. A small-strain body given the same
/// boundary reads it as a 100% compression in two directions — asserted below, so this test can
/// tell the two apart.
#[test]
fn a_block_turned_a_quarter_turn_carries_nothing() {
    let (nx, ny, nz) = (3, 3, 3);
    let r = DMat3::from_axis_angle(DVec3::Z, 0.5 * std::f64::consts::PI);
    let turn = |x: LengthVec| LengthVec::from_si(r * x.to_si() - x.to_si());
    let (_, mu) = lame();
    for formulation in BOTH {
        let mut b = finite_as((nx, ny, nz), formulation);
        b.prescribe_boundary(turn);
        assert!(b.solve(TOL), "{formulation:?}: residual {:e}", b.residual());
        let worst = uniform(&b, &format!("{formulation:?} turned"), [0.0; 6], mu, 1e-8);
        for k in 1..nz {
            for j in 1..ny {
                for i in 1..nx {
                    let x = DVec3::new(i as f64, j as f64, k as f64) * CELL;
                    let want = r * x - x;
                    let got = b.displacement_at(i, j, k).to_si();
                    assert!(
                        (got - want).length() <= 1e-9 * CELL,
                        "node ({i},{j},{k}): {got} against {want}"
                    );
                }
            }
        }
        let stored = b.strain_energy().to_si();
        let volume = (nx * ny * nz) as f64 * CELL * CELL * CELL;
        assert!(stored.abs() <= 1e-12 * mu * volume, "energy {stored:e}");
        // A first-order sum of the strains reads the turn as a body two volumes smaller.
        let change = b.volumetric_strain();
        assert!(change.abs() <= 1e-9, "volume change {change:e}");
        println!(
            "{formulation:?} turned: {} relaxation steps, worst stress {worst:.2e} of μ, energy \
         {:.2e} of μV",
            b.iterations(),
            stored / (mu * volume)
        );
    }

    let mut small = Block::new("small", (nx, ny, nz), Length::from_si(CELL), rubberlike());
    small.prescribe_boundary(turn);
    assert!(small.solve(TOL));
    let read = small.peak_von_mises().0.to_si();
    assert!(
        read > 0.1 * mu,
        "small strain reads the turn as stress: {read:e}"
    );
}

/// **A long bar pressed far** is the same uniform state as the short one, and takes many more
/// steps of the way to get there: the press starts at the moved end, and the elements nearest it
/// turn inside out unless the step is cut. Held to its closed form like the short bar. Thirty-two
/// elements because a count of twenty halvings along the whole path, which this solve once had,
/// refused it: of bars of 12, 16, 24, 32 and 48, measured, the last two.
#[test]
fn a_long_bar_pressed_far_is_its_closed_form() {
    let (lambda, mu) = lame();
    let (nx, ny, nz) = (32, 1, 1);
    let a: f64 = 0.6;
    let ln_a = a.ln();
    let sxx = (mu * (a * a - 1.0) + lambda * ln_a) / a;
    let syy = lambda * ln_a / a;
    let scale = sxx.abs().max(syy.abs());
    for formulation in BOTH {
        let mut b = finite_as((nx, ny, nz), formulation);
        for face in [Face::XLow, Face::YLow, Face::YHigh, Face::ZLow, Face::ZHigh] {
            b.roller(face);
        }
        b.displace(Face::XHigh, Length::from_si((a - 1.0) * nx as f64 * CELL));
        assert!(b.solve(TOL), "{formulation:?}: residual {:e}", b.residual());
        let label = format!("{formulation:?} long bar");
        let worst = uniform(&b, &label, [sxx, syy, syy, 0.0, 0.0, 0.0], scale, 1e-8);
        println!(
            "{label}: {} relaxation steps, worst stress {worst:.2e}",
            b.iterations()
        );
    }
}

/// **A held motion is reached along a straight line in displacement**, so how far a boundary can
/// turn the body is a question of the path and not of the material. Halfway along the straight
/// line from `X` to `RX` a node is at `X + ½(R − I)X`, which for a turn by `θ` about `z` has
/// shrunk the `xy` part of `X` by `cos(θ/2)`: at 179° to `0.009` of itself, and the body is
/// squeezed through a sliver of itself and still arrives at the rigid turn; at 180° to nothing,
/// every element is flat, and the solve is refused rather than answered.
///
/// At 179° also in a rubber of `ν = 0.499`, `λ = 499μ`: a turned body has no loads and settles
/// only at rounding, and while the rounding floor read `λ ln J` as a few ulps of `λ|ln J|` —
/// nothing, at `J = 1` — that one was refused, measured.
#[test]
fn a_turn_is_reached_to_179_degrees_and_refused_at_180() {
    for (nu, degrees, solves, formulation) in [
        (NU, 179.0f64, true, Formulation::Full),
        (0.499, 179.0, true, Formulation::Full),
        (0.499, 179.0, true, Formulation::MeanDilatation),
        (NU, 180.0, false, Formulation::Full),
    ] {
        let material = Elastic::new(Pressure::from_si(E), nu, Density::from_si(1100.0)).unwrap();
        let mu = E / (2.0 * (1.0 + nu));
        let r = DMat3::from_axis_angle(DVec3::Z, degrees.to_radians());
        let mut b = Block::new("block", (2, 2, 2), Length::from_si(CELL), material);
        b.set_formulation(formulation);
        assert!(b.set_kinematics(Kinematics::Finite));
        b.prescribe_boundary(|x| LengthVec::from_si(r * x.to_si() - x.to_si()));
        let solved = b.solve(TOL);
        let nu = format!("{nu}, {formulation:?}");
        assert_eq!(
            solved,
            solves,
            "ν {nu}, {degrees}°: residual {:e} after {} steps",
            b.residual(),
            b.iterations()
        );
        if !solved {
            // Refused as flat halfway, which is what `refusal` says this is: measured `2⁻¹⁴`
            // short of it, held within `2⁻¹²`.
            let v = b.refusal().expect("refused");
            assert!(
                v.quantity
                    .starts_with("a step toward the loads would not settle")
                    && v.before < 0.5
                    && 0.5 - v.before <= 1.0 / 4096.0,
                "ν {nu}, {degrees}°: {v}"
            );
        }
        if solved {
            let worst = uniform(&b, &format!("ν {nu}, {degrees}°"), [0.0; 6], mu, 1e-8);
            println!(
                "ν {nu}, {degrees}°: {} relaxation steps, worst stress {worst:.2e} of μ",
                b.iterations()
            );
        }
    }
}

/// **A small load is the linear body**, to first order in the load: the displacements of a
/// cantilever under a tip load differ from small strain's by a fraction proportional to the load,
/// so halving the load halves the gap.
///
/// And a load of `1e-13 E`, where that gap is `1e-12` and the solve's own tolerance is what is
/// left: the two tips agree within `1e-8`, and land `3.9e-10` apart under the full element and
/// `2.0e-10` under the mean dilatation, measured. Read through `F = I + H`, the stress there was off by `|H|`'s worth of rounding of numbers of size one, the
/// tips were `5%` apart, and at `1e-14 E` the solve settled at its start with no displacement.
#[test]
fn a_small_load_is_the_linear_body() {
    let (nx, ny, nz) = (6, 2, 2);
    for formulation in BOTH {
        let tip = |load: f64, kinematics: Kinematics| {
            let mut b = Block::new("beam", (nx, ny, nz), Length::from_si(CELL), rubberlike());
            b.set_formulation(formulation);
            assert!(b.set_kinematics(kinematics));
            b.clamp(Face::XLow);
            b.traction(Face::XHigh, DVec3::new(0.0, 0.0, -load));
            assert!(
                b.solve(TOL),
                "{formulation:?}, {kinematics:?} at {load:e}: residual {:e}",
                b.residual()
            );
            b.displacement_at(nx, ny, nz).to_si()
        };
        let gap = |load: f64| {
            let (big, small) = (tip(load, Kinematics::Finite), tip(load, Kinematics::Small));
            (big - small).length() / small.length()
        };
        let mut previous = gap(E * 1.0e-4);
        for step in 1..=3 {
            let now = gap(E * 1.0e-4 / f64::from(1u32 << step));
            let ratio = previous / now;
            println!("{formulation:?} halving {step}: relative gap {now:.3e}, ratio {ratio:.4}");
            // Measured at 1.9999 and 2.0000: the next order moves it by `O(load)`, 1e-4 here.
            assert!((ratio - 2.0).abs() < 0.01, "{formulation:?} ratio {ratio}");
            previous = now;
        }
        let tiny = gap(E * 1.0e-13);
        println!("{formulation:?} at 1e-13 E: relative gap {tiny:.3e}");
        assert!(
            tiny <= 1e-8,
            "{formulation:?}, a tiny load: relative gap {tiny:e}"
        );
    }
}

/// **What a finite body cannot carry is refused by name**, both ways round: `set_kinematics`
/// refuses a block that yields, creeps or carries a stress-free strain, and `small_strain_only`
/// says which; a finite block refuses a yield strength or creep; and a solve after a stress-free
/// strain set later is refused rather than answered with a mix, and its refusal — `refusal`'s,
/// and `Domain::step`'s — names what it carries. That used to be "equilibrium residual (NaN)".
/// The mean dilatation used to be one of them, and is now F-bar.
#[test]
fn what_only_small_strain_can_carry_is_refused() {
    let steel = rubberlike();
    let yielding = Yield::new(Pressure::from_si(1.0e6), Pressure::from_si(0.0)).unwrap();
    let plain = Block::new("b", (2, 2, 2), Length::from_si(CELL), steel);
    assert!(plain.small_strain_only().is_empty(), "a plain block");

    let mut b = Block::new("b", (2, 2, 2), Length::from_si(CELL), steel);
    assert!(b.set_yield(steel, yielding));
    assert!(!b.set_kinematics(Kinematics::Finite), "a yield strength");
    assert_eq!(b.kinematics(), Kinematics::Small);
    assert_eq!(b.small_strain_only(), ["a yield strength"]);

    let creeping = Creep::new(1.0e-10, 3.0, 5.0e4).unwrap();
    let mut b = Block::new("b", (2, 2, 2), Length::from_si(CELL), steel);
    assert!(b.set_creep(steel, creeping));
    assert!(!b.set_kinematics(Kinematics::Finite), "creep");
    assert_eq!(b.kinematics(), Kinematics::Small);
    // Creep takes the mean dilatation for its own elements, not the block's formulation.
    assert_eq!(b.small_strain_only(), ["creep"]);

    // The mean dilatation is not one of them: a finite body takes it as F-bar.
    let mut b = Block::new("b", (2, 2, 2), Length::from_si(CELL), steel);
    b.set_formulation(Formulation::MeanDilatation);
    assert!(b.small_strain_only().is_empty(), "the mean dilatation");
    assert!(b.set_kinematics(Kinematics::Finite), "the mean dilatation");

    let mut b = Block::new("b", (2, 2, 2), Length::from_si(CELL), steel);
    b.stress_free_strain(|_, _, _| 1.0e-3);
    assert!(
        !b.set_kinematics(Kinematics::Finite),
        "a stress-free strain"
    );
    assert_eq!(b.small_strain_only(), ["a stress-free strain"]);
    // In the order the docs give, with more than one.
    let mut two = Block::new("b", (2, 2, 2), Length::from_si(CELL), steel);
    two.stress_free_strain(|_, _, _| 1.0e-3);
    assert!(two.set_yield(steel, yielding));
    assert_eq!(
        two.small_strain_only(),
        ["a yield strength", "a stress-free strain"]
    );
    // A small-strain body that carries it and is refused is refused for its residual, as it
    // always was: what only small strain carries is no reason a small body stops.
    b.clamp(Face::XLow);
    b.pull(Face::XHigh, Pressure::from_si(1.0e5));
    assert!(!b.solve_within(TOL, 1), "one iteration");
    let v = b.refusal().expect("refused");
    assert_eq!(
        v.quantity, "equilibrium residual",
        "small, stress-free strain: {v}"
    );
    assert!(v.before.is_finite(), "small, stress-free strain: {v}");

    let mut b = finite((2, 2, 2));
    assert!(
        !b.set_yield(steel, yielding),
        "a finite block takes no yield strength"
    );
    assert!(!b.set_creep(steel, creeping), "nor creep");
    assert!(b.yield_of(steel).is_none());
    assert!(b.creep_of(steel).is_none());
    b.clamp(Face::XLow);
    b.set_formulation(Formulation::MeanDilatation);
    // Loaded, so the formulation has something to change, and held to the same body built the
    // other way round, bit for bit: a formulation set after the kinematics reaches the force.
    let pull = DVec3::new(0.0, 0.0, -2.0e6);
    b.traction(Face::XHigh, pull);
    assert!(
        b.solve(TOL),
        "a mean dilatation set after: {:?}",
        b.refusal()
    );
    let mut before = finite_as((2, 2, 2), Formulation::MeanDilatation);
    before.clamp(Face::XLow);
    before.traction(Face::XHigh, pull);
    assert!(before.solve(TOL), "set before: {:?}", before.refusal());
    let mut full = finite((2, 2, 2));
    full.clamp(Face::XLow);
    full.traction(Face::XHigh, pull);
    assert!(full.solve(TOL), "full: {:?}", full.refusal());
    let tip = |b: &Block| b.displacement_at(2, 2, 2).to_si();
    assert_eq!(
        tip(&b).to_array().map(f64::to_bits),
        tip(&before).to_array().map(f64::to_bits),
        "set after {} against set before {}",
        tip(&b),
        tip(&before)
    );
    assert!(
        (tip(&b) - tip(&full)).length() > 1e-3 * tip(&full).length(),
        "and not the full element's: {} against {}",
        tip(&b),
        tip(&full)
    );
    b.traction(Face::XHigh, DVec3::ZERO);
    b.stress_free_strain(|_, _, _| 1.0e-3);
    assert!(!b.solve(TOL), "a stress-free strain set after");
    assert!(b.residual().is_nan());
    refused_as(
        &mut b,
        "a stress-free strain on a body of finite kinematics",
        f64::NAN,
    );
    b.stress_free_strain(|_, _, _| 0.0);
    assert!(b.solve(TOL), "and with it gone, it solves");
    assert!(
        b.refusal().is_none(),
        "and is not refused: {:?}",
        b.refusal()
    );
}

/// That `b`'s last solve is refused as `quantity` with `detail` — NaN for NaN — and that a
/// `Domain::step`, which solves again, is refused in the same words.
fn refused_as(b: &mut Block, quantity: &str, detail: f64) {
    let same = |v: &Violation, how: &str| {
        assert_eq!(v.quantity, quantity, "{how}: {v}");
        assert_eq!(v.site, "block", "{how}: {v}");
        assert!(
            v.before.to_bits() == detail.to_bits() || v.before == detail,
            "{how}: {v}, not {detail}"
        );
    };
    let last = b.refusal().expect("the last solve was refused");
    same(&last, "refusal");
    let stepped = b
        .step(Time::from_si(0.0), Time::from_si(1.0), &mut Exchange::new())
        .expect_err("and so is a step");
    same(&stepped, "step");
}

/// **A load the body cannot be moved toward is refused for that, with how far it got**, not as a
/// residual: that was the only words a finite solve had, and a refused one read as nearly
/// converged. A cube one element on a side held to its mirror image, `x → −x`, is flat halfway
/// along the straight line in displacement and inside out past it; every node is held, so a step
/// is refused only because the holds turned an element inside out, and the body gets to within
/// the shortest step, `2⁻²⁰`, of halfway. Its residual is zero — no node is free to be out of
/// balance — and the old words said "equilibrium residual (0)" of a body that never got there. Two
/// elements on a side have a free node, and the run gives out first: that is refused as a run that
/// would not settle, as close to halfway.
///
/// How far is along **that solve's** way: a step after the refusal solves again from where the
/// last one stopped, and says how far along its own way it got.
#[test]
fn a_load_the_body_cannot_reach_is_refused_with_how_far_it_got() {
    let inside_out = "the holds turned an element inside out however short the step toward the \
                      loads; how far toward them this solve got";
    let unsettled = "a step toward the loads would not settle however short or slowly taken; \
                     how far toward them this solve got";
    for (n, quantity) in [(1, inside_out), (2, unsettled)] {
        let mut b = finite((n, n, n));
        b.prescribe_boundary(|x| LengthVec::from_si(DVec3::new(-2.0 * x.to_si().x, 0.0, 0.0)));
        assert!(!b.solve(TOL), "{n} a side: a mirror image solved");
        let v = b.refusal().expect("refused");
        assert_eq!(v.quantity, quantity, "{n} a side: {v}");
        let reached = v.before;
        let shortest = 1.0 / (1u32 << 20) as f64;
        if n == 1 {
            // Exactly: every step is dyadic, everything short of halfway settles, and halfway is
            // flat, which has no energy — so the last step taken ends one shortest step short.
            assert_eq!(reached, 0.5 - shortest, "{n} a side");
            assert_eq!(b.residual(), 0.0, "every node held");
            // Again, by a step, from `t₀ = ½ − s` with `s = 2⁻²⁰`: its own way is the rest, so
            // `t = t₀ + τ(½ + s)`, flat at `τ = s/(½ + s)` — above `s`, below `2s`. The one step
            // it can take is the shortest, exactly.
            let v = b
                .step(Time::from_si(0.0), Time::from_si(1.0), &mut Exchange::new())
                .expect_err("a step is refused too");
            assert_eq!(v.quantity, quantity, "{n} a side, stepped: {v}");
            assert_eq!(v.before, shortest, "{n} a side, stepped: {v}");
        } else {
            // Where a run gives out is the run's; measured 13 shortest steps short. Within 2⁻¹⁴
            // of the way is halfway, and nowhere else a mirror could stop it.
            assert!(
                reached < 0.5 && 0.5 - reached <= 64.0 * shortest,
                "{n} a side: got {reached} of the way"
            );
            // Solved again with nothing changed and three steps to do it in: that solve ran out
            // of them, and says so rather than why the one before stopped.
            assert!(!b.solve_within(TOL, 3), "{n} a side: again in three steps");
            let v = b.refusal().expect("refused");
            assert_eq!(v.quantity, "equilibrium residual", "{n} a side, again: {v}");
        }
        // What a solve stopped for is that solve's. A body sent back to where it was built has
        // not been solved there, and says only that — not why the solve of the mirror stopped.
        b.prescribe_boundary(|_| LengthVec::from_si(DVec3::ZERO));
        let v = b.refusal().expect("not solved");
        assert_eq!(
            v.quantity, "equilibrium residual",
            "{n} a side, unsolved: {v}"
        );
        assert_eq!(v.before, f64::INFINITY, "{n} a side, unsolved: {v}");
        // And with three steps to get there, it ran out of them and says so. Two a side, whose
        // free node needs the steps; one a side is held everywhere and needs none.
        if n == 1 {
            continue;
        }
        assert!(!b.solve_within(TOL, 3), "{n} a side: back in three steps");
        let v = b.refusal().expect("refused");
        assert_eq!(v.quantity, "equilibrium residual", "{n} a side, back: {v}");
        assert!(v.before.is_finite(), "{n} a side, back: ran out, {v}");
        assert!(b.solve(TOL), "{n} a side: and back");
        assert!(b.refusal().is_none(), "{n} a side: {:?}", b.refusal());
    }
}

/// **A solve goes from the state it finds**, which is what `Domain::step` does every step after
/// the first. A bar hung from a dead load and solved is in balance with it, so solving again takes
/// no relaxation step and moves nothing. A held block stretched to 1.2 and then to 1.5 lands on
/// the closed form at 1.5. And `advance`, a step of time a finite body does not read, solves it as
/// `solve` does, with relaxation's budget rather than conjugate gradients'.
///
/// What no result can see: the load a solve ramps *from* matters only on the way through a step
/// that had to be halved, and a hyperelastic body's equilibrium does not depend on the way.
#[test]
fn a_solve_starts_from_the_state_it_finds() {
    let (lambda, mu) = lame();
    let (nx, ny, nz) = (3, 2, 2);

    let mut hung = finite((nx, ny, nz));
    hung.roller(Face::XLow);
    hung.roller(Face::YLow);
    hung.roller(Face::ZLow);
    hung.pull(Face::XHigh, Pressure::from_si(0.2 * E));
    assert!(hung.solve(TOL), "residual {:e}", hung.residual());
    let first = hung.iterations();
    assert!(first > 0);
    let before = hung.displacement_at(nx, ny, nz).to_si();
    assert!(hung.solve(TOL), "again: residual {:e}", hung.residual());
    assert_eq!(hung.iterations(), 0, "a body in balance needs no step");
    assert_eq!(hung.displacement_at(nx, ny, nz).to_si(), before);

    let a: f64 = 1.5;
    let held = |b: &mut Block| {
        for face in [Face::XLow, Face::YLow, Face::YHigh, Face::ZLow, Face::ZHigh] {
            b.roller(face);
        }
    };
    let ln_a = a.ln();
    let sxx = (mu * (a * a - 1.0) + lambda * ln_a) / a;
    let syy = lambda * ln_a / a;

    let mut twice = finite((nx, ny, nz));
    held(&mut twice);
    twice.displace(Face::XHigh, Length::from_si(0.2 * nx as f64 * CELL));
    assert!(twice.solve(TOL), "to 1.2: residual {:e}", twice.residual());
    twice.displace(Face::XHigh, Length::from_si((a - 1.0) * nx as f64 * CELL));
    assert!(
        twice.solve(TOL),
        "on to 1.5: residual {:e}",
        twice.residual()
    );
    uniform(
        &twice,
        "1.2 then 1.5",
        [sxx, syy, syy, 0.0, 0.0, 0.0],
        sxx,
        1e-8,
    );

    // The quarter turn, because it takes 936 steps where conjugate gradients' budget for its 192
    // degrees of freedom is 640: a stretch that settles in 73 would pass either budget.
    let r = DMat3::from_axis_angle(DVec3::Z, 0.5 * std::f64::consts::PI);
    let mut stepped = finite((3, 3, 3));
    stepped.prescribe_boundary(|x| LengthVec::from_si(r * x.to_si() - x.to_si()));
    assert!(
        stepped.advance(Time::from_si(1.0), TOL),
        "advance: residual {:e} after {} steps",
        stepped.residual(),
        stepped.iterations()
    );
    assert!(
        stepped.iterations() > 3 * 192 + 64,
        "{} steps",
        stepped.iterations()
    );
    uniform(&stepped, "advanced", [0.0; 6], mu, 1e-8);
    println!(
        "hung {first} steps then {}; 1.2 then 1.5 {} steps; advanced {} steps",
        hung.iterations(),
        twice.iterations(),
        stepped.iterations()
    );
}
