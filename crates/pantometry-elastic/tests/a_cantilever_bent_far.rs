//! A neo-Hookean cantilever bent far by a tip load, against the elastica, and the work its load
//! does along the way, against the energy it stores.
//!
//! The states here are not uniform, so no element reproduces them exactly: what is checked is a
//! **convergence rate** toward a closed form, and a **conservation law** at its own rate.

use pantometry_elastic::{Block, Elastic, Face, Formulation, Kinematics};
use pantometry_units::{Density, Length, Pressure};

use glam::DVec3;

const E: f64 = 2.0e8;
const CELL: f64 = 1.0e-3;
const TOL: f64 = 1.0e-10;

/// No Poisson coupling, so a beam's bending stiffness is `EI` and nothing else: no anticlastic
/// curvature, and no question of plane stress or plane strain.
fn unpoissoned() -> Elastic {
    Elastic::new(Pressure::from_si(E), 0.0, Density::from_si(1100.0)).expect("a material")
}

/// The incomplete elliptic integrals `F(φ, k)` and `E(φ, k)` by composite Simpson. The integrands
/// are smooth for `k < 1` — `k` is at most 0.957 at the loads read here — and 20 000 panels leave
/// both well below the five digits the published table carries.
fn elliptic(phi: f64, k: f64) -> (f64, f64) {
    let n = 20_000;
    let h = phi / n as f64;
    let (mut f, mut e) = (0.0, 0.0);
    for i in 0..=n {
        let s = (i as f64 * h).sin();
        let r = (1.0 - k * k * s * s).sqrt();
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        f += w / r;
        e += w * r;
    }
    (f * h / 3.0, e * h / 3.0)
}

/// **The elastica of a cantilever under a dead tip load** (Bisshopp & Drucker 1945): at
/// `α = PL²/EI`, the tip's angle `θ₀` solves
///
/// ```text
///   √α = K(p) − F(φ₁, p),        p = √((1 + sin θ₀)/2),   sin φ₁ = 1/(p√2)
/// ```
///
/// and then the tip has dropped `v/L = 1 − (2/√α)(E(p) − E(φ₁, p))` and drawn in
/// `u/L = 1 − √(2 sin θ₀ / α)`. Returns `(θ₀, v/L, u/L)`.
fn elastica(alpha: f64) -> (f64, f64, f64) {
    let half = std::f64::consts::FRAC_PI_2;
    let integrals = |theta: f64| {
        let p = ((1.0 + theta.sin()) / 2.0).sqrt();
        let phi1 = (1.0 / (p * 2f64.sqrt())).asin();
        let (kk, ee) = elliptic(half, p);
        let (f1, e1) = elliptic(phi1, p);
        (kk - f1, ee - e1)
    };
    // `K(p) − F(φ₁, p)` rises from 0 with `θ₀`, so bisect.
    let (mut lo, mut hi) = (0.0, half - 1e-9);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if integrals(mid).0 < alpha.sqrt() {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let theta = 0.5 * (lo + hi);
    let v = 1.0 - 2.0 / alpha.sqrt() * integrals(theta).1;
    let u = 1.0 - (2.0 * theta.sin() / alpha).sqrt();
    (theta, v, u)
}

/// **The closed form below is the published one**: Mattiasson's table (1981) of the elastica,
/// to the five digits it gives, at the three loads it lists that this file reads.
#[test]
fn the_elastica_is_the_published_table() {
    for (alpha, theta, v, u) in [
        (1.0, 0.46135, 0.30172, 0.05643),
        (2.0, 0.78175, 0.49346, 0.16064),
        (3.0, 0.98602, 0.60325, 0.25442),
    ] {
        let got = elastica(alpha);
        for (name, g, w) in [("θ₀", got.0, theta), ("v/L", got.1, v), ("u/L", got.2, u)] {
            assert!(
                (g - w).abs() <= 0.5e-5,
                "α {alpha}: {name} {g:.6} against the table's {w}"
            );
        }
    }
}

/// A square cantilever `slender` times as long as it is deep, two elements through, clamped at
/// one end with a dead load down on the other: the tip's `(v/L, u/L)` at `α = 3`, and the small
/// strain tip's `u/L`.
///
/// `α` is read against the **mesh's own** bending stiffness, the one its small-strain solve shows:
/// a fully integrated trilinear element shears where it should flex, measured here at `1.116 EI`
/// and `1.123 EI` (`against_closed_forms.rs` holds that it converges from above). The elastica is a
/// statement about a rod of some `EI`, and this is the `EI` the mesh has; an error in the finite
/// kinematics does not change it, since a small-strain body is where both agree.
fn tip_at_alpha_three(slender: usize) -> ((f64, f64), f64) {
    let (tip, small, _) = tip_at_alpha_three_of(slender, unpoissoned(), Formulation::Full);
    (tip, small)
}

/// [`tip_at_alpha_three`] of `material` under `formulation`, and the mesh's bending stiffness
/// over `E wh³/12`.
fn tip_at_alpha_three_of(
    slender: usize,
    material: Elastic,
    formulation: Formulation,
) -> ((f64, f64), f64, f64) {
    let (nx, n) = (2 * slender, 2usize);
    let (l, side) = (nx as f64 * CELL, n as f64 * CELL);
    let tip = |load: f64, kinematics: Kinematics| {
        let mut b = Block::new("beam", (nx, n, n), Length::from_si(CELL), material);
        b.set_formulation(formulation);
        assert!(b.set_kinematics(kinematics));
        b.clamp(Face::XLow);
        b.traction(Face::XHigh, DVec3::new(0.0, -load / (side * side), 0.0));
        assert!(
            b.solve(TOL),
            "{formulation:?}, {kinematics:?}, L/h {slender}: {:?}",
            b.refusal()
        );
        // The middle of the free end, on the beam's axis.
        b.displacement_at(nx, n / 2, n / 2).to_si()
    };
    let probe = 1.0e-6 * E * side * side;
    let small = tip(probe, Kinematics::Small);
    let bending = probe * l * l * l / (3.0 * -small.y);
    let alpha = 3.0;
    let load = alpha * bending / (l * l);
    let small = small * (load / probe);
    let big = tip(load, Kinematics::Finite);
    let stiffness = bending / (E * side.powi(4) / 12.0);
    println!(
        "{formulation:?}, L/h {slender}: EI {stiffness:.4} of wh³/12, tip v/L {:.5} u/L {:.5}",
        -big.y / l,
        -big.x / l
    );
    ((-big.y / l, -big.x / l), -small.x / l, stiffness)
}

/// **A cantilever bent far converges on the elastica, at second order in its depth over its
/// length.** At `α = 3` the tip turns `56°`, drops `0.603 L` and draws in `0.254 L`, where small
/// strain drops it `α/3 = L` and draws it in not at all.
///
/// What is left between a solid and the elastica is what the elastica leaves out, each
/// `O((h/L)²)` of the bending at a fixed `α`: the beam's shear and its stretch; the neo-Hookean's
/// departure from a linear moment-curvature law, whose strain at the root is `αh/2L`, 0.19 at
/// `L/h = 8`; and the mesh's error along the length at a fixed element shape. So each doubling of
/// the slenderness quarters the gap, the rate settling on 4 as the next order goes: measured over
/// `L/h` 4, 8 and 16 at `3.80` then `3.91` on the drop and `4.57` then `4.35` on the draw, from
/// `2.1e-2` to `1.4e-3` of `L` and from `3.7e-3` to `1.9e-4`, each gap of one sign throughout. A
/// rate of 2 would be first order. Two rates from three meshes are what show an order rather than
/// a ratio: the draw's single rate of `4.35` could have been a cancellation between terms of
/// opposite sign, and a reviewer's beam with shear and stretch alone (Reissner's, calibrated as
/// here) gives 70–80% of each gap, at the same sign, with a remainder that converges more slowly
/// on the draw. The finest gap is held below `(h/L)²` of `L`, the size of the terms left out at a
/// coefficient of one; measured at `0.36` and `0.05` of it.
///
/// The section is square. One element wide and four deep, the same cantilever turned out of its
/// plane between `α = 1` and `1.5`, its tip `0.3 L` to one side and twisted: lateral-torsional
/// buckling of a deep, narrow beam, which the elastica does not describe and a small-strain body
/// cannot. Measured once while writing this, and not asserted. A square section has no weak axis
/// to buckle about.
#[test]
fn a_cantilever_bent_far_converges_on_the_elastica() {
    let (_, v, u) = elastica(3.0);
    let slender = [4usize, 8, 16];
    let tips: Vec<_> = slender.iter().map(|&s| tip_at_alpha_three(s)).collect();
    for (_, small) in &tips {
        assert!(small.abs() <= 1e-12, "small strain draws in {small:e} of L");
    }
    for (name, axis, want) in [("v/L", 0, v), ("u/L", 1, u)] {
        let gaps: Vec<f64> = tips
            .iter()
            .map(|((dv, du), _)| [*dv, *du][axis] - want)
            .collect();
        let rates: Vec<f64> = gaps.windows(2).map(|g| g[0] / g[1]).collect();
        println!("{name}: gaps {gaps:?}, rates {rates:.3?}");
        // Signed: a gap that changed sign between two meshes is not converging on anything, and its
        // size alone could still fall by four.
        assert!(
            rates.iter().all(|r| *r > 0.0),
            "{name} rate: gaps {gaps:?} change sign"
        );
        let (coarse, fine) = (rates[0], rates[1]);
        assert!(
            (3.5..=4.5).contains(&fine),
            "{name} rate: gaps {gaps:?} against {want:.6}, rate {fine:.3}"
        );
        assert!(
            (fine - 4.0).abs() < (coarse - 4.0).abs(),
            "{name} rate: {coarse:.3} then {fine:.3}, not settling on 4"
        );
        let h_over_l = 1.0 / *slender.last().unwrap() as f64;
        let last = *gaps.last().unwrap();
        assert!(
            last.abs() <= h_over_l * h_over_l,
            "{name} at L/h 16: {last:.3e} of L"
        );
    }
}

/// **The work a dead load does along its path is the energy the body stores**, at second order
/// in the load step. A hyperelastic body's internal force is the gradient of its stored energy, so
/// along any path of equilibria `∫f·du = W`; the trapezoid rule over `n` equal load steps reads
/// that integral with an error of `O(1/n²)`. The same square cantilever, sixteen elements long,
/// loaded to `α ≈ 3.4` in 4, 8 and 16 steps: the gap falls `4.03` then `4.007` times, measured, to
/// `1.0e-3` of `W`.
///
/// Neither side is the other restated: `W` is [`Block::strain_energy`], integrated at the Gauss
/// points from the displacements; the path is [`Block::work_done`], the loads against the
/// displacements of the nodes they act on, at each step. And `Σf·u` at the end is not `2W`, as it
/// would be for a linear body — it is `2.604 W`, which is why `energy_balance` is NaN for a finite
/// one. [`Block::work_in`] is `W` again, but as each solve's change in it, so it telescopes to
/// `W(u) − W(0)` at any step count and says nothing about the path: it is held here only as the
/// books, which an energy not zero at rest would put off.
#[test]
fn the_work_of_a_dead_load_along_its_path_is_the_stored_energy() {
    let (nx, n) = (16usize, 2usize);
    let (l, side) = (nx as f64 * CELL, n as f64 * CELL);
    let bending = E * side.powi(4) / 12.0;
    let traction = 3.0 * 1.12 * bending / (l * l) / (side * side);
    let mut gaps = Vec::new();
    for steps in [4usize, 8, 16] {
        let mut b = Block::new("beam", (nx, n, n), Length::from_si(CELL), unpoissoned());
        assert!(b.set_kinematics(Kinematics::Finite));
        b.clamp(Face::XLow);
        // `Σf·u` over the load's fraction is `f₁·u`, the full load against the displacement.
        let (mut along, mut path) = (0.0, 0.0);
        for k in 1..=steps {
            b.traction(Face::XHigh, DVec3::new(0.0, -traction / steps as f64, 0.0));
            assert!(
                b.solve(TOL),
                "step {k} of {steps}: residual {:e}",
                b.residual()
            );
            let (before, after) = ((k - 1) as f64 / steps as f64, k as f64 / steps as f64);
            let now = b.work_done().to_si() / after;
            path += 0.5 * (before + after) * (now - along);
            along = now;
        }
        let stored = b.strain_energy().to_si();
        let gap = (path - stored) / stored;
        let clapeyron = b.work_done().to_si() / stored;
        let books = (b.work_in().to_si() - stored).abs() / stored;
        println!("{steps} steps: path {gap:+.3e} of W, Σf·u {clapeyron:.4} W, work_in {books:.1e}");
        assert!(gap > 0.0, "path in {steps} steps: {gap:e} of W");
        assert!(clapeyron - 2.0 >= 0.5, "Σf·u is {clapeyron} W");
        assert!(books <= 1e-12, "work_in off W by {books:e}");
        gaps.push(gap);
    }
    for pair in gaps.windows(2) {
        let rate = pair[0] / pair[1];
        assert!(
            (3.9..=4.1).contains(&rate),
            "path: gaps {pair:?}, rate {rate}"
        );
    }
    assert!(gaps[2] <= 1.1e-3, "path in 16 steps: {:e} of W", gaps[2]);
}

/// **The same cantilever nearly incompressible, under F-bar, unlocked and bent far.** At
/// `ν = 0.499` a fully integrated mesh locks: its small-strain bending stiffness is `3.56`, `2.59`
/// and `1.99` times `EI` at `L/h` 4, 8 and 16, measured, falling only as the mesh does, and its
/// finite tip, with `α` read against that, did not converge on anything: the drop's gaps changed
/// sign, rates `−1.6` and `1.03`, and the draw's ran `8.5` then `1.3`. Under the mean dilatation
/// the mesh's stiffness is `1.05`, `1.05` and `1.04` times `EI`, and the tip's draw converges on
/// the elastica at `4.34` then `4.23`, to `2.5e-4` of `L`, measured.
///
/// **This beam is not the elastica's rod to second order, and the drop says so.** A clamp holds
/// the root's section to its size, and a section that cannot change its volume then cannot
/// stretch along the beam either: a stiff zone at the root, its length a fraction of the depth,
/// so an effect of first order in `h/L` that a compressible beam barely has. Reading `α` against
/// the mesh's own stiffness takes out what is uniform along the length, not what is at the root.
/// A reviewer's linear beam model put it at about `−0.27` of the compliance per unit of depth
/// over length at `ν = 0.499` against `−0.005` at `ν = 0`, and predicted that the drop's gap, which
/// fell `2.3e-2`, `4.0e-3`, `3.9e-5` of `L` over `L/h` 4, 8, 16 — a first-order term crossing a
/// second-order one — would change sign at `L/h` 32 to about `−5e-4`. Measured there: `−4.9e-4`,
/// and the draw's rate from 16 to 32 down to `3.75`, the same term reaching it at its small
/// coefficient. So the drop is held to `h/L` at a coefficient of one, the order the root term has,
/// and measured at most `0.093` of it; and the draw's rate of 4 is held over the meshes where the
/// second-order terms still lead it, which it would not have under a locked volume.
///
/// Release only: relaxation at `λ = 500μ` takes 99 000 steps at `L/h` 16, 22 s optimised and
/// about 25 times that unoptimised. The library gate and CI both run `cargo test --release`, whose
/// profile keeps debug assertions off. Ignored rather than compiled out elsewhere, so a run that
/// skipped it lists it as ignored by name instead of saying nothing.
#[test]
#[cfg_attr(
    debug_assertions,
    ignore = "release only: 99 000 relaxation steps at L/h 16"
)]
fn a_cantilever_that_cannot_change_volume_bends_far_under_f_bar() {
    let rubber = Elastic::new(Pressure::from_si(E), 0.499, Density::from_si(1100.0)).unwrap();
    let (_, v, u) = elastica(3.0);
    let slender = [4usize, 8, 16];
    let mut drops = Vec::new();
    let mut draws = Vec::new();
    for &s in &slender {
        let (tip, small, stiffness) = tip_at_alpha_three_of(s, rubber, Formulation::MeanDilatation);
        assert!(small.abs() <= 1e-12, "small strain draws in {small:e} of L");
        assert!(
            stiffness < 1.1,
            "L/h {s}: the mean dilatation bends at {stiffness:.4} EI"
        );
        drops.push(tip.0 - v);
        draws.push(tip.1 - u);
    }
    let h_over_l = 1.0 / *slender.last().unwrap() as f64;
    let rates: Vec<f64> = draws.windows(2).map(|g| g[0] / g[1]).collect();
    println!("u/L: gaps {draws:?}, rates {rates:.3?}; v/L: gaps {drops:?}");
    assert!(
        rates.iter().all(|r| *r > 0.0),
        "u/L gaps {draws:?} change sign"
    );
    assert!(
        (3.5..=4.5).contains(&rates[1]),
        "u/L rate: gaps {draws:?}, rate {:.3}",
        rates[1]
    );
    assert!(
        (rates[1] - 4.0).abs() < (rates[0] - 4.0).abs(),
        "u/L rate: {:.3} then {:.3}, not settling on 4",
        rates[0],
        rates[1]
    );
    assert!(
        draws[2].abs() <= h_over_l * h_over_l,
        "u/L at L/h 16: {:.3e} of L",
        draws[2]
    );
    for (s, drop) in slender.iter().zip(&drops) {
        assert!(
            drop.abs() <= 1.0 / *s as f64,
            "v/L at L/h {s}: {drop:.3e} of L, past h/L"
        );
    }
    // The locked mesh, for contrast: its small-strain stiffness alone, which is where α is read.
    for &s in &slender {
        let (nx, n) = (2 * s, 2usize);
        let (l, side) = (nx as f64 * CELL, n as f64 * CELL);
        let mut b = Block::new("beam", (nx, n, n), Length::from_si(CELL), rubber);
        b.clamp(Face::XLow);
        let probe = 1.0e-6 * E * side * side;
        b.traction(Face::XHigh, DVec3::new(0.0, -probe / (side * side), 0.0));
        // Conjugate gradients at `λ = 500μ` need more than a solve's three steps a degree of
        // freedom: at `L/h` 16 those stopped at a residual of `1.8e-8`, measured.
        assert!(
            b.solve_within(TOL, 1_000_000),
            "Full, small, L/h {s}: {:?}",
            b.refusal()
        );
        let dropped = -b.displacement_at(nx, n / 2, n / 2).to_si().y;
        let stiffness = probe * l * l * l / (3.0 * dropped) / (E * side.powi(4) / 12.0);
        println!("Full, L/h {s}: EI {stiffness:.4} of wh³/12");
        assert!(
            stiffness > 1.5,
            "L/h {s}: the full element bends at {stiffness:.4} EI"
        );
    }
}
