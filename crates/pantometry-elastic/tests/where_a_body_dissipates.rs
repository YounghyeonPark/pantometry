//! Where in a body the plastic and the creep work were done, element by element, against closed
//! forms that differ from one element to the next — which is what an energy-based fatigue life
//! reads, and what the body's two totals cannot say.
//!
//! Every expected number is derived in the comment above it from `E`, `ν`, `σy`, `H`, `A` and `Q`
//! alone, and computed with std `exp` and `powi`, not the kernel's.

use pantometry_core::Domain;
use pantometry_elastic::{Block, Creep, Elastic, Face, Yield};
use pantometry_units::{Density, Length, Pressure, Temperature, Time};

const CELL: f64 = 1e-3;
const TOL: f64 = 1e-10;
const R: f64 = 8.314_462_618_153_24;

/// `|got − want| ≤ tol · scale`, with a message naming it.
fn close(label: &str, got: f64, want: f64, scale: f64, tol: f64) {
    let off = (got - want).abs();
    assert!(
        off <= tol * scale,
        "{label}: {got:.15e} against {want:.15e}, off {:.3e} of {scale:.3e}",
        off
    );
}

fn lame(e: f64, nu: f64) -> (f64, f64) {
    (
        e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)),
        e / (2.0 * (1.0 + nu)),
    )
}

/// The two works of every element, summed in the block's order, each against its own body total.
/// The total is summed point by point within a step and the elements step by step, so the two
/// orders round differently: `1e-12` of the total is a few thousand roundings, and these bodies
/// make at most a few hundred additions to either. A total of nothing has to be summed from
/// nothing, exactly.
fn sums_to_the_totals(b: &Block, label: &str) -> (f64, f64) {
    let (ex, ey, ez) = b.elements();
    let (mut plastic, mut creep) = (0.0, 0.0);
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                plastic += b.plastic_work_at(i, j, k).expect("an element").to_si();
                creep += b.creep_work_at(i, j, k).expect("an element").to_si();
            }
        }
    }
    for (what, sum, total) in [
        ("plastic", plastic, b.plastic_work().to_si()),
        ("creep", creep, b.creep_work().to_si()),
    ] {
        if total == 0.0 {
            assert_eq!(sum, 0.0, "{label}: {what} work, summed, against none");
        } else {
            close(
                &format!("{label}: {what} work, summed"),
                sum,
                total,
                total,
                1e-12,
            );
        }
    }
    (plastic, creep)
}

/// The column of [`a_column_creeps_a_different_work_in_each_element`], given a yield strength
/// `yield_strength` if any, stepped `steps` times; the worst distance of an element's creep work
/// from its closed form, relative to it.
fn column(yield_strength: Option<f64>, steps: i32) -> f64 {
    let (e, nu) = (40e9, 0.36);
    let (q_act, t0, sigma) = (50e3, 350.0, 20e6);
    let solder = Elastic::new(Pressure::from_si(e), nu, Density::from_si(7400.0)).expect("solder");
    let (lambda, mu) = lame(e, nu);
    let k = mu * (3.0 * lambda + 2.0 * mu) / (lambda + 2.0 * mu);
    let dt = 10.0;
    // `k A' Δt = 0.02` at `T0`, so that even the hottest element is far from relaxed and the four
    // works stay far apart rather than all reaching `q0²/2k`.
    let a_prime = 0.02 / (k * dt);
    let law = Creep::new(a_prime * (q_act / (R * t0)).exp(), 1.0, q_act).expect("a law");
    let counts = (4, 2, 1);
    let mut b = Block::new("column", counts, Length::from_si(CELL), solder);
    if let Some(sy) = yield_strength {
        let yielding = Yield::new(Pressure::from_si(sy), Pressure::from_si(0.0)).expect("a yield");
        assert!(b.set_yield(solder, yielding));
    }
    assert!(b.set_creep(solder, law));
    let temperature = |i: usize| 320.0 + 20.0 * i as f64;
    assert!(b.set_temperature(|i, _, _| Temperature::kelvin(temperature(i))));
    for face in [Face::XLow, Face::YLow, Face::YHigh, Face::ZLow, Face::ZHigh] {
        b.roller(face);
    }
    b.pull(Face::XHigh, Pressure::from_si(sigma));
    assert!(b.solve(TOL));
    let q0 = 2.0 * mu * sigma / (lambda + 2.0 * mu);
    if let Some(sy) = yield_strength {
        assert!(q0 < 0.5 * sy, "the yield is never reached: q0 {q0:e}");
    }
    for s in 1..=steps {
        assert!(b.advance(Time::from_si(dt), TOL), "step {s}");
    }
    let volume = CELL * CELL * CELL;
    let (mut works, mut worst) = (Vec::new(), 0.0f64);
    for i in 0..counts.0 {
        let a = a_prime * (q_act / (R * t0) - q_act / (R * temperature(i))).exp();
        let q = q0 / (1.0 + k * a * dt).powi(steps);
        let want = (q0 * q0 - q * q) / (2.0 * k) * volume;
        for j in 0..counts.1 {
            let got = b.creep_work_at(i, j, 0).expect("an element").to_si();
            worst = worst.max((got - want).abs() / want);
            close(
                &format!("{yield_strength:?}, element ({i},{j}): creep work"),
                got,
                want,
                want,
                TOLERANCE,
            );
            assert_eq!(
                b.plastic_work_at(i, j, 0).map(|w| w.to_si()),
                Some(0.0),
                "({i},{j}): did not flow"
            );
            works.push(got);
        }
        println!(
            "  {yield_strength:?}, elements at {} K: {want:.6e} J",
            temperature(i)
        );
    }
    // Each element's is its own: the hottest did several times the coldest's.
    assert!(works[6] > 4.0 * works[0], "{works:?}");
    sums_to_the_totals(&b, "the column");
    assert_eq!(b.creep_work_at(4, 0, 0), None);
    assert_eq!(b.creep_work_at(0, 2, 0), None);
    assert_eq!(b.plastic_work_at(0, 0, 1), None);
    worst
}

/// How far an element's creep work may sit from its closed form, relative to it.
///
/// The work is a difference, `q0² − q_N²`, and at the coldest element (`k A'Δt = 0.004`) it is
/// `9%` of `q0²`, so a relative error `δ` in the stress the solve lands on is about `20δ` in the
/// work. The solve is taken to `1e-10` of its load, which at `20δ` would allow `2e-9`, and lands
/// well inside it: measured, the worst element of either column is `2.2e-11` from its closed form.
/// `1e-9` is forty-five times that — room for a solve that stops a pass earlier on another
/// platform, and half what the solve's own tolerance would excuse.
const TOLERANCE: f64 = 1e-9;

/// **A column that cannot spread creeps a different work in each element.**
///
/// The column of `a_block_that_creeps.rs`: on rollers at its four sides, a dead load `σ` along
/// `x`, each element at its own temperature. Each carries `σxx = σ` and `σyy = σzz = σ − q`, with
/// `q = q0 − k c` for creep strain `(c, −c/2, −c/2)`, so the work a unit volume does over a step is
/// `σ:Δεc = q Δc`. Taken at the mean of the step's two stresses, as the body takes it, a step does
/// `½(qₙ + qₙ₊₁)(qₙ − qₙ₊₁)/k = (qₙ² − qₙ₊₁²)/2k`, which telescopes: after `N` steps an element has
/// done
///
/// ```text
///   W_e = (q0² − q_N,e²)/2k · cell³,   q_N,e = q0/(1 + k A'_e Δt)ᴺ   (n = 1)
/// ```
///
/// exactly, with its own `A'_e`. Four temperatures, four numbers: an element's work booked to
/// another along the column, or one body-wide number divided evenly, lands on the wrong one. Which
/// of two elements side by side is which this cannot see — they are in one state — and
/// [`one_element_that_yields_and_creeps_books_both_and_a_restore_books_neither`] does.
///
/// Twice: as a material that only creeps, and given a yield strength the column never reaches, which
/// takes every point through the branch that steps both laws together, to the same closed form.
#[test]
fn a_column_creeps_a_different_work_in_each_element() {
    let only = column(None, 12);
    let both = column(Some(30e6), 12);
    println!("  worst relative to the closed form: creep only {only:.2e}, with a yield {both:.2e}");
}

/// **Only the material that can flow does plastic work, and each element of it its own.**
///
/// The steel-and-aluminium column of `a_block_that_yields.rs`, two elements of each, under a dead
/// load past the steel's confined yield. The steel flows to `ᾱ` uniformly and a unit volume of it
/// has done `∫(σy + Hᾱ)dᾱ = σy ᾱ + ½Hᾱ²`, where
///
/// ```text
///   ε_s = (σ − 2μσy/(3μ + H)) / (K + 4μH/(3(3μ + H))),   ᾱ = (2μ ε_s − σy)/(3μ + H)
/// ```
///
/// and the aluminium none at all — exactly zero, not a rounding of it.
#[test]
fn only_the_material_that_flows_does_plastic_work() {
    let (e, nu, sy, h) = (200e9, 0.3, 250e6, 2e9);
    let steel = Elastic::new(Pressure::from_si(e), nu, Density::from_si(7850.0)).expect("steel");
    let counts = (4, 1, 1);
    let mut b = Block::new("pair", counts, Length::from_si(CELL), steel);
    let aluminium = Elastic::aluminium_6061();
    assert_eq!(b.fill(aluminium, |i, _, _| i >= 2), 2);
    let yielding = Yield::new(Pressure::from_si(sy), Pressure::from_si(h)).expect("a yield");
    assert!(b.set_yield(steel, yielding));
    for face in [Face::XLow, Face::YLow, Face::YHigh, Face::ZLow, Face::ZHigh] {
        b.roller(face);
    }
    let sigma = 600e6;
    b.pull(Face::XHigh, Pressure::from_si(sigma));
    assert!(b.solve(TOL), "residual {:.3e}", b.residual());
    let mu = e / (2.0 * (1.0 + nu));
    let bulk = e / (3.0 * (1.0 - 2.0 * nu));
    let strain_s =
        (sigma - 2.0 * mu * sy / (3.0 * mu + h)) / (bulk + 4.0 * mu * h / (3.0 * (3.0 * mu + h)));
    let alpha = (2.0 * mu * strain_s - sy) / (3.0 * mu + h);
    let want = (sy * alpha + 0.5 * h * alpha * alpha) * CELL * CELL * CELL;
    assert!(alpha > 0.0, "the steel flowed");
    for i in 0..2 {
        let got = b.plastic_work_at(i, 0, 0).expect("steel").to_si();
        close(&format!("steel {i}: plastic work"), got, want, want, 1e-9);
    }
    for i in 2..4 {
        assert_eq!(
            b.plastic_work_at(i, 0, 0).map(|w| w.to_si()),
            Some(0.0),
            "aluminium {i} cannot flow"
        );
    }
    for i in 0..4 {
        assert_eq!(
            b.creep_work_at(i, 0, 0).map(|w| w.to_si()),
            Some(0.0),
            "{i}: nothing creeps"
        );
    }
    sums_to_the_totals(&b, "the pair");
}

/// **One element that yields and creeps books both, and only there; a restored step books
/// neither.**
///
/// A block of aluminium, three by two by four, with one element of solder at `(2, 1, 0)`: no two
/// of its coordinates alike, and no two of the block's sides, so an index read with any two axes
/// exchanged lands on aluminium, and a bound checked against the wrong side admits or refuses the
/// wrong element. The block is drawn at its grip a little further every step, faster than the
/// solder creeps at its yield strength, so the solder flows and creeps **in the same steps** —
/// through the branch that steps both laws at a point together — and both its works grow there.
///
/// It is the only element that can do either, so its two works are the body's two, and they are
/// summed from the same points in the same order: equal to the bit, not to a rounding. Every other
/// element reads exactly nothing. And a step taken and restored leaves every element's two works
/// where it found them, to the bit.
#[test]
fn one_element_that_yields_and_creeps_books_both_and_a_restore_books_neither() {
    let (e, nu, sy) = (40e9, 0.36, 30e6);
    let solder = Elastic::new(Pressure::from_si(e), nu, Density::from_si(7400.0)).expect("solder");
    let (q_act, t0) = (50e3, 350.0);
    // `A'σy³ = 6.75e-3 /s` at the yield strength; the grip draws the block at `5e-2 /s`.
    let a_prime = 1.0 / (e * 100.0) / 1e6f64.powi(2);
    let law = Creep::new(a_prime * (q_act / (R * t0)).exp(), 3.0, q_act).expect("a law");
    let yielding = Yield::new(Pressure::from_si(sy), Pressure::from_si(1e9)).expect("a yield");
    let counts = (3, 2, 4);
    let at = (2, 1, 0);
    let mut b = Block::new(
        "block",
        counts,
        Length::from_si(CELL),
        Elastic::aluminium_6061(),
    );
    assert_eq!(b.fill(solder, |i, j, k| (i, j, k) == at), 1);
    assert!(b.set_yield(solder, yielding));
    assert!(b.set_creep(solder, law));
    assert!(b.set_temperature(|_, _, _| Temperature::kelvin(t0)));
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    let length = counts.0 as f64 * CELL;
    let (dt, rate) = (0.02, 5e-2);
    let mut plastic_seen = Vec::new();
    for s in 1..=10 {
        b.displace(Face::XHigh, Length::from_si(rate * dt * s as f64 * length));
        assert!(b.advance(Time::from_si(dt), TOL), "step {s}");
        plastic_seen.push(b.plastic_work().to_si());
    }
    let (plastic, creep) = (b.plastic_work().to_si(), b.creep_work().to_si());
    println!("  plastic work {plastic:.4e} J, creep work {creep:.4e} J, by step {plastic_seen:?}");
    assert!(
        plastic > 0.0 && creep > 0.0,
        "both flowed: {plastic:e}, {creep:e}"
    );
    // The plastic work grew across the last steps, each of which had time in it: what it grew by was
    // booked where both laws step together, not by a solve of no time.
    assert!(
        plastic_seen[9] > plastic_seen[5] && plastic_seen[5] > 0.0,
        "the solder flowed while it crept: {plastic_seen:?}"
    );
    let (ex, ey, ez) = counts;
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                let p = b.plastic_work_at(i, j, k).expect("an element").to_si();
                let c = b.creep_work_at(i, j, k).expect("an element").to_si();
                if (i, j, k) == at {
                    assert_eq!(p.to_bits(), plastic.to_bits(), "the solder's plastic work");
                    assert_eq!(c.to_bits(), creep.to_bits(), "the solder's creep work");
                } else {
                    assert_eq!((p, c), (0.0, 0.0), "aluminium at ({i},{j},{k})");
                }
            }
        }
    }
    for (i, j, k) in [(3, 0, 0), (0, 2, 0), (0, 0, 4)] {
        assert_eq!(
            b.plastic_work_at(i, j, k),
            None,
            "({i},{j},{k}) is not an element"
        );
        assert_eq!(
            b.creep_work_at(i, j, k),
            None,
            "({i},{j},{k}) is not an element"
        );
    }
    assert!(b.creep_work_at(2, 1, 3).is_some());

    let read = |b: &Block| -> Vec<(u64, u64)> {
        let mut out = Vec::new();
        for k in 0..ez {
            for j in 0..ey {
                for i in 0..ex {
                    let p = b.plastic_work_at(i, j, k).expect("an element").to_si();
                    let c = b.creep_work_at(i, j, k).expect("an element").to_si();
                    out.push((p.to_bits(), c.to_bits()));
                }
            }
        }
        out
    };
    let before = read(&b);
    b.checkpoint();
    b.displace(Face::XHigh, Length::from_si(rate * dt * 12.0 * length));
    assert!(b.advance(Time::from_si(dt), TOL), "the step restored");
    let during = read(&b);
    let at_index = at.0 + ex * (at.1 + ey * at.2);
    assert!(
        during[at_index].0 != before[at_index].0 && during[at_index].1 != before[at_index].1,
        "the restored step flowed and crept"
    );
    b.restore();
    assert_eq!(
        read(&b),
        before,
        "a restored step leaves every element's work as it found it"
    );
}
