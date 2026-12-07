//! A block of a creeping metal, held and loaded and stepped in time, against the closed forms of
//! the states a creep test drives: a bar under a dead load, a bar held at a length, a column that
//! cannot spread with a different temperature in every element, and a beam held bent.
//!
//! The first three are **uniform** in each element, which a trilinear element reproduces exactly,
//! so every Gauss point is the material point `a_point_that_creeps.rs` checked, and what is left to
//! measure is the structural solve: that the iteration finds the state at the end of each step,
//! that the stiffness the creep relaxes against is the body's and not the point's, that each
//! element reads its own temperature, and that the books close.
//!
//! Every expected number is derived in the comment above it from `E`, `ν`, `A'` and `n` alone, and
//! computed with std `exp` and `powf`, not the kernel's.

use pantometry_core::{Domain, Exchange};
use pantometry_elastic::{Axis, Block, Creep, Elastic, Face, Formulation, Yield};
use pantometry_units::{Density, Length, Pressure, Temperature, Time};

const E: f64 = 40e9;
const NU: f64 = 0.36;
/// Activation energy, J/mol, and the temperature the rates below are stated at.
const Q: f64 = 50e3;
const T0: f64 = 350.0;
const R: f64 = 8.314_462_618_153_24;
const CELL: f64 = 1e-3;
const TOL: f64 = 1e-10;
/// The stress every test starts from.
const S0: f64 = 20e6;

fn solder() -> Elastic {
    Elastic::new(Pressure::from_si(E), NU, Density::from_si(7400.0)).expect("a material")
}

fn lame() -> (f64, f64) {
    let mu = E / (2.0 * (1.0 + NU));
    let lambda = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU));
    (lambda, mu)
}

/// A creep law whose factor at `T0` is `a_prime`: `A = A' exp(Q/RT0)`.
fn law(n: f64, a_prime: f64) -> Creep {
    Creep::new(a_prime * (Q / (R * T0)).exp(), n, Q).expect("a creep law")
}

/// `A'` at temperature `t` for the law `law(n, a_prime)` gives at `T0`.
fn a_prime_at(a_prime: f64, t: f64) -> f64 {
    a_prime * (Q / (R * T0) - Q / (R * t)).exp()
}

/// A bar of `counts` elements on rollers at its three low faces, free to stretch and narrow, made
/// of a material that creeps by `creep`, at `T0` throughout.
fn bar(counts: (usize, usize, usize), creep: Creep) -> Block {
    let mut b = Block::new("bar", counts, Length::from_si(CELL), solder());
    assert!(b.set_creep(solder(), creep));
    assert!(b.set_temperature(|_, _, _| Temperature::kelvin(T0)));
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    b
}

fn step(b: &mut Block, dt: f64, label: &str) {
    assert!(
        b.advance(Time::from_si(dt), TOL),
        "{label}: residual {:.3e} after {} passes",
        b.residual(),
        b.iterations()
    );
}

/// `|got − want| ≤ tol · scale`, with a message naming it.
fn close(label: &str, got: f64, want: f64, scale: f64, tol: f64) {
    let off = (got - want).abs();
    assert!(
        off <= tol * scale,
        "{label}: {got:.15e} against {want:.15e}, off {:.3e} of {scale:.3e}",
        off
    );
}

/// The worst relative distance of every element's stress and every Gauss point's creep strain
/// from one uniform state, asserted against `tol`.
fn uniform(b: &Block, label: &str, stress: [f64; 6], creep_x: f64, tol: f64) -> (f64, f64) {
    let (ex, ey, ez) = b.elements();
    let mut worst = (0.0f64, 0.0f64);
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                let s = b.stress_at(i, j, k).expect("an element");
                let got = [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy].map(|p| p.to_si());
                for (c, (g, w)) in got.iter().zip(&stress).enumerate() {
                    worst.0 = worst.0.max((g - w).abs() / S0);
                    close(&format!("{label} σ[{c}] at ({i},{j},{k})"), *g, *w, S0, tol);
                }
                for (p, point) in b.creep_at(i, j, k).expect("an element").iter().enumerate() {
                    let scale = creep_x.abs().max(S0 / E);
                    worst.1 = worst.1.max((point.strain[0] - creep_x).abs() / scale);
                    close(
                        &format!("{label} εc_xx at ({i},{j},{k}) point {p}"),
                        point.strain[0],
                        creep_x,
                        scale,
                        tol,
                    );
                    close(
                        &format!("{label} εc_yy at ({i},{j},{k}) point {p}"),
                        point.strain[1],
                        -0.5 * creep_x,
                        scale,
                        tol,
                    );
                    close(
                        &format!("{label} εc_zz at ({i},{j},{k}) point {p}"),
                        point.strain[2],
                        -0.5 * creep_x,
                        scale,
                        tol,
                    );
                    for (c, g) in point.strain[3..].iter().enumerate() {
                        close(
                            &format!("{label} γc[{c}] at ({i},{j},{k}) point {p}"),
                            *g,
                            0.0,
                            scale,
                            tol,
                        );
                    }
                    close(
                        &format!("{label} ε̄c at ({i},{j},{k}) point {p}"),
                        point.equivalent,
                        creep_x.abs(),
                        scale,
                        tol,
                    );
                }
            }
        }
    }
    worst
}

/// **A bar under a dead load creeps at Norton's rate, and the stretch is elastic plus creep.**
///
/// A traction `σ` on the high face is a uniaxial stress `σ` that creep cannot change: equilibrium
/// fixes it. So every point creeps at `A'σⁿ` through every step, the backward-Euler step is exact,
/// and after time `t`
///
/// ```text
///   εc = A'σⁿ t,   εxx = σ/E + εc,   εyy = −νσ/E − εc/2,   ε_vol = (1 − 2ν)σ/E
/// ```
///
/// — creep keeps volume. The load's work is `σ²/2E` per unit volume for the elastic stretch it rose
/// with, and `σ εc` for the creep it then rode down; the creep took `σ εc` and turned it to heat.
///
/// Each step is solved to `1e-10` of the load, and a step starts from where the last one stopped,
/// so ten of them are held to `1e-9`. Measured, the stretch drifts by about `1e-11` of `σ/E` a step
/// and ends `1.2e-10` off.
#[test]
fn a_dead_load_creeps_at_nortons_rate() {
    let n = 5.0;
    // `A'σⁿ = 1e-6 /s`, so a point's disturbance relaxes in `σ/(3μ n A'σⁿ)`, about 90 s: steps of
    // 20 s take thirteen passes each, measured.
    let a_prime = 1e-6 / S0.powf(n);
    let counts = (3, 2, 2);
    let mut b = bar(counts, law(n, a_prime));
    b.pull(Face::XHigh, Pressure::from_si(S0));
    assert!(b.solve(TOL), "the elastic load");
    let volume = (counts.0 * counts.1 * counts.2) as f64 * CELL.powi(3);
    let dt = 20.0;
    let mut worst = (0.0f64, 0.0f64);
    for k in 1..=10 {
        step(&mut b, dt, &format!("step {k}"));
        let creep = a_prime * S0.powf(n) * dt * k as f64;
        let label = format!("after {k} steps");
        let w = uniform(&b, &label, [S0, 0.0, 0.0, 0.0, 0.0, 0.0], creep, 1e-9);
        worst = (worst.0.max(w.0), worst.1.max(w.1));
        close(
            &format!("{label}: εxx"),
            b.mean_strain(0),
            S0 / E + creep,
            S0 / E,
            1e-9,
        );
        close(
            &format!("{label}: εyy"),
            b.mean_strain(1),
            -NU * S0 / E - 0.5 * creep,
            S0 / E,
            1e-9,
        );
        close(
            &format!("{label}: volume"),
            b.volumetric_strain(),
            (1.0 - 2.0 * NU) * S0 / E,
            S0 / E,
            1e-9,
        );
        let elastic = S0 * S0 / (2.0 * E) * volume;
        close(
            &format!("{label}: creep work"),
            b.creep_work().to_si(),
            S0 * creep * volume,
            elastic,
            1e-9,
        );
        close(
            &format!("{label}: work in"),
            b.work_in().to_si(),
            elastic + S0 * creep * volume,
            elastic,
            1e-9,
        );
        println!(
            "  step {k}: {} passes, εc {creep:.3e}, εxx off {:.2e}",
            b.iterations(),
            (b.mean_strain(0) - S0 / E - creep).abs() / (S0 / E)
        );
    }
    println!(
        "  worst stress {:.2e} of σ0, worst εc {:.2e}",
        worst.0, worst.1
    );
    let creep = a_prime * S0.powf(n) * dt * 10.0;
    assert!(b.peak_creep_strain().0 > 0.0);
    // **Solved again with no time, it stays where it crept**, which is what a coupling that
    // re-solves between steps does. A solve that dropped the creep strain's load would spring the
    // bar back to its elastic stretch.
    let kept = (b.creep_at(1, 1, 1), b.creep_work());
    assert!(b.solve(TOL), "solved again");
    assert_eq!((b.creep_at(1, 1, 1), b.creep_work()), kept, "solved again");
    uniform(
        &b,
        "solved again",
        [S0, 0.0, 0.0, 0.0, 0.0, 0.0],
        creep,
        1e-9,
    );
    close(
        "solved again: εxx",
        b.mean_strain(0),
        S0 / E + creep,
        S0 / E,
        1e-9,
    );
    // **A step past what the iteration can carry is refused and not taken**: at `10⁴` of a point's
    // relaxation time the passes run out, the body says so, and it keeps the creep it had.
    assert!(!b.advance(Time::from_si(1e6), TOL), "a step of 1e4 τ");
    assert!(!b.converged());
    assert_eq!(b.iterations(), 4096);
    assert_eq!(
        (b.creep_at(1, 1, 1), b.creep_work()),
        kept,
        "the refused step"
    );
}

/// **A bar held at its length relaxes along the recurrence, and its books close.**
///
/// Held at a strain `ε`, the stress is uniaxial and `σ = E(ε − εc)`, so a step of backward Euler at
/// `n = 1` is `σ' = σ − E A' Δt σ'`:
///
/// ```text
///   σ_N = σ0 / (1 + E A' Δt)ᴺ,     εc_N = ε − σ_N / E
/// ```
///
/// exactly, at any `Δt` — with **`E`**, the stiffness of a bar whose sides are free, where a point
/// held in all six components relaxes against `3μ`. A body that relaxed against the point's
/// stiffness would be off by `3μ/E − 1 = 10%` of the rate.
///
/// The books: no load did any work after the first solve, so the work taken in stays the strain
/// energy put in then, `σ0²/2E` a unit volume, and every joule the bar loses is creep work,
/// `(σ0² − σ_N²)/2E`. Each step's creep work is taken at `½(σ + σ')·Δεc`, exactly the
/// `−ΔU = (σ + σ')Δεc/2` the step released; at the end-of-step stress alone it would have been
/// short by `EΔεc²/2` a step, 11% of the whole here. Both sides are read from the solve's own
/// counters.
#[test]
fn a_held_bar_relaxes_along_the_recurrence() {
    let tau = 100.0;
    let a_prime = 1.0 / (E * tau);
    let counts = (2, 1, 2);
    let length = counts.0 as f64 * CELL;
    let area = (counts.1 * counts.2) as f64 * CELL * CELL;
    let volume = area * length;
    let strain = S0 / E;
    let mut b = bar(counts, law(1.0, a_prime));
    b.displace(Face::XHigh, Length::from_si(strain * length));
    assert!(b.solve(TOL));
    let first = S0 * S0 / (2.0 * E) * volume;
    close(
        "the first solve's work",
        b.work_in().to_si(),
        first,
        first,
        1e-9,
    );
    let dt = 25.0;
    let mut sigma = S0;
    let mut worst = (0.0f64, 0.0f64);
    let mut most = 0;
    for k in 1..=20 {
        step(&mut b, dt, &format!("step {k}"));
        most = most.max(b.iterations());
        let next = S0 / (1.0 + dt / tau).powi(k);
        sigma = next;
        let creep_work = first - sigma * sigma / (2.0 * E) * volume;
        let label = format!("after {k} steps");
        let w = uniform(
            &b,
            &label,
            [sigma, 0.0, 0.0, 0.0, 0.0, 0.0],
            strain - sigma / E,
            1e-9,
        );
        worst = (worst.0.max(w.0), worst.1.max(w.1));
        close(
            &format!("{label}: reaction"),
            b.normal_reaction(Face::XHigh).to_si(),
            sigma * area,
            S0 * area,
            1e-9,
        );
        close(
            &format!("{label}: volume"),
            b.volumetric_strain(),
            (1.0 - 2.0 * NU) * sigma / E,
            S0 / E,
            1e-9,
        );
        close(
            &format!("{label}: creep work"),
            b.creep_work().to_si(),
            creep_work,
            first,
            1e-9,
        );
        close(
            &format!("{label}: work in"),
            b.work_in().to_si(),
            first,
            first,
            1e-9,
        );
    }
    println!(
        "  σ fell to {:.3e} of σ0; most passes {most}; worst stress {:.2e}, worst εc {:.2e}",
        sigma / S0,
        worst.0,
        worst.1
    );
    // The relaxation is most of the way down, so a body that did not relax would fail above.
    assert!(sigma < 0.02 * S0);
}

/// **A column that cannot spread creeps element by element at each one's own temperature.**
///
/// On rollers at all four sides, one element wide, nothing moves sideways: `εyy = εzz = 0`. Under a
/// dead load `σ` along `x` every element carries `σxx = σ` — they are in series — and the creep
/// strain `(c, −c/2, −c/2)` is held sideways by the rollers, so the elastic strain is
/// `(e − c, c/2, c/2)` and
///
/// ```text
///   σxx = λe + 2μ(e − c) = σ,   σyy = λe + μc,   q = σxx − σyy = q0 − k c,
///   q0 = 2μσ/(λ + 2μ),          k = μ(3λ + 2μ)/(λ + 2μ)
/// ```
///
/// Creep relaxes the deviator toward a hydrostatic state, against a stiffness `k` that is neither
/// `E` nor `3μ`. At `n = 1` the step is `q' = q/(1 + k A'Δt)`, so after `N` steps each element is
/// at `q0/(1 + k A'_e Δt)ᴺ` with **its own** `A'_e = A exp(−Q/RT_e)` — four elements at four
/// temperatures, every one a different closed form, none of them reachable by reading another
/// element's temperature.
#[test]
fn a_column_creeps_element_by_element_at_its_own_temperature() {
    let (lambda, mu) = lame();
    let k = mu * (3.0 * lambda + 2.0 * mu) / (lambda + 2.0 * mu);
    // `k A' Δt = 0.2` at `T0`; the hottest element runs several times faster.
    let dt = 10.0;
    let a_prime = 0.2 / (k * dt);
    let counts = (4, 1, 1);
    let mut b = Block::new("column", counts, Length::from_si(CELL), solder());
    assert!(b.set_creep(solder(), law(1.0, a_prime)));
    let temperature = |e_x: usize| 320.0 + 20.0 * e_x as f64;
    assert!(b.set_temperature(|i, _, _| Temperature::kelvin(temperature(i))));
    for face in [Face::XLow, Face::YLow, Face::YHigh, Face::ZLow, Face::ZHigh] {
        b.roller(face);
    }
    b.pull(Face::XHigh, Pressure::from_si(S0));
    assert!(b.solve(TOL));
    let q0 = 2.0 * mu * S0 / (lambda + 2.0 * mu);
    let steps = 12;
    for s in 1..=steps {
        step(&mut b, dt, &format!("step {s}"));
    }
    let mut spread = (f64::INFINITY, 0.0f64);
    for i in 0..counts.0 {
        let a = a_prime_at(a_prime, temperature(i));
        let q = q0 / (1.0 + k * a * dt).powi(steps);
        let c = (q0 - q) / k;
        spread = (spread.0.min(c), spread.1.max(c));
        let label = format!("element {i} at {} K", temperature(i));
        let s = b.stress_at(i, 0, 0).expect("an element");
        close(&format!("{label}: σxx"), s.xx.to_si(), S0, S0, 1e-9);
        close(&format!("{label}: σyy"), s.yy.to_si(), S0 - q, S0, 1e-9);
        close(&format!("{label}: σzz"), s.zz.to_si(), S0 - q, S0, 1e-9);
        for (p, point) in b.creep_at(i, 0, 0).expect("an element").iter().enumerate() {
            close(
                &format!("{label} point {p}: εc_xx"),
                point.strain[0],
                c,
                c,
                1e-9,
            );
            close(
                &format!("{label} point {p}: ε̄c"),
                point.equivalent,
                c,
                c,
                1e-9,
            );
        }
        println!(
            "  {label}: k A' Δt {:.3}, q/q0 {:.4}, εc {c:.4e}",
            k * a * dt,
            q / q0
        );
    }
    // The temperatures made a difference the closed forms can see: the creep strains are not one
    // number, and the hottest element is where the body says the most creep is.
    assert!(spread.1 > 2.0 * spread.0, "spread {spread:?}");
    let (peak, at) = b.peak_creep_strain();
    assert_eq!(at, [3, 0, 0], "the peak's element");
    close("the peak", peak, spread.1, spread.1, 1e-9);
    assert_eq!(b.temperature_at(3, 0, 0), Some(Temperature::kelvin(380.0)));
}

/// The moment a beam of `depth` elements carries after `t` at `n = 5`, over the one it started
/// with, on the **plane-section fibre** model: each fibre held at its strain `κy` relaxes as the
/// held bar does, `σ(t)^{1−n} = σ0^{1−n} + (n−1)E A' t`, sampled at the elements' Gauss heights.
fn fibre_moment(depth: usize, d: f64, a_prime: f64, n: f64, t: f64) -> f64 {
    let h = d / depth as f64;
    let g = h / (2.0 * 3f64.sqrt());
    let (mut m0, mut m) = (0.0, 0.0);
    for j in 0..depth {
        for y in [(j as f64 + 0.5) * h - g, (j as f64 + 0.5) * h + g] {
            let y = y - 0.5 * d;
            let s0 = S0 * y / (0.5 * d);
            let s = (s0.abs().powf(1.0 - n) + (n - 1.0) * E * a_prime * t).powf(1.0 / (1.0 - n));
            m0 += s0 * y;
            m += s * s0.signum() * y;
        }
    }
    m / m0
}

/// **A beam held bent relaxes at first order in the step, to the fibre form at second order in the
/// cell**, where the stress is not uniform.
///
/// Turned to a curvature and held, every fibre relaxes from its own stress at its own rate — at
/// `n = 5` the outer fibres many times faster than the inner — so the points of one element differ
/// and the structural solve couples them.
///
/// **The order in the step.** The moment after a fixed time, at step counts doubling from 4 to 256:
/// successive differences fall by two a halving at first order. Measured, the ratios are 1.886,
/// 1.889, 1.896, 1.910 and 1.929, approaching two slowly because the outer fibre relaxes in about a
/// second and even the finest step is longer than that; the line is drawn at the last within 0.1 of
/// two and every one rising.
///
/// **The value.** Plane sections relaxing fibre by fibre is not exact in three dimensions — a fibre
/// that creeps narrows by an amount not linear in its height, the reason `a_beam_bent_past_yield.rs`
/// gives — but what it leaves out vanishes with the cell, and so does the element's own error. The
/// step's limit, extrapolated from 128 and 256 steps, is held against the fibre form sampled at the
/// same Gauss heights: measured `2.67e-2` above it four elements deep and `5.39e-3` eight deep, a
/// ratio of 4.95, so second order in the cell. It barely depends on `ν` (`2.39e-2` four deep at
/// `0.499`), so it is the mesh and not the narrowing. Held: both above, the ratio at least three,
/// the finer within one percent. A creep rate wrong by a tenth moves the fibre form by 2%, and the
/// finer mesh then fails.
#[test]
fn a_beam_held_bent_relaxes_at_first_order_to_the_fibre_form() {
    let n = 5.0;
    let d = 4e-3;
    // The outer fibre at `S0`, relaxing at `A'S0ⁿ = 1e-4 /s`.
    let a_prime = 1e-4 / S0.powf(n);
    let kappa = 2.0 * S0 / (E * d);
    let span = 400.0;
    let run = |depth: usize, steps: usize| -> (f64, Block) {
        let mut b = Block::new(
            "beam",
            (1, depth, depth / 2),
            Length::from_si(d / depth as f64),
            solder(),
        );
        assert!(b.set_creep(solder(), law(n, a_prime)));
        assert!(b.set_temperature(|_, _, _| Temperature::kelvin(T0)));
        b.roller(Face::XLow);
        b.roller(Face::ZLow);
        b.pin(0, depth / 2, 0);
        let length = b.cell().to_si();
        assert!(b.turn(Face::XHigh, Axis::Z, kappa * length));
        assert!(b.solve(TOL));
        let start = b.moment(Face::XHigh).z;
        let mut most = 0;
        for s in 1..=steps {
            step(
                &mut b,
                span / steps as f64,
                &format!("{depth} deep, {steps} steps, step {s}"),
            );
            most = most.max(b.iterations());
        }
        let end = b.moment(Face::XHigh).z;
        println!(
            "  {depth} deep, {steps} steps: M/M0 {:.6}, most passes {most}",
            end / start
        );
        assert!(end > 0.0 && end < start, "relaxed, not reversed");
        (end / start, b)
    };
    let runs: Vec<(f64, Block)> = [4usize, 8, 16, 32, 64, 128, 256]
        .iter()
        .map(|s| run(4, *s))
        .collect();
    let m: Vec<f64> = runs.iter().map(|r| r.0).collect();
    let diff: Vec<f64> = m.windows(2).map(|w| w[1] - w[0]).collect();
    let ratios: Vec<f64> = diff.windows(2).map(|w| w[0] / w[1]).collect();
    println!("  differences {diff:?}, ratios {ratios:.4?}");
    for w in ratios.windows(2) {
        assert!(w[1] > w[0], "ratios rising: {ratios:?}");
    }
    let last = *ratios.last().expect("ratios");
    assert!((last - 2.0).abs() < 0.1, "first order: {ratios:?}");

    // **Each point creeps at its own height.** In `plastic_at`'s order a point's `y` side is bit 1
    // of its index. The element below the neutral axis is in tension and its lower points, further
    // out, have crept further; the one above is in compression, its upper points further.
    let bent = &runs[5].1;
    for (row, sign, outer) in [(1usize, 1.0, 0usize), (2, -1.0, 1)] {
        let points = bent.creep_at(0, row, 0).expect("an element");
        for (p, point) in points.iter().enumerate() {
            let here = sign * point.strain[0];
            assert!(here > 0.0, "row {row} point {p}: {:e}", point.strain[0]);
            let partner = points[p ^ 2].strain[0] * sign;
            if (p >> 1) & 1 == outer {
                assert!(
                    here > 2.0 * partner,
                    "row {row} point {p}: {here:e} against {partner:e}"
                );
            }
        }
    }

    // The value, against the fibre form, at two meshes.
    let limit = |coarse: f64, fine: f64| fine + (fine - coarse);
    let four = limit(m[5], m[6]) / fibre_moment(4, d, a_prime, n, span) - 1.0;
    let eight = {
        let (coarse, fine) = (run(8, 128).0, run(8, 256).0);
        limit(coarse, fine) / fibre_moment(8, d, a_prime, n, span) - 1.0
    };
    println!("  against the fibre form: {four:.3e} four deep, {eight:.3e} eight deep");
    assert!(
        four > 0.0 && eight > 0.0,
        "above the fibre form: {four:e} {eight:e}"
    );
    assert!(
        four / eight >= 3.0,
        "second order in the cell: {four:e} {eight:e}"
    );
    assert!(eight < 1e-2, "eight deep: {eight:e}");
}

/// **A body that creeps but is only ever solved is the mean-dilatation body, bit for bit**: a solve
/// is a step of no time. And for a body that does not creep, a step of any time is a solve.
#[test]
fn a_step_of_no_time_is_a_solve_and_a_body_that_cannot_creep_ignores_the_time() {
    let build = |creeps: bool| {
        let mut b = Block::new("cantilever", (4, 2, 3), Length::from_si(CELL), solder());
        if creeps {
            assert!(b.set_creep(solder(), law(5.0, 1e-42)));
            assert!(b.set_temperature(|i, _, _| Temperature::kelvin(300.0 + i as f64)));
        } else {
            b.set_formulation(Formulation::MeanDilatation);
        }
        b.clamp(Face::XLow);
        b.traction(Face::XHigh, glam::DVec3::new(-3e6, 1e6, 2e5));
        b.stress_free_strain(|i, j, k| 1e-4 * (i as f64 - 0.5 * j as f64 + 0.25 * k as f64));
        b
    };
    let mut plain = build(false);
    assert!(plain.solve(TOL));
    let mut solved = build(true);
    assert!(solved.solve(TOL));
    let mut stepped = build(true);
    assert!(stepped.advance(Time::from_si(0.0), TOL));
    // And after every stiffness is rebuilt, which a material that creeps survives with the mean
    // dilatation whatever the block's own formulation says.
    let mut rebuilt = build(true);
    rebuilt.set_formulation(Formulation::MeanDilatation);
    rebuilt.set_formulation(Formulation::Full);
    assert!(rebuilt.solve(TOL));
    for (label, b) in [
        ("solved", &solved),
        ("stepped by nothing", &stepped),
        ("rebuilt", &rebuilt),
    ] {
        same_bits(label, &plain, b);
        assert_eq!(b.peak_creep_strain().0, 0.0, "{label}");
        assert_eq!(b.creep_work().to_si(), 0.0, "{label}");
    }
    // A body that cannot creep steps by solving: the time is not read.
    let mut long = build(false);
    assert!(long.advance(Time::from_si(1e9), TOL));
    same_bits("a plain body stepped", &plain, &long);
    // Nor by one that yields, where the time is not read either.
    let yielding = |b: &mut Block| {
        let metal = Yield::new(Pressure::from_si(2e6), Pressure::from_si(1e10)).expect("a yield");
        assert!(b.set_yield(solder(), metal));
    };
    let mut a = build(false);
    yielding(&mut a);
    assert!(a.solve(TOL));
    let mut c = build(false);
    yielding(&mut c);
    assert!(c.advance(Time::from_si(1e9), TOL));
    assert!(a.peak_plastic_strain().0 > 0.0, "the yielding body flowed");
    same_bits("a yielding body stepped", &a, &c);
    assert_eq!(a.plastic_at(1, 1, 1), c.plastic_at(1, 1, 1));
    // And the stress it carried was real.
    assert!(plain.peak_von_mises().0.to_si() > 1e6);
    // A step that does creep moves it, so the comparisons above could have failed.
    assert!(solved.advance(Time::from_si(1e3), TOL));
    assert!(solved.peak_creep_strain().0 > 0.0);
    assert_ne!(
        solved.displacement_at(4, 2, 3),
        plain.displacement_at(4, 2, 3)
    );
}

fn same_bits(label: &str, plain: &Block, other: &Block) {
    assert_eq!(
        plain.residual().to_bits(),
        other.residual().to_bits(),
        "{label}: residual"
    );
    let (nx, ny, nz) = plain.node_counts();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                assert_eq!(
                    plain.displacement_at(i, j, k).to_si(),
                    other.displacement_at(i, j, k).to_si(),
                    "{label}: displacement at ({i},{j},{k})"
                );
            }
        }
    }
    let (ex, ey, ez) = plain.elements();
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                assert_eq!(
                    plain.stress_at(i, j, k),
                    other.stress_at(i, j, k),
                    "{label}: ({i},{j},{k})"
                );
            }
        }
    }
    assert_eq!(
        plain.strain_energy(),
        other.strain_energy(),
        "{label}: energy"
    );
    for face in [Face::XLow, Face::XHigh] {
        assert_eq!(
            plain.reaction(face),
            other.reaction(face),
            "{label}: {face:?}"
        );
    }
}

/// **A step taken back leaves the creep it found**, and the temperature it was taken at.
#[test]
fn a_restored_step_leaves_the_creep_it_found() {
    let a_prime = 1.0 / (E * 100.0);
    let mut b = bar((2, 1, 1), law(1.0, a_prime));
    b.displace(Face::XHigh, Length::from_si(S0 / E * 2.0 * CELL));
    assert!(b.solve(TOL));
    step(&mut b, 30.0, "first");
    let kept = (
        b.creep_at(1, 0, 0),
        b.creep_work(),
        b.work_in(),
        b.temperature_at(0, 0, 0),
    );
    b.checkpoint();
    assert!(b.set_temperature(|_, _, _| Temperature::kelvin(400.0)));
    step(&mut b, 30.0, "second");
    assert_ne!(b.creep_at(1, 0, 0), kept.0, "the second step crept");
    b.restore();
    assert_eq!(
        (
            b.creep_at(1, 0, 0),
            b.creep_work(),
            b.work_in(),
            b.temperature_at(0, 0, 0)
        ),
        kept
    );
}

/// **A creep law given after a checkpoint survives the restore**, because it is a property of the
/// body and not of its state — and the body restored to before it had any history still creeps
/// from nothing.
#[test]
fn a_creep_law_given_after_a_checkpoint_survives_the_restore() {
    let creep = law(1.0, 1.0 / (E * 100.0));
    let mut b = Block::new("bar", (2, 1, 1), Length::from_si(CELL), solder());
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    b.checkpoint();
    assert!(b.set_creep(solder(), creep));
    b.restore();
    assert_eq!(b.creep_of(solder()), Some(creep));
    assert!(b.set_temperature(|_, _, _| Temperature::kelvin(T0)));
    b.pull(Face::XHigh, Pressure::from_si(S0));
    assert!(b.solve(TOL));
    step(&mut b, 10.0, "restored");
    // A dead load at `n = 1`: `A'S0 · 10 s` exactly.
    let creep_x = S0 / (E * 100.0) * 10.0;
    uniform(&b, "restored", [S0, 0.0, 0.0, 0.0, 0.0, 0.0], creep_x, 1e-9);
}

/// **Every element reads its own temperature, along every axis.** A block of `(3, 2, 2)` with a
/// different temperature in each element gives each one back where it was put; and with every
/// element at 1 K but one, only that one creeps. At 1 K, `exp(−Q/RT)` is `exp(−6014)`, which is
/// zero in a double, so the rest creep by exactly nothing — and the one that creeps is off every
/// axis's low edge, so no index that confuses two axes can find it.
#[test]
fn every_element_reads_its_own_temperature() {
    let counts = (3, 2, 2);
    let mut b = Block::new("block", counts, Length::from_si(CELL), solder());
    assert!(b.set_creep(solder(), law(1.0, 1.0 / (E * 100.0))));
    let t = |i: usize, j: usize, k: usize| 300.0 + i as f64 + 10.0 * j as f64 + 100.0 * k as f64;
    assert!(b.set_temperature(|i, j, k| Temperature::kelvin(t(i, j, k))));
    for k in 0..counts.2 {
        for j in 0..counts.1 {
            for i in 0..counts.0 {
                assert_eq!(
                    b.temperature_at(i, j, k),
                    Some(Temperature::kelvin(t(i, j, k))),
                    "({i},{j},{k})"
                );
            }
        }
    }
    let hot = (2, 1, 1);
    assert!(b.set_temperature(|i, j, k| {
        Temperature::kelvin(if (i, j, k) == hot { T0 } else { 1.0 })
    }));
    b.clamp(Face::XLow);
    b.traction(Face::XHigh, glam::DVec3::new(S0, 0.2 * S0, 0.1 * S0));
    assert!(b.solve(TOL));
    step(&mut b, 30.0, "one element hot");
    for k in 0..counts.2 {
        for j in 0..counts.1 {
            for i in 0..counts.0 {
                let crept = b.creep_at(i, j, k).expect("an element");
                if (i, j, k) == hot {
                    assert!(crept.iter().all(|p| p.equivalent > 0.0), "the hot element");
                } else {
                    assert_eq!(crept, [Default::default(); 8], "({i},{j},{k})");
                }
            }
        }
    }
    assert_eq!(b.peak_creep_strain().1, [2, 1, 1]);
}

/// **An element made of something else forgets what it crept**: the creep strain was the old
/// material's history, and the new one does not creep at all.
#[test]
fn an_element_made_of_something_else_forgets_what_it_crept() {
    let mut b = bar((2, 1, 1), law(1.0, 1.0 / (E * 100.0)));
    b.pull(Face::XHigh, Pressure::from_si(S0));
    assert!(b.solve(TOL));
    step(&mut b, 30.0, "a step");
    assert!(b.creep_at(0, 0, 0).expect("an element")[0].equivalent > 0.0);
    assert_eq!(b.fill(Elastic::aluminium_6061(), |i, _, _| i == 0), 1);
    assert_eq!(
        b.creep_at(0, 0, 0),
        Some(Default::default()),
        "the filled element"
    );
    assert!(b.creep_at(1, 0, 0).expect("an element")[0].equivalent > 0.0);
}

/// **What cannot be stepped is refused, and says so.**
#[test]
fn what_cannot_creep_is_refused() {
    let creep = law(5.0, 1e-40);
    let mut b = Block::new("b", (2, 1, 1), Length::from_si(CELL), solder());
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    b.pull(Face::XHigh, Pressure::from_si(S0));
    // A material the block is not made of.
    let other = Elastic::aluminium_6061();
    assert!(!b.set_creep(other, creep));
    assert_eq!(b.creep_of(other), None);
    // One that yields cannot also creep, and one that creeps cannot also yield — not yet.
    let metal = Yield::new(Pressure::from_si(3e7), Pressure::from_si(0.0)).expect("a yield");
    let mut y = b.clone();
    assert!(y.set_yield(solder(), metal));
    assert!(!y.set_creep(solder(), creep));
    assert_eq!(y.creep_of(solder()), None);
    assert_eq!(b.diagnostics(), &["residual"]);
    assert!(b.set_creep(solder(), creep));
    assert_eq!(b.creep_of(solder()), Some(creep));
    assert!(!b.set_yield(solder(), metal));
    assert_eq!(b.yield_of(solder()), None);
    // No temperature: a solve is fine, a step of time is not, and the domain names why.
    assert_eq!(b.temperature_at(0, 0, 0), None);
    assert!(b.advance(Time::from_si(0.0), TOL));
    let before = b.displacement_at(2, 1, 1);
    assert!(!b.advance(Time::from_si(1.0), TOL));
    assert_eq!(b.displacement_at(2, 1, 1), before);
    let err = b
        .step(Time::from_si(0.0), Time::from_si(1.0), &mut Exchange::new())
        .expect_err("no temperature");
    assert_eq!(err.quantity, "creep temperature");
    // A step of no time reads no temperature, through the domain as through `advance`.
    assert!(b
        .step(Time::from_si(0.0), Time::from_si(0.0), &mut Exchange::new())
        .is_ok());
    // A temperature that is not one is refused whole, and nothing changes.
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(
            !b.set_temperature(|i, _, _| Temperature::kelvin(if i == 1 { bad } else { 300.0 })),
            "a temperature of {bad}"
        );
        assert_eq!(b.temperature_at(0, 0, 0), None, "kept after {bad}");
    }
    assert!(b.set_temperature(|_, _, _| Temperature::kelvin(T0)));
    assert_eq!(b.temperature_at(2, 0, 0), None, "outside the block");
    // A time that is not one is refused, by `advance` and by the domain under its own name.
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(!b.advance(Time::from_si(bad), TOL), "a step of {bad}");
        let err = b
            .step(Time::from_si(0.0), Time::from_si(bad), &mut Exchange::new())
            .expect_err("a time that is not one");
        assert_eq!(err.quantity, "time step", "the name for a step of {bad}");
    }
    assert_eq!(b.peak_creep_strain().0, 0.0, "nothing refused crept");
    // A body that cannot creep reads no time at all, as it never did.
    let mut plain = Block::new("plain", (2, 1, 1), Length::from_si(CELL), solder());
    plain.roller(Face::XLow);
    plain.roller(Face::YLow);
    plain.roller(Face::ZLow);
    plain.pull(Face::XHigh, Pressure::from_si(S0));
    assert!(plain
        .step(
            Time::from_si(0.0),
            Time::from_si(f64::NAN),
            &mut Exchange::new()
        )
        .is_ok());
    // **The domain's step is a step of its `dt`**: one second at a dead load, where backward Euler
    // is exact, creeps `A'S0⁵ · 1 s = 1e-40 · (2e7)⁵ = 3.2e-4` — not half of it and not twice.
    assert!(b
        .step(Time::from_si(0.0), Time::from_si(1.0), &mut Exchange::new())
        .is_ok());
    close(
        "a step of one second",
        b.peak_creep_strain().0,
        3.2e-4,
        3.2e-4,
        1e-9,
    );
    // A body that creeps says how far, what it cost, and how many passes it took.
    let readings = b.readings();
    let read = |label: &str| {
        readings
            .iter()
            .find(|r| r.label == label)
            .map(|r| r.value)
            .unwrap_or_else(|| panic!("{label} in {readings:?}"))
    };
    assert_eq!(read("peak creep strain"), b.peak_creep_strain().0);
    assert!(read("peak creep strain") > 0.0);
    assert_eq!(read("creep work"), b.creep_work().to_si());
    assert_eq!(read("work in"), b.work_in().to_si());
    assert_eq!(read("plastic iterations"), b.iterations() as f64);
    assert!(readings.iter().all(|r| r.label != "peak plastic strain"));
    assert_eq!(b.diagnostics(), &["residual", "plastic iterations"]);
    // The books: what the body holds and what its creep took is what was put in, so the energy
    // entry is nothing, to the rounding of the largest thing added to it — and the creep work is a
    // part of it the audit would miss if it were not booked.
    let ledger = b.ledger();
    let (sum, scale) = (
        ledger.get("energy").expect("energy"),
        ledger.scale_of("energy").expect("a scale"),
    );
    println!(
        "  ledger {sum:.3e} of {scale:.3e}; creep work {:.3e}",
        b.creep_work().to_si()
    );
    assert!(sum.abs() <= 1e-12 * scale, "ledger {sum:e} of {scale:e}");
    assert!(b.creep_work().to_si() > 1e-6 * scale);
}
