//! A block of a metal that both yields and creeps, against the closed forms of three uniaxial
//! tests: a bar drawn past yield at a steady rate, a bar drawn past yield and then held, and a bar
//! hung from a dead load past yield.
//!
//! Every state is **uniform** in each element, so every Gauss point is the material point
//! `a_point_that_yields_and_creeps.rs` checked, and what is measured here is the structural solve:
//! that one point carries both strains, that a stress subtracts both, that a step of no time holds
//! the creep strain as stress-free, and that the books close. Every expected number is derived
//! from `E`, `σy`, `H`, `A'` and `n` alone, with std `powf` and `powi`.

use pantometry_core::{Domain, Exchange};
use pantometry_elastic::{Block, Creep, Elastic, Face, Formulation, Yield};
use pantometry_units::{Density, Length, Pressure, Temperature, Time};

const E: f64 = 40e9;
const NU: f64 = 0.36;
const Q: f64 = 50e3;
const T0: f64 = 350.0;
const R: f64 = 8.314_462_618_153_24;
const CELL: f64 = 1e-3;
const TOL: f64 = 1e-10;
/// The yield strength.
const SY: f64 = 20e6;

fn solder() -> Elastic {
    Elastic::new(Pressure::from_si(E), NU, Density::from_si(7400.0)).expect("a material")
}

fn law(n: f64, a_prime: f64) -> Creep {
    Creep::new(a_prime * (Q / (R * T0)).exp(), n, Q).expect("a creep law")
}

fn metal(hardening: f64) -> Yield {
    Yield::new(Pressure::from_si(SY), Pressure::from_si(hardening)).expect("a yield")
}

/// A bar of `counts` elements on rollers at its three low faces, of a metal that yields by
/// `yielding` and creeps by `creep`, at `T0` throughout.
fn bar(counts: (usize, usize, usize), yielding: Yield, creep: Creep) -> Block {
    let mut b = Block::new("bar", counts, Length::from_si(CELL), solder());
    assert!(b.set_yield(solder(), yielding));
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

/// Every element at the axial stress `sigma` alone, and every Gauss point at the axial plastic
/// strain `plastic_x` and creep strain `creep_x`, each with the lateral `−½` of it, no shear, and
/// an equivalent its axial value.
fn uniform(b: &Block, label: &str, sigma: f64, plastic_x: f64, creep_x: f64, tol: f64) {
    let (ex, ey, ez) = b.elements();
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                let s = b.stress_at(i, j, k).expect("an element");
                let got = [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy].map(|p| p.to_si());
                for (c, g) in got.iter().enumerate() {
                    let want = if c == 0 { sigma } else { 0.0 };
                    close(
                        &format!("{label}: σ[{c}] at ({i},{j},{k})"),
                        *g,
                        want,
                        SY,
                        tol,
                    );
                }
                let points = [
                    ("εp", b.plastic_at(i, j, k).expect("an element"), plastic_x),
                    ("εc", b.creep_at(i, j, k).expect("an element"), creep_x),
                ];
                for (name, state, want) in points {
                    let scale = want.abs().max(SY / E);
                    for (p, point) in state.iter().enumerate() {
                        let at = format!("{label}: {name} at ({i},{j},{k}) point {p}");
                        let axial = [want, -0.5 * want, -0.5 * want, 0.0, 0.0, 0.0];
                        for (c, (g, w)) in point.strain.iter().zip(&axial).enumerate() {
                            close(&format!("{at} [{c}]"), *g, *w, scale, tol);
                        }
                        close(
                            &format!("{at} equivalent"),
                            point.equivalent,
                            want,
                            scale,
                            tol,
                        );
                    }
                }
            }
        }
    }
}

/// **A bar drawn past yield at a steady rate creeps at its yield strength.** With no hardening
/// the surface does not move, so once the bar has yielded every step ends on it: the stress is
/// `σy` and stays there, the creep in a step of `Δt` is Norton's rate at `σy`, `Δt A' σyⁿ`, and
/// the plastic strain takes the rest of the stretch, `δ/L − Δt A' σyⁿ`. After the first solve
/// takes the bar to `ε0` at no time, and `N` steps each draw it `δ` further,
///
/// ```text
///   εc = N Δt A' σyⁿ,     εp = ε0 − σy/E + N (δ/L − Δt A' σyⁿ),
/// ```
///
/// and the energy booked past the elastic energy is the two flows' at `σy`: the
/// plastic work is `σy εp V`, the creep work `σy εc V`. A step that crept first and yielded after
/// would have crept at the stress the creep alone ends at, which is above `σy`.
///
/// Then a solve with no time, the creep strain a stress-free strain to the return: nothing moves.
/// A return that read the creep strain as elastic would see the stress `E εc` above the surface and
/// flow it all.
#[test]
fn a_bar_drawn_past_yield_at_a_steady_rate_creeps_at_its_yield_strength() {
    let (n, a_prime) = (5.0, 1e-40);
    let counts = (2, 1, 1);
    let length = counts.0 as f64 * CELL;
    let volume = length * CELL * CELL;
    let mut b = bar(counts, metal(0.0), law(n, a_prime));
    let e0 = 2.0 * SY / E;
    b.displace(Face::XHigh, Length::from_si(e0 * length));
    assert!(b.solve(TOL), "the first solve");
    uniform(&b, "drawn", SY, e0 - SY / E, 0.0, 1e-9);
    let dt = 0.1;
    let creep_per = dt * a_prime * SY.powf(n);
    let stretch = 4.0 * creep_per;
    let mut most = 0;
    let steps = 8;
    for k in 1..=steps {
        let strain = e0 + k as f64 * stretch;
        b.displace(Face::XHigh, Length::from_si(strain * length));
        if k == steps {
            // The last through the domain, by its `dt`.
            assert!(b
                .step(Time::from_si(0.0), Time::from_si(dt), &mut Exchange::new())
                .is_ok());
        } else {
            step(&mut b, dt, &format!("step {k}"));
        }
        most = most.max(b.iterations());
        let creep = k as f64 * creep_per;
        let plastic = e0 - SY / E + k as f64 * (stretch - creep_per);
        uniform(&b, &format!("after {k} steps"), SY, plastic, creep, 1e-9);
    }
    // Measured 10: held by its grip, the body stiffens against both flows. A fifth more is a
    // slower method, not rounding.
    assert!(most <= 12, "{most} passes");
    let creep = steps as f64 * creep_per;
    let plastic = e0 - SY / E + steps as f64 * (stretch - creep_per);
    close(
        "the plastic work",
        b.plastic_work().to_si(),
        SY * plastic * volume,
        SY * plastic * volume,
        1e-9,
    );
    close(
        "the creep work",
        b.creep_work().to_si(),
        SY * creep * volume,
        SY * creep * volume,
        1e-9,
    );
    let elastic = SY * SY / (2.0 * E) * volume;
    let all = elastic + SY * (plastic + creep) * volume;
    close("the work in", b.work_in().to_si(), all, all, 1e-9);
    // No time: the return holds the creep strain stress-free and nothing flows.
    let crept: Vec<_> = (0..counts.0).map(|i| b.creep_at(i, 0, 0)).collect();
    assert!(b.solve(TOL), "solved again");
    let again: Vec<_> = (0..counts.0).map(|i| b.creep_at(i, 0, 0)).collect();
    assert_eq!(crept, again, "no time, no creep");
    uniform(&b, "solved again", SY, plastic, creep, 1e-9);
}

/// **A bar drawn past yield and then held relaxes from its yield stress along the recurrence.**
/// At `n = 1` with hardening `H`, the first solve takes the bar at `ε0` onto the surface:
/// `E(ε0 − α) = σy + Hα`, so `α = (Eε0 − σy)/(E + H)` and `σ0 = σy + Hα`. Held there, the creep
/// relaxes it inside the surface and the plastic strain never moves again; what is left is the
/// held bar of `a_block_that_creeps.rs`, `σ_N = σ0 / (1 + E A' Δt)^N`, with a stress that subtracts
/// both strains: `εc = ε0 − α − σ_N/E`.
#[test]
fn a_bar_drawn_past_yield_and_held_relaxes_along_the_recurrence() {
    let hardening = E / 10.0;
    let tau = 100.0;
    let a_prime = 1.0 / (E * tau);
    let counts = (2, 1, 2);
    let length = counts.0 as f64 * CELL;
    let area = (counts.1 * counts.2) as f64 * CELL * CELL;
    let mut b = bar(counts, metal(hardening), law(1.0, a_prime));
    let e0 = 2.0 * SY / E;
    b.displace(Face::XHigh, Length::from_si(e0 * length));
    assert!(b.solve(TOL), "the first solve");
    let alpha = (E * e0 - SY) / (E + hardening);
    let sigma0 = SY + hardening * alpha;
    uniform(&b, "drawn", sigma0, alpha, 0.0, 1e-9);
    let flowed: Vec<_> = (0..counts.0)
        .flat_map(|i| (0..counts.2).map(move |k| (i, k)))
        .map(|(i, k)| b.plastic_at(i, 0, k))
        .collect();
    let dt = 25.0;
    for k in 1..=12 {
        step(&mut b, dt, &format!("step {k}"));
        let sigma = sigma0 / (1.0 + dt / tau).powi(k);
        let label = format!("after {k} steps");
        uniform(&b, &label, sigma, alpha, e0 - alpha - sigma / E, 1e-9);
        close(
            &format!("{label}: reaction"),
            b.normal_reaction(Face::XHigh).to_si(),
            sigma * area,
            SY * area,
            1e-9,
        );
    }
    let now: Vec<_> = (0..counts.0)
        .flat_map(|i| (0..counts.2).map(move |k| (i, k)))
        .map(|(i, k)| b.plastic_at(i, 0, k))
        .collect();
    assert_eq!(flowed, now, "inside the surface nothing flows");
    // The books. The plastic flow was all in the first solve, along a surface that grew from `σy`
    // to `σ0`: `½(σy + σ0) α V`. The creep, at `n = 1` with every point uniaxial, books at the mean
    // of each step's two stresses, and the sum telescopes: `(σ0² − σ_N²)/2E · V`, the elastic
    // energy the held bar lost. Booked at the end stress alone it would be `1/(1 + EA'Δt/2)` of it.
    let volume = area * length;
    let plastic_work = 0.5 * (SY + sigma0) * alpha * volume;
    close(
        "the plastic work",
        b.plastic_work().to_si(),
        plastic_work,
        plastic_work,
        1e-9,
    );
    let sigma = sigma0 / (1.0 + dt / tau).powi(12);
    let creep_work = (sigma0 * sigma0 - sigma * sigma) / (2.0 * E) * volume;
    close(
        "the creep work",
        b.creep_work().to_si(),
        creep_work,
        creep_work,
        1e-9,
    );
}

/// **A bar hung from a dead load past yield flows once and creeps at Norton's rate.** The load
/// fixes the stress at `S`, so the first step — taken from the unloaded bar, with both flows in
/// it — ends on the surface at `S`: `Δp = (S − σy)/H`. Every later step starts on that surface
/// and creeps it no further, and the creep at a stress that does not change is exact:
///
/// ```text
///   εp = (S − σy)/H,     εc = N Δt A' Sⁿ,     u = L (S/E + εp + εc).
/// ```
#[test]
fn a_bar_hung_from_a_dead_load_past_yield_flows_once_and_creeps_at_nortons_rate() {
    let hardening = E;
    let (n, a_prime) = (5.0, 1e-40);
    let load = 1.5 * SY;
    let counts = (2, 1, 1);
    let length = counts.0 as f64 * CELL;
    let mut b = bar(counts, metal(hardening), law(n, a_prime));
    b.pull(Face::XHigh, Pressure::from_si(load));
    let dt = 0.01;
    let creep_per = dt * a_prime * load.powf(n);
    let plastic = (load - SY) / hardening;
    let mut most = 0;
    for k in 1..=6 {
        step(&mut b, dt, &format!("step {k}"));
        most = most.max(b.iterations());
        let creep = k as f64 * creep_per;
        let label = format!("after {k} steps");
        uniform(&b, &label, load, plastic, creep, 1e-9);
        let u = length * (load / E + plastic + creep);
        close(
            &format!("{label}: the stretch"),
            b.displacement_at(counts.0, 0, 0).x().to_si(),
            u,
            u,
            1e-9,
        );
        // The books. The plastic flow, all in the first step, along a surface that grew from `σy`
        // to `S`: `½(σy + S) εp V`. The creep at the mean of each step's start and end stress: the
        // first step starts unloaded, `½ S Δc`, and every later one at `S`, `S Δc`.
        let volume = length * CELL * CELL;
        let plastic_work = 0.5 * (SY + load) * plastic * volume;
        close(
            &format!("{label}: the plastic work"),
            b.plastic_work().to_si(),
            plastic_work,
            plastic_work,
            1e-9,
        );
        let creep_work = load * creep_per * (k as f64 - 0.5) * volume;
        close(
            &format!("{label}: the creep work"),
            b.creep_work().to_si(),
            creep_work,
            creep_work,
            1e-9,
        );
    }
    // Measured 39, in the first step, where both flows carry a dead load. A fifth more is a
    // slower method, not rounding.
    assert!(most <= 48, "{most} passes");
}

/// **Each element creeps at its own temperature while it yields.** A dead load past yield on a bar
/// of two elements in series, one at `T0` and one at 1 K, where `exp(−Q/RT)` is zero in a double:
/// both flow, the hot one creeps and the cold one creeps by exactly nothing.
///
/// No closed form for the amounts, and none is claimed. The two share a face, and the hot one
/// narrows as it creeps while the cold one does not, so the face carries a lateral stress and
/// neither element is the uniaxial bar — measured, the cold one's plastic strain is 0.4% short of
/// `(S − σy)/H`. What this checks is which element reads which temperature.
#[test]
fn each_element_creeps_at_its_own_temperature_while_it_yields() {
    let mut b = bar((2, 1, 1), metal(E), law(5.0, 1e-40));
    assert!(b.set_temperature(|i, _, _| Temperature::kelvin(if i == 1 { T0 } else { 1.0 })));
    b.pull(Face::XHigh, Pressure::from_si(1.5 * SY));
    for k in 1..=4 {
        step(&mut b, 0.01, &format!("step {k}"));
    }
    for (i, hot) in [(0, false), (1, true)] {
        let flowed = b.plastic_at(i, 0, 0).expect("an element");
        let crept = b.creep_at(i, 0, 0).expect("an element");
        for p in 0..8 {
            assert!(flowed[p].equivalent > 0.0, "element {i} point {p} flowed");
            if hot {
                assert!(
                    crept[p].equivalent > 0.0,
                    "element {i} point {p}: hot, crept"
                );
            } else {
                assert_eq!(crept[p], Default::default(), "element {i} point {p}: cold");
            }
        }
    }
    // A converged state on the surface is a fixed point of a solve of no time, here where no two
    // points carry the same strains: each point's return reads its own creep strain as
    // stress-free, and one that read another point's would be pushed over its surface and flow.
    let before: Vec<_> = (0..2)
        .map(|i| (b.plastic_at(i, 0, 0), b.creep_at(i, 0, 0)))
        .collect();
    assert!(b.solve(TOL), "solved at no time");
    for (i, (flowed, crept)) in before.into_iter().enumerate() {
        assert_eq!(b.creep_at(i, 0, 0), crept, "element {i}: no time, no creep");
        let (now, was) = (
            b.plastic_at(i, 0, 0).expect("an element"),
            flowed.expect("an element"),
        );
        for p in 0..8 {
            for c in 0..6 {
                close(
                    &format!("element {i} point {p}: εp[{c}] solved again"),
                    now[p].strain[c],
                    was[p].strain[c],
                    was[p].equivalent,
                    1e-9,
                );
            }
        }
    }
}

/// **Either may be given first**: a material given its yield and then its creep is the same body,
/// bit for bit after a step, as one given them the other way round, and both keep both.
#[test]
fn either_law_may_be_given_first() {
    let yielding = metal(E / 10.0);
    let creep = law(5.0, 1e-40);
    let make = |yield_first: bool| {
        let mut b = Block::new("bar", (2, 1, 1), Length::from_si(CELL), solder());
        if yield_first {
            assert!(b.set_yield(solder(), yielding));
            assert!(b.set_creep(solder(), creep));
        } else {
            assert!(b.set_creep(solder(), creep));
            assert!(b.set_yield(solder(), yielding));
        }
        assert_eq!(b.yield_of(solder()), Some(yielding));
        assert_eq!(b.creep_of(solder()), Some(creep));
        assert!(b.set_temperature(|_, _, _| Temperature::kelvin(T0)));
        b.roller(Face::XLow);
        b.roller(Face::YLow);
        b.roller(Face::ZLow);
        b.pull(Face::XHigh, Pressure::from_si(1.5 * SY));
        step(
            &mut b,
            0.01,
            if yield_first {
                "yield first"
            } else {
                "creep first"
            },
        );
        b
    };
    let (a, z) = (make(true), make(false));
    assert!(a.peak_plastic_strain().0 > 0.0 && a.peak_creep_strain().0 > 0.0);
    assert_eq!(
        a.formulation(),
        Formulation::Full,
        "the block's own, untouched"
    );
    for i in 0..2 {
        assert_eq!(a.plastic_at(i, 0, 0), z.plastic_at(i, 0, 0), "plastic {i}");
        assert_eq!(a.creep_at(i, 0, 0), z.creep_at(i, 0, 0), "creep {i}");
    }
    assert_eq!(a.displacement_at(2, 0, 0), z.displacement_at(2, 0, 0));
}
