//! A structure's `creep` key: the materials of a body that creep, at the temperature of the block
//! it follows.
//!
//! Checked on a copper bar on rollers at both ends along `x` and free across, so every element
//! carries a uniaxial stress `σ` and its von Mises stress is `|σ|`. Held to its length, with the
//! thermal strain `εθ = α(T − T_ref)` and the creep strain `εc` along `x`, it carries
//! `σ = −E(εθ + εc)`, and Norton's law moves `εc` by `Δt A' |σ|ⁿ⁻¹ σ` a step, `A'` the coefficient
//! times `exp(−Q/RT)`. Every expected number here is written from that, the catalogue's copper and
//! std `powf` and `exp`, and none of this pipeline.

use pantometry::units::Time;
use pantometry_world::{Scene, World};

/// The gas constant, as the library's: `N_A k_B`, exact since 2019.
const R: f64 = 8.314_462_618_153_24;
/// The bar is assembled stress-free here, and starts 200 K below it.
const REFERENCE_C: f64 = 220.0;
const START_C: f64 = 20.0;
/// Copper's elements, 2 mm each and `8 × 4 × 4 mm` in all.
const CELLS: [usize; 3] = [4, 2, 2];

/// The bar, with `creep` as written after the holds, and `watts` spread over the whole block,
/// which has no cooling, so it warms uniformly and linearly.
fn bar(creep: &str, watts: f64, duration: f64, frames: usize) -> Scene {
    let text = format!(
        r#"{{
  "title": "a bonded bar that creeps",
  "duration_s": {duration},
  "frames": {frames},
  "conservation_tolerance": 1e-6,
  "domains": [
    {{ "kind": "block", "name": "hot", "cells": [4, 2, 2], "cell_mm": 2.0,
      "initial_c": {START_C}, "material": "copper",
      "dissipation": [{{ "watts": {watts}, "from": [0, 0, 0], "to": [4, 2, 2] }}] }},
    {{ "kind": "structure", "name": "body", "cells": [4, 2, 2], "cell_mm": 2.0,
      "material": "copper", "follows": "hot", "reference_c": {REFERENCE_C},
      "held": [{{ "face": "x-min", "as": "roller" }}, {{ "face": "x-max", "as": "roller" }},
               {{ "face": "y-min", "as": "roller" }}, {{ "face": "z-min", "as": "roller" }}]
      {creep} }}
  ]
}}"#
    );
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

/// The key, for copper, with the rate at 1 MPa, the exponent and the activation energy.
fn creep(rate: f64, n: f64, q_kj: f64) -> String {
    format!(
        r#", "creep": [{{ "material": "copper", "rate_at_1_mpa_per_s": {rate:e},
           "exponent": {n}, "activation_kj_per_mol": {q_kj} }}]"#
    )
}

/// Copper's `E` and `α`, from the catalogue.
fn copper() -> (f64, f64) {
    let c = pantometry::core::Substance::copper();
    (
        c.mechanical
            .expect("copper is mechanical")
            .youngs_modulus
            .to_si(),
        c.thermal.expect("copper expands").expansion.to_si(),
    )
}

/// `A'` in `Pa⁻ⁿ s⁻¹` at `t` kelvin: the rate at 1 MPa over `10⁶ⁿ`, times Arrhenius'.
fn rate_factor(rate: f64, n: f64, q_kj: f64, t: f64) -> f64 {
    rate / 1e6f64.powf(n) * (-q_kj * 1e3 / (R * t)).exp()
}

/// Every element's von Mises stress, which for this bar is `|σ|`.
fn stresses(world: &World) -> Vec<f64> {
    let body = world
        .simulation()
        .domain_as::<pantometry::elastic::Block>("body")
        .expect("the structure is a block");
    let mut out = Vec::new();
    for k in 0..CELLS[2] {
        for j in 0..CELLS[1] {
            for i in 0..CELLS[0] {
                out.push(
                    body.stress_at(i, j, k)
                        .expect("in the block")
                        .von_mises()
                        .to_si(),
                );
            }
        }
    }
    out
}

/// The block's temperature, in kelvin, which is uniform: every cell's, checked equal.
fn temperature(world: &World) -> f64 {
    let block = world
        .simulation()
        .domain_as::<pantometry::thermal::Solid3D>("hot")
        .expect("the block");
    let t = block.temperature_at(0, 0, 0).to_si();
    for k in 0..CELLS[2] {
        for j in 0..CELLS[1] {
            for i in 0..CELLS[0] {
                let here = block.temperature_at(i, j, k).to_si();
                assert!(
                    (here - t).abs() <= 1e-9 * t,
                    "the block warms uniformly: {here} K at {:?} against {t} K",
                    [i, j, k]
                );
            }
        }
    }
    t
}

/// **A bar held to its length relaxes as Norton's law says, one backward step a window.**
///
/// At a constant temperature the strain never moves, so each window's step is the creep alone:
/// `σ_{k+1} + E Δt A' σ_{k+1}ⁿ = σ_k`, from `σ_0 = E α · 200 K`. At `n = 1` that is
/// `σ_0 / (1 + E A' Δt)^N` in closed form, and at `n = 3` each window's root is found here by
/// bisection, and at scene 25's `n = 6.41` too. The exponents hold the coefficient's `10⁶ⁿ` — a
/// rate stated at 1 MPa read as one at 1 Pa is `10⁶` or `10¹⁸` too fast, and one that took the
/// exponent's whole part alone is `10^{2.46}` too fast at `6.41` — and the activation energy holds the temperature: the
/// bar creeps at the cell's `293.15 K`, and at `T_ref` it would creep `e^{3.33}`, 28 times, faster.
///
/// A window crept twice — once in the structure's step and again in the re-solve after it — is
/// `σ_0/(1 + E A'Δt)^{2N}` and fails the first window.
///
/// The creep work is the elastic energy the bar lost, `(σ_0² − σ_N²)/2E · V` at `n = 1` where
/// each step books the mean of its two stresses times the step and the sum telescopes.
///
/// # The bounds
///
/// The stress is the displacement's, solved to `1e-10` each window and to `1e-10` again by the
/// re-solve that follows it, so `1e-9` relative; measured worst `1.5e-10` at `n = 1`, `1.2e-10` at
/// `n = 3` and `1.1e-10` at `n = 6.41`.
#[test]
fn a_bar_held_at_one_temperature_relaxes_by_norton_one_window_at_a_time() {
    let (e, alpha) = copper();
    let t = START_C + 273.15;
    let sigma0 = e * alpha * (REFERENCE_C - START_C);
    let (windows, dt) = (8usize, 1.0);
    let volume = 8e-3 * 4e-3 * 4e-3;
    for (n, q_kj) in [(1.0, 20.0), (3.0, 20.0), (6.41, 20.0)] {
        // `E A' Δt σ_0ⁿ⁻¹` about 0.05 at every `n`.
        let unit = rate_factor(1.0, n, q_kj, t);
        let rate = 0.05 / (e * dt * unit * sigma0.powf(n - 1.0));
        let a = rate_factor(rate, n, q_kj, t);
        let mut world = World::build(bar(
            &creep(rate, n, q_kj),
            0.0,
            windows as f64 * dt,
            windows,
        ))
        .expect("the bar builds");
        let start = stresses(&world);
        for s in &start {
            assert!(
                (s / sigma0 - 1.0).abs() <= 1e-9,
                "n {n}: the build is the held bar, {s:e} against {sigma0:e}"
            );
        }
        let mut sigma = sigma0;
        let mut worst = 0.0f64;
        for w in 1..=windows {
            world.advance(Time::from_si(dt)).expect("a window");
            assert_eq!(temperature(&world), t, "n {n}: nothing heats the block");
            // `σ + E Δt A' σⁿ = σ_k`, increasing in `σ`, its root between 0 and `σ_k`.
            let (mut lo, mut hi) = (0.0, sigma);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if mid + e * dt * a * mid.powf(n) > sigma {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            sigma = 0.5 * (lo + hi);
            if n == 1.0 {
                let closed = sigma0 / (1.0 + e * a * dt).powi(w as i32);
                assert!((sigma / closed - 1.0).abs() < 1e-14, "the bisection");
            }
            for (i, s) in stresses(&world).iter().enumerate() {
                let off = (s / sigma - 1.0).abs();
                worst = worst.max(off);
                assert!(
                    off <= 1e-9,
                    "n {n}, window {w}: element {i} carries {s:.9e}, Norton's step {sigma:.9e}"
                );
            }
        }
        println!(
            "  n {n}: {:.4} of the stress left after {windows} windows, worst {worst:.2e} off",
            sigma / sigma0
        );
        // A tenth relaxed over eight windows is about a percent a window, ten million times the
        // `1e-9` each window is held to, so a window crept twice cannot hide in it. Measured
        // 0.677, 0.754 and 0.816 of the stress left at `n = 1, 3, 6.41`.
        assert!(
            sigma < 0.9 * sigma0,
            "n {n}: the bar has to relax enough to tell one step from two"
        );
        if n == 1.0 {
            let body = world
                .simulation()
                .domain_as::<pantometry::elastic::Block>("body")
                .expect("a block");
            let lost = (sigma0 * sigma0 - sigma * sigma) / (2.0 * e) * volume;
            let booked = body.creep_work().to_si();
            assert!(
                (booked / lost - 1.0).abs() <= 1e-9,
                "the creep work {booked:.9e} J against the elastic energy lost {lost:.9e} J"
            );
        }
    }
}

/// **A bar that warms creeps each window at the temperature and the strain it starts it with.**
///
/// The block warms uniformly and linearly, so the bar's thermal strain shrinks towards `T_ref` and
/// its creep speeds up with it. The structure steps first, at the temperature and the strain the
/// window before left it, and the re-solve after the window takes the new strain at no time: at
/// `n = 1`, from the block's own temperature at each window's start `T_k`,
///
/// ```text
///   εc_{k+1} = (εc_k − Δt A'(T_k) E εθ(T_k)) / (1 + Δt A'(T_k) E)
///   σ_{k+1}  = −E (εθ(T_{k+1}) + εc_{k+1})
/// ```
///
/// That recurrence is asserted at every window to `1e-9` of the starting stress. Read at the
/// end-of-window temperature instead, the creep is `e^{0.16}` faster in the last window; at the end strain, the first
/// window's stress is off by the whole window's change in it.
///
/// **And the world converges at first order on the coupled answer**, the ODE
/// `dεc/dt = A'(T(t)) σ(t)` with `T` linear, which a fine RK4 solves here: halving the window
/// halves the error of the stress the world carries, the order of the backward step itself.
/// **Order alone cannot say which split it is**: one read at the end of each window converges at
/// first order too, with ratios near two (numerics-reviewer, measured) — the recurrence above is
/// what tells the two apart. Measured from 10 windows to 160, the
/// ratios are `2.39, 2.24, 2.13, 2.07`: each nearer two as the second-order part dies away, which
/// is asserted, and the last within `0.1` of it — second order would close on four, a split that
/// did not converge on one.
///
/// The bound on the recurrence, `1e-9` of the starting stress: measured worst `1.4e-10`.
#[test]
fn a_bar_that_warms_creeps_at_the_start_of_each_window_and_converges_at_first_order() {
    let (e, alpha) = copper();
    let (n, q_kj) = (1.0, 20.0);
    let t0 = START_C + 273.15;
    // 100 K over the run: the block's heat capacity, from the catalogue, times 10 K a second.
    let c = pantometry::core::Substance::copper();
    let heat_capacity = c.density.to_si()
        * c.thermal.expect("copper conducts").specific_heat.to_si()
        * (8e-3 * 4e-3 * 4e-3);
    let duration = 10.0;
    let watts = heat_capacity * 100.0 / duration;
    // `E A' Δt` 0.05 cold at a 1 s window, about 0.4 hot.
    let rate = 0.05 / (e * rate_factor(1.0, n, q_kj, t0));
    let theta = |t: f64| alpha * (t - (REFERENCE_C + 273.15));
    let mut errors = Vec::new();
    for windows in [10usize, 20, 40, 80, 160] {
        let dt = duration / windows as f64;
        let mut world = World::build(bar(&creep(rate, n, q_kj), watts, duration, windows))
            .expect("the bar builds");
        let mut crept = 0.0f64;
        let mut t = temperature(&world);
        assert_eq!(t, t0, "the block starts at its initial temperature");
        let mut sigma = 0.0;
        let sigma0 = -e * theta(t0);
        let mut worst = 0.0f64;
        for w in 1..=windows {
            world.advance(Time::from_si(dt)).expect("a window");
            let a = rate_factor(rate, n, q_kj, t);
            crept = (crept - dt * a * e * theta(t)) / (1.0 + dt * a * e);
            t = temperature(&world);
            sigma = -e * (theta(t) + crept);
            // Against the starting stress: `σ` is the difference of the thermal strain and the
            // creep strain, both of order `σ_0/E`, so the solve's error is of that order however
            // small their difference gets: the creep overtakes the shrinking thermal strain and `σ`
            // crosses zero. Von Mises reads `|σ|`.
            for (i, s) in stresses(&world).iter().enumerate() {
                let off = (s - sigma.abs()).abs() / sigma0;
                worst = worst.max(off);
                assert!(
                    off <= 1e-9,
                    "{windows} windows, window {w}: element {i} carries {s:.9e}, the split \
                     {sigma:.9e}"
                );
            }
        }
        println!("  {windows} windows: worst {worst:.2e} of the starting stress off the split");
        let t_end = t;
        assert!(
            (t_end - t0 - 100.0).abs() < 1e-6,
            "the block warmed {} K, not 100 K",
            t_end - t0
        );
        // The coupled answer, with `T` linear between the two ends: RK4 at 100 000 steps, whose
        // error is far under the coarsest split's.
        let temp = |s: f64| t0 + (t_end - t0) * s / duration;
        let f = |s: f64, c: f64| {
            let tt = temp(s);
            rate_factor(rate, n, q_kj, tt) * (-e * (theta(tt) + c))
        };
        let (mut c, steps) = (0.0f64, 100_000);
        let h = duration / steps as f64;
        for i in 0..steps {
            let s = i as f64 * h;
            let k1 = f(s, c);
            let k2 = f(s + h / 2.0, c + h / 2.0 * k1);
            let k3 = f(s + h / 2.0, c + h / 2.0 * k2);
            let k4 = f(s + h, c + h * k3);
            c += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
        let exact = -e * (theta(t_end) + c);
        // **The world's stress**, not the recurrence's: the order is what the code converges at.
        // Von Mises loses the sign, which the recurrence supplies — it ends at `-0.016 σ_0`, a
        // hundred times the error at 96 windows, so the sign is not in doubt.
        let world_sigma = stresses(&world)[0] * sigma.signum();
        errors.push((world_sigma - exact).abs() / sigma0);
    }
    let ratios: Vec<f64> = errors.windows(2).map(|p| p[0] / p[1]).collect();
    println!("  errors {errors:.6?}, halving ratios {ratios:.4?}");
    // Each halving nearer two than the one before — the second-order part of the error dying
    // away — and the last within 5% of it.
    for p in ratios.windows(2) {
        assert!(
            (p[1] - 2.0).abs() < (p[0] - 2.0).abs(),
            "the ratios should close on two: {ratios:?}"
        );
    }
    let last = ratios[ratios.len() - 1];
    assert!(
        (last - 2.0).abs() < 0.1,
        "halving the window should halve the error, first order: {ratios:?}"
    );
}

/// **What cannot creep is refused, by name and where it is written.** Each bad law is the
/// **second** entry, after a good one, so a check that read only the first would pass it.
#[test]
fn a_law_that_cannot_be_a_creep_law_is_refused_by_name() {
    let good = r#"{ "material": "copper", "rate_at_1_mpa_per_s": 1e-6, "exponent": 3.0,
                    "activation_kj_per_mol": 50.0 }"#;
    let refused = |entry: &str| -> String {
        let key = format!(r#", "creep": [{good}, {entry}]"#);
        match World::build(bar(&key, 0.0, 1.0, 1)) {
            Ok(_) => panic!("built a body whose second creep law is {entry}"),
            Err(e) => e.to_string(),
        }
    };
    let law = |rate: &str, n: &str, q: &str| {
        format!(
            r#"{{ "material": "copper", "rate_at_1_mpa_per_s": {rate}, "exponent": {n},
                 "activation_kj_per_mol": {q} }}"#
        )
    };
    for (entry, says) in [
        (law("0.0", "3.0", "50.0"), "rate_at_1_mpa_per_s is 0"),
        (
            law("-1e-6", "3.0", "50.0"),
            "rate_at_1_mpa_per_s is -0.000001",
        ),
        (law("1e-6", "0.5", "50.0"), "exponent is 0.5"),
        (law("1e-6", "3.0", "-1.0"), "activation_kj_per_mol is -1"),
        // The same material twice: the second law would replace the first without a word.
        (
            law("2e-6", "3.0", "50.0"),
            "was given a creep law at creep[0] already",
        ),
        // A rate a double holds at 1 MPa and not at 1 Pa: `10⁻³⁰⁰ / 10³⁰⁰`.
        (
            law("1e-300", "50.0", "50.0"),
            "not a positive number a double can hold",
        ),
        (
            r#"{ "material": "aluminium", "rate_at_1_mpa_per_s": 1e-6, "exponent": 3.0,
                 "activation_kj_per_mol": 50.0 }"#
                .to_string(),
            "no element of this body is",
        ),
    ] {
        let error = refused(&entry);
        assert!(
            error.contains("body/creep[1]") && error.contains(says),
            "{entry}: the refusal should name creep[1] and say {says:?}: {error}"
        );
    }

    // JSON has no NaN and serde refuses a number past a double's range, so what a program can
    // still hand the format — a `Scene` built in code — is put into the second entry directly. The
    // two entries name one material, which is refused too, but after every number is read: these
    // are refused by the number.
    for (field, value, says) in [
        (0, f64::NAN, "rate_at_1_mpa_per_s is NaN"),
        (0, f64::INFINITY, "rate_at_1_mpa_per_s is inf"),
        (1, f64::NAN, "exponent is NaN"),
        (1, f64::INFINITY, "exponent is inf"),
        (2, f64::NAN, "activation_kj_per_mol is NaN"),
        (2, f64::INFINITY, "activation_kj_per_mol is inf"),
    ] {
        let mut scene = bar(&format!(r#", "creep": [{good}, {good}]"#), 0.0, 1.0, 1);
        for d in &mut scene.domains {
            if let pantometry_world::DomainSpec::Structure { creep, .. } = d {
                let second = &mut creep[1];
                *[
                    &mut second.rate_at_1_mpa_per_s,
                    &mut second.exponent,
                    &mut second.activation_kj_per_mol,
                ][field] = value;
            }
        }
        let error = World::build(scene)
            .err()
            .unwrap_or_else(|| panic!("built a body whose second law reads {says}"))
            .to_string();
        assert!(
            error.contains("body/creep[1]") && error.contains(says),
            "the refusal should name creep[1] and say {says:?}: {error}"
        );
    }

    // A body that follows no block has no temperature to creep at.
    let text = format!(
        r#"{{
  "title": "a bar nothing warms",
  "duration_s": 1.0,
  "frames": 1,
  "conservation_tolerance": 1e-6,
  "domains": [
    {{ "kind": "structure", "name": "body", "cells": [4, 2, 2], "cell_mm": 2.0,
      "material": "copper",
      "held": [{{ "face": "x-min", "as": "clamp" }}],
      "pressed": [{{ "face": "x-max", "mpa": -1.0 }}],
      "creep": [{good}] }}
  ]
}}"#
    );
    let scene: Scene = serde_json::from_str(&text).expect("parses");
    let error = World::build(scene)
        .err()
        .expect("a creeping body with no temperature is refused")
        .to_string();
    assert!(
        error.contains("body/creep[0]") && error.contains("follows no block"),
        "{error}"
    );

    // And a reference below absolute zero, which an element over a void cell would creep at.
    let mut scene = bar(&creep(1e-6, 3.0, 50.0), 0.0, 1.0, 1);
    for d in &mut scene.domains {
        if let pantometry_world::DomainSpec::Structure { reference_c, .. } = d {
            *reference_c = Some(-300.0);
        }
    }
    let error = World::build(scene)
        .err()
        .expect("a reference below 0 K is refused")
        .to_string();
    assert!(
        error.contains("body/creep[0]") && error.contains("above absolute zero"),
        "{error}"
    );

    // **And the references either side of it.** Below 0 C is a temperature, and builds; absolute
    // zero, and what is not a number, are not, and are refused. Comparing the Celsius figure with
    // zero instead would refuse the first.
    for (reference, builds) in [
        (-100.0, true),
        (-273.15, false),
        (f64::NAN, false),
        (f64::INFINITY, false),
    ] {
        let mut scene = bar(&creep(1e-6, 3.0, 50.0), 0.0, 1.0, 1);
        for d in &mut scene.domains {
            if let pantometry_world::DomainSpec::Structure { reference_c, .. } = d {
                *reference_c = Some(reference);
            }
        }
        match World::build(scene) {
            Ok(_) => assert!(builds, "a reference of {reference} C built"),
            Err(e) => assert!(
                !builds && e.contains("above absolute zero"),
                "a reference of {reference} C: {e}"
            ),
        }
    }

    // **No activation energy is a law**, a rate that does not depend on temperature, and builds.
    World::build(bar(&creep(1e-6, 3.0, 0.0), 0.0, 1.0, 1)).expect("Q = 0 is a creep law");

    // **A material the body knows and no element is made of** is refused rather than given a law
    // that creeps nothing: here the body's own material, every cell of which a region covers.
    let mut scene = bar(&creep(1e-6, 3.0, 50.0), 0.0, 1.0, 1);
    for d in &mut scene.domains {
        if let pantometry_world::DomainSpec::Structure {
            material, regions, ..
        } = d
        {
            *material = Some("aluminium".to_string());
            *regions = vec![pantometry_world::Region {
                material: "copper".to_string(),
                from: [0, 0, 0],
                to: [4, 2, 2],
                initial_c: None,
            }];
        }
    }
    for d in &mut scene.domains {
        if let pantometry_world::DomainSpec::Structure { creep, .. } = d {
            creep[0].material = "aluminium".to_string();
        }
    }
    let error = World::build(scene)
        .err()
        .expect("a law for a material no element is made of is refused");
    assert!(
        error.contains("body/creep[0]") && error.contains("no element of this body is"),
        "{error}"
    );
}

/// **A structure refined with its block still creeps.** `verify`'s resolution sweep doubles a
/// structure field by field; one that dropped the key would compare a body that does not creep at
/// the finer grid with one that does at the shipped grid, and call the difference discretisation.
#[test]
fn a_refined_structure_still_creeps() {
    let s = bar(&creep(1e-6, 3.0, 50.0), 0.0, 1.0, 1);
    let fine = s.refined().expect("a structure refines with its block");
    let kept: Vec<_> = fine
        .domains
        .iter()
        .filter_map(|d| match d {
            pantometry_world::DomainSpec::Structure { creep, .. } => Some(creep.clone()),
            _ => None,
        })
        .collect();
    assert_eq!(
        kept,
        [vec![pantometry_world::CreepSpec {
            material: "copper".into(),
            rate_at_1_mpa_per_s: 1e-6,
            exponent: 3.0,
            activation_kj_per_mol: 50.0,
        }]],
        "a refined structure dropped its creep key"
    );
}

/// **An element over a void cell creeps at the reference temperature, and every other at its
/// cell's.** A void cell has no temperature, as it has no thermal strain; the reference is the
/// temperature no thermal strain means. The temperature a creeping body is handed is read back
/// element by element — wiring, which the closed forms above, on a block with no void, cannot see:
/// a `NaN` there would refuse the whole field.
///
/// One void cell off every axis of symmetry, on a grid of `4 × 3 × 2`, so an element read through
/// a transposed index lands on a different cell; and the solid cells heated, so the field moves
/// every window and one handed over only at the build goes stale by the next.
#[test]
fn an_element_over_a_void_cell_creeps_at_the_reference() {
    let text = format!(
        r#"{{
  "title": "a bar over a hole",
  "duration_s": 2.0,
  "frames": 2,
  "conservation_tolerance": 1e-6,
  "domains": [
    {{ "kind": "block", "name": "hot", "cells": [4, 3, 2], "cell_mm": 2.0,
      "initial_c": {START_C}, "material": "copper",
      "regions": [{{ "material": "void", "from": [3, 1, 0], "to": [4, 2, 1] }}],
      "dissipation": [{{ "watts": 5.0, "from": [0, 0, 0], "to": [2, 3, 2] }}] }},
    {{ "kind": "structure", "name": "body", "cells": [4, 3, 2], "cell_mm": 2.0,
      "material": "copper", "follows": "hot", "reference_c": {REFERENCE_C},
      "held": [{{ "face": "x-min", "as": "roller" }}, {{ "face": "y-min", "as": "roller" }},
               {{ "face": "z-min", "as": "roller" }}]
      {} }}
  ]
}}"#,
        creep(1e-6, 3.0, 50.0)
    );
    let scene: Scene = serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}\n{text}"));
    let mut world = World::build(scene).expect("the bar builds over a hole");
    let mut before: Vec<f64> = Vec::new();
    for window in 0..=2 {
        if window > 0 {
            world.advance(Time::from_si(1.0)).expect("a window");
        }
        let body = world
            .simulation()
            .domain_as::<pantometry::elastic::Block>("body")
            .expect("a block");
        let block = world
            .simulation()
            .domain_as::<pantometry::thermal::Solid3D>("hot")
            .expect("the block");
        assert!(
            block.temperature_at(3, 1, 0).to_si().is_nan(),
            "the cell under the hole has to be void, or this tests nothing"
        );
        let mut now = Vec::new();
        for k in 0..2 {
            for j in 0..3 {
                for i in 0..4 {
                    let read = body.temperature_at(i, j, k).expect("set").to_si();
                    let want = if [i, j, k] == [3, 1, 0] {
                        REFERENCE_C + 273.15
                    } else {
                        block.temperature_at(i, j, k).to_si()
                    };
                    assert!(
                        want.is_finite() && read == want,
                        "window {window}, element {:?}: creeps at {read} K, not {want} K",
                        [i, j, k]
                    );
                    now.push(read);
                }
            }
        }
        // The field moved since the window before, so a body still holding that one fails above.
        if !before.is_empty() {
            assert!(
                now.iter().zip(&before).any(|(a, b)| a != b),
                "window {window}: nothing warmed, so a stale field would pass"
            );
        }
        before = now;
    }
}
