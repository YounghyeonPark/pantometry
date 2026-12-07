//! One material point creeping by Norton's law, against what can be said of it in closed form:
//! a point held at a constant stress, a point held at a constant strain, and the linear case,
//! whose backward-Euler step solves a recurrence exactly.
//!
//! Every expected number is derived here from `E`, `ν`, `A`, `n` and `Q` with the platform's own
//! `exp` and `powf` — not with `pantometry_core::math`, which the code under test uses, so the two
//! agree only if both are right.

use pantometry_elastic::{Creep, Elastic, PlasticStrain, PointResponse, Stress};
use pantometry_units::{Density, Pressure, Temperature, Time};

/// A tin-silver-copper solder's elastic constants, round.
const E: f64 = 40e9;
const NU: f64 = 0.36;
/// The molar gas constant, written out again rather than shared with the crate.
const R: f64 = 8.314_462_618_153_24;
const Q_ACT: f64 = 50e3;
const KELVIN: f64 = 350.0;
const N: f64 = 5.0;
/// The stress a point starts relaxing from, and the time it takes to halve from there.
const Q0: f64 = 30e6;
const HALF: f64 = 100.0;

fn solder() -> Elastic {
    Elastic::new(Pressure::from_si(E), NU, Density::from_si(7400.0)).expect("a material")
}

fn mu() -> f64 {
    E / (2.0 * (1.0 + NU))
}

fn bulk() -> f64 {
    E / (3.0 * (1.0 - 2.0 * NU))
}

/// `A'` — the rate at unit stress at `KELVIN` — chosen so a point held at a strain relaxes from
/// `Q0` to half of it in `HALF` seconds. From `q^{1−n} = q0^{1−n} + (n−1)·3μA'·t` with
/// `q = q0/2`: `A' = (2^{n−1} − 1) / ((n−1)·3μ·q0^{n−1}·t)`.
fn a_prime(n: f64) -> f64 {
    (2f64.powf(n - 1.0) - 1.0) / ((n - 1.0) * 3.0 * mu() * Q0.powf(n - 1.0) * HALF)
}

/// Norton's `A` that gives `a_prime` at `KELVIN`.
fn law(n: f64, a_prime: f64) -> Creep {
    let a = a_prime * (Q_ACT / (R * KELVIN)).exp();
    Creep::new(a, n, Q_ACT).expect("a creep law")
}

fn components(s: &Stress) -> [f64; 6] {
    [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy].map(|p| p.to_si())
}

fn von_mises(s: &Stress) -> f64 {
    let [xx, yy, zz, yz, zx, xy] = components(s);
    (0.5 * ((xx - yy).powi(2) + (yy - zz).powi(2) + (zz - xx).powi(2))
        + 3.0 * (yz * yz + zx * zx + xy * xy))
        .sqrt()
}

fn step(law: &Creep, strain: [f64; 6], before: PlasticStrain, dt: f64) -> PointResponse {
    law.respond(
        solder(),
        strain,
        before,
        Temperature::from_si(KELVIN),
        Time::from_si(dt),
    )
    .expect("a valid step")
}

/// **Held at a constant stress, a point creeps at Norton's rate, and backward Euler is exact.**
///
/// A bar under a uniaxial stress `σ` carries the elastic strain `σ/E` along it and `−νσ/E`
/// across, and creeps at `ε̇ = Aσⁿe^{−Q/RT}` along it and half that across, since creep keeps the
/// volume. Strain the point to exactly that at each step's end and the stress the step finds is
/// `σ` again — whatever the step, because the stress does not change within one. Ten steps of
/// different lengths.
#[test]
fn a_point_held_at_a_constant_stress_creeps_at_nortons_rate() {
    let law = law(N, a_prime(N));
    let sigma: f64 = 20e6;
    let rate = a_prime(N) * sigma.powf(N);
    let got = law.rate(Pressure::from_si(sigma), Temperature::from_si(KELVIN));
    let off = (got - rate).abs() / rate;
    // The kernel's `exp` and `ln` are within 0.52 ulp; `n ln q` amplifies the `ln` by
    // `n|ln q| ≈ 84`, and the platform's `powf` and `exp` here carry their own few ulp.
    assert!(off < 1e-13, "rate {got:e} against {rate:e}, off {off:.2e}");

    let elastic = [sigma / E, -NU * sigma / E, -NU * sigma / E, 0.0, 0.0, 0.0];
    let mut before = PlasticStrain::default();
    let (mut t, mut work) = (0.0, 0.0);
    for k in 1..=10 {
        let dt = 3.0 * k as f64;
        t += dt;
        let crept = rate * t;
        let strain = [
            elastic[0] + crept,
            elastic[1] - 0.5 * crept,
            elastic[2] - 0.5 * crept,
            0.0,
            0.0,
            0.0,
        ];
        let r = step(&law, strain, before, dt);
        assert!(r.yielded, "step {k}: a point that crept says it did not");
        let s = components(&r.stress);
        // The stress is a few roundings of a difference near `σ` (measured 1.1e-15 of it at
        // worst); the creep strain carries the rate's own error, which the line above bounds.
        assert!(
            (s[0] - sigma).abs() <= 1e-14 * sigma,
            "step {k}: σxx {:e} against {sigma:e}",
            s[0]
        );
        for (i, v) in s.iter().enumerate().skip(1) {
            assert!(v.abs() <= 1e-14 * sigma, "step {k}: entry {i} is {v:e}");
        }
        let eq = r.plastic.equivalent;
        assert!(
            (eq - crept).abs() <= 1e-13 * crept,
            "step {k}: equivalent creep {eq:e} against {crept:e}"
        );
        assert!(
            (r.plastic.strain[0] - crept).abs() <= 1e-13 * crept,
            "step {k}: εc_xx {:e} against {crept:e}",
            r.plastic.strain[0]
        );
        work += r.plastic_work.to_si();
        before = r.plastic;
    }
    // At a constant stress the work is `σ ε̄`, exactly.
    let want = sigma * rate * t;
    assert!(
        (work - want).abs() <= 1e-13 * want,
        "creep work {work:e} against σε̄ {want:e}"
    );
}

/// **Held at a strain, a point relaxes along Norton's closed form, at first order in the step.**
///
/// With the total strain fixed, the deviator keeps its direction and only shrinks, and
/// `dq/dt = −3μ A' qⁿ` — whatever the strain's direction. So
/// `q(t) = [q0^{1−n} + (n−1)·3μA'·t]^{1/(1−n)}`. A general strain with all six entries, held for
/// two halvings' worth of time and stepped `16 … 4096` times: backward Euler is first order, so
/// each halving of the step halves the error.
#[test]
fn a_held_strain_relaxes_along_the_closed_form_at_first_order() {
    let law = law(N, a_prime(N));
    // A direction with all six entries and a volume change, scaled so its von Mises stress is Q0.
    let shape = [3.0e-4, -1.0e-4, 0.5e-4, 2.0e-4, -1.5e-4, 1.0e-4];
    let elastic = |e: [f64; 6]| {
        let (l, m) = (bulk() - 2.0 * mu() / 3.0, mu());
        let v = e[0] + e[1] + e[2];
        Stress {
            xx: Pressure::from_si(l * v + 2.0 * m * e[0]),
            yy: Pressure::from_si(l * v + 2.0 * m * e[1]),
            zz: Pressure::from_si(l * v + 2.0 * m * e[2]),
            yz: Pressure::from_si(m * e[3]),
            zx: Pressure::from_si(m * e[4]),
            xy: Pressure::from_si(m * e[5]),
        }
    };
    let scale = Q0 / von_mises(&elastic(shape));
    let strain = shape.map(|e| e * scale);
    let mean = bulk() * (strain[0] + strain[1] + strain[2]);

    let total = 2.0 * HALF;
    let exact =
        (Q0.powf(1.0 - N) + (N - 1.0) * 3.0 * mu() * a_prime(N) * total).powf(1.0 / (1.0 - N));
    let mut errors = Vec::new();
    for steps in [16usize, 32, 64, 128, 256, 512, 1024, 2048, 4096] {
        let dt = total / steps as f64;
        let mut before = PlasticStrain::default();
        let mut last = None;
        for _ in 0..steps {
            let r = step(&law, strain, before, dt);
            before = r.plastic;
            last = Some(r);
        }
        let r = last.expect("at least one step");
        let s = components(&r.stress);
        // Creep is deviatoric: the mean stress is the elastic one, untouched.
        let m = (s[0] + s[1] + s[2]) / 3.0;
        assert!(
            (m - mean).abs() <= 1e-14 * Q0,
            "{steps} steps: mean stress {m:e} against {mean:e}"
        );
        let trace = before.strain[0] + before.strain[1] + before.strain[2];
        // Each step adds three increments whose sum is zero to running totals of about the
        // equivalent; each addition rounds by at most an ulp of the total, so the trace may drift
        // by a few ulp of the equivalent per step. Measured 5.5e-15 of it after 4096 steps.
        let drift = 4.0 * steps as f64 * f64::EPSILON * before.equivalent;
        assert!(
            trace.abs() <= drift,
            "{steps} steps: creep strain's trace {trace:e} against {drift:e}"
        );
        errors.push((steps, (von_mises(&r.stress) - exact) / exact));
    }
    // The first-order error of backward Euler on a decaying solution is positive — the step lags
    // the relaxation — and halves with the step. The observed order's distance from one is the
    // next term's, itself first order, so it tends to halve too: measured 0.052 at 16 → 32 steps
    // down to 0.0009 at 2048 → 4096, each gap 1.5 times the next at the coarsest pairs and 2.0 at
    // the finest. Each pair is held to approach one, and the finest to 2e-3.
    let mut gap = f64::INFINITY;
    for pair in errors.windows(2) {
        let ((a, ea), (b, eb)) = (pair[0], pair[1]);
        assert!(ea > 0.0 && eb > 0.0, "errors {ea:e} at {a}, {eb:e} at {b}");
        let order = (ea / eb).log2();
        let off = 1.0 - order;
        assert!(
            off > 0.0 && off < gap,
            "{a} → {b} steps: order {order:.5}, after a gap of {gap:.5} (errors {ea:.3e}, {eb:.3e})"
        );
        gap = off;
    }
    assert!(gap < 2e-3, "the finest pair's order is {:.5} from one", gap);
}

/// **For `n = 1` the step solves its recurrence exactly, at any step.**
///
/// Linear creep at a held strain: backward Euler is `q_{k+1} = q_k − 3μA'Δt·q_{k+1}`, so after
/// `N` steps `q = q0 / (1 + 3μA'Δt)^N` — the discrete answer, not an approximation to it. Checked
/// at a step a millionth of the relaxation time and at one a million times it, where an explicit
/// step — stable only below twice the relaxation time — would have diverged; and at `10³⁰` times
/// it, where the answer is below an ulp of the trial stress and comes out as zero, not NaN. That
/// it never comes out *past* zero is the sweep's to show, below: this input does not reach it.
#[test]
fn linear_creep_is_the_discrete_recurrence_at_any_step() {
    // `A'` for `n = 1` from a relaxation time of `HALF`: `q = q0 e^{−3μA't}`.
    let ap = 1.0 / (3.0 * mu() * HALF);
    let law = law(1.0, ap);
    let tau = Q0 / 3f64.sqrt();
    let strain = [0.0, 0.0, 0.0, 0.0, 0.0, tau / mu()];
    for ratio in [1e-6, 1e-2, 1.0, 1e2, 1e6, 1e30] {
        let dt = ratio * HALF;
        let mut before = PlasticStrain::default();
        let mut q = Q0;
        for k in 1..=20 {
            let r = step(&law, strain, before, dt);
            before = r.plastic;
            q /= 1.0 + 3.0 * mu() * ap * dt;
            let got = von_mises(&r.stress);
            // Every step's stress is a difference with a trial near `Q0`, so it is good to a few
            // ulp of `Q0`, not of itself, and the roundings add up over the steps: measured 1.7e-15
            // of `Q0` after nineteen. Below an ulp of `Q0` it is zero.
            let tol = 8.0 * k as f64 * f64::EPSILON * Q0;
            assert!(
                (got - q).abs() <= tol,
                "Δt = {ratio:e} τ, step {k}: q {got:e} against {q:e}"
            );
            // The von Mises stress cannot be negative whatever happened, so ask the shear itself.
            let xy = r.stress.xy.to_si();
            assert!(xy >= 0.0, "Δt = {ratio:e} τ, step {k}: τxy {xy:e} reversed");
        }
    }
}

/// **A step far longer than the relaxation time still lands on its own equation, without crossing
/// zero.** For `n = 5`, steps up to a billion times `HALF`, the time a held strain takes to halve
/// its stress: the stress left is positive and small, and it satisfies `Δ = Δt A' qⁿ` with
/// `q = q_tr − 3μΔ` to rounding. And a longer step leaves less stress, never more.
#[test]
fn a_stiff_step_lands_on_its_equation() {
    let law = law(N, a_prime(N));
    let tau = Q0 / 3f64.sqrt();
    let strain = [0.0, 0.0, 0.0, 0.0, 0.0, tau / mu()];
    let mut left = Q0;
    for ratio in [1e-3, 1.0, 1e3, 1e6, 1e9] {
        let dt = ratio * HALF;
        let r = step(&law, strain, PlasticStrain::default(), dt);
        let q = von_mises(&r.stress);
        let d = r.plastic.equivalent;
        assert!(
            q > 0.0 && q < left,
            "Δt = {ratio:e}: q {q:e} after {left:e}"
        );
        let consistent = (Q0 - 3.0 * mu() * d - q).abs();
        // A few roundings of `Q0`: measured 3.7e-16 of it.
        assert!(
            consistent <= 4.0 * f64::EPSILON * Q0,
            "Δt = {ratio:e}: q_tr − 3μΔ − q = {consistent:e}"
        );
        // The rate's own error, the constant-stress test's 1e-13, plus `n` times the relative
        // error of a `q` that is good only to the few ulp of `Q0` the line above allows — which
        // grows as `q` falls. Measured 2.4e-14 at the longest step.
        let rhs = dt * a_prime(N) * q.powf(N);
        let tol = 1e-13 + N * 4.0 * f64::EPSILON * Q0 / q;
        assert!(
            (d - rhs).abs() <= tol * d,
            "Δt = {ratio:e}: Δ {d:e} against Δt A' qⁿ {rhs:e}"
        );
        left = q;
    }
}

/// **Where the answer is below what the trial stress resolves, the stress stops at zero and does
/// not reverse.** The step's stress is `q_tr − 3μΔ`, and at the bottom of that difference's
/// resolution Newton's last iterate can sit an ulp past the root: a copy of the loop, swept over
/// `n`, `q_tr` and `ln(Δt A')`, put 6099 of 184800 such steps at a negative difference, the first
/// `−1.1e-13 Pa` from 1000 Pa at `n = 1`. Unclamped, that is a shear stress pointing the other
/// way. Swept here over steps from `HALF` to `10¹⁵⁰` times it, asking the shear's sign — the
/// von Mises stress cannot see it — and stepping once more from each answer, which a creep
/// strain left an ulp past what relieves the stress would turn around.
///
/// The sweep has to reach zero to say anything, so it counts the steps that end there and
/// requires some.
#[test]
fn a_stress_relaxed_to_nothing_does_not_reverse() {
    let mut at_zero = 0;
    for n in [1.0, 2.0, 5.0] {
        let law = law(
            n,
            if n == 1.0 {
                1.0 / (3.0 * mu() * HALF)
            } else {
                a_prime(n)
            },
        );
        for q_trial in [1e3, 7.3e4, 2.9e6, Q0] {
            let strain = [0.0, 0.0, 0.0, 0.0, 0.0, q_trial / 3f64.sqrt() / mu()];
            for e in 0..600 {
                let dt = HALF * 10f64.powf(e as f64 / 4.0);
                let r = step(&law, strain, PlasticStrain::default(), dt);
                let xy = r.stress.xy.to_si();
                assert!(
                    xy >= 0.0,
                    "n = {n}, q_tr = {q_trial:e}, Δt = {dt:e}: τxy {xy:e} reversed"
                );
                if xy == 0.0 {
                    at_zero += 1;
                }
                let again = step(&law, strain, r.plastic, dt).stress.xy.to_si();
                assert!(
                    again >= 0.0,
                    "n = {n}, q_tr = {q_trial:e}, Δt = {dt:e}: τxy {again:e} reversed a step later"
                );
                assert!(
                    // `q_tr/3μ` as the step forms it, from its own `μ` and `q_tr`, is this one
                    // to a few roundings.
                    r.plastic.equivalent <= (1.0 + 4.0 * f64::EPSILON) * q_trial / (3.0 * mu()),
                    "n = {n}, q_tr = {q_trial:e}, Δt = {dt:e}: crept {:e}, past the {:e} that \
                     relieves it all",
                    r.plastic.equivalent,
                    q_trial / (3.0 * mu())
                );
            }
        }
    }
    assert!(
        at_zero > 0,
        "no step of the sweep relieved its stress to zero"
    );
}

/// **The rate follows Arrhenius in temperature.** `A'(T₁)/A'(T₂) = e^{−Q/R·(1/T₁ − 1/T₂)}`.
#[test]
fn the_rate_follows_arrhenius() {
    let law = law(N, a_prime(N));
    let q = Pressure::from_si(10e6);
    for (t1, t2) in [(300.0, 350.0), (233.15, 398.15)] {
        let ratio = law.rate(q, Temperature::from_si(t1)) / law.rate(q, Temperature::from_si(t2));
        let want = (-Q_ACT / R * (1.0 / t1 - 1.0 / t2)).exp();
        assert!(
            (ratio - want).abs() <= 1e-13 * want,
            "{t1} K over {t2} K: {ratio:e} against {want:e}"
        );
    }
}

/// **No time, no deviator: nothing creeps; and what cannot be stepped is refused.**
#[test]
fn what_cannot_creep_does_not_and_what_cannot_be_stepped_is_refused() {
    let law = law(N, a_prime(N));
    let shear = [0.0, 0.0, 0.0, 0.0, 0.0, 1e-4];
    let r = step(&law, shear, PlasticStrain::default(), 0.0);
    assert!(!r.yielded && r.plastic == PlasticStrain::default());
    assert_eq!(r.stress.xy.to_si(), mu() * 1e-4);
    // Hydrostatic strain has no deviator, so nothing to flow along.
    let r = step(
        &law,
        [1e-4, 1e-4, 1e-4, 0.0, 0.0, 0.0],
        PlasticStrain::default(),
        1e6,
    );
    assert!(!r.yielded && r.plastic == PlasticStrain::default());
    let s = components(&r.stress);
    let mean = bulk() * 3e-4;
    for (i, v) in s.iter().enumerate() {
        let want = if i < 3 { mean } else { 0.0 };
        assert!(
            (v - want).abs() <= 4.0 * f64::EPSILON * mean,
            "hydrostatic strain: entry {i} is {v:e}, not {want:e}"
        );
    }
    // A NaN strain answers NaN, not an elastic stress, and a creep strain nobody can read.
    let nan = [f64::NAN, 0.0, 0.0, 0.0, 0.0, 1e-4];
    let r = step(&law, nan, PlasticStrain::default(), 1.0);
    assert!(
        r.stress.xy.to_si().is_nan(),
        "a NaN strain answered {:?}",
        r.stress
    );
    assert!(
        r.plastic.equivalent.is_nan(),
        "a NaN strain crept {:e}",
        r.plastic.equivalent
    );
    // In no time nothing creeps, whatever the strain: what the point had, it keeps.
    let r = step(&law, nan, PlasticStrain::default(), 0.0);
    assert!(
        r.plastic == PlasticStrain::default() && !r.yielded,
        "a step of no time crept {:?}",
        r.plastic
    );

    let at = |t: f64, dt: f64| {
        law.respond(
            solder(),
            shear,
            PlasticStrain::default(),
            Temperature::from_si(t),
            Time::from_si(dt),
        )
    };
    assert!(at(KELVIN, -1.0).is_none(), "a negative step");
    assert!(at(KELVIN, f64::NAN).is_none(), "a NaN step");
    assert!(at(KELVIN, f64::INFINITY).is_none(), "an endless step");
    assert!(at(0.0, 1.0).is_none(), "zero kelvin");
    assert!(at(-1.0, 1.0).is_none(), "below zero kelvin");
    assert!(at(f64::NAN, 1.0).is_none(), "a NaN temperature");
    assert!(law
        .rate(Pressure::from_si(1e6), Temperature::from_si(0.0))
        .is_nan());
    assert!(law
        .rate(Pressure::from_si(-1e6), Temperature::from_si(KELVIN))
        .is_nan());
    assert_eq!(
        law.rate(Pressure::from_si(0.0), Temperature::from_si(KELVIN)),
        0.0
    );

    for (a, n, q, what) in [
        (0.0, 5.0, 5e4, "a zero coefficient"),
        (-1e-30, 5.0, 5e4, "a negative coefficient"),
        (f64::NAN, 5.0, 5e4, "a NaN coefficient"),
        (f64::INFINITY, 5.0, 5e4, "an infinite coefficient"),
        (1e-30, 0.5, 5e4, "an exponent below one"),
        (1e-30, f64::NAN, 5e4, "a NaN exponent"),
        (1e-30, f64::INFINITY, 5e4, "an infinite exponent"),
        (1e-30, 5.0, -1.0, "a negative activation energy"),
        (1e-30, 5.0, f64::NAN, "a NaN activation energy"),
    ] {
        assert!(Creep::new(a, n, q).is_none(), "{what} was accepted");
    }
    let edge = Creep::new(1e-30, 1.0, 0.0).expect("n = 1 and Q = 0 are a creep law");
    assert_eq!(
        (edge.coefficient(), edge.exponent(), edge.activation()),
        (1e-30, 1.0, 0.0)
    );
}
