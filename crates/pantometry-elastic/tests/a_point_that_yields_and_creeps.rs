//! A material point that both yields and creeps, stepped by [`Creep::respond_yielding`], against
//! the closed forms of its backward-Euler step.
//!
//! The step ends at one stress `q` with a plastic increment `Δp` and a creep increment `Δc`:
//!
//! ```text
//!   q = q_tr − 3μ(Δp + Δc),   Δc = Δt A' qⁿ,   Δp = 0 and q ≤ R  or  q = R + HΔp
//! ```
//!
//! With no hardening `q = R` and the creep is Norton's rate at the yield strength, exactly; with
//! `n = 1` the three are linear and `q` is one fraction. Those two are closed forms; at `n = 5`
//! the three equations themselves are the check, with `qⁿ` from std `powf`, not the kernel's.

use pantometry_elastic::{Creep, Elastic, PlasticStrain, PointResponse, Stress, Yield};
use pantometry_units::{Density, Pressure, Temperature, Time};

const E: f64 = 40e9;
const NU: f64 = 0.36;
const Q: f64 = 50e3;
const T0: f64 = 350.0;
const R: f64 = 8.314_462_618_153_24;
/// The yield strength every test starts from.
const SY: f64 = 20e6;

fn solder() -> Elastic {
    Elastic::new(Pressure::from_si(E), NU, Density::from_si(7400.0)).expect("a material")
}

fn mu() -> f64 {
    E / (2.0 * (1.0 + NU))
}

fn bulk() -> f64 {
    E / (3.0 * (1.0 - 2.0 * NU))
}

/// A creep law whose factor at `T0` is `a_prime`.
fn law(n: f64, a_prime: f64) -> Creep {
    Creep::new(a_prime * (Q / (R * T0)).exp(), n, Q).expect("a creep law")
}

fn metal(hardening: f64) -> Yield {
    Yield::new(Pressure::from_si(SY), Pressure::from_si(hardening)).expect("a yield")
}

fn components(s: &Stress) -> [f64; 6] {
    [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy].map(|p| p.to_si())
}

/// A traceless strain along `x`, `[ε, −ε/2, −ε/2, 0, 0, 0]`: its stress is `[2με, −με, −με]`,
/// its von Mises stress `3με`, and its flow direction `(3/2)s/q` is `[1, −½, −½]` — so along it
/// an equivalent increment is the `xx` increment.
fn along_x(eps: f64) -> [f64; 6] {
    [eps, -0.5 * eps, -0.5 * eps, 0.0, 0.0, 0.0]
}

fn sum(a: [f64; 6], b: [f64; 6]) -> [f64; 6] {
    let mut out = a;
    for (o, x) in out.iter_mut().zip(&b) {
        *o += x;
    }
    out
}

fn step(
    law: &Creep,
    yielding: Yield,
    strain: [f64; 6],
    before: (PlasticStrain, PlasticStrain),
    dt: f64,
) -> (PointResponse, PointResponse) {
    law.respond_yielding(
        yielding,
        solder(),
        strain,
        before,
        Temperature::kelvin(T0),
        Time::from_si(dt),
    )
    .expect("a step")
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

/// **With no hardening the step ends on the surface and creeps at its stress.** A trial at twice
/// the yield strength, `q_tr = 2σy`, and a step short enough that the creep alone would not take
/// it back to the surface. The surface does not move, so `q = σy` whatever the creep did, the creep
/// is Norton's rate at `σy` for the whole step — `Δc = Δt A' σyⁿ`, exactly, because the stress it
/// reads is the one the step ends at — and the plastic flow is the rest of the shrink,
/// `Δp = (q_tr − σy)/3μ − Δc`.
///
/// Creeping first — `Creep::respond`'s own backward step from the trial, the plastic strain held —
/// and returning after would have crept 7.27 times this, measured: it creeps at the stress the
/// creep alone ends at, `1.49σy`, not at `σy`.
#[test]
fn with_no_hardening_the_step_ends_on_the_surface_and_creeps_at_its_yield_strength() {
    let (n, a_prime, dt) = (5.0, 1e-40, 0.1);
    let three_mu = 3.0 * mu();
    let q_trial = 2.0 * SY;
    let strain = along_x(q_trial / three_mu);
    let (flowed, crept) = step(&law(n, a_prime), metal(0.0), strain, Default::default(), dt);
    let creep = dt * a_prime * SY.powf(n);
    let flow = (q_trial - SY) / three_mu - creep;
    // The two increments are of a size each: neither is lost in the other's rounding.
    assert!(creep > 1e-3 * flow && flow > 0.0, "{creep:e} {flow:e}");
    for (half, r) in [("plastic", &flowed), ("creep", &crept)] {
        let s = components(&r.stress);
        close(&format!("{half}: σxx"), s[0], 2.0 * SY / 3.0, SY, 1e-14);
        close(&format!("{half}: σyy"), s[1], -SY / 3.0, SY, 1e-14);
        close(&format!("{half}: σzz"), s[2], -SY / 3.0, SY, 1e-14);
        for (c, x) in s[3..].iter().enumerate() {
            assert_eq!(*x, 0.0, "{half}: shear {c}");
        }
    }
    for (half, r, want) in [("plastic", &flowed, flow), ("creep", &crept, creep)] {
        let p = r.plastic;
        close(&format!("{half}: ε̄"), p.equivalent, want, want, 1e-12);
        close(&format!("{half}: εxx"), p.strain[0], want, want, 1e-12);
        close(
            &format!("{half}: εyy"),
            p.strain[1],
            -0.5 * want,
            want,
            1e-12,
        );
        close(
            &format!("{half}: εzz"),
            p.strain[2],
            -0.5 * want,
            want,
            1e-12,
        );
        assert!(r.yielded, "{half}: moved");
        // Both at the one stress, `σy`: the plastic work exactly, since the surface did not move,
        // and the creep's `q Δc`.
        close(
            &format!("{half}: work"),
            r.plastic_work.to_si(),
            SY * want,
            SY * want,
            1e-12,
        );
    }
}

/// **Linear creep with hardening is one closed form**, from a point that has flowed and crept
/// before. At `n = 1` the three equations are linear: with `k = Δt A'` and `R = σy + Hᾱ`,
///
/// ```text
///   q = (H q_tr + 3μR) / (H(1 + 3μk) + 3μ),   Δc = k q,   Δp = (q − R)/H.
/// ```
///
/// The strains it had before are shears, off the direction this step flows along, so a trial that
/// forgot to subtract either one would be a different stress in a different direction.
#[test]
fn linear_creep_with_hardening_is_one_closed_form() {
    let hardening = E / 10.0;
    let a_prime = 1.0 / (E * 100.0);
    let dt = 50.0;
    let alpha = 1e-3;
    let three_mu = 3.0 * mu();
    let radius = SY + hardening * alpha;
    let q_trial = 2.0 * SY;
    let k = dt * a_prime;
    let plastic = PlasticStrain {
        strain: [0.0, 0.0, 0.0, 3e-4, 0.0, 0.0],
        equivalent: alpha,
    };
    let crept = PlasticStrain {
        strain: [0.0, 0.0, 0.0, 0.0, -2e-4, 0.0],
        equivalent: 7e-4,
    };
    let strain = sum(
        along_x(q_trial / three_mu),
        sum(plastic.strain, crept.strain),
    );
    // The creep alone ends above the surface, so both flow: `q_tr/(1 + 3μk) > R`.
    assert!(q_trial / (1.0 + three_mu * k) > radius);
    let (f, c) = step(
        &law(1.0, a_prime),
        metal(hardening),
        strain,
        (plastic, crept),
        dt,
    );
    let q =
        (hardening * q_trial + three_mu * radius) / (hardening * (1.0 + three_mu * k) + three_mu);
    let creep = k * q;
    let flow = (q - radius) / hardening;
    close("σxx", components(&f.stress)[0], 2.0 * q / 3.0, SY, 1e-12);
    for (half, r, was, want) in [("plastic", &f, plastic, flow), ("creep", &c, crept, creep)] {
        close(
            &format!("{half}: ε̄"),
            r.plastic.equivalent - was.equivalent,
            want,
            want,
            1e-11,
        );
        let moved = along_x(want);
        for i in 0..6 {
            close(
                &format!("{half}: ε[{i}]"),
                r.plastic.strain[i] - was.strain[i],
                moved[i],
                want,
                1e-11,
            );
        }
    }
    // The plastic work along a surface that grew from `R` to `R + HΔp`: the mean radius times
    // `Δp`.
    let work = (radius + 0.5 * hardening * flow) * flow;
    close("plastic work", f.plastic_work.to_si(), work, work, 1e-11);
    close(
        "creep work",
        c.plastic_work.to_si(),
        q * creep,
        q * creep,
        1e-11,
    );
}

/// **At `n = 5` the three equations hold**, in a direction with every component: the step is one
/// shrink of the trial deviator, the creep is Norton's rate at the stress the step ends at, and that
/// stress is on the surface the plastic flow grew. And the mean stress is the trial's — neither flow
/// changes volume.
#[test]
fn the_three_equations_hold_in_any_direction() {
    let hardening = E / 50.0;
    let (n, a_prime, dt) = (5.0, 1e-40, 2e-3);
    let (mu, bulk) = (mu(), bulk());
    let strain = [9e-4, -2e-4, 1e-4, 4e-4, -3e-4, 5e-4];
    let plastic = PlasticStrain {
        strain: [1e-4, -5e-5, -5e-5, 0.0, 0.0, 2e-4],
        equivalent: 2e-4,
    };
    let crept = PlasticStrain {
        strain: [0.0, 1e-4, -1e-4, 1e-4, 0.0, 0.0],
        equivalent: 1.5e-4,
    };
    let (f, c) = step(
        &law(n, a_prime),
        metal(hardening),
        strain,
        (plastic, crept),
        dt,
    );
    // The trial, from the strain less both: its deviator as tensor components, shear `μγ`.
    let e: Vec<f64> = (0..6)
        .map(|i| strain[i] - plastic.strain[i] - crept.strain[i])
        .collect();
    let volume = e[0] + e[1] + e[2];
    let s_trial = [
        2.0 * mu * (e[0] - volume / 3.0),
        2.0 * mu * (e[1] - volume / 3.0),
        2.0 * mu * (e[2] - volume / 3.0),
        mu * e[3],
        mu * e[4],
        mu * e[5],
    ];
    let norm = |s: &[f64; 6]| {
        (1.5 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2])
            + 3.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]))
            .sqrt()
    };
    let q_trial = norm(&s_trial);
    let radius = SY + hardening * plastic.equivalent;
    let flow = f.plastic.equivalent - plastic.equivalent;
    let creep = c.plastic.equivalent - crept.equivalent;
    assert!(flow > 0.0 && creep > 1e-3 * flow, "{flow:e} {creep:e}");
    assert_eq!(f.stress, c.stress, "one stress");
    let got = components(&f.stress);
    let mean = (got[0] + got[1] + got[2]) / 3.0;
    close("the mean stress", mean, bulk * volume, SY, 1e-13);
    let s = [
        got[0] - mean,
        got[1] - mean,
        got[2] - mean,
        got[3],
        got[4],
        got[5],
    ];
    let q = norm(&s);
    close("on the surface", q, radius + hardening * flow, SY, 1e-12);
    close(
        "Norton at the end",
        creep,
        dt * a_prime * q.powf(n),
        creep,
        1e-11,
    );
    close(
        "one shrink",
        q,
        q_trial - 3.0 * mu * (flow + creep),
        SY,
        1e-12,
    );
    for i in 0..6 {
        // Along the trial deviator, both of them: `(3/2) s/q`, shears engineering.
        let shear = if i < 3 { 1.0 } else { 2.0 };
        let n_i = shear * 1.5 * s_trial[i] / q_trial;
        close(
            &format!("deviator [{i}]"),
            s[i],
            s_trial[i] * q / q_trial,
            SY,
            1e-12,
        );
        close(
            &format!("plastic [{i}]"),
            f.plastic.strain[i] - plastic.strain[i],
            flow * n_i,
            flow,
            1e-10,
        );
        close(
            &format!("creep [{i}]"),
            c.plastic.strain[i] - crept.strain[i],
            creep * n_i,
            creep,
            1e-10,
        );
    }
}

/// **Where the creep relaxes the point inside the surface, nothing flows, and it is the creep
/// step bit for bit**: [`Creep::respond`] with the plastic strain taken off the strain first. And
/// a step of no time is [`Yield::respond`] with the creep strain taken off, the creep half
/// untouched. Each limit is the other law alone, exactly.
#[test]
fn each_limit_is_the_other_law_alone_bit_for_bit() {
    let hardening = E / 100.0;
    let creep_law = law(5.0, 1e-40);
    let yielding = metal(hardening);
    let three_mu = 3.0 * mu();
    let plastic = PlasticStrain {
        strain: [2e-4, -1e-4, -1e-4, 0.0, 1e-4, 0.0],
        equivalent: 2.5e-4,
    };
    let crept = PlasticStrain {
        strain: [-1e-4, 0.0, 1e-4, 0.0, 0.0, 3e-5],
        equivalent: 1e-4,
    };
    let trial = sum(
        along_x(1.5 * SY / three_mu),
        [0.0, 0.0, 0.0, 2e-4, 0.0, 1e-4],
    );
    let strain = sum(trial, sum(plastic.strain, crept.strain));
    let less = |a: &[f64; 6], b: &[f64; 6]| {
        let mut out = *a;
        for (o, x) in out.iter_mut().zip(b) {
            *o -= x;
        }
        out
    };
    // A long step: the creep alone takes the point far inside the surface.
    let dt = 1000.0;
    let (f, c) = step(&creep_law, yielding, strain, (plastic, crept), dt);
    let alone = creep_law
        .respond(
            solder(),
            less(&strain, &plastic.strain),
            crept,
            Temperature::kelvin(T0),
            Time::from_si(dt),
        )
        .expect("a step");
    assert!(alone.yielded, "it crept");
    let radius = SY + hardening * plastic.equivalent;
    assert!(Stress::von_mises(&alone.stress).to_si() < 0.5 * radius);
    assert_eq!(c, alone, "the creep half is the creep step");
    assert_eq!(f.plastic, plastic, "nothing flowed");
    assert_eq!(f.plastic_work.to_si(), 0.0);
    assert!(!f.yielded);
    assert_eq!(f.stress, alone.stress);
    // No time: the return, past the surface, with the creep strain stress-free.
    let (f, c) = step(&creep_law, yielding, strain, (plastic, crept), 0.0);
    let ret = yielding.respond(solder(), less(&strain, &crept.strain), plastic);
    assert!(ret.yielded, "it flowed");
    assert_eq!(f, ret, "the plastic half is the return");
    assert_eq!(c.plastic, crept, "nothing crept");
    assert_eq!(c.plastic_work.to_si(), 0.0);
    assert!(!c.yielded);
    assert_eq!(c.stress, ret.stress);
}

/// **What cannot be stepped is refused**, as [`Creep::respond`] refuses it, and a strain nobody
/// can read answers a NaN rather than a finite stress.
#[test]
fn what_cannot_be_stepped_is_refused() {
    let creep_law = law(5.0, 1e-40);
    let yielding = metal(E / 100.0);
    let strain = along_x(1e-3);
    let at = |t: f64, dt: f64| {
        creep_law.respond_yielding(
            yielding,
            solder(),
            strain,
            Default::default(),
            Temperature::kelvin(t),
            Time::from_si(dt),
        )
    };
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(at(T0, bad).is_none(), "a step of {bad}");
    }
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(at(bad, 1.0).is_none(), "a temperature of {bad}");
    }
    // A NaN in one shear only, so the mean stress is finite and what comes out NaN is what the
    // step itself carried: the deviator, and both flows.
    let mut unread = along_x(1e-3);
    unread[4] = f64::NAN;
    for dt in [0.0, 1.0] {
        let (f, c) = creep_law
            .respond_yielding(
                yielding,
                solder(),
                unread,
                Default::default(),
                Temperature::kelvin(T0),
                Time::from_si(dt),
            )
            .expect("a step");
        assert!(
            f.stress.xx.to_si().is_nan(),
            "σxx of a NaN strain at dt {dt}"
        );
        assert!(
            c.stress.xx.to_si().is_nan(),
            "σxx of a NaN strain at dt {dt}"
        );
        assert!(
            f.plastic.equivalent.is_nan(),
            "ε̄p of a NaN strain at dt {dt}"
        );
        assert!(
            f.plastic_work.to_si().is_nan(),
            "plastic work of a NaN strain at dt {dt}"
        );
        if dt > 0.0 {
            assert!(
                c.plastic.equivalent.is_nan(),
                "ε̄c of a NaN strain at dt {dt}"
            );
        }
    }
}

/// **A strain with no deviator moves nothing**: neither flow has a direction to go, so a point
/// squeezed equally on all three axes keeps both strains, takes no work, and carries the pressure
/// `K tr ε` on its diagonal — at a step of time as at none, and never `0/0`.
#[test]
fn a_strain_with_no_deviator_moves_nothing() {
    let creep_law = law(5.0, 1e-40);
    let yielding = metal(E / 100.0);
    let plastic = PlasticStrain {
        strain: [1e-4, -5e-5, -5e-5, 0.0, 0.0, 0.0],
        equivalent: 1e-4,
    };
    let crept = PlasticStrain {
        strain: [0.0, 0.0, 0.0, 2e-5, 0.0, 0.0],
        equivalent: 2e-5,
    };
    let squeeze = -1e-3;
    let volumetric = [squeeze, squeeze, squeeze, 0.0, 0.0, 0.0];
    let strain = sum(volumetric, sum(plastic.strain, crept.strain));
    for dt in [0.0, 1.0] {
        let (f, c) = step(&creep_law, yielding, strain, (plastic, crept), dt);
        let pressure = bulk() * 3.0 * squeeze;
        for (half, r) in [("plastic", &f), ("creep", &c)] {
            let s = components(&r.stress);
            for (i, x) in s.iter().enumerate() {
                let want = if i < 3 { pressure } else { 0.0 };
                close(&format!("{half} at dt {dt}: σ[{i}]"), *x, want, SY, 1e-13);
            }
            assert_eq!(r.plastic_work.to_si(), 0.0, "{half} at dt {dt}: work");
            assert!(!r.yielded, "{half} at dt {dt}: moved");
        }
        assert_eq!(f.plastic, plastic, "plastic at dt {dt}");
        assert_eq!(c.plastic, crept, "creep at dt {dt}");
    }
}
