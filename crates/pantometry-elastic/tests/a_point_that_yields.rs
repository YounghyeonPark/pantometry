//! One material point of a J2 metal with linear hardening, against the closed forms of the paths
//! a test machine can drive: a tensile bar, a confined column, pure shear, hydrostatic pressure,
//! and unloading from each.
//!
//! Every expected number here is derived in the comment above it from `E`, `ν`, `σy` and `H`
//! alone. None is read off the return map.

use pantometry_elastic::{Elastic, PlasticStrain, Stress, Yield};
use pantometry_units::{Density, Pressure};

const E: f64 = 200e9;
const NU: f64 = 0.3;
const SY: f64 = 250e6;
const H: f64 = 2e9;

fn steel() -> Elastic {
    Elastic::new(Pressure::from_si(E), NU, Density::from_si(7850.0)).expect("a material")
}

fn metal(hardening: f64) -> Yield {
    Yield::new(Pressure::from_si(SY), Pressure::from_si(hardening)).expect("a yield")
}

fn mu() -> f64 {
    E / (2.0 * (1.0 + NU))
}

fn bulk() -> f64 {
    E / (3.0 * (1.0 - 2.0 * NU))
}

fn components(s: &Stress) -> [f64; 6] {
    [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy].map(|p| p.to_si())
}

/// `|got − want| ≤ tol · scale` for each entry, with a message naming the entry.
fn close(label: &str, got: &[f64], want: &[f64], scale: f64, tol: f64) {
    for (i, (g, w)) in got.iter().zip(want).enumerate() {
        let off = (g - w).abs();
        assert!(
            off <= tol * scale,
            "{label}[{i}]: {g:.15e} against {w:.15e}, off {:.3e} of {scale:.3e}",
            off
        );
    }
}

/// Strain a point from rest to `strain` in `steps` equal increments; the final response and the
/// plastic work summed over the path.
fn drive(y: Yield, strain: [f64; 6], steps: usize) -> (pantometry_elastic::PointResponse, f64) {
    let mut before = PlasticStrain::default();
    let mut work = 0.0;
    let mut last = None;
    for k in 1..=steps {
        let f = k as f64 / steps as f64;
        let r = y.respond(steel(), strain.map(|e| e * f), before);
        work += r.plastic_work.to_si();
        before = r.plastic;
        last = Some(r);
    }
    (last.expect("at least one step"), work)
}

/// **A tensile bar follows `σ = σy + H·εp`, and its slope past yield is `EH/(E + H)`.**
///
/// Uniaxial stress: the sides are free, so the strain is not uniaxial. For a chosen plastic strain
/// `εp` along the bar the stress is `σ = σy + H·εp`, and the strain the point must be given is
/// elastic plus plastic, the plastic part incompressible:
///
/// ```text
///   εxx = σ/E + εp,    εyy = εzz = −νσ/E − εp/2
/// ```
///
/// Its deviator points along `(1, −½, −½)` from the first increment to the last, so the path is
/// proportional and the return is exact on it. What comes back must be `σ` along the bar,
/// **nothing** across it, and `ᾱ = εp`.
#[test]
fn a_tensile_bar_hardens_along_its_closed_form() {
    let y = metal(H);
    let mut curve = Vec::new();
    for ep in [1e-4, 1e-3, 1e-2] {
        let s = SY + H * ep;
        let strain = [
            s / E + ep,
            -NU * s / E - ep / 2.0,
            -NU * s / E - ep / 2.0,
            0.0,
            0.0,
            0.0,
        ];
        for steps in [1, 10] {
            let (r, work) = drive(y, strain, steps);
            println!(
                "  ep {ep:.0e} in {steps:>2}: sxx {:.9e} against {s:.9e}, syy {:.3e}, alpha {:.9e}",
                r.stress.xx.to_si(),
                r.stress.yy.to_si(),
                r.plastic.equivalent
            );
            close(
                "stress",
                &components(&r.stress),
                &[s, 0.0, 0.0, 0.0, 0.0, 0.0],
                s,
                1e-12,
            );
            close("alpha", &[r.plastic.equivalent], &[ep], ep, 1e-12);
            close(
                "plastic strain",
                &r.plastic.strain,
                &[ep, -ep / 2.0, -ep / 2.0, 0.0, 0.0, 0.0],
                ep,
                1e-12,
            );
            // `∫σ dεp` under the line `σy + H·εp`, a trapezoid.
            let closed = SY * ep + 0.5 * H * ep * ep;
            close("plastic work", &[work], &[closed], closed, 1e-12);
            assert!(r.yielded);
        }
        curve.push((strain[0], s));
    }
    // The tangent past yield, from two points on the curve: `dσ/dε = EH/(E + H)`.
    let slope = (curve[2].1 - curve[1].1) / (curve[2].0 - curve[1].0);
    let closed = E * H / (E + H);
    println!("  tangent {slope:.9e} against EH/(E+H) {closed:.9e}");
    close("tangent", &[slope], &[closed], closed, 1e-9);
}

/// **A confined column yields at `2μ·ε = σy`, and past it the mean stress stays `K·ε`.**
///
/// Uniaxial strain `(ε, 0, 0)`: the deviatoric strain is `ε·(⅔, −⅓, −⅓)` and the trial von Mises
/// stress is `2μ·ε`. Plastic flow cannot change volume, so the mean stress is `K·ε` throughout and
/// only the deviator is capped:
///
/// ```text
///   εp = (2μ·ε − σy) / (3μ + H)        q = σy + H·εp
///   σxx = K·ε + ⅔·q,   σyy = σzz = K·ε − ⅓·q
/// ```
#[test]
fn a_confined_column_caps_its_deviator_and_keeps_its_mean() {
    let (mu, k) = (mu(), bulk());
    for hardening in [H, 0.0] {
        let y = metal(hardening);
        let first = SY / (2.0 * mu);
        for eps in [0.5 * first, 3.0 * first, 30.0 * first] {
            let ep = ((2.0 * mu * eps - SY) / (3.0 * mu + hardening)).max(0.0);
            let q = if ep > 0.0 {
                SY + hardening * ep
            } else {
                2.0 * mu * eps
            };
            let want = [
                k * eps + 2.0 * q / 3.0,
                k * eps - q / 3.0,
                k * eps - q / 3.0,
                0.0,
                0.0,
                0.0,
            ];
            for steps in [1, 10] {
                let (r, work) = drive(y, [eps, 0.0, 0.0, 0.0, 0.0, 0.0], steps);
                println!(
                    "  H {hardening:.0e} eps {eps:.3e} in {steps:>2}: sxx {:.9e} against {:.9e}",
                    r.stress.xx.to_si(),
                    want[0]
                );
                close(
                    "stress",
                    &components(&r.stress),
                    &want,
                    want[0].abs(),
                    1e-12,
                );
                close(
                    "alpha",
                    &[r.plastic.equivalent],
                    &[ep],
                    ep.max(first),
                    1e-12,
                );
                assert_eq!(r.yielded, ep > 0.0, "yielded only past 2 mu eps = sy");
                let closed = SY * ep + 0.5 * hardening * ep * ep;
                close(
                    "plastic work",
                    &[work],
                    &[closed],
                    closed.max(SY * first),
                    1e-12,
                );
            }
        }
    }
}

/// **Pure shear yields at `τ = σy/√3`.**
///
/// Engineering shear `γ` alone: `τ = μγ`, `q = √3·τ`, so the first yield is at `γ = σy/(√3μ)`.
/// Past it the equivalent plastic strain is `γp/√3`, and the consistency condition gives
///
/// ```text
///   ᾱ = (√3·μγ − σy) / (3μ + H),    τ = (σy + H·ᾱ) / √3,    γp = √3·ᾱ
/// ```
///
/// With `H = 0` the shear stress stops at `σy/√3` however far it is driven, which is the number a
/// torsion test of a mild steel is read against.
#[test]
fn pure_shear_yields_at_the_strength_over_root_three() {
    let mu = mu();
    let root3 = 3.0f64.sqrt();
    for hardening in [H, 0.0] {
        let y = metal(hardening);
        let first = SY / (root3 * mu);
        for gamma in [0.9 * first, 2.0 * first, 50.0 * first] {
            let alpha = ((root3 * mu * gamma - SY) / (3.0 * mu + hardening)).max(0.0);
            let tau = if alpha > 0.0 {
                (SY + hardening * alpha) / root3
            } else {
                mu * gamma
            };
            for steps in [1, 10] {
                let (r, _) = drive(y, [0.0, 0.0, 0.0, 0.0, 0.0, gamma], steps);
                println!(
                    "  H {hardening:.0e} gamma {gamma:.3e} in {steps:>2}: tau {:.9e} against {tau:.9e}",
                    r.stress.xy.to_si()
                );
                close(
                    "stress",
                    &components(&r.stress),
                    &[0.0, 0.0, 0.0, 0.0, 0.0, tau],
                    tau,
                    1e-12,
                );
                close(
                    "plastic strain",
                    &r.plastic.strain,
                    &[0.0, 0.0, 0.0, 0.0, 0.0, root3 * alpha],
                    first,
                    1e-12,
                );
            }
        }
        if hardening == 0.0 {
            let (r, _) = drive(y, [0.0, 0.0, 0.0, 0.0, 0.0, 50.0 * first], 1);
            close("perfect", &[r.stress.xy.to_si()], &[SY / root3], SY, 1e-12);
        }
    }
}

/// **Pressing from every side never yields**, however hard: `q` is exactly zero.
#[test]
fn hydrostatic_strain_never_yields() {
    let y = metal(0.0);
    for e in [-0.05, 1e-3, 0.05] {
        let r = y.respond(steel(), [e, e, e, 0.0, 0.0, 0.0], PlasticStrain::default());
        let want = 3.0 * bulk() * e;
        println!(
            "  e {e:+.2e}: sxx {:.9e} against 3Ke {want:.9e}",
            r.stress.xx.to_si()
        );
        assert!(!r.yielded, "hydrostatic at {e}");
        assert_eq!(r.plastic, PlasticStrain::default());
        close(
            "stress",
            &components(&r.stress),
            &[want, want, want, 0.0, 0.0, 0.0],
            want.abs(),
            1e-12,
        );
        // At 5% the pressure is a hundred times the stress that yields a tensile bar, and nothing
        // flowed: the size of the stress is not what the criterion reads.
        if e.abs() > 0.01 {
            assert!(r.stress.xx.to_si().abs() >= 100.0 * SY);
        }
    }
}

/// **Unloading is elastic, and what is left is exactly the plastic strain's stress.**
///
/// A confined column taken to `1.5×` its first yield and released to zero strain. The release
/// changes `q` by `3μ·εp`, below the hardened surface's `σy + H·εp` (that is why `1.5` and not
/// `3`, which would yield again in reverse), so nothing flows on the way back and the point keeps
/// `−D·εp`:
///
/// ```text
///   σxx = −2μ·εp,   σyy = σzz = μ·εp,   mean zero
/// ```
///
/// Then driven into compression far enough to yield again: it does so on the **hardened**
/// surface, `q = σy + H·ᾱ` with `ᾱ` grown from where it was, not from zero.
#[test]
fn unloading_is_elastic_and_leaves_the_plastic_strains_stress() {
    let (mu, y) = (mu(), metal(H));
    let first = SY / (2.0 * mu);
    let eps = 1.5 * first;
    let loaded = y.respond(
        steel(),
        [eps, 0.0, 0.0, 0.0, 0.0, 0.0],
        PlasticStrain::default(),
    );
    let ep = (2.0 * mu * eps - SY) / (3.0 * mu + H);
    close(
        "loaded alpha",
        &[loaded.plastic.equivalent],
        &[ep],
        ep,
        1e-12,
    );

    let released = y.respond(steel(), [0.0; 6], loaded.plastic);
    assert!(!released.yielded, "releasing to zero is elastic");
    assert_eq!(released.plastic, loaded.plastic, "and nothing flows");
    assert_eq!(released.plastic_work.to_si(), 0.0);
    let want = [-2.0 * mu * ep, mu * ep, mu * ep, 0.0, 0.0, 0.0];
    println!(
        "  residual sxx {:.9e} against -2 mu ep {:.9e}",
        released.stress.xx.to_si(),
        want[0]
    );
    close(
        "residual",
        &components(&released.stress),
        &want,
        mu * ep,
        1e-12,
    );

    // Reverse yielding on the hardened surface.
    let back = y.respond(
        steel(),
        [-3.0 * first, 0.0, 0.0, 0.0, 0.0, 0.0],
        released.plastic,
    );
    assert!(back.yielded, "far enough in compression it flows again");
    assert!(back.plastic.equivalent > loaded.plastic.equivalent);
    let q = back.stress.von_mises().to_si();
    let surface = y.current_strength(back.plastic.equivalent).to_si();
    println!("  reversed: q {q:.9e} against sy + H alpha {surface:.9e}");
    close("reversed q", &[q], &[surface], surface, 1e-12);
    close(
        "reversed mean",
        &[back.stress.mean().to_si()],
        &[-bulk() * 3.0 * first],
        bulk() * 3.0 * first,
        1e-12,
    );
}

/// **Any strain, however it turns: the point lands on its surface, keeps its volume and does no
/// negative work.** And along one direction, one increment is ten.
///
/// A strain with all six components non-zero and a volume change, so nothing about it is special
/// to an axis. Three statements that hold for every return and do not need a path's closed form:
/// the von Mises stress equals `σy + H·ᾱ` once yielded (consistency), the plastic strain has no
/// trace (incompressible flow), and the mean stress is `K·tr ε` (volume is elastic).
#[test]
fn any_strain_lands_on_the_surface_and_one_increment_is_ten() {
    let y = metal(H);
    let direction = [2.0e-3, -1.0e-3, 0.5e-3, 1.5e-3, -0.8e-3, 2.2e-3];
    let (one, w1) = drive(y, direction, 1);
    let (ten, w10) = drive(y, direction, 10);
    for (label, r) in [("one", &one), ("ten", &ten)] {
        assert!(r.yielded, "{label}: driven well past yield");
        let q = r.stress.von_mises().to_si();
        let surface = y.current_strength(r.plastic.equivalent).to_si();
        close(
            &format!("{label} consistency"),
            &[q],
            &[surface],
            surface,
            1e-12,
        );
        let p = r.plastic.strain;
        close(
            &format!("{label} trace"),
            &[p[0] + p[1] + p[2]],
            &[0.0],
            p[0].abs(),
            1e-12,
        );
        let volume = direction[0] + direction[1] + direction[2];
        close(
            &format!("{label} mean"),
            &[r.stress.mean().to_si()],
            &[bulk() * volume],
            surface,
            1e-12,
        );
    }
    println!(
        "  one {:.12e} ten {:.12e} (alpha), work {w1:.12e} {w10:.12e}",
        one.plastic.equivalent, ten.plastic.equivalent
    );
    let scale = one.stress.von_mises().to_si();
    close(
        "one is ten, stress",
        &components(&ten.stress),
        &components(&one.stress),
        scale,
        1e-12,
    );
    close(
        "one is ten, plastic strain",
        &ten.plastic.strain,
        &one.plastic.strain,
        one.plastic.equivalent,
        1e-12,
    );
    close("one is ten, work", &[w10], &[w1], w1, 1e-12);

    // A path that turns: shear after tension. Not proportional, so no closed form for where it
    // ends — but every increment still lands on the surface and the work only accumulates.
    let mut before = PlasticStrain::default();
    let mut last_alpha = 0.0;
    for k in 1..=20 {
        let f = k as f64 / 10.0;
        let strain = if k <= 10 {
            [3e-3 * f, -1.5e-3 * f, -1.5e-3 * f, 0.0, 0.0, 0.0]
        } else {
            [3e-3, -1.5e-3, -1.5e-3, 0.0, 0.0, 4e-3 * (f - 1.0)]
        };
        let r = y.respond(steel(), strain, before);
        assert!(r.plastic_work.to_si() >= 0.0, "step {k}: negative work");
        assert!(r.plastic.equivalent >= last_alpha, "step {k}: alpha fell");
        if r.yielded {
            let q = r.stress.von_mises().to_si();
            let surface = y.current_strength(r.plastic.equivalent).to_si();
            close(&format!("turning {k}"), &[q], &[surface], surface, 1e-12);
        }
        last_alpha = r.plastic.equivalent;
        before = r.plastic;
    }
}

/// **A NaN strain is a NaN stress**, not an elastic answer read from a comparison that skipped it.
#[test]
fn a_nan_strain_is_not_answered_elastically() {
    let r = metal(H).respond(
        steel(),
        [f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0],
        PlasticStrain::default(),
    );
    assert!(r.stress.xx.to_si().is_nan(), "{:?}", r.stress);
    assert!(r.plastic.equivalent.is_nan());
}

/// **A strength that is no material, or a softening, is refused.**
#[test]
fn an_impossible_yield_is_refused() {
    let p = Pressure::from_si;
    for (s, h) in [
        (0.0, 0.0),
        (-1e6, 0.0),
        (f64::NAN, 0.0),
        (f64::INFINITY, 0.0),
        (SY, -1.0),
        (SY, f64::NAN),
        (SY, f64::INFINITY),
    ] {
        assert!(Yield::new(p(s), p(h)).is_none(), "({s}, {h})");
    }
    let y = Yield::new(p(SY), p(0.0)).expect("perfect plasticity is a material");
    assert_eq!(y.strength().to_si(), SY);
    assert_eq!(y.hardening().to_si(), 0.0);
    assert_eq!(y.current_strength(0.5).to_si(), SY);
}
