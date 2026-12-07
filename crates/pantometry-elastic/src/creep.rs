//! Power-law creep at one material point: [`Creep`]. The module is private; what a reader of the
//! published documentation needs is on the type.

use pantometry_core::math;
use pantometry_units::{Pressure, Temperature, Time};

use crate::{Elastic, PlasticStrain, PointResponse, Stress};

/// The molar gas constant, J/(mol·K). Exact since the 2019 SI: `N_A · k_B`.
const GAS_CONSTANT: f64 = 8.314_462_618_153_24;

/// How a material creeps: Norton's power law with an Arrhenius temperature factor, stepped
/// backward in time at one material point.
///
/// # What is modelled
///
/// A metal hot enough — above roughly 0.4 of its melting point in kelvin — flows under a stress
/// below its yield strength, at a rate that rises steeply with the stress and with temperature:
///
/// ```text
///   dε̄c/dt = A · qⁿ · exp(−Q / RT)     q the von Mises stress, ε̄c the equivalent creep strain
///   dεc    = dε̄c · (3/2) s / q          flow along the deviator s, so tr(dεc) = 0
/// ```
///
/// `A` in `Pa⁻ⁿ s⁻¹`, the stress exponent `n ≥ 1`, the activation energy `Q` in joules per mole.
/// Steady-state ("secondary") creep only — no primary transient, no tertiary damage — and no
/// threshold: any deviatoric stress creeps. Small strain, isotropic, the same J2 flow direction
/// as [`Yield`](crate::Yield).
///
/// # Why backward Euler, and what it costs
///
/// Creep is stiff. Held at a strain, a disturbance to the stress dies away in
/// `τ = 1/(3μ A' n qⁿ⁻¹)`, microseconds when hot and years when cold; an explicit step longer
/// than `τ` oscillates, and one longer than `2τ` diverges. The backward-Euler step is stable at
/// any `Δt`. Take the strain since the last accepted state as all elastic, giving a trial
/// von Mises stress `q_tr`, and find the creep increment `Δ` that is consistent with the stress
/// *at the end* of the step:
///
/// ```text
///   Δ = Δt · A' · (q_tr − 3μΔ)ⁿ,      A' = A · exp(−Q / RT)
/// ```
///
/// One equation in one unknown. Its left side minus its right is increasing and concave in `Δ`,
/// negative at `Δ = 0` and positive where the stress would reach zero, so the root is unique and
/// Newton's method from `Δ = 0` climbs to it **without overshooting** — every iterate is below the
/// root, each larger than the last. The loop stops when an iterate no longer grows, which is the
/// root to the last bit the arithmetic can move.
///
/// The stress at the end is `q_tr − 3μΔ`, a difference, so it resolves only to about an ulp of
/// `q_tr`. A step long enough to relieve nearly all of it ends at zero stress — never NaN, and
/// never past zero, where a last iterate an ulp beyond the root would have turned the stress
/// around.
///
/// The cost is accuracy: the step is first order in `Δt`, not exact, wherever the stress changes
/// within it. Where it does not — a point held at a constant stress — it is exact, and for `n = 1`
/// it is the exact solution of the *discrete* recurrence `q ← q / (1 + 3μA'Δt)`. Both are tests.
///
/// `qⁿ` is taken as `exp(n ln q)` through [`pantometry_core::math`], and the whole rate as one
/// `exp` of a sum of logarithms, so a coefficient of `10⁻⁵⁰` and a stress of `10⁸` never form
/// either factor on its own, and the answer is the same bits on every platform.
///
/// # Refused
///
/// Refused rather than clamped, the way [`Yield::new`](crate::Yield::new) is. A coefficient that
/// is not a positive finite number is no creep law; an exponent below one makes the rate's slope
/// infinite at zero stress and the step's equation convex, which the solve above does not handle;
/// a negative activation energy creeps faster cold.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Creep {
    /// `ln A`, so that the rate is one `exp` of a sum and `A` never multiplies on its own.
    ln_coefficient: f64,
    coefficient: f64,
    exponent: f64,
    activation: f64,
}

impl Creep {
    /// Norton's law `dε̄c/dt = A qⁿ exp(−Q/RT)`: `coefficient` is `A` in `Pa⁻ⁿ s⁻¹`, `exponent`
    /// is `n`, `activation` is `Q` in J/mol. `None` for an `A` that is not positive and finite,
    /// an `n` below one or not finite, or a `Q` that is negative or not finite.
    pub fn new(coefficient: f64, exponent: f64, activation: f64) -> Option<Creep> {
        // Written so a NaN fails each test rather than passing it.
        if !(coefficient > 0.0
            && coefficient.is_finite()
            && exponent >= 1.0
            && exponent.is_finite()
            && activation >= 0.0
            && activation.is_finite())
        {
            return None;
        }
        Some(Creep {
            ln_coefficient: math::ln(coefficient),
            coefficient,
            exponent,
            activation,
        })
    }

    /// Norton's coefficient `A`, in `Pa⁻ⁿ s⁻¹`.
    pub fn coefficient(&self) -> f64 {
        self.coefficient
    }

    /// The stress exponent `n`.
    pub fn exponent(&self) -> f64 {
        self.exponent
    }

    /// The activation energy `Q`, in J/mol.
    pub fn activation(&self) -> f64 {
        self.activation
    }

    /// The equivalent creep strain rate, per second, at a von Mises stress and an absolute
    /// temperature. Zero at zero stress. NaN for a temperature that is not positive and finite,
    /// or a stress that is negative or NaN — a von Mises stress is neither.
    pub fn rate(&self, von_mises: Pressure, temperature: Temperature) -> f64 {
        let (q, t) = (von_mises.to_si(), temperature.to_si());
        if !(t > 0.0 && t.is_finite() && q >= 0.0) {
            return f64::NAN;
        }
        if q == 0.0 {
            return 0.0;
        }
        math::exp(self.ln_rate_factor(t) + self.exponent * math::ln(q))
    }

    /// `ln(A · exp(−Q/RT))`: the logarithm of the rate at unit stress.
    fn ln_rate_factor(&self, temperature: f64) -> f64 {
        self.ln_coefficient - self.activation / (GAS_CONSTANT * temperature)
    }

    /// The stress at a material point of `material` that has been strained to `strain` (Voigt,
    /// engineering shear, as [`PlasticStrain`]) having crept `before`, after creeping for `dt` at
    /// `temperature` — the backward-Euler step [`Creep`] describes.
    ///
    /// The strain is the **total** one at the end of the step, and `before` the creep strain at
    /// its start. The answer's `plastic` field is the creep strain at the end, the same kind of
    /// thing as a plastic strain — traceless, with an equivalent that only grows — and its
    /// `plastic_work` is the work the creep took, `q Δ` at the end-of-step stress, the
    /// backward-Euler estimate of `∫σ:dεc`, never negative.
    ///
    /// `None` for a `dt` that is negative or not finite, or a temperature that is not positive and
    /// finite. A NaN strain answers a NaN stress, as [`Yield::respond`](crate::Yield::respond)
    /// does.
    pub fn respond(
        &self,
        material: Elastic,
        strain: [f64; 6],
        before: PlasticStrain,
        temperature: Temperature,
        dt: Time,
    ) -> Option<PointResponse> {
        let (t, dt) = (temperature.to_si(), dt.to_si());
        if !(t > 0.0 && t.is_finite() && dt >= 0.0 && dt.is_finite()) {
            return None;
        }
        let (lambda, mu) = material.lame();
        let bulk = lambda + 2.0 * mu / 3.0;
        // The trial: everything since `before` taken as elastic — the same as the radial return.
        let mut e = [0.0f64; 6];
        for (i, v) in e.iter_mut().enumerate() {
            *v = strain[i] - before.strain[i];
        }
        let volume = e[0] + e[1] + e[2];
        let mean = bulk * volume;
        let third = volume / 3.0;
        let s = [
            2.0 * mu * (e[0] - third),
            2.0 * mu * (e[1] - third),
            2.0 * mu * (e[2] - third),
            mu * e[3],
            mu * e[4],
            mu * e[5],
        ];
        let ss = s[0] * s[0]
            + s[1] * s[1]
            + s[2] * s[2]
            + 2.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]);
        let q_trial = (1.5 * ss).sqrt();
        let stress = |scale: f64| {
            let p = Pressure::from_si;
            Stress {
                xx: p(mean + scale * s[0]),
                yy: p(mean + scale * s[1]),
                zz: p(mean + scale * s[2]),
                yz: p(scale * s[3]),
                zx: p(scale * s[4]),
                xy: p(scale * s[5]),
            }
        };
        // No deviator, or no time: nothing to flow along or nothing to flow in. Written so a NaN
        // trial does not pass as zero: it falls through to the solve and comes out NaN.
        if q_trial == 0.0 || dt == 0.0 {
            return Some(PointResponse {
                stress: stress(1.0),
                plastic: before,
                plastic_work: Pressure::from_si(0.0),
                yielded: false,
            });
        }
        // `Δ − k (q_tr − 3μΔ)ⁿ = 0` with `k = Δt A'`, as `ln k`, so `k` is never formed.
        let ln_k = math::ln(dt) + self.ln_rate_factor(t);
        let n = self.exponent;
        let three_mu = 3.0 * mu;
        // Newton from zero climbs monotonically (the type's doc says why); stop when it no longer
        // climbs. Far from the root a step moves `q` by about `q/n`, so the count grows like
        // `ln(Δt A')`, not without bound. The cap is a bound on a loop, not a tolerance, and
        // reaching it would leave the step short of its root.
        let mut step = 0.0f64;
        for _ in 0..1000 {
            let q = q_trial - three_mu * step;
            // The stress is a difference with `q_tr`, so it resolves only to about an ulp of
            // `q_tr`: a root below that comes out as zero. Stop there rather than take
            // `rate_dt / q` as `0/0`.
            if q <= 0.0 {
                break;
            }
            let rate_dt = math::exp(ln_k + n * math::ln(q));
            let residual = step - rate_dt;
            // d/dΔ of `Δ − k qⁿ` is `1 + 3μ n k qⁿ⁻¹ = 1 + 3μ n (k qⁿ) / q`.
            let slope = 1.0 + three_mu * n * rate_dt / q;
            let next = step - residual / slope;
            if next.is_nan() {
                step = f64::NAN;
                break;
            }
            if next <= step {
                break;
            }
            step = next;
        }
        // Never past zero: the last iterate can sit an ulp beyond the root when the root is at the
        // bottom of what `q_tr` resolves. Written so a NaN is kept, not turned into zero.
        let mut q = q_trial - three_mu * step;
        if q < 0.0 {
            q = 0.0;
            step = q_trial / three_mu;
        }
        let scale = q / q_trial;
        let mut crept = before;
        for i in 0..3 {
            crept.strain[i] += step * 1.5 * s[i] / q_trial;
        }
        for i in 3..6 {
            // Engineering shear: twice the tensor component of `Δ · (3/2) s / q`.
            crept.strain[i] += 2.0 * step * 1.5 * s[i] / q_trial;
        }
        crept.equivalent += step;
        Some(PointResponse {
            stress: stress(scale),
            plastic: crept,
            plastic_work: Pressure::from_si(q * step),
            yielded: step > 0.0,
        })
    }
}
