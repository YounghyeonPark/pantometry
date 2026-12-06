//! J2 plasticity at one material point: the radial return.
//!
//! # What is modelled
//!
//! A metal that is linear elastic until its **von Mises** stress reaches a yield strength, and then
//! flows without changing its volume, growing stronger in proportion to how far it has flowed:
//!
//! ```text
//!   f = q − (σy + H·ᾱ) ≤ 0          q the von Mises stress, ᾱ the equivalent plastic strain
//!   dεp = dᾱ · (3/2) s / q          flow along the deviator s, so tr(dεp) = 0
//! ```
//!
//! Linear isotropic hardening, `H ≥ 0`; `H = 0` is perfect plasticity. Small strain, rate
//! independent, no kinematic hardening — so no Bauschinger effect: a bar yielded in tension yields
//! again in compression at `σy + H·ᾱ`, not earlier. That is a statement about which metals this
//! describes, not a defect to be found later.
//!
//! # Why the return is exact here and not only convergent
//!
//! The update is the backward-Euler **radial return** (Wilkins 1964; Simo & Taylor 1985). Take the
//! strain as all elastic, see whether that stress is outside the surface, and if it is, pull the
//! deviator straight back toward the hydrostatic axis by `3μΔᾱ`, where `Δᾱ = f / (3μ + H)`. For
//! J2 with linear hardening the surface is a cylinder whose radius grows linearly, so that single
//! division is the whole of the nonlinear solve — no iteration, nothing to converge.
//!
//! And under **proportional** loading — every strain increment along one direction — the
//! deviator does not turn, so the backward-Euler step is the exact integral of the flow rule:
//! one increment and ten land on the same stress. That is a test, and the property the
//! structural solve leans on.

use pantometry_units::Pressure;

use crate::{Elastic, Stress};

/// When a material stops being elastic: a **yield strength** and how fast it hardens past it.
///
/// Refused rather than clamped at construction, the way [`Elastic::new`] is: a strength that is
/// zero, negative or not finite is no material, and a negative hardening — softening — is a
/// material whose answer depends on the mesh, which this solver cannot represent honestly.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Yield {
    strength: f64,
    hardening: f64,
}

/// What a material point has flowed: its plastic strain, and the scalar the hardening reads.
///
/// `strain` is in the **same order and convention as the element's strain rows**:
/// `[εxx, εyy, εzz, γyz, γzx, γxy]`, with the shear entries the *engineering* strains — twice
/// the tensor components. Zero for a point that has never yielded, which is what `Default` gives.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PlasticStrain {
    /// The plastic strain, Voigt order, engineering shear. Its trace is zero.
    pub strain: [f64; 6],
    /// The equivalent plastic strain `ᾱ = ∫√(⅔ dεp:dεp)`, which only grows. In a tensile test it
    /// is the plastic strain along the bar.
    pub equivalent: f64,
}

/// What one material point answers to a strain: its stress, what it has flowed, and the work the
/// flow took.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PointResponse {
    /// The stress the point carries.
    pub stress: Stress,
    /// The plastic strain after this strain, which becomes the next call's `before` once the step
    /// it belongs to is accepted.
    pub plastic: PlasticStrain,
    /// The plastic work this increment took per unit volume, `∫σ:dεp` — joules per cubic metre,
    /// which is a pascal. Zero for an elastic response, never negative.
    pub plastic_work: Pressure,
    /// Whether the point flowed in this increment.
    pub yielded: bool,
}

impl Yield {
    /// A yield strength and a linear hardening modulus. `None` for a strength that is not a
    /// positive finite number, or a hardening that is negative or not finite.
    pub fn new(strength: Pressure, hardening: Pressure) -> Option<Yield> {
        let (strength, hardening) = (strength.to_si(), hardening.to_si());
        // Written so a NaN fails each test rather than passing it.
        if !(strength > 0.0 && strength.is_finite() && hardening >= 0.0 && hardening.is_finite()) {
            return None;
        }
        Some(Yield {
            strength,
            hardening,
        })
    }

    /// The initial yield strength, as a tensile test measures it.
    pub fn strength(&self) -> Pressure {
        Pressure::from_si(self.strength)
    }

    /// The hardening modulus `H`: how much the yield strength rises per unit equivalent plastic
    /// strain. Not the slope of a tensile curve past yield — that is `EH/(E + H)`.
    pub fn hardening(&self) -> Pressure {
        Pressure::from_si(self.hardening)
    }

    /// The radius of the yield surface, as a von Mises stress, after `equivalent` plastic strain.
    pub fn current_strength(&self, equivalent: f64) -> Pressure {
        Pressure::from_si(self.strength + self.hardening * equivalent)
    }

    /// The stress at a material point of `material` that has been strained to `strain` (Voigt,
    /// engineering shear, as [`PlasticStrain`]) having flowed `before`.
    ///
    /// The strain is the **total** one, not an increment: what changed since `before` was
    /// accepted is the increment, and the return is taken over it.
    ///
    /// A NaN strain answers a NaN stress. The test for yielding is written so that a NaN fails
    /// *elastic*, because the alternative is a point that reports a finite elastic stress for a
    /// strain nobody can read.
    pub fn respond(
        &self,
        material: Elastic,
        strain: [f64; 6],
        before: PlasticStrain,
    ) -> PointResponse {
        let (lambda, mu) = material.lame();
        let bulk = lambda + 2.0 * mu / 3.0;
        // The trial: everything since `before` taken as elastic.
        let mut e = [0.0f64; 6];
        for (i, v) in e.iter_mut().enumerate() {
            *v = strain[i] - before.strain[i];
        }
        let volume = e[0] + e[1] + e[2];
        let mean = bulk * volume;
        // The trial deviator as tensor components: `2μ` times the deviatoric strain on the
        // diagonal, `μ` times the engineering shear off it.
        let third = volume / 3.0;
        let s = [
            2.0 * mu * (e[0] - third),
            2.0 * mu * (e[1] - third),
            2.0 * mu * (e[2] - third),
            mu * e[3],
            mu * e[4],
            mu * e[5],
        ];
        // `q = √(3/2 · s:s)`, the off-diagonal entries counted twice because the tensor has two of
        // each.
        let ss = s[0] * s[0]
            + s[1] * s[1]
            + s[2] * s[2]
            + 2.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]);
        let q = (1.5 * ss).sqrt();
        let radius = self.strength + self.hardening * before.equivalent;
        let excess = q - radius;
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
        if excess <= 0.0 {
            return PointResponse {
                stress: stress(1.0),
                plastic: before,
                plastic_work: Pressure::from_si(0.0),
                yielded: false,
            };
        }
        // Past the surface, or NaN. The consistency condition `q − 3μΔᾱ = σy + H(ᾱ + Δᾱ)` is
        // linear in `Δᾱ`, which is the whole solve.
        let step = excess / (3.0 * mu + self.hardening);
        // The deviator shrinks by `3μΔᾱ` along itself; `n = (3/2) s / q` is the flow direction.
        let scale = 1.0 - 3.0 * mu * step / q;
        let mut plastic = before;
        for i in 0..3 {
            plastic.strain[i] += step * 1.5 * s[i] / q;
        }
        for i in 3..6 {
            // Engineering shear: twice the tensor component of `Δᾱ · (3/2) s / q`.
            plastic.strain[i] += 2.0 * step * 1.5 * s[i] / q;
        }
        plastic.equivalent += step;
        // `∫σ:dεp` along the step: the deviator does not turn within it, and on it `q` rises
        // linearly with `ᾱ` from `σy + Hᾱ₀` — so the integral is the mean of the two ends times
        // `Δᾱ`, exactly, not an estimate.
        let work = (self.strength + self.hardening * (before.equivalent + 0.5 * step)) * step;
        PointResponse {
            stress: stress(scale),
            plastic,
            plastic_work: Pressure::from_si(work),
            yielded: true,
        }
    }
}
