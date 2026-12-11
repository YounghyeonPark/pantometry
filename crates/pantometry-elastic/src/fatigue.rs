//! A fatigue life from the inelastic work a cycle does in a unit volume: the form of the
//! energy-based laws solder joints are rated by, Syed's among them; and a crack's growth a cycle
//! by Paris's law.

use crate::EnergyReleaseRate;
use pantometry_core::math::{exp, ln};
use pantometry_units::{Length, Pressure};

/// An energy-based fatigue life: a material that does `ΔW` of inelastic work a unit volume every
/// cycle fails after
///
/// ```text
///   N_f = (C ΔW)^(−k)
/// ```
///
/// cycles, `C` in `m³/J` and `k` dimensionless. It is the form Syed fitted to SnAgCu solder joints
/// (ECTC 2004), with `k = 1` and `C = 0.0019` per MPa: see [`EnergyLife::syed_snagcu`]. A Morrow
/// law, `N_f = (ΔW/W₀)^(1/m)` with Morrow's negative `m`, is the same with `C = 1/W₀` and
/// `k = −1/m`.
///
/// `ΔW` is an energy a volume, which has the dimensions of a pressure — `J/m³` is a pascal — so it
/// is a [`Pressure`], and an `Energy` over a `Volume` is one. What a [`Block`](crate::Block) gives is
/// [`plastic_work_at`](crate::Block::plastic_work_at) and
/// [`creep_work_at`](crate::Block::creep_work_at) of one element, in joules: their change over one
/// cycle, divided by the element's volume, is that element's `ΔW`. A law is fitted to a work
/// density averaged over some volume of the joint — Darveaux's and Syed's over the layer where the
/// crack runs — and one element's, at a corner where the stress is singular, moves with the mesh:
/// matching the volume the law was fitted with is the reader's.
///
/// The power is taken as `exp(−k ln(CΔW))` through [`pantometry_core::math`], so the same `ΔW`
/// is the same bits on every platform.
///
/// # Which cycle
///
/// The law is for a cycle the joint repeats. The first cycles of a body that has never been loaded
/// do different work from the ones after them — the first loading starts from no stress and flows
/// over half the range a repeated cycle does, and hardening, softening or a residual stress
/// relaxing change the next few until they settle — so a life is read from a cycle after the work
/// a cycle does has stopped changing, and that is for whatever reads it to show.
///
/// # Refused
///
/// A `C` or `k` that is not a positive finite number is no fatigue law, and a `ΔW` that is negative
/// or not finite is no cycle: [`new`](EnergyLife::new) and [`cycles`](EnergyLife::cycles) say
/// `None` rather than return a number.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EnergyLife {
    coefficient: f64,
    exponent: f64,
}

impl EnergyLife {
    /// `N_f = (C ΔW)^(−k)`: `coefficient` is `C` in `m³/J`, per pascal of work density, and
    /// `exponent` is `k`. `None` for either not positive and finite.
    pub fn new(coefficient: f64, exponent: f64) -> Option<EnergyLife> {
        if !(coefficient > 0.0 && coefficient.is_finite() && exponent > 0.0 && exponent.is_finite())
        {
            return None;
        }
        Some(EnergyLife {
            coefficient,
            exponent,
        })
    }

    /// Syed's law for SnAgCu solder joints: `N_f = (0.0019 ΔW)^(−1)`, `ΔW` in MPa.
    ///
    /// A. Syed, "Accumulated creep strain and energy density based thermal fatigue life prediction
    /// models for SnAgCu solder joints", 54th Electronic Components and Technology Conference
    /// (2004), fitted to thermal-cycling failures of SnAgCu joints in several packages. Its `ΔW` is
    /// the creep energy density of a stabilised cycle, from a constitutive model in which creep is
    /// the only inelastic strain, and the constant belongs to that model: Syed's 2006 update shows
    /// it moving with the constitutive equation. Inelastic work from a body that also yields is a
    /// different quantity; reading this law from it, or from both summed, is an extrapolation the
    /// reader makes and says.
    pub fn syed_snagcu() -> EnergyLife {
        EnergyLife {
            coefficient: 0.0019e-6,
            exponent: 1.0,
        }
    }

    /// `C`, in `m³/J`.
    pub fn coefficient(&self) -> f64 {
        self.coefficient
    }

    /// `k`.
    pub fn exponent(&self) -> f64 {
        self.exponent
    }

    /// The cycles to failure of a cycle that does `work` of inelastic work a unit volume.
    ///
    /// A cycle that does none never fails by this law, and the answer is infinite. `None` for a
    /// `work` that is negative or not finite.
    pub fn cycles(&self, work: Pressure) -> Option<f64> {
        let w = work.to_si();
        if !(w >= 0.0 && w.is_finite()) {
            return None;
        }
        if w == 0.0 {
            return Some(f64::INFINITY);
        }
        Some(exp(-self.exponent * ln(self.coefficient * w)))
    }
}

/// A fatigue crack growth law in Paris's form, written in the energy release rate: a crack whose
/// front reads `G_max` at the peak of a cycle that starts from no load grows
///
/// ```text
///   da/dN = C G_maxᵐ
/// ```
///
/// a cycle, `C` in metres a cycle per `(J/m²)ᵐ` and `m` dimensionless. Paris and Erdogan (1963)
/// wrote it in the range of the stress intensity, `da/dN = C_K ΔKᵐᴷ`; for a cycle from no load
/// `ΔK = K_max`, and `K² = E′G` in mode I, so it is this law with `m = m_K/2` and
/// `C = C_K E′^(m_K/2)` — where `E′` is `E` in plane stress and `E/(1 − ν²)` in plane strain, and
/// which of the two a body is in is the reader's to say: a [`Block`](crate::Block) held across
/// its width by rollers is in plane strain, and nothing in it knows that. Adhesive joints are rated
/// in this energy form directly, against `G_max` (Curley, Hadavinia, Kinloch and Taylor, 2000).
///
/// **What it leaves out.** No threshold, below which a real crack does not grow at all: this law
/// grows one under any `G` that is not zero, only slowly. No rise toward the toughness: where
/// `G_max` reaches it the next peak runs the crack by Griffith's criterion, which is
/// [`grow_crack`](crate::Block::grow_crack)'s and not this law's. And no load ratio: a cycle that
/// does not return to no load is a different `C`.
///
/// The power is taken as `exp(m ln G + ln C)` through [`pantometry_core::math`], so the same `G`
/// is the same bits on every platform.
///
/// # Refused
///
/// A `C` or `m` that is not a positive finite number is no growth law, and a `G` that is negative
/// or not finite is no cycle: [`new`](Paris::new) and [`rate`](Paris::rate) say `None`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Paris {
    coefficient: f64,
    exponent: f64,
}

impl Paris {
    /// `da/dN = C G_maxᵐ`: `coefficient` is `C` in metres a cycle per `(J/m²)ᵐ`, and `exponent`
    /// is `m`. `None` for either not positive and finite.
    pub fn new(coefficient: f64, exponent: f64) -> Option<Paris> {
        if !(coefficient > 0.0 && coefficient.is_finite() && exponent > 0.0 && exponent.is_finite())
        {
            return None;
        }
        Some(Paris {
            coefficient,
            exponent,
        })
    }

    /// `C`, in metres a cycle per `(J/m²)ᵐ`.
    pub fn coefficient(&self) -> f64 {
        self.coefficient
    }

    /// `m`.
    pub fn exponent(&self) -> f64 {
        self.exponent
    }

    /// How far a crack grows in one cycle whose peak reads `g`, in metres a cycle.
    ///
    /// A cycle that releases nothing grows nothing. `None` for a `g` that is negative or not
    /// finite.
    pub fn rate(&self, g: EnergyReleaseRate) -> Option<f64> {
        let g = g.to_si();
        if !(g >= 0.0 && g.is_finite()) {
            return None;
        }
        if g == 0.0 {
            return Some(0.0);
        }
        Some(exp(self.exponent * ln(g) + ln(self.coefficient)))
    }

    /// The cycles a crack takes to grow by `length`, from where it reads `start` to where it
    /// reads `end`: `∫ da/(C Gᵐ)` across it by the trapezoid rule, `½ Δa (1/(C G₀ᵐ) + 1/(C G₁ᵐ))`.
    ///
    /// Exact where `G` is the same at both ends and between them; elsewhere second order in
    /// `length` for a `G` smooth across it. Infinite where either end grows nothing — a `G` of
    /// zero. `None` for either `G` negative or not finite, or a `length` that is not positive and
    /// finite.
    pub fn cycles_across(
        &self,
        start: EnergyReleaseRate,
        end: EnergyReleaseRate,
        length: Length,
    ) -> Option<f64> {
        let (r0, r1, dx) = (self.rate(start)?, self.rate(end)?, length.to_si());
        if !(dx > 0.0 && dx.is_finite()) {
            return None;
        }
        // A rate of zero at either end is an infinite inverse, and so an infinite sum.
        Some(0.5 * dx * (1.0 / r0 + 1.0 / r1))
    }
}
