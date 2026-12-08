//! A fatigue life from the inelastic work a cycle does in a unit volume: the form of the
//! energy-based laws solder joints are rated by, Syed's among them.

use pantometry_core::math::{exp, ln};
use pantometry_units::Pressure;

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
