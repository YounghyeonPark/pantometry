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

/// An energy-partitioning fatigue life: the plastic work and the creep work a cycle does are each
/// a damage of their own, and the damages add,
///
/// ```text
///   W_p = W_p0 N_fpᶜ      W_c = W_c0 N_fcᵈ      1/N_f = 1/N_fp + 1/N_fc
/// ```
///
/// with Morrow's negative `c` and `d`. Each half is an [`EnergyLife`], `N = (ΔW/W₀)^(1/c)`, which
/// is `(C ΔW)^(−k)` with `C = 1/W₀` and `k = −1/c`. Dasgupta et al. set it out for solder, "Solder
/// creep-fatigue analysis by an energy-partitioning approach" (J. Electron. Packag. 114(2) 152,
/// 1992); its elastic third, `U_e = U_e0 N_feᵇ`, is left
/// out, as the fits for a thermal cycle leave it.
///
/// It is the law for a body whose constitutive model has the same two halves — a rate-independent
/// plasticity and a creep beside it — because that is the model the constants were fitted with.
/// A single [`EnergyLife`] fitted to creep work, Syed's, belongs to a model in which creep is the
/// only inelastic strain, and handing it the plastic work as well is a law the fit never saw.
///
/// # Refused
///
/// What either half refuses: a work that is negative or not finite is no cycle, and
/// [`cycles`](PartitionedLife::cycles) says `None`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PartitionedLife {
    plastic: EnergyLife,
    creep: EnergyLife,
}

impl PartitionedLife {
    /// The law whose plastic damage is `plastic` and whose creep damage is `creep`.
    pub fn new(plastic: EnergyLife, creep: EnergyLife) -> PartitionedLife {
        PartitionedLife { plastic, creep }
    }

    /// Zhang, Dasgupta and Haswell's constants for SnAgCu under thermomechanical cycling:
    /// `W_p0 = 198` and `c = −0.8`, `W_c0 = 1.23e4` and `d = −1.4`, the works in MJ/m³.
    ///
    /// Q. Zhang, A. Dasgupta, P. Haswell, "Viscoplastic constitutive properties and
    /// energy-partitioning model of lead-free Sn3.9Ag0.6Cu solder alloy", 53rd Electronic Components
    /// and Technology Conference (2003), doi:10.1109/ECTC.2003.1216558. **Read as quoted**, not
    /// from the paper: L. Jannesari Ladani, "Damage initiation and evolution in voided and unvoided
    /// lead free solder joints under cyclic thermo-mechanical loading", PhD dissertation,
    /// University of Maryland (2006), Table 3-4, which gives them in mJ/mm³ and fits them with the
    /// model they belong to — elastic, rate-independent plastic with hardening, and steady-state
    /// creep. The two name different alloys: the paper's title Sn3.9Ag0.6Cu, Ladani's table
    /// Sn3.8Ag0.7Cu. Either is near a point more silver than SAC305's 3.0 and a tenth or two
    /// more copper than its 0.5, and either fit has a plasticity that hardens: a body that yields at
    /// another stress partitions its work differently, and the constants do not move with it.
    pub fn zhang_snagcu() -> PartitionedLife {
        PartitionedLife {
            plastic: EnergyLife {
                coefficient: 1.0 / 198.0e6,
                exponent: 1.0 / 0.8,
            },
            creep: EnergyLife {
                coefficient: 1.0 / 1.23e10,
                exponent: 1.0 / 1.4,
            },
        }
    }

    /// The plastic half.
    pub fn plastic(&self) -> EnergyLife {
        self.plastic
    }

    /// The creep half.
    pub fn creep(&self) -> EnergyLife {
        self.creep
    }

    /// The cycles to failure of a cycle that does `plastic` work and `creep` work a unit volume.
    ///
    /// A cycle that does neither never fails, and the answer is infinite; one that does only one
    /// fails by that half alone. `None` for either work negative or not finite.
    pub fn cycles(&self, plastic: Pressure, creep: Pressure) -> Option<f64> {
        let n_p = self.plastic.cycles(plastic)?;
        let n_c = self.creep.cycles(creep)?;
        // `1/∞` is zero, so a half with no work adds no damage, and two of none give `1/0 = ∞`.
        Some(1.0 / (1.0 / n_p + 1.0 / n_c))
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
