//! A coolant that warms as it goes.
//!
//! An [`Environment`] sits at one temperature however much heat it is given,
//! which is what a room does. Water in a cold plate does not: it comes in cold and leaves warm, and
//! what is downstream is cooled by what upstream has already heated. Three chips in a row on one
//! channel are three different temperatures for that reason alone, and a film to a fixed ambient
//! says they are the same.
//!
//! # The model
//!
//! Along the flow the coolant has one temperature `T_f(s)` at each place, and what it gains is what
//! the wall loses:
//!
//! ```text
//!   ṁc · dT_f/ds = G′ (T_w − T_f)
//! ```
//!
//! Over one cell, whose wall is one temperature, that is solved **exactly** rather than
//! differenced. Coolant arriving at `T_in` leaves at
//!
//! ```text
//!   T_out = T_in + (1 − e^(−G/ṁc)) (T_w − T_in)
//! ```
//!
//! and takes `ṁc (T_out − T_in)` with it, so what the block loses and what the coolant gains are
//! one number. Two things follow. A wall at one temperature gives `e^(−ΣG/ṁc)` **on any grid**;
//! and since `1 − e^(−x) ≤ x`, a cell loses heat through no more than the conductance a film to a
//! fixed ambient has, so no step has to be shorter for it.
//!
//! # What it leaves out
//!
//! **The coolant holds no heat.** Its temperature is found from the wall's as though it crossed
//! the part in no time. For water at a metre a second over 5 cm that is 0.05 s, against the seconds
//! a cold plate takes; for a slow stream over a thin part it is not small, and this does not say
//! so.
//!
//! **It does not mix sideways, and does not conduct along the flow.** Each line of cells in the
//! flow's direction is its own stream with an equal part of the flow.
//!
//! **One coefficient everywhere.** Near an inlet a real one is higher, so this runs hot there.

use pantometry_core::math;
use pantometry_units::{Area, Temperature};

use crate::{Environment, Face};

/// A stream of coolant along one face of a block, warming as it goes.
///
/// Given to [`Solid3D::losing_to_coolant`](crate::Solid3D::losing_to_coolant).
///
/// ```
/// use pantometry_thermal::{Coolant, Face};
/// use pantometry_core::units::{Area, Temperature};
///
/// // A litre a minute of water, in at 20 °C at the low end of x and out at the high end.
/// let water = Coolant {
///     inlet: Temperature::celsius(20.0),
///     towards: Face::XMax,
///     mass_flow_kg_per_s: 0.0167,
///     specific_heat_j_per_kg_k: 4182.0,
///     convection_w_per_m2_k: 3000.0,
///     area: Area::from_si(0.05 * 0.05),
/// };
/// // What warms it by one kelvin.
/// assert!((water.capacity_rate_w_per_k() - 69.8394).abs() < 1e-9);
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Coolant {
    /// The temperature it arrives at.
    pub inlet: Temperature,
    /// The face it flows **towards**: `XMax` is along `+x`, `XMin` along `−x`. It has to be one of
    /// the four beside the face it cools.
    pub towards: Face,
    /// How much of it passes, kg/s, over the whole of what is cooled. Divided equally among the
    /// lines of cells along the flow that have anything to cool.
    pub mass_flow_kg_per_s: f64,
    /// Its specific heat, J·kg⁻¹·K⁻¹. Water is 4182 at room temperature.
    pub specific_heat_j_per_kg_k: f64,
    /// The coefficient between the wall and the coolant beside it, W·m⁻²·K⁻¹. `+∞` holds the wetted
    /// surface at the coolant's temperature.
    pub convection_w_per_m2_k: f64,
    /// The wetted area, over the whole of what is cooled, as an
    /// [`Environment`]'s is.
    pub area: Area,
}

impl Coolant {
    /// `ṁc`, W/K: the watts that warm this stream by one kelvin.
    pub fn capacity_rate_w_per_k(&self) -> f64 {
        self.mass_flow_kg_per_s * self.specific_heat_j_per_kg_k
    }

    /// The film this is where the coolant has not warmed yet.
    pub(crate) fn at_the_inlet(&self) -> Environment {
        Environment {
            ambient: self.inlet,
            convection_w_per_m2_k: self.convection_w_per_m2_k,
            area: self.area,
        }
    }

    /// Whether it flows towards the high end of its axis.
    pub(crate) fn forward(&self) -> bool {
        matches!(self.towards, Face::XMax | Face::YMax | Face::ZMax)
    }

    /// Which of the block's axes it flows along.
    pub(crate) fn along(&self) -> usize {
        match self.towards {
            Face::XMin | Face::XMax => 0,
            Face::YMin | Face::YMax => 1,
            Face::ZMin | Face::ZMax => 2,
        }
    }

    /// The first thing about this no stream along `face` can have, with its value. The film's own
    /// numbers are [`environment_fault`](crate::environment_fault)'s to ask about.
    pub(crate) fn fault(&self, face: Face) -> Option<(String, f64)> {
        for (what, value) in [
            ("mass flow, kg/s,", self.mass_flow_kg_per_s),
            ("specific heat, J/kg/K,", self.specific_heat_j_per_kg_k),
            (
                "mass flow times its specific heat",
                self.capacity_rate_w_per_k(),
            ),
        ] {
            if !(value.is_finite() && value > 0.0) {
                return Some((
                    format!("the coolant's {what} must be finite and above zero"),
                    value,
                ));
            }
        }
        if !face.axes().contains(&self.along()) {
            return Some((
                format!(
                    "the coolant cannot flow towards {:?} along this face: it flows beside the \
                     face it cools, towards one of the four faces next to it",
                    self.towards
                ),
                f64::NAN,
            ));
        }
        None
    }
}

/// `1 − e^(−x)` for `x ≥ 0`: the share of the way from its own temperature to the wall's that a
/// stream goes over a conductance of `x` times its capacity rate.
///
/// By its series below a half, where the subtraction loses the digits a short cell is made of: at
/// `x = 1e-9` it keeps seven of sixteen. The series and not the platform's `exp_m1`, which is not
/// the same number everywhere.
pub(crate) fn share_taken(x: f64) -> f64 {
    if x < 0.5 {
        // x(1 − x/2(1 − x/3(… (1 − x/17)))): the first term left out is x¹⁸/18!, below 1e-21.
        let mut rest = 1.0;
        let mut n = 17.0;
        while n > 1.0 {
            rest = 1.0 - x / n * rest;
            n -= 1.0;
        }
        x * rest
    } else {
        1.0 - math::exp(-x)
    }
}

#[cfg(test)]
mod tests {
    use super::share_taken;

    /// Against the platform's own `exp_m1`, which this does not call: across the whole range, and
    /// on both sides of where the series stops.
    #[test]
    fn the_share_taken_is_one_minus_the_exponential() {
        let mut worst: f64 = 0.0;
        for n in 0..4000 {
            let x = 1e-14 * 1.01_f64.powi(n);
            if x > 700.0 {
                break;
            }
            let want = -(-x).exp_m1();
            worst = worst.max((share_taken(x) / want - 1.0).abs());
        }
        for x in [f64::from_bits(0.5_f64.to_bits() - 1), 0.5] {
            let want = -(-x).exp_m1();
            worst = worst.max((share_taken(x) / want - 1.0).abs());
        }
        // A few roundings of a double.
        assert!(worst < 1e-15, "{worst:e}");
        assert_eq!(share_taken(0.0), 0.0);
        assert_eq!(share_taken(f64::INFINITY), 1.0);
    }
}
