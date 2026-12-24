//! A film and a pressure drop from a channel's size.
//!
//! A [`Coolant`] asks for a coefficient, and a coefficient is not something a channel is made to:
//! what is drawn is a gap, a width and a length, and what is turned up is a flow. For **laminar
//! flow between plates** the rest is not a correlation. The flow is a parabola and the heat
//! equation across it is one ordinary differential equation, so both answers are exact.
//!
//! # What is solved
//!
//! Plates a gap `b` apart and wide compared with it, with a mean speed `u` between them. One is the
//! wetted wall, at one temperature; the other passes no heat.
//!
//! ```text
//!   pressure        ΔP = 12 μ u L / b²
//!   film, far on    h∞ = Λ k/b            Λ = 2.430368…
//!   film, near      h̄(s) = 3/2 · (6u/(9αb·s))^(1/3) · k / Γ(4/3)
//! ```
//!
//! `Λ` is the smallest number for which `θ″ + Λ·6y(1−y)·θ = 0` has a solution that is zero at the
//! wall and flat at the far plate. The near film is Lévêque's: a layer so thin that the parabola is
//! a straight line across it. The distance at which the two are equal is the
//! [`entrance`](Coolant::entrance), and what joins them there is in [`coolant`](crate::coolant).
//!
//! **The entrance is usually longer than the part.** A litre a minute of water through a 1 mm gap
//! 50 mm wide has one of half a metre. Over the first 50 mm the mean film is 2.2 times the
//! developed one, so a cold plate worked out from `Λ` alone runs that much hotter than it does.
//!
//! # What it leaves out, and which way that errs
//!
//! **The flow comes in already a parabola.** A real one comes in flat and takes a while to become
//! one. It cools harder meanwhile, so this reads hot, and it needs more pressure: turning the flat
//! flow into the parabola alone takes `ρu²/5`.
//!
//! **The side walls.** They slow the flow beside them. At ten gaps wide, the narrowest this takes,
//! the pressure is 7% higher than between plates; at fifty, 1.3%.
//!
//! **The wall is at one temperature.** Under an even flux the film is stronger, by 11% far on and
//! 21% near the inlet, so where a wall is nearer to that this reads hot.
//!
//! **Nothing turbulent.** Past a Reynolds number of 2300 there is no closed form, so it is refused
//! rather than guessed: a measured or correlated coefficient goes straight into a [`Coolant`].

use pantometry_core::Substance;
use pantometry_units::{Area, DynamicViscosity, Length, Power, Pressure, Temperature, Velocity};

use crate::{Coolant, Face};

/// `h∞ b/k`: the smallest eigenvalue of `θ″ + Λ·6y(1−y)·θ = 0`, `θ(0) = 0`, `θ′(1) = 0`. Twice it,
/// 4.8607, is the Nusselt number on the hydraulic diameter `2b`.
const DEVELOPED: f64 = 2.430_368_389_470_5;

/// `αs/(ub²)` where the entrance alone averages the developed film: `(2/3)(3/(2·Γ(4/3)·Λ))³`.
const ENTRANCE: f64 = 0.220_110_981_609_87;

/// Where laminar flow stops being what a passage does, on the hydraulic diameter.
const TURBULENT: f64 = 2300.0;

/// How many gaps wide a passage has to be for its side walls not to matter.
const PLATES: f64 = 10.0;

/// A flat channel with a coolant going through it, wetted on one wide side.
///
/// ```
/// use pantometry_core::units::{DynamicViscosity, Length, Temperature};
/// use pantometry_core::Substance;
/// use pantometry_thermal::{Face, Passage};
///
/// // A litre a minute of water under a plate 50 mm by 50 mm, 1 mm deep.
/// let under = Passage {
///     gap: Length::mm(1.0),
///     width: Length::mm(50.0),
///     length: Length::mm(50.0),
///     fluid: Substance::water(),
///     viscosity: DynamicViscosity::from_si(1.0e-3),
///     mass_flow_kg_per_s: 0.998 / 60.0,
/// };
/// assert!((under.reynolds() - 665.3).abs() < 0.1);
/// assert!((under.pressure_drop().unwrap().to_si() - 200.0).abs() < 1e-9);
/// // Three milliwatts to push it, and a film of three thousand to show for it.
/// assert!((under.pumping_power().unwrap().to_si() - 3.33e-3).abs() < 1e-5);
/// let water = under
///     .coolant(Temperature::celsius(20.0), Face::XMax)
///     .unwrap();
/// let mean = water.mean_convection(under.length);
/// assert!(mean > 3100.0 && mean < 3300.0, "{mean}");
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Passage {
    /// Between the wetted wall and the one across from it.
    pub gap: Length,
    /// Across the flow, along the wetted wall. At least ten gaps.
    pub width: Length,
    /// Along the flow.
    pub length: Length,
    /// What goes through it: its density, conductivity and specific heat are read.
    pub fluid: Substance,
    /// Its viscosity, which no [`Substance`] carries. Water's halves between 20 and 55 °C, from
    /// 1.0 to 0.5 mPa·s, so take it at the temperature the coolant will be at.
    pub viscosity: DynamicViscosity,
    /// How much goes through, kg/s.
    pub mass_flow_kg_per_s: f64,
}

impl Passage {
    /// The mean speed.
    pub fn speed(&self) -> Velocity {
        Velocity::from_si(
            self.mass_flow_kg_per_s
                / (self.fluid.density.to_si() * self.width.to_si() * self.gap.to_si()),
        )
    }

    /// `2ṁ/(μw)`: the Reynolds number on the hydraulic diameter, which between plates is twice the
    /// gap.
    pub fn reynolds(&self) -> f64 {
        2.0 * self.mass_flow_kg_per_s / (self.viscosity.to_si() * self.width.to_si())
    }

    /// What it takes to push the flow through, end to end.
    ///
    /// # Errors
    ///
    /// As [`coolant`](Passage::coolant).
    pub fn pressure_drop(&self) -> Result<Pressure, String> {
        self.check()?;
        let gap = self.gap.to_si();
        Ok(Pressure::from_si(
            12.0 * self.viscosity.to_si() * self.speed().to_si() * self.length.to_si()
                / (gap * gap),
        ))
    }

    /// That pressure times the volume moved: the power the coolant is given. A pump draws more, by
    /// its own efficiency.
    ///
    /// # Errors
    ///
    /// As [`coolant`](Passage::coolant).
    pub fn pumping_power(&self) -> Result<Power, String> {
        let volume = self.mass_flow_kg_per_s / self.fluid.density.to_si();
        Ok(Power::from_si(self.pressure_drop()?.to_si() * volume))
    }

    /// The coolant this is to the wall beside it, for
    /// [`Solid3D::losing_to_coolant`](crate::Solid3D::losing_to_coolant): the film, its entrance,
    /// and an area of the width times the length.
    ///
    /// # Errors
    ///
    /// Says which number is not one a passage can have: a size, a flow or a property of the fluid
    /// that is not finite and above zero, a width under ten gaps, or a flow that would be
    /// turbulent.
    pub fn coolant(&self, inlet: Temperature, towards: Face) -> Result<Coolant, String> {
        let (conductivity, specific_heat) = self.check()?;
        let (gap, width) = (self.gap.to_si(), self.width.to_si());
        Ok(Coolant {
            inlet,
            towards,
            mass_flow_kg_per_s: self.mass_flow_kg_per_s,
            specific_heat_j_per_kg_k: specific_heat,
            convection_w_per_m2_k: DEVELOPED * conductivity / gap,
            // ub²/α, with the speed written out: the density goes.
            entrance: Length::from_si(
                ENTRANCE * self.mass_flow_kg_per_s * specific_heat * gap / (width * conductivity),
            ),
            area: Area::from_si(width * self.length.to_si()),
        })
    }

    /// The fluid's conductivity and specific heat, or what is wrong.
    fn check(&self) -> Result<(f64, f64), String> {
        let Some(thermal) = &self.fluid.thermal else {
            return Err(format!(
                "a passage of {}, which has no thermal properties",
                self.fluid.name
            ));
        };
        let (conductivity, specific_heat) =
            (thermal.conductivity.to_si(), thermal.specific_heat.to_si());
        for (what, value) in [
            ("gap, m,", self.gap.to_si()),
            ("width, m,", self.width.to_si()),
            ("length, m,", self.length.to_si()),
            ("mass flow, kg/s,", self.mass_flow_kg_per_s),
            ("viscosity, Pa·s,", self.viscosity.to_si()),
            ("fluid's density, kg/m³,", self.fluid.density.to_si()),
            ("fluid's conductivity, W/m/K,", conductivity),
            ("fluid's specific heat, J/kg/K,", specific_heat),
        ] {
            if !(value.is_finite() && value > 0.0) {
                return Err(format!(
                    "the passage's {what} must be finite and above zero, and is {value}"
                ));
            }
        }
        let across = self.width.to_si() / self.gap.to_si();
        // A width written in gaps comes back a rounding short of ten.
        if across < PLATES * (1.0 - 1e-12) {
            return Err(format!(
                "the passage is {across:.2} gaps wide, and under {PLATES} its side walls count: it \
                 is not plates. Give a `Coolant` the coefficient of the channel it is"
            ));
        }
        let reynolds = self.reynolds();
        if reynolds > TURBULENT {
            return Err(format!(
                "the passage's Reynolds number is {reynolds:.0}, and past {TURBULENT} the flow is \
                 not laminar. Give a `Coolant` a measured or correlated coefficient"
            ));
        }
        Ok((conductivity, specific_heat))
    }
}
