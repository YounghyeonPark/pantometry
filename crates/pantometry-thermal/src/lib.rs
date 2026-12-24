//! pantometry-thermal: heat, as a domain built on the `pantometry-core` kernel.
//!
//! Five domains, spanning three dimensionalities and one graph. The first two sit either side of
//! the line that matters to a scheduler:
//!
//! - [`LumpedMass`] has one temperature and no internal structure. Its stability
//!   limit is its own time constant, which is seconds for a piece of glass in still
//!   air — so it takes one step per frame and costs nothing.
//! - [`Bar1D`] resolves a gradient on a grid, and pays the explicit diffusion limit
//!   `dt < dx²/2α` for it. On a millimetre grid that is about a second in N-BK7 and
//!   seven milliseconds in aluminium, and *that* two-orders-of-magnitude gap between
//!   two parts of the same instrument is what
//!   [`Schedule::Multirate`](pantometry_core::Schedule::Multirate) exists for.
//!
//! The third answers a different question. Both of the above report *one* body:
//!
//! - [`ThermalNetwork`] is n lumped bodies joined by conductances — winding, stator,
//!   housing — and it carries the **drop across each joint**, which is the number a
//!   designer actually needs and the one a single lumped mass cannot give: it reports
//!   the temperature of the skin and the winding together. It also expresses a *contact*
//!   resistance between different materials, which [`Bar1D`]'s uniform grid cannot.
//!   A network of one node reduces to a [`LumpedMass`] bit for bit, so it inherits every
//!   check that domain already passes.
//!
//! And the fourth resolves what a bar cannot:
//!
//! - [`Solid3D`] is conduction in three dimensions on a cubic grid, which is what a hot spot
//!   needs: heat spreading *sideways* out of a spot is the whole job of a spreader plate and a
//!   fin, and a one-dimensional model has nowhere for it to go but along. It pays `dx²/6α`,
//!   a third of [`Bar1D`]'s limit, because the explicit limit tightens with every axis.
//!
//! And the fifth draws the surface [`Solid3D`] rounds to whole cells:
//!
//! - [`CutSolid`] conducts on cut cells — each cell's solid share, each face's open share and
//!   the surface through it — and on a ball, a rod and a shell every node is 4.4 to 44 times
//!   nearer its closed form than the staircase's. A scene builds it under `"surface": "cut"`.
//!   It takes no heat off the bus: its source is spread over chosen cells by the solid each holds.
//!
//! A face of a [`Solid3D`] loses heat to an [`Environment`], which stays at one temperature, or to
//! a [`Coolant`], which warms as it goes: what is downstream is cooled by what upstream has
//! already heated. See [`coolant`]. [`Passage`] finds that coolant's film, and what it takes to
//! pump, from the size of the channel it runs in.
//!
//! # Where the heat comes from
//!
//! Neither domain generates any. They consume [`HEAT`] from the kernel's
//! [`Exchange`], and the thing that publishes it is optics:
//! `SurfaceOptics::absorptance` against a `SpectralPower` is a definite number of
//! watts, and those watts have to go somewhere. That is the whole coupling, and it
//! is auditable because it goes over the bus.
//!
//! # What is deliberately simple
//!
//! Both domains are explicit and both are linear in temperature except for the
//! radiative term. There is no implicit solver, no mesh, no natural convection
//! model — a convective loss is a coefficient the caller supplies, because
//! computing one honestly means solving a fluid problem and that is a different
//! crate. The one exception is laminar flow between plates, which is solved exactly: [`Passage`]. The point here is a domain that couples correctly and reports its own
//! stability limit, not a competitive thermal solver.

// Every public item carries a doc comment. Denied rather than warned: a public physics API
// whose `Length::mm` shows a blank summary in rustdoc is documented in the sense that a
// paragraph exists somewhere, and not in the sense a reader needs.
#![deny(missing_docs)]

pub mod coolant;
pub mod cut;
pub mod network;
pub mod passage;
pub mod solid;

pub use coolant::Coolant;
pub use cut::{CutGeometry, CutSolid, Wall, WallPiece};
use glam::DVec3;
pub use network::{Node, SteadyState, ThermalNetwork};
use pantometry_core::conserved::quantity;
use pantometry_core::{
    Domain, Exchange, Interface, Kind, Lattice, Ledger, Reading, ScalarField, Substance, Violation,
};
use pantometry_units::{
    Area, Energy, HeatCapacity, Length, LengthVec, Power, Temperature, Time, Volume,
    STEFAN_BOLTZMANN,
};
pub use passage::Passage;
pub use solid::{Axis, Face, GapPatch, Solid3D, STABLE_FOURIER_3D};

/// The bus channel heat arrives on, in joules.
///
/// Joules rather than watts, because a domain steps over an interval and what
/// crossed the interface is an amount, not a rate. The publisher multiplies by its
/// own `dt`, which is what makes the audit an equality rather than an approximation.
pub const HEAT: &str = quantity::ENERGY;

/// How a body loses heat to its surroundings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Environment {
    /// The temperature the surroundings sit at, and what a body relaxes towards.
    pub ambient: Temperature,
    /// Convective coefficient `h`, W·m⁻²·K⁻¹. Still air is about 5 to 10; forced air
    /// 25 to 100; water hundreds. There is no right default, so there is no default.
    pub convection_w_per_m2_k: f64,
    /// Surface area available to lose heat through.
    pub area: Area,
}

impl Environment {
    /// A part sitting in still room air.
    pub fn still_air(ambient: Temperature, area: Area) -> Environment {
        Environment {
            ambient,
            convection_w_per_m2_k: 7.0,
            area,
        }
    }

    /// Power lost from a surface at `temperature`, convective plus radiative.
    ///
    /// The radiative term is `εσA(T⁴ - T_a⁴)`, and it is the only non-linearity in
    /// this crate. It is also not negligible: at room temperature a black surface
    /// radiates about 6 W·m⁻²·K⁻¹, which is the same order as still-air convection,
    /// so leaving it out halves the loss.
    pub fn loss_from(&self, temperature: Temperature, emissivity: f64) -> Power {
        let (t, ta) = (temperature.to_si(), self.ambient.to_si());
        let convective = self.convection_w_per_m2_k * self.area.to_si() * (t - ta);
        let radiative =
            emissivity * STEFAN_BOLTZMANN.to_si() * self.area.to_si() * (t.powi(4) - ta.powi(4));
        Power::from_si(convective + radiative)
    }
}

/// A body at one temperature.
///
/// The lumped approximation: valid when heat spreads through the body faster than it
/// escapes, which is the small-Biot-number condition `hL/k << 1`. For a 10 mm piece
/// of N-BK7 in still air that number is about 0.03, so it holds comfortably; for the
/// same piece in flowing water it does not, and [`Bar1D`] is the honest choice.
/// [`LumpedMass::biot_number`] says which situation you are in.
pub struct LumpedMass {
    name: String,
    substance: Substance,
    volume: Volume,
    /// Characteristic length for the Biot number — volume over surface area.
    thickness: Length,
    temperature: Temperature,
    environment: Environment,
    saved: Option<(Temperature, f64, f64)>,
    /// Joules taken from the bus over the run, for the books.
    absorbed: f64,
    /// Joules given up to the environment over the run.
    lost: f64,
}

impl LumpedMass {
    /// A body of one substance at one temperature, losing heat to its surroundings.
    ///
    /// `thickness` is the characteristic length for the Biot number, usually volume over
    /// surface area. It does not enter the dynamics — only
    /// [`LumpedMass::biot_number`], which is how you find out whether the lumped
    /// approximation was honest here.
    pub fn new(
        name: impl Into<String>,
        substance: Substance,
        volume: Volume,
        thickness: Length,
        initial: Temperature,
        environment: Environment,
    ) -> LumpedMass {
        LumpedMass {
            name: name.into(),
            substance,
            volume,
            thickness,
            temperature: initial,
            environment,
            saved: None,
            absorbed: 0.0,
            lost: 0.0,
        }
    }

    /// Absolute temperature of the whole body.
    pub fn temperature(&self) -> Temperature {
        self.temperature
    }

    /// Rise above ambient.
    pub fn rise(&self) -> Temperature {
        self.temperature - self.environment.ambient
    }

    /// `mc_p` for this body. Infinite if the substance has no specific heat recorded,
    /// which makes it refuse to warm rather than warm by a made-up amount.
    pub fn heat_capacity(&self) -> HeatCapacity {
        self.substance
            .heat_capacity(self.volume)
            .unwrap_or(HeatCapacity::from_si(f64::INFINITY))
    }

    /// Heat taken from the bus over the run.
    pub fn absorbed_energy(&self) -> Energy {
        Energy::from_si(self.absorbed)
    }

    /// Heat given up to the environment over the run.
    pub fn lost_energy(&self) -> Energy {
        Energy::from_si(self.lost)
    }

    /// `hL/k` — whether the lumped approximation is honest here. Under about 0.1 it
    /// is; well past that, the body has an internal gradient this domain cannot see.
    ///
    /// **Refused for a body [`step`](Domain::step) refuses, with the same refusal.** It answered
    /// one: a conductivity of −0.6 W·m⁻¹·K⁻¹ gave −0.058, which passes the `< 0.1` a caller asks
    /// of it, and a thickness of `NaN` or less gave `NaN` or a negative number. A substance with no
    /// thermal properties is refused as having no heat capacity, as its step is; this returned
    /// `+∞` for it.
    ///
    /// Zero where nothing convects, whatever conducts: no film sets up no gradient. A perfect
    /// insulator under a film is `+∞`, a body no lumped model describes.
    pub fn biot_number(&self) -> Result<f64, Violation> {
        if let Some(fault) = self.input_fault() {
            return Err(fault);
        }
        let k = self
            .substance
            .thermal
            .map_or(f64::NAN, |t| t.conductivity.to_si());
        let hl = self.environment.convection_w_per_m2_k * self.thickness.to_si();
        // `0/0` for an insulator in still air, which is not a number and is not this body.
        Ok(if hl == 0.0 { 0.0 } else { hl / k })
    }

    /// The first number this body was given that no body can have, as [`step`](Domain::step)
    /// refuses it, or `None`; and a substance that says nothing of its heat, which every question
    /// asked of the body refuses as the step does.
    ///
    /// Asked by the step and by every question that answers from the same numbers —
    /// [`biot_number`](LumpedMass::biot_number), [`time_constant`](LumpedMass::time_constant) and
    /// [`equilibrium_rise`](LumpedMass::equilibrium_rise) — because they answered for a body the
    /// step refused. On a body in still air under 5 W, settling 37.81 K up: an emissivity of `NaN`
    /// answered 71.43 K, one of 1.5 29.49 K, a film of −7 W·m⁻²·K⁻¹ 146.08 K, a film area of `NaN`
    /// **−293.15 K**, which is absolute zero, and an ambient of −10 K 71.33 K.
    fn input_fault(&self) -> Option<Violation> {
        let fault = substance_fault(&self.substance, false)
            .or_else(|| environment_fault(&self.environment, false))
            .or_else(|| size_fault("the body's volume", self.volume.to_si(), "cubic metres"))
            .or_else(|| size_fault("the body's thickness", self.thickness.to_si(), "metres"));
        if let Some((what, value)) = fault {
            return Some(Violation::at(&self.name, what, value));
        }
        let capacity = self.heat_capacity().to_si();
        if !(capacity.is_finite() && capacity > 0.0) {
            return Some(Violation::at(
                &self.name,
                "substance has no heat capacity",
                capacity,
            ));
        }
        state_fault("the body's temperature", self.temperature.to_si())
            .map(|(what, value)| Violation::at(&self.name, what, value))
    }

    /// Time constant `C/(hA)` — how long it takes to get most of the way to
    /// equilibrium, and the step this domain must not much exceed.
    /// How long it takes to settle, linearised **at the temperature it is at now**.
    ///
    /// `C / (hA + 4εσA·T³)`. Both loss paths, because the crate's own
    /// [`Environment::loss_from`] says why: at room temperature a black surface radiates about
    /// 6 W·m⁻²·K⁻¹, the same order as still-air convection, so leaving it out roughly halves
    /// the conductance and doubles this number.
    ///
    /// It used to leave it out, and reported the same time constant for a polished surface and
    /// a blackbody one. Measured on a 1.12 kg box in still air under 21 W, against the time to
    /// reach 63% of its settled rise:
    ///
    /// ```text
    ///   emissivity    was    at rest    once hot    measured
    ///         0.05   53.0      50.8        48.3      49.2 min
    ///         0.09   53.0      49.2        45.4      46.6
    ///         0.50   53.0      37.1        30.1      32.2
    ///         0.90   53.0      29.9        23.8      25.6
    /// ```
    ///
    /// **Why the temperature it is at now, and not ambient.** The radiative conductance grows
    /// as `T³`, so a body running hot settles faster than the same body at rest. This is not a
    /// constant of the body; it is a property of its current state, and a function returning
    /// one number has to say which one. The two right-hand columns above are the same call on
    /// the same body cold and settled — and the measured figure lies *between* them, because a
    /// large-signal time constant is an average over the trajectory and the small-signal one
    /// bounds it at each end.
    ///
    /// [`LumpedMass::max_stable_dt`] re-reads this every step, so a scheduler tightens as the
    /// body warms: 179 s to 143 s over that last row, against 318 s before radiation was
    /// counted at all.
    ///
    /// Infinite when nothing carries heat away — no convection and no emissivity — which is a
    /// body that never settles rather than one that settles instantly.
    ///
    /// **Refused for a body [`step`](Domain::step) refuses, with the same refusal.** It answered
    /// one, with a time a scheduler would use: a specific heat or a volume below zero gave
    /// −3294 s, a volume of zero 0 s, and a film of `NaN` a time of `NaN`. A substance with no
    /// thermal properties, which this called `+∞`, is refused as having no heat capacity, as its
    /// step is.
    pub fn time_constant(&self) -> Result<Time, Violation> {
        if let Some(fault) = self.input_fault() {
            return Err(fault);
        }
        let capacity = self.heat_capacity().to_si();
        let conductance = self.loss_conductance(self.temperature);
        if conductance <= 0.0 {
            return Ok(Time::from_si(f64::INFINITY));
        }
        Ok(Time::from_si(capacity / conductance))
    }

    /// `d(loss)/dT` at a temperature: convection plus the linearised radiative term.
    fn loss_conductance(&self, at: Temperature) -> f64 {
        linearised_loss_conductance(&self.environment, at, self.emissivity())
    }

    /// Steady-state rise for a constant absorbed power, **with radiation**.
    ///
    /// Solves `P = hA·ΔT + εσA((Tₐ+ΔT)⁴ − Tₐ⁴)` rather than `P/(hA)`. The answer a designer
    /// actually wants: not how it gets there, but where it ends up — and the radiative term is
    /// not a correction to it. On a 1.12 kg box in still air under 21 W, `P/(hA)` says 99.2 K
    /// whatever the surface is, against a measured 92.9 K at ε = 0.05 and **47.5 K at ε = 1.0**.
    /// It was over by 2.09× at the top of that range, and the error is always in the
    /// comfortable direction.
    ///
    /// One root, because the right-hand side is strictly increasing in `ΔT` above `−Tₐ`. Newton
    /// from the nearer of the two single-path answers — all of the heat by convection, or all of it
    /// by radiation — which given heat are both overestimates and approach from the side where the
    /// derivative is largest. With heat taken out they are both underestimates, and the balance
    /// being convex, the first step lands above the root. A solve that does not converge is
    /// refused rather than answered.
    ///
    /// # What it refuses
    ///
    /// **A body [`step`](Domain::step) refuses, with the same refusal**, and a power that is not
    /// a number of watts. It answered both: an emissivity of `NaN` 71.43 K where the body settles
    /// 37.81 K up, a film area of `NaN` −293.15 K, and a power of `NaN` or `−∞` **`+∞`**.
    ///
    /// **A balance below absolute zero.** A power taken out is a rise below zero, and the most the
    /// surroundings can bring in is to a body at absolute zero, `hA·Tₐ + εσA·Tₐ⁴`. Taking more
    /// than that has no balance, and a kilowatt taken out of this body answered −14 231.87 K.
    ///
    /// **A body nothing carries heat away from, given heat**: there is no balance, and it warms or
    /// cools without limit, as [`ThermalNetwork::steady_state`] refuses it. This answered `+∞`,
    /// for heat taken out as well. Given none, it keeps the heat it holds, and the rise is the one
    /// it has: this said zero, which is where it is only when it is at the ambient.
    pub fn equilibrium_rise(&self, absorbed: Power) -> Result<Temperature, Violation> {
        if let Some(fault) = self.input_fault() {
            return Err(fault);
        }
        let p = absorbed.to_si();
        if !p.is_finite() {
            return Err(Violation::at(
                &self.name,
                "the absorbed power must be finite, in watts",
                p,
            ));
        }
        let area = self.environment.area.to_si();
        let ha = self.environment.convection_w_per_m2_k * area;
        let er = self.emissivity() * STEFAN_BOLTZMANN.to_si() * area;
        let ta = self.environment.ambient.to_si();

        if ha <= 0.0 && er <= 0.0 {
            if p == 0.0 {
                return Ok(self.rise());
            }
            return Err(Violation::at(
                &self.name,
                if p > 0.0 {
                    "nothing carries heat away from this body, so there is no balance: it warms \
                     without limit"
                } else {
                    "nothing brings heat in to this body, so there is no balance: it cools \
                     without limit"
                },
                p,
            ));
        }
        if p == 0.0 {
            return Ok(Temperature::from_si(0.0));
        }
        // `(x·x)·(x·x)`, here and in the solve, so the bound and the balance it bounds are the same
        // arithmetic and neither is the platform's `powi`.
        let fourth = |x: f64| {
            let s = x * x;
            s * s
        };
        let most = ha * ta + er * fourth(ta);
        if p < -most {
            return Err(Violation::at(
                &self.name,
                format!(
                    "more is taken out of this body than its surroundings can bring in to it at \
                     absolute zero, {most} W, so there is no balance above absolute zero"
                ),
                p,
            ));
        }
        // Held at absolute zero as the solve's answer is below: at the bound `−hA·Tₐ/hA` can round
        // to a hair under `−Tₐ`, −5.7e-14 K at 20 °C and −2.3e-13 K at 1500 K.
        if er <= 0.0 {
            return Ok(Temperature::from_si((p / ha).max(-ta)));
        }

        // Start from the nearer of the two single-path answers. Each puts all of the heat through
        // one path, so given heat each is above the root and the lower is the nearer, and with heat
        // taken out each is below it and the higher is. The balance is convex in `ΔT` — the clamp
        // at absolute zero continues it with the slope it has there — so from above Newton descends
        // onto the root, and from below its first step lands above it.
        //
        // It started from the convective answer whenever there was convection, and where radiation
        // carries nearly all of the heat that is far off: under a film of 1e-9 W·m⁻²·K⁻¹ it ran out
        // of its sixty-four steps on the way down, and answered a body that settles 46.64 K below
        // its room 1115.6 K above it, and one given a watt 9797.6 K for 481.5 K.
        let radiative = (p / er + fourth(ta)).max(0.0).sqrt().sqrt() - ta;
        let mut x = if ha <= 0.0 {
            radiative
        } else if p > 0.0 {
            radiative.min(p / ha)
        } else {
            radiative.max(p / ha)
        };
        let mut converged = false;
        for _ in 0..64 {
            let t = (ta + x).max(0.0);
            let f = ha * x + er * (fourth(t) - fourth(ta)) - p;
            // Balanced to the bit, which is where a body at the bound with no convection starts,
            // with a slope of nothing to divide by.
            if f == 0.0 {
                converged = true;
                break;
            }
            let df = ha + 4.0 * er * t * t * t;
            if df <= 0.0 || !f.is_finite() {
                break;
            }
            let step = f / df;
            x -= step;
            if step.abs() <= 1e-12 * (1.0 + x.abs()) {
                converged = true;
                break;
            }
        }
        // An unconverged iterate is a plausible temperature for a balance that was not struck, as
        // `ThermalNetwork::steady_state` says of its own.
        if !converged {
            return Err(Violation::at(
                &self.name,
                "the balance did not converge in the iterations allowed",
                p,
            ));
        }
        // Not held at absolute zero, as the convective answer above is: from the convective start
        // the root came out a rounding below it at the bound, −5.7e-14 K under a film of
        // 1 W·m⁻²·K⁻¹ and −1.1e-8 K under one of 1e-6. From the nearer start, descending onto the
        // root from above, it did not once in 135 520 answers, with a hold taken out to look:
        // 33 880 bodies, rooms from 1 K to 1998.77 K and films from 1e-14 to 1e1 W·m⁻²·K⁻¹, each
        // at the bound to the bit, a unit short of it, and a part in a trillion and a billion short.
        Ok(Temperature::from_si(x))
    }

    fn emissivity(&self) -> f64 {
        self.substance.thermal.map(|t| t.emissivity).unwrap_or(0.0)
    }
}

impl Domain for LumpedMass {
    fn name(&self) -> &str {
        &self.name
    }

    fn kind(&self) -> Kind {
        Kind::Evolving
    }

    /// A tenth of the time constant. Explicit Euler on `dT/dt = -(T-Ta)/τ` is stable
    /// up to `2τ` and *accurate* nowhere near it, so the limit reported is the
    /// accuracy one — a scheduler that honours it gets a curve rather than a
    /// staircase.
    ///
    /// Infinite for a body its step refuses: it has no limit to say, and `+∞` is what a substance
    /// with no thermal properties already reported. It said zero for a film without limit, `NaN`
    /// for a film of `NaN`, and −329 s for a negative specific heat — a time a caller could use.
    /// The kernel steps any of them once and the step names the fault, so this is for a caller
    /// reading the limit, not for the schedule.
    fn max_stable_dt(&self, _now: Time) -> Time {
        self.time_constant()
            .map_or(Time::from_si(f64::INFINITY), |tau| tau / 10.0)
    }

    fn step(&mut self, _t: Time, dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
        // First, so a body whose numbers are impossible is told which one rather than that it
        // has no heat capacity — and a film of `NaN` or `+∞`, which has a capacity, is told at all.
        if let Some(fault) = self.input_fault() {
            return Err(fault);
        }
        // Then the step and the heat waiting for it, before any of the heat is taken.
        if let Some((what, value)) = step_fault(dt).or_else(|| heat_fault(bus)) {
            return Err(Violation::at(&self.name, what, value));
        }
        let capacity = self.heat_capacity();

        // This step's share of the channel, not all of it. A lumped mass is subcycled under
        // `Schedule::Multirate`, and taking the whole outer step's joules on the first substep
        // deposits them all at its beginning — which stops the substep count from improving
        // anything. See `Exchange::take_share`. Looked at first, and taken once the step stands.
        let gained = bus.peek_share(HEAT, dt);
        let lost = self
            .environment
            .loss_from(self.temperature, self.emissivity());
        let lost_joules = lost.to_si() * dt.to_si();
        let net = gained - lost_joules;
        let next = self.temperature + Temperature::from_si(net / capacity.to_si());

        // Heat taken out that takes the body below absolute zero is refused, with nothing taken.
        // A megajoule off 100 cm³ of water at 20 °C put it at −2206.85 K and answered `Ok`. Asked
        // only where heat was taken out: a film no colder than absolute zero, stepped within its
        // limit, cannot do it, and one stepped past it is a different mistake.
        if gained < 0.0 && next.to_si() < 0.0 {
            return Err(Violation::at(
                &self.name,
                "the heat taken out in this step would take the body below absolute zero, to this \
                 many kelvin",
                next.to_si(),
            ));
        }
        // **And a step longer than the body's time constant.** Nothing refuses one — explicit
        // Euler is stable to twice it — and past it the film overshoots its room: a body at 1000 K
        // stepped 1.5 time constants into a room at 0 °C came to −90.3 K and answered `Ok`, and its
        // next step refused the state as if a caller had set it.
        if next.to_si() < -ZERO_SLACK {
            return Err(Violation::at(
                &self.name,
                "this step would take the body below absolute zero, to this many kelvin: it is \
                 longer than the body's time constant, past which its film overshoots its room",
                next.to_si(),
            ));
        }
        self.absorbed += bus.take_share(HEAT, dt);
        self.lost += lost_joules;
        self.temperature = next;
        Ok(())
    }

    /// Energy this body accounts for: what is stored above ambient, plus what has
    /// already left to the environment.
    ///
    /// Not minus what it absorbed. `stored + lost` *is* what it absorbed, so
    /// subtracting that as well would cancel the entry against itself and leave the
    /// publisher's debt unmatched — the audit catches that immediately, which is how
    /// this convention got settled.
    fn ledger(&self) -> Ledger {
        let stored = self.heat_capacity().to_si() * self.rise().to_si();
        Ledger::new().with(quantity::ENERGY, stored + self.lost)
    }

    /// Everything the ledger reads, not only the temperature.
    ///
    /// `ledger()` is `stored + lost`, and `stored` follows the temperature while `lost` is a
    /// running total. Saving one and not the other means a sweep that gets rewound leaves its
    /// losses behind: under `Schedule::Iterative` the books then grow by one sweep of shed heat
    /// per iteration and the audit sees energy created out of nothing. Measured at 1567.6 J
    /// becoming 1600.9 J over forty advances of three sweeps each.
    ///
    /// It went unnoticed because nothing in this workspace has a residual, so `iterate` always
    /// converged on its first sweep and the restore branch never ran —
    /// `crates/pantometry/tests/iterative_restore.rs` supplies the domain that makes it run.
    fn checkpoint(&mut self) {
        self.saved = Some((self.temperature, self.absorbed, self.lost));
    }

    fn restore(&mut self) {
        if let Some((t, absorbed, lost)) = self.saved {
            self.temperature = t;
            self.absorbed = absorbed;
            self.lost = lost;
        }
    }

    fn supports_restore(&self) -> bool {
        true
    }

    /// One temperature, which is the whole of what a lumped model claims to know.
    fn readings(&self) -> Vec<Reading> {
        vec![
            Reading::new(
                &self.name,
                "temperature",
                self.temperature.to_si() - 273.15,
                "C",
            ),
            Reading::new(&self.name, "absorbed", self.absorbed_energy().to_si(), "J"),
        ]
    }

    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }

    fn as_any_mut(&mut self) -> Option<&mut dyn std::any::Any> {
        Some(self)
    }
}

/// One-dimensional explicit heat conduction on a uniform grid.
///
/// Exists to exercise the thing [`LumpedMass`] cannot: a real stability limit that a
/// scheduler has to subcycle around. The explicit update
/// `T'ᵢ = Tᵢ + α dt/dx² (Tᵢ₊₁ - 2Tᵢ + Tᵢ₋₁)` is stable only for
/// `α dt/dx² ≤ 1/2`, and exceeding it does not degrade the answer gracefully — it
/// oscillates and diverges within a few steps.
///
/// Ends are insulated, so the total heat is conserved exactly and the audit has
/// something sharp to check.
///
/// # What a source that stops leaves behind
///
/// **A zigzag, one alternation per cell, that flips sign every step and decays slowly near the
/// limit.** A forward step multiplies the sharpest shape the bar holds,
/// `cos((n − 1)π(i + ½)/n)`, by `1 − 4F·sin²((n − 1)π/2n)`, where `F` is
/// [`Bar1D::fourier_number`]. A scheduler subcycling the bar under `Schedule::Multirate` takes
/// the fewest substeps the limit allows, so `F` sits just under ½, and for 61 cells at 0.4978 the
/// factor is −0.990: what a source leaves when it stops keeps 99% of itself a substep,
/// alternating. The application's `05-beam-on-bar` scene is that bar under a beam whose reserve
/// runs out, and its middle cell ends 1.3e-4 K under its peak of 0.14697 K from it. That is the
/// scheme, and it stays inside the bounds a step at or under ½ keeps; it is left
/// rather than damped, because damping it means a step at `F ≤ ¼`, twice the substeps for every
/// bar. A caller who wants a smooth profile after an abrupt stop steps at half the stable step
/// or less, `F ≤ ¼`, where the factor is positive — `sin²(π/2n)` at ¼, under 0.01 from 16 cells.
/// `a_zigzag_decays_by_the_closed_form_and_flips_near_the_limit` holds the factor to each gap.
pub struct Bar1D {
    name: String,
    substance: Substance,
    /// Temperatures at the cell centres.
    cells: Vec<f64>,
    saved: Vec<f64>,
    /// What [`Bar1D::absorbed_energy`] said at the checkpoint. A restore that left it counted a
    /// sweep thrown away as heat received: three windows of three sweeps read 0.09 J for the
    /// 0.03 J the bar had taken, with the temperatures and the books right.
    saved_absorbed: f64,
    dx: Length,
    /// Cross-sectional area, for turning joules into a temperature.
    area: Area,
    /// The boundary this bar offers to other domains, one face per cell, if it has one.
    boundary: Option<Interface>,
    /// The face area [`Bar1D::exposing`] was given, as given. The boundary holds it clamped:
    /// `Interface::uniform` reads a negative or `NaN` area as zero, so the number somebody
    /// mistyped is not there to refuse.
    face_area: Option<f64>,
    absorbed: f64,
    /// The temperature the stored heat is measured from — see [`Bar1D::stored_heat`].
    reference: f64,
}

impl Bar1D {
    /// A bar of `cells` cells, each `dx` long, all starting at `initial`.
    pub fn new(
        name: impl Into<String>,
        substance: Substance,
        cells: usize,
        dx: Length,
        area: Area,
        initial: Temperature,
    ) -> Bar1D {
        let cells = cells.max(2);
        let temps = vec![initial.to_si(); cells];
        Bar1D {
            name: name.into(),
            substance,
            cells: temps.clone(),
            saved: temps,
            saved_absorbed: 0.0,
            dx,
            area,
            boundary: None,
            face_area: None,
            absorbed: 0.0,
            reference: initial.to_si(),
        }
    }

    /// Expose the bar's long side as an [`Interface`], one face per cell.
    ///
    /// Without this the bar can only be heated lumpedly, and the heat lands in cell 0
    /// because that is where a surface absorbing light *would* put it if the bar knew where
    /// the surface was. It does not: `Exchange::publish` carries an amount and no place, so
    /// "the light hit the middle" is unsayable.
    ///
    /// With it, whoever illuminates the bar publishes a [`Flux`](pantometry_core::Flux) over these faces and the
    /// heat appears where it landed. One face per cell deliberately: the two sides then
    /// share a discretisation, so nothing has to interpolate, and interpolation is where a
    /// coupling loses energy. A publisher on a different grid resamples explicitly with
    /// [`Flux::resample`](pantometry_core::Flux::resample), which the bus insists on rather than doing quietly.
    ///
    /// `face_area` is the area of one cell's exposed side, which is not the bar's
    /// cross-section — a bar conducts along its length and is illuminated across it. It is
    /// only used to turn a lumped total into a distribution, so it does not enter the
    /// conduction at all.
    pub fn exposing(mut self, boundary: impl Into<String>, face_area: Area) -> Bar1D {
        self.boundary = Some(Interface::uniform(boundary, self.cells.len(), face_area));
        self.face_area = Some(face_area.to_si());
        self
    }

    /// The first number this bar was given that no bar can have, as [`step`](Domain::step)
    /// refuses it, or `None`: its substance, its cell length, its cross-section and the area of an
    /// exposed face. See `size_fault` for what each did before it was asked.
    fn input_fault(&self) -> Option<Violation> {
        substance_fault(&self.substance, false)
            .or_else(|| size_fault("the bar's cell length", self.dx.to_si(), "metres"))
            .or_else(|| {
                size_fault(
                    "the bar's cross-section",
                    self.area.to_si(),
                    "square metres",
                )
            })
            .or_else(|| {
                self.face_area
                    .and_then(|a| size_fault("the exposed face's area", a, "square metres"))
            })
            .or_else(|| {
                self.cells
                    .iter()
                    .enumerate()
                    .find_map(|(i, t)| state_fault(&format!("cell {i}'s temperature"), *t))
            })
            .map(|(what, value)| Violation::at(&self.name, what, value))
    }

    /// The boundary other domains publish onto, if [`Bar1D::exposing`] gave it one.
    pub fn boundary(&self) -> Option<&Interface> {
        self.boundary.as_ref()
    }

    /// Temperature of one cell, clamped to the ends of the bar.
    pub fn temperature_at(&self, index: usize) -> Temperature {
        Temperature::from_si(self.cells[index.min(self.cells.len() - 1)])
    }

    /// How many cells the bar is cut into.
    pub fn cell_count(&self) -> usize {
        self.cells.len()
    }

    /// Mean temperature along the bar.
    pub fn mean_temperature(&self) -> Temperature {
        Temperature::from_si(self.cells.iter().sum::<f64>() / self.cells.len() as f64)
    }

    /// Temperature difference between the ends — what a gradient looks like from
    /// outside, and what a lumped model reports as zero.
    pub fn end_to_end(&self) -> Temperature {
        Temperature::from_si(self.cells[self.cells.len() - 1] - self.cells[0])
    }

    fn cell_capacity(&self) -> f64 {
        let volume = Volume::from_si(self.area.to_si() * self.dx.to_si());
        self.substance
            .heat_capacity(volume)
            .map(|c| c.to_si())
            .unwrap_or(f64::INFINITY)
    }

    /// Heat held, measured from the temperature the bar started at.
    ///
    /// The reference point of an enthalpy is arbitrary, so it should be chosen for
    /// precision, and the natural-looking choice is the bad one. Against absolute zero a
    /// 20 mm aluminium bar of 1 cm² section holds 1.42 kJ, and a millijoule arriving is a
    /// change in the seventh significant figure — so differencing two such numbers leaves a
    /// rounding floor of a few times 10⁻¹² J whatever the transfer was, and the audit's
    /// *relative* check on a 1 mJ step is then asking for precision the arithmetic threw
    /// away. Refining the grid makes it worse rather than better: 1.6×10⁻¹² J at 41 cells
    /// against 7.3×10⁻¹² J at 161, because there are more absolute temperatures to add up.
    ///
    /// Measured from the initial temperature, the number being summed *is* the change, and
    /// the audit's precision tracks the heat that moved rather than the enthalpy it moved
    /// within.
    fn stored_heat(&self) -> f64 {
        self.cell_capacity() * self.cells.iter().map(|t| t - self.reference).sum::<f64>()
    }

    /// Heat taken from the bus over the run.
    pub fn absorbed_energy(&self) -> Energy {
        Energy::from_si(self.absorbed)
    }

    /// `α dt/dx²`, the number that must stay at or under 1/2.
    pub fn fourier_number(&self, dt: Time) -> f64 {
        let Some(alpha) = self.substance.diffusivity() else {
            return f64::INFINITY;
        };
        alpha.to_si() * dt.to_si() / (self.dx.to_si() * self.dx.to_si())
    }
}

impl Domain for Bar1D {
    fn books_balance(&self) -> bool {
        true
    }

    fn name(&self) -> &str {
        &self.name
    }

    /// `dx²/(2α)` — the explicit diffusion limit, exactly.
    fn max_stable_dt(&self, _now: Time) -> Time {
        let Some(alpha) = self.substance.diffusivity() else {
            return Time::from_si(f64::INFINITY);
        };
        Time::from_si(self.dx.to_si() * self.dx.to_si() / (2.0 * alpha.to_si()))
    }

    fn step(&mut self, _t: Time, dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
        // First: a negative conductivity or capacity gives a negative Fourier number, which is
        // under one half and was stepped; and a negative cell length or cross-section, whose
        // Fourier number is fine, gives a cell a negative capacity, which heat cools.
        if let Some(fault) = self.input_fault() {
            return Err(fault);
        }
        // Then the step and the heat waiting for it, on the channel and on the faces, before any
        // of it is taken. A face's joules are looked at one by one, so the refusal names the face
        // they arrive on.
        if let Some((what, value)) = step_fault(dt).or_else(|| heat_fault(bus)) {
            return Err(Violation::at(&self.name, what, value));
        }
        // On this bar's faces only: a flux on another grid is refused below as one, by
        // `peek_share_on`, and looked at here it would name a face the bar does not have.
        let offered = self.boundary.as_ref().and_then(|b| {
            bus.peek_on(b, HEAT)
                .filter(|flux| flux.faces() == b.faces())
        });
        if let Some(flux) = offered {
            if let Some((face, joules)) = flux
                .per_face()
                .iter()
                .enumerate()
                .find(|(_, j)| !j.is_finite())
            {
                return Err(Violation::at(
                    &self.name,
                    format!("the heat arriving on face {face} must be finite, in joules"),
                    *joules,
                ));
            }
        }
        let f = self.fourier_number(dt);
        if !f.is_finite() {
            return Err(Violation::at(&self.name, "substance has no diffusivity", f));
        }
        // Refuse rather than diverge. A scheduler honouring `max_stable_dt` never
        // sees this; one that ignores it gets told which limit it broke and by how
        // much, instead of a bar full of oscillating nonsense.
        if f > 0.5 + 1e-12 {
            return Err(Violation {
                quantity: "Fourier number".to_string(),
                site: format!("{} (explicit conduction)", self.name),
                before: 0.5,
                after: f,
                scale: 0.5,
                tolerance: 1e-12,
            });
        }

        let capacity = self.cell_capacity();

        // Heat that knows where it landed: this step's share of it, face by face. On another grid
        // it is refused by the look that would read it, which leaves it where it was offered,
        // before anything else is taken. It came second once, after the lumped share had gone
        // into cell 0, so a step refused for a flux on the wrong grid kept the share it had
        // already taken.
        //
        // A share, and not the whole window's flux, because the bar subcycles: it took the whole
        // on its first substep once, and stepped the rest with nothing arriving. At the Fourier
        // number of 0.4978 the scheduler gives it, a slug on one face excites a sawtooth that
        // keeps 0.99 of itself a substep and flips its sign, so a bar of 61 cells heated on its
        // middle face for 0.2 s ended with that cell at 0.1129 K and its neighbours at
        // 0.1384 K, and one substep later the other way round.
        let arriving = match self.boundary.as_ref() {
            Some(boundary) => Some(bus.peek_share_on(boundary, HEAT, dt)?),
            None => None,
        };
        // Lumped heat has no place, so it goes into the first cell — where a surface
        // absorbing light would put it, if the bar knew where the surface was. This step's
        // share of it: the bar subcycles hard under `Schedule::Multirate`, and taking the whole
        // interval at once would put every joule of it in the first substep. Both looked at, and
        // taken once the step stands.
        let gained = bus.peek_share(HEAT, dt);

        // Insulated ends: the boundary cell exchanges with its one neighbour only,
        // which is what makes the total conserved to the last bit.
        let previous = self.cells.clone();
        let last = previous.len() - 1;
        for i in 0..=last {
            let left = previous[i.saturating_sub(1)];
            let right = previous[(i + 1).min(last)];
            self.cells[i] = previous[i] + f * (left - 2.0 * previous[i] + right);
        }

        // The heat goes in after the sweep, as a source the step adds: `T′ = T + F·∇²T + s`,
        // the sweep reading the state the step began in. It went in before, "so it spreads on
        // the same step it arrives", and that read the bar a sweep ahead of its heat: from a
        // uniform start, the state after every step was this order's with one more sweep taken
        // and nothing arriving, to the bit, so a settled bar read every cell one step's arrival
        // short, less its mean. Nothing was lost, so no audit could see it. Under constant power
        // into the first of 16 cells the first gap carried 0.893, 0.733 and 0.467 of its share
        // at Fourier numbers of 0.1, 0.25 and 0.5 — `1 − F·n/(n − 1)` exactly — and the beam in
        // `beam_heats_where_it_lands.rs` read its settled hot spot 1.04% low at a 0.5 ms window,
        // where it reads 0.19% now. Added after, every gap carries its share at every step,
        // because a forward step settles on the semi-discrete profile of a linear operator
        // exactly. `ThermalNetwork` met the same thing on its first joint and says so beside its
        // own source.
        self.cells[0] += gained / capacity;
        if let Some(flux) = arriving.as_ref() {
            for (cell, joules) in self.cells.iter_mut().zip(flux.per_face()) {
                *cell += joules / capacity;
            }
        }

        // Heat taken out that takes a cell below absolute zero is refused, and the bar and the bus
        // are as they were: a kilojoule off the first cell of a bar at 20 °C put it at −3840.45 K
        // and answered `Ok`. Asked of the cells heat was taken out of, the first for the lumped
        // share and each face its own: the sweep alone, within its limit, is an average of
        // temperatures that are not below zero.
        let taken_out =
            |i: usize| (i == 0 && gained < 0.0) || arriving.as_ref().is_some_and(|f| f.at(i) < 0.0);
        if let Some(i) = (0..self.cells.len()).find(|&i| taken_out(i) && self.cells[i] < 0.0) {
            let would = self.cells[i];
            self.cells = previous;
            return Err(Violation::at(
                &self.name,
                format!(
                    "the heat taken out in this step would take cell {i} below absolute zero, to \
                     this many kelvin"
                ),
                would,
            ));
        }
        // Taken in the order they were taken before the step could refuse, the faces' first, so
        // the bus counts what it gave in the order it always did.
        let landed = match self.boundary.as_ref() {
            Some(boundary) => Some(bus.take_share_on(boundary, HEAT, dt)?),
            None => None,
        };
        self.absorbed += bus.take_share(HEAT, dt);
        if let Some(flux) = landed {
            self.absorbed += flux.total();
        }
        Ok(())
    }

    /// Heat gained since the start. The ends are insulated, so this is exactly what
    /// came in over the bus — see the note on [`LumpedMass::ledger`] for why the
    /// absorbed total is not subtracted here as well.
    fn ledger(&self) -> Ledger {
        Ledger::new().with(quantity::ENERGY, self.stored_heat())
    }

    fn checkpoint(&mut self) {
        self.saved.clone_from(&self.cells);
        self.saved_absorbed = self.absorbed;
    }

    fn restore(&mut self) {
        self.cells.clone_from(&self.saved);
        self.absorbed = self.saved_absorbed;
    }

    fn supports_restore(&self) -> bool {
        true
    }

    /// Mean and peak in celsius, and what it has absorbed.
    ///
    /// Both ends of the profile, because a bar's whole reason to exist rather than a lumped mass
    /// is that those two differ — reporting the mean alone would describe it as the thing it is
    /// not.
    fn readings(&self) -> Vec<Reading> {
        let peak = (0..self.cells.len())
            .map(|i| self.temperature_at(i).to_si())
            .fold(f64::MIN, f64::max);
        vec![
            Reading::new(
                &self.name,
                "mean",
                self.mean_temperature().to_si() - 273.15,
                "C",
            ),
            Reading::new(&self.name, "peak", peak - 273.15, "C"),
            Reading::new(&self.name, "absorbed", self.absorbed_energy().to_si(), "J"),
        ]
    }

    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }

    /// **And mutably**, because a domain that can be read and not written is one a coupling can
    /// only fail at silently — `Simulation::domain_as_mut` returns `None` when this is missing.
    fn as_any_mut(&mut self) -> Option<&mut dyn std::any::Any> {
        Some(self)
    }

    /// The bar reads as a temperature field, so a renderer never has to know it is a bar.
    fn as_field(&self) -> Option<&dyn pantometry_core::ScalarField> {
        Some(self)
    }
}

/// The bar as a temperature field, in kelvin.
///
/// The first implementation of [`ScalarField`] in the workspace, and it exists to answer a
/// question rather than to be used internally: the trait was written as the interface a
/// visualiser would read a simulation through, and until something implemented it, whether
/// it was the *right* interface was a guess. Two things came out of implementing it.
///
/// # The bar lies along x, and is uniform in y and z
///
/// Cell `i` is centred at `(i + ½)·dx`, so the bar occupies `0` to `n·dx`. Off the ends the
/// value is held constant, which is not a fudge: the ends are insulated, so the temperature
/// really does stop changing there. Off-axis it is uniform, which is not an approximation
/// being hidden either — a one-dimensional model *is* the claim that nothing varies across
/// the bar, and [`LumpedMass::biot_number`] is where you check whether that claim holds.
///
/// # `at` ignores the time it is given, and that is the interface's one rough edge
///
/// [`ScalarField::at`] takes a [`Time`], because a closed-form field like
/// [`Motion`](pantometry_core::Motion) can answer for any instant. A marched domain cannot: it
/// holds *now* and nothing else. So the argument is ignored here, and a caller wanting a
/// different instant has to have recorded one.
///
/// The default [`ScalarField::rate`] would then read zero — it differences `at` across two
/// times — which would be wrong rather than merely unavailable, since the bar is visibly
/// heating. It is overridden below, and the fix is not a workaround: a diffusive field's
/// time derivative *is* `α∇²T`, so the governing equation supplies from the present state
/// exactly what the finite difference wanted history for.
///
/// # The derivatives use the domain's own stencil
///
/// [`ScalarField`] offers central differences over a step you choose, and its documentation
/// says a field that knows better should override them. This one does: `gradient` and
/// `laplacian` use the same mirrored three-point stencil that [`Domain::step`] integrates,
/// evaluated on the cells rather than by re-sampling the interpolated field. So the field
/// reports what the domain actually believes, and the `h` argument is ignored — asking for
/// a derivative on a scale finer than `dx` is asking for information the bar does not have.
///
/// They have to come from the cells rather than from `at`, and the reason is worth stating:
/// `at` interpolates linearly, so its exact second derivative is zero between nodes and
/// infinite at them. A Laplacian read off the interpolant would be useless. The cost is that
/// `gradient` is not quite the derivative of `at` — it is the derivative the *scheme* uses —
/// and that is an unavoidable property of sampling a discrete field, not a rough edge that
/// could be polished out.
impl ScalarField for Bar1D {
    /// **Centred** — the values are cell averages and none sits on a boundary.
    ///
    /// Without this a caller sampling on this field's own grid gets its cell *boundaries*, and
    /// the peak of anything sharp comes out low. See [`Lattice`].
    fn lattice(&self) -> Lattice {
        Lattice::Centred
    }

    /// **Kelvin**, because that is what the cells hold.
    ///
    /// Not celsius. `readings` reports celsius and a picture of a bar usually wants celsius, but
    /// both of those are *conversions a view chooses*; the field returns what it stores. Labelling
    /// this "C" would have put 293.15 under a degrees-celsius header, which is the failure a unit
    /// on a legend exists to prevent.
    fn unit(&self) -> &'static str {
        "K"
    }

    fn at(&self, p: LengthVec, _t: Time) -> f64 {
        let last = self.cells.len() - 1;
        // Position in cell-index space: cell centres land on the integers.
        let u = p.to_si().x / self.dx.to_si() - 0.5;
        // The NaN case is spelled out rather than folded into a negated comparison: it is a
        // real input a visualiser can hand over, and it must not reach the cast below.
        if u.is_nan() || u <= 0.0 {
            return self.cells[0];
        }
        if u >= last as f64 {
            return self.cells[last];
        }
        let i = u.floor() as usize;
        let f = u - i as f64;
        self.cells[i] * (1.0 - f) + self.cells[i + 1] * f
    }

    fn gradient(&self, p: LengthVec, _t: Time, _h: Length) -> DVec3 {
        let (left, _, right) = self.stencil_at(p);
        DVec3::new((right - left) / (2.0 * self.dx.to_si()), 0.0, 0.0)
    }

    fn laplacian(&self, p: LengthVec, _t: Time, _h: Length) -> f64 {
        let (left, centre, right) = self.stencil_at(p);
        let dx = self.dx.to_si();
        (left - 2.0 * centre + right) / (dx * dx)
    }

    /// `∂T/∂t = α∇²T` — the heat equation, evaluated rather than differenced.
    ///
    /// Conduction only. Heat arriving over the bus is a source term the field cannot see,
    /// so during illumination this reports how fast the bar is *spreading* what it has, not
    /// how fast it is warming. Away from the beam those are the same number.
    fn rate(&self, p: LengthVec, t: Time, _dt: Time) -> f64 {
        let Some(alpha) = self.substance.diffusivity() else {
            return 0.0;
        };
        alpha.to_si() * self.laplacian(p, t, self.dx)
    }
}

impl Bar1D {
    /// The three cell values the domain's own update uses at this point, with the ends
    /// mirrored exactly as [`Domain::step`] mirrors them.
    ///
    /// Past either end the stencil goes flat, so the derivatives agree with [`ScalarField::at`]
    /// holding its value out there. Inside, mirroring is what makes the ends insulated —
    /// but note what that does *not* mean. On a cell-centred grid the first sample sits half
    /// a cell inside the wall, so the gradient reported at `x = 0` is the mirrored estimate
    /// `(T₁ − T₀)/2dx` and not zero. Insulation shows up as no heat crossing the boundary,
    /// which the conservation audit checks; it does not show up as a zero slope at a
    /// position the grid cannot sample.
    fn stencil_at(&self, p: LengthVec) -> (f64, f64, f64) {
        let last = self.cells.len() - 1;
        let x = p.to_si().x / self.dx.to_si();
        // The bar occupies [0, L], so the walls are inside it and only points beyond them go
        // flat. NaN spelled out for the same reason as in `at`.
        if x.is_nan() || x < 0.0 {
            let v = self.cells[0];
            return (v, v, v);
        }
        if x >= self.cells.len() as f64 {
            let v = self.cells[last];
            return (v, v, v);
        }
        let i = (x as usize).min(last);
        (
            self.cells[i.saturating_sub(1)],
            self.cells[i],
            self.cells[(i + 1).min(last)],
        )
    }
}

/// `d(loss)/dT` for an environment at a temperature: convection plus the linearised radiative
/// term `4εσAT³`.
///
/// Shared by [`LumpedMass::time_constant`] and [`ThermalNetwork`] rather than written out twice,
/// so the two cannot drift apart. A network of one node has to reduce to a lumped mass *exactly*
/// — [`one_node_is_a_lumped_mass_bit_for_bit`] compares the two bit for bit over a whole
/// trajectory including the step limit — and a second copy of this expression is the obvious way
/// for that to quietly stop being true.
///
/// [`one_node_is_a_lumped_mass_bit_for_bit`]: https://github.com/YounghyeonPark/pantometry-core/blob/main/crates/pantometry-thermal/tests/network_closed_forms.rs
pub(crate) fn linearised_loss_conductance(
    environment: &Environment,
    at: Temperature,
    emissivity: f64,
) -> f64 {
    let area = environment.area.to_si();
    let t = at.to_si().max(0.0);
    environment.convection_w_per_m2_k * area
        + 4.0 * emissivity * STEFAN_BOLTZMANN.to_si() * area * t * t * t
}

/// The first of `substance`'s thermal numbers that no substance can have, with its value, or `None`.
///
/// **Each of these ran, and none of them said anything.** Measured on a block, a bar, a lumped mass
/// and a network before this existed, stepped by hand and through `Simulation`:
///
/// - a conductivity that is `NaN`, infinite or negative made a block an **insulator**: its limit
///   infinite, nothing moving, and the audit content, because nothing moving conserves;
/// - a negative specific heat or density moved heat **up** its gradient, to 1e37 K in a block,
///   and gave a bar a negative limit that it stepped under;
/// - an emissivity outside `0..=1` radiated more than a black body does, or took in what it sent;
/// - a liquid's negative specific heat took a block with no way to lose heat from 100 °C to
///   −8.6 °C, and a melting point that was not a number made every cell of a block `NaN`.
///
/// **The whole of the thermal block, not only what a domain reads of it.** A bar does not radiate,
/// and an emissivity of 1.5 on one is still a substance that is wrong: the same substance put in a
/// block would radiate with it, and a refusal that depended on which domain was given it would let
/// a mistake through until it reached the one that noticed.
///
/// A substance with **no** thermal properties is not refused here. Every domain already refuses to
/// step one, as having no heat capacity or no diffusivity, and says so.
///
/// `k = 0` is a perfect insulator and is allowed. [`Solid3D`] documents it as a fill and guards
/// its face mean for it; [`Substance::check`] refuses it, because a catalogue entry that conducts
/// nothing is a transcription mistake, and a domain told to model nothing has been told something.
///
/// The phase change — the liquid, the melting point and the latent heat — is read only when `melts`
/// says so, because [`Solid3D`] is the one domain that melts a substance; the others step its solid
/// and have no phase for a mistake there to reach.
pub(crate) fn substance_fault(substance: &Substance, melts: bool) -> Option<(String, f64)> {
    let thermal = substance.thermal?;
    let name = &substance.name;
    let density = substance.density.to_si();
    if !(density.is_finite() && density > 0.0) {
        return Some((
            format!("{name}'s density must be finite and positive"),
            density,
        ));
    }
    let fusion = substance.fusion.filter(|_| melts);
    let melted = fusion.and_then(|f| f.liquid).map(|l| ("liquid ", l));
    for (phase, t) in std::iter::once(("", thermal)).chain(melted) {
        let k = t.conductivity.to_si();
        if !(k.is_finite() && k >= 0.0) {
            return Some((
                format!("{name}'s {phase}conductivity must be finite and zero or more"),
                k,
            ));
        }
        let c = t.specific_heat.to_si();
        if !(c.is_finite() && c > 0.0) {
            return Some((
                format!("{name}'s {phase}specific heat must be finite and positive"),
                c,
            ));
        }
        if !(0.0..=1.0).contains(&t.emissivity) {
            return Some((
                format!("{name}'s {phase}emissivity must be in 0..=1"),
                t.emissivity,
            ));
        }
    }
    // Where it melts and what that takes. A point that is not a number names no phase, and every
    // enthalpy read against it is `NaN`; a latent heat of nothing or less is a block that never
    // melts, holding each cell in the phase it began in whatever its temperature.
    if let Some(f) = fusion {
        let point = f.melting_point.to_si();
        if !(point.is_finite() && point > 0.0) {
            return Some((
                format!("{name}'s melting point must be finite and above absolute zero, in kelvin"),
                point,
            ));
        }
        let latent = f.latent_heat.to_si();
        if !(latent.is_finite() && latent > 0.0) {
            return Some((
                format!("{name}'s latent heat must be finite and positive"),
                latent,
            ));
        }
    }
    None
}

/// The first number of `environment` a body cannot lose heat to, with its value, or `None`.
///
/// The film was the quieter half. Measured before this existed: a `NaN` film coefficient, area or
/// ambient made every temperature `NaN` and the refusal, where there was one, named the books
/// rather than the film; a negative coefficient or area **lost nothing**, which is an insulated
/// body answering in silence; and an ambient below absolute zero was taken as one.
///
/// **A film without limit**, `h = +∞`, is a surface held at the ambient, and whether a domain can
/// say that is the domain's: [`Solid3D`] puts its film in series with the half cell behind the
/// face, so an infinite film is the half cell's finite conductance and the limit a block reports,
/// and `film_without_limit` is what says it may. A lumped body has nothing in series with its
/// film, so its limit is zero and its step `NaN`, and it is refused.
///
/// An area or a coefficient of **zero** is a surface that loses nothing, which is a body a caller
/// can mean, and both are allowed. So is an ambient of exactly zero kelvin.
pub(crate) fn environment_fault(
    environment: &Environment,
    film_without_limit: bool,
) -> Option<(String, f64)> {
    let h = environment.convection_w_per_m2_k;
    let unlimited = film_without_limit && h == f64::INFINITY;
    if !(unlimited || (h.is_finite() && h >= 0.0)) {
        return Some((
            if film_without_limit {
                "the film's convection_w_per_m2_k must be zero or more, or +inf to hold the surface \
                 at the ambient"
                    .to_string()
            } else {
                "the film's convection_w_per_m2_k must be finite and zero or more".to_string()
            },
            h,
        ));
    }
    let area = environment.area.to_si();
    if !(area.is_finite() && area >= 0.0) {
        return Some((
            "the film's area must be finite and zero or more".to_string(),
            area,
        ));
    }
    let ambient = environment.ambient.to_si();
    if !(ambient.is_finite() && ambient >= 0.0) {
        return Some((
            "the film's ambient must be finite and at or above absolute zero, in kelvin"
                .to_string(),
            ambient,
        ));
    }
    None
}

/// `what`, a size no body can have, with its value, or `None`.
///
/// A length, an area or a volume is finite and positive. **Each of these ran, and none of them said
/// anything**, measured before this existed: a bar whose cell length or cross-section was negative
/// was given a millijoule and its heated cell **cooled**, 293.1459 K against 293.1541 K, with its
/// books saying the millijoule had arrived, so no audit could see it; a cross-section of zero put
/// the cell at `+∞`, one of `NaN` at `NaN`, and one of `+∞` moved nothing, each answered `Ok`. A
/// block whose cells were a millimetre less than nothing cooled under a milliwatt, to 292.90 K where
/// it warms to 295.34 K. A lumped body's or a network node's volume of zero, `NaN` or less was
/// refused by its step as having no heat capacity, and answered by every other question asked of
/// it: `ThermalNetwork::steady_state` solved the node as if it were fine, and its time constant was
/// zero, `+∞` or −800 s. A thickness, which only the Biot number reads, was never asked at all.
///
/// Zero is refused with the rest. A body of no volume holds no heat and a bar of no section
/// conducts none, and each is a division by zero in the step rather than a limit a caller can mean.
pub(crate) fn size_fault(what: &str, value: f64, unit: &str) -> Option<(String, f64)> {
    (!(value.is_finite() && value > 0.0)).then(|| {
        (
            format!("{what} must be finite and positive, in {unit}"),
            value,
        )
    })
}

/// How far below absolute zero a temperature a step left, with nothing taken out, can be: a
/// microkelvin. A block's limit is checked to `1 + 6e-12` of itself and a bar's and a network's to
/// `1e-12`, so a step a hair past its limit beside a room at absolute zero can overshoot it: one
/// cell of aluminium under a film, stepped 5.9e-12 past its limit into a room at 0 K, came to
/// −4.3e-12 of the temperature it started from, measured from 1 K to 1e5 K and films from 0.1 to
/// 1e4 W·m⁻²·K⁻¹ — −4.3e-7 K from 1e5 K, and a microkelvin from 2.3e5 K. Exactly at the limit it
/// came to nothing below zero.
///
/// Asked of a state and of a step that took nothing out. A step that takes heat out is asked to
/// zero, because what takes a cell below it there is the heat, not the rounding.
pub(crate) const ZERO_SLACK: f64 = 1e-6;

/// `what`, a temperature nothing can be at, with its value, or `None`: finite, and at or above
/// absolute zero, in kelvin.
///
/// Asked of the state a step starts from, which the caller set. Measured before this existed: a
/// lumped body, a bar, a block and a network started at −10 K each stepped and answered `Ok`, the
/// lumped body to 5.43 K and the bar holding −10 K, and started at `NaN` each stepped to `NaN`; a
/// block given −50 K by `set_temperature` stepped on from it, and one given a kilojoule taken out
/// by `deposit` stepped with a cell at −206 386 K.
///
/// **Within [`ZERO_SLACK`] below zero is zero**, because a step can leave that much with nothing
/// taken out: the limits allow a step a few parts in 10¹² past them, and beside a room at absolute
/// zero that is as far below it.
pub(crate) fn state_fault(what: &str, kelvin: f64) -> Option<(String, f64)> {
    (!(kelvin.is_finite() && kelvin >= -ZERO_SLACK)).then(|| {
        (
            format!("{what} must be finite and at or above absolute zero, in kelvin"),
            kelvin,
        )
    })
}

/// The step asked for, if no body can take it, with its value, or `None`.
///
/// `NaN`, negative or infinite seconds. Measured before this existed: a lumped body and a network
/// stepped `NaN` seconds to `NaN` temperatures and answered `Ok`; a block stepped −1 s ran its
/// conduction backwards, from 350 K beside 293 K to **4274.5 K beside −3631.2 K**, and a bar and a
/// lumped body took the heat waiting on the bus as they did; a network stepped −1 s did nothing and
/// said so as success; and a bar or a block told `NaN` seconds was refused as a substance with no
/// diffusivity, which sent its caller to a substance that was fine.
///
/// **Zero is a step**, and is allowed. What one does with heat on the bus is the bus's: under a bare
/// `Exchange` a step of no length takes the whole channel, as [`Exchange::take_share`] says it does
/// when it is not told an interval.
pub(crate) fn step_fault(dt: Time) -> Option<(String, f64)> {
    let h = dt.to_si();
    (!(h.is_finite() && h >= 0.0)).then(|| {
        (
            "the step must be finite and zero or more seconds".to_string(),
            h,
        )
    })
}

/// Heat waiting on the bus that is not a number of joules, with its value, or `None`.
///
/// Looked at before any of it is taken, so a step refused for it leaves it there. Measured before
/// this existed: `NaN` or `+∞` joules on the channel stepped a lumped body, a bar, a block and a
/// network to `NaN` or `+∞` and each answered `Ok`. The whole channel and not this step's share,
/// because a share of a channel that is finite is finite, and of one that is not, is not.
pub(crate) fn heat_fault(bus: &Exchange) -> Option<(String, f64)> {
    let waiting = bus.peek(HEAT);
    (!waiting.is_finite()).then(|| {
        (
            "the heat waiting on the bus must be finite, in joules".to_string(),
            waiting,
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The box from the report that opened this: 1.122 kg, 96x60x60 mm, still air, 21 W.
    ///
    /// A real part from a downstream project rather than an invented one, and the emissivity is
    /// the parameter because that is exactly what the old functions were blind to.
    fn radiating_box(emissivity: f64) -> LumpedMass {
        use pantometry_units::SpecificHeat;
        let (area, vol) = (0.030_24, 3.456e-4);
        let mut substance = Substance::aluminium_6061();
        substance.density = Density::kg_per_m3(1.122 / vol);
        if let Some(t) = substance.thermal.as_mut() {
            t.specific_heat = SpecificHeat::j_per_kg_k(600.0);
            t.emissivity = emissivity;
        }
        LumpedMass::new(
            "box",
            substance,
            Volume::from_si(vol),
            Length::from_si(vol / area),
            Temperature::celsius(25.0),
            Environment {
                ambient: Temperature::celsius(25.0),
                convection_w_per_m2_k: 7.0,
                area: Area::from_si(area),
            },
        )
    }

    /// Step to steady state under 21 W and report the settled rise.
    fn settle(body: &mut LumpedMass) -> f64 {
        let mut bus = Exchange::new();
        for k in 0..400_000 {
            bus.publish(HEAT, 21.0);
            body.step(Time::s(k as f64), Time::s(1.0), &mut bus)
                .unwrap();
        }
        body.rise().to_si()
    }

    use pantometry_core::{Flux, Schedule, Simulation};
    use pantometry_units::Density;

    fn lens_volume() -> Volume {
        // A 25 mm disc, 5 mm thick.
        Volume::from_si(std::f64::consts::PI * 0.0125f64.powi(2) * 0.005)
    }

    fn lens_area() -> Area {
        // Two faces plus the rim.
        let r = 0.0125f64;
        Area::from_si(2.0 * std::f64::consts::PI * r * r + std::f64::consts::TAU * r * 0.005)
    }

    fn lens(initial_c: f64) -> LumpedMass {
        LumpedMass::new(
            "lens",
            Substance::borosilicate_crown(),
            lens_volume(),
            Length::mm(5.0),
            Temperature::celsius(initial_c),
            Environment::still_air(Temperature::celsius(20.0), lens_area()),
        )
    }

    /// The lumped approximation is only honest when the Biot number is small, and the
    /// domain says which situation it is in rather than assuming.
    #[test]
    fn the_lumped_approximation_declares_when_it_applies() {
        let glass_in_air = lens(20.0).biot_number().unwrap();
        assert!(
            glass_in_air < 0.1,
            "still air over 5 mm of glass should be lumpable, Bi = {glass_in_air}"
        );

        // The same glass in flowing water is not lumpable: h is two orders larger.
        let mut wet = lens(20.0);
        wet.environment.convection_w_per_m2_k = 500.0;
        let wet = wet.biot_number().unwrap();
        assert!(wet > 1.0, "Bi = {wet}");

        // A substance with no thermal data cannot answer at all, and says so — as its step does.
        let unknown = LumpedMass::new(
            "unknown",
            Substance::bulk("x", Density::g_per_cm3(2.0)),
            lens_volume(),
            Length::mm(5.0),
            Temperature::celsius(20.0),
            Environment::still_air(Temperature::celsius(20.0), lens_area()),
        );
        let refusal = unknown.biot_number().unwrap_err();
        assert_eq!(
            refusal.quantity, "substance has no heat capacity",
            "{refusal}"
        );
    }

    /// Newton's law of cooling has a closed form: `ΔT(t) = ΔT₀ exp(-t/τ)`. Integrated
    /// with steps under the reported limit, the domain reproduces it — which is what
    /// says both the physics and the stability limit are right.
    #[test]
    fn cooling_follows_the_exponential_it_should() {
        // Radiation would add a second loss path and spoil the closed form, so this
        // one case turns it off to test the convective term alone.
        let mut body = lens(30.0);
        body.substance.thermal.as_mut().unwrap().emissivity = 0.0;
        let tau = body.time_constant().unwrap();
        // 5.3 J/K of heat capacity against 9.6 mW/K of still-air conductance is
        // 549 s — nine minutes. A glass lens is a poor conductor with real heat
        // capacity, so it settles slowly, and that slowness is why its thermal domain
        // takes one step per video frame while a metal mount's does not.
        assert!(
            (tau.to_si() - 549.0).abs() < 5.0,
            "a lens in still air settles over about nine minutes, tau = {} s",
            tau.to_si()
        );

        let initial_rise = body.rise().to_si();

        // Run for one whole time constant, in `steps` equal pieces.
        let run = |steps: u32| {
            let mut body = lens(30.0);
            body.substance.thermal.as_mut().unwrap().emissivity = 0.0;
            let dt = tau / steps as f64;
            let mut bus = Exchange::new();
            for _ in 0..steps {
                body.step(Time::ZERO, dt, &mut bus).unwrap();
            }
            body.rise().to_si()
        };

        // Against the *discrete* closed form first: explicit Euler on
        // `dT/dt = -(T-Ta)/tau` is exactly `(1 - h/tau)^n`, and the domain reproduces
        // it to machine precision. This is what says the update is the integrator it
        // claims to be, with no stray factor hiding in the heat capacity.
        for steps in [10u32, 100, 1000] {
            let discrete = initial_rise * (1.0 - 1.0 / steps as f64).powi(steps as i32);
            let got = run(steps);
            assert!(
                (got / discrete - 1.0).abs() < 1e-9,
                "{steps} steps: got {got:.6} K, discrete solution {discrete:.6} K"
            );
        }

        // Then against the *continuous* one, which is the physics. Euler undershoots
        // it, and the shortfall is first order in the step: 5.2% at tau/10, 0.51% at
        // tau/100, 0.05% at tau/1000 — a clean factor of ten each time, which is what
        // first order means and why `max_stable_dt` reports tau/10 rather than the
        // 2*tau that mere stability would allow.
        let exact = initial_rise * (-1.0f64).exp();
        let shortfall = |steps: u32| (exact - run(steps)) / exact;
        assert!((shortfall(10) - 0.0522).abs() < 1e-3, "{}", shortfall(10));
        assert!((shortfall(100) - 0.0051).abs() < 1e-3, "{}", shortfall(100));
        assert!(
            (shortfall(10) / shortfall(100) - 10.0).abs() < 1.0,
            "first order: ratio {}",
            shortfall(10) / shortfall(100)
        );
        assert!(run(10) < initial_rise, "it should have cooled");
    }

    /// Radiation is not a small correction at room temperature: for a black surface
    /// it is the same order as still-air convection, and leaving it out halves the
    /// loss. That is the mistake this test exists to make impossible.
    #[test]
    fn radiation_matters_as_much_as_convection() {
        let env = Environment::still_air(Temperature::celsius(20.0), lens_area());
        let hot = Temperature::celsius(30.0);
        let with_radiation = env.loss_from(hot, 0.90).to_si();
        let without = env.loss_from(hot, 0.0).to_si();
        let radiative = with_radiation - without;
        assert!(
            radiative / without > 0.6 && radiative / without < 1.0,
            "radiation is {:.2} of convection, not negligible",
            radiative / without
        );
        // At ambient nothing is lost either way.
        assert!(env.loss_from(Temperature::celsius(20.0), 0.9).to_si().abs() < 1e-12);
        // And a colder body gains, with the sign to prove it.
        assert!(env.loss_from(Temperature::celsius(10.0), 0.9).to_si() < 0.0);
    }

    /// **`equilibrium_rise` agrees with stepping the domain**, whatever the surface is.
    ///
    /// It used to be `P/(hA)`, which reports the same rise for a polished surface and a
    /// blackbody one, and was over by 2.09x at the top of that range — always in the
    /// comfortable direction. It solves the full balance now.
    ///
    /// Asserted against `step`, and that is the point: the crate had two public functions
    /// disagreeing with its own physics while `Environment::loss_from`'s documentation
    /// explained exactly why that would be wrong. Reported by a downstream project that built
    /// a conclusion on the old number and had to retract the mechanism.
    ///
    /// `quoted / settled` across the emissivity range was 1.07, 1.12, 1.37, 1.58, 1.99, 2.09.
    #[test]
    fn the_equilibrium_agrees_with_stepping_there_at_every_emissivity() {
        for e in [0.0, 0.05, 0.3, 0.9, 1.0] {
            let mut body = radiating_box(e);
            let quoted = body.equilibrium_rise(Power::w(21.0)).unwrap().to_si();
            let settled = settle(&mut body);
            assert!(
                (quoted / settled - 1.0).abs() < 1e-6,
                "emissivity {e}: quoted {quoted:.4} K, settled {settled:.4} K"
            );
        }
        // And the surface matters, which is the whole complaint: a black box settles at about
        // half the rise of a polished one under the same load, where `P/(hA)` said 99.2 K for
        // both.
        let (mut black, mut shiny) = (radiating_box(1.0), radiating_box(0.05));
        let (b, s) = (settle(&mut black), settle(&mut shiny));
        assert!(b < 0.55 * s, "black {b:.1} K against polished {s:.1} K");
    }

    /// **The time constant tightens as the body warms**, and brackets the large-signal value.
    ///
    /// `4εσA·T³` grows with temperature, so this is a property of the state and not of the
    /// body. The measured figure — time to 63% of the settled rise — must lie between the value
    /// at rest and the value once hot, because a large-signal time constant is an average over
    /// the trajectory that the small-signal one bounds at each end.
    ///
    /// At ε = 0.9: 29.9 min at rest, 23.8 once settled, 25.6 large-signal. Before radiation was
    /// counted it was 53.0 whatever the surface was.
    #[test]
    fn the_time_constant_brackets_the_measured_one_and_tightens_when_hot() {
        let cold = radiating_box(0.9);
        let tau_cold = cold.time_constant().unwrap().to_si();

        let mut body = radiating_box(0.9);
        let settled = settle(&mut body);
        let tau_hot = body.time_constant().unwrap().to_si();
        assert!(
            tau_hot < tau_cold,
            "hot {tau_hot:.1} s against cold {tau_cold:.1} s"
        );

        let mut probe = radiating_box(0.9);
        let mut bus = Exchange::new();
        let mut t63 = f64::NAN;
        for k in 0..400_000 {
            bus.publish(HEAT, 21.0);
            probe
                .step(Time::s(k as f64), Time::s(1.0), &mut bus)
                .unwrap();
            let reached = probe.rise().to_si() >= settled * (1.0 - 1.0 / std::f64::consts::E);
            if t63.is_nan() && reached {
                t63 = k as f64;
            }
        }
        assert!(
            tau_hot < t63 && t63 < tau_cold,
            "the measured {:.1} min should lie between {:.1} and {:.1}",
            t63 / 60.0,
            tau_hot / 60.0,
            tau_cold / 60.0
        );
        // The scheduler follows it: a tenth of a time constant that is now shorter.
        assert!(body.max_stable_dt(Time::ZERO) < cold.max_stable_dt(Time::ZERO));
    }

    /// A body with no way to lose heat never settles, rather than settling instantly: given heat
    /// it has no balance, and given none it keeps the heat it holds.
    ///
    /// Given heat, or heat taken out, this was `+∞` for both; given none, a rise of zero, which is
    /// where a body is only when it is at the ambient. The body here is 30 K above it.
    #[test]
    fn a_body_that_cannot_lose_heat_has_no_equilibrium() {
        let sealed = LumpedMass::new(
            "sealed",
            Substance::aluminium_6061(),
            Volume::from_si(1e-4),
            Length::mm(10.0),
            Temperature::celsius(50.0),
            Environment {
                ambient: Temperature::celsius(20.0),
                convection_w_per_m2_k: 0.0,
                area: Area::from_si(0.0),
            },
        );
        for (watts, how) in [(1.0, "warms"), (-1.0, "cools")] {
            let refusal = sealed.equilibrium_rise(Power::w(watts)).unwrap_err();
            assert!(
                refusal.quantity.contains(how) && refusal.before == watts,
                "{watts} W: {refusal}"
            );
        }
        let kept = sealed.equilibrium_rise(Power::w(0.0)).unwrap().to_si();
        assert_eq!(kept, sealed.rise().to_si(), "it keeps its heat");
        assert!((kept - 30.0).abs() < 1e-12, "{kept}");
        assert!(sealed.time_constant().unwrap().to_si().is_infinite());
    }

    /// With no convection at all the root is the Stefan-Boltzmann one, exactly.
    ///
    /// The case the old `P/(hA)` divided by zero on and returned infinity for — a body in
    /// vacuum has an equilibrium, and it is a closed form.
    #[test]
    fn a_body_in_vacuum_settles_where_stefan_boltzmann_says() {
        let (area, vol) = (0.030_24, 3.456e-4);
        let emissivity = 0.8;
        let mut substance = Substance::aluminium_6061();
        if let Some(t) = substance.thermal.as_mut() {
            t.emissivity = emissivity;
        }
        let vacuum = LumpedMass::new(
            "vac",
            substance,
            Volume::from_si(vol),
            Length::from_si(vol / area),
            Temperature::celsius(25.0),
            Environment {
                ambient: Temperature::celsius(25.0),
                convection_w_per_m2_k: 0.0,
                area: Area::from_si(area),
            },
        );
        let rise = vacuum.equilibrium_rise(Power::w(21.0)).unwrap().to_si();
        // Closed form, computed here: T = (P/(eps A sigma) + Ta^4)^(1/4).
        let ta = Temperature::celsius(25.0).to_si();
        let want =
            (21.0 / (emissivity * STEFAN_BOLTZMANN.to_si() * area) + ta.powi(4)).powf(0.25) - ta;
        assert!(
            (rise / want - 1.0).abs() < 1e-9,
            "vacuum: got {rise:.4} K, closed form {want:.4} K"
        );
    }

    /// The answer a designer wants: where does it end up.
    ///
    /// Asserted against stepping there rather than against a band, and the band is why. This
    /// test used to require 1 K to 20 K, which the convective-only formula satisfied and the
    /// real answer does not: 10 mW into this lens settles **0.60 K** up, because borosilicate
    /// radiates and the old formula pretended it did not. The band was wide enough to look
    /// generous and narrow enough to encode the bug.
    #[test]
    fn equilibrium_rise_is_the_number_that_matters() {
        let mut body = lens(20.0);
        let quoted = body.equilibrium_rise(Power::mw(10.0)).unwrap().to_si();

        let mut bus = Exchange::new();
        for k in 0..200_000 {
            bus.publish(HEAT, 0.010);
            body.step(Time::s(k as f64), Time::s(1.0), &mut bus)
                .unwrap();
        }
        let settled = body.rise().to_si();
        assert!(
            (quoted / settled - 1.0).abs() < 1e-6,
            "quoted {quoted:.6} K, settled {settled:.6} K"
        );
        // Small enough to matter for a focus and not for the glass, which is the point of
        // the number — and that check lives on Substance.
        assert!(quoted > 0.1 && quoted < 2.0, "got {quoted} K");
        assert_eq!(
            Substance::borosilicate_crown().survives(Temperature::from_si(quoted)),
            Some(true)
        );
    }

    /// Explicit conduction refuses to run past its stability limit rather than
    /// diverging. This is the failure mode the whole `max_stable_dt` mechanism
    /// exists to prevent, and here it is caught even when a caller ignores it.
    #[test]
    fn explicit_conduction_refuses_an_unstable_step() {
        let mut bar = Bar1D::new(
            "bar",
            Substance::aluminium_6061(),
            20,
            Length::mm(1.0),
            Area::from_si(1e-4),
            Temperature::celsius(20.0),
        );
        let limit = bar.max_stable_dt(Time::ZERO);
        // Aluminium on a millimetre grid: about 7 ms.
        assert!(
            (limit.in_ms() - 7.2).abs() < 0.2,
            "limit {} ms",
            limit.in_ms()
        );
        assert!((bar.fourier_number(limit) - 0.5).abs() < 1e-12);

        let mut bus = Exchange::new();
        assert!(bar.step(Time::ZERO, limit, &mut bus).is_ok());
        let err = bar
            .step(Time::ZERO, limit * 1.5, &mut bus)
            .expect_err("past the limit must not be attempted");
        assert_eq!(err.quantity, "Fourier number");
        assert!(err.after > 0.5, "{err}");
    }

    /// Glass and aluminium differ by two orders of magnitude in how big a step they
    /// can take on the same grid — which is the concrete reason a multirate schedule
    /// is not a premature optimisation.
    #[test]
    fn two_materials_on_one_grid_need_different_steps() {
        let bar = |s: Substance| {
            Bar1D::new(
                "bar",
                s,
                10,
                Length::mm(1.0),
                Area::from_si(1e-4),
                Temperature::celsius(20.0),
            )
            .max_stable_dt(Time::ZERO)
            .to_si()
        };
        let glass = bar(Substance::borosilicate_crown());
        let metal = bar(Substance::aluminium_6061());
        assert!((glass - 0.967).abs() < 0.02, "glass {glass} s");
        assert!((metal - 0.0072).abs() < 0.001, "metal {metal} s");
        assert!(glass / metal > 100.0, "ratio {}", glass / metal);
    }

    /// Insulated conduction conserves heat exactly and flattens a gradient
    /// monotonically — the two things the heat equation is supposed to do.
    #[test]
    fn conduction_conserves_heat_and_flattens_a_gradient() {
        let mut bar = Bar1D::new(
            "bar",
            Substance::aluminium_6061(),
            21,
            Length::mm(1.0),
            Area::from_si(1e-4),
            Temperature::celsius(20.0),
        );
        // A hot spot in the middle.
        bar.cells[10] = Temperature::celsius(60.0).to_si();
        let total_before: f64 = bar.cells.iter().sum();
        let spread_before = bar.cells.iter().cloned().fold(0.0f64, f64::max)
            - bar.cells.iter().cloned().fold(f64::MAX, f64::min);

        let dt = bar.max_stable_dt(Time::ZERO);
        let mut bus = Exchange::new();
        for _ in 0..500 {
            bar.step(Time::ZERO, dt * 0.9, &mut bus).unwrap();
        }

        let total_after: f64 = bar.cells.iter().sum();
        assert!(
            (total_after / total_before - 1.0).abs() < 1e-12,
            "insulated ends must conserve heat exactly: {total_before} -> {total_after}"
        );
        let spread_after = bar.cells.iter().cloned().fold(0.0f64, f64::max)
            - bar.cells.iter().cloned().fold(f64::MAX, f64::min);
        assert!(
            spread_after < spread_before / 10.0,
            "the gradient should have flattened: {spread_before} -> {spread_after}"
        );
        // A lumped model would have reported zero gradient from the start; this one
        // still sees a little.
        assert!(bar.mean_temperature().in_celsius() > 21.0);
    }

    /// **What a place-aware flux buys, stated as the difference it makes.** The same
    /// joules, delivered to the same bar, once as a lumped total and once resolved over the
    /// boundary, land somewhere different — and the resolved one lands where the light
    /// actually was.
    ///
    /// This is the check that could not be written before: the lumped bus had no way to say
    /// "the middle", so both runs would have been the same run.
    #[test]
    fn heat_arrives_where_the_flux_says_it_did() {
        let build = || {
            Bar1D::new(
                "bar",
                Substance::aluminium_6061(),
                21,
                Length::mm(1.0),
                Area::from_si(1e-4),
                Temperature::celsius(20.0),
            )
        };
        let joules = 2.0;

        // Lumped: everything into cell 0, because there is nothing else it could mean.
        let mut lumped = build();
        let mut bus = Exchange::new();
        bus.publish(HEAT, joules);
        lumped
            .step(Time::ZERO, Time::from_si(1e-4), &mut bus)
            .unwrap();

        // Resolved: all of it onto face 10, the middle of the bar.
        let mut resolved = build().exposing("bar face", Area::from_si(1e-4));
        let boundary = resolved.boundary().expect("it was just given one").clone();
        assert_eq!(
            boundary.faces(),
            21,
            "one face per cell, so nothing interpolates"
        );
        let mut spot = vec![0.0; 21];
        spot[10] = joules;
        bus.publish_on(&boundary, HEAT, &Flux::from_faces(spot))
            .unwrap();
        resolved
            .step(Time::ZERO, Time::from_si(1e-4), &mut bus)
            .unwrap();
        // And a step with nothing arriving, for the spot to spread: the heat goes in after the
        // sweep, so the step that brings it leaves every other cell where it was.
        resolved
            .step(Time::ZERO, Time::from_si(1e-4), &mut bus)
            .unwrap();

        // Same energy in, by the domain's own accounting.
        assert!(
            (resolved.absorbed_energy().to_si() - lumped.absorbed_energy().to_si()).abs() < 1e-15,
            "the two runs must differ in place, not in amount"
        );
        assert!(
            bus.unclaimed().next().is_none(),
            "and nothing was left on the bus"
        );

        // But a different bar. The lumped run is hot at the end it was told nothing about;
        // the resolved one is hot in the middle, where the beam was.
        let lumped_end = lumped.temperature_at(0).in_celsius();
        let lumped_middle = lumped.temperature_at(10).in_celsius();
        assert!(
            lumped_end > lumped_middle + 1.0,
            "lumped heat piled up at cell 0"
        );
        assert!(
            (lumped_middle - 20.0).abs() < 1e-9,
            "and never reached the middle"
        );

        let resolved_end = resolved.temperature_at(0).in_celsius();
        let resolved_middle = resolved.temperature_at(10).in_celsius();
        assert!(
            resolved_middle > resolved_end + 1.0,
            "resolved heat is in the middle"
        );
        assert!(
            (resolved_end - 20.0).abs() < 1e-9,
            "and the end is untouched"
        );
        // Spread to both sides of the spot, and symmetrically, which a one-sided injection can
        // never be. Spread first: after the step that brought the heat its neighbours were at
        // 20 °C still, and two cells at rest are symmetric about anything.
        let left = resolved.temperature_at(9).in_celsius() - 20.0;
        let right = resolved.temperature_at(11).in_celsius() - 20.0;
        assert!(
            left > 1e-2,
            "the spot did not spread: its neighbour rose {left} K"
        );
        assert!(
            (left - right).abs() < 1e-12,
            "asymmetric about the spot: {left} K against {right} K"
        );
    }

    /// A distribution the bar cannot read is refused, and refusing it means the step fails
    /// rather than heating the wrong cells. The bar's grid is the discretisation; a
    /// publisher on a different one has to say so.
    #[test]
    fn a_flux_on_the_wrong_grid_stops_the_step() {
        let mut bar = Bar1D::new(
            "bar",
            Substance::aluminium_6061(),
            21,
            Length::mm(1.0),
            Area::from_si(1e-4),
            Temperature::celsius(20.0),
        )
        .exposing("bar face", Area::from_si(1e-4));
        let boundary = bar.boundary().unwrap().clone();

        // A joule with no place first, which the bar puts in its first cell, so that it has a
        // gradient: on a uniform bar a sweep moves nothing, and a refused step that had swept
        // would look like one that had not.
        let mut bus = Exchange::new();
        bus.publish(HEAT, 1.0);
        bar.step(Time::ZERO, Time::from_si(1e-4), &mut bus).unwrap();
        let before: Vec<f64> = (0..21).map(|i| bar.temperature_at(i).to_si()).collect();
        assert!(
            before[0] > before[1] + 1.0,
            "the first step left no gradient to move: {before:?}"
        );

        // An illuminator on a 64-pixel grid, which is a perfectly reasonable thing to be.
        let camera = Interface::uniform("bar face", 64, Area::from_si(1e-4) * (21.0 / 64.0));
        bus.publish_on(&camera, HEAT, &Flux::spread_over(2.0, &camera))
            .unwrap();
        // And another joule with no place.
        bus.publish(HEAT, 1.0);

        let err = bar
            .step(Time::ZERO, Time::from_si(1e-4), &mut bus)
            .expect_err("a 64-face flux is not a 21-cell bar");
        assert!(err.quantity.contains("expected 21"), "{err}");
        // Nothing moved and nothing was taken: every cell is where it was, to the bit, and the
        // plain joule is still on the bus. It was not, while the step took the plain share
        // first, put it in cell 0 and counted it absorbed, and only then met the flux it could
        // not read.
        for (i, was) in before.iter().enumerate() {
            assert_eq!(
                bar.temperature_at(i).to_si(),
                *was,
                "cell {i} moved in a step that was refused"
            );
        }
        assert_eq!(
            bar.absorbed_energy().to_si(),
            1.0,
            "the refused step counted heat absorbed"
        );
        assert_eq!(bus.peek(HEAT), 1.0, "the refused step took the plain joule");

        // Resampling first is what works, and the bar then gets all of it.
        let crossed = bus
            .take_on(&camera, HEAT)
            .unwrap()
            .resample(&camera, &boundary)
            .unwrap();
        bus.publish_on(&boundary, HEAT, &crossed).unwrap();
        bar.step(Time::ZERO, Time::from_si(1e-4), &mut bus).unwrap();
        assert!((bar.absorbed_energy().to_si() - 4.0).abs() < 1e-12);
        assert!(bus.unclaimed().next().is_none());
    }

    /// The field reads the bar where the bar is, and holds its value past the insulated
    /// ends rather than running off the array.
    #[test]
    fn the_field_samples_the_bar_and_stops_at_its_ends() {
        let mut bar = Bar1D::new(
            "bar",
            Substance::aluminium_6061(),
            5,
            Length::mm(1.0),
            Area::from_si(1e-4),
            Temperature::celsius(20.0),
        );
        // A ramp, so every cell is distinguishable.
        for (i, cell) in bar.cells.iter_mut().enumerate() {
            *cell = 300.0 + i as f64;
        }
        let at = |mm: f64| bar.at(LengthVec::mm(mm, 0.0, 0.0), Time::ZERO);

        // Cell centres are at 0.5, 1.5, ... mm and read exactly.
        for i in 0..5 {
            assert!(
                (at(i as f64 + 0.5) - (300.0 + i as f64)).abs() < 1e-12,
                "cell {i}"
            );
        }
        // Halfway between two centres is halfway between their values.
        assert!((at(1.0) - 300.5).abs() < 1e-12);
        assert!((at(3.75) - 303.25).abs() < 1e-12);

        // Past either end the value is held. The ends are insulated, so the temperature
        // really does stop changing there — this is the physics, not a clamp for safety.
        assert!((at(-50.0) - 300.0).abs() < 1e-12);
        assert!((at(0.0) - 300.0).abs() < 1e-12);
        assert!((at(5.0) - 304.0).abs() < 1e-12);
        assert!((at(1e6) - 304.0).abs() < 1e-12);
        assert!(
            (at(f64::NAN) - 300.0).abs() < 1e-12,
            "a NaN must not index the array"
        );

        // Uniform across the bar, which is what a one-dimensional model asserts.
        assert_eq!(
            bar.at(LengthVec::mm(2.5, 0.0, 0.0), Time::ZERO),
            bar.at(LengthVec::mm(2.5, 40.0, -70.0), Time::ZERO)
        );
    }

    /// Gradient and Laplacian against closed forms. A linear ramp has a constant gradient
    /// and no curvature; a quadratic has a curvature the three-point stencil gets exactly,
    /// because a second difference of a quadratic is not an approximation.
    #[test]
    fn the_fields_derivatives_match_their_closed_forms() {
        let dx = 1e-3;
        let build = |f: &dyn Fn(f64) -> f64| {
            let mut bar = Bar1D::new(
                "bar",
                Substance::aluminium_6061(),
                21,
                Length::from_si(dx),
                Area::from_si(1e-4),
                Temperature::celsius(20.0),
            );
            for (i, cell) in bar.cells.iter_mut().enumerate() {
                *cell = f((i as f64 + 0.5) * dx);
            }
            bar
        };
        let probe = LengthVec::from_si(DVec3::new(10.5 * dx, 0.0, 0.0));
        let h = Length::from_si(dx);

        // T = 300 + 40x, so dT/dx = 40 K/m everywhere and the curvature is zero.
        let ramp = build(&|x| 300.0 + 40.0 * x);
        let g = ramp.gradient(probe, Time::ZERO, h);
        assert!((g.x - 40.0).abs() < 1e-9, "got {g}");
        assert!(
            g.y == 0.0 && g.z == 0.0,
            "a 1D bar has no transverse gradient"
        );
        assert!(
            ramp.laplacian(probe, Time::ZERO, h).abs() < 1e-6,
            "a ramp has no curvature"
        );

        // T = 300 + 5000x², so d²T/dx² = 10000 K/m² exactly, and dT/dx = 10000x.
        let curved = build(&|x| 300.0 + 5000.0 * x * x);
        let lap = curved.laplacian(probe, Time::ZERO, h);
        assert!((lap / 10_000.0 - 1.0).abs() < 1e-9, "got {lap}");
        let g = curved.gradient(probe, Time::ZERO, h);
        assert!((g.x / (10_000.0 * 10.5 * dx) - 1.0).abs() < 1e-9, "got {g}");

        // Past the ends the derivatives go to zero, because that is where `at` goes flat.
        // A field whose gradient disagreed with its own values would be worse than useless
        // to a visualiser, which reads both.
        for outside in [-5.0 * dx, 30.0 * dx] {
            let p = LengthVec::from_si(DVec3::new(outside, 0.0, 0.0));
            assert_eq!(
                curved.gradient(p, Time::ZERO, h),
                DVec3::ZERO,
                "at {outside}"
            );
            assert_eq!(curved.laplacian(p, Time::ZERO, h), 0.0, "at {outside}");
        }

        // But *at* the insulated wall the gradient is not zero, and pretending otherwise
        // would be a lie about what a cell-centred grid knows: its first sample is half a
        // cell inside, where the temperature really is still changing.
        let wall = LengthVec::ZERO;
        let expected = (curved.cells[1] - curved.cells[0]) / (2.0 * dx);
        assert!((curved.gradient(wall, Time::ZERO, h).x - expected).abs() < 1e-9);
        assert!(expected > 0.0, "the mirrored estimate is not zero");
    }

    /// **The check that makes the field worth having.** The rate it reports is exactly what
    /// the domain does on its next step — not approximately, to the last bit.
    ///
    /// That is not a coincidence and it is the reason `rate` is overridden. The explicit
    /// update *is* `T += α·dt·∇²T` on this stencil, so evaluating the governing equation and
    /// taking the step are the same arithmetic. A visualiser drawing `rate` is drawing what
    /// is about to happen, and the default finite difference in time — which would have
    /// needed history the domain does not keep — would have read zero.
    #[test]
    fn the_reported_rate_is_exactly_the_step_the_domain_takes() {
        let dx = 1e-3;
        let mut bar = Bar1D::new(
            "bar",
            Substance::aluminium_6061(),
            21,
            Length::from_si(dx),
            Area::from_si(1e-4),
            Temperature::celsius(20.0),
        );
        bar.cells[10] = Temperature::celsius(60.0).to_si();
        bar.cells[14] = Temperature::celsius(35.0).to_si();

        let dt = bar.max_stable_dt(Time::ZERO) * 0.5;
        let probes: Vec<LengthVec> = (0..21)
            .map(|i| LengthVec::from_si(DVec3::new((i as f64 + 0.5) * dx, 0.0, 0.0)))
            .collect();
        let predicted: Vec<f64> = probes
            .iter()
            .map(|p| bar.rate(*p, Time::ZERO, dt))
            .collect();
        let before: Vec<f64> = bar.cells.clone();

        bar.step(Time::ZERO, dt, &mut Exchange::new()).unwrap();

        for (i, p) in probes.iter().enumerate() {
            let observed = (bar.cells[i] - before[i]) / dt.to_si();
            let _ = p;
            if predicted[i].abs() < 1e-12 {
                assert!(
                    observed.abs() < 1e-9,
                    "cell {i}: {observed} against nothing"
                );
            } else {
                assert!(
                    (observed / predicted[i] - 1.0).abs() < 1e-12,
                    "cell {i}: predicted {} but the step did {observed}",
                    predicted[i]
                );
            }
        }
        // And the hot cell really was cooling while its neighbours warmed, so the test is
        // not passing on a bar where nothing happened.
        assert!(
            predicted[10] < -1.0,
            "the peak should be cooling: {}",
            predicted[10]
        );
        assert!(
            predicted[9] > 1.0,
            "and its neighbour warming: {}",
            predicted[9]
        );
    }

    /// A substance with no diffusivity has no conduction to report, rather than an
    /// infinity or a panic.
    #[test]
    fn a_field_with_no_diffusivity_reports_no_rate() {
        let bar = Bar1D::new(
            "bar",
            Substance::bulk("mystery", Density::from_si(1000.0)),
            5,
            Length::mm(1.0),
            Area::from_si(1e-4),
            Temperature::celsius(20.0),
        );
        assert_eq!(bar.rate(LengthVec::ZERO, Time::ZERO, Time::s(1.0)), 0.0);
    }

    /// The domain plugs into the kernel's scheduler and its books balance: heat taken
    /// from the bus is stored plus lost, to within the audit's tolerance, over a run
    /// long enough for both paths to matter.
    #[test]
    fn the_domain_balances_its_books_under_the_scheduler() {
        struct Heater {
            watts: f64,
            paid: f64,
        }
        impl Domain for Heater {
            fn name(&self) -> &str {
                "heater"
            }
            fn kind(&self) -> Kind {
                Kind::QuasiStatic
            }
            fn step(&mut self, _t: Time, dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
                let joules = self.watts * dt.to_si();
                bus.publish(HEAT, joules);
                self.paid += joules;
                Ok(())
            }
            fn ledger(&self) -> Ledger {
                Ledger::new().with(quantity::ENERGY, -self.paid)
            }
            fn checkpoint(&mut self) {}
            fn restore(&mut self) {}
            fn supports_restore(&self) -> bool {
                true
            }
        }

        let mut sim = Simulation::new(Schedule::Multirate)
            .with(Heater {
                watts: 0.01,
                paid: 0.0,
            })
            .with(lens(20.0));

        for _ in 0..40 {
            sim.advance(Time::s(5.0)).expect("the books must balance");
        }
        // 40 windows of 5 s is 200 s, and the lens has warmed measurably.
        assert!((sim.time().to_si() - 200.0).abs() < 1e-9);
        // The audit already proved conservation; this is what it looks like.
        let total = sim.ledger().get(quantity::ENERGY).unwrap();
        assert!(total.abs() < 1e-9, "residual {total}");
    }

    /// A domain whose substance has no thermal data fails by name rather than
    /// silently doing nothing.
    #[test]
    fn a_substance_without_heat_capacity_is_refused() {
        let mut body = LumpedMass::new(
            "mystery",
            Substance::bulk("mystery", Density::g_per_cm3(3.0)),
            lens_volume(),
            Length::mm(5.0),
            Temperature::celsius(20.0),
            Environment::still_air(Temperature::celsius(20.0), lens_area()),
        );
        let mut bus = Exchange::new();
        let err = body.step(Time::ZERO, Time::s(1.0), &mut bus).unwrap_err();
        assert_eq!(err.site, "mystery");
        assert!(err.quantity.contains("heat capacity"), "{err}");
    }
}
