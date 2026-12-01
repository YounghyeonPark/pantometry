//! A source that heats *where it lands*, over a shared boundary.
//!
//! The spatial counterpart of [`Heater`](crate::heater::Heater), and the reason this file
//! exists separately: a plain channel carries an amount, and an [`Interface`] carries an
//! amount **and a place**. That distinction is the newest part of the kernel and had no
//! consumer outside the workspace until this crate grew one.
//!
//! # What a consumer has to get right, and what the kernel will not let it get wrong
//!
//! Both sides of a spatial coupling must agree on the boundary's *discretisation* — the same
//! name and the same number of faces. Nothing derives one from the other: the bar builds its
//! interface from its own cell count and this builds a matching one from the scene, so the
//! agreement is stated twice and could be stated inconsistently.
//!
//! It cannot be stated inconsistently *and get away with it*. [`Exchange::publish_on`] refuses
//! a flux whose face count differs from the interface's, and says both numbers. Silently
//! padding or truncating would put energy on the wrong part of the boundary, which is worse
//! than losing it — losing it the audit would catch on its own.

use pantometry::core::Reading;
use pantometry::forcefield::ewald::{erf, erfc};
use pantometry::prelude::*;

/// A beam that pays joules onto a boundary with a Gaussian profile across it.
pub struct Beam {
    name: String,
    boundary: Interface,
    watts: f64,
    reserve: f64,
    /// What each face takes of every joule paid, which the waist and the boundary decide and
    /// nothing after them changes; `None` where the beam is spread over the boundary by area.
    shares: Option<Vec<f64>>,
    saved: Option<f64>,
}

impl Beam {
    /// A beam of `watts` with `reserve` joules to spend, landing on `boundary`.
    ///
    /// Each is clamped to zero below it, and `NaN` with it, as a heater's are; a scene refuses
    /// both before it gets here, naming the field. `waist_fraction` is the waist as a fraction of
    /// the boundary's span, so the shape is scale-free and the scene does not have to know the
    /// bar's length in two places; it is held to `1e-6` and above, `NaN` with it, so a waist no
    /// beam has runs as a beam that narrow, and a scene refuses one that is not a number above
    /// zero, too.
    ///
    /// **Each face takes the Gaussian integrated across it**, `exp(−2(u − ½)²/w²)` in the
    /// boundary's own cumulative-area coordinate, so a beam narrower than a face lands on the
    /// face its centre is on, half on each where its centre is the edge two faces share, and one
    /// as wide as a face puts erf(1/√2) of its joules on the face it is centred on. A waist of
    /// `+∞` spreads the joules over the boundary by area, as a flat beam does; a finite one,
    /// however wide, is integrated, and lands flat to the rounding of the faces' edges.
    pub fn new(
        name: impl Into<String>,
        boundary: Interface,
        watts: f64,
        reserve: f64,
        waist_fraction: f64,
    ) -> Beam {
        let shares = shares(&boundary, waist_fraction.max(1e-6));
        Beam {
            name: name.into(),
            boundary,
            watts: watts.max(0.0),
            reserve: reserve.max(0.0),
            shares,
            saved: None,
        }
    }

    /// Joules left to spend.
    pub fn reserve(&self) -> Energy {
        Energy::from_si(self.reserve)
    }

    /// The boundary this publishes onto. Both sides have to agree on its face count.
    pub fn boundary(&self) -> &Interface {
        &self.boundary
    }
}

/// What each face of `boundary` takes of a beam of waist `waist` centred on it: the Gaussian
/// integrated across the face, over its integral across the boundary.
///
/// **Integrated, not sampled at each face's centre**, which is what [`Flux::profiled`] does and
/// what this did. A centre speaks for its face only while the beam is much wider than the face:
/// measured, at a waist of 0.08 on 61 faces, the scene that ships, the middle face took 0.7% more
/// than its integral, and at 0.02, about a face wide, 11% more; and on an even count of faces a
/// waist up to about 4.3e-4 of the span left every centre more than nineteen waists out, every
/// sample underflowed, and the kernel spread the joules evenly over every face.
///
/// Across `[a, b]` the integral is proportional to `erf(y) − erf(x)`, `x = √2(a − ½)/w`, and taken
/// as `erfc(x) − erfc(y)` on a face wholly out on the right, its mirror on the left, where `erf` is
/// near ±1 and the difference of two would round away a face's whole share. `None` where no face
/// takes anything — a waist of `+∞`, at which every edge is at zero, or a boundary of no area —
/// and the beam is spread as [`Flux::spread_over`] spreads it: by area, or evenly over the faces
/// of a boundary that has none.
fn shares(boundary: &Interface, waist: f64) -> Option<Vec<f64>> {
    let n = boundary.faces();
    let areas: Vec<f64> = (0..n).map(|f| boundary.area_of(f).to_si()).collect();
    // Each edge by the area on either side of it, `u − ½ = (L − R)/2(L + R)`, each side summed
    // from its own end. Summed from one end only, the edge two equal halves share came out a
    // rounding off the middle: measured, 60 faces at a waist of 1e-4 put 0.5000000000062 on one
    // of the middle two. From both ends, the edges of a boundary that is its own mirror image
    // are each other's negation to the bit, and so are the faces' shares.
    let mut left = vec![0.0; n + 1];
    for f in 0..n {
        left[f + 1] = left[f] + areas[f];
    }
    let mut right = vec![0.0; n + 1];
    for f in (0..n).rev() {
        right[f] = right[f + 1] + areas[f];
    }
    let span = left[n];
    if !span.is_finite() || span <= 0.0 {
        return None;
    }
    let k = std::f64::consts::SQRT_2 / waist;
    let at = |e: usize| k * ((left[e] - right[e]) / (2.0 * (left[e] + right[e])));
    let mut mass = Vec::with_capacity(n);
    for face in 0..n {
        let (x, y) = (at(face), at(face + 1));
        let m = if x >= 0.5 {
            erfc(x) - erfc(y)
        } else if y <= -0.5 {
            erfc(-y) - erfc(-x)
        } else {
            erf(y) - erf(x)
        };
        // `erf` is not promised to be monotone to the last bit, and a share below zero would
        // be a face the beam cools.
        mass.push(m.max(0.0));
    }
    let total: f64 = mass.iter().sum();
    if !total.is_finite() || total <= 0.0 {
        return None;
    }
    Some(mass.into_iter().map(|m| m / total).collect())
}

impl Domain for Beam {
    fn name(&self) -> &str {
        &self.name
    }

    fn kind(&self) -> Kind {
        Kind::QuasiStatic
    }

    fn step(&mut self, _t: Time, dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
        let joules = (self.watts * dt.to_si()).min(self.reserve).max(0.0);
        // The shares sum to one, so the profile decides where and never how much, which is what
        // keeps the audit an equality.
        let flux = match &self.shares {
            Some(shares) => Flux::from_faces(shares.iter().map(|s| joules * s).collect()),
            None => Flux::spread_over(joules, &self.boundary),
        };
        bus.publish_on(&self.boundary, HEAT, &flux)?;
        self.reserve -= joules;
        Ok(())
    }

    fn ledger(&self) -> Ledger {
        Ledger::new().with(quantity::ENERGY, self.reserve)
    }

    fn checkpoint(&mut self) {
        self.saved = Some(self.reserve);
    }

    fn restore(&mut self) {
        if let Some(r) = self.saved {
            self.reserve = r;
        }
    }

    fn supports_restore(&self) -> bool {
        true
    }

    /// What is left to spend.
    fn readings(&self) -> Vec<Reading> {
        vec![Reading::new(
            &self.name,
            "reserve",
            self.reserve().to_si(),
            "J",
        )]
    }

    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }

    fn as_any_mut(&mut self) -> Option<&mut dyn std::any::Any> {
        Some(self)
    }
}
