//! The claim a lumped coupling could not make: heat arrives *where* the light did.
//!
//! `multiphysics.rs` proved energy crosses between two domains that do not know about each
//! other. It could not prove anything about *place*, because the bus carried one number per
//! channel per step — so "a 1 mm beam on a 20 mm mirror" and "1 W spread over the whole
//! mirror" were the same message, and the second one is wrong in the way that matters. A
//! coating fails at its hot spot, not at its average.
//!
//! With `Flux` and `Interface` the message has a place in it, and this file is what that
//! buys:
//!
//! - The **mean** temperature is still exactly the lumped answer, `Q/C`. The spatial model
//!   contains the lumped one; it does not replace it.
//! - The **peak** is several times that mean, and a designer sizing a coating from `Q/C`
//!   would have under-predicted the thing that breaks.
//! - The answer does not depend on the grid, which is the property that makes a spatial
//!   coupling a model rather than an artefact of its mesh.
//! - The settled shape matches a solution computed by quadrature from the steady-state
//!   energy balance, which never went through the coupling at all.
//! - And the coupling *interval* does not move a constant beam's answer. It did, by 12% at a
//!   10 ms window, and no conservation check could see it: the window delivered exactly the
//!   right joules, all of them on the bar's first substep.
//!
//! # One expectation this file had to correct
//!
//! An insulated bar under a continuous beam does not flatten out. It settles into a fixed
//! shape and then rides upward on a mean that climbs forever — so the hot spot is permanent,
//! and the lumped model's error in kelvin never shrinks. What shrinks is the *fraction*,
//! because the mean grows without bound. The intuition that says "given long enough it
//! evens out" is about a bar heated *once*, and it does not survive leaving the source on.

use pantometry::prelude::*;
use pantometry_optics::spectrum::Spectrum as Spec;

/// The absorbed power of a beam, published with the profile it landed with.
///
/// Everything except the last line is what `AbsorbingSurface` in `multiphysics.rs` already
/// did: a real spectral absorptance integrated against a real lamp, giving watts. The
/// difference is that those watts are handed over as a distribution over the boundary the
/// consumer owns, so the consumer does not have to guess.
struct ProfiledBeam {
    lamp: SpectralPower,
    absorptance: Spectrum,
    /// The consumer's discretisation, taken as given. This domain publishes onto the grid
    /// the boundary has rather than onto one of its own, which is why nothing interpolates.
    boundary: Interface,
    /// `w`, the 1/e² irradiance radius.
    waist: Length,
    /// How long the illuminated boundary is, so a waist can be compared to it.
    span: Length,
    /// Each face's share of the beam integrated across the face, where `None` samples the beam
    /// at each face's centre by [`Flux::profiled`]. See [`integrated_shares`].
    shares: Option<Vec<f64>>,
    paid_out: f64,
}

impl ProfiledBeam {
    fn new(
        lamp: SpectralPower,
        optics: &SurfaceOptics,
        boundary: &Interface,
        waist: Length,
        span: Length,
    ) -> ProfiledBeam {
        let absorptance = Spec::curve(
            (0..=60)
                .map(|i| {
                    let nm = 400.0 + i as f64 * 5.0;
                    (nm, optics.absorptance(Length::nm(nm)))
                })
                .collect(),
        );
        ProfiledBeam {
            lamp,
            absorptance,
            boundary: boundary.clone(),
            waist,
            span,
            shares: None,
            paid_out: 0.0,
        }
    }

    /// The same beam, landing on each face as its integral across the face.
    fn integrated(mut self) -> ProfiledBeam {
        self.shares = Some(integrated_shares(
            &self.boundary,
            self.span.to_si(),
            self.waist.to_si(),
        ));
        self
    }

    fn absorbed_power(&self) -> Power {
        self.lamp.absorbed_by(&self.absorptance)
    }
}

impl Domain for ProfiledBeam {
    fn name(&self) -> &str {
        "beam"
    }

    fn kind(&self) -> Kind {
        Kind::QuasiStatic
    }

    fn step(&mut self, _t: Time, dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
        let joules = self.absorbed_power().to_si() * dt.to_si();
        // A centred Gaussian, written as the physics writes it: `exp(-2r²/w²)` in the
        // boundary's own coordinate. The kernel normalises it to `joules` exactly.
        let (span, waist) = (self.span.to_si(), self.waist.to_si());
        let flux = match &self.shares {
            Some(shares) => Flux::from_faces(shares.iter().map(|s| joules * s).collect()),
            None => Flux::profiled(joules, &self.boundary, |u| {
                (-2.0 * ((u - 0.5) * span / waist).powi(2)).exp()
            }),
        };
        bus.publish_on(&self.boundary, HEAT, &flux)?;
        self.paid_out += joules;
        Ok(())
    }

    fn ledger(&self) -> Ledger {
        Ledger::new().with(quantity::ENERGY, -self.paid_out)
    }

    fn checkpoint(&mut self) {}
    fn restore(&mut self) {}
    fn supports_restore(&self) -> bool {
        true
    }
}

/// 20 mm of aluminium, side-on to the beam.
const SPAN: f64 = 20e-3;
/// A square 10 mm bar, so a cell's cross-section is 1 cm².
const CROSS_SECTION: f64 = 1e-4;

fn bar(cells: usize) -> Bar1D {
    let dx = Length::from_si(SPAN / cells as f64);
    Bar1D::new(
        "bar",
        Substance::aluminium_6061(),
        cells,
        dx,
        Area::from_si(CROSS_SECTION),
        Temperature::celsius(20.0),
    )
    // The illuminated side of one cell: 10 mm across by `dx` along.
    .exposing("bar face", Area::from_si(10e-3 * dx.to_si()))
}

/// A 100 W green laser on a mirror that absorbs about a percent of it.
fn beam_for(boundary: &Interface, waist_mm: f64) -> ProfiledBeam {
    let laser = SpectralPower::new(
        Spec::gaussian(Length::nm(532.0), Length::nm(1.0), 1.0),
        Power::w(100.0),
        (Length::nm(400.0), Length::nm(700.0)),
    );
    let mirror = SurfaceOptics::mirror(0.99);
    ProfiledBeam::new(
        laser,
        &mirror,
        boundary,
        Length::mm(waist_mm),
        Length::from_si(SPAN),
    )
}

/// What each face of an evenly cut `boundary` takes of a centred beam of waist `waist`: the
/// Gaussian `exp(−2r²/w²)` integrated across the face, over its integral across the boundary.
///
/// **Why this exists beside [`Flux::profiled`].** The kernel gives each face the beam's value at the
/// face's centre, and says so: its shape is midpoint-accurate. Under a 1 mm beam on 81 faces of
/// 20 mm that gives the middle face **1.02%** more than its integral, `dx²/6w²` to leading order,
/// and the reference solution below is of the beam and not of its samples. So a test that holds
/// the bar to that reference with a sampled beam measures two errors, the grid's and the
/// sampling's, and this file credited both to the grid; see
/// `the_grid_and_the_sampling_each_converge_at_second_order`.
///
/// Across `[a, b]` the integral is proportional to `erf(y) − erf(x)`, `x = √2(a − ½)L/w`, and taken
/// as `erfc(x) − erfc(y)` on a face wholly out on the right, its mirror on the left, where `erf` is
/// near ±1 and the difference of two would round away a face's share.
fn integrated_shares(boundary: &Interface, span: f64, waist: f64) -> Vec<f64> {
    use pantometry::forcefield::ewald::{erf, erfc};
    let n = boundary.faces();
    let first = boundary.area_of(0).to_si();
    assert!(
        (0..n).all(|f| boundary.area_of(f).to_si() == first),
        "integrated_shares cuts the boundary evenly, and this one is not"
    );
    let k = std::f64::consts::SQRT_2 * span / waist;
    let edge = |e: usize| k * (e as f64 / n as f64 - 0.5);
    let mass: Vec<f64> = (0..n)
        .map(|f| {
            let (x, y) = (edge(f), edge(f + 1));
            if x >= 0.5 {
                erfc(x) - erfc(y)
            } else if y <= -0.5 {
                erfc(-y) - erfc(-x)
            } else {
                erf(y) - erf(x)
            }
        })
        .collect();
    let total: f64 = mass.iter().sum();
    mass.into_iter().map(|m| m / total).collect()
}

/// Total heat capacity of the bar, which is the denominator of the lumped answer and does
/// not depend on how many cells it was cut into.
fn bar_capacity() -> f64 {
    let al = Substance::aluminium_6061();
    let volume = Volume::from_si(CROSS_SECTION * SPAN);
    al.heat_capacity(volume).unwrap().to_si()
}

/// **The test this whole layer exists for.** A 1 mm beam on a 20 mm bar: the mean rise is
/// exactly the lumped answer, and the peak is many times it.
#[test]
fn a_focused_beam_leaves_a_hot_spot_a_lumped_model_cannot_see() {
    let cells = 81;
    let plate = bar(cells);
    let boundary = plate.boundary().unwrap().clone();
    let beam = beam_for(&boundary, 1.0);

    let absorbed = beam.absorbed_power();
    assert!(
        absorbed.in_mw() > 500.0 && absorbed.in_mw() < 1500.0,
        "a 1% mirror under 100 W absorbs about a watt, got {} mW",
        absorbed.in_mw()
    );

    let mut sim = Simulation::new(Schedule::Multirate).with(beam).with(plate);

    // 50 ms. Long enough for the deposited heat to start spreading — aluminium's diffusion
    // length √(αt) is 1.9 mm here, twice the waist — and short enough that it has not
    // reached the ends of a 20 mm bar. Which is the regime a real mirror lives in under a
    // real beam, and the regime a lumped model has nothing to say about.
    for _ in 0..50 {
        sim.advance(Time::ms(1.0))
            .expect("energy must be conserved");
    }

    // The audit inside `advance` already proved conservation face by face. State it.
    let residual = sim.ledger().get(quantity::ENERGY).unwrap();
    assert!(residual.abs() < 1e-9, "energy residual {residual}");
    assert!(sim.bus().unclaimed().next().is_none());

    let plate: &Bar1D = sim.domain_as("bar").unwrap();
    let deposited = absorbed.to_si() * 0.050;
    assert!(
        (plate.absorbed_energy().to_si() / deposited - 1.0).abs() < 1e-12,
        "{} J arrived of {deposited} J",
        plate.absorbed_energy().to_si()
    );

    // The closed form, and it is exact: insulated ends, so the mean rise is Q/C whatever
    // the heat did on the way. This is the lumped model's entire answer.
    let lumped_rise = deposited / bar_capacity();
    let mean_rise = plate.mean_temperature().in_celsius() - 20.0;
    assert!(
        (mean_rise / lumped_rise - 1.0).abs() < 1e-9,
        "the mean must be the lumped answer exactly: {mean_rise} against {lumped_rise}"
    );

    // And the part the lumped model has no access to. The peak is in the middle, where the
    // beam was, and it is several times the mean.
    let middle = cells / 2;
    let peak_rise = plate.temperature_at(middle).in_celsius() - 20.0;
    let hottest = (0..cells)
        .max_by(|a, b| {
            plate
                .temperature_at(*a)
                .to_si()
                .total_cmp(&plate.temperature_at(*b).to_si())
        })
        .unwrap();
    assert_eq!(hottest, middle, "the hot spot is where the beam is");
    assert!(
        peak_rise / mean_rise > 3.0,
        "a 1 mm beam on a 20 mm bar must concentrate: peak {peak_rise} K against mean {mean_rise} K"
    );

    // The ends are barely touched — a lumped model would have warmed them by the full mean.
    let end_rise = plate.temperature_at(0).in_celsius() - 20.0;
    assert!(
        end_rise < mean_rise * 0.2,
        "the far end should still be cold: {end_rise} K against a mean of {mean_rise} K"
    );

    // Symmetric about the beam, since the illumination and the conduction both are.
    for offset in 1..middle {
        let left = plate.temperature_at(middle - offset).in_celsius() - 20.0;
        let right = plate.temperature_at(middle + offset).in_celsius() - 20.0;
        assert!(
            (left - right).abs() < 1e-9 * peak_rise.max(1e-30),
            "asymmetric at offset {offset}: {left} against {right}"
        );
    }
}

/// **The property that makes it a model and not a mesh artefact.** Two bars cut into
/// different numbers of cells, under the same physical beam, reach the same peak.
///
/// This is the check the spatial coupling has to pass before any of its numbers mean
/// anything, and it is only possible because the publisher takes the consumer's
/// discretisation as given rather than imposing one.
#[test]
fn the_answer_does_not_depend_on_the_grid() {
    let run = |cells: usize| -> (f64, f64) {
        let plate = bar(cells);
        let boundary = plate.boundary().unwrap().clone();
        let mut sim = Simulation::new(Schedule::Multirate)
            .with(beam_for(&boundary, 2.0))
            .with(plate);
        for _ in 0..50 {
            sim.advance(Time::ms(1.0))
                .expect("energy must be conserved");
        }
        let plate: &Bar1D = sim.domain_as("bar").unwrap();
        (
            plate.temperature_at(cells / 2).in_celsius() - 20.0,
            plate.mean_temperature().in_celsius() - 20.0,
        )
    };

    // 41, 81 and 161 cells: a 4× range in grid spacing and a 16× range in stable step.
    let (coarse_peak, coarse_mean) = run(41);
    let (medium_peak, medium_mean) = run(81);
    let (fine_peak, fine_mean) = run(161);

    // The mean is exact on every grid, because it is Q/C and C does not care about cells.
    for (label, mean) in [("41", coarse_mean), ("81", medium_mean), ("161", fine_mean)] {
        assert!(
            (mean / coarse_mean - 1.0).abs() < 1e-9,
            "{label} cells gave a different mean: {mean} against {coarse_mean}"
        );
    }

    // The peak converges. It is a sampled value of a continuous field, so it is not
    // identical across grids, and refining must reduce the disagreement. It does, but most of
    // what this measures is not the grid: the windows are 1 ms, which these bars take in 1, 3
    // and 9 substeps with the window's flux whole in the first, so each grid reads a coupling
    // error of its own as well. Over 41, 81, 161 and 321 cells the change from each grid to the
    // next shrinks by 3.4 and then 2.9, and 41 cells read 1.9% over 161; at windows of 0.02 ms,
    // which every one of them takes in one step, it shrinks by 3.96 both times — second order,
    // the grid alone — and 41 cells read 0.51% over. This said a coarse cell reads low and that
    // doubling the grid halves the gap, the first-order convergence a midpoint-sampled profile
    // has. That was the window, with the bar conducting its heat in the step that brought it:
    // in that order the change shrank by 2.2 and then 2.0, from below.
    let coarse_gap = (coarse_peak / fine_peak - 1.0).abs();
    let medium_gap = (medium_peak / fine_peak - 1.0).abs();
    assert!(
        coarse_gap < 0.10,
        "41 cells should already be within 10%: {coarse_gap}"
    );
    assert!(
        medium_gap < coarse_gap * 0.75,
        "refining must converge: {coarse_gap} at 41 cells, {medium_gap} at 81"
    );
}

/// The quasi-steady temperature profile an insulated bar reaches under continuous heating,
/// solved by quadrature rather than by marching — the independent answer this file's
/// simulations are checked against.
///
/// # Where it comes from
///
/// Once the transient has died, every part of the bar rises at the same rate `ṫ = Q̇/C`,
/// because the ends are insulated and there is nowhere else for the heat to go. Balance the
/// energy of the segment from 0 to `x`: the source deposits `S(x)`, conduction carries
/// `−kA·T'(x)` out through `x`, and what is left raises `ρc_pAx` of material at `ṫ`. So
///
/// ```text
/// T'(x) = (ṫ/α) · [x − L·F(x)],     F(x) = S(x)/Q̇
/// ```
///
/// with `F` the fraction of the source falling left of `x`. Integrating once gives the
/// shape and integrating again gives its mean, both by trapezoid here.
///
/// For a point source at the centre this has the closed form `peak − mean = ṫL²/12α`, which
/// is asserted below as the limit of this quadrature — so the quadrature is itself checked
/// against an exact result before anything else is checked against it.
///
/// Note what makes this independent rather than circular: it solves the *steady* problem as
/// an integral where the simulation marches the *transient* problem as a difference
/// equation. Neither shares a discretisation or a line of code with the other.
fn quasi_steady_peak_above_mean(
    rise_rate: f64,
    alpha: f64,
    length: f64,
    profile: impl Fn(f64) -> f64,
) -> f64 {
    // Odd, so one sample sits exactly at the centre where the peak is.
    const N: usize = 40_001;
    let h = 1.0 / (N - 1) as f64;

    let source: Vec<f64> = (0..N).map(|i| profile(i as f64 * h)).collect();
    let mut fraction = vec![0.0; N];
    for i in 1..N {
        fraction[i] = fraction[i - 1] + 0.5 * (source[i - 1] + source[i]) * h;
    }
    let total = fraction[N - 1];

    // In u = x/L the slope is (ṫL²/α)·[u − F(u)].
    let k = rise_rate * length * length / alpha;
    let slope: Vec<f64> = (0..N)
        .map(|i| k * (i as f64 * h - fraction[i] / total))
        .collect();
    let mut shape = vec![0.0; N];
    for i in 1..N {
        shape[i] = shape[i - 1] + 0.5 * (slope[i - 1] + slope[i]) * h;
    }

    let peak = shape[(N - 1) / 2];
    let mean = h * (shape.iter().sum::<f64>() - 0.5 * (shape[0] + shape[N - 1]));
    peak - mean
}

/// The quadrature above, against the one case with an exact answer: a point source at the
/// centre gives `peak − mean = ṫL²/12α`.
///
/// First, because everything else in this file leans on it.
#[test]
fn the_reference_solution_reproduces_its_own_closed_form() {
    let (rate, alpha, length) = (0.2, 6.9e-5, 20e-3);
    let exact = rate * length * length / (12.0 * alpha);

    // How far a beam of a given width falls short of the point-source peak.
    let deficit = |width: f64| {
        let value = quasi_steady_peak_above_mean(rate, alpha, length, |u| {
            (-2.0 * ((u - 0.5) / width).powi(2)).exp()
        });
        1.0 - value / exact
    };

    // A beam a thousandth of the bar wide is nearly a point source, but not quite: rounding
    // off the kink in the parabola over a width `w` costs an amount linear in `w`, and here
    // that is a quarter of a percent.
    let narrow = deficit(1e-3);
    assert!(
        narrow > 0.0 && narrow < 4e-3,
        "a near-point source should be a fraction of a percent short, got {narrow}"
    );

    // Asserting the *scaling* rather than picking a tolerance, which is what makes this a
    // check on the quadrature instead of a check on my patience. Doubling the beam doubles
    // the shortfall; ten times the beam is ten times the shortfall.
    assert!(
        (deficit(2e-3) / narrow - 2.0).abs() < 0.05,
        "the shortfall must be linear in the width: {} against {narrow}",
        deficit(2e-3)
    );
    assert!(
        (deficit(1e-2) / narrow - 10.0).abs() < 0.5,
        "and still linear a decade out: {} against {narrow}",
        deficit(1e-2)
    );

    // Monotonic all the way up, and a beam a *tenth* of the bar wide still peaks at three
    // quarters of the point-source value. The concentration is not fragile, which is why it
    // matters in practice rather than only in the limit.
    let mut previous = 0.0;
    for width in [0.01, 0.02, 0.05, 0.1] {
        let d = deficit(width);
        assert!(
            d > previous,
            "width {width} did not reduce the peak further"
        );
        previous = d;
    }
    assert!(previous < 0.3, "a tenth of the bar cost {previous}");
}

/// **Where the spatial coupling's numbers come from, checked against that reference.**
///
/// Under continuous heating an insulated bar does *not* flatten out. It settles into a
/// quasi-steady shape — hottest under the beam, coldest at the ends — and that shape then
/// rides upward on a mean that climbs forever. So the hot spot never goes away, and the
/// lumped model stays wrong by a fixed number of kelvin for as long as the beam is on.
///
/// What does vanish is the *fractional* error, because the mean grows without bound. That is
/// the honest statement of when a lumped model is good enough, and it is a statement about
/// the ratio rather than about the difference. Getting that backwards is easy: a bar that is
/// heated *once* really does flatten, and the intuition does not survive the source being
/// left on.
#[test]
fn the_profile_settles_to_a_shape_that_matches_the_reference_solution() {
    let cells = 81;
    let waist = 1e-3;
    let plate = bar(cells);
    let boundary = plate.boundary().unwrap().clone();
    // Integrated across each face, so what is held to the reference is the bar's grid and not the
    // beam's samples as well.
    let mut sim = Simulation::new(Schedule::Multirate)
        .with(beam_for(&boundary, waist * 1e3).integrated())
        .with(plate);

    let sample = |sim: &Simulation| -> (f64, f64) {
        let plate: &Bar1D = sim.domain_as("bar").unwrap();
        let mean = plate.mean_temperature().in_celsius() - 20.0;
        (
            mean,
            plate.temperature_at(cells / 2).in_celsius() - 20.0 - mean,
        )
    };

    // A coupling window of 0.5 ms, just over the bar's own 0.44 ms step, so the bar takes each
    // in two substeps and each takes half the window's flux. The grid adds **0.13%** to the
    // excess, +0.1299%, and it is second order: 0.519%, 0.130% and 0.0327% on 41, 81 and 161
    // cells, which `the_grid_and_the_sampling_each_converge_at_second_order` holds. The bound
    // below is that 81-cell error with a sixth over it.
    //
    // This said the grid added 0.26%, measured as +0.2613%, and held it under 0.3%. Half of that
    // was the beam's: sampled at each face's centre, the middle face took 1.02% more than its
    // integral, and the reference is of the beam. Integrated, the excess is +0.1299%. The bound
    // was 0.5% while the first substep took the window's flux whole and this read 0.19% low, and
    // 2% before that, while the bar conducted its heat in the step that brought it.
    let window = Time::ms(0.5);
    // Eight seconds, against a bar diffusion time L²/α of 5.8 s. The excess was measured
    // constant to twelve figures from six seconds on, so this is well past settled.
    let steps = 16_000;
    for _ in 0..steps {
        sim.advance(window).expect("energy must be conserved");
    }
    let (first_mean, first_excess) = sample(&sim);

    let alpha = Substance::aluminium_6061().diffusivity().unwrap().to_si();
    let rate = first_mean / sim.time().to_si();
    let reference = quasi_steady_peak_above_mean(rate, alpha, SPAN, |u| {
        (-2.0 * ((u - 0.5) * SPAN / waist).powi(2)).exp()
    });
    // Signed: the grid reads high and the slug read low, so an absolute bound passed both.
    let off = first_excess / reference - 1.0;
    assert!(
        off > 0.0 && off < 0.0015,
        "the settled shape must match the reference, the grid's 0.13% above it: {first_excess} K \
         against {reference} K ({off:+.6})"
    );

    // Settled, and it stays settled: another eight seconds doubles the mean and leaves the
    // excess exactly where it was. Two claims in one — the shape is stationary, and the hot spot is
    // permanent.
    for _ in 0..steps {
        sim.advance(window).unwrap();
    }
    let (second_mean, second_excess) = sample(&sim);
    assert!(
        (second_mean / first_mean - 2.0).abs() < 1e-6,
        "the mean must keep climbing linearly: {first_mean} then {second_mean}"
    );
    assert!(
        (second_excess / first_excess - 1.0).abs() < 1e-6,
        "the shape must be stationary: {first_excess} K then {second_excess} K"
    );

    // So the lumped model's absolute error never shrinks and its fractional error halves as
    // the mean doubles. Which is the whole answer to "when can I use a lumped model": when
    // you care about the average, never when you care about the hottest point.
    let first_fraction = first_excess / first_mean;
    let second_fraction = second_excess / second_mean;
    assert!(
        (second_fraction / first_fraction - 0.5).abs() < 1e-5,
        "the fraction must halve: {first_fraction} then {second_fraction}"
    );

    let residual = sim.ledger().get(quantity::ENERGY).unwrap();
    assert!(residual.abs() < 1e-9, "energy residual {residual}");
    assert!(sim.bus().unclaimed().next().is_none());
}

/// **Two errors, each second order, which this file had counted as one.**
///
/// The settled excess of a bar under a beam sampled at each face's centre is above the reference
/// by the bar's grid and by the sampling, and this file called all of it the grid's: "+0.2613%".
/// Integrated across each face the beam leaves the grid's alone, +0.1299% on 81 cells.
///
/// The sampling first, against its closed form. A face of width `h` under `exp(−2x²/w²)` at the
/// beam's centre averages `1 − h²/6w² + h⁴/90w⁴ − …` of its centre value, so the centre face of a
/// sampled beam takes `1 + h²/6w² + h⁴/360w⁴` of its integrated share, to a term in `(h/w)⁶` of
/// about 2e-7 here; the two normalisations differ by far less, since a Gaussian's sum over a grid
/// is its integral to within `exp(−π²w²/2h²)`. On 81 faces under 1 mm that is **1.0171%**.
///
/// Then the two settled errors, on 41, 81 and 161 cells with the windows the test above uses: the
/// integrated beam's excess over the reference, which is the grid's, and the sampled beam's excess
/// over the integrated one, which is the sampling's. Each falls by four as the cells double, the
/// order of a second-order difference and of a midpoint rule, measured 3.998 and 3.97 for the grid
/// and 4.13 and 4.00 for the sampling; held to an order between 1.9 and 2.1, which a first-order
/// error, at 1, is nowhere near.
#[test]
fn the_grid_and_the_sampling_each_converge_at_second_order() {
    let waist = 1e-3;
    let plate = bar(81);
    let boundary = plate.boundary().unwrap().clone();
    let sampled = Flux::profiled(1.0, &boundary, |u| {
        (-2.0 * ((u - 0.5) * SPAN / waist).powi(2)).exp()
    });
    let integrated = integrated_shares(&boundary, SPAN, waist);
    let ratio = sampled.at(40) / integrated[40];
    let s = (SPAN / 81.0 / waist) * (SPAN / 81.0 / waist);
    let closed = 1.0 + s / 6.0 + s * s / 360.0;
    println!("  centre face: sampled over integrated {ratio:.9}, closed form {closed:.9}");
    assert!(
        (ratio - closed).abs() < 1e-6,
        "the centre face takes 1 + h²/6w² + h⁴/360w⁴ of its share sampled, {closed}, not {ratio}"
    );

    let alpha = Substance::aluminium_6061().diffusivity().unwrap().to_si();
    let settled = |cells: usize, integrate: bool| -> (f64, f64) {
        let plate = bar(cells);
        let boundary = plate.boundary().unwrap().clone();
        let beam = beam_for(&boundary, waist * 1e3);
        let beam = if integrate { beam.integrated() } else { beam };
        let mut sim = Simulation::new(Schedule::Multirate).with(beam).with(plate);
        for _ in 0..16_000 {
            sim.advance(Time::ms(0.5))
                .expect("energy must be conserved");
        }
        let plate: &Bar1D = sim.domain_as("bar").unwrap();
        let mean = plate.mean_temperature().in_celsius() - 20.0;
        let excess = plate.temperature_at(cells / 2).in_celsius() - 20.0 - mean;
        (mean / sim.time().to_si(), excess)
    };
    let mut grid = Vec::new();
    let mut sampling = Vec::new();
    for cells in [41, 81, 161] {
        let (rate, whole) = settled(cells, true);
        let (_, centred) = settled(cells, false);
        let reference = quasi_steady_peak_above_mean(rate, alpha, SPAN, |u| {
            (-2.0 * ((u - 0.5) * SPAN / waist).powi(2)).exp()
        });
        let (g, m) = (whole / reference - 1.0, centred / whole - 1.0);
        println!("  {cells:>3} cells: grid {g:+.6e}, sampling {m:+.6e}");
        grid.push(g);
        sampling.push(m);
    }
    for (what, errors) in [("grid", &grid), ("sampling", &sampling)] {
        for pair in errors.windows(2) {
            let order = (pair[0] / pair[1]).log2();
            assert!(
                pair[1] > 0.0 && (1.9..=2.1).contains(&order),
                "the {what}'s error is second order: {:?} gives {order}",
                errors
            );
        }
    }
}

/// **How often the domains talk does not move a constant beam's answer, and it did by 12%.**
///
/// The bar's own stability limit is 0.44 ms on this grid, so a 10 ms coupling window is
/// twenty-three substeps. The bar took the whole window's heat on the first of them, by
/// `take_on`, and conducted for twenty-two with nothing arriving; the energy was exactly right —
/// the audit said so — and the peak read 12% low. This test said that was the coupling
/// interval's own error and held it there, between 8% and 16%, and asked only that it shrink
/// as the window did. It was the bar's: a lumped channel had been shared over the substeps by
/// `take_share` since the 26% that `Schedule::Multirate` records, and the faces had not.
///
/// Shared, a beam of constant power arrives the same on every substep, and the window has no
/// error left to make: 10, 1, 0.4 and 0.2 ms settle to the same excess, 0.2613% above the
/// reference, which is the grid's 0.13% and the centre-sampled beam's 0.13%, each measured alone
/// in `the_grid_and_the_sampling_each_converge_at_second_order`. A beam whose power
/// changed within a window would still be read once a window, so the interval is still a
/// choice; for a constant one it is not.
///
/// Worth a test of its own because what it caught is invisible to every check a conservative
/// coupling normally gets. Nothing is lost, nothing is created, both domains are inside their
/// stability limits, and the answer was still wrong. The only thing that catches it is
/// comparing against a solution that never went through the coupling at all.
#[test]
fn a_constant_beam_settles_the_same_whatever_the_coupling_interval() {
    let cells = 81;
    let waist = 1e-3;
    let alpha = Substance::aluminium_6061().diffusivity().unwrap().to_si();

    // The settled mean and excess, and how many substeps the bar took the last window in.
    let settled = |window_ms: f64| -> (f64, f64, u32) {
        let plate = bar(cells);
        let boundary = plate.boundary().unwrap().clone();
        let mut sim = Simulation::new(Schedule::Multirate)
            .with(beam_for(&boundary, waist * 1e3))
            .with(plate);
        // Eight seconds in every case, so only the window differs.
        let mut substeps = 0;
        for _ in 0..(8.0 / (window_ms * 1e-3)).round() as usize {
            let report = sim
                .advance(Time::ms(window_ms))
                .expect("energy is conserved whatever the window");
            substeps = report
                .substeps
                .iter()
                .find(|(name, _)| name == "bar")
                .map_or(0, |(_, n)| *n);
        }
        let plate: &Bar1D = sim.domain_as("bar").unwrap();
        let mean = plate.mean_temperature().in_celsius() - 20.0;
        let excess = plate.temperature_at(cells / 2).in_celsius() - 20.0 - mean;
        (mean, excess, substeps)
    };

    // The finest window first: 0.2 ms, which the bar takes in one step, so nothing is shared
    // and nothing can arrive in a slug. Every other window is held to it.
    let (mean, fine, one) = settled(0.2);
    assert_eq!(one, 1, "the bar was to take a 0.2 ms window in one step");

    // Every window deposits the same total, to the last bit the audit can see — which it did
    // while the distribution was 12% wrong, so this was never going to catch it.
    let reference = quasi_steady_peak_above_mean(mean / 8.0, alpha, SPAN, |u| {
        (-2.0 * ((u - 0.5) * SPAN / waist).powi(2)).exp()
    });
    // The beam here is sampled at each face's centre, as `Flux::profiled` lands it, so it is the
    // grid's 0.13% and the sampling's 0.13% above the reference: +0.2613%.
    let off = fine / reference - 1.0;
    assert!(
        off > 0.0 && off < 0.003,
        "a 0.2 ms window should be the grid's and the sampling's 0.26% above the reference, got \
         {off:.4}"
    );

    // Twenty-three substeps a window, three, and one: the bar adds its heat after its sweep, a
    // forward step settles on its semi-discrete profile whatever the step, and each substep's
    // share is the same, so every window settles where 0.2 ms does. Measured 1.6e-10 apart at
    // most, the rounding of marches 800 to 40 000 windows long, which an ulp at 294 K over the
    // slowest mode's decay a step bounds at about 1e-9 of the excess. At 10 ms they were 12%
    // apart while the first substep took the window whole, and 7.0e-3 apart at 0.4 ms while the
    // bar conducted its heat in the step that brought it. The substep count is asked of each, so
    // a scheduler that stopped subcycling could not pass this by never sharing anything.
    for (window_ms, want) in [(10.0, 23), (1.0, 3), (0.4, 1)] {
        let (m, excess, substeps) = settled(window_ms);
        assert_eq!(
            substeps, want,
            "the bar was to take a {window_ms} ms window in {want} substeps"
        );
        assert!(
            (m / mean - 1.0).abs() < 1e-9,
            "{window_ms} ms must deposit the same total: {m} against {mean}"
        );
        assert!(
            (excess / fine - 1.0).abs() < 1e-8,
            "a {window_ms} ms window must settle where 0.2 ms does: {excess} K against {fine} K"
        );
    }
}
