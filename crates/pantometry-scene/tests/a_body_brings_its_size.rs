//! **A body's radius reaches the panel, and the picture's box goes round the body.**
//!
//! The box went round the bodies' centres with a tenth of the set's width to spare, so a ball
//! larger than that tenth was cut off by the edge of its own picture.

use std::collections::BTreeMap;

use pantometry_core::{
    Bodies, Domain, Exchange, Kind, Ledger, Reading, Schedule, Simulation, Violation,
};
use pantometry_scene::{capture, settle_framing, PanelData, Placement};
use pantometry_units::{Length, LengthVec, Time};

/// Bodies a metre apart along x, moving up at a metre a second, each with the radius it is given.
struct Set {
    radii: Vec<Option<f64>>,
    t: f64,
}

impl Domain for Set {
    fn name(&self) -> &str {
        "set"
    }
    fn kind(&self) -> Kind {
        Kind::Evolving
    }
    fn max_stable_dt(&self, _now: Time) -> Time {
        Time::from_si(f64::INFINITY)
    }
    fn step(&mut self, _t: Time, dt: Time, _bus: &mut Exchange) -> Result<(), Violation> {
        self.t += dt.to_si();
        Ok(())
    }
    fn ledger(&self) -> Ledger {
        Ledger::new()
    }
    fn as_bodies(&self) -> Option<&dyn Bodies> {
        Some(self)
    }
    fn readings(&self) -> Vec<Reading> {
        Vec::new()
    }
}

impl Bodies for Set {
    fn count(&self) -> usize {
        self.radii.len()
    }
    fn position(&self, i: usize) -> LengthVec {
        LengthVec::m(i as f64, 0.0, self.t)
    }
    fn value(&self, i: usize) -> f64 {
        i as f64
    }
    fn value_unit(&self) -> &'static str {
        "1"
    }
    fn radius(&self, i: usize) -> Option<Length> {
        self.radii[i].map(Length::m)
    }
}

/// The radii and the box of a set after each of two steps of a second.
fn drawn(radii: &[Option<f64>]) -> Vec<(Vec<f64>, [f64; 6])> {
    let mut sim = Simulation::new(Schedule::Staggered).with(Set {
        radii: radii.to_vec(),
        t: 0.0,
    });
    let placed = BTreeMap::from([("set".to_string(), Placement::default())]);
    let mut frames = Vec::new();
    for _ in 0..2 {
        sim.advance(Time::s(1.0)).expect("it claims nothing");
        frames.push(capture(&sim, &placed));
    }
    settle_framing(&mut frames);
    frames
        .iter()
        .map(|f| match &f.panels[0].data {
            PanelData::Points { radii, bounds, .. } => (radii.clone(), *bounds),
            _ => panic!("bodies are points"),
        })
        .collect()
}

#[test]
fn a_ball_is_inside_its_own_picture() {
    // One of them is wider than the whole set of centres.
    let sizes = [3.0, 0.25];
    let frames = drawn(&sizes.map(Some));
    for (k, (radii, bounds)) in frames.iter().enumerate() {
        assert_eq!(radii, &sizes);
        for (i, r) in sizes.iter().enumerate() {
            let at = [i as f64, 0.0, 1.0 + k as f64];
            for a in 0..3 {
                assert!(
                    bounds[a] <= at[a] - r && at[a] + r <= bounds[a + 3],
                    "ball {i} at frame {k} crosses axis {a} of {bounds:?}"
                );
            }
        }
    }
    assert_eq!(frames[0].1, frames[1].1, "one box for the run");
}

#[test]
fn bodies_without_a_size_are_framed_as_they_were() {
    let frames = drawn(&[None, None]);
    // Centres a metre apart, and a tenth of that to spare. `settle_framing` keeps the origin in.
    let (radii, bounds) = &frames[0];
    assert!(radii.is_empty());
    assert_eq!(bounds[0], -0.1);
    assert_eq!(bounds[3], 1.1);
}

#[test]
#[should_panic(expected = "1 of the 2 bodies in `set` have a radius")]
fn half_a_list_of_radii_is_refused() {
    drawn(&[None, Some(1.0)]);
}

#[test]
#[should_panic(expected = "body 1 in `set` has a radius of NaN m")]
fn a_radius_that_is_not_a_length_is_refused() {
    drawn(&[Some(1.0), Some(f64::NAN)]);
}

#[test]
#[should_panic(expected = "body 1 in `set` has a radius of 0 m")]
fn a_ball_of_no_size_is_refused() {
    drawn(&[Some(1.0), Some(0.0)]);
}
