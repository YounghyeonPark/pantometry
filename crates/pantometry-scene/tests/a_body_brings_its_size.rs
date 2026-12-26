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
    /// Where the first of them starts.
    from: [f64; 3],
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
        let [x, y, z] = self.from;
        LengthVec::m(x + i as f64, y, z + self.t)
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
    drawn_from([0.0; 3], radii)
}

/// The same, of a set that starts somewhere else.
fn drawn_from(from: [f64; 3], radii: &[Option<f64>]) -> Vec<(Vec<f64>, [f64; 6])> {
    let mut sim = Simulation::new(Schedule::Staggered).with(Set {
        radii: radii.to_vec(),
        t: 0.0,
        from,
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
    // Centres a metre apart, and a tenth of that to spare.
    let (radii, bounds) = &frames[0];
    assert!(radii.is_empty());
    assert_eq!(bounds[0], -0.1);
    assert_eq!(bounds[3], 1.1);
}

/// **The box is where the bodies went and does not reach to the origin.** It started from a box of no
/// size at the origin and grew, so anything that never went there was drawn small and off to one side.
#[test]
fn a_set_far_from_the_origin_is_framed_where_it_is() {
    // Either side of the origin on different axes, so a box that keeps it in is wrong at both ends.
    let far = drawn_from([1024.0, -2048.0, 4096.0], &[Some(0.25), Some(0.25)]);
    let bounds = far[0].1;
    // Two seconds of a metre a second up, and centres a metre apart: 1.5 by 0.5 by 0.5 in each
    // frame with a tenth of the longest to spare, and the frames a metre apart in height. Every
    // coordinate is within a few ulp of 4096, which is 1e-12.
    let want = [
        1024.0 - 0.25 - 0.15,
        -2048.0 - 0.25 - 0.15,
        4097.0 - 0.25 - 0.15,
        1025.0 + 0.25 + 0.15,
        -2048.0 + 0.25 + 0.15,
        4098.0 + 0.25 + 0.15,
    ];
    for (k, (got, want)) in bounds.iter().zip(want).enumerate() {
        assert!(
            (got - want).abs() < 1e-11,
            "side {k} is at {got}, not {want}"
        );
    }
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
