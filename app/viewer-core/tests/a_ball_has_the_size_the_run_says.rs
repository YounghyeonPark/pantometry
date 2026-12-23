//! **A run's radii are read, refused when they cannot be sizes, and seen at the camera's scale.**

use viewer_core::{segments, Camera, Framing, Panel, Run};

/// Two balls in one frame, joined, with whatever `radii` says after them.
fn run_with(radii: &str) -> Result<Run, String> {
    Run::from_json(&format!(
        r#"{{"format": 5, "title": "two balls", "frames": [{{"t": 0, "panels": [
  {{"name": "balls", "unit": "m/s", "kind": "points", "boxed": false,
    "bounds": [-1, -1, -1, 1, 1, 1], "positions": [0, 0, 0, 0.5, 0, 0],
    "values": [1, 2], "bonds": [0, 1]{radii}}}], "readings": []}}]}}"#
    ))
}

#[test]
fn a_run_without_sizes_says_so_and_is_drawn_as_it_was() {
    let run = run_with("").expect("a run from before the key");
    let panel = &run.frames[0].panels[0];
    assert!(panel.radii().is_empty());
    let frame = Framing::of(panel.world_bounds());
    let lines = segments(panel, &Camera::default(), &frame, 1.5, (1.0, 2.0));
    assert_eq!(lines.len(), 6, "a cross each, and the join in two halves");
}

#[test]
fn a_ball_is_no_cross_and_keeps_its_join() {
    let run = run_with(r#", "radii": [0.3, 0.2]"#).expect("a size each");
    let panel = &run.frames[0].panels[0];
    assert_eq!(panel.radii(), [0.3, 0.2]);
    let frame = Framing::of(panel.world_bounds());
    let lines = segments(panel, &Camera::default(), &frame, 1.5, (1.0, 2.0));
    assert_eq!(lines.len(), 2, "only the join");
}

#[test]
fn a_list_that_is_not_a_size_each_is_refused_by_name() {
    for (radii, says) in [
        ("[0.3]", "balls has 1 radii for 2 bodies"),
        ("[0.3, 0.2, 0.1]", "balls has 3 radii for 2 bodies"),
        ("[0.3, 0]", "body 1 of balls has a radius of 0 m"),
        ("[0.3, -0.2]", "body 1 of balls has a radius of -0.2 m"),
    ] {
        let said = run_with(&format!(r#", "radii": {radii}"#)).expect_err(radii);
        assert_eq!(said, says);
    }
}

/// **A length across the view looks as big as `looks` says.**
///
/// The rows of a rotation have length one, so at the middle of the view the slopes of the
/// projection's `y` along the three axes square and add to the scale there, squared. That is read
/// off [`Camera::project`] by a central difference, whose error is of the order of the step squared.
#[test]
fn a_length_looks_as_big_as_the_projection_makes_it() {
    let frame = Framing::of([1.0, -2.0, 0.5, 4.0, 1.0, 2.5]);
    for (azimuth, elevation, distance, scale) in [
        (0.7, 0.4, 2.5, 1.0),
        (-2.0, 1.1, 4.0, 1.7),
        (0.0, 0.0, 1.5, 0.6),
    ] {
        let camera = Camera {
            azimuth,
            elevation,
            distance,
            scale,
        };
        let middle = camera.project(frame.centre, &frame, 1.6);
        let h = 1e-4;
        let sum: f64 = (0..3)
            .map(|a| {
                let y = |by: f64| {
                    let mut p = frame.centre;
                    p[a] += by;
                    camera.project(p, &frame, 1.6).y
                };
                ((y(h) - y(-h)) / (2.0 * h)).powi(2)
            })
            .sum();
        let looks = camera.looks(1.0, middle.depth, &frame);
        assert!(
            (sum.sqrt() / looks - 1.0).abs() < 1e-7,
            "{} against {looks}",
            sum.sqrt()
        );
        // Half as big at twice the depth, and twice as long is twice as big.
        assert!((camera.looks(2.0, 2.0 * middle.depth, &frame) / looks - 1.0).abs() < 1e-15);
    }
}

#[test]
fn only_bodies_have_sizes() {
    let field = Run::from_json(
        r#"{"title": "bar", "frames": [{"t": 0, "panels": [{"name": "bar", "unit": "K",
  "kind": "field", "nx": 2, "ny": 1, "nz": 1, "values": [300, 301]}], "readings": []}]}"#,
    )
    .expect("a field");
    assert!(matches!(field.frames[0].panels[0], Panel::Field { .. }));
    assert!(field.frames[0].panels[0].radii().is_empty());
}
