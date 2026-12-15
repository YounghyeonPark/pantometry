//! **Every temperature an editor shows is in °C**, and the file it read stays in the units it says.
//!
//! A run writes a field's temperatures in kelvin and a reading's in celsius, `C`. Scene 29's editor
//! put `bracket peak 51.8655 C` in its readings and `325.02 K` in the region table beside them, and
//! the scene's own inputs are typed in `°C`. `Run::in_celsius` is the one place the two meet.
//!
//! Checked by arithmetic on numbers chosen so that each mistake gives a different one: a field
//! shifted the wrong way, a reading shifted as well as relabelled, a unit relabelled with its values
//! left alone, and a non-temperature caught by the same rule.

use viewer_core::{Panel, Run, CELSIUS};

/// One frame: a field in K with a hole, points in K, a field in Pa, readings in C and in W.
const RUN: &str = r#"{"title": "units", "frames": [{"t": 0.0, "panels": [
    {"name": "bar", "unit": "K", "kind": "field", "nx": 3, "ny": 1, "nz": 1,
     "values": [273.15, 373.15, null]},
    {"name": "beads", "unit": "K", "kind": "points", "boxed": false,
     "bounds": [0, 0, 0, 1, 1, 1], "positions": [0, 0, 0, 1, 1, 1], "values": [0.0, 300.0]},
    {"name": "plate", "unit": "Pa", "kind": "field", "nx": 2, "ny": 1, "nz": 1,
     "values": [273.15, 5.0]}
  ], "readings": [
    {"domain": "bar", "label": "peak", "value": 100.0, "unit": "C"},
    {"domain": "bar", "label": "power", "value": 3.0, "unit": "W"}
  ]}]}"#;

fn read() -> (Run, Run) {
    let raw = Run::from_json(RUN).expect("it reads");
    (raw.clone(), raw.in_celsius())
}

#[test]
fn a_field_in_kelvin_is_shown_less_273_15_and_a_hole_stays_one() {
    let (raw, shown) = read();
    let bar = &shown.frames[0].panels[0];
    assert_eq!(bar.unit(), CELSIUS);
    assert_eq!(bar.values()[0], 0.0, "273.15 K is 0 °C exactly");
    // 373.15 - 273.15 in binary: within one rounding of 100, not equal to it.
    assert!(
        (bar.values()[1] - 100.0).abs() < 1e-12,
        "{}",
        bar.values()[1]
    );
    assert!(bar.values()[2].is_nan(), "a hole is not a temperature");

    // The file as read is untouched: the conversion is a step after reading, never inside it.
    assert_eq!(raw.frames[0].panels[0].unit(), "K");
    assert_eq!(raw.frames[0].panels[0].values()[1], 373.15);
}

#[test]
fn every_shape_in_kelvin_is_converted_and_nothing_else_is() {
    let (_, shown) = read();
    let beads = &shown.frames[0].panels[1];
    assert!(matches!(beads, Panel::Points { .. }));
    assert_eq!(beads.unit(), CELSIUS);
    assert_eq!(beads.values(), [-273.15, 300.0 - 273.15]);

    let plate = &shown.frames[0].panels[2];
    assert_eq!(plate.unit(), "Pa");
    assert_eq!(plate.values(), [273.15, 5.0], "a pressure is not shifted");
}

#[test]
fn a_reading_in_celsius_is_relabelled_and_not_shifted() {
    let (_, shown) = read();
    let r = &shown.frames[0].readings;
    assert_eq!((r[0].unit.as_str(), r[0].value), (CELSIUS, 100.0));
    assert_eq!((r[1].unit.as_str(), r[1].value), ("W", 3.0));
}

#[test]
fn reading_it_twice_is_reading_it_once() {
    // A shell that converts a run it already converted -- a streamed frame appended to a run on
    // screen -- must not shift it again: `°C` is not `K`, so the second pass finds nothing.
    let (_, once) = read();
    let twice = once.clone().in_celsius();
    assert_eq!(
        twice.frames[0].panels[0].values()[1],
        once.frames[0].panels[0].values()[1]
    );
}
