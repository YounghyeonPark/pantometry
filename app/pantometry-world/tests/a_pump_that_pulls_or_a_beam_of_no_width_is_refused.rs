//! A puck's pressure or a beam's waist that no element can have is refused by the scene, naming
//! the field.
//!
//! **Neither was asked anything.** Measured before this change, on scene 18's basket for 25 s: a
//! puck at `-9` bar ran its shot backward — in through the outlet at the brew temperature, out
//! through the shower screen, `delivered` at −2.05 g — until the mass audit refused it as mass
//! destroyed, 7.3% of the bed's solute gone, taken out through the screen and booked nowhere. At
//! `-0.01` bar the same, 8.2e-5 of it gone. At `NaN`, `+∞` or `−∞` the run panicked, "min > max,
//! or either was NaN". A stage turning the pump to `-9` bar at 10 s, with 4.11 g delivered, took
//! 2.05 g of it back before the audit refused the run the same way.
//!
//! A beam's `waist_fraction` of zero, below zero, `NaN` or `−∞` ran as a beam 1e-6 of the span
//! wide, which is what `Beam` holds it to: on a 20 mm bar of 61 faces all of its 0.4 J landed on
//! the middle face, and on 60 faces, where no face's centre is the beam's, the profile was nothing
//! at every centre and the kernel spread it evenly over all of them. `-0.08`, `0.08`'s Gaussian
//! with a sign on it, ran as a beam 80,000 times narrower.
//!
//! `NaN` and `±∞` cannot be written in a scene file, and are here through the scene's own types,
//! which a program building a scene can fill with anything.

use pantometry_world::{DomainSpec, Frame, PanelData, Scene, World};

fn scene(json: &str) -> Scene {
    serde_json::from_str(json).expect("the test scene parses")
}

/// Built and run to its end, or what refused it.
fn runs(s: Scene) -> Result<Vec<Frame>, String> {
    let mut world = World::build(s)?;
    world.run().map_err(|e| e.to_string())
}

fn read(frame: &Frame, domain: &str, label: &str) -> f64 {
    frame
        .readings
        .iter()
        .find(|r| r.domain == domain && r.label == label)
        .unwrap_or_else(|| panic!("no {domain}/{label}"))
        .value
}

const PUMP_WHY: &str = "below zero the shot runs backward, out through the shower screen with \
                        solute the bed books nowhere";

/// Two of scene 18's baskets, the one under test second, so a build check that read only the
/// first would pass. A stage names its basket, so for a stage the order says nothing.
fn pucks(stages: &str) -> Scene {
    scene(&format!(
        r#"{{ "title": "two shots", "schedule": "multirate", "duration_s": 4.0, "frames": 4,
  "conservation_tolerance": 1e-09,
  "domains": [
    {{ "kind": "puck", "name": "first", "cells": [19, 10, 19], "cell_mm": 2.0,
      "radius_mm": 15.0, "grind_um": 250.0, "porosity": 0.45, "bar": 9.0, "brew_c": 93.0 }},
    {{ "kind": "puck", "name": "shot", "cells": [19, 10, 19], "cell_mm": 2.0,
      "radius_mm": 15.0, "grind_um": 250.0, "porosity": 0.45, "bar": 9.0, "brew_c": 93.0 }}
  ]{stages} }}"#
    ))
}

fn bar_of(spec: &mut DomainSpec) -> &mut f64 {
    match spec {
        DomainSpec::Puck { bar, .. } => bar,
        other => panic!("{} is not a puck", other.name()),
    }
}

#[test]
fn a_puck_at_a_pressure_no_pump_holds_is_refused_naming_it() {
    // As written it runs and delivers, so a refusal below is the value's and nothing else's.
    let frames = runs(pucks("")).unwrap_or_else(|e| panic!("as written: {e}"));
    let delivered = read(frames.last().expect("frames"), "shot", "delivered");
    assert!(
        delivered > 0.0,
        "as written, the shot delivered {delivered} g"
    );

    let mut wrong = Vec::new();
    for value in [-5.0, -1e-300, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut s = pucks("");
        *bar_of(&mut s.domains[1]) = value;
        let expected = format!(
            "shot: bar is {value}, and a pump's pressure must be finite and zero or more — \
             {PUMP_WHY}"
        );
        match World::build(s) {
            Ok(_) => wrong.push(format!("bar = {value} built")),
            Err(e) if e == expected => println!("  bar = {value}: {e}"),
            Err(e) => wrong.push(format!(
                "bar = {value}: refused with {e:?}, not {expected:?}"
            )),
        }
    }

    // Zero, and minus zero, is a pump that is off: it runs, and nothing flows at any frame,
    // exactly — the field is solved at one pascal and scaled by the drive.
    for value in [0.0, -0.0] {
        let mut s = pucks("");
        *bar_of(&mut s.domains[1]) = value;
        match runs(s) {
            Err(e) => wrong.push(format!("bar = {value} was refused: {e}")),
            Ok(frames) => {
                if frames.len() != 5 {
                    wrong.push(format!("bar = {value}: {} frames, not 5", frames.len()));
                }
                for (n, f) in frames.iter().enumerate() {
                    let (flow, delivered) = (read(f, "shot", "flow"), read(f, "shot", "delivered"));
                    if flow != 0.0 || delivered != 0.0 {
                        wrong.push(format!(
                            "bar = {value}, frame {n}: {flow} g/s flowing, {delivered} g delivered"
                        ));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A stage below zero ran the shot backward until the audit refused it; one at zero turns the
/// pump off on purpose.
#[test]
fn a_stage_that_turns_a_pump_below_zero_is_refused() {
    let staged = |stages: String| pucks(&format!(r#", "stages": {{ "shot": [ {stages} ] }}"#));
    let at = |s: f64, bar: f64| format!(r#"{{ "at_s": {s}, "bar": {bar} }}"#);
    for bad in [-3.0, -1e-300] {
        let expected = format!(
            "shot: a stage sets bar to {bad}, and a pump's pressure must be zero or more — \
             {PUMP_WHY}"
        );
        // Alone, first and last: every stage lands on the run's steps of 1 s, so the one refused
        // is refused for its pressure.
        for (place, stages) in [
            ("alone", at(0.0, bad)),
            ("first", format!("{}, {}", at(0.0, bad), at(1.0, 9.0))),
            ("last", format!("{}, {}", at(0.0, 9.0), at(1.0, bad))),
        ] {
            match World::build(staged(stages)) {
                Ok(_) => panic!("a stage of {bad} bar, {place}, built"),
                Err(e) => assert_eq!(e, expected, "a stage of {bad} bar, {place}"),
            }
        }
    }

    // Turned off at 2 s, by zero and by minus zero: flowing before, and what was delivered by then
    // is what is delivered at the end, to the bit, while the first basket goes on. Minus zero is
    // written as `-0.0`, and read back to be sure the file kept its sign.
    for off in ["0.0", "-0.0"] {
        let s = staged(format!(
            r#"{}, {{ "at_s": 2.0, "bar": {off} }}"#,
            at(0.0, 9.0)
        ));
        let parsed = s.stages["shot"][1].bar.expect("the stage's bar");
        assert_eq!(
            (parsed, parsed.is_sign_negative()),
            (0.0, off.starts_with('-')),
            "a stage written {off}"
        );
        let frames = runs(s)
            .unwrap_or_else(|e| panic!("a stage turning the pump off at {off} was refused: {e}"));
        assert_eq!(frames.len(), 5);
        let shot: Vec<f64> = frames
            .iter()
            .map(|f| read(f, "shot", "delivered"))
            .collect();
        let first: Vec<f64> = frames
            .iter()
            .map(|f| read(f, "first", "delivered"))
            .collect();
        // Frame 2 is taken at 2 s, before the advance that applies the stage at 2 s.
        assert!(
            0.0 < shot[1] && shot[1] < shot[2],
            "off at {off}: before the stage the shot delivered {shot:?}"
        );
        assert_eq!(
            shot[3], shot[2],
            "off at {off}: a frame after the pump was turned off"
        );
        assert_eq!(
            shot[4], shot[2],
            "off at {off}: the end, after the pump was turned off"
        );
        assert!(
            first[4] > first[2],
            "off at {off}: the first basket delivered {first:?}"
        );
    }
}

const WAIST_WHY: &str = "the distance from its centre, as a fraction of the boundary, at which it \
                         falls to 1/e², which no beam has at zero or below";

/// Two beams on two bars of `faces` cells, the one under test second.
fn beams(faces: usize) -> Scene {
    let pair = |beam: &str, onto: &str, bar: &str, faces: usize| {
        format!(
            r#"{{ "kind": "beam", "name": "{beam}", "onto": "{onto}", "faces": {faces},
      "face_area_mm2": 0.5, "watts": 4.0, "reserve_j": 0.4, "waist_fraction": 0.08 }},
    {{ "kind": "bar", "name": "{bar}", "length_mm": 20.0, "cells": {faces}, "area_mm2": 100.0,
      "initial_c": 20.0, "exposes": {{ "name": "{onto}", "face_area_mm2": 0.5 }} }}"#
        )
    };
    scene(&format!(
        r#"{{ "title": "two beams", "schedule": "multirate", "duration_s": 0.2, "frames": 2,
  "domains": [
    {},
    {}
  ] }}"#,
        pair("first", "near", "near bar", 61),
        pair("beam", "face", "bar", faces),
    ))
}

fn waist_of(spec: &mut DomainSpec) -> &mut f64 {
    match spec {
        DomainSpec::Beam { waist_fraction, .. } => waist_fraction,
        other => panic!("{} is not a beam", other.name()),
    }
}

/// The rise of every cell of the bar the beam under test lands on, at the end of the run.
fn rises(frames: &[Frame], faces: usize) -> Vec<f64> {
    let last = frames.last().expect("frames");
    let panel = last
        .panels
        .iter()
        .find(|p| p.name == "bar")
        .expect("the bar's panel");
    let PanelData::Field { values, .. } = &panel.data else {
        panic!("the bar's panel is not a field")
    };
    assert_eq!(panel.unit, "K", "the bar's unit");
    assert_eq!(values.len(), faces, "the bar's cells");
    values.iter().map(|t| t - 293.15).collect()
}

#[test]
fn a_beam_of_a_waist_no_beam_has_is_refused_naming_it() {
    let mut wrong = Vec::new();
    for faces in [61, 60] {
        for value in [0.0, -0.0, -0.08, -1e-300, f64::NAN, f64::NEG_INFINITY] {
            let mut s = beams(faces);
            *waist_of(&mut s.domains[2]) = value;
            let expected = format!(
                "beam: waist_fraction is {value}, and a beam's waist must be a number above zero \
                 — {WAIST_WHY}"
            );
            match World::build(s) {
                Ok(_) => wrong.push(format!("{faces} faces, waist {value} built")),
                Err(e) if e == expected => println!("  {faces} faces, waist {value}: {e}"),
                Err(e) => wrong.push(format!(
                    "{faces} faces, waist {value}: refused with {e:?}, not {expected:?}"
                )),
            }
        }

        // A waist just above zero is a beam, and builds.
        for value in [1e-300, 1e-4] {
            let mut s = beams(faces);
            *waist_of(&mut s.domains[2]) = value;
            if let Err(e) = World::build(s) {
                wrong.push(format!("{faces} faces, waist {value} was refused: {e}"));
            }
        }

        // As written it runs, shaped: highest in the middle, the ends below half of that. A
        // waist read as anything without limit would be flat. So does one narrower than a face,
        // which lands on the middle face, or half on each of the middle two: on 60 faces it was
        // spread evenly over all of them until each face took the Gaussian integrated across it.
        //
        // The narrow one's peak may be a cell off the middle, because the bar ends with its heated
        // cell a hair below its neighbours: on 61 faces 0.14684 K against 0.14697 K, measured.
        // That is a sawtooth the bar's explicit step keeps 0.99 of a substep at the Fourier number
        // of 0.4978 the scheduler gives it, excited when the beam comes on and, most of it, when
        // its 0.4 J reserve runs out at 0.1 s; at a Fourier number of 0.45 the middle cell stays
        // the highest. So the middle is held to within 1% of the peak, and is 0.09% below it.
        // It was 0.1129 K against 0.1384 K, 18% below, while the bar took each window's flux on
        // its first substep, and a peak a cell off the middle cannot tell the two apart.
        for (value, within) in [(0.08, 0.5), (1e-4, 1.0)] {
            let mut s = beams(faces);
            *waist_of(&mut s.domains[2]) = value;
            match runs(s) {
                Err(e) => wrong.push(format!("{faces} faces at {value} was refused: {e}")),
                Ok(frames) => {
                    let t = rises(&frames, faces);
                    let peak = t.iter().cloned().fold(f64::MIN, f64::max);
                    let at = t.iter().position(|x| *x == peak).unwrap_or(faces);
                    let from_middle = (at as f64 - (faces - 1) as f64 / 2.0).abs();
                    println!(
                        "  {faces} faces at {value}: peak {peak} K at cell {at}, ends {} and {} K",
                        t[0],
                        t[faces - 1]
                    );
                    // The middle cell, or the colder of the middle two.
                    let middle = t[(faces - 1) / 2].min(t[faces / 2]);
                    // Every cell a number first: the fold above skips one that is not.
                    let shaped = t.iter().all(|x| x.is_finite())
                        && from_middle <= within
                        && peak - middle < 0.01 * peak
                        && t[0] < 0.5 * peak
                        && t[faces - 1] < 0.5 * peak;
                    if !shaped {
                        wrong.push(format!(
                            "{faces} faces at {value}: peak {peak} K at cell {at}, the middle \
                             {middle} K, ends {} and {} K",
                            t[0],
                            t[faces - 1]
                        ));
                    }
                }
            }
        }

        // A waist without limit is the flat beam a waist grows toward, and runs as one: every face
        // takes the same share, and cells at one temperature conduct exactly nothing between
        // them, so the bar stays flat to the bit.
        let mut s = beams(faces);
        *waist_of(&mut s.domains[2]) = f64::INFINITY;
        match runs(s) {
            Err(e) => wrong.push(format!("{faces} faces, waist inf was refused: {e}")),
            Ok(frames) => {
                let t = rises(&frames, faces);
                let (low, high) = t
                    .iter()
                    .fold((f64::MAX, f64::MIN), |(l, h), x| (l.min(*x), h.max(*x)));
                println!("  {faces} faces at inf: {low} to {high} K");
                // Asked of each cell, so a cell that is not a number fails it: the fold skips one.
                let flat = t[0] > 0.0 && t.iter().all(|x| *x == t[0]);
                if !flat {
                    wrong.push(format!("{faces} faces, waist inf: rose {low} to {high} K"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
