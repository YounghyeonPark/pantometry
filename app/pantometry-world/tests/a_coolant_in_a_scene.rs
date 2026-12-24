//! A scene can run a coolant along a face, and say what channel it is in.
//!
//! The physics is `pantometry-thermal`'s and is checked there against the equations. What is checked
//! here is that the file reaches it: every key lands on the number it names, the channel is measured
//! off the block, and a file that means nothing is refused by the key that means it.

use pantometry::core::Substance;
use pantometry::thermal::{Face, Passage, Solid3D};
use pantometry::units::{DynamicViscosity, Length, Temperature};
use pantometry_world::{Frame, Scene, World};
use serde_json::{json, Value};

/// Three 5 W chips in a row on a copper plate 60 x 20 x 4 mm, with a coolant along its underside.
fn plate(coolant: Value) -> Value {
    let chip = |i: usize| json!({ "watts": 5.0, "from": [i, 4, 1], "to": [i + 4, 6, 2] });
    json!({
        "title": "three chips on one cold plate",
        "duration_s": 120.0,
        "frames": 6,
        "domains": [{
            "kind": "block", "name": "plate", "cells": [30, 10, 2], "cell_mm": 2.0,
            "initial_c": 20.0, "material": "copper",
            "dissipation": [chip(3), chip(13), chip(23)],
            "coolant": [coolant]
        }]
    })
}

fn water() -> Value {
    json!({
        "face": "z-min", "towards": "x-max", "material": "water", "inlet_c": 20.0,
        "flow_l_per_min": 0.12, "gap_mm": 1.0, "viscosity_mpa_s": 1.0
    })
}

/// `entry` with `key` set, or taken out when `value` is null.
fn but(mut entry: Value, key: &str, value: Value) -> Value {
    if value.is_null() {
        entry.as_object_mut().unwrap().remove(key);
    } else {
        entry[key] = value;
    }
    entry
}

fn world(scene: &Value) -> Result<World, String> {
    let scene: Scene = serde_json::from_value(scene.clone()).map_err(|e| format!("parse: {e}"))?;
    World::build(scene)
}

fn why(scene: &Value) -> String {
    match world(scene) {
        Ok(_) => panic!("built: {scene}"),
        Err(why) => why,
    }
}

fn block(world: &World) -> &Solid3D {
    world
        .simulation()
        .domain_as::<Solid3D>("plate")
        .expect("the plate")
}

fn reading(frame: &Frame, label: &str) -> f64 {
    frame
        .readings
        .iter()
        .find(|r| r.domain == "plate" && r.label == label)
        .unwrap_or_else(|| panic!("no reading {label:?}"))
        .value
}

fn near(a: f64, b: f64, within: f64) -> bool {
    (a - b).abs() <= within * b.abs()
}

/// **Once settled, what the chips give is what warms the water**: the outlet is `Q/ṁc` above the
/// inlet, whatever the film, the plate or the grid is. And the chips are no longer alike, each
/// hotter than the one before it.
#[test]
fn settled_the_outlet_is_the_heat_over_the_flow() {
    let mut scene = plate(water());
    scene["duration_s"] = json!(180.0);
    scene["frames"] = json!(9);
    let mut world = world(&scene).expect("builds");
    let frames = world.run().expect("runs");
    let water = Substance::water();
    let rate = water.density.to_si() * 0.12e-3 / 60.0
        * water.thermal.as_ref().unwrap().specific_heat.to_si();
    let rise = |f: &Frame| reading(f, "outlet z-min") - 20.0;
    let last = rise(frames.last().unwrap());
    let before = rise(&frames[frames.len() - 2]);
    println!("  outlet rises {last:.9} K, Q/mc {:.9}", 15.0 / rate);
    // Settled: twenty seconds more move it by less than the comparison allows.
    assert!((last - before).abs() < 1e-7, "{before} then {last}");
    assert!((last - 15.0 / rate).abs() < 1e-6, "{last} K");
    // It starts at the inlet's own temperature, with nothing warmed yet.
    assert!(rise(&frames[0]).abs() < 1e-9, "{}", rise(&frames[0]));

    let chips = [5, 15, 25].map(|i| block(&world).temperature_at(i, 5, 1).to_si());
    println!("  chips {chips:?}");
    assert!(chips[0] + 0.5 < chips[1] && chips[1] + 0.2 < chips[2]);
}

/// **The file's channel is the library's.** Measured off the block: 20 mm wide and 60 mm long under
/// the whole face, and what the patch says under one. Every number the domain was given is the one a
/// [`Passage`] of that size gives.
#[test]
fn the_channel_is_measured_off_the_block() {
    let passage = |width: f64, length: f64| Passage {
        gap: Length::mm(1.0),
        width: Length::mm(width),
        length: Length::mm(length),
        fluid: Substance::water(),
        viscosity: DynamicViscosity::from_si(0.8e-3),
        mass_flow_kg_per_s: Substance::water().density.to_si() * 0.12e-3 / 60.0,
    };
    let thin = but(water(), "viscosity_mpa_s", json!(0.8));
    let patch = |from: Value, to: Value| but(but(thin.clone(), "from", from), "to", to);
    // Along y the length and the width change places.
    let sideways = but(thin.clone(), "towards", json!("y-min"));
    for (entry, towards, width, length, within) in [
        (thin.clone(), Face::XMax, 20.0, 60.0, None),
        (sideways, Face::YMin, 60.0, 20.0, None),
        (
            patch(json!([5, 2]), json!([25, 9])),
            Face::XMax,
            14.0,
            40.0,
            Some([5, 2, 25, 9]),
        ),
    ] {
        let built = world(&plate(entry.clone())).expect("builds");
        let got = *block(&built).coolant_on(Face::ZMin).expect("a coolant");
        let want = passage(width, length)
            .coolant(Temperature::celsius(20.0), towards)
            .expect("a passage");
        assert_eq!(got.inlet, want.inlet);
        assert_eq!(got.towards, want.towards);
        for (what, a, b) in [
            ("flow", got.mass_flow_kg_per_s, want.mass_flow_kg_per_s),
            (
                "specific heat",
                got.specific_heat_j_per_kg_k,
                want.specific_heat_j_per_kg_k,
            ),
            (
                "film",
                got.convection_w_per_m2_k,
                want.convection_w_per_m2_k,
            ),
            ("entrance", got.entrance.to_si(), want.entrance.to_si()),
            ("area", got.area.to_si(), want.area.to_si()),
        ] {
            assert!(near(a, b, 1e-12), "{entry}: {what} {a} against {b}");
        }
        assert_eq!(block(&built).patch_on(Face::ZMin), within);

        // And the note says what it will take to push it.
        let note = built
            .notes()
            .iter()
            .find(|n| n.contains("plate/coolant[0]"))
            .expect("a note")
            .clone();
        println!("  {note}");
        let p = passage(width, length);
        for said in [
            format!("{width} mm wide and {length} mm long"),
            format!("Reynolds {:.0}", p.reynolds()),
            format!("{:.1} Pa", p.pressure_drop().unwrap().to_si()),
            format!("{:.4} mW", p.pumping_power().unwrap().to_si() * 1e3),
            format!("a film of {:.0} W/m²K", want.mean_convection(p.length)),
        ] {
            assert!(note.contains(&said), "{said:?} is not in: {note}");
        }
    }
}

/// **A coefficient is the coefficient**, with no entrance and the area of the cells, and a mounting
/// reaches the face.
#[test]
fn a_stated_coefficient_is_used_as_it_is() {
    let jet = but(
        but(
            but(water(), "gap_mm", Value::Null),
            "viscosity_mpa_s",
            Value::Null,
        ),
        "convection_w_per_m2_k",
        json!(9000.0),
    );
    let built = world(&plate(jet.clone())).expect("builds");
    let got = *block(&built).coolant_on(Face::ZMin).expect("a coolant");
    assert_eq!(got.convection_w_per_m2_k, 9000.0);
    assert_eq!(got.entrance, Length::ZERO);
    assert!(near(got.area.to_si(), 0.06 * 0.02, 1e-12));
    // Past ten gaps and past 2300 a channel is refused; a coefficient is not asked.
    world(&plate(but(jet.clone(), "flow_l_per_min", json!(50.0)))).expect("any flow");

    assert_eq!(block(&built).mounting_of(Face::ZMin), None);
    let greased = but(jet, "contact_w_per_m2_k", json!(5000.0));
    let built = world(&plate(greased)).expect("builds");
    assert_eq!(block(&built).mounting_of(Face::ZMin), Some(5000.0));
}

/// **The channel is as wide as the block is there.** Two of the ten lines along the flow are void
/// from end to end, and one more has a hole in it: the channel is eight lines wide, and wets all of
/// their cells but the hole's.
#[test]
fn a_line_with_nothing_on_it_has_no_channel() {
    let mut scene = plate(water());
    scene["domains"][0]["regions"] = json!([
        { "material": "void", "from": [0, 0, 0], "to": [30, 2, 2] },
        { "material": "void", "from": [10, 8, 0], "to": [13, 9, 1] }
    ]);
    let built = world(&scene).expect("builds");
    let got = block(&built).coolant_on(Face::ZMin).expect("a coolant");
    assert!(
        near(got.area.to_si(), (8.0 * 30.0 - 3.0) * 4e-6, 1e-12),
        "{}",
        got.area.to_si()
    );
    let notes = built.notes().join("\n");
    assert!(notes.contains("16 mm wide and 60 mm long"), "{notes}");

    // Nothing at all there is refused.
    scene["domains"][0]["regions"] =
        json!([{ "material": "void", "from": [0, 0, 0], "to": [30, 10, 1] }]);
    let said = why(&scene);
    assert!(
        said.contains("plate/coolant[0]") && said.contains("no solid cell is on z-min"),
        "{said}"
    );
}

/// **Refined, it is the same channel**: the patch doubles, and the flow, the film and the area stay.
#[test]
fn refining_keeps_the_channel() {
    let entry = but(but(water(), "from", json!([5, 2])), "to", json!([25, 9]));
    let coarse: Scene = serde_json::from_value(plate(entry)).expect("parses");
    let fine = World::build(coarse.refined().expect("refines")).expect("builds");
    let coarse = World::build(coarse).expect("builds");
    assert_eq!(
        block(&fine).patch_on(Face::ZMin),
        Some([10, 4, 50, 18]),
        "the patch"
    );
    let (a, b) = (
        block(&coarse).coolant_on(Face::ZMin).unwrap(),
        block(&fine).coolant_on(Face::ZMin).unwrap(),
    );
    assert!(near(a.area.to_si(), b.area.to_si(), 1e-12));
    assert!(near(a.entrance.to_si(), b.entrance.to_si(), 1e-12));
    assert_eq!(a.convection_w_per_m2_k, b.convection_w_per_m2_k);
    assert_eq!(a.mass_flow_kg_per_s, b.mass_flow_kg_per_s);
}

/// **A file that means nothing is refused, saying which key.**
#[test]
fn what_no_coolant_can_be_is_refused() {
    let nothing = Value::Null;
    for (key, value, says) in [
        ("inlet_c", json!(-300.0), "inlet_c is -300"),
        ("flow_l_per_min", json!(0.0), "flow_l_per_min is 0"),
        ("flow_l_per_min", json!(-1.0), "flow_l_per_min is -1"),
        ("gap_mm", json!(0.0), "gap_mm is 0"),
        ("viscosity_mpa_s", json!(-0.5), "viscosity_mpa_s is -0.5"),
        (
            "convection_w_per_m2_k",
            json!(0.0),
            "convection_w_per_m2_k is 0",
        ),
        (
            "contact_w_per_m2_k",
            json!(-1.0),
            "contact_w_per_m2_k is -1",
        ),
        ("towards", json!("z-max"), "cannot flow towards z-max"),
        ("towards", json!("z-min"), "cannot flow towards z-min"),
        ("gap_mm", nothing.clone(), "needs both `gap_mm` and"),
        ("viscosity_mpa_s", nothing, "needs both `gap_mm` and"),
        ("convection_w_per_m2_k", json!(900.0), "keep one"),
        ("material", json!("watr"), "unknown material \"watr\""),
        ("from", json!([0, 0]), "needs both from and to"),
        // The channel's own limits, in the library's words.
        ("gap_mm", json!(2.5), "8.00 gaps wide"),
        ("flow_l_per_min", json!(2.0), "Reynolds number is 3327"),
    ] {
        let said = why(&plate(but(water(), key, value.clone())));
        assert!(
            said.contains("plate/coolant[0]") && said.contains(says),
            "{key} = {value}: {said}"
        );
    }

    let bare = but(
        but(water(), "gap_mm", Value::Null),
        "viscosity_mpa_s",
        Value::Null,
    );
    let said = why(&plate(bare));
    assert!(said.contains("nothing says how hard it cools"), "{said}");
    let off = but(but(water(), "from", json!([0, 0])), "to", json!([30, 11]));
    let said = why(&plate(off));
    assert!(said.contains("selects no cells of a 30x10 face"), "{said}");
    let said = why(&plate(but(water(), "area_cm2", json!(12.0))));
    assert!(said.contains("unknown field"), "{said}");
}

/// **One face, one thing beside it**: a second coolant, or a film the face already has. Another
/// face is another matter.
#[test]
fn a_face_with_a_film_takes_no_coolant() {
    let mut twice = plate(water());
    twice["domains"][0]["coolant"] = json!([water(), water()]);
    let said = why(&twice);
    assert!(
        said.contains("plate/coolant[1]") && said.contains("z-min is already cooled"),
        "{said}"
    );
    let film = |face: &str| {
        let mut both = plate(water());
        both["domains"][0]["cooling"] = json!([{
            "face": face, "ambient_c": 20.0, "convection_w_per_m2_k": 5.0, "area_cm2": 12.0
        }]);
        both
    };
    let said = why(&film("z-min"));
    assert!(
        said.contains("plate/coolant[0]") && said.contains("z-min is already cooled"),
        "{said}"
    );
    world(&film("z-max")).expect("the other side is free");
}

/// **A block without one says nothing about one**, in its file or its readings.
#[test]
fn a_block_without_a_coolant_is_as_it_was() {
    let mut scene = plate(water());
    scene["domains"][0]
        .as_object_mut()
        .unwrap()
        .remove("coolant");
    let mut built = world(&scene).expect("builds");
    let frames = built.run().expect("runs");
    assert!(frames[0]
        .readings
        .iter()
        .all(|r| !r.label.contains("outlet")));
    let parsed: Scene = serde_json::from_value(scene).unwrap();
    let text = serde_json::to_string(&parsed).unwrap();
    assert!(!text.contains("coolant"), "{text}");
}
