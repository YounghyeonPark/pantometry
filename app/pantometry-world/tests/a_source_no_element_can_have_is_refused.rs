//! A source's power or budget that no element can have is refused by the scene, naming the field.
//!
//! **Each of these ran, and none said anything.** A heater, a beam and a lamp clamp their watts
//! and their reserve to zero, and a winding its reserve, so a scene stating `-5` watts, measured
//! before this change, built and ran as an element of nothing: the bar it feeds stayed at 20 °C
//! and the heater's tank read the 6 J it started with at the end. A reserve of `-1` J ran as an
//! empty tank, and a winding's reported its 11.93 W dissipating every frame beside 0 J spent. A
//! stage turning a heater to `-3` W at 1 s turned it off for the rest of the run, with 1 J of 6
//! left unspent. A lamp at a colour of `0`, `2.8` (kilokelvin written as kelvin) or `-3200` K —
//! anything below about 18.7 K — absorbed nothing and kept its tank; at `NaN` or `+∞` it spent
//! all 12 J in its first 0.1 s step. A block's `dissipation` below zero is a sink, and the same
//! minus sign on a source was nothing.
//!
//! `NaN` and `±∞` cannot be written in a scene file — the parser refuses `1e999` — and are here
//! through the scene's own types, which a program building a scene can fill with anything.

use std::collections::BTreeSet;

use pantometry_world::templates::TEMPLATES;
use pantometry_world::{DomainSpec, Frame, Scene, World};

fn scene(json: &str) -> Scene {
    serde_json::from_str(json).expect("the test scene parses")
}

/// Built and run to its end, or what refused it.
fn runs(s: Scene) -> Result<Vec<Frame>, String> {
    let mut world = World::build(s)?;
    world.run().map_err(|e| e.to_string())
}

/// A good heater first, so a check that read only the first source would pass, then `source`.
fn fed(source: &str, by: &str, duration_s: f64, stages: &str) -> Scene {
    scene(&format!(
        r#"{{ "title": "a source and a bar", "schedule": "multirate", "duration_s": {duration_s},
  "frames": 2,
  "domains": [
    {{ "kind": "heater", "name": "first", "watts": 1.0, "reserve_j": 0.1 }},
    {source},
    {{ "kind": "bar", "name": "{by}", "length_mm": 20.0, "cells": 61, "area_mm2": 100.0,
      "initial_c": 20.0, "exposes": {{ "name": "face", "face_area_mm2": 0.5 }} }}
  ]{stages} }}"#
    ))
}

fn heater() -> Scene {
    fed(
        r#"{ "kind": "heater", "name": "element", "watts": 5.0, "reserve_j": 6.0 }"#,
        "bar",
        2.0,
        "",
    )
}

fn beam() -> Scene {
    fed(
        r#"{ "kind": "beam", "name": "beam", "onto": "face", "faces": 61, "face_area_mm2": 0.5,
      "watts": 4.0, "reserve_j": 0.4, "waist_fraction": 0.08 }"#,
        "bar",
        0.2,
        "",
    )
}

fn light() -> Scene {
    fed(
        r#"{ "kind": "light", "name": "lamp", "watts": 100.0, "colour_k": 2800.0,
      "finish": "aluminium", "reserve_j": 12.0 }"#,
        "mirror",
        3.0,
        "",
    )
}

fn winding() -> Scene {
    fed(
        r#"{ "kind": "winding", "name": "coil", "length_m": 62.0, "cross_section_mm2": 0.35,
      "amps": 1.75, "at_c": 90.0, "reserve_j": 200.0 }"#,
        "bar",
        2.0,
        "",
    )
}

/// The source's `field`, wherever its kind keeps it.
fn field_of<'a>(spec: &'a mut DomainSpec, field: &str) -> &'a mut f64 {
    match (spec, field) {
        (DomainSpec::Heater { watts, .. }, "watts")
        | (DomainSpec::Beam { watts, .. }, "watts")
        | (DomainSpec::Light { watts, .. }, "watts") => watts,
        (DomainSpec::Heater { reserve_j, .. }, "reserve_j")
        | (DomainSpec::Beam { reserve_j, .. }, "reserve_j")
        | (DomainSpec::Light { reserve_j, .. }, "reserve_j")
        | (DomainSpec::Winding { reserve_j, .. }, "reserve_j") => reserve_j,
        (DomainSpec::Light { colour_k, .. }, "colour_k") => colour_k,
        (other, _) => panic!("{} has no {field}", other.name()),
    }
}

/// A kind that states a power or a budget: its domain's name in the scene, the `kind` the format
/// spells, the scene, and the words for its watts if it states any.
struct Source {
    name: &'static str,
    kind: &'static str,
    make: fn() -> Scene,
    power: Option<&'static str>,
}

const SOURCES: [Source; 4] = [
    Source {
        name: "element",
        kind: "heater",
        make: heater,
        power: Some("a heater's power"),
    },
    Source {
        name: "beam",
        kind: "beam",
        make: beam,
        power: Some("a beam's power"),
    },
    Source {
        name: "lamp",
        kind: "light",
        make: light,
        power: Some("a lamp's power"),
    },
    Source {
        name: "coil",
        kind: "winding",
        make: winding,
        power: None,
    },
];

const WATTS_WHY: &str = "a source takes nothing out, which a block's dissipation below zero does";
const RESERVE_WHY: &str =
    "a tank below zero spends nothing, and one without limit leaves the audit nothing to close";

/// **Every kind that states a power or a budget is held here**, and the list of them is read from
/// the templates, one a kind, rather than typed: the first version of this test listed three, and
/// a winding's reserve, clamped the same way, was not among them.
#[test]
fn every_kind_with_a_power_or_a_budget_is_held_here() {
    let stated: BTreeSet<&str> = TEMPLATES
        .iter()
        .filter(|t| {
            let v: serde_json::Value = serde_json::from_str(t.json).expect("a template parses");
            v.get("watts").is_some() || v.get("reserve_j").is_some()
        })
        .map(|t| t.kind)
        .collect();
    let held: BTreeSet<&str> = SOURCES.iter().map(|s| s.kind).collect();
    assert_eq!(
        stated, held,
        "the kinds the templates give a power or a budget"
    );
    // And each holds the watts its template states, and no other.
    for s in &SOURCES {
        let t = TEMPLATES
            .iter()
            .find(|t| t.kind == s.kind)
            .expect("a template");
        let v: serde_json::Value = serde_json::from_str(t.json).expect("a template parses");
        assert_eq!(
            v.get("watts").is_some(),
            s.power.is_some(),
            "{}'s watts",
            s.kind
        );
    }
}

#[test]
fn a_source_whose_watts_or_reserve_no_element_can_have_is_refused_naming_it() {
    let mut wrong = Vec::new();
    for s in &SOURCES {
        let name = s.name;
        // Each scene runs as written, so a refusal below is the value's and nothing else's.
        runs((s.make)()).unwrap_or_else(|e| panic!("{name} as written: {e}"));

        let mut fields = vec![("reserve_j", "the joules it spends", RESERVE_WHY)];
        if let Some(power) = s.power {
            fields.insert(0, ("watts", power, WATTS_WHY));
        }
        for (field, what, why) in fields {
            for value in [-5.0, -1e-300, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let mut scene = (s.make)();
                *field_of(&mut scene.domains[1], field) = value;
                let expected = format!(
                    "{name}: {field} is {value}, and {what} must be finite and zero or more — \
                     {why}"
                );
                match World::build(scene) {
                    Ok(_) => wrong.push(format!("{name} {field} = {value} built")),
                    Err(e) if e == expected => println!("  {name} {field} = {value}: {e}"),
                    Err(e) => wrong.push(format!(
                        "{name} {field} = {value}: refused with {e:?}, not {expected:?}"
                    )),
                }
            }

            // Zero is an element that is off, or one with nothing left to spend: it runs.
            let mut scene = (s.make)();
            *field_of(&mut scene.domains[1], field) = 0.0;
            if let Err(e) = runs(scene) {
                wrong.push(format!("{name} {field} = 0 was refused: {e}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// **A lamp of nothing by its colour**: below about 18.7 K a blackbody puts nothing in the visible
/// range the lamp is integrated over, measured at 18.6 K (0 W absorbed of 100) against 18.8 K
/// (3.2 W), and `NaN` or `+∞` absorbs as `NaN`.
#[test]
fn a_lamp_at_a_colour_that_absorbs_as_nothing_is_refused() {
    let mut wrong = Vec::new();
    for (colour, absorbed) in [
        (0.0, "0"),
        (2.8, "0"),
        (-3200.0, "0"),
        (18.6, "0"),
        (f64::NAN, "NaN"),
        (f64::INFINITY, "NaN"),
    ] {
        let mut scene = light();
        *field_of(&mut scene.domains[1], "colour_k") = colour;
        let expected = format!(
            "lamp: colour_k is {colour}, at which the lamp's 100 W absorb as {absorbed} W — a \
             blackbody that cold, or not a temperature, puts nothing in the visible range; \
             colour_k is in kelvin, 3200 for tungsten"
        );
        match World::build(scene) {
            Ok(_) => wrong.push(format!("colour {colour} built")),
            Err(e) if e == expected => println!("  colour {colour}: {e}"),
            Err(e) => wrong.push(format!(
                "colour {colour}: refused with {e:?}, not {expected:?}"
            )),
        }
    }

    // Just above, a lamp absorbs and runs; and a lamp of no watts is not asked its colour, short
    // of one that is not a number.
    let mut scene = light();
    *field_of(&mut scene.domains[1], "colour_k") = 18.8;
    if let Err(e) = runs(scene) {
        wrong.push(format!("colour 18.8 was refused: {e}"));
    }
    let mut scene = light();
    *field_of(&mut scene.domains[1], "watts") = 0.0;
    *field_of(&mut scene.domains[1], "colour_k") = 0.0;
    if let Err(e) = runs(scene) {
        wrong.push(format!("a lamp of no watts at colour 0 was refused: {e}"));
    }
    let mut scene = light();
    *field_of(&mut scene.domains[1], "watts") = 0.0;
    *field_of(&mut scene.domains[1], "colour_k") = f64::NAN;
    if World::build(scene).is_ok() {
        wrong.push("a lamp of no watts at colour NaN built".to_string());
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

fn read(frame: &Frame, domain: &str, label: &str) -> f64 {
    frame
        .readings
        .iter()
        .find(|r| r.domain == domain && r.label == label)
        .unwrap_or_else(|| panic!("no {domain}/{label}"))
        .value
}

/// A stage below zero turned a heater off for the rest of the run; one at zero turns it off on
/// purpose, and a conductor's volts below zero are its other polarity.
#[test]
fn a_stage_that_turns_a_heater_below_zero_is_refused() {
    let staged = |stages: String| {
        fed(
            r#"{ "kind": "heater", "name": "element", "watts": 5.0, "reserve_j": 6.0 }"#,
            "bar",
            2.0,
            &format!(r#", "stages": {{ "element": [ {stages} ] }}"#),
        )
    };
    let at = |s: f64, watts: f64| format!(r#"{{ "at_s": {s}, "watts": {watts} }}"#);
    for bad in [-3.0, -1e-300] {
        let expected = format!(
            "element: a stage sets watts to {bad}, and a heater's power must be zero or more — \
             a source takes nothing out, which a block's dissipation below zero does"
        );
        // Alone, first and last: every stage lands on the run's steps of 1 s, so the one refused
        // is refused for its watts.
        for (place, stages) in [
            ("alone", at(0.0, bad)),
            ("first", format!("{}, {}", at(0.0, bad), at(1.0, 3.0))),
            ("last", format!("{}, {}", at(0.0, 3.0), at(1.0, bad))),
        ] {
            match World::build(staged(stages)) {
                Ok(_) => panic!("a stage of {bad} W, {place}, built"),
                Err(e) => assert_eq!(e, expected, "a stage of {bad} W, {place}"),
            }
        }
    }
    runs(staged(format!("{}, {}", at(0.0, 3.0), at(1.0, 0.0))))
        .unwrap_or_else(|e| panic!("a stage turning the heater off was refused: {e}"));

    // Reversed, and seen to reverse: the current is signed, and a stage clamped to zero, or
    // skipped, would leave it where it was.
    let reversed = scene(
        r#"{ "title": "a busbar reversed", "duration_s": 10.0, "frames": 10,
  "domains": [
    { "kind": "conductor", "name": "busbar", "cells": [12, 5, 5], "cell_mm": 1.0,
      "resistivity_ohm_m": 1.724e-8, "volts": 0.001 },
    { "kind": "lump", "name": "heatsink", "volume_cm3": 2.0, "thickness_mm": 6.0,
      "initial_c": 20.0, "ambient_c": 20.0, "area_cm2": 12.0 }
  ],
  "stages": { "busbar": [ { "at_s": 5.0, "volts": -0.001 } ] } }"#,
    );
    let frames = runs(reversed)
        .unwrap_or_else(|e| panic!("a conductor reversed by a stage was refused: {e}"));
    assert_eq!(frames.len(), 11);
    // Frame 5 is taken at 5 s, before the advance that applies the stage at 5 s.
    for (n, f) in frames.iter().enumerate().skip(1) {
        let current = read(f, "busbar", "current");
        let forward = n <= 5;
        assert!(
            if forward {
                current > 0.0
            } else {
                current < 0.0
            },
            "frame {n}: the current is {current} A, and the busbar is {} then",
            if forward { "forward" } else { "reversed" }
        );
    }
}
