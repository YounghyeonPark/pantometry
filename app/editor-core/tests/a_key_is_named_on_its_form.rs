//! **A form names a quantity, not a key.**
//!
//! The settings form printed each value's key as the file spells it, so the scene's own form read
//! `duration_s (s)` — the unit twice — and `conservation_tolerance`, and a film coefficient was
//! `convection_w_per_m2_k (W/m²·K)`. [`editor_core::caption`] is what the form says instead; the
//! key stays on hover.
//!
//! And a unit is not optional where a key names one. Run against the table as it was before this
//! test, the walk below found 61 rows of 17 keys that said a unit the table did not know —
//! `area_cm2`, `volume_l`, `dose_mg`, `inclinations_deg`, `amps` and `bar` among them — drawn
//! with no unit at all. Every number a shipped scene states is now either labelled or on the list below of keys
//! that are a count, a ratio or a reduced quantity, so the next key to arrive with a unit nobody
//! taught the table fails here rather than on a form.
//!
//! # Not under `wasm32`
//!
//! It reads the scenes off a disk.

#![cfg(not(target_family = "wasm"))]

use editor_core::{caption, form, model, Row, Value};

#[test]
fn a_key_reads_as_what_it_is() {
    for (key, want) in [
        ("duration_s", "duration"),
        ("conservation_tolerance", "conservation tolerance"),
        ("convection_w_per_m2_k", "convection"),
        ("conductivity_w_per_m_k", "conductivity"),
        ("drive_m_per_s2", "drive"),
        ("w_per_k", "conductance"),
        ("cell_mm", "cell size"),
        ("watts", "power"),
        ("hot_spot.above_k", "hot spot · rise above start"),
        ("regions[1].material", "regions 2 · material"),
        ("rate_at_1_mpa_per_s", "rate at 1 MPa"),
        ("spin_rad_per_s", "spin"),
        ("contact_step_ms", "contact step"),
        ("contact_stiffness_n_per_m", "contact stiffness"),
        ("contact_modulus_gpa", "contact modulus"),
        ("youngs_modulus_gpa", "youngs modulus"),
        ("yield_strength_mpa", "yield strength"),
        ("rolling_resistance_mm", "rolling resistance"),
        ("spinning_resistance_mm", "spinning resistance"),
    ] {
        assert_eq!(caption(key), want, "{key}");
    }
}

/// A ball's spin is in radians a second. `_per_s` alone is a creep law's `1/s`, which it read as,
/// and no shipped scene states a spin for the walk below to find.
#[test]
fn a_spin_is_in_radians_a_second() {
    let text = r#"{ "title": "a top", "duration_s": 1, "frames": 1, "domains": [
        { "kind": "balls", "name": "top", "radius_mm": 10, "mass_kg": 1,
          "balls": [ { "at_m": [0, 0, 1], "spin_rad_per_s": [0, 0, 9] } ],
          "restitution": 1, "friction": 0 } ] }"#;
    let units: Vec<(String, &str)> = form(text, "/domains/top/balls/0")
        .rows
        .iter()
        .map(|r| match r {
            Row::One(e) => (e.label.clone(), e.unit),
            Row::Many { label, unit, .. } => (label.clone(), *unit),
        })
        .collect();
    assert!(
        units.contains(&("spin_rad_per_s".to_string(), "rad/s")),
        "{units:?}"
    );
}

/// A contact's modulus is in gigapascals, which no key was before it and no shipped scene is.
#[test]
fn a_modulus_is_in_gigapascals() {
    let text = r#"{ "title": "a hit", "duration_s": 1, "frames": 1, "domains": [
        { "kind": "clumps", "name": "one", "radius_mm": 10, "mass_kg": 1,
          "clumps": [ { "at_m": [0, 0, 1], "balls": [ { "at_mm": [0, 0, 0] } ] } ],
          "restitution": 1, "friction": 0, "contact_step_ms": 1, "contact_modulus_gpa": 110 } ] }"#;
    let rows = form(text, "/domains/one").rows;
    let unit = rows.iter().find_map(|r| match r {
        Row::One(e) if e.label == "contact_modulus_gpa" => Some(e.unit),
        _ => None,
    });
    assert_eq!(unit, Some("GPa"));
}

/// Numbers that carry no unit, and why each: a count, a ratio, a reduced quantity, or a property
/// whose unit the key cannot tell — `density` is kg/m³ in a declared material and `ρ*` in a box of
/// atoms.
const UNITLESS: [&str; 41] = [
    // A cell's index, or a box of them.
    "from",
    "to",
    "at",
    "blocked",
    // A direction, normalised where it is read.
    "axis",
    "normal",
    // A ball's bounce and its grip: a ratio of speeds, and a ratio of forces.
    "restitution",
    "friction",
    // Counts and numbers of a state.
    "faces",
    "mode",
    "eigenstate",
    "cells",
    "cells_across",
    "nodes_across",
    "nx",
    "ny",
    "frames",
    "seed",
    "cycles",
    "conservation_tolerance",
    "emissivity",
    "absorbing",
    "porosity",
    "channel_porosity",
    "volume_fraction",
    "waist_fraction",
    "bioavailability",
    "poisson_ratio",
    "exponent",
    "coefficient",
    "partition",
    "damping",
    "density",
    "temperature",
    "thermostat_t",
    "conductivity",
    "specific_heat",
    "expansion",
    "stiffness",
    "youngs_modulus",
    "yield_strength",
];

/// A coolant's viscosity is mPa·s. The last word of its key is `s`, and that is how it read: a
/// viscosity of one second. No walk could have said so, since a second is a unit.
#[test]
fn a_viscosity_is_not_a_time() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../pantometry-world/scenes");
    let text = std::fs::read_to_string(dir.join("44-three-chips-on-one-cold-plate.json"))
        .expect("scene 44 reads");
    let rows = form(&text, "/domains/module/coolant/0").rows;
    let unit = |key: &str| {
        rows.iter()
            .find_map(|r| match r {
                Row::One(e) if e.label.ends_with(key) => Some((caption(&e.label), e.unit)),
                _ => None,
            })
            .unwrap_or_else(|| panic!("no row for {key}"))
    };
    assert_eq!(unit("viscosity_mpa_s"), ("viscosity".into(), "mPa·s"));
    assert_eq!(unit("flow_l_per_min"), ("flow".into(), "L/min"));
    assert_eq!(unit("gap_mm"), ("gap".into(), "mm"));
}

#[test]
fn every_value_on_every_form_is_named_and_labelled() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../pantometry-world/scenes");
    let mut seen = 0;
    let mut scenes = 0;
    let mut wrong = Vec::new();
    for entry in std::fs::read_dir(&dir).expect("reads") {
        let path = entry.expect("an entry").path();
        if path.extension().is_none_or(|x| x != "json") {
            continue;
        }
        scenes += 1;
        let text = std::fs::read_to_string(&path).expect("reads");
        let tree = model(&text);
        let mut rows = vec!["/".to_string()];
        for g in &tree.groups {
            for e in &g.entries {
                rows.push(format!("/scene/{}/{e}", g.key));
            }
        }
        for d in &tree.domains {
            rows.push(format!("/domains/{}", d.name));
            for l in &d.lists {
                for j in 0..l.entries.len() {
                    rows.push(format!("/domains/{}/{}/{j}", d.name, l.key));
                }
            }
        }
        for row in &rows {
            for r in form(&text, row).rows {
                let (label, unit, number) = match &r {
                    Row::One(e) => (
                        e.label.clone(),
                        e.unit,
                        matches!(e.value, Value::Number { .. }),
                    ),
                    Row::Many { label, unit, items } => (
                        label.clone(),
                        *unit,
                        items
                            .iter()
                            .any(|e| matches!(e.value, Value::Number { .. })),
                    ),
                };
                seen += 1;
                let said = caption(&label);
                let name = path.file_name().map(|n| n.to_string_lossy().into_owned());
                if said.is_empty() || said.contains('_') {
                    wrong.push(format!("{name:?}: {row}: {label} reads {said:?}"));
                }
                let key = label.rsplit('.').next().unwrap_or(&label);
                let key = key.split('[').next().unwrap_or(key);
                if number && unit.is_empty() && !UNITLESS.contains(&key) {
                    wrong.push(format!(
                        "{name:?}: {row}: {label} is a number with no unit, and not one of \
                         the keys that has none"
                    ));
                }
            }
        }
    }
    // Every miss at once: one at a time is a loop of runs for what one reading can say.
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    assert!(scenes >= 48, "{scenes} scenes read");
    assert!(
        seen > 500,
        "only {seen} rows read: the walk missed the forms"
    );
}
