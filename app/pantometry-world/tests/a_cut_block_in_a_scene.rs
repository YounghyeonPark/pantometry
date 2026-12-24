//! A block whose parts are cut by its grid rather than filled into whole cells: `"surface": "cut"`.
//!
//! The bracket is scene 29's, its own STL and its own films. Cut, its films act on the part's own
//! surface, so the balance is what is checked — the watts it generates are the watts its two
//! films carry out — and every key a cut block cannot honour is refused by name.

use pantometry::thermal::CutSolid;
use pantometry_world::{verify, Beside, Scene, World};
use serde_json::{json, Value};

/// Scene 29's bracket, cut.
fn bracket() -> Value {
    json!({
        "kind": "block",
        "name": "bracket",
        "surface": "cut",
        "cells": [26, 26, 10],
        "cell_mm": 2.0,
        "initial_c": 43.7,
        "parts": [
            { "stl": "parts/l-bracket.stl", "material": "aluminium" }
        ],
        "dissipation": [
            { "watts": 20.0, "from": [20, 2, 0], "to": [25, 8, 10] }
        ],
        "cooling": [
            { "face": "z-min", "ambient_c": 20.0,
              "convection_w_per_m2_k": 20000.0, "area_cm2": 0.96,
              "from": [2, 21], "to": [8, 25] },
            { "face": "z-max", "ambient_c": 20.0,
              "convection_w_per_m2_k": 12.0, "area_cm2": 16.5 }
        ]
    })
}

fn scene(block: Value) -> Scene {
    lasting(block, 200.0, 13)
}

fn lasting(block: Value, duration_s: f64, frames: usize) -> Scene {
    serde_json::from_value(json!({
        "title": "a designed bracket, cut",
        "schedule": "multirate",
        "duration_s": duration_s,
        "frames": frames,
        "conservation_tolerance": 1e-8,
        "domains": [block]
    }))
    .expect("a scene")
}

fn files() -> Beside {
    Beside(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("scenes"))
}

fn build(block: Value) -> Result<World, String> {
    World::build_with(scene(block), &files())
}

#[test]
fn the_cut_bracket_carries_out_what_it_generates() {
    let mut world = build(bracket()).expect("the cut bracket builds");
    for note in world.notes() {
        eprintln!("{note}");
    }
    let solid = world
        .simulation_mut()
        .domain_as_mut::<CutSolid>("bracket")
        .expect("a cut block is a CutSolid");
    let moved = solid.settle().expect("a balance");
    let generated = solid.generated_power().to_si();
    let (pad, top) = (
        solid.heat_out_through(1).to_si(),
        solid.heat_out_through(2).to_si(),
    );
    let insulated = solid.heat_out_through(0).to_si();
    eprintln!(
        "settled {moved} K; {generated} W generated, {pad} W out of the pad, {top} W out of the \
         top, {insulated} W through the rest; peak {} C",
        solid.peak_temperature().to_si() - 273.15
    );
    // A sum of 4 108 nodes' shares of 20 W, each a rounding: measured 5e-14 W short.
    assert!(
        (generated - 20.0).abs() <= 1e-12 * 20.0,
        "the scene's 20 W came out {generated} W"
    );
    assert!(pad > 0.0 && top > 0.0, "a film carried nothing");
    assert_eq!(insulated, 0.0, "heat crossed the insulated surface");
    // What the solve's stop leaves: its rounds end when they move the temperatures by `1e-11` of
    // themselves, and a temperature that far off moves the films' heat by their `hA`, 1.94 W/K
    // between the two — 3.1e-10 of the 20 W at this peak. Measured 3.5e-11.
    let balance = (pad + top - generated) / generated;
    let ha = 20000.0 * 0.96e-4 + 12.0 * 16.5e-4;
    let stop = 1e-11 * solid.peak_temperature().to_si() * ha / generated;
    eprintln!("out over in: {balance:e}, the stop's {stop:e}");
    assert!(
        balance.abs() <= stop,
        "{pad} + {top} W out for {generated} W in, {balance:e} off where the solve stops at {stop:e}"
    );

    // **Each film acts on its own area.** The balance holds whatever surface a film is on, so it
    // cannot see a film spread over the whole underside. Each surface is between the coldest node
    // and the peak, so what a film of area `A` carries is between `A h (T_cold − T∞)` and
    // `A [h (T_peak − T∞) + σ (T_peak⁴ − T∞⁴)]` — the second with an emissivity of one, the most
    // any surface radiates.
    let (cold, hot) = (
        solid.coldest_temperature().to_si(),
        solid.peak_temperature().to_si(),
    );
    let room = 293.15;
    let sigma = pantometry::units::STEFAN_BOLTZMANN.to_si();
    let fourth = |t: f64| t * t * t * t;
    for (what, carried, area, h) in [
        ("the pad", pad, 0.96e-4, 20000.0),
        ("the top", top, 16.5e-4, 12.0),
    ] {
        let least = area * h * (cold - room);
        let most = area * (h * (hot - room) + sigma * (fourth(hot) - fourth(room)));
        eprintln!("{what}: {least} <= {carried} <= {most} W");
        assert!(
            least <= carried && carried <= most,
            "{what} carried {carried} W, outside the {least}..{most} W its area allows"
        );
    }

    // **The source is where its box is**: the hottest cell is in it, at the bracket's far end from
    // the pad.
    let mut hottest = (f64::NEG_INFINITY, [0usize; 3]);
    for k in 0..10 {
        for j in 0..26 {
            for i in 0..26 {
                if let Some(t) = solid.temperature_at(i, j, k) {
                    if t.to_si() > hottest.0 {
                        hottest = (t.to_si(), [i, j, k]);
                    }
                }
            }
        }
    }
    let [i, j, _] = hottest.1;
    assert!(
        (20..25).contains(&i) && (2..8).contains(&j),
        "the hottest cell is {:?}, outside the source's box",
        hottest.1
    );
}

/// **The films radiate with the material's emissivity.** The top's convection taken away, what it
/// carries is radiation alone, `ε σ A (T_s⁴ − T∞⁴)` with every surface between the coldest node
/// and the peak — a bracket that holds with aluminium's own `ε` and with no other.
#[test]
fn a_cut_blocks_film_radiates_with_its_materials_emissivity() {
    let mut block = bracket();
    block["cooling"][1]["convection_w_per_m2_k"] = json!(0.0);
    let mut world = build(block).expect("builds");
    let solid = world
        .simulation_mut()
        .domain_as_mut::<CutSolid>("bracket")
        .expect("a cut block is a CutSolid");
    solid.settle().expect("a balance");
    let top = solid.heat_out_through(2).to_si();
    let epsilon = pantometry::core::Substance::from_name("aluminium")
        .and_then(|s| s.thermal)
        .map(|t| t.emissivity)
        .expect("aluminium has an emissivity");
    let (cold, hot) = (
        solid.coldest_temperature().to_si(),
        solid.peak_temperature().to_si(),
    );
    let room = 293.15;
    let fourth = |t: f64| t * t * t * t;
    let radiated = |t: f64| {
        epsilon * pantometry::units::STEFAN_BOLTZMANN.to_si() * 16.5e-4 * (fourth(t) - fourth(room))
    };
    eprintln!(
        "ε {epsilon}: {} <= {top} <= {} W",
        radiated(cold),
        radiated(hot)
    );
    assert!(
        epsilon > 0.0,
        "aluminium radiates nothing, so this checks nothing"
    );
    assert!(
        radiated(cold) <= top && top <= radiated(hot),
        "the top radiated {top} W, outside {}..{} W at ε {epsilon}",
        radiated(cold),
        radiated(hot)
    );
}

/// **A surface facing out of a face further in is not on the face.** Two slabs of one material, the
/// upper one on the grid's top and the lower one's top a cell and more below it: a film on `z-max`
/// is the upper slab's top, 8 by 8 mm, and not the lower one's, which faces the same way from a
/// cell that is not in the outer layer.
#[test]
fn a_step_inside_the_grid_is_not_on_its_face() {
    let tiers = |area_cm2: f64| {
        json!({
            "kind": "block",
            "name": "tiers",
            "surface": "cut",
            "cells": [4, 4, 4],
            "cell_mm": 2.0,
            "initial_c": 20.0,
            "parts": [
                { "stl": "lower.stl", "material": "aluminium" },
                { "stl": "upper.stl", "material": "aluminium" }
            ],
            "cooling": [
                { "face": "z-max", "ambient_c": 20.0,
                  "convection_w_per_m2_k": 10.0, "area_cm2": area_cm2 }
            ]
        })
    };
    let build = |block| World::build_with(scene(block), &Bricks);
    build(tiers(0.64)).expect("the upper slab's top is the face's film");
    let error = match build(tiers(1.28)) {
        Ok(_) => panic!("both slabs' tops were taken as the face"),
        Err(e) => e,
    };
    assert!(error.contains("measures 0.64"), "{error}");
}

/// `lower.stl` is `0..8 × 0..8 × 0..4` mm and `upper.stl` `0..8 × 0..8 × 6..8` mm.
struct Bricks;

impl pantometry_world::Parts for Bricks {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        match name {
            "lower.stl" => Ok(brick([0.0; 3], [8.0, 8.0, 4.0])),
            "upper.stl" => Ok(brick([0.0, 0.0, 6.0], [8.0, 8.0, 8.0])),
            _ => Err(format!("{name}: no such part")),
        }
    }
}

/// A closed, outward-wound box from `low` to `high` millimetres, as a binary STL.
fn brick(low: [f32; 3], high: [f32; 3]) -> Vec<u8> {
    let v = |i: usize| [0, 1, 2].map(|a| if i & (1 << a) == 0 { low[a] } else { high[a] });
    let mut out = vec![0u8; 80];
    out.extend(12u32.to_le_bytes());
    for q in [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ] {
        for t in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
            out.extend([0u8; 12]);
            for c in t {
                for x in v(c) {
                    out.extend(x.to_le_bytes());
                }
            }
            out.extend(0u16.to_le_bytes());
        }
    }
    out
}

/// **Refined, a cut block stays cut**: the battery's run at half the cell is the same scheme, or
/// its convergence compares two.
#[test]
fn a_cut_block_refines_to_a_cut_block() {
    let refined = scene(bracket()).refined().expect("refines");
    let written = serde_json::to_value(refined).unwrap();
    assert_eq!(written["domains"][0]["surface"], json!("cut"));
    assert_eq!(written["domains"][0]["cells"], json!([52, 52, 20]));
}

/// Half a second, because what is asked is whether the arrival is measured at all, and the battery
/// runs the block again at half the cell — eight times the nodes at a quarter of the step.
#[test]
fn verify_asks_a_cut_block_whether_it_arrived() {
    let battery =
        verify::verify_with(&lasting(bracket(), 0.5, 1), false, &files()).expect("verified");
    eprintln!(
        "arrival {:?}, unsettled {:?}",
        battery.base.arrival, battery.base.unsettled
    );
    assert!(
        battery.base.arrival.iter().any(|(d, _, _)| d == "bracket"),
        "the cut bracket's arrival was not measured"
    );
}

/// The bracket with `change` made to it, which must be refused with a message holding every one
/// of `says`.
fn refused(what: &str, change: impl FnOnce(&mut Value), says: &[&str]) {
    let mut block = bracket();
    change(&mut block);
    let error = match build(block) {
        Ok(_) => panic!("{what}: built"),
        Err(e) => e,
    };
    for s in says {
        assert!(error.contains(s), "{what}: {error:?} does not say {s:?}");
    }
}

#[test]
fn what_a_cut_block_cannot_honour_is_refused_by_name() {
    let cannot = "cannot be said of a cut block";
    refused(
        "no parts",
        |b| b["parts"] = json!([]),
        &["bracket", "`surface`", "states no `parts`"],
    );
    refused(
        "a region",
        |b| b["regions"] = json!([{ "material": "copper", "from": [0, 0, 0], "to": [2, 2, 2] }]),
        &["bracket", "`regions`", cannot],
    );
    refused(
        "a shape",
        |b| {
            b["shapes"] = json!([{ "shape": "sphere", "radius_mm": 2.0,
                                   "at_mm": [5.0, 5.0, 5.0], "material": "void" }])
        },
        &["bracket", "`shapes`", cannot],
    );
    refused(
        "a hot spot",
        |b| b["hot_spot"] = json!({ "at": [1, 1, 1], "above_k": 5.0 }),
        &["bracket", "`hot_spot`", cannot],
    );
    refused(
        "a joint",
        |b| b["contact"] = json!([{ "axis": "z", "at": 4, "w_per_m2_k": 1000.0 }]),
        &["bracket", "`contact`", cannot],
    );
    refused(
        "air",
        |b| b["air"] = json!({ "ambient_c": 20.0, "convection_w_per_m2_k": 8.0 }),
        &["bracket", "`air`", cannot],
    );
    refused(
        "a coolant",
        |b| {
            b["coolant"] = json!([{ "face": "x-min", "towards": "y-max", "material": "water",
                                    "inlet_c": 20.0, "flow_l_per_min": 0.1,
                                    "convection_w_per_m2_k": 900.0 }])
        },
        &["bracket", "`coolant`", cannot],
    );
    refused(
        "a mount under a film",
        |b| b["cooling"][1]["contact_w_per_m2_k"] = json!(5000.0),
        &["bracket/cooling[1]", "`contact_w_per_m2_k`", cannot],
    );
    refused(
        "the accelerator",
        |b| b["device"] = json!("gpu"),
        &["bracket", "`device`", cannot],
    );
    refused(
        "two materials",
        |b| {
            b["parts"]
                .as_array_mut()
                .unwrap()
                .push(json!({ "stl": "parts/l-bracket.stl", "material": "copper" }))
        },
        &[
            "bracket/parts[1]",
            "\"copper\"",
            "\"aluminium\"",
            "one material",
        ],
    );
    // The top's surface measures 16.500000000000142 cm²; 16.4 is the staircase's count of it.
    refused(
        "an area its surface does not measure",
        |b| b["cooling"][1]["area_cm2"] = json!(16.4),
        &["bracket/cooling[1]", "states 16.4 cm²", "measures 16.5000"],
    );
    // The bracket's underside is an L: nothing of it is under the far corner.
    refused(
        "a face cooled twice",
        |b| {
            b["cooling"]
                .as_array_mut()
                .unwrap()
                .push(json!({ "face": "z-max", "ambient_c": 30.0,
                              "convection_w_per_m2_k": 5.0, "area_cm2": 16.5 }))
        },
        &["bracket/cooling[2]", "already cooled by an earlier entry"],
    );
    refused(
        "a patch on no surface",
        |b| {
            b["cooling"][0]["from"] = json!([20, 20]);
            b["cooling"][0]["to"] = json!([25, 25]);
        },
        &[
            "bracket/cooling[0]",
            "would cool nothing",
            "under [20, 20]..[25, 25]",
        ],
    );
}

/// The key is not written for a staircase, so every scene written before it reads and writes back
/// the bytes it had.
#[test]
fn a_staircase_does_not_say_so() {
    let mut block = bracket();
    block.as_object_mut().unwrap().remove("surface");
    let written = serde_json::to_value(scene(block)).unwrap();
    assert!(
        written["domains"][0].get("surface").is_none(),
        "a staircase wrote {:?}",
        written["domains"][0]["surface"]
    );
    let written = serde_json::to_value(scene(bracket())).unwrap();
    assert_eq!(written["domains"][0]["surface"], json!("cut"));
}
