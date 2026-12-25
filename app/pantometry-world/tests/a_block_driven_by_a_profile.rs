//! A block's dissipation was the one source in a scene a load profile could not change.
//!
//! A die under a duty cycle is the case [`Scene::stages`] exists for, and a block's `dissipation`
//! is how a die is written: its watts in a box of cells, which is what sets the gradient between
//! the junction and the heatsink. A profile could turn a heater on the bus up and down and could
//! not turn the die itself off, so a power cycle had to be written as heat arriving everywhere at
//! once, which is the answer to a different question.

use pantometry_world::{Frame, Scene, World};

fn scene(json: &str) -> Scene {
    serde_json::from_str(json).expect("the test scene parses")
}

/// An insulated aluminium block, 3 x 2 x 2 cells of 10 mm, with one source over all of it, and
/// whatever else is asked for.
fn die(block: &str, stages: &str) -> String {
    format!(
        r#"{{
  "title": "a die switched on and off", "duration_s": 20.0, "frames": 20,
  "domains": [
    {{ "kind": "block", "name": "die", "cells": [3, 2, 2], "cell_mm": 10.0, "initial_c": 20.0,
      "dissipation": [ {{ "watts": 5.0, "from": [0, 0, 0], "to": [3, 2, 2] }} ]{block} }}
  ]{stages}
}}"#
    )
}

fn read(frame: &Frame, label: &str) -> f64 {
    frame
        .readings
        .iter()
        .find(|r| r.domain == "die" && r.label == label)
        .unwrap_or_else(|| panic!("no die/{label}"))
        .value
}

fn labels(frame: &Frame) -> Vec<String> {
    frame.readings.iter().map(|r| r.label.clone()).collect()
}

/// **What the block generated is the integral of its profile**, which has no discretisation in it.
///
/// 5 W declared until the first stage, then 0 W at 5 s, 20 W at 10 s and a sink of 4 W at 15 s:
/// 25, 25, 125 and 105 J at the frames that close each stage. A stage applied one step late shows
/// up as one step of the wrong power, 5 to 24 J, and a stage applied to nothing as the declared
/// 5 W running throughout, 100 J at the end.
///
/// **The labels are the same in every frame**, because a table takes its columns from the first:
/// the block switched off at 5 s reports `generated` throughout and holds it, rather than dropping
/// it and moving every later value a column early.
#[test]
fn a_staged_block_generates_the_integral_of_its_profile() {
    let text = die(
        "",
        r#","stages": { "die": [ { "at_s": 5.0, "watts": 0.0 },
                                { "at_s": 10.0, "watts": 20.0 },
                                { "at_s": 15.0, "watts": -4.0 } ] }"#,
    );
    let mut world = World::build(scene(&text)).expect("it builds");
    let frames = world.run().expect("it conserves");
    assert_eq!(frames.len(), 21);

    for (frame, want) in [
        (0usize, 0.0),
        (5, 25.0),
        (7, 25.0),
        (10, 25.0),
        (15, 125.0),
        (20, 105.0),
    ] {
        let got = read(&frames[frame], "generated");
        assert!(
            (got - want).abs() <= 1e-9 * want.max(1.0),
            "at frame {frame} ({} s) the die had generated {got} J and the profile says {want}",
            frame as f64
        );
    }
    let first = labels(&frames[0]);
    assert!(first.iter().any(|l| l == "generated"), "{first:?}");
    for (n, f) in frames.iter().enumerate() {
        assert_eq!(labels(f), first, "frame {n} reports different readings");
    }
}

/// **A stage at the start is the declared watts, to the bit**, over the box the entry names.
///
/// The integral above holds how much and when, and is blind to where: watts spread over the
/// whole block rather than its entry's box generate the same joules. Half the block is the box
/// here, so a stage spread anywhere else moves the peak. `Solid3D::set_dissipation` is the
/// builder's rules — the library holds a block given its watts before its first step to the
/// builder's bits — so the run declared at 20 W is what a stage of 20 W at 0 s has to be.
#[test]
fn a_stage_at_the_start_is_the_declared_watts_to_the_bit() {
    let half = |watts: f64, stages: &str| {
        format!(
            r#"{{
  "title": "half a block dissipating", "duration_s": 20.0, "frames": 20,
  "domains": [
    {{ "kind": "block", "name": "die", "cells": [4, 2, 2], "cell_mm": 10.0, "initial_c": 20.0,
      "dissipation": [ {{ "watts": {watts:?}, "from": [0, 0, 0], "to": [2, 2, 1] }} ] }}
  ]{stages}
}}"#
        )
    };
    let run = |text: String| -> Vec<Vec<u64>> {
        let mut world = World::build(scene(&text)).expect("it builds");
        world
            .run()
            .expect("it conserves")
            .iter()
            .map(|f| f.readings.iter().map(|r| r.value.to_bits()).collect())
            .collect()
    };
    let declared = run(half(20.0, ""));
    let staged = run(half(
        5.0,
        r#","stages": { "die": [ { "at_s": 0.0, "watts": 20.0 } ] }"#,
    ));
    assert_eq!(declared.len(), 21);
    assert_eq!(
        staged, declared,
        "a stage of 20 W at 0 s should read as the block declared at 20 W, every frame"
    );
}

/// **A stage drives the block it names, over that block's box.**
///
/// Two blocks of different grids, each with its own box, and a profile on the second only. The
/// box a stage spreads over is looked up by name; the first block's box starts where the second
/// block's grid ends, so taken for the second it would select none of its cells and the stage's
/// watts would be generated nowhere.
#[test]
fn a_stage_drives_the_block_it_names_over_its_own_box() {
    let text = r#"{
  "title": "two dies, one cycled", "duration_s": 20.0, "frames": 20,
  "domains": [
    { "kind": "block", "name": "steady", "cells": [4, 2, 2], "cell_mm": 10.0, "initial_c": 20.0,
      "dissipation": [ { "watts": 2.0, "from": [3, 0, 0], "to": [4, 2, 2] } ] },
    { "kind": "block", "name": "die", "cells": [3, 2, 2], "cell_mm": 10.0, "initial_c": 20.0,
      "dissipation": [ { "watts": 5.0, "from": [0, 0, 0], "to": [1, 2, 2] } ] }
  ],
  "stages": { "die": [ { "at_s": 10.0, "watts": 30.0 } ] }
}"#;
    let mut world = World::build(scene(text)).expect("it builds");
    let frames = world.run().expect("it conserves");
    let last = frames.last().expect("frames");
    let steady = last
        .readings
        .iter()
        .find(|r| r.domain == "steady" && r.label == "generated")
        .expect("the steady block reports what it generated")
        .value;
    let die = read(last, "generated");
    // 2 W for 20 s, untouched; 5 W for 10 s and 30 W for 10.
    assert!(
        (steady - 40.0).abs() <= 1e-9 * 40.0,
        "the unstaged block generated {steady} J"
    );
    assert!(
        (die - 350.0).abs() <= 1e-9 * 350.0,
        "the staged block generated {die} J"
    );
}

/// **The resolution sweep's finer scene follows the same profile.** `Scene::refined` doubles a
/// block's box and keeps its watts, and a stage reads the box off the scene the world was built
/// from, so what the die generates is the profile's integral at either grid.
#[test]
fn a_refined_scene_follows_the_same_profile() {
    let text = die(
        "",
        r#","stages": { "die": [ { "at_s": 5.0, "watts": 0.0 },
                                { "at_s": 10.0, "watts": 20.0 },
                                { "at_s": 15.0, "watts": -4.0 } ] }"#,
    );
    let finer = scene(&text).refined().expect("it refines");
    let mut world = World::build(finer).expect("the finer scene builds");
    let frames = world.run().expect("it conserves");
    let got = read(frames.last().expect("frames"), "generated");
    assert!(
        (got - 105.0).abs() <= 1e-9 * 105.0,
        "the finer die generated {got} J and the profile says 105"
    );
}

/// **A streamed run follows the block's profile too**, since it hangs off `World::advance`.
#[test]
fn a_streamed_block_follows_the_same_profile() {
    let text = die(
        "",
        r#","stages": { "die": [ { "at_s": 0.0, "watts": 12.0 }, { "at_s": 10.0, "watts": 0.0 } ] }"#,
    );
    let mut world = World::build(scene(&text)).expect("it builds");
    let steps = world.steps();
    let dt = pantometry::units::Time::from_si(20.0 / steps as f64);
    for _ in 0..steps {
        world.advance(dt).expect("it conserves");
    }
    let got = world
        .simulation()
        .domains()
        .flat_map(|d| d.readings())
        .find(|r| r.domain == "die" && r.label == "generated")
        .expect("the die reports what it generated")
        .value;
    assert!(
        (got - 120.0).abs() <= 1e-9 * 120.0,
        "12 W for 10 s is 120 J, and the streamed die generated {got}"
    );
}

/// Every block a stage cannot drive is refused by name, and none is a stage that does nothing.
///
/// - **No source**, for the watts to be generated in.
/// - **A source and a sink, or two that cancel**: a stage's watts are shared in the proportion the
///   sources declare, and of a total that cancels there is no share.
/// - **One of several declared at zero**: its share is none of whatever a stage sets.
/// - **On the accelerator**: the device copies a block's source once, when it is built, so a stage
///   would change a copy the device never reads.
/// - **Cut**: a cut block's source is fixed when it is cut.
/// - **Declared at zero**: a block reports `generated` from the first watts it is given, so one
///   declared off and staged on would gain a column mid-run.
#[test]
fn a_block_a_stage_cannot_drive_is_refused_by_name() {
    let on = r#","stages": { "die": [ { "at_s": 5.0, "watts": 1.0 } ] }"#;
    let two = |a: f64, b: f64| dice(&[(a, 0, 1), (b, 2, 3)], 3, on);
    let none = r#"{
  "title": "no source", "duration_s": 20.0, "frames": 20,
  "domains": [
    { "kind": "block", "name": "die", "cells": [3, 2, 2], "cell_mm": 10.0, "initial_c": 20.0 }
  ],
  "stages": { "die": [ { "at_s": 5.0, "watts": 1.0 } ] }
}"#;
    let zero = r#"{
  "title": "declared off", "duration_s": 20.0, "frames": 20,
  "domains": [
    { "kind": "block", "name": "die", "cells": [3, 2, 2], "cell_mm": 10.0, "initial_c": 20.0,
      "dissipation": [ { "watts": 0.0, "from": [0, 0, 0], "to": [3, 2, 2] } ] }
  ],
  "stages": { "die": [ { "at_s": 5.0, "watts": 1.0 } ] }
}"#;
    let cases: Vec<(String, &str)> = vec![
        (two(5.0, -3.0), "all of them are sources or all"),
        (two(5.0, -5.0), "all of them are sources or all"),
        (two(5.0, 0.0), "dissipation[1] declares 0 W"),
        (two(0.0, 5.0), "dissipation[0] declares 0 W"),
        (none.to_string(), "it has none"),
        (
            die(r#", "device": "gpu""#, on),
            "copies a block's source once",
        ),
        (die(r#", "surface": "cut""#, on), "fixed when it is cut"),
        (zero.to_string(), "declares 0 W"),
        (
            die(
                "",
                r#","stages": { "die": [ { "at_s": 5.0, "bar": 1.0 } ] }"#,
            ),
            "this kind's drive is \"watts\"",
        ),
    ];
    for (text, says) in cases {
        let why = scene(&text)
            .check_stages()
            .err()
            .unwrap_or_else(|| panic!("this should be refused: {text}"));
        assert!(why.contains("die"), "the refusal names no block: {why}");
        assert!(why.contains(says), "expected {says:?} in: {why}");
    }
}

/// An insulated block `cells` long with a source over each `(watts, from, to)` of its length.
fn dice(sources: &[(f64, usize, usize)], cells: usize, stages: &str) -> String {
    let list: Vec<String> = sources
        .iter()
        .map(|(w, a, b)| format!(r#"{{ "watts": {w:?}, "from": [{a}, 0, 0], "to": [{b}, 2, 2] }}"#))
        .collect();
    format!(
        r#"{{
  "title": "dice switched together", "duration_s": 20.0, "frames": 20,
  "domains": [
    {{ "kind": "block", "name": "die", "cells": [{cells}, 2, 2], "cell_mm": 10.0,
      "initial_c": 20.0, "dissipation": [ {} ] }}
  ]{stages}
}}"#,
        list.join(", ")
    )
}

/// Every reading of every frame, in bits.
fn bits(text: &str) -> Vec<Vec<u64>> {
    World::build(scene(text))
        .expect("it builds")
        .run()
        .expect("it conserves")
        .iter()
        .map(|f| f.readings.iter().map(|r| r.value.to_bits()).collect())
        .collect()
}

/// **Several sources share a stage's watts in the proportion the block declares.**
///
/// 10, 20 and 30 W staged at 0 s to 90 W is the block that declares 15, 30 and 45, to the bit:
/// the shares 1/6, 1/3 and 1/2 of 90 round to those three. Unequal, so that a stage split evenly,
/// or given to the first source alone, is another block.
#[test]
fn several_sources_share_a_stage_in_the_proportion_they_declare() {
    let to = r#","stages": { "die": [ { "at_s": 0.0, "watts": 90.0 } ] }"#;
    let staged = bits(&dice(&[(10.0, 0, 1), (20.0, 2, 3), (30.0, 4, 5)], 6, to));
    let declared = bits(&dice(&[(15.0, 0, 1), (30.0, 2, 3), (45.0, 4, 5)], 6, ""));
    assert_eq!(staged.len(), 21);
    assert_eq!(staged, declared);
}

/// **A stage of what the sources add up to is the block as declared, to the bit.** A third of
/// three at 14.6 W comes back as 14.600000000000001, and a die switched back on is not a different
/// die.
#[test]
fn a_stage_of_the_declared_total_is_the_block_as_declared() {
    let sources = [(14.6, 0, 1), (14.6, 2, 3), (14.6, 4, 5)];
    let total: f64 = sources.iter().map(|s| s.0).sum();
    assert_ne!(
        total * (14.6 / total),
        14.6,
        "these watts would not tell the two apart"
    );
    let on = format!(r#","stages": {{ "die": [ {{ "at_s": 0.0, "watts": {total:?} }} ] }}"#);
    assert_eq!(
        bits(&dice(&sources, 6, &on)),
        bits(&dice(&sources, 6, "")),
        "staged to its own total, the block runs at other watts"
    );
}

/// **All of them switch off and on again**, and what the block generated is the profile's integral
/// however many sources made it: 60 W for 5 s, none for 5, 30 W for 10 is 600 J.
#[test]
fn several_sources_switch_off_and_on_together() {
    let text = dice(
        &[(10.0, 0, 1), (20.0, 2, 3), (30.0, 4, 5)],
        6,
        r#","stages": { "die": [ { "at_s": 5.0, "watts": 0.0 },
                                { "at_s": 10.0, "watts": 30.0 } ] }"#,
    );
    let frames = World::build(scene(&text))
        .expect("it builds")
        .run()
        .expect("it conserves");
    for (frame, want) in [(5usize, 300.0), (10, 300.0), (20, 600.0)] {
        let got = read(&frames[frame], "generated");
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "at frame {frame} the dice had generated {got} J and the profile says {want}"
        );
    }
}

/// **Where two boxes overlap the later has the cell**, staged as declared: the stage writes the
/// entries in the order the scene does.
#[test]
fn a_stage_keeps_the_later_of_two_boxes_over_one_cell() {
    let to = r#","stages": { "die": [ { "at_s": 0.0, "watts": 120.0 } ] }"#;
    assert_eq!(
        bits(&dice(&[(20.0, 0, 4), (40.0, 2, 6)], 6, to)),
        bits(&dice(&[(40.0, 0, 4), (80.0, 2, 6)], 6, ""))
    );
}

/// **A heater still refuses watts below zero**, which a block's stage takes as a sink.
#[test]
fn below_zero_is_a_sink_for_a_block_and_refused_for_a_heater() {
    let heater = r#"{
  "title": "a heater turned below zero", "duration_s": 20.0, "frames": 20,
  "domains": [
    { "kind": "heater", "name": "element", "watts": 50.0, "reserve_j": 100000.0 },
    { "kind": "bar", "name": "bar", "length_mm": 50.0, "cells": 20, "area_mm2": 25.0,
      "initial_c": 20.0 }
  ],
  "stages": { "element": [ { "at_s": 5.0, "watts": -1.0 } ] }
}"#;
    let why = scene(heater)
        .check_stages()
        .expect_err("a heater below zero is refused");
    assert!(why.contains("a source takes nothing out"), "{why}");
    scene(&die(
        "",
        r#","stages": { "die": [ { "at_s": 5.0, "watts": -1.0 } ] }"#,
    ))
    .check_stages()
    .expect("a block below zero is a sink");
}
