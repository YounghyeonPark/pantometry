//! The `balls` kind: what the file says is what is hit, and what it cannot mean is refused by name.
//!
//! The physics of a hit and of a lasting contact is `pantometry-mechanics`' own to check. What is
//! checked here is the way from the file to it: units, defaults, the stage's gravity, a wall's
//! plane, and that the panel carries the sizes.

use pantometry_world::{Frame, PanelData, Scene, World};

const G: f64 = 9.80665;

/// A scene of one `balls` domain, with whatever else is asked for beside it.
fn text(seconds: f64, stage: &str, balls: &str, beside: &str) -> String {
    format!(
        r#"{{ "title": "balls", "duration_s": {seconds}, "frames": 2, {stage}
  "domains": [ {{ "kind": "balls", "name": "balls", {balls} }} {beside} ] }}"#
    )
}

fn build(json: &str) -> Result<World, String> {
    let scene: Scene = serde_json::from_str(json).map_err(|e| e.to_string())?;
    World::build(scene).map_err(|e| e.to_string())
}

fn last(json: &str) -> Frame {
    let mut world = build(json).unwrap_or_else(|e| panic!("{e}\n{json}"));
    let frames = world.run().unwrap_or_else(|e| panic!("{e}\n{json}"));
    frames.last().expect("a frame").clone()
}

fn places(frame: &Frame) -> (Vec<[f64; 3]>, Vec<f64>) {
    let panel = frame
        .panels
        .iter()
        .find(|p| p.name == "balls")
        .expect("the balls have a panel");
    match &panel.data {
        PanelData::Points {
            positions, radii, ..
        } => (positions.clone(), radii.clone()),
        other => panic!("balls are bodies, got {other:?}"),
    }
}

fn reading(frame: &Frame, label: &str) -> f64 {
    frame
        .readings
        .iter()
        .find(|r| r.domain == "balls" && r.label == label)
        .unwrap_or_else(|| panic!("no {label} in {:?}", frame.readings))
        .value
}

fn refused(json: &str, words: &[&str]) {
    let why = match build(json) {
        Ok(_) => panic!("it built:\n{json}"),
        Err(why) => why,
    };
    for word in words {
        assert!(why.contains(word), "{why:?} does not say {word:?}");
    }
}

/// A ball let go falls `g t²/2`, at the stage's gravity, and at Earth's where no stage is stated.
#[test]
fn a_ball_falls_at_the_gravity_of_the_stage() {
    let one = r#""radius_mm": 10, "mass_kg": 0.1, "balls": [ { "at_m": [1, 2, 3] } ],
        "restitution": 1, "friction": 0"#;
    for (stage, g) in [
        ("", G),
        (r#""environment": { "gravity_m_per_s2": 1.62 },"#, 1.62),
        (r#""environment": { "gravity_m_per_s2": 0.0 },"#, 0.0),
    ] {
        let (at, radii) = places(&last(&text(0.5, stage, one, "")));
        let want = 3.0 - 0.5 * g * 0.25;
        assert!(
            (at[0][2] - want).abs() < 1e-13,
            "{} against {want}",
            at[0][2]
        );
        assert_eq!((at[0][0], at[0][1]), (1.0, 2.0));
        assert_eq!(radii, [0.01]);
    }
}

/// A light ball and a heavy one, each with its own size and mass over the domain's: they meet
/// when their surfaces do, and part at the speeds momentum and energy leave.
#[test]
fn a_ball_keeps_the_size_and_mass_it_states_for_itself() {
    let json = text(
        1.0,
        r#""environment": { "gravity_m_per_s2": 0.0 },"#,
        r#""radius_mm": 10, "mass_kg": 0.1,
           "balls": [ { "at_m": [0, 0, 0], "velocity_m_per_s": [2, 0, 0] },
                      { "at_m": [1.04, 0, 0], "radius_mm": 30, "mass_kg": 0.3 } ],
           "restitution": 1, "friction": 0"#,
        "",
    );
    let frame = last(&json);
    let (at, radii) = places(&frame);
    assert_eq!(radii, [0.01, 0.03]);
    // They touch after 1.04 − 0.04 = 1 m, at half a second; then −2 (m₂ − m₁)/(m₁ + m₂) and
    // 2 · 2 m₁/(m₁ + m₂) for half a second more, which is one metre a second each way.
    assert!((at[0][0] - 0.5).abs() < 1e-13, "{at:?}");
    assert!((at[1][0] - 1.54).abs() < 1e-13, "{at:?}");
    assert_eq!(reading(&frame, "hits"), 1.0);
    assert!((reading(&frame, "mechanical energy") - 0.2).abs() < 1e-14);
}

/// Down a slope of three in four without slipping, from rest: `g sin θ t² / 2 (1 + k)`, with `k`
/// 2/5 for a solid ball and 2/3 for a skin. The wall's normal is written `[3, 0, 4]`, five long.
#[test]
fn a_solid_ball_and_a_hollow_one_roll_down_a_slope() {
    // Centres a radius off the plane, along its normal of (0.6, 0, 0.8).
    let json = text(
        0.5,
        "",
        r#""radius_mm": 50, "mass_kg": 0.2,
           "balls": [ { "at_m": [0.03, 0, 0.04] },
                      { "at_m": [0.03, 1, 0.04], "filled": "shell" } ],
           "restitution": 0, "friction": 0.5,
           "walls": [ { "normal": [3, 0, 4], "restitution": 0, "friction": 0.5 } ],
           "contact_step_ms": 1"#,
        r#", { "kind": "lump", "name": "slope", "volume_cm3": 100, "thickness_mm": 10,
             "initial_c": 20, "ambient_c": 20, "area_cm2": 100 }"#,
    );
    let (at, _) = places(&last(&json));
    for (i, k) in [(0, 0.4), (1, 2.0 / 3.0)] {
        let run = G * 0.6 * 0.25 / (2.0 * (1.0 + k));
        let gone = [at[i][0] - 0.03, at[i][2] - 0.04];
        let along = (gone[0] * gone[0] + gone[1] * gone[1]).sqrt();
        assert!(
            (along - run).abs() < 1e-9,
            "ball {i}: {along} against {run}"
        );
        assert!(gone[0] > 0.0 && gone[1] < 0.0, "ball {i} went {gone:?}");
    }
}

/// A ball set down spinning rubs until it rolls, and rolls away at `2/7` of the speed its surface
/// had: `spin_rad_per_s` is radians, about the axis it says, and the right way round.
#[test]
fn a_ball_set_down_spinning_rolls_away() {
    let json = text(
        0.5,
        "",
        r#""radius_mm": 50, "mass_kg": 0.2,
           "balls": [ { "at_m": [0, 0, 0.05], "spin_rad_per_s": [0, 10, 0] } ],
           "restitution": 0, "friction": 0,
           "walls": [ { "normal": [0, 0, 1], "restitution": 0, "friction": 0.5 } ],
           "contact_step_ms": 1"#,
        r#", { "kind": "lump", "name": "floor", "volume_cm3": 100, "thickness_mm": 10,
             "initial_c": 20, "ambient_c": 20, "area_cm2": 100 }"#,
    );
    let frame = last(&json);
    let (at, _) = places(&frame);
    // The floor pushes it at `mu g` until it goes at `v`, and then lets it be.
    let v = 2.0 / 7.0 * 10.0 * 0.05;
    let want = v * (0.5 - v / (2.0 * 0.5 * G));
    // It stops sliding part way through a contact step, which the step takes in a straight line: a
    // chord of a parabola, so `mu g h^2 / 8` at worst.
    let chord = 0.5 * G * 1e-3 * 1e-3 / 8.0;
    assert!((at[0][0] - want).abs() < chord, "{} and {want}", at[0][0]);
    assert!(at[0][1].abs() < 1e-12, "it went sideways: {at:?}");
    // Rolling, it has 7/10 m v^2, of the m (w r)^2 / 5 it was set down with.
    let kept = 0.7 * 0.2 * v * v;
    let read = reading(&frame, "mechanical energy") - 0.2 * G * 0.05;
    assert!((read - kept).abs() < 1e-9, "{read} J and {kept}");
}

/// A wall's `rolling_resistance_mm` is the wall's and the domain's is between two balls, each in
/// millimetres. Set rolling along a floor at 0.7 m/s a ball stops after `7 v^2 r / 10 b g`, and
/// one lying on a great ball, `b / r` from its top, stays there.
#[test]
fn a_rolling_resistance_stops_a_ball_where_it_says() {
    let of = |floor: &str, between: &str, balls: &str| {
        let json = text(
            4.0,
            "",
            &format!(
                r#""radius_mm": 50, "mass_kg": 0.2, "balls": [ {balls} ],
                   "restitution": 0, "friction": 1 {between},
                   "walls": [ {{ "normal": [0, 0, 1], "restitution": 0, "friction": 1 {floor} }} ],
                   "contact_step_ms": 1"#
            ),
            r#", { "kind": "lump", "name": "floor", "volume_cm3": 100, "thickness_mm": 10,
                 "initial_c": 20, "ambient_c": 20, "area_cm2": 100 }"#,
        );
        places(&last(&json)).0
    };
    let rolled = r#"{ "at_m": [0, 0, 0.05], "velocity_m_per_s": [0.7, 0, 0],
                      "spin_rad_per_s": [0, 14, 0] }"#;
    let far = 0.7 * 0.49 * 0.05 / (0.002 * G);
    let lever = r#", "rolling_resistance_mm": 2"#;
    let stopped = of(lever, "", rolled)[0][0];
    assert!((stopped - far).abs() < 1e-6, "{stopped} m and not {far}");
    // The other one is not the floor's, and with neither it is still rolling.
    for (floor, between) in [("", lever), ("", "")] {
        let gone = of(floor, between, rolled)[0][0];
        assert!((gone - 2.8).abs() < 1e-9, "{gone} m");
    }

    // On the shoulder of a great ball, 0.03 from straight up: held to a tangent of 0.04.
    let (sin, cos) = (0.03, (1.0f64 - 0.03 * 0.03).sqrt());
    let pair = format!(
        r#"{{ "at_m": [0, 0, 0.2], "radius_mm": 200, "mass_kg": 1e6 }},
           {{ "at_m": [{}, 0, {}] }}"#,
        0.25 * sin,
        0.2 + 0.25 * cos
    );
    let held = of("", lever, &pair)[1];
    assert!((held[0] - 0.25 * sin).abs() < 1e-6, "it left: {held:?}");
    let fell = of(lever, "", &pair)[1];
    assert!(fell[2] < 0.3, "it stayed: {fell:?}");
}

/// A wall's `spinning_resistance_mm` is the wall's and the domain's is between two balls, each in
/// millimetres. A ball spinning at 20 rad/s slows by `5 s g / 2 r^2` a second, and the energy it
/// has left says how fast it still turns. One on top of another is slowed by the other instead.
#[test]
fn a_spinning_resistance_slows_a_ball_as_it_says() {
    let of = |floor: &str, between: &str, balls: &str| {
        let json = text(
            1.0,
            "",
            &format!(
                r#""radius_mm": 50, "mass_kg": 0.2, "balls": [ {balls} ],
                   "restitution": 0, "friction": 1 {between},
                   "walls": [ {{ "normal": [0, 0, 1], "restitution": 0, "friction": 1 {floor} }} ],
                   "contact_step_ms": 1"#
            ),
            r#", { "kind": "lump", "name": "floor", "volume_cm3": 100, "thickness_mm": 10,
                 "initial_c": 20, "ambient_c": 20, "area_cm2": 100 }"#,
        );
        reading(&last(&json), "mechanical energy")
    };
    let inertia = 0.4 * 0.2 * 0.05 * 0.05;
    let lever = r#", "spinning_resistance_mm": 1"#;
    let one = r#"{ "at_m": [0, 0, 0.05], "spin_rad_per_s": [0, 0, 20] }"#;
    let slower = 5.0 * 0.001 * G / (2.0 * 0.05 * 0.05);
    let rests = 0.2 * G * 0.05;
    for (floor, between, left) in [
        (lever, "", 20.0 - slower),
        ("", lever, 20.0),
        ("", "", 20.0),
    ] {
        let read = of(floor, between, one) - rests;
        let want = 0.5 * inertia * left * left;
        assert!((read - want).abs() < 1e-12, "{read} J and {want}");
    }

    // The lower one turns the other way as fast as the upper slows.
    let two = format!(
        r#"{{ "at_m": [0, 0, 0.05] }}, {{ "at_m": [0, 0, 0.15], {} }}"#,
        r#""spin_rad_per_s": [0, 0, 20]"#
    );
    let rests = 4.0 * rests;
    let gained = slower.min(10.0);
    let shared = (20.0 - gained).powi(2) + gained.powi(2);
    for (floor, between, squares) in [("", lever, shared), ("", "", 400.0)] {
        let read = of(floor, between, &two) - rests;
        let want = 0.5 * inertia * squares;
        assert!((read - want).abs() < 1e-11, "{read} J and {want}");
    }
}

/// What `verify` makes finer is the contact step, and nothing else of the scene. Balls that only
/// hit are exact, and have nothing to make finer.
#[test]
fn a_contact_step_is_what_gets_finer() {
    let of = |step: &str| -> Scene {
        let json = text(
            1.0,
            "",
            &format!(
                r#""radius_mm": 10, "mass_kg": 1, "balls": [ {{ "at_m": [0, 0, 1] }} ],
                   "restitution": 1, "friction": 0 {step}"#
            ),
            "",
        );
        serde_json::from_str(&json).expect("parses")
    };
    let json = |s: &Scene| serde_json::to_value(s).expect("serialises");
    let finer = of(r#", "contact_step_ms": 2"#)
        .refined()
        .expect("it has a step");
    assert_eq!(json(&finer), json(&of(r#", "contact_step_ms": 1"#)));
    let why = of("").refined().expect_err("there is no step to halve");
    assert!(why.contains("nothing in this scene"), "{why}");
}

/// A wall is where `through_m` says, whatever point of it that is and however long the normal is.
#[test]
fn a_wall_is_the_plane_through_its_point() {
    let at = |wall: &str| {
        let json = text(
            1.0,
            r#""environment": { "gravity_m_per_s2": 0.0 },"#,
            &format!(
                r#""radius_mm": 100, "mass_kg": 1,
                   "balls": [ {{ "at_m": [0, 0, 0], "velocity_m_per_s": [2, 0, 0] }} ],
                   "restitution": 1, "friction": 0,
                   "walls": [ {{ {wall}, "restitution": 1, "friction": 0 }} ]"#
            ),
            "",
        );
        places(&last(&json)).0[0][0]
    };
    // A wall at 1.1 m stops the surface after one metre, half way through, and it comes all the
    // way back.
    for wall in [
        r#""through_m": [1.1, 0, 0], "normal": [-1, 0, 0]"#,
        r#""through_m": [1.1, 7, -3], "normal": [-250, 0, 0]"#,
    ] {
        assert!(at(wall).abs() < 1e-13, "{}", at(wall));
    }
}

/// What the hits lose is heat, and it is given to whoever takes it: the energy that went from the
/// balls is the energy that arrived.
#[test]
fn what_a_hit_loses_warms_the_lump() {
    let balls = r#""radius_mm": 10, "mass_kg": 0.5,
        "balls": [ { "at_m": [-0.5, 0, 0], "velocity_m_per_s": [2, 0, 0] },
                   { "at_m": [0.5, 0, 0], "velocity_m_per_s": [-2, 0, 0] } ],
        "restitution": 0, "friction": 0"#;
    let free = r#""environment": { "gravity_m_per_s2": 0.0 },"#;
    let lump = r#", { "kind": "lump", "name": "room", "volume_cm3": 1, "thickness_mm": 1,
        "initial_c": 20, "ambient_c": 20, "area_cm2": 1 }"#;
    let frame = last(&text(0.6, free, balls, lump));
    assert!((reading(&frame, "dissipated") - 2.0).abs() < 1e-14);
    assert!(reading(&frame, "mechanical energy").abs() < 1e-14);
    let warm = frame
        .readings
        .iter()
        .find(|r| r.domain == "room" && r.unit == "C")
        .expect("the lump reads a temperature");
    assert!(warm.value > 20.0, "it stayed at {}", warm.value);
}

/// Everything the file can say that no ball or wall can be, refused at the build and by name.
#[test]
fn what_cannot_be_is_refused_before_anything_runs() {
    let of = |balls: &str| text(1.0, "", balls, "");
    let hit = r#""restitution": 1, "friction": 0"#;
    let floor = |normal: &str, e: &str| {
        of(&format!(
            r#""radius_mm": 10, "mass_kg": 1, "balls": [ {{ "at_m": [0, 0, 1] }} ], {hit},
               "walls": [ {{ "normal": [0, 0, 1], "restitution": 1, "friction": 0 }},
                          {{ "normal": {normal}, "restitution": {e}, "friction": 0 }} ]"#
        ))
    };
    refused(
        &of(&format!(
            r#""radius_mm": 10, "mass_kg": 1, "balls": [], {hit}"#
        )),
        &["balls", "empty"],
    );
    // The second ball is the one without, so the index is the ball's and not the list's first.
    refused(
        &of(&format!(
            r#""mass_kg": 1, "balls": [ {{ "at_m": [0, 0, 0], "radius_mm": 1 }},
                                        {{ "at_m": [1, 0, 0] }} ], {hit}"#
        )),
        &["ball 1", "radius_mm"],
    );
    refused(
        &of(&format!(
            r#""radius_mm": 1, "balls": [ {{ "at_m": [0, 0, 0], "mass_kg": 1 }},
                                          {{ "at_m": [1, 0, 0] }} ], {hit}"#
        )),
        &["ball 1", "mass_kg"],
    );
    refused(&floor("[0, 0, 0]", "1"), &["wall 1", "normal", "nowhere"]);
    refused(&floor("[0, 0, 1]", "1.2"), &["restitution", "wall 1"]);
    refused(
        &of(
            r#""radius_mm": 10, "mass_kg": 1, "balls": [ { "at_m": [0, 0, 0] } ],
               "restitution": 1.2, "friction": 0"#,
        ),
        &["restitution", "between the balls"],
    );
    refused(
        &of(&format!(
            r#""radius_mm": 10, "mass_kg": 1,
               "balls": [ {{ "at_m": [0, 0, 0] }}, {{ "at_m": [0.019, 0, 0] }} ], {hit}"#
        )),
        &["balls 0 and 1", "overlapping"],
    );
    refused(
        &of(&format!(
            r#""radius_mm": 10, "mass_kg": 1, "balls": [ {{ "at_m": [0, 0, 0] }} ], {hit},
               "contact_step_ms": 0"#
        )),
        &["contact step"],
    );
    // A resistance to rolling or spinning is for a contact that lasts, and nothing here lets one.
    let rolls = |ball: &str, wall: &str, step: &str| {
        of(&format!(
            r#""radius_mm": 10, "mass_kg": 1, "balls": [ {{ "at_m": [0, 0, 1] }} ], {hit} {ball},
               "walls": [ {{ "normal": [0, 0, 1], "restitution": 1, "friction": 0 }},
                          {{ "normal": [1, 0, 0], "through_m": [-1, 0, 0], "restitution": 1,
                             "friction": 0 {wall} }} ] {step}"#
        ))
    };
    let step = r#", "contact_step_ms": 1"#;
    // A hit takes no time here with a step or without, so what a wall is made of would go unread.
    let steel = r#", "youngs_modulus_gpa": 206, "poisson_ratio": 0.3"#;
    for step in ["", step] {
        refused(
            &rolls("", steel, step),
            &["wall 1", "made of", "takes no time"],
        );
    }
    for kind in ["rolling", "spinning"] {
        let some = &format!(r#", "{kind}_resistance_mm": 1"#);
        let less = &format!(r#", "{kind}_resistance_mm": -1"#);
        let named = &format!("the {kind} resistance");
        refused(&rolls("", some, ""), &[named, "wall 1", "contact step"]);
        refused(
            &rolls(some, "", ""),
            &[named, "between the balls", "contact step"],
        );
        refused(&rolls("", less, step), &[named, "wall 1", "-0.001"]);
        refused(
            &rolls(less, "", step),
            &[named, "between the balls", "-0.001"],
        );
        for (ball, wall) in [("", some.as_str()), (some, "")] {
            if let Err(why) = build(&rolls(ball, wall, step)) {
                panic!("{why}");
            }
        }
    }
    // A key nobody reads would be a ball that ran without it.
    refused(
        &of(&format!(
            r#""radius_mm": 10, "mass_kg": 1, "balls": [ {{ "at_m": [0, 0, 0], "speed": 3 }} ],
               {hit}"#
        )),
        &["speed"],
    );
}
