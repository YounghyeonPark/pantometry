//! The `clumps` kind: what the file says is what tips and turns, and what it cannot mean is refused
//! by name.
//!
//! How a body flies, hits and stands is `pantometry-mechanics`' own to check. What is checked here
//! is the way from the file to it: where a body's balls land once it is turned, whose velocity and
//! spin it states, units, defaults, and which resistance is whose. Scene 48 has the physics of a
//! column falling over, in `scene.rs`.

use pantometry_world::{Frame, PanelData, Scene, World};

const G: f64 = 9.80665;

const FREE: &str = r#""environment": { "gravity_m_per_s2": 0.0 },"#;
const LUMP: &str = r#", { "kind": "lump", "name": "floor", "volume_cm3": 100, "thickness_mm": 10,
    "initial_c": 20, "ambient_c": 20, "area_cm2": 100 }"#;

/// A scene of one `clumps` domain, with whatever else is asked for beside it.
fn text(seconds: f64, stage: &str, clumps: &str, beside: &str) -> String {
    format!(
        r#"{{ "title": "clumps", "duration_s": {seconds}, "frames": 2, {stage}
  "domains": [ {{ "kind": "clumps", "name": "bodies", {clumps} }} {beside} ] }}"#
    )
}

fn build(json: &str) -> Result<World, String> {
    let scene: Scene = serde_json::from_str(json).map_err(|e| e.to_string())?;
    World::build(scene).map_err(|e| e.to_string())
}

fn frames(json: &str) -> Vec<Frame> {
    let mut world = build(json).unwrap_or_else(|e| panic!("{e}\n{json}"));
    world.run().unwrap_or_else(|e| panic!("{e}\n{json}"))
}

fn last(json: &str) -> Frame {
    frames(json).last().expect("a frame").clone()
}

fn places(frame: &Frame) -> (Vec<[f64; 3]>, Vec<f64>) {
    let panel = frame
        .panels
        .iter()
        .find(|p| p.name == "bodies")
        .expect("the bodies have a panel");
    match &panel.data {
        PanelData::Points {
            positions, radii, ..
        } => (positions.clone(), radii.clone()),
        other => panic!("they are bodies, got {other:?}"),
    }
}

fn reading(frame: &Frame, label: &str) -> f64 {
    frame
        .readings
        .iter()
        .find(|r| r.domain == "bodies" && r.label == label)
        .unwrap_or_else(|| panic!("no {label} in {:?}", frame.readings))
        .value
}

fn close(got: &[[f64; 3]], want: &[[f64; 3]], within: f64) {
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(want) {
        for i in 0..3 {
            assert!((g[i] - w[i]).abs() < within, "{got:?}\nand not {want:?}");
        }
    }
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

/// Every ball of the first body and then every ball of the next, each where the body's `at_m`, its
/// `turn` about that point and the ball's own `at_mm` put it, at the size it states or the
/// domain's.
#[test]
fn a_ball_is_where_its_body_puts_it() {
    let json = text(
        0.01,
        FREE,
        r#""radius_mm": 10, "mass_kg": 0.1, "clumps": [
             { "at_m": [1, 2, 3], "turn": { "axis": [0, 0, 5], "degrees": 90 },
               "balls": [ { "at_mm": [0, 0, 7] }, { "at_mm": [40, 0, 0], "radius_mm": 5 } ] },
             { "at_m": [-1, 0, 0], "balls": [ { "at_mm": [0, 30, 0] } ] } ],
           "restitution": 1, "friction": 0, "contact_step_ms": 1"#,
        "",
    );
    let (at, radii) = places(&frames(&json)[0]);
    // A quarter turn about z takes x to y.
    let want = [[1.0, 2.0, 3.007], [1.0, 2.04, 3.0], [-1.0, 0.03, 0.0]];
    close(&at, &want, 1e-15);
    assert_eq!(radii, [0.01, 0.005, 0.01]);
}

/// The velocity is the centre of mass's and the spin is about the scene's axes, whichever way the
/// body was turned. A dumb-bell of 1 and 3 parts turns about a point a quarter of the way along,
/// and that point goes in a straight line.
#[test]
fn a_velocity_is_the_middles_and_a_spin_is_about_the_scenes_axes() {
    // Written along z and turned to lie along x, so its own axes are not the scene's.
    let json = text(
        0.7,
        FREE,
        r#""radius_mm": 10, "mass_kg": 0.1, "clumps": [
             { "at_m": [0, 0, 0], "turn": { "axis": [0, 1, 0], "degrees": 90 },
               "velocity_m_per_s": [0.5, 0, 2], "spin_rad_per_s": [0, 0, 3],
               "balls": [ { "at_mm": [0, 0, 0], "mass_kg": 0.3 }, { "at_mm": [0, 0, 80] } ] } ],
           "restitution": 1, "friction": 0, "contact_step_ms": 1"#,
        "",
    );
    let (sin, cos) = (3.0f64 * 0.7).sin_cos();
    let mid = [0.02 + 0.35, 0.0, 1.4];
    let want = [(-0.02), 0.06].map(|d| [mid[0] + d * cos, mid[1] + d * sin, mid[2]]);
    close(&places(&last(&json)).0, &want, 1e-12);
}

/// It falls at the stage's gravity, and at Earth's where no stage is stated; and a skin spins on
/// less energy than its size and weight would say, which is `filled`.
#[test]
fn a_body_falls_at_the_gravity_of_the_stage_and_keeps_how_it_is_filled() {
    let of = |filled: &str| {
        format!(
            r#""radius_mm": 50, "mass_kg": 0.2, "clumps": [
                 {{ "at_m": [0, 0, 3], "spin_rad_per_s": [0, 10, 0],
                    "balls": [ {{ "at_mm": [0, 0, 0], "filled": "{filled}" }} ] }} ],
               "restitution": 1, "friction": 0, "contact_step_ms": 1"#
        )
    };
    for (stage, g) in [
        ("", G),
        (r#""environment": { "gravity_m_per_s2": 1.62 },"#, 1.62),
    ] {
        let z = places(&last(&text(0.5, stage, &of("solid"), ""))).0[0][2];
        let want = 3.0 - 0.5 * g * 0.25;
        assert!((z - want).abs() < 1e-12, "{z} against {want}");
    }
    for (filled, k) in [("solid", 0.4), ("shell", 2.0 / 3.0)] {
        let read = reading(
            &last(&text(0.5, FREE, &of(filled), "")),
            "mechanical energy",
        );
        let want = 0.5 * k * 0.2 * 0.05 * 0.05 * 100.0;
        assert!((read - want).abs() < 1e-14, "{filled}: {read} J and {want}");
    }
}

/// A wall's resistances are the wall's and the domain's are between two bodies, each in
/// millimetres. A ball rolling at 0.7 m/s stops after `7 v^2 r / 10 b g`; one spinning at 20 rad/s
/// slows by `5 s g / 2 r^2` a second, and one spinning on top of another gives it half.
#[test]
fn each_resistance_is_whose_the_file_says() {
    let of = |floor: &str, between: &str, bodies: &str, seconds: f64| {
        last(&text(
            seconds,
            "",
            &format!(
                r#""radius_mm": 50, "mass_kg": 0.2, "clumps": [ {bodies} ],
                   "restitution": 0, "friction": 1 {between},
                   "walls": [ {{ "normal": [0, 0, 1], "restitution": 0, "friction": 1 {floor} }} ],
                   "contact_step_ms": 1"#
            ),
            LUMP,
        ))
    };
    let one = r#""balls": [ { "at_mm": [0, 0, 50] } ]"#;
    let rolled = format!(
        r#"{{ "at_m": [0, 0, 0], "velocity_m_per_s": [0.7, 0, 0], "spin_rad_per_s": [0, 14, 0], {one} }}"#
    );
    let lever = r#", "rolling_resistance_mm": 2"#;
    let far = 0.7 * 0.49 * 0.05 / (0.002 * G);
    for (floor, between, want) in [(lever, "", far), ("", lever, 2.8), ("", "", 2.8)] {
        let gone = places(&of(floor, between, &rolled, 4.0)).0[0][0];
        assert!((gone - want).abs() < 1e-6, "{gone} m and not {want}");
    }

    let lever = r#", "spinning_resistance_mm": 1"#;
    let inertia = 0.4 * 0.2 * 0.05 * 0.05;
    let slower = 5.0 * 0.001 * G / (2.0 * 0.05 * 0.05);
    let still = 0.2 * G * 0.05;
    let spun = format!(r#"{{ "at_m": [0, 0, 0], "spin_rad_per_s": [0, 0, 20], {one} }}"#);
    let two = format!(
        r#"{{ "at_m": [0, 0, 0], {one} }},
           {{ "at_m": [0, 0, 0.1], "spin_rad_per_s": [0, 0, 20], {one} }}"#
    );
    let gained = slower.min(10.0);
    let shared = (20.0 - gained).powi(2) + gained.powi(2);
    for (floor, between, bodies, weight, squares) in [
        (lever, "", &spun, 1.0, (20.0 - slower).powi(2)),
        ("", lever, &spun, 1.0, 400.0),
        ("", lever, &two, 4.0, shared),
        ("", "", &two, 4.0, 400.0),
    ] {
        let read = reading(&of(floor, between, bodies, 1.0), "mechanical energy");
        let want = weight * still + 0.5 * inertia * squares;
        assert!((read - want).abs() < 1e-10, "{read} J and {want}");
    }
}

/// What `verify` makes finer is the contact step, and nothing else of the scene.
#[test]
fn a_contact_step_is_what_gets_finer() {
    let of = |step: f64| -> Scene {
        let json = text(
            1.0,
            "",
            &format!(
                r#""radius_mm": 10, "mass_kg": 1,
                   "clumps": [ {{ "at_m": [0, 0, 1], "balls": [ {{ "at_mm": [0, 0, 0] }} ] }} ],
                   "restitution": 1, "friction": 0, "contact_step_ms": {step}"#
            ),
            "",
        );
        serde_json::from_str(&json).expect("parses")
    };
    let json = |s: &Scene| serde_json::to_value(s).expect("serialises");
    let finer = of(2.0).refined().expect("it has a step");
    assert_eq!(json(&finer), json(&of(1.0)));
}

/// What a hit loses is heat, and it is given to whoever takes it. Two dumb-bells meet end on at
/// 2 m/s each way and stop dead.
#[test]
fn what_a_hit_loses_warms_the_lump() {
    let bell = r#""balls": [ { "at_mm": [0, 0, 0] }, { "at_mm": [30, 0, 0] } ]"#;
    let frame = last(&text(
        0.6,
        FREE,
        &format!(
            r#""radius_mm": 10, "mass_kg": 0.5, "clumps": [
                 {{ "at_m": [-0.5, 0, 0], "velocity_m_per_s": [2, 0, 0], {bell} }},
                 {{ "at_m": [0.5, 0, 0], "velocity_m_per_s": [-2, 0, 0], {bell} }} ],
               "restitution": 0, "friction": 0, "contact_step_ms": 1"#
        ),
        LUMP,
    ));
    assert_eq!(reading(&frame, "hits"), 1.0);
    assert!((reading(&frame, "dissipated") - 4.0).abs() < 1e-12);
    let took = frame
        .readings
        .iter()
        .find(|r| r.domain == "floor" && r.label == "absorbed")
        .expect("the lump reads what it took")
        .value;
    assert!((took - 4.0).abs() < 1e-12, "it took {took} J");
}

/// A dumb-bell coming down at 1 m/s with one end 10 um above the other. Its first end spins it onto
/// the second, which leaves it turning the other way; with contacts of 1e6 N/m, which sink by some
/// 200 um, the two share nearly all of one hit and it hardly turns.
#[test]
fn contacts_that_give_let_the_late_end_share_the_hit() {
    let of = |rest: &str| {
        let json = text(
            0.001,
            FREE,
            &format!(
                r#"{rest} "radius_mm": 10, "mass_kg": 0.05, "restitution": 1, "friction": 0,
                "clumps": [ {{ "at_m": [0, 0, 0.0101], "velocity_m_per_s": [0, 0, -1],
                    "balls": [ {{ "at_mm": [-50, 0, 0] }}, {{ "at_mm": [0, 0, 20] }},
                               {{ "at_mm": [50, 0, 0.01] }} ] }} ],
                "walls": [ {{ "normal": [0, 0, 1], "restitution": 1, "friction": 0 }} ],
                "contact_step_ms": 1"#
            ),
            "",
        );
        let all = frames(&json);
        let (a, b) = (places(&all[0]).0, places(all.last().unwrap()).0);
        // How much one end has gone up on the other.
        (b[0][2] - b[2][2]) - (a[0][2] - a[2][2])
    };
    let (hard, soft) = (of(""), of(r#""contact_stiffness_n_per_m": 1e6,"#));
    println!("{hard} m without and {soft} m with");
    assert!(hard < -5e-4, "{hard}");
    assert!(soft.abs() < hard.abs() / 20.0, "{soft} of {hard}");
}

/// Three steel balls in a row and touching, the first coming at 1 m/s. On round contacts the last has
/// 0.995 of it, where on springs it has 0.980, and one of them is at a wall for 70 us.
#[test]
fn a_modulus_in_the_file_is_hertzs() {
    let of = |rest: &str, step: f64| {
        text(
            0.001,
            FREE,
            &format!(
                r#"{rest} "radius_mm": 10, "mass_kg": 0.0327, "restitution": 1, "friction": 0,
                "clumps": [ {{ "at_m": [0, 0, 0], "velocity_m_per_s": [1, 0, 0],
                    "balls": [ {{ "at_mm": [0, 0, 0] }} ] }},
                    {{ "at_m": [0.02, 0, 0], "balls": [ {{ "at_mm": [0, 0, 0] }} ] }},
                    {{ "at_m": [0.04, 0, 0], "balls": [ {{ "at_mm": [0, 0, 0] }} ] }} ],
                "contact_step_ms": {step}"#
            ),
            "",
        )
    };
    let went = |rest: &str| {
        let all = frames(&of(rest, 1.0));
        places(all.last().unwrap()).0[2][0] - places(&all[0]).0[2][0]
    };
    let round = went(r#""contact_modulus_gpa": 110,"#);
    let sprung = went(r#""contact_stiffness_n_per_m": 1e7,"#);
    println!("the last went {round} m on round contacts and {sprung} m on springs");
    assert!((round - 0.99455e-3).abs() < 2e-7, "{round}");
    assert!((sprung - 0.98003e-3).abs() < 2e-7, "{sprung}");
    // The three are longer about it than one is on a wall, and by a modulus a thousand times less
    // `1000^(2/5)` longer, which is 1.5 ms or more.
    let soft = of(r#""contact_modulus_gpa": 0.11,"#, 1.0);
    let why = build(&soft).unwrap().run().unwrap_err().to_string();
    assert!(why.contains("lasts longer than the contact step"), "{why}");
}

/// What each is made of, as the file has it: the domain's for whatever does not say, and its own for a
/// body or a wall that does. A steel ball is on a steel wall for 69.5 us at 1 m/s, which Hertz has for
/// 206 GPa and 0.3. Of three in a row with the last of rubber, that one goes and the others stay; with
/// the first of rubber it comes back at a third of its speed.
#[test]
fn what_each_is_made_of_is_in_the_file() {
    let steel = r#""youngs_modulus_gpa": 206, "poisson_ratio": 0.3"#;
    let rubber = r#""youngs_modulus_gpa": 0.01, "poisson_ratio": 0.5"#;
    let on_wall = |body: &str, wall: &str, step: f64| {
        let json = text(
            0.02,
            FREE,
            &format!(
                r#"{steel}, "radius_mm": 10, "mass_kg": 0.0327, "restitution": 1, "friction": 0,
                "clumps": [ {{ "at_m": [0, 0, 0.0101], "velocity_m_per_s": [0, 0, -1] {body},
                    "balls": [ {{ "at_mm": [0, 0, 0] }} ] }} ],
                "walls": [ {{ "normal": [0, 0, 1], "restitution": 1, "friction": 0 {wall} }} ],
                "contact_step_ms": {step}"#
            ),
            "",
        );
        let ran = build(&json).unwrap_or_else(|w| panic!("{w}")).run();
        ran.map(|_| ()).map_err(|w| w.to_string())
    };
    let own = format!(", {rubber}");
    assert_eq!(on_wall("", "", 0.0702), Ok(()));
    // On either of them it is there for 2.6 ms.
    for (body, wall, step) in [("", "", 0.0688), (&own, "", 2.5), ("", &own, 2.5)] {
        let why = on_wall(body, wall, step).unwrap_err();
        assert!(why.contains("lasts longer than the contact step"), "{why}");
    }
    assert_eq!(on_wall(&own, "", 2.7), Ok(()));
    assert_eq!(on_wall("", &own, 2.7), Ok(()));

    let row = |soft: usize| {
        let body = |i: usize| {
            let (x, v) = (0.02 * i as f64, if i == 0 { 1 } else { 0 });
            let own = if i == soft { &own } else { "" };
            format!(
                r#"{{ "at_m": [{x}, 0, 0], "velocity_m_per_s": [{v}, 0, 0] {own},
                    "balls": [ {{ "at_mm": [0, 0, 0] }} ] }}"#
            )
        };
        let json = text(
            0.02,
            FREE,
            &format!(
                r#"{steel}, "radius_mm": 10, "mass_kg": 0.0327, "restitution": 1, "friction": 0,
                "clumps": [ {}, {}, {} ], "contact_step_ms": 10"#,
                body(0),
                body(1),
                body(2)
            ),
            "",
        );
        let all = frames(&json);
        let (was, now) = (places(&all[0]).0, places(all.last().unwrap()).0);
        [0, 1, 2].map(|i| (now[i][0] - was[i][0]) * 1e3)
    };
    let (last, first) = (row(2), row(0));
    println!("gone, mm: {last:?} with the last soft, {first:?} with the first");
    // In 20 ms. Steel on rubber is 8490 times softer than on steel, and the speeds are within a
    // thousandth of what they come to with no end to that.
    for (went, want) in [
        (last, [0.0, 0.0, 20.0]),
        (first, [-20.0 / 3.0, 40.0 / 3.0, 40.0 / 3.0]),
    ] {
        for (x, y) in went.iter().zip(want) {
            assert!((x - y).abs() < 1e-3 * 20.0, "{went:?}");
        }
    }
}

/// What each yields at, as the file has it. A 10 mm steel ball comes off a steel wall at 1 m/s with 0.714
/// of its speed where they yield at 1000 MPa and with 0.342 at 300, by Thornton's closed form, the
/// restitution multiplies that, and of two that touch the one that yields at less is the one that says.
/// A body or wall that states its own modulus is not of the domain's metal, and nothing dents it.
#[test]
fn what_each_yields_at_is_in_the_file() {
    let steel = r#""youngs_modulus_gpa": 206, "poisson_ratio": 0.3"#;
    let back = |all: &str, body: &str, wall: &str, e: f64| {
        let json = text(
            0.02,
            FREE,
            &format!(
                r#"{all} "radius_mm": 10, "mass_kg": 0.0327, "restitution": 1, "friction": 0,
                "clumps": [ {{ "at_m": [0, 0, 0.01], "velocity_m_per_s": [0, 0, -1] {body},
                    "balls": [ {{ "at_mm": [0, 0, 0] }} ] }} ],
                "walls": [ {{ "normal": [0, 0, 1], "restitution": {e}, "friction": 0 {wall} }} ],
                "contact_step_ms": 1"#
            ),
            LUMP,
        );
        let all = frames(&json);
        (places(all.last().unwrap()).0[0][2] - places(&all[0]).0[0][2]) / 0.02
    };
    let hard = format!(r#"{steel}, "yield_strength_mpa": 1000,"#);
    let (plain, own) = (format!("{steel},"), format!(", {steel}"));
    let soft = format!(r#", {steel}, "yield_strength_mpa": 300"#);
    for (all, body, wall, e, want) in [
        (&plain, "", "", 1.0, 1.0),
        (&hard, "", "", 1.0, 0.71427),
        (&hard, "", "", 0.8, 0.8 * 0.71427),
        (&hard, &soft, "", 1.0, 0.34202),
        (&hard, "", &soft, 1.0, 0.34202),
        (&plain, "", &soft, 1.0, 0.34202),
        (&hard, &own, "", 1.0, 0.71427),
        (&hard, &own, &own, 1.0, 1.0),
    ] {
        let went = back(all, body, wall, e);
        // The ball here is a thousandth heavier than the closed form's.
        assert!(
            (went - want).abs() < 3e-4,
            "{all} {body} {wall} {e}: {went}"
        );
    }
}

/// A ball that comes down midway on two side by side goes to one side of it, and to which is by the
/// order the file has them in. With contacts that give it comes straight back at 0.2 m/s.
#[test]
fn contacts_that_give_do_not_ask_which_was_written_first() {
    let of = |rest: &str, first: f64| {
        let json = text(
            0.001,
            FREE,
            &format!(
                r#"{rest} "radius_mm": 10, "mass_kg": 0.1, "restitution": 1, "friction": 0,
                "clumps": [ {{ "at_m": [0, 0, 0.03732051], "velocity_m_per_s": [0, 0, -1],
                    "balls": [ {{ "at_mm": [0, 0, 0] }} ] }},
                    {{ "at_m": [{first}, 0, 0.02], "balls": [ {{ "at_mm": [0, 0, 0] }} ] }},
                    {{ "at_m": [{}, 0, 0.02], "balls": [ {{ "at_mm": [0, 0, 0] }} ] }} ],
                "contact_step_ms": 1"#,
                -first
            ),
            "",
        );
        let all = frames(&json);
        let (a, b) = (places(&all[0]).0, places(all.last().unwrap()).0);
        [0, 2].map(|k| b[0][k] - a[0][k])
    };
    for first in [-0.01, 0.01] {
        let [hard, _] = of("", first);
        let [soft, up] = of(r#""contact_stiffness_n_per_m": 1e6,"#, first);
        println!("{hard} m aside without, {soft} with and {up} up");
        assert!(hard * first < -1e-6, "{hard} with {first} first");
        assert!(soft.abs() < 1e-8, "{soft}");
        assert!((up - 2e-4).abs() < 1e-6, "{up}");
    }
}

/// Everything the file can say that no body or wall can be, refused at the build and by name.
#[test]
fn what_cannot_be_is_refused_before_anything_runs() {
    let of = |rest: &str, clumps: &str, step: &str| {
        text(
            1.0,
            "",
            &format!(r#"{rest} "friction": 0, "clumps": [ {clumps} ], "contact_step_ms": {step}"#),
            "",
        )
    };
    let all = r#""radius_mm": 10, "mass_kg": 1, "restitution": 1,"#;
    let good = r#"{ "at_m": [9, 0, 1], "balls": [ { "at_mm": [0, 0, 0] } ] }"#;
    if let Err(why) = build(&of(all, good, "1")) {
        panic!("{why}");
    }
    refused(&of(all, "", "1"), &["`clumps` is empty"]);
    // The second body each time, so the index is the body's and not the list's first.
    let second = |body: &str| format!("{good}, {body}");
    refused(
        &of(all, &second(r#"{ "at_m": [0, 0, 1], "balls": [] }"#), "1"),
        &["body 1 has no balls"],
    );
    let lacks = r#"{ "at_m": [0, 0, 1], "balls": [
        { "at_mm": [0, 0, 0], "radius_mm": 1, "mass_kg": 1 },
        { "at_mm": [9, 0, 0], "radius_mm": 1, "mass_kg": 1 }, { "at_mm": [5, 0, 0] } ] }"#;
    let stated = r#"{ "at_m": [9, 0, 1], "balls": [
        { "at_mm": [0, 0, 0], "radius_mm": 1, "mass_kg": 1 } ] }"#;
    for (rest, key) in [
        (r#""mass_kg": 1, "restitution": 1,"#, "radius_mm"),
        (r#""radius_mm": 1, "restitution": 1,"#, "mass_kg"),
    ] {
        refused(
            &of(rest, &format!("{stated}, {lacks}"), "1"),
            &["ball 2 of body 1", key],
        );
    }
    for (turn, word) in [
        (r#"{ "axis": [0, 0, 0], "degrees": 5 }"#, "no direction"),
        (
            r#"{ "axis": [0, 0, 1], "degrees": 5, "about": 1 }"#,
            "about",
        ),
    ] {
        let body = format!(
            r#"{{ "at_m": [0, 0, 1], "turn": {turn}, "balls": [ {{ "at_mm": [0, 0, 0] }} ] }}"#
        );
        refused(&of(all, &second(&body), "1"), &[word]);
    }
    let body = r#"{ "at_m": [0, 0, 1], "turn": { "axis": [0, 0, 0], "degrees": 5 },
                    "balls": [ { "at_mm": [0, 0, 0] } ] }"#;
    refused(&of(all, &second(body), "1"), &["bodies: body 1", "turn"]);
    // Clamped, it would have run as 1.
    refused(
        &of(
            r#""radius_mm": 10, "mass_kg": 1, "restitution": 1.2,"#,
            good,
            "1",
        ),
        &["restitution", "between the bodies"],
    );
    let near = r#"{ "at_m": [9.019, 0, 1], "balls": [ { "at_mm": [0, 0, 0] } ] }"#;
    refused(&of(all, &second(near), "1"), &["overlapping"]);
    refused(&of(all, good, "0"), &["contact step"]);
    // Named in seconds, which is where the file's milliseconds are read.
    refused(&of(all, good, "-3"), &["contact step", "-0.003"]);
    let wall = |wall: &str| {
        let rest = format!(
            r#"{all} "walls": [ {{ "normal": [0, 0, 1], "restitution": 1, "friction": 0 }}, {wall} ],"#
        );
        of(&rest, good, "1")
    };
    refused(
        &wall(r#"{ "normal": [0, 0, 0], "restitution": 1, "friction": 0 }"#),
        &["wall 1", "nowhere"],
    );
    refused(
        &wall(r#"{ "normal": [1, 0, 0], "restitution": 1.2, "friction": 0 }"#),
        &["restitution", "wall 1"],
    );
    for kind in ["rolling", "spinning"] {
        let rest = format!(r#"{all} "{kind}_resistance_mm": -1,"#);
        refused(
            &of(&rest, good, "1"),
            &[kind, "between the bodies", "-0.001"],
        );
    }
    for k in ["0", "-1000"] {
        let rest = format!(r#"{all} "contact_stiffness_n_per_m": {k},"#);
        refused(&of(&rest, good, "1"), &["stiffness of a contact", k]);
    }
    for modulus in ["0", "-110"] {
        let rest = format!(r#"{all} "contact_modulus_gpa": {modulus},"#);
        refused(&of(&rest, good, "1"), &["modulus of a contact", modulus]);
    }
    let both = format!(r#"{all} "contact_stiffness_n_per_m": 1e6, "contact_modulus_gpa": 110,"#);
    refused(&of(&both, good, "1"), &["and not both"]);
    // What they are made of: half of it, on any of the three that can say; what nothing is; only some
    // of them; and a modulus of the contacts besides.
    let (e, v) = (r#""youngs_modulus_gpa": 206"#, r#""poisson_ratio": 0.3"#);
    let metal = |half: &str| good.replace("1], ", &format!("1], {half}, "));
    assert_ne!(metal(e), good);
    let slab = |made: &str| {
        format!(r#"{{ "normal": [1, 0, 0], "restitution": 1, "friction": 0, {made} }}"#)
    };
    for (half, rest) in [(e, "no `poisson_ratio`"), (v, "no `youngs_modulus_gpa`")] {
        refused(&of(&format!("{all} {half},"), good, "1"), &[rest]);
        refused(&of(all, &metal(half), "1"), &["body 0", rest]);
        refused(&wall(&slab(half)), &["wall 1", rest]);
    }
    let both = format!("{e}, {v}");
    refused(
        &of(all, &format!("{}, {}", stated, metal(&both)), "1"),
        &["body 1 says", "body 0 does not"],
    );
    refused(&wall(&slab(&both)), &["wall 1 says", "body 0 does not"]);
    let none = format!(r#"{all} "youngs_modulus_gpa": -206, {v},"#);
    refused(&of(&none, good, "1"), &["Young's modulus", "body 0"]);
    let none = format!(r#"{all} {e}, "poisson_ratio": 0.6,"#);
    refused(&of(&none, good, "1"), &["Poisson's ratio", "body 0"]);
    let y = r#""yield_strength_mpa": 300"#;
    let rest = "no `youngs_modulus_gpa`";
    refused(
        &of(&format!("{all} {y},"), good, "1"),
        &["`yield_strength_mpa`", rest],
    );
    refused(
        &of(&format!("{all} {both},"), &metal(y), "1"),
        &["body 0", rest],
    );
    refused(&wall(&slab(y)), &["wall 1", rest]);
    for none in ["0", "-300"] {
        let rest = format!(r#"{all} {both}, "yield_strength_mpa": {none},"#);
        refused(&of(&rest, good, "1"), &["yield strength", "body 0"]);
    }
    let twice = format!(r#"{all} {both}, "contact_modulus_gpa": 110,"#);
    refused(&of(&twice, good, "1"), &["one or the other"]);
    // A key nobody reads would be a body that ran without it, and there is no default for the step.
    refused(
        &of(
            all,
            r#"{ "at_m": [0, 0, 1], "balls": [ { "at_m": [0, 0, 0] } ] }"#,
            "1",
        ),
        &["at_m"],
    );
    refused(
        &text(
            1.0,
            "",
            &format!(r#"{all} "friction": 0, "clumps": [ {good} ]"#),
            "",
        ),
        &["contact_step_ms"],
    );
}
