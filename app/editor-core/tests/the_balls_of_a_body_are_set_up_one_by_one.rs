//! **A body made of balls is put together from the tree, and seen before it runs.**
//!
//! Its balls had no rows of their own: a body's form listed every coordinate of every ball, and
//! nothing could add one or take one out but the text. And nothing drew them until a run had.
//!
//! What a new ball must do is a fact about spheres and not about the code that places it: its
//! centre is the sum of two radii from the one it was put beside, and nearer than that sum to
//! none. Where a ball starts is held against the run's own first frame.

#![cfg(not(target_family = "wasm"))]

use editor_core::{form, model, Checked};
use pantometry_world::Scene;

fn scenes() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("editor-core has a parent")
        .join("pantometry-world/scenes")
}

fn shipped(number: &str) -> String {
    let path = std::fs::read_dir(scenes())
        .expect("the scenes directory reads")
        .map(|e| e.expect("an entry").path())
        .find(|p| {
            p.file_name()
                .is_some_and(|n| n.to_string_lossy().starts_with(number))
        })
        .unwrap_or_else(|| panic!("no scene {number}"));
    std::fs::read_to_string(path).expect("a scene reads")
}

/// One body per string of balls, each turned and off the origin, in a domain of 20 mm balls.
fn bodies(balls: &[&str]) -> String {
    let all: Vec<String> = balls
        .iter()
        .enumerate()
        .map(|(i, b)| {
            format!(
                r#"{{ "at_m": [{i}.0, 0.5, 1.0], "turn": {{ "axis": [1, 2, 3], "degrees": 40 }},
          "balls": [{b}] }}"#
            )
        })
        .collect();
    format!(
        r#"{{ "title": "t", "duration_s": 0.001, "frames": 1,
  "poses": {{ "b": {{ "at_m": [0.1, -0.2, 0.3], "turn": {{ "axis": [0, 0, 1], "degrees": 30 }} }} }},
  "domains": [
    {{ "kind": "clumps", "name": "b", "radius_mm": 20.0, "mass_kg": 0.1,
      "clumps": [
        {} ],
      "restitution": 1.0, "friction": 0.0, "contact_step_ms": 1.0 }} ] }}"#,
        all.join(",\n        ")
    )
}

/// The balls of body `i` of the scene's first `clumps` domain: centre and radius, both in mm, read
/// from the JSON here.
fn balls(text: &str, i: usize) -> Vec<([f64; 3], f64)> {
    let root: serde_json::Value = serde_json::from_str(text).expect("JSON");
    let d = root["domains"]
        .as_array()
        .expect("domains")
        .iter()
        .find(|d| d["kind"] == "clumps")
        .expect("a clumps domain");
    d["clumps"][i]["balls"]
        .as_array()
        .expect("balls")
        .iter()
        .map(|b| {
            let at = std::array::from_fn(|k| b["at_mm"][k].as_f64().expect("a number"));
            let own = b.get("radius_mm").or_else(|| d.get("radius_mm"));
            (at, own.and_then(|r| r.as_f64()).expect("a radius"))
        })
        .collect()
}

fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

/// Ball `new` of `all` touches ball `beside` and lies in no other.
fn touches_and_is_clear(all: &[([f64; 3], f64)], new: usize, beside: usize, what: &str) {
    let (at, r) = all[new];
    let (from, s) = all[beside];
    assert_eq!(r, s, "{what}: a copy is the size of what it copies");
    // The place is written to nine figures of the ball's diameter.
    let slack = 1e-8 * (r + s);
    assert!(
        (apart(at, from) - (r + s)).abs() <= slack,
        "{what}: {at:?} is {} from {from:?}, and touching is {}",
        apart(at, from),
        r + s
    );
    for (k, (c, q)) in all.iter().enumerate() {
        assert!(
            k == new || apart(at, *c) >= r + q - slack,
            "{what}: the new ball at {at:?} lies in ball {k} at {c:?}"
        );
    }
}

/// **A ball added or copied touches the one it is put beside, lies in no other, and comes out
/// leaving the file as it was**, for every ball of scene 48 and for bodies written to be awkward:
/// one ball alone, a slanted row, three sizes, balls of a micron.
#[test]
fn a_new_ball_touches_its_neighbour_and_no_other() {
    let awkward = bodies(&[
        r#" { "at_mm": [0, 0, 0] } "#,
        r#" { "at_mm": [0, 0, 0] }, { "at_mm": [24, 32, 0] } "#,
        r#" { "at_mm": [0, 0, 0], "radius_mm": 5 }, { "at_mm": [1, 2, 3], "radius_mm": 7.5 },
            { "at_mm": [-30, 2, 3] } "#,
        r#" { "at_mm": [0, 0, 0], "radius_mm": 0.001 }, { "at_mm": [0.001, 0.001, 0], "radius_mm": 0.001 } "#,
    ]);
    let mut made = 0;
    for (text, domain, count) in [(shipped("48-"), "columns", 3), (awkward, "b", 4)] {
        for i in 0..count {
            let key = format!("clumps/{i}/balls");
            let n = balls(&text, i).len();
            let mut changed = vec![(
                editor_core::add_entry(&text, domain, &key).expect("adds"),
                n,
                n - 1,
            )];
            for j in 0..n {
                let copy = editor_core::duplicate_entry(&text, domain, &key, j).expect("copies");
                changed.push((copy, j + 1, j));
            }
            for (after, new, beside) in changed {
                let what = format!("{domain} {key} beside {beside}");
                let all = balls(&after, i);
                assert_eq!(all.len(), n + 1, "{what}");
                touches_and_is_clear(&all, new, beside, &what);
                serde_json::from_str::<Scene>(&after)
                    .unwrap_or_else(|e| panic!("{what}: the scene stops parsing: {e}"));
                let back = editor_core::remove_entry(&after, domain, &key, new).expect("removes");
                assert_eq!(back, text, "{what}: put in and taken out");
                made += 1;
            }
        }
    }
    assert_eq!(made, 48 + 3 + 1 + 2 + 3 + 2 + 4, "every ball was copied");
}

/// **A row grows along itself**: on from the ball before the last, slanted or not.
#[test]
fn a_row_grows_along_itself() {
    let text = bodies(&[
        r#" { "at_mm": [0, 0, 0] } "#,
        r#" { "at_mm": [0, 0, 0] }, { "at_mm": [24, 32, 0] } "#,
    ]);
    let alone = editor_core::add_entry(&text, "b", "clumps/0/balls").expect("adds");
    assert_eq!(balls(&alone, 0)[1].0, [40.0, 0.0, 0.0]);
    assert!(alone.contains("[40.0, 0.0, 0.0]"), "{alone}");
    let row = editor_core::add_entry(&text, "b", "clumps/1/balls").expect("adds");
    assert_eq!(balls(&row, 1)[2].0, [48.0, 64.0, 0.0]);
    let longer = editor_core::add_entry(&row, "b", "clumps/1/balls").expect("adds");
    assert_eq!(balls(&longer, 1)[3].0, [72.0, 96.0, 0.0]);
}

/// **With every side of it taken, a copy goes past the whole body** and not on top of a neighbour,
/// where it would be drawn as nothing and weigh as much again.
#[test]
fn a_ball_inside_a_body_is_copied_outside_it() {
    let cube: Vec<String> = (0..27)
        .map(|n| {
            let at = [n % 3, n / 3 % 3, n / 9].map(|k| 40 * (k - 1));
            format!(r#"{{ "at_mm": [{}, {}, {}] }}"#, at[0], at[1], at[2])
        })
        .collect();
    let text = bodies(&[&cube.join(", ")]);
    let after = editor_core::duplicate_entry(&text, "b", "clumps/0/balls", 13).expect("copies");
    let all = balls(&after, 0);
    assert_eq!(all[13].0, [0.0, 0.0, 0.0], "the middle one was copied");
    assert_eq!(all[14].0, [80.0, 0.0, 0.0]);
    for (k, (c, r)) in all.iter().enumerate() {
        assert!(k == 14 || apart(*c, all[14].0) >= r + all[14].1, "ball {k}");
    }
}

/// **The last ball out leaves an empty body that can be added to again**, and the first ball in
/// takes the domain's size, or brings one when the domain states none.
#[test]
fn an_emptied_body_is_started_again() {
    let text = bodies(&[r#" { "at_mm": [3, 0, 0] } "#]);
    let empty = editor_core::remove_entry(&text, "b", "clumps/0/balls", 0).expect("removes");
    assert!(empty.contains(r#""balls": []"#), "{empty}");
    let said = editor_core::check(&empty, &pantometry_world::OnDisk).error;
    assert!(
        said.as_deref().is_some_and(|e| e.contains("has no balls")),
        "{said:?}"
    );
    let row = form(&empty, "/domains/b/clumps/0/balls");
    assert_eq!(row.adds, ["clumps/0/balls"]);

    let again = editor_core::add_entry(&empty, "b", "clumps/0/balls").expect("adds");
    assert!(again.contains(r#"{ "at_mm": [0.0, 0.0, 0.0] }"#), "{again}");
    let sizeless = empty.replace(r#""radius_mm": 20.0, "mass_kg": 0.1,"#, "");
    assert_ne!(sizeless, empty);
    let own = editor_core::add_entry(&sizeless, "b", "clumps/0/balls").expect("adds");
    for built in [again, own] {
        let error = editor_core::check(&built, &pantometry_world::OnDisk).error;
        assert_eq!(error, None, "{built}");
    }

    // And a body with no list at all is offered one, where a shape's turns are not.
    let without = text.replace(
        r#""balls": [ { "at_mm": [3, 0, 0] } ]"#,
        r#""spin_rad_per_s": [0, 0, 1]"#,
    );
    assert_ne!(without, text);
    assert_eq!(
        form(&without, "/domains/b/clumps/0").adds,
        ["clumps/0/balls"]
    );
    let made = editor_core::add_entry(&without, "b", "clumps/0/balls").expect("adds");
    assert_eq!(balls(&made, 0), [([0.0; 3], 20.0)]);
    assert!(editor_core::add_entry(&shipped("35-"), &block_of("35-"), "shapes/0/turns").is_err());
}

fn block_of(number: &str) -> String {
    model(&shipped(number))
        .domains
        .iter()
        .find(|d| d.kind == "block")
        .expect("a block")
        .name
        .clone()
}

/// **A body's form holds the body, and each ball's the ball.** `every_value_has_one_home` holds
/// that nothing is lost between them; this holds which is which, and what each row can do.
#[test]
fn a_ball_has_a_row_and_a_form_of_its_own() {
    let text = shipped("48-");
    let d = &model(&text).domains[0];
    let sizes: Vec<(&str, usize)> = d
        .inner
        .iter()
        .map(|l| (l.key.as_str(), l.entries.len()))
        .collect();
    assert_eq!(
        sizes,
        [
            ("clumps/0/balls", 12),
            ("clumps/1/balls", 16),
            ("clumps/2/balls", 20)
        ]
    );
    let labels = |path: &str| -> Vec<String> {
        form(&text, path)
            .values()
            .iter()
            .map(|v| v.label.clone())
            .collect()
    };
    assert!(labels("/domains/columns/clumps/0")
        .iter()
        .all(|l| l.starts_with("at_m[") || l.starts_with("turn.")));
    assert_eq!(
        labels("/domains/columns/clumps/2/balls/19"),
        ["at_mm[0]", "at_mm[1]", "at_mm[2]"]
    );
    let ball = form(&text, "/domains/columns/clumps/2/balls/19");
    assert_eq!(ball.entry, Some(("clumps/2/balls".to_string(), 19)));
    assert!(ball.adds.is_empty() && ball.domain.as_deref() == Some("columns"));
    assert!(form(&text, "/domains/columns/clumps/0").adds.is_empty());
    assert!(form(&text, "/domains/columns/clumps/2/balls/20")
        .entry
        .is_none());
}

fn checked(text: &str) -> Checked {
    editor_core::check(text, &pantometry_world::OnDisk)
}

/// **A ball is drawn where the run starts it, and as big**, for every shipped scene with balls in
/// it and for turned bodies in a placed and turned domain.
///
/// The run is the scene's own, cut to its first thousandth of a second, and it is read back through
/// the file format the viewport reads, which writes seven figures.
#[test]
fn a_ball_is_drawn_where_the_run_starts_it() {
    let placed = bodies(&[
        r#" { "at_mm": [0, 0, 0] }, { "at_mm": [24, 32, 0], "radius_mm": 9 } "#,
        r#" { "at_mm": [5, -60, 70] } "#,
    ]);
    let mut texts: Vec<(String, String)> = ["40-", "41-", "42-", "43-", "46-", "47-", "48-"]
        .iter()
        .map(|n| (n.to_string(), shipped(n)))
        .collect();
    texts.push(("placed".into(), placed));
    for (what, text) in texts {
        let drawn = checked(&text);
        assert_eq!(drawn.error, None, "{what}");
        let mut short: serde_json::Value = serde_json::from_str(&text).expect("JSON");
        short["duration_s"] = 1e-3.into();
        short["frames"] = 1.into();
        let json = editor_core::run(&short.to_string(), &pantometry_world::OnDisk)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let run = viewer_core::Run::from_json(&json).expect("the run reads");
        let mut seen = 0;
        for panel in &run.frames[0].panels {
            let mine: Vec<_> = drawn
                .balls
                .iter()
                .filter(|b| b.name == panel.name())
                .collect();
            if mine.is_empty() {
                continue;
            }
            let (at, radii) = (panel.placed_positions(), panel.radii());
            assert_eq!((at.len(), radii.len()), (mine.len(), mine.len()), "{what}");
            for (k, b) in mine.iter().enumerate() {
                let far = at[k].iter().fold(b.radius_m, |m, x| m.max(x.abs()));
                assert!(
                    apart(at[k], b.at) <= 2e-6 * far
                        && (radii[k] - b.radius_m).abs() <= 1e-6 * b.radius_m,
                    "{what} ball {k}: drawn at {:?} of {}, run at {:?} of {}",
                    b.at,
                    b.radius_m,
                    at[k],
                    radii[k]
                );
            }
            seen += mine.len();
        }
        assert_eq!(seen, drawn.balls.len(), "{what}: a ball no run has");
        assert!(seen >= 2, "{what}: nothing was compared");
    }
}

/// **Each ball says which row it is**, and the row is there.
#[test]
fn a_drawn_ball_names_its_row() {
    for (number, count) in [("48-", 48), ("41-", 16)] {
        let c = checked(&shipped(number));
        assert_eq!(c.balls.len(), count, "{number}");
        let tree = editor_core::tree(&c, None, 0);
        for b in &c.balls {
            assert!(tree.find(&b.path).is_some(), "{number}: no row {}", b.path);
        }
        // The browser frames `bounds` and draws no balls, so it must still say there is nothing.
        assert_eq!(c.bounds, None, "{number}");
    }
}

/// **Two bodies that start in each other are refused and still drawn**, which is when a person
/// wants to see them.
#[test]
fn a_refused_scene_still_shows_its_balls() {
    let text = bodies(&[r#" { "at_mm": [0, 0, 0] } "#, r#" { "at_mm": [0, 0, 0] } "#])
        .replace("[1.0, 0.5, 1.0]", "[0.01, 0.5, 1.0]");
    let c = checked(&text);
    assert!(
        c.error
            .as_deref()
            .is_some_and(|e| e.contains("overlapping")),
        "{:?}",
        c.error
    );
    assert_eq!(c.balls.len(), 2);
    let b = editor_core::around(&c.balls).expect("a box");
    assert!((b[3] - b[0] - 0.05).abs() < 0.011, "{b:?}");
}
