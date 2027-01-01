//! **A body made of balls is put together in the window**: a ball is added with a button, seen where
//! it went before anything runs, and picked by clicking on it.
//!
//! `editor_core`'s own tests hold where a new ball goes and where a ball is drawn. This holds that
//! the button, the picture and the pointer are joined to them, through `--ui-dump`.
//!
//! The scene is three balls in a row about the origin, so the middle one is at the middle of the
//! view wherever the camera is.
#![cfg(not(target_family = "wasm"))]

use std::path::PathBuf;
use std::process::Command;

const ROW: &str = r#"{ "title": "a row", "duration_s": 0.01, "frames": 1,
  "environment": { "gravity_m_per_s2": 0.0 },
  "domains": [
    { "kind": "clumps", "name": "row", "radius_mm": 20.0, "mass_kg": 0.1,
      "clumps": [
        { "at_m": [0.0, 0.0, 0.0],
          "balls": [ { "at_mm": [-40, 0, 0] }, { "at_mm": [0, 0, 0] }, { "at_mm": [40, 0, 0] } ] }
      ],
      "restitution": 1.0, "friction": 0.0, "contact_step_ms": 1.0 }
  ]
}"#;
const LIST: &str = "/domains/row/clumps/0/balls";

/// A file in a folder of this test's own. The editor lists every part under the folder its scene is
/// in, and a scene left at the top of the temporary directory had it read all of that, for minutes.
fn somewhere(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join("pantometry-body-test");
    std::fs::create_dir_all(&dir).expect("a temporary directory");
    dir.join(format!("{}-{name}", std::process::id()))
}

/// The dump of `ROW` with `extra`, and the exit code.
fn dump(name: &str, extra: &[&str]) -> (Option<i32>, String) {
    let file = somewhere(&format!("{name}.json"));
    std::fs::write(&file, ROW).expect("the scene writes");
    let out = Command::new(env!("CARGO_BIN_EXE_pantometry"))
        .args(["--ui-dump", &file.to_string_lossy()])
        .args(extra)
        .env("PANTOMETRY_RECENT", somewhere("no-recent-list"))
        .output()
        .expect("the binary runs");
    std::fs::remove_file(&file).expect("and is this test's to remove");
    let said = String::from_utf8_lossy(&out.stdout).into_owned();
    if !out.status.success() {
        return (
            out.status.code(),
            String::from_utf8_lossy(&out.stderr).into_owned(),
        );
    }
    (Some(0), said)
}

fn drawn(name: &str, extra: &[&str]) -> String {
    let (code, said) = dump(name, extra);
    assert_eq!(code, Some(0), "{extra:?}: {said}");
    said
}

/// Where to click on the string `text`: a few points into it. A line of the dump is two columns of
/// flags, `x`, `y` and a width, then the text.
fn at(dump: &str, text: &str) -> String {
    dump.lines()
        .filter_map(|l| l.get(2..))
        .find_map(|l| {
            let mut words = l.split_whitespace();
            let mut next = || words.next()?.parse::<f32>().ok();
            let (x, y, _) = (next()?, next()?, next()?);
            (words.collect::<Vec<_>>().join(" ") == text)
                .then(|| format!("{},{}", x + 3.0, y + 3.0))
        })
        .unwrap_or_else(|| panic!("nothing drawn says {text:?}:\n{dump}"))
}

/// The middle of the view, where the middle ball is, as the dump's `view=x,y wxh` says it.
fn middle(dump: &str) -> (f32, f32) {
    let line = dump
        .lines()
        .find_map(|l| l.strip_prefix("view="))
        .expect("the dump says where the view is");
    let n: Vec<f32> = line
        .split([',', ' ', 'x'])
        .map(|w| w.parse().expect("a number"))
        .collect();
    (n[0] + n[2] / 2.0, n[1] + n[3] / 2.0)
}

/// **The button puts a ball in the file, and the tree, the form and the status line agree.**
#[test]
fn pressing_add_puts_a_ball_on_the_body() {
    let before = drawn("add", &["--select", LIST]);
    assert!(before.contains("Balls (3)"), "{before}");
    let add = at(&before, "+ balls");
    let after = drawn("add", &["--select", LIST, "--click", &add]);
    assert!(after.contains("Balls (4)"), "{after}");
    assert!(
        after.contains("added a clumps 1 · balls entry to row"),
        "{after}"
    );
    assert!(after.contains("balls 1"), "the list stays open: {after}");
    // The new ball's own form is open: on from the one at 40, a diameter further.
    assert!(after.contains(&format!("{LIST}/3")), "{after}");
    let source = at(&before, "Source");
    let text = drawn(
        "add",
        &["--select", LIST, "--click", &add, "--click", &source],
    );
    assert!(text.contains("[80.0, 0.0, 0.0]"), "{text}");

    // And out again, back to the body's three.
    let delete = at(&after, "delete");
    // Settings is pressed between: a click lands on what the frame before it drew, and `delete` is
    // not there until the one after the add.
    let settings = at(&after, "Settings");
    let clicks = ["--click", &add, "--click", &settings, "--click", &delete];
    let less = drawn("add", &[&["--select", LIST][..], &clicks].concat());
    assert!(less.contains("Balls (3)"), "{less}");
    assert!(
        less.contains("removed row's clumps 1 · balls entry 4"),
        "{less}"
    );
}

/// **The balls of a body start folded away, and opening one's row opens them.** Scene 48 has
/// forty-eight.
#[test]
fn a_bodys_balls_are_folded_until_one_is_asked_for() {
    let shut = drawn("fold", &[]);
    assert!(
        shut.contains("Balls (3)") && !shut.contains("balls 2"),
        "{shut}"
    );
    let open = drawn("fold", &["--select", &format!("{LIST}/1")]);
    // The one beside it: its own name is also the form's heading, tree or no tree.
    assert!(open.contains("balls 3"), "{open}");
}

/// **The ball under the pointer says which it is, and a click opens its row, before any run.** A
/// click beside them all leaves what was selected.
#[test]
fn a_ball_is_picked_in_the_view_before_it_runs() {
    let before = drawn("pick", &[]);
    let (x, y) = middle(&before);
    let over = format!("{x},{y}");
    let hovered = drawn("pick", &["--hover", &over]);
    assert!(
        hovered.contains("row body 1, ball 2   40.0000 mm across, before any run"),
        "{hovered}"
    );
    let picked = drawn("pick", &["--click", &over]);
    assert!(picked.contains(&format!("{LIST}/1")), "{picked}");
    assert!(picked.contains("balls 3"), "its row is in sight: {picked}");

    let corner = format!("{x},{}", y * 2.0 - 120.0);
    let kept = drawn(
        "pick",
        &["--select", &format!("{LIST}/1"), "--click", &corner],
    );
    assert!(kept.contains(&format!("{LIST}/1")), "{kept}");
}

/// **It is painted there**: grey in the middle of the view, in the selection's colour when it is the
/// one selected, and the viewport's own colour where no ball is.
///
/// A machine with no OpenGL 3.3 skips and says so, except Windows, where the gate runs.
#[test]
fn a_ball_is_painted_before_it_runs() {
    let shot = |name: &str, extra: &[&str]| -> Option<([u8; 3], [u8; 3])> {
        let to = somewhere(&format!("{name}.ppm"));
        let file = to.to_string_lossy().into_owned();
        let (code, said) = dump(name, &[&["--pixels", &file], extra].concat());
        if code == Some(3) && !cfg!(windows) {
            println!("SKIPPED, nothing was painted: {said}");
            return None;
        }
        assert_eq!(code, Some(0), "{said}");
        let bytes = std::fs::read(&to).expect("the picture is written");
        std::fs::remove_file(&to).expect("and is this test's to remove");
        let pixels = bytes
            .strip_prefix(b"P6\n1500 950\n255\n")
            .expect("a PPM the size of the window");
        let (x, y) = middle(&said);
        let get = |x: f32, y: f32| {
            let i = 3 * (y as usize * 1500 + x as usize);
            [pixels[i], pixels[i + 1], pixels[i + 2]]
        };
        Some((get(x, y), get(x, y * 2.0 - 120.0)))
    };
    let Some((ball, empty)) = shot("grey", &[]) else {
        return;
    };
    let (picked, _) = shot("picked", &["--select", &format!("{LIST}/1")]).expect("as before");
    let (other, _) = shot("other", &["--select", &format!("{LIST}/0")]).expect("as before");
    println!("ball {ball:?}, selected {picked:?}, another selected {other:?}, beside {empty:?}");
    let warm = |c: [u8; 3]| i32::from(c[0]) - i32::from(c[2]);
    assert!(
        ball[0] > empty[0] + 30 && warm(ball).abs() < 15,
        "a grey ball"
    );
    assert!(warm(picked) > 60, "the selected one");
    assert_eq!(other, ball, "and only that one");
}

/// A body is placed by its own numbers, and the domain's form says so rather than that it is
/// nowhere, beside a picture of it.
#[test]
fn a_domain_of_bodies_says_where_it_is_set() {
    let d = drawn("place", &["--select", "/domains/row"]);
    assert!(d.contains("no placement of its own"), "{d}");
    assert!(!d.contains("not at anywhere, so"), "{d}");
}
