//! **The View menu looks from where it says, and the triad says where that is.**
//!
//! Seven standard views and an axis triad came in together with the camera that made them mean
//! something: the camera drew a mirror image with `y` up, and a scene's `z` is up. The camera's
//! own test holds the projection; this holds the editor — that each view is in the menu, that a
//! click on one turns the camera, and that the triad in the viewport's corner shows the axes the
//! way the view's name says they go.
//!
//! The triad's letters are strings the viewport draws, so `--ui-dump` reports where each is. That
//! is the whole check: from the front `x` is to the right and `z` is up, from the top `x` is to
//! the right and `y` is up, and the axis pointing at the eye keeps its letter on the centre.
//!
//! # Not under `wasm32`
//!
//! It runs the binary and reads a scene off a disk.

#![cfg(not(target_family = "wasm"))]

/// Columns before the text in a dump line: left, top, width.
const TEXT_AT: usize = 22;

fn scene() -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../pantometry-world/scenes/29-a-designed-bracket-becomes-cells.json")
        .to_string_lossy()
        .into_owned()
}

fn dump(args: &[&str]) -> String {
    let none = std::env::temp_dir().join("pantometry-no-such-recent-list.json");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_pantometry"))
        .arg("--ui-dump")
        .arg(scene())
        .args(args)
        .env("PANTOMETRY_RECENT", none)
        .output()
        .expect("the binary runs");
    assert!(
        out.status.success(),
        "--ui-dump {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8_lossy(&out.stdout).into_owned()
}

/// Every string drawn exactly as `text`, as `(left, top, width)`.
fn boxes(dump: &str, text: &str) -> Vec<(f32, f32, f32)> {
    dump.lines()
        .filter(|l| l.get(TEXT_AT..) == Some(text))
        .filter_map(|l| {
            let mut n = l[..TEXT_AT]
                .split_whitespace()
                .filter_map(|w| w.parse::<f32>().ok());
            Some((n.next()?, n.next()?, n.next()?))
        })
        .collect()
}

/// The middle of the one string `text`, refusing none or several.
fn at(dump: &str, text: &str) -> (f32, f32) {
    let found = boxes(dump, text);
    assert_eq!(
        found.len(),
        1,
        "{text:?} is drawn {} times:\n{dump}",
        found.len()
    );
    let (left, top, width) = found[0];
    (left + width / 2.0, top)
}

/// Where the triad's three letters are: `x`, `y`, `z`.
fn triad(dump: &str) -> [(f32, f32); 3] {
    ["x", "y", "z"].map(|a| at(dump, a))
}

/// Where to click to open the View menu: the middle of its title, on the menu bar's row.
fn view_menu(plain: &str) -> String {
    let (left, top, width) = boxes(plain, "View")
        .into_iter()
        .find(|b| b.1 == 4.0)
        .unwrap_or_else(|| panic!("no View menu:\n{plain}"));
    format!("{},{}", left + width / 2.0, top + 6.0)
}

/// Open View, then click the item `name`, and return the frame after.
fn look(name: &str) -> String {
    let menu = view_menu(&dump(&[]));
    let opened = dump(&["--click", &menu]);
    let (x, y) = at(&opened, name);
    // The menu item's text sits a few points below its top edge; aim at its middle.
    dump(&["--click", &menu, "--click", &format!("{x},{}", y + 6.0)])
}

/// How far apart two letters must be to count as "to the right" or "above": the triad's arms
/// are 28 points, and an arm square to the view puts its letter 36 from the centre.
const ARM: f32 = 20.0;
/// How close to the centre a letter on an axis through the eye stays: none of its arm is drawn.
const ON: f32 = 2.0;

#[test]
fn every_standard_view_is_in_the_view_menu() {
    let plain = dump(&[]);
    let opened = dump(&["--click", &view_menu(&plain)]);
    for name in ["Front", "Back", "Left", "Right", "Top", "Bottom", "Iso"] {
        assert!(
            boxes(&plain, name).is_empty(),
            "{name} is on screen with the menu shut, so finding it open proves nothing"
        );
        assert_eq!(
            boxes(&opened, name).len(),
            1,
            "View has no {name}:\n{opened}"
        );
    }
}

/// **The view every scene opens on is from above**, so `z` points up the screen — the one thing
/// the old camera got wrong in every picture.
#[test]
fn the_opening_view_has_z_up() {
    let [x, y, z] = triad(&dump(&[]));
    // `z` up and level with the centre; `x` to the right of it and `y` to the left, from the
    // front-left. Up the screen is a smaller `top`.
    let centre = z.0;
    assert!(
        z.1 + ARM < x.1 && z.1 + ARM < y.1,
        "z is not above x and y: {x:?} {y:?} {z:?}"
    );
    assert!(x.0 > centre + ARM, "x is not to the right: {x:?} {z:?}");
    assert!(y.0 < centre - ARM, "y is not to the left: {y:?} {z:?}");
}

#[test]
fn the_front_view_has_x_right_and_z_up() {
    let d = look("Front");
    assert!(
        d.contains("looking from the front"),
        "the click did not reach the camera:\n{d}"
    );
    let [x, y, z] = triad(&d);
    // `y` points away from the eye: its letter stays on the centre.
    assert!((y.0 - z.0).abs() < ON, "y has moved sideways: {y:?} {z:?}");
    assert!(
        x.0 > y.0 + ARM && (x.1 - y.1).abs() < ON,
        "x is not to the right: {x:?} {y:?}"
    );
    assert!(
        z.1 + ARM < y.1 && (z.0 - y.0).abs() < ON,
        "z is not up: {z:?} {y:?}"
    );
}

#[test]
fn the_top_view_has_x_right_and_y_up() {
    let d = look("Top");
    assert!(
        d.contains("looking from the top"),
        "the click did not reach the camera:\n{d}"
    );
    let [x, y, z] = triad(&d);
    // `z` points at the eye: its letter stays on the centre.
    assert!(
        x.0 > z.0 + ARM && (x.1 - z.1).abs() < ON,
        "x is not to the right: {x:?} {z:?}"
    );
    assert!(
        y.1 + ARM < z.1 && (y.0 - z.0).abs() < ON,
        "y is not up: {y:?} {z:?}"
    );
}
