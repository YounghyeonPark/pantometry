//! **A section plane cuts the picture, and fills the cut with the field.**
//!
//! View → Section cuts away one side of an axis-aligned plane. The shaded pass does the cutting per
//! fragment, which `--ui-dump` cannot see; what it can see is `cover`, every shaded triangle the
//! dump read the model as, which leaves out what is past the plane and counts the cut face. Scene
//! 15 is a block of 9 × 9 × 9 cells of 1 mm, so every count here is a count of cell faces:
//!
//! - uncut, its six faces of 81 cells, two triangles each: **972**;
//! - cut at `z = 4.5 mm`, through the middle of a layer: the bottom face, 162; four layers of the
//!   four walls, `4 · 4 · 9 · 2 = 288`; and the cut face, one cell of the layer for each of 81,
//!   162. **612**, from either side, because the block is symmetric about its middle;
//! - cut at `x = 2.5 mm`, or keeping `y ≥ 6.5 mm`, two layers: `162 + 2 · 4 · 9 · 2 + 162 =`
//!   **468**;
//! - a plane past the top cuts nothing, 972; past the bottom with the bottom side removed, all of
//!   it, **0**.
//!
//! A wall triangle on a layer boundary is the plane's or not to a rounding, so no plane here is on
//! one: the cell faces fall at whole millimetres and these planes at halves.
//!
//! # Not under `wasm32`
//!
//! It runs the binary and reads a scene off a disk.

#![cfg(not(target_family = "wasm"))]

/// Columns before the text in a dump line: left, top, width.
const TEXT_AT: usize = 22;

fn scene() -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../pantometry-world/scenes/15-a-hot-spot-in-a-block.json")
        .to_string_lossy()
        .into_owned()
}

fn run(args: &[&str]) -> std::process::Output {
    let none = std::env::temp_dir().join("pantometry-no-such-recent-list.json");
    std::process::Command::new(env!("CARGO_BIN_EXE_pantometry"))
        .arg("--ui-dump")
        .arg(scene())
        .args(args)
        .env("PANTOMETRY_RECENT", none)
        .output()
        .expect("the binary runs")
}

fn dump(args: &[&str]) -> String {
    let out = run(args);
    assert!(
        out.status.success(),
        "--ui-dump {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8_lossy(&out.stdout).into_owned()
}

/// A `key=value` header line's value.
fn header(dump: &str, key: &str) -> usize {
    dump.lines()
        .find_map(|l| l.strip_prefix(&format!("{key}=")))
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| panic!("no {key}= in:\n{dump}"))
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

#[test]
fn the_cut_leaves_out_what_is_past_it_and_draws_the_face_it_leaves() {
    let uncut = dump(&["--ran"]);
    assert_eq!(header(&uncut, "cover"), 972, "the uncut block:\n{uncut}");
    for (section, cover) in [
        ("z,4.5", 612),
        ("-z,4.5", 612),
        ("x,2.5", 468),
        ("-y,6.5", 468),
        ("z,100", 972),
        ("-z,100", 0),
    ] {
        let d = dump(&["--ran", "--section", section]);
        assert_eq!(header(&d, "cover"), cover, "--section {section}:\n{d}");
        // And the strip under the stage, which a cut adds two rows to, writes over nothing.
        assert_eq!(header(&d, "overlap"), 0, "--section {section}:\n{d}");
        assert_eq!(header(&d, "cut"), 0, "--section {section}:\n{d}");
    }
}

/// **A cut model and a model with a part missing look the same**, so the strip says which side
/// is gone, and says nothing when nothing is.
#[test]
fn the_strip_says_what_is_cut_away() {
    let plain = dump(&["--ran"]);
    assert!(
        !plain.contains("section in"),
        "an uncut picture names a section:\n{plain}"
    );
    for (section, says) in [
        ("z,4.5", "section in z, the +z side cut away"),
        ("-x,3.5", "section in x, the −x side cut away"),
    ] {
        let d = dump(&["--ran", "--section", section]);
        assert_eq!(
            boxes(&d, says).len(),
            1,
            "--section {section} does not say {says:?}:\n{d}"
        );
    }
}

/// **View → Section turns it on through the middle**: the block spans 0 to 9 mm, so the middle is
/// 4.5 mm and the picture is the one `--section z,4.5` draws.
#[test]
fn the_view_menu_cuts_through_the_middle() {
    let plain = dump(&["--ran"]);
    let (left, top, width) = boxes(&plain, "View")
        .into_iter()
        .find(|b| b.1 == 4.0)
        .unwrap_or_else(|| panic!("no View menu:\n{plain}"));
    let menu = format!("{},{}", left + width / 2.0, top + 6.0);
    let opened = dump(&["--ran", "--click", &menu]);
    let found = boxes(&opened, "Section");
    assert_eq!(found.len(), 1, "View has no Section:\n{opened}");
    let (x, y, _) = found[0];
    // The checkbox's text sits right of the box; a click on the text toggles it as egui's does.
    let on = dump(&[
        "--ran",
        "--click",
        &menu,
        "--click",
        &format!("{},{}", x + 8.0, y + 6.0),
    ]);
    assert_eq!(
        boxes(&on, "section in z, the +z side cut away").len(),
        1,
        "the click did not turn a section on:\n{on}"
    );
    assert_eq!(header(&on, "cover"), 612, "not through the middle:\n{on}");
}

/// A plane that does not read is refused by name: an uncut picture is what a typo would draw.
#[test]
fn a_section_that_does_not_read_is_refused() {
    for bad in [
        "q,4", "z", "z,", "z,four", "z,inf", "z,NaN", "xy,1", "--z,1",
    ] {
        let out = run(&["--section", bad]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("--section takes an axis and millimetres"),
            "--section {bad} was taken: {}{err}",
            String::from_utf8_lossy(&out.stdout)
        );
    }
    let twice = run(&["--section", "z,1", "--section", "z,2"]);
    assert!(
        !twice.status.success()
            && String::from_utf8_lossy(&twice.stderr).contains("--section was given twice"),
        "a second --section was taken"
    );
}
