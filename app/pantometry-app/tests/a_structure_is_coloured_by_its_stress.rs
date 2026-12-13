//! **Colour by, pressed through the interface.**
//!
//! `edit::tests::colour_by_draws_another_field_in_the_panels_place` holds what the viewport draws
//! once a panel is coloured by another field of it. None of that matters if the inspector offers
//! no button, or the button calls nobody, so this presses it through `--ui-dump` with scene 38's
//! strip selected after a run, and reads the answer off the colour bar: the bar names the field
//! the viewport is drawn in, and it names the strip's displacement until the press.

#![cfg(not(target_family = "wasm"))]

fn dump(args: &[&str]) -> String {
    let mut argv = vec!["--ui-dump".to_string()];
    argv.extend(args.iter().map(|a| (*a).to_string()));
    let none = std::env::temp_dir().join("pantometry-no-such-recent-list.json");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_pantometry"))
        .args(&argv)
        .env("PANTOMETRY_RECENT", none.to_string_lossy().into_owned())
        .output()
        .expect("the binary runs");
    assert!(
        out.status.success(),
        "--ui-dump {argv:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8_lossy(&out.stdout).into_owned()
}

/// One drawn string: where it is and what it says. The reading of a dump line
/// `a_scene_is_set_up_from_its_tree` uses: two flag columns, `x`, `y`, `width`, then the text.
struct Drawn {
    x: f32,
    y: f32,
    text: String,
}

fn drawn(dump: &str) -> Vec<Drawn> {
    let mut out = Vec::new();
    for line in dump.lines() {
        if line.len() < 3 || !line.is_char_boundary(2) {
            continue;
        }
        let rest = &line[2..];
        let mut it = rest.split_whitespace();
        let (Some(x), Some(y), Some(w)) = (it.next(), it.next(), it.next()) else {
            continue;
        };
        let (Ok(x), Ok(y), Ok(_)) = (x.parse::<f32>(), y.parse::<f32>(), w.parse::<f32>()) else {
            continue;
        };
        let after = rest
            .split_whitespace()
            .take(3)
            .fold(0usize, |at, f| rest[at..].find(f).unwrap() + at + f.len());
        out.push(Drawn {
            x,
            y,
            text: rest[after..].trim_start().to_string(),
        });
    }
    out
}

fn says(dump: &str, text: &str) -> bool {
    drawn(dump).iter().any(|d| d.text == text)
}

/// Where to click to press the string `text`, which has to be drawn once and only once: the
/// stress is named in the readings and in the outliner's detail too, and only the button's
/// string is the field's name alone.
fn at(dump: &str, text: &str) -> String {
    let rows: Vec<Drawn> = drawn(dump).into_iter().filter(|d| d.text == text).collect();
    assert_eq!(
        rows.len(),
        1,
        "{text:?} is drawn {} times:\n{dump}",
        rows.len()
    );
    format!("{},{}", rows[0].x + 3.0, rows[0].y + 3.0)
}

fn header(dump: &str, key: &str) -> usize {
    dump.lines()
        .find_map(|l| l.strip_prefix(&format!("{key}=")))
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| panic!("no {key}=:\n{dump}"))
}

/// **The inspector offers the strip's fields, and pressing one recolours the view.**
///
/// The strip carries its displacement along each axis and its von Mises stress as other fields of
/// it. Selected after a run, the inspector lists the strip's own field and each of those; pressed,
/// the stress takes the colour bar from the displacement. Nothing is cut or drawn over in either
/// frame, which is what the inspector's width has cost before.
#[test]
fn pressing_a_field_colours_the_strip_by_it() {
    let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../pantometry-world/scenes/38-a-rubber-strip-pulled-far.json")
        .to_string_lossy()
        .into_owned();
    let before = dump(&[&scene, "--ran", "--select", "/run/strip"]);
    for offered in [
        "colour by",
        "strip (its own)",
        "displacement x",
        "displacement y",
        "displacement z",
        "von Mises",
    ] {
        assert!(
            says(&before, offered),
            "the inspector does not offer {offered:?}:\n{before}"
        );
    }
    assert!(
        says(&before, "strip / m"),
        "the bar is not the strip's own:\n{before}"
    );
    assert!(!says(&before, "strip - von Mises / Pa"));

    let after = dump(&[
        &scene,
        "--ran",
        "--select",
        "/run/strip",
        "--click",
        &at(&before, "von Mises"),
    ]);
    assert!(
        says(&after, "strip - von Mises / Pa"),
        "pressing von Mises did not hand it the bar:\n{after}"
    );
    assert!(
        !says(&after, "strip / m"),
        "the displacement kept the bar:\n{after}"
    );
    for d in [&before, &after] {
        assert_eq!((header(d, "overlap"), header(d, "cut")), (0, 0), "\n{d}");
    }
}

/// **A row with no other field offers no choice.** Scene 15's block is one temperature field and
/// nothing else; a "colour by" over a list of one would be a control that does nothing.
#[test]
fn a_panel_with_no_other_field_offers_none() {
    let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../pantometry-world/scenes/15-a-hot-spot-in-a-block.json")
        .to_string_lossy()
        .into_owned();
    let d = dump(&[&scene, "--ran", "--select", "/run/block"]);
    assert!(says(&d, "block"), "the block's row is not selected:\n{d}");
    assert!(
        !says(&d, "colour by"),
        "a block with one field offers a choice:\n{d}"
    );
}
