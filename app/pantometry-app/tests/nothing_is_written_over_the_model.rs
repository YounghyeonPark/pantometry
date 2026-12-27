//! **The viewport's words are beside the model, not across it.**
//!
//! `--ui-dump`'s `overlap` compares strings with strings, and the model is not a string. Scene 29's
//! committed figure carried the colour bar's name, its field's note and the shaded pass's draw
//! count across the bracket, with an unlabelled ring on its edge, at `overlap=0`. The dump now
//! reports `over_model`: strings that touch a shaded triangle as the last paint projected it,
//! leaving out the labels that belong on the model — a domain's name at its corner, a face's name,
//! a readout on its plate. `cover` is how many triangles that was read against, so a zero is a zero
//! about something.
//!
//! The scenes are chosen by what each once wrote over itself: 29's notes and colour bar, 18's and
//! 25's and 39's readings down the right edge, 33's one reading, 02's `max` on the room's name, 35's
//! summary note scrolled under the form, and 31 because it is the other committed figure.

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

fn scene(prefix: &str) -> String {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../pantometry-world/scenes");
    std::fs::read_dir(&dir)
        .expect("the scenes directory reads")
        .map(|e| e.expect("an entry").path())
        .find(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with(prefix))
        })
        .unwrap_or_else(|| panic!("no scene {prefix}"))
        .to_string_lossy()
        .into_owned()
}

fn header(d: &str, key: &str) -> usize {
    d.lines()
        .find_map(|l| l.strip_prefix(&format!("{key}=")))
        .unwrap_or_else(|| panic!("no {key} in:\n{d}"))
        .parse()
        .expect("a number")
}

#[test]
fn no_scene_writes_over_its_own_model() {
    for prefix in ["02-", "18-", "25-", "29-", "31-", "33-", "35-", "39-"] {
        let d = dump(&[&scene(prefix), "--ran"]);
        assert!(
            header(&d, "cover") > 0,
            "{prefix}: no surfaces were read, so over_model says nothing:\n{d}"
        );
        assert_eq!(
            (header(&d, "over_model"), header(&d, "overlap")),
            (0, 0),
            "{prefix}: a string over the model (^) or over another (=):\n{d}"
        );
    }
}

/// **Nor in a small window.** At 1100 by 720 the view is 366 by 374, and the walk above never
/// looked at one: scene 18's readings and scene 33's were written across the model, and scene 39's
/// 33 over the colour bar and the frame slider, the last six off the end of the view with nothing
/// said. The readings now go across the top there, and the stage keeps the whole width.
#[test]
fn a_small_window_writes_nothing_over_the_model_either() {
    // What is under the stage: 52 points of transport, then 26 for the two bars or 52 when the
    // colour bar's name does not clear the scale bar, then 26 for a note or 10 without one.
    for (prefix, strip) in [
        ("02-", 130.0),
        ("18-", 104.0),
        ("29-", 104.0),
        ("31-", 88.0),
        ("33-", 88.0),
        ("39-", 104.0),
        ("40-", 88.0),
        ("46-", 88.0),
    ] {
        let d = dump(&[
            &scene(prefix),
            "--ran",
            "--width",
            "1100",
            "--height",
            "720",
        ]);
        assert!(header(&d, "cover") > 0, "{prefix}: no surfaces:\n{d}");
        assert_eq!(
            (header(&d, "over_model"), header(&d, "overlap")),
            (0, 0),
            "{prefix}: a string over the model (^) or over another (=):\n{d}"
        );
        let (_, y, w, h) = viewport(&d);
        let (top, of) = d
            .lines()
            .find_map(|l| l.strip_prefix("view="))
            .and_then(|l| l.split_once(' '))
            .and_then(|(at, size)| Some((at.split_once(',')?.1, size.split_once('x')?)))
            .map(|(y, (w, h))| {
                let f = |s: &str| s.parse::<f32>().unwrap();
                (f(y), (f(w), f(h)))
            })
            .expect("a view");
        assert_eq!(top + of.1 - y - h, strip, "{prefix}: under the stage");
        assert!(
            w * h > 0.5 * of.0 * of.1,
            "{prefix}: the model has {w}x{h} of {of:?}"
        );
    }
}

/// **Readings that do not fit are counted, and the count is right.** Scene 39 has 33, all written
/// in the default window.
#[test]
fn the_readings_left_out_are_counted() {
    let s = scene("39-");
    let written = |d: &str| {
        let names = ["thin ", "thick "];
        // A reading ends in its value and unit; the domains' own names do not have a number.
        d.lines()
            .filter_map(|l| l.get(22..))
            .filter(|t| names.iter().any(|n| t.starts_with(n)))
            .filter(|t| t.chars().any(|c| c.is_ascii_digit()) && !t.contains("false colour"))
            .count()
    };
    let all = written(&dump(&[&s, "--ran"]));
    assert_eq!(all, 33);
    let d = dump(&[&s, "--ran", "--width", "1100", "--height", "720"]);
    let more: usize = d
        .lines()
        .find_map(|l| l.strip_suffix(" more: Results, Readings"))
        .and_then(|l| l.split_whitespace().last())
        .and_then(|n| n.parse().ok())
        .unwrap_or_else(|| panic!("no count of the rest:\n{d}"));
    let shown = written(&d);
    assert!(shown > 0 && more > 0);
    assert_eq!(
        shown + more,
        all,
        "{shown} written and {more} counted:\n{d}"
    );
}

/// **A compartment diagram writes none of its labels over another.** Scene 34 has no surfaces, so
/// `cover` is zero and it is not in the walk above. Its diagram wrote the gut's `1.21e-39 mg` into
/// the liver's `CL 60.0 L/h` — the clearance label was anchored by the sign of its arrow's `x`
/// alone, so an arrow pointing up had its label run sideways into the depot's — at `overlap=1` in
/// each of these windows. A view too short for the diagram and its chart is the next test's.
#[test]
fn a_compartment_diagram_writes_no_label_over_another() {
    let s = scene("34-");
    for (w, h) in [("1500", "950"), ("1280", "850"), ("900", "950")] {
        let d = dump(&[&s, "--ran", "--width", w, "--height", h]);
        assert!(
            d.lines().any(|l| l.get(22..) == Some("CL 60.0 L/h")),
            "{w}x{h}: the diagram is not on screen, so nothing was checked:\n{d}"
        );
        assert_eq!(
            header(&d, "overlap"),
            0,
            "{w}x{h}: a string over another (=):\n{d}"
        );
    }
}

/// **A view too short for both draws the chart alone, and says so.** The diagram took the top 45%
/// whatever was left, and at 700 pixels tall three plots of four and five legend lines got 27
/// pixels each: tick labels six pixels apart and every legend run into the next plot, 17 or 18
/// strings over others in each of these windows. The chart now has its least height first, its
/// tick labels a line apart, and the diagram only what is left above that if it is enough.
#[test]
fn a_short_view_draws_the_chart_alone_and_says_so() {
    let s = scene("34-");
    for (w, h) in [
        ("1500", "700"),
        ("900", "700"),
        ("1280", "768"),
        ("900", "800"),
    ] {
        let d = dump(&[&s, "--ran", "--width", w, "--height", h]);
        let said = |text: &str| d.lines().any(|l| l.get(22..) == Some(text));
        assert!(
            said("time / d") && said("diagram: needs a taller view"),
            "{w}x{h}: the chart alone, with its note, is not on screen:\n{d}"
        );
        assert!(
            !said("CL 60.0 L/h"),
            "{w}x{h}: the diagram was drawn in a view this short:\n{d}"
        );
        assert_eq!(
            header(&d, "overlap"),
            0,
            "{w}x{h}: a string over another (=):\n{d}"
        );
    }
}

/// **The ring says what it marks.** The region's maximum is circled on the model, and the circle
/// alone was a cyan ring nothing on screen explained.
#[test]
fn the_ring_on_the_model_is_named() {
    let d = dump(&[&scene("29-"), "--ran"]);
    let (vx, _, vw, _) = viewport(&d);
    // The dump's columns: two marks, x, y and width at five each, two spaces, then the string.
    let in_view = d
        .lines()
        .filter(|l| l.get(22..).map(str::trim_end) == Some("max"))
        .filter_map(|l| l[2..8].trim().parse::<f32>().ok())
        .any(|x| x >= vx && x <= vx + vw);
    assert!(in_view, "no `max` beside the ring in the view:\n{d}");
}

/// **A long note leaves the form on screen.** With the assets under the settings rather than in a
/// column of their own, scene 35's four-line clearance note ran down over `Assets`; held in a
/// scroll area of its own, it must not take the section either, or the form is laid out below
/// the section's foot and seen nowhere — `~` in the dump's first column.
#[test]
fn a_long_note_leaves_the_form_on_screen() {
    let d = dump(&[&scene("35-"), "--ran"]);
    let form = d
        .lines()
        .find(|l| {
            l.get(22..)
                .is_some_and(|t| t.starts_with("the scene itself"))
        })
        .unwrap_or_else(|| panic!("no form heading:\n{d}"));
    assert!(!form.starts_with('~'), "the form is out of sight:\n{d}");
    assert!(
        d.lines().any(
            |l| l.get(22..).is_some_and(|t| t.starts_with("note: casting")) && !l.starts_with('~')
        ),
        "and the note is on screen too:\n{d}"
    );
}

/// **The draw count is the renderer's, and asked for.** It was under every model a reader opened.
#[test]
fn the_draw_count_is_not_shown_unless_asked_for() {
    let d = dump(&[&scene("29-"), "--ran"]);
    assert!(
        !d.contains(" triangles, "),
        "the shaded pass's count is on the picture:\n{d}"
    );
}

fn viewport(d: &str) -> (f32, f32, f32, f32) {
    let v = d
        .lines()
        .find_map(|l| l.strip_prefix("viewport="))
        .unwrap_or_else(|| panic!("no viewport:\n{d}"));
    let (at, size) = v.split_once(' ').expect("x,y wxh");
    let (x, y) = at.split_once(',').expect("x,y");
    let (w, h) = size.split_once('x').expect("wxh");
    (
        x.parse().expect("x"),
        y.parse().expect("y"),
        w.parse().expect("w"),
        h.parse().expect("h"),
    )
}
