//! **`--ui-dump --pixels` paints the frame the dump describes**, shaded pass and all, with no window.
//!
//! Every other door records the shaded pass and never runs it. What it draws is held where it can
//! be stated, in `render.rs`'s own tests and at the end of `edit.rs`'s; this holds the door: that a
//! picture is written, is the window asked for, and has the scene in it, and that a request it
//! cannot answer is refused rather than answered with nothing.
//!
//! # Not under `wasm32`, and not without OpenGL
//!
//! It runs a binary and reads files. A machine with no OpenGL 3.3 skips and says so, except Windows,
//! where the gate runs: a skip there would be the only run this gets.
#![cfg(not(target_family = "wasm"))]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const SCENE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../pantometry-world/scenes/40-two-balls-in-two-balls-out.json"
);
const SIZE: (usize, usize) = (1100, 720);

fn dump(extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_pantometry"))
        .args([
            "--ui-dump",
            SCENE,
            "--ran",
            "--width",
            "1100",
            "--height",
            "720",
        ])
        .args(extra)
        .output()
        .expect("the binary runs")
}

fn said(out: &Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

fn somewhere(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("pantometry-pixels-{}-{name}", std::process::id()))
}

/// The dump and its picture, or `None` on a machine that has no OpenGL to paint it with.
fn painted(to: &Path, extra: &[&str]) -> Option<(String, Vec<u8>)> {
    let file = to.to_string_lossy();
    let out = dump(&[&["--pixels", &file], extra].concat());
    if out.status.code() == Some(3) && !cfg!(windows) {
        println!("SKIPPED, nothing was painted: {}", said(&out));
        return None;
    }
    assert!(out.status.success(), "{:?}: {}", out.status, said(&out));
    let bytes = std::fs::read(to).expect("the picture is written");
    std::fs::remove_file(to).expect("and is this test's to remove");
    let header = format!("P6\n{} {}\n255\n", SIZE.0, SIZE.1);
    let pixels = bytes
        .strip_prefix(header.as_bytes())
        .expect("a PPM the size of the window")
        .to_vec();
    assert_eq!(pixels.len(), SIZE.0 * SIZE.1 * 3);
    Some((String::from_utf8_lossy(&out.stdout).into_owned(), pixels))
}

#[test]
fn a_frame_is_painted_and_is_the_same_twice() {
    let Some((text, first)) = painted(&somewhere("a.ppm"), &[]) else {
        return;
    };
    let (_, second) = painted(&somewhere("b.ppm"), &[]).expect("it painted a moment ago");
    assert!(first == second, "two pictures of one frame differ");
    // The picture is asked for as well as the dump and changes nothing in it.
    let plain = dump(&[]);
    assert_eq!(text, String::from_utf8_lossy(&plain.stdout));

    // **The balls are in it.** The two that are moving are at the yellow end of the scale. Against
    // the same frame with everything cut away, because the colour bar has that end on it as well: a
    // first form of this counted colour in scene 46, whose golf balls are drawn to scale and are
    // smaller than a pixel, and it passed on the axes.
    let everything = ["--section", "-x,1000000"];
    let (_, cut) = painted(&somewhere("d.ppm"), &everything).expect("it painted a moment ago");
    let yellow = |picture: &[u8]| {
        let (pixels, _) = picture.as_chunks::<3>();
        pixels
            .iter()
            .filter(|[r, g, b]| r.min(g) > &b.saturating_add(30))
            .count()
    };
    let (with, without) = (yellow(&first), yellow(&cut));
    println!("{with} yellow pixels with the balls and {without} without");
    assert!(
        with > without + 50,
        "{with} yellow pixels with the balls and {without} without"
    );
}

/// Refused, with nothing written: a name it would have to write as something it is not, and none.
#[test]
fn a_picture_it_cannot_write_is_refused() {
    let png = somewhere("c.png");
    for extra in [&["--pixels", &*png.to_string_lossy()][..], &["--pixels"]] {
        let out = dump(extra);
        assert_eq!(out.status.code(), Some(2), "{extra:?}");
        assert!(
            said(&out).contains("--pixels takes a .ppm file"),
            "{}",
            said(&out)
        );
    }
    assert!(!png.exists());
}
