//! **A section cuts lines in the world, before they are projected.** `segments_cut` is what the
//! GPU viewer draws a run's rays, bodies and bonds through when a section plane is set. A
//! [`viewer_core::Segment`] carries only screen positions, so the plane has to be applied to the
//! world points it was made from — and a piece is kept only when both its ends are.
//!
//! Held against counts read off the file directly: a traced bench's rays are vertex runs, and the
//! number of pieces with both ends on the kept side is a sum over the raw vertices that does not go
//! through the function under test.

use viewer_core::{segments, segments_cut, Camera, Framing, Panel, Run, Section};

fn load(name: &str) -> Run {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/runs")
        .join(name);
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    Run::from_json(&text).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The pieces of every ray with both ends on the kept side, counted from the file's vertices.
fn pieces_kept(starts: &[f64], vertices: &[f64], section: &Section) -> usize {
    let n = vertices.len() / 3;
    let at = |i: usize| [vertices[3 * i], vertices[3 * i + 1], vertices[3 * i + 2]];
    let mut kept = 0;
    for (k, start) in starts.iter().enumerate() {
        let from = *start as usize;
        let to = starts.get(k + 1).map_or(n, |s| *s as usize);
        for i in from..to.saturating_sub(1) {
            if section.keeps(at(i)) && section.keeps(at(i + 1)) {
                kept += 1;
            }
        }
    }
    kept
}

/// **The bench's rays, cut along the axis they travel.** Every plane keeps exactly the pieces
/// whose two ends it keeps; no plane is the uncut list; a plane past either end keeps all of it or
/// none of it, and the two sides of one plane never share a piece.
#[test]
fn a_section_keeps_the_pieces_on_its_kept_side() {
    let run = load("bench.json");
    let panel = run.frames[0]
        .panels
        .iter()
        .find(|p| matches!(p, Panel::Paths { .. }))
        .expect("the bench has rays");
    let Panel::Paths {
        starts,
        vertices,
        bounds,
        ..
    } = panel
    else {
        unreachable!()
    };
    assert!(
        panel.placed_vertices().len() == vertices.len() / 3
            && panel
                .placed_vertices()
                .iter()
                .enumerate()
                .all(|(i, p)| *p == [vertices[3 * i], vertices[3 * i + 1], vertices[3 * i + 2]]),
        "the bench is not placed, so its file vertices are where it is drawn"
    );
    let framing = Framing::of(run.framing_of(panel.name()).unwrap());
    let camera = Camera::default();
    let span = run.scale_of(panel.name()).expect("the bench is in the run");
    let cut = |s: Option<&Section>| segments_cut(panel, &camera, &framing, 1.5, span, s).len();

    let all = segments(panel, &camera, &framing, 1.5, span).len();
    assert_eq!(cut(None), all, "no section is the uncut list");
    assert!(all > 500, "only {all} pieces: the bench did not load");

    // z is the bench's optical axis, so a plane across it cuts every ray.
    let (lo, hi) = (bounds[2], bounds[5]);
    let mut split = 0;
    let mut both = false;
    let (mut was_below, mut was_above) = (0, all);
    for f in [0.1, 0.3, 0.5, 0.7, 0.9] {
        let at = lo + f * (hi - lo);
        let below = Section {
            axis: 2,
            at,
            above: true,
        };
        let above = Section {
            axis: 2,
            at,
            above: false,
        };
        let (b, a) = (cut(Some(&below)), cut(Some(&above)));
        assert_eq!(
            b,
            pieces_kept(starts, vertices, &below),
            "z {at}, +z cut away"
        );
        assert_eq!(
            a,
            pieces_kept(starts, vertices, &above),
            "z {at}, -z cut away"
        );
        // A piece is on one side, the other, or across the plane and in neither.
        assert!(
            b + a <= all,
            "z {at}: {b} + {a} of {all}, a piece on both sides"
        );
        // Moving the plane on along z only ever adds to the side behind it and takes from the
        // side ahead -- which the first ray piece, longer than a tenth of the bench, makes the
        // only thing to say about the first plane.
        assert!(
            b >= was_below && a <= was_above,
            "z {at}: {b} behind (was {was_below}), {a} ahead (was {was_above})"
        );
        (was_below, was_above) = (b, a);
        both |= b > 0 && a > 0;
        split += all - a - b;
    }
    assert!(
        both,
        "no plane inside the bench kept something on both sides"
    );
    assert!(
        split > 0,
        "no piece crossed any of five planes, so none was dropped for it"
    );

    let beyond = Section {
        axis: 2,
        at: hi + 1.0,
        above: true,
    };
    assert_eq!(
        cut(Some(&beyond)),
        all,
        "a plane past the far end cuts nothing"
    );
    let before = Section {
        axis: 2,
        at: lo - 1.0,
        above: true,
    };
    assert_eq!(
        cut(Some(&before)),
        0,
        "a plane before the near end cuts all of it"
    );
}

/// **A body's cross goes with its body**: two bodies either side of a plane leave one cross,
/// which is two segments, and a bond between them leaves the half on the kept side.
#[test]
fn a_body_and_half_a_bond_stay_on_the_kept_side() {
    let json = r#"{"format": 3, "title": "two beads", "frames": [{"t": 0, "panels": [
        {"name": "beads", "unit": "K", "kind": "points", "boxed": false,
         "bounds": [0, 0, 0, 0.01, 0.01, 0.01],
         "positions": [0.002, 0.005, 0.005, 0.008, 0.005, 0.005],
         "values": [1, 2]}], "readings": []}]}"#;
    let bonded = json.replace(
        r#""values": [1, 2]}"#,
        r#""values": [1, 2], "bonds": [0, 1]}"#,
    );
    for (json, bonds) in [(json.to_string(), 0), (bonded, 2)] {
        let run = Run::from_json(&json).expect("the run parses");
        let panel = &run.frames[0].panels[0];
        let framing = Framing::of(run.framing_of("beads").unwrap());
        let camera = Camera::default();
        let span = (1.0, 2.0);
        let cut = |s: Option<&Section>| segments_cut(panel, &camera, &framing, 1.5, span, s).len();
        assert_eq!(cut(None), 4 + bonds, "two crosses and {bonds} half-bonds");
        for above in [true, false] {
            let s = Section {
                axis: 0,
                at: 0.005,
                above,
            };
            assert_eq!(
                cut(Some(&s)),
                2 + bonds / 2,
                "x 5 mm, above {above}: one cross and the kept half of the bond"
            );
        }
    }
}

/// **A stroke is ended on the plane**, at the point a parameter written by hand gives, and the two
/// sides' pieces of it meet there: what the browser's canvas draws, which has no pixel shader.
#[test]
fn a_segment_is_ended_where_it_crosses() {
    // From (1, 10, -2) to (5, 2, 6) crosses z = 0 a quarter of the way along: (2, 8, 0).
    let (a, b) = ([1.0, 10.0, -2.0], [5.0, 2.0, 6.0]);
    let plane = |above| Section {
        axis: 2,
        at: 0.0,
        above,
    };
    let meet = [2.0, 8.0, 0.0];
    assert_eq!(plane(true).clip(a, b), Some((a, meet)));
    assert_eq!(plane(false).clip(a, b), Some((meet, b)));
    // The order the ends were given in is the order they come back in.
    assert_eq!(plane(true).clip(b, a), Some((meet, a)));
    assert_eq!(plane(false).clip(b, a), Some((b, meet)));

    // Wholly on one side: whole there, and nothing on the other.
    let (low, high) = ([0.0, 0.0, -3.0], [9.0, 0.0, -1.0]);
    assert_eq!(plane(true).clip(low, high), Some((low, high)));
    assert_eq!(plane(false).clip(low, high), None);
    // Lying in the plane it is kept by both, as a point on it is.
    let (p, q) = ([0.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
    assert_eq!(plane(true).clip(p, q), Some((p, q)));
    assert_eq!(plane(false).clip(p, q), Some((p, q)));
    // On no side: a coordinate that is not a number, on the plane's axis or off it.
    for axis in 0..3 {
        for bad in [f64::NAN, f64::INFINITY] {
            let mut broken = a;
            broken[axis] = bad;
            assert_eq!(plane(true).clip(broken, b), None, "axis {axis} {bad}");
            assert_eq!(plane(false).clip(b, broken), None, "axis {axis} {bad}");
        }
    }
    // And the new end is one `keeps` keeps, for a crossing no f64 holds.
    for axis in 0..3 {
        for above in [true, false] {
            let s = Section {
                axis,
                at: 0.1,
                above,
            };
            let (from, to) = s
                .clip([-0.3; 3], [0.7, 0.9, 1.1])
                .expect("it crosses 0.1 on every axis");
            assert!(s.keeps(from) && s.keeps(to), "axis {axis} above {above}");
        }
    }
}

/// How a flag and the browser's page write a plane, and the words both print back.
#[test]
fn a_section_reads_as_it_is_written() {
    let read = |word: &str| Section::read(word).map(|s| (s.axis, s.at, s.above));
    assert_eq!(read("z,6"), Some((2, 6.0 * 1e-3, true)));
    assert_eq!(read("+y,-2.5"), Some((1, -2.5 * 1e-3, true)));
    assert_eq!(read("-x, 1e1"), Some((0, 10.0 * 1e-3, false)));
    for word in [
        "", "z", "6", "w,3", "z,", "z,six", "z,nan", "z,inf", "--z,1", "z,1,2", "Z,1",
    ] {
        assert_eq!(read(word), None, "{word:?} reads as a plane");
    }
    assert_eq!(
        Section::read("-y,2.5").unwrap().said(),
        "section in y at 2.5000 mm, the -y side cut away"
    );
}
