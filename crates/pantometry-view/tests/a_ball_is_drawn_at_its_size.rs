//! **A body whose size the run says is drawn at that size, in every file this crate writes.**
//!
//! Three balls of three sizes, two of them touching. What a picture gets wrong is then a length:
//! the extent of a mesh, or the ratio of a circle to the distance between two centres.

use pantometry_scene::{Frame, Panel, PanelData, Placed};
use pantometry_view::{data, filmstrip, gltf, mesh, report, usd, vtk};

/// Two that touch along x, and a small one a metre up.
const AT: [[f64; 3]; 3] = [[0.0, 0.0, 0.3], [0.5, 0.0, 0.3], [0.0, 0.0, 1.3]];
const RADII: [f64; 3] = [0.3, 0.2, 0.05];

fn frame(at: [[f64; 3]; 3], radii: &[f64]) -> Frame {
    Frame {
        time_s: 0.0,
        panels: vec![Panel {
            name: "balls".into(),
            unit: "m/s",
            place: Placed::HERE,
            of: None,
            data: PanelData::Points {
                positions: at.to_vec(),
                values: vec![1.0, 2.0, 3.0],
                bounds: [-0.5, -0.5, 0.0, 1.0, 0.5, 1.5],
                boxed: false,
                labels: Vec::new(),
                bonds: Vec::new(),
                radii: radii.to_vec(),
            },
        }],
        readings: Vec::new(),
    }
}

/// Every number in a piece of text, in order.
fn numbers(s: &str) -> Vec<f64> {
    s.split(|c: char| !(c.is_ascii_digit() || "+-.eE".contains(c)))
        .filter_map(|w| w.parse().ok())
        .collect()
}

/// What is between `from` and the next `to`.
fn between<'a>(s: &'a str, from: &str, to: &str) -> &'a str {
    let start = s.find(from).unwrap_or_else(|| panic!("no {from}")) + from.len();
    &s[start..start + s[start..].find(to).unwrap_or_else(|| panic!("no {to}"))]
}

/// **The volume the triangles enclose is the one those facets have, and it is positive.**
///
/// A sphere of `R` rings and `S` sectors is a stack of frustums on regular `S`-gons, so what it
/// encloses is a sum of `h/3 (A1 + A2 + sqrt(A1 A2))` with nothing approximate in it. The sign is
/// the winding: every ball was wound inside out, and its volume came out minus this.
#[test]
fn a_ball_is_wound_outward_and_encloses_what_its_facets_do() {
    for (rings, sectors) in [mesh::SPHERE, mesh::BALL] {
        let ball = mesh::sized_spheres(&AT, &RADII, (rings, sectors));
        let corners = 6 * rings * sectors;
        assert_eq!(ball.indices.len(), RADII.len() * corners);
        let around = sectors as f64 / 2.0 * (std::f64::consts::TAU / sectors as f64).sin();
        let phi = |k: usize| std::f64::consts::PI * k as f64 / rings as f64;
        let area = |k: usize| around * phi(k).sin() * phi(k).sin();
        let unit: f64 = (0..rings)
            .map(|i| {
                let (lower, upper) = (area(i), area(i + 1));
                (phi(i).cos() - phi(i + 1).cos()) / 3.0 * (lower + upper + (lower * upper).sqrt())
            })
            .sum();
        for (b, radius) in RADII.iter().enumerate() {
            let mut volume = 0.0;
            for t in ball.indices[b * corners..(b + 1) * corners].chunks(3) {
                let p = |k: usize| {
                    let q = ball.positions[t[k] as usize];
                    [0, 1, 2].map(|a| f64::from(q[a]) - AT[b][a])
                };
                let (a, c, d) = (p(0), p(1), p(2));
                volume += (a[0] * (c[1] * d[2] - c[2] * d[1])
                    + a[1] * (c[2] * d[0] - c[0] * d[2])
                    + a[2] * (c[0] * d[1] - c[1] * d[0]))
                    / 6.0;
            }
            let off = (volume / (unit * radius * radius * radius) - 1.0).abs();
            // Vertices are `f32` a metre from the origin: 6e-8 m on 0.05 m, three times in a volume.
            assert!(
                off < 4e-6,
                "ball {b} encloses {volume:e}, off its {rings} by {sectors} facets by {off:e}"
            );
        }
    }
}

#[test]
fn every_file_says_the_size() {
    let run = [frame(AT, &RADII)];
    let json = data::to_json("balls", &run);
    assert_eq!(numbers(between(&json, "\"radii\": [", "]")), RADII);

    // The extent of the first ball, in the numbers each format writes its vertices as.
    let doc = usd::usda("balls", &run).document;
    let points = numbers(between(&doc, "points.timeSamples = {", "}"));
    let points: Vec<f64> = points[1..].to_vec();
    let each = points.len() / 3;
    assert_eq!(each % 3, 0, "the time, then three numbers a vertex");
    for (b, r) in RADII.iter().enumerate() {
        let mine = &points[b * each..(b + 1) * each];
        // The axis the rings are stacked along, which reaches both poles exactly.
        let reach = (0..3)
            .map(|a| {
                let along = mine.iter().skip(a).step_by(3);
                along.clone().copied().fold(f64::MIN, f64::max)
                    - along.copied().fold(f64::MAX, f64::min)
            })
            .fold(0.0, f64::max);
        assert!(
            (reach - 2.0 * r).abs() < 1e-6,
            "ball {b} is {reach} m across in the USD, not {}",
            2.0 * r
        );
    }

    let doc = gltf::gltf("balls", &run[0]);
    assert!(
        !doc.notes.iter().any(|n| n.contains("radius")),
        "a size the run carries is not a convention to own up to: {:?}",
        doc.notes
    );
    let page = report::html("balls", &run);
    assert_eq!(numbers(between(&page, "\"q\":[", "]")), RADII);

    let files = vtk::vtk(&run[0], "balls");
    // What is in the array is `vtk_is_vtk`'s, which has a decoder.
    assert!(files.datasets[0].document.contains("Name=\"radius [m]\""));
}

/// **A ball that touches another in the run touches it in the strip.**
///
/// The strip's projection is parallel, so whatever its scale `s` and its angles, the three axes'
/// projections have squares that add to `2 s^2`. That gives the scale off the picture itself: three
/// bodies moved by one each along the axes from a fourth.
#[test]
fn the_strip_draws_circles_to_its_own_scale() {
    let mut run = frame(AT, &RADII);
    let PanelData::Points {
        positions,
        values,
        radii,
        ..
    } = &mut run.panels[0].data
    else {
        unreachable!()
    };
    *positions = vec![[0.0; 3], [0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]];
    *values = vec![1.0, 2.0, 3.0, 4.0];
    *radii = vec![0.3, 0.2, 0.1, 0.05];
    let svg = filmstrip::svg("balls", &[run.clone()], 1);
    let circles: Vec<[f64; 3]> = svg
        .split("<circle ")
        .skip(1)
        .map(|c| ["cx='", "cy='", " r='"].map(|k| between(c, k, "'").parse().unwrap()))
        .collect();
    assert_eq!(circles.len(), 4, "one circle a body");
    // Largest first is the order the bodies are in.
    let mut by_size = circles;
    by_size.sort_by(|a, b| b[2].total_cmp(&a[2]));
    let o = by_size[0];
    let sum: f64 = by_size[1..]
        .iter()
        .map(|c| (c[0] - o[0]).powi(2) + (c[1] - o[1]).powi(2))
        .sum();
    let per_metre = (sum / 2.0).sqrt() / 0.5;
    for (c, r) in by_size.iter().zip([0.3, 0.2, 0.1, 0.05]) {
        // Two decimals in the file: 0.005 on each number, and the scale is good to 0.03 a metre.
        assert!(
            (c[2] - r * per_metre).abs() < 0.02,
            "a ball of {r} m is {} across a strip of {per_metre} to the metre",
            c[2]
        );
    }
}

/// A run without sizes is drawn as it was: at a convention, and saying so.
#[test]
fn a_body_without_a_size_gets_a_convention_that_says_so() {
    let run = [frame(AT, &[])];
    assert!(!data::to_json("balls", &run).contains("radii"));
    assert!(!report::html("balls", &run).contains("\"q\":["));
    for notes in [
        gltf::gltf("balls", &run[0]).notes,
        usd::usda("balls", &run).notes,
    ] {
        assert!(notes.iter().any(|n| n.contains("radius")), "{notes:?}");
    }
    let files = vtk::vtk(&run[0], "balls");
    assert!(!files.datasets[0].document.contains("radius [m]"));
}

/// **A ball keeps its size while its neighbour leaves.** The convention is a share of the distance
/// between bodies, so a size taken from it would grow; the run's own must not.
#[test]
fn a_ball_does_not_swell_as_another_moves_off() {
    let mut away = AT;
    away[1][0] = 40.0;
    let doc = usd::usda("balls", &[frame(AT, &RADII), frame(away, &RADII)]).document;
    let samples = between(&doc, "points.timeSamples = {", "}");
    let lists: Vec<Vec<f64>> = samples
        .split('[')
        .skip(1)
        .map(|s| numbers(s.split(']').next().unwrap()))
        .collect();
    assert_eq!(lists.len(), 2);
    let each = lists[0].len() / 3;
    assert_eq!(
        lists[0][..each],
        lists[1][..each],
        "the ball that stayed put is the same vertices"
    );
}
