//! **A straight edge is drawn straight, to a quarter of a pixel.**
//!
//! The viewer decided each pixel by one sample at its centre, so the edge of a solid was a
//! staircase one pixel high. It takes four samples a pixel now.
//!
//! # What is measured, and against what
//!
//! A flat plate, turned a little so that its top and bottom edges cross rows of pixels. A camera
//! draws a straight edge as a straight edge, so the plate's height on the screen is exactly linear
//! along it: `h(x) = a + b x`, whatever `a` and `b` the camera makes them. The height is measured in
//! each column by adding up how much of each pixel is plate, and what is left after the best line is
//! what the sampling got wrong.
//!
//! That has a size worked out beforehand. Samples `1/n` of a pixel apart up the column round each of
//! the two edges to the nearest `1/n`, an error spread evenly over that and so of standard deviation
//! `1/(n sqrt 12)`; two edges make it `sqrt 2` larger. One sample a pixel is **0.408** and four are
//! **0.102**. The bound is what two would leave, 0.204, which is between them and is neither's.
//!
//! # Not under `wasm32`, and not without an adapter
//!
//! It writes a file and renders it. A machine with no GPU skips, and says so.

#![cfg(not(target_family = "wasm"))]

/// A plate in the plane facing the camera's `-y` view, tilted by 0.13 in 1.2: an edge that crosses
/// about one row in nine columns, which no row of the grid is parallel to.
const RUN: &str = r#"{"title":"edge","format":2,"frames":[{"t":0.0,"readings":[],"panels":[
  {"name":"plate","unit":"n","kind":"surface","bounds":[-1,-1,-1,1,1,1],
   "positions":[-0.6,0,-0.365, 0.6,0,-0.235, 0.6,0,0.365, -0.6,0,0.235],
   "triangles":[0,1,2, 0,2,3],"values":[1,1,1,1]}]}]}"#;

#[test]
fn a_tilted_plate_has_straight_edges() {
    let dir = std::env::temp_dir().join("pantometry-edge-test");
    std::fs::create_dir_all(&dir).expect("a temporary directory");
    let run = dir.join("edge.json");
    let shot = dir.join("edge.ppm");
    std::fs::write(&run, RUN).expect("the run writes");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_pantometry"))
        .args([
            "view",
            &run.to_string_lossy(),
            "--snapshot",
            &shot.to_string_lossy(),
        ])
        .output()
        .expect("the binary runs");
    let said =
        String::from_utf8_lossy(&out.stdout).into_owned() + &String::from_utf8_lossy(&out.stderr);
    if said.contains("no adapter") || said.contains("no GPU") {
        println!("SKIPPED a_tilted_plate_has_straight_edges: no GPU adapter on this machine");
        return;
    }
    assert!(out.status.success(), "the render refused:\n{said}");

    let bytes = std::fs::read(&shot).expect("the snapshot is written");
    let header = b"P6\n1100 720\n255\n";
    assert!(bytes.starts_with(header), "not the PPM this reads");
    let (w, h) = (1100usize, 720usize);
    // The samples are averaged as light and the file is sRGB, so back to light first.
    let at = |x: usize, y: usize| {
        let i = header.len() + 3 * (y * w + x);
        [0, 1, 2].map(|c| {
            let v = bytes[i + c] as f64 / 255.0;
            if v <= 0.04045 {
                v / 12.92
            } else {
                ((v + 0.055) / 1.055).powf(2.4)
            }
        })
    };
    let (empty, plate) = (at(0, 0), at(w / 2, h / 2));
    let from = [0, 1, 2].map(|c| plate[c] - empty[c]);
    let length = from.iter().map(|d| d * d).sum::<f64>();
    assert!(length > 1e-3, "no plate in the middle of the frame");
    // How much of a pixel is plate: where its colour is on the way from empty to plate.
    let cover = |x: usize, y: usize| {
        let c = at(x, y);
        (0..3).map(|k| (c[k] - empty[k]) * from[k]).sum::<f64>() / length
    };

    // The columns clear of the plate's ends, and the rows clear of the legend.
    let (mut heights, mut part) = (Vec::new(), 0usize);
    for x in w * 45 / 100..w * 55 / 100 {
        let mut height = 0.0;
        for y in h / 5..h * 4 / 5 {
            let c = cover(x, y);
            // Four samples make four steps, and eight bits of sRGB round one by far less.
            let quarters = c * 4.0;
            assert!(
                (quarters - quarters.round()).abs() < 0.1,
                "pixel {x},{y} is {c:.3} plate, which is no number of samples out of four"
            );
            part += usize::from(c > 0.1 && c < 0.9);
            height += c;
        }
        heights.push(height);
    }
    let n = heights.len() as f64;
    let mean_x = (n - 1.0) / 2.0;
    let mean_h = heights.iter().sum::<f64>() / n;
    let (mut sxy, mut sxx) = (0.0, 0.0);
    for (i, height) in heights.iter().enumerate() {
        sxy += (i as f64 - mean_x) * (height - mean_h);
        sxx += (i as f64 - mean_x) * (i as f64 - mean_x);
    }
    let slope = sxy / sxx;
    let rms = (heights
        .iter()
        .enumerate()
        .map(|(i, height)| (height - mean_h - slope * (i as f64 - mean_x)).powi(2))
        .sum::<f64>()
        / n)
        .sqrt();
    println!(
        "  {} columns, {mean_h:.1} px high, {part} pixels part covered, {rms:.3} px off straight",
        heights.len()
    );
    assert!(mean_h > 50.0, "a plate {mean_h} px high is not the plate");
    assert!(part > 0, "no pixel is part plate, so one sample decided it");
    let two_samples = (2.0f64 / 12.0).sqrt() / 2.0;
    assert!(
        rms < two_samples,
        "the edges are {rms:.3} px off straight; four samples leave 0.102 and one leaves 0.408"
    );
}
