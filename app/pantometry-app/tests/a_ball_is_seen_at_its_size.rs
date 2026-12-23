//! **The window draws a ball as wide as the run says it is.**
//!
//! It drew every body as a cross of one size on the screen, so nothing in a picture of balls said
//! whether two of them touched.
//!
//! # The ruler is in the picture
//!
//! Two small balls stand one metre either side of a large one, along the line across the view, so
//! all three are at one depth and a metre is the same number of pixels for each. The distance
//! between the small ones is then two metres however the camera frames them, and the large one has
//! to be its diameter by that ruler.
//!
//! # Not under `wasm32`, and not without an adapter
//!
//! It writes a file and renders it. A machine with no GPU skips, and says so.

#![cfg(not(target_family = "wasm"))]

/// The radius of the ball in the middle, in metres.
const RADIUS: f64 = 0.4;

#[test]
fn a_ball_is_as_wide_as_the_run_says() {
    // Across the view from the camera's opening azimuth of 0.7: level, and square to the eye.
    let (x, y) = (0.7f64.cos(), -(0.7f64.sin()));
    let run = format!(
        r#"{{"title":"balls","format":5,"frames":[{{"t":0.0,"readings":[],"panels":[
  {{"name":"balls","unit":"m/s","kind":"points","boxed":false,"bounds":[-1.2,-1.2,-1.2,1.2,1.2,1.2],
   "positions":[0,0,0,{x},{y},0,{},{},0,0,0,1],"values":[1,2,2,2],"radii":[{RADIUS},0.05,0.05,0.05],
   "bonds":[0,3]}}]}}]}}"#,
        -x, -y
    );
    let dir = std::env::temp_dir().join("pantometry-ball-test");
    std::fs::create_dir_all(&dir).expect("a temporary directory");
    let (file, shot) = (dir.join("balls.json"), dir.join("balls.ppm"));
    std::fs::write(&file, run).expect("the run writes");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_pantometry"))
        .args([
            "view",
            &file.to_string_lossy(),
            "--snapshot",
            &shot.to_string_lossy(),
        ])
        .output()
        .expect("the binary runs");
    let said =
        String::from_utf8_lossy(&out.stdout).into_owned() + &String::from_utf8_lossy(&out.stderr);
    if said.contains("no adapter") || said.contains("no GPU") {
        println!("SKIPPED a_ball_is_as_wide_as_the_run_says: no GPU adapter on this machine");
        return;
    }
    assert!(out.status.success(), "the render refused:\n{said}");

    let bytes = std::fs::read(&shot).expect("the snapshot is written");
    let header = b"P6\n1100 720\n255\n";
    assert!(bytes.starts_with(header), "not the PPM this reads");
    let (w, h) = (1100usize, 720usize);
    let pixel_at = |x: usize, y: usize| {
        let i = header.len() + 3 * (y * w + x);
        [bytes[i], bytes[i + 1], bytes[i + 2]]
    };
    let at = |x: usize| pixel_at(x, h / 2);
    // The row through all three centres: where it is a ball and where it is the background.
    let empty = at(0);
    let mut balls: Vec<(usize, usize)> = Vec::new();
    for x in 0..w {
        if at(x) == empty {
            continue;
        }
        match balls.last_mut() {
            Some((_, end)) if *end == x => *end = x + 1,
            _ => balls.push((x, x + 1)),
        }
    }
    assert_eq!(balls.len(), 3, "three balls on the middle row: {balls:?}");
    let middle = |(a, b): (usize, usize)| (a + b) as f64 / 2.0;
    let per_metre = (middle(balls[2]) - middle(balls[0])) / 2.0;
    let wide = (balls[1].1 - balls[1].0) as f64 / per_metre;
    println!("  {per_metre:.1} px to the metre, the ball is {wide:.4} m across: {balls:?}");
    // Its outline is a polygon of thirty-two sides, whose narrowest width is `cos(pi/32)` of the
    // circle's, and an edge is good to a pixel at each end.
    let pixel = 2.0 / per_metre;
    let narrow = (std::f64::consts::PI / 32.0).cos();
    assert!(
        wide < 2.0 * RADIUS + pixel && wide > 2.0 * RADIUS * narrow - pixel,
        "{wide} m across, and the run says {}",
        2.0 * RADIUS
    );

    // The fourth is a metre straight above the first and joined to it. The view is 0.4 down from
    // level, so the join runs up the middle column to `cos 0.4` of a metre and nothing breaks it.
    let up = (0.9 * 0.4f64.cos() * per_metre) as usize;
    for y in h / 2 - up..h / 2 {
        assert!(
            (w / 2 - 2..w / 2 + 2).any(|x| pixel_at(x, y) != empty),
            "the join stops {} px above the ball's middle",
            h / 2 - y
        );
    }
}
