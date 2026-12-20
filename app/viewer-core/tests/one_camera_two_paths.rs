//! **The matrix and the projection are the same camera.**
//!
//! A 2D painter walks points through [`Camera::project`]; a GPU multiplies every vertex by
//! [`Camera::matrix`]. The editor does both in one viewport — shaded surfaces underneath, labels
//! and a colour bar and a probe on top — so a disagreement between them is not a rounding
//! curiosity, it is a caption pointing at empty space.
//!
//! This is a consistency check and says so. It is not a claim about whether the projection is
//! *right*; it is the claim that there is only one of it.

use viewer_core::{Camera, Framing};

/// `m` is column-major, so `m[4 * column + row]`. `p` is already framing-local.
fn apply(m: &[f32; 16], p: [f32; 3]) -> [f64; 4] {
    let mut out = [0.0f64; 4];
    for row in 0..4 {
        out[row] = (0..3)
            .map(|c| m[4 * c + row] as f64 * p[c] as f64)
            .sum::<f64>()
            + m[4 * 3 + row] as f64;
    }
    out
}

/// A spread of cameras and framings, so agreement is not an accident of one arrangement.
fn cases() -> Vec<(Camera, Framing, f64)> {
    let mut out = Vec::new();
    // The last two are straight down and straight up, which the elevation can now reach.
    let poles = std::f64::consts::FRAC_PI_2;
    for (az, el) in [
        (0.0, 0.0),
        (0.7, 0.4),
        (-2.1, -1.3),
        (3.0, 1.49),
        (0.3, poles),
        (-1.1, -poles),
    ] {
        for distance in [1.2, 2.5, 9.0] {
            for scale in [0.5, 1.0, 4.0] {
                for (centre, span) in [
                    ([0.0, 0.0, 0.0], 1.0),
                    ([0.04, -0.011, 0.2], 0.009),
                    ([-3.0, 12.0, 0.5], 4.4),
                ] {
                    for aspect in [0.5, 1.0, 2.37] {
                        out.push((
                            Camera {
                                azimuth: az,
                                elevation: el,
                                distance,
                                scale,
                            },
                            Framing { centre, span },
                            aspect,
                        ));
                    }
                }
            }
        }
    }
    out
}

/// Points spread over and outside the framed box, in each framing's own units.
fn points(frame: &Framing) -> Vec<[f64; 3]> {
    let mut out = Vec::new();
    for fx in [-0.5, -0.13, 0.0, 0.37, 0.5, 1.4] {
        for fy in [-0.5, 0.0, 0.29, 0.5] {
            for fz in [-0.5, 0.0, 0.5] {
                out.push([
                    frame.centre[0] + fx * frame.span,
                    frame.centre[1] + fy * frame.span,
                    frame.centre[2] + fz * frame.span,
                ]);
            }
        }
    }
    out
}

/// `x/w` and `y/w` from the matrix are `project`'s `x` and `y`; `w` is its depth.
#[test]
fn the_matrix_and_the_projection_agree() {
    let mut worst = 0.0f64;
    let mut worst_at = String::new();
    let mut checked = 0usize;

    for (camera, frame, aspect) in cases() {
        let m = camera.matrix(aspect);
        for p in points(&frame) {
            let q = camera.project(p, &frame, aspect);
            let c = apply(&m, frame.local(p));

            // `project` clamps its divisor at the near plane where the matrix does not, because a
            // painter has nothing to clip against. Those points are the near-plane cases and the
            // GPU discards them; comparing them would be comparing a clamp to a clip.
            if c[3] <= Camera::NEAR {
                continue;
            }
            checked += 1;

            // Relative to the scale of the picture, which is order one — an absolute tolerance
            // here would be a tolerance about `scale`, and `scale` runs over a factor of eight.
            for (got, want) in [(c[0] / c[3], q.x), (c[1] / c[3], q.y), (c[3], q.depth)] {
                let e = (got - want).abs() / want.abs().max(1.0);
                if e > worst {
                    worst = e;
                    worst_at = format!("{camera:?} {frame:?} aspect {aspect} at {p:?}");
                }
            }
        }
    }

    println!("  {checked} points, worst relative disagreement {worst:.3e}");
    assert!(
        checked > 5_000,
        "the sweep has to actually sweep: {checked}"
    );
    // The two expressions differ only in the order they multiply the same terms, and the matrix
    // rounds to `f32` on the way out. `f32` carries about `6e-8`, and a few operations of it is
    // the whole budget — this is not a physics tolerance, it is the width of the type.
    assert!(
        worst < 1e-6,
        "the matrix and the projection are different cameras: {worst:.3e} at {worst_at}"
    );
}

/// Depth into the buffer: `-1` at the near plane, `1` at the far one, and monotone between.
#[test]
fn the_depth_buffer_runs_the_right_way() {
    let camera = Camera::default();
    let m = camera.matrix(1.0);

    // Straight down the view direction, so `w` is the only thing changing.
    let ndc_at = |depth: f64| {
        // A point `t` along the view direction has `w = t + distance`, so solve for `t`. The view
        // direction is the matrix's own `w` row, which is the third rotation row.
        let t = depth - camera.distance;
        let dir = [m[3], m[7], m[11]];
        let c = apply(
            &m,
            [dir[0] * t as f32, dir[1] * t as f32, dir[2] * t as f32],
        );
        c[2] / c[3]
    };

    let near = ndc_at(Camera::NEAR);
    let far = ndc_at(camera.far());
    assert!(
        (near + 1.0).abs() < 1e-5,
        "the near plane is not at -1: {near}"
    );
    assert!((far - 1.0).abs() < 1e-5, "the far plane is not at 1: {far}");

    let mut previous = f64::NEG_INFINITY;
    for i in 0..64 {
        let depth = Camera::NEAR + (camera.far() - Camera::NEAR) * i as f64 / 63.0;
        let z = ndc_at(depth);
        assert!(
            z > previous,
            "depth {depth} went backwards: {z} after {previous}"
        );
        previous = z;
    }
}

/// **A metre at the framing's centre is the length the projection's own constants say.**
///
/// `Camera::project` divides by the depth and multiplies by `0.6 * scale`, and at the centre the
/// depth is the camera's distance, so one metre square to the view is `0.6 * scale / (distance *
/// aspect * span)` of the width-relative device `x`. That is a closed form read off the
/// projection's definition, and `across_per_metre` measures it a different way -- by projecting
/// two points -- so the two agreeing over every case says the measurement probes where it says.
///
/// And the same length **upright**: a metre along the screen's own up direction, taken from the
/// matrix's second row, covers `aspect` times as much device `y`, which is the same number of
/// pixels. A ruler that read differently turned on its side would not be one ruler.
///
/// The floor is f64 rounding through a dozen operations on order-one numbers, so `1e-12`.
#[test]
fn a_metre_at_the_centre_is_what_the_projection_says() {
    for (camera, frame, aspect) in cases() {
        let per = camera
            .across_per_metre(&frame, aspect)
            .expect("the centre of every framing here is inside the clip planes");
        let closed = 0.6 * camera.scale / (camera.distance * aspect * frame.span);
        assert!(
            (per - closed).abs() <= 1e-12 * closed,
            "{per:e} per metre across, against {closed:e} from the projection's constants, for \
             {camera:?} on {frame:?} at {aspect}"
        );

        let m = camera.matrix(aspect);
        let up = [m[1] as f64, m[5] as f64, m[9] as f64];
        let norm = (up[0] * up[0] + up[1] * up[1] + up[2] * up[2]).sqrt();
        let probe = frame.span;
        let c = frame.centre;
        let a = camera.project(c, &frame, aspect);
        let b = camera.project(
            [
                c[0] + probe * up[0] / norm,
                c[1] + probe * up[1] / norm,
                c[2] + probe * up[2] / norm,
            ],
            &frame,
            aspect,
        );
        let upright = (b.y - a.y) / probe / aspect;
        // The direction came through an `f32` matrix, so its floor is that type's rounding.
        assert!(
            (upright - per).abs() <= 1e-6 * per,
            "a metre upright is {upright:e} and across {per:e}, for {camera:?} at {aspect}"
        );
    }
}

/// **A ray lands on the pixel it left.** `Camera::ray` is `Camera::project` read backwards, and a
/// viewport picks with the one and draws with the other: points along the ray through a pixel,
/// from just past the near plane to the far one, all project back onto that pixel.
///
/// Two closed forms beside the round trip. The eye is `distance` spans from the framing's centre,
/// which is how far `project` puts it; and the ray through the middle of the screen passes through
/// the centre itself, so its distance from the ray is zero to rounding.
///
/// The floor is f64 rounding through a dozen operations, scaled by the picture: a point a span
/// across is order one in device units, so `1e-12` relative to that.
#[test]
fn a_ray_lands_on_the_pixel_it_left() {
    let mut checked = 0usize;
    let mut worst = 0.0f64;
    for (camera, frame, aspect) in cases() {
        let middle = camera.ray(0.0, 0.0, &frame, aspect);
        let to_eye = [
            middle.origin[0] - frame.centre[0],
            middle.origin[1] - frame.centre[1],
            middle.origin[2] - frame.centre[2],
        ];
        let eye_at = (to_eye[0] * to_eye[0] + to_eye[1] * to_eye[1] + to_eye[2] * to_eye[2]).sqrt();
        assert!(
            (eye_at - camera.distance * frame.span).abs() <= 1e-12 * camera.distance * frame.span,
            "the eye is {eye_at:e} from the centre and project puts it {:e}, for {camera:?}",
            camera.distance * frame.span
        );
        // The centre's distance from the middle ray: |to_eye x direction|.
        let d = middle.direction;
        let cross = [
            to_eye[1] * d[2] - to_eye[2] * d[1],
            to_eye[2] * d[0] - to_eye[0] * d[2],
            to_eye[0] * d[1] - to_eye[1] * d[0],
        ];
        let off = (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
        assert!(
            off <= 1e-12 * frame.span,
            "the middle ray misses the framing's centre by {off:e} m, for {camera:?} on {frame:?}"
        );

        for x in [-0.97, -0.4, 0.0, 0.31, 0.9] {
            for y in [-0.88, -0.2, 0.0, 0.55, 0.99] {
                let ray = camera.ray(x, y, &frame, aspect);
                let [a, b, c] = ray.direction;
                let length = (a * a + b * b + c * c).sqrt();
                assert!(
                    (length - 1.0).abs() < 1e-14,
                    "a direction of length {length}"
                );
                let mut previous = f64::NEG_INFINITY;
                for step in 1..=16 {
                    // From the near plane out to the far one, in metres along the ray: depth is
                    // in spans and grows at most one span per span travelled.
                    let t = frame.span * camera.far() * step as f64 / 16.0;
                    let p = [
                        ray.origin[0] + t * ray.direction[0],
                        ray.origin[1] + t * ray.direction[1],
                        ray.origin[2] + t * ray.direction[2],
                    ];
                    let q = camera.project(p, &frame, aspect);
                    if q.depth <= Camera::NEAR {
                        continue;
                    }
                    checked += 1;
                    let e = (q.x - x).abs().max((q.y - y).abs());
                    worst = worst.max(e);
                    assert!(
                        e <= 1e-12,
                        "{t:e} m along the ray through ({x}, {y}) projects to ({}, {}), for \
                         {camera:?} on {frame:?} at {aspect}",
                        q.x,
                        q.y
                    );
                    assert!(q.depth > previous, "depth fell along the ray");
                    previous = q.depth;
                }
            }
        }
    }
    println!("  {checked} points back on their pixels, worst {worst:.3e}");
    assert!(
        checked > 50_000,
        "the sweep has to actually sweep: {checked}"
    );
}
