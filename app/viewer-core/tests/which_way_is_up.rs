//! **The picture is right-handed, with `z` up.**
//!
//! A scene's gravity pulls along `−z` and its turns are right-handed, so those are the two things
//! a camera has to get right before anything else it draws means what it says. The camera got
//! neither: it put `y` up the screen and `z` into it, so every picture was the mirror image of the
//! scene, and at the angles every scene opens on a ball falling along `−z` moved up the screen.
//!
//! Every check here goes through [`Camera::project`] or [`Camera::ray`], the two functions the
//! drawing and the picking use, and none through the rotation they share: a test of the rotation
//! against itself would pass with the old one as readily as with the new.

use std::f64::consts::FRAC_PI_2;
use viewer_core::{Camera, Framing, StandardView};

fn frame() -> Framing {
    Framing {
        centre: [0.2, -0.1, 0.05],
        span: 0.3,
    }
}

/// Where a small step from the centre along each axis lands: `[right, up, towards the eye]`,
/// unnormalised. The step is small enough that the perspective divide is the centre's, so the
/// three are the columns of the camera's rotation up to one positive factor. Per span, not per
/// metre, because a span is the unit the projection works in.
fn images(camera: &Camera) -> [[f64; 3]; 3] {
    let f = frame();
    // Central, because a one-sided step carries the perspective divide's first-order change: the
    // three isometric lengths came out 4.6e-7 apart that way, which is that and not the camera.
    let h = 1e-5 * f.span;
    [0, 1, 2].map(|i| {
        let (mut a, mut b) = (f.centre, f.centre);
        a[i] -= h;
        b[i] += h;
        let (p, q) = (camera.project(a, &f, 1.0), camera.project(b, &f, 1.0));
        let per = 2.0 * h / f.span;
        [
            (q.x - p.x) / per,
            (q.y - p.y) / per,
            -(q.depth - p.depth) / per,
        ]
    })
}

fn det(m: [[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / n, v[1] / n, v[2] / n]
}

fn cameras() -> Vec<Camera> {
    let mut out = vec![Camera::default()];
    for az in [-3.0, -1.2, 0.0, 0.7, 2.4] {
        for el in [-FRAC_PI_2, -0.9, 0.0, 0.4, 1.3, FRAC_PI_2] {
            out.push(Camera {
                azimuth: az,
                elevation: el,
                ..Camera::default()
            });
        }
    }
    out
}

/// **Right-handed at every angle, and `z` up whenever the eye is not straight above or below.**
///
/// The determinant of the three axes' images is `+1` for a right-handed picture and `−1` for a
/// mirror image; the old camera gave `−1` everywhere, which no rotation of the eye can fix. Then
/// `+z` goes up the screen and does not lean sideways, so a body falling along `−z` falls straight
/// down it — at the camera every scene opens on, it used to go up by `0.30` of its length.
#[test]
fn the_picture_is_right_handed_with_z_up() {
    for camera in cameras() {
        let m = images(&camera);
        let scale = 0.6 * camera.scale / camera.distance;
        let d = det(m.map(|v| [v[0] / scale, v[1] / scale, v[2]]));
        assert!((d - 1.0).abs() < 1e-6, "{camera:?}: determinant {d}");

        // Each axis's image, divided by the perspective factor, is a unit vector: the projection
        // is a rotation at the centre and not a shear.
        for (i, v) in m.iter().enumerate() {
            let flat = (v[0] * v[0] + v[1] * v[1]).sqrt() / scale;
            let deep = v[2];
            let n = (flat * flat + deep * deep).sqrt();
            assert!(
                (n - 1.0).abs() < 1e-6,
                "{camera:?}: axis {i} has length {n}"
            );
        }

        if camera.elevation.abs() < FRAC_PI_2 - 1e-9 {
            let z = m[2];
            assert!(z[1] > 0.0, "{camera:?}: +z goes {z:?}");
            assert!(z[0].abs() < 1e-9, "{camera:?}: +z leans {z:?}");
        }
    }
}

/// **The axes a triad is drawn from are the axes the picture is drawn with**, signs and all.
#[test]
fn the_triad_points_where_the_picture_does() {
    for camera in cameras() {
        let m = images(&camera);
        let scale = 0.6 * camera.scale / camera.distance;
        let triad = camera.axes();
        for i in 0..3 {
            let seen = [m[i][0] / scale, m[i][1] / scale, m[i][2]];
            for k in 0..3 {
                assert!(
                    (seen[k] - triad[i][k]).abs() < 1e-6,
                    "{camera:?}: axis {i} drawn {seen:?}, triad says {:?}",
                    triad[i]
                );
            }
        }
    }
}

/// **Each standard view puts the eye where its name says, with the axes its name says.**
///
/// The eye is read from [`Camera::ray`] — the line of sight through the middle of the screen
/// starts there — and the directions from [`Camera::project`], so the names are held against
/// both of the camera's paths and not against the table of angles they are made from.
#[test]
fn every_standard_view_looks_from_where_it_says() {
    // Eye direction, then the world axis to the right and the one up the screen.
    type Named = (StandardView, [f64; 3], [f64; 3], [f64; 3]);
    let s = 1.0 / 3.0f64.sqrt();
    let expected: [Named; 6] = [
        (
            StandardView::Front,
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
        ),
        (
            StandardView::Back,
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
        ),
        (
            StandardView::Left,
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
        ),
        (
            StandardView::Right,
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ),
        (
            StandardView::Top,
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ),
        (
            StandardView::Bottom,
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
        ),
    ];
    let f = frame();
    for (view, eye, right, up) in expected {
        let mut camera = Camera::default();
        camera.look(view);
        let ray = camera.ray(0.0, 0.0, &f, 1.0);
        let from = unit([
            ray.origin[0] - f.centre[0],
            ray.origin[1] - f.centre[1],
            ray.origin[2] - f.centre[2],
        ]);
        for k in 0..3 {
            assert!(
                (from[k] - eye[k]).abs() < 1e-12,
                "{view:?}: eye along {from:?}"
            );
        }
        let m = images(&camera);
        let scale = 0.6 * camera.scale / camera.distance;
        // The world axis with this screen direction: the image of axis `i` is `(right_i, up_i)`.
        let screen = |w: [f64; 3]| {
            let mut s = [0.0; 2];
            for i in 0..3 {
                s[0] += w[i] * m[i][0] / scale;
                s[1] += w[i] * m[i][1] / scale;
            }
            s
        };
        let (r, u) = (screen(right), screen(up));
        assert!(
            (r[0] - 1.0).abs() < 1e-6 && r[1].abs() < 1e-6,
            "{view:?}: right is {r:?}"
        );
        assert!(
            u[0].abs() < 1e-6 && (u[1] - 1.0).abs() < 1e-6,
            "{view:?}: up is {u:?}"
        );
    }

    // The isometric view: from `(1, −1, 1)`, and the three axes drawn at the same length.
    let mut camera = Camera::default();
    camera.look(StandardView::Isometric);
    let ray = camera.ray(0.0, 0.0, &f, 1.0);
    let from = unit([
        ray.origin[0] - f.centre[0],
        ray.origin[1] - f.centre[1],
        ray.origin[2] - f.centre[2],
    ]);
    for (k, want) in [s, -s, s].into_iter().enumerate() {
        assert!(
            (from[k] - want).abs() < 1e-12,
            "isometric: eye along {from:?}"
        );
    }
    let m = images(&camera);
    let lengths = m.map(|v| (v[0] * v[0] + v[1] * v[1]).sqrt());
    for l in lengths {
        assert!(
            (l / lengths[0] - 1.0).abs() < 1e-9,
            "isometric: drawn lengths {lengths:?}"
        );
    }
    assert_eq!(StandardView::ALL.len(), 7);
}
