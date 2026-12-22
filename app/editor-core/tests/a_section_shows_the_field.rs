//! **A section shows the field it cuts.** The shaded pass draws a field as the boundary of its
//! cells, so a section plane through that alone shows the inside of an empty box. `field_cap` is
//! the cut face: every cell the plane passes through, cut exactly, in that cell's colour.
//!
//! Held against closed forms, not against a second cutter: the cut face's area is the box's
//! cross-section, which for a box turned by `θ` about `x` and cut level is `a · b / cos θ`; the
//! cells it is made of are the layer the plane is in, which a floor of the plane's position says;
//! a cell with no value takes out exactly its own share; and nothing of it is on the side that is
//! removed, or the shader would discard the face it exists to draw.

use viewer_core::{Lattice, Section};

/// The eight corners of a box `size` across, centred on `centre`, turned by `theta` about `x`.
/// Corner `bits`: bit 0 steps `x`, bit 1 `y`, bit 2 `z` — `editor_core::EDGES`'s order.
fn turned_box(size: [f64; 3], centre: [f64; 3], theta: f64) -> [[f64; 3]; 8] {
    let (c, s) = (theta.cos(), theta.sin());
    std::array::from_fn(|bits| {
        let local: [f64; 3] = std::array::from_fn(|a| {
            if bits >> a & 1 == 1 {
                0.5 * size[a]
            } else {
                -0.5 * size[a]
            }
        });
        [
            centre[0] + local[0],
            centre[1] + c * local[1] - s * local[2],
            centre[2] + s * local[1] + c * local[2],
        ]
    })
}

/// The area of every triangle, summed.
fn area(cap: &editor_core::Shelled) -> f64 {
    cap.indices
        .chunks(3)
        .map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| cap.positions[t[k] as usize]);
            let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let n = [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ];
            0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt()
        })
        .sum()
}

fn cap(
    corners: &[[f64; 3]; 8],
    n: usize,
    lattice: Lattice,
    values: &[f64],
    section: Section,
) -> editor_core::Shelled {
    editor_core::field_cap(
        corners,
        (n, n, n),
        lattice,
        values,
        "K",
        Some((0.0, 1.0)),
        &section,
    )
}

/// The cut face of a level box is its cross-section, and every cell on it is from the layer the
/// plane is in. Nodal: the cells reach the box's faces, so the section is the whole face, 6 mm by
/// 4 mm. Centred: `field_shell` draws the cells about the samples, which stop half a cell short of
/// each face, so the section is `(1 − 1/n)` of each side.
#[test]
fn the_cut_face_is_the_cross_section_and_its_cells_are_the_layer_it_is_in() {
    let n = 7;
    let values: Vec<f64> = (0..n * n * n)
        .map(|i| i as f64 / (n * n * n) as f64)
        .collect();
    let corners = turned_box([6e-3, 4e-3, 5e-3], [0.1, -0.2, 0.3], 0.0);
    // The box spans z 0.2975..0.3025. A plane at 0.3011 is 0.3611 mm in from its middle.
    let at = 0.3011;
    for (lattice, side) in [
        (Lattice::Nodal, 1.0),
        (Lattice::Centred, 1.0 - 1.0 / n as f64),
    ] {
        for above in [true, false] {
            let c = cap(
                &corners,
                n,
                lattice,
                &values,
                Section { axis: 2, at, above },
            );
            let want = 6e-3 * 4e-3 * side * side;
            assert!(
                (area(&c) / want - 1.0).abs() < 1e-12,
                "{lattice:?} above {above}: area {} against {want}",
                area(&c)
            );
            // Which layer: the sample nearest the plane in the box's own coordinate. Nodal
            // samples are `i/(n-1)` of the box, centred ones `(i+0.5)/n`; either way the cell
            // that owns a point is the nearest sample.
            let u = (at - 0.2975) / 5e-3;
            let layer = match lattice {
                Lattice::Nodal => (u * (n - 1) as f64).round() as usize,
                Lattice::Centred => ((u * n as f64) - 0.5).round() as usize,
            };
            assert!(
                c.source.iter().all(|s| *s as usize / (n * n) == layer),
                "{lattice:?}: layers {:?}, want {layer}",
                c.source
                    .iter()
                    .map(|s| *s as usize / (n * n))
                    .collect::<std::collections::BTreeSet<_>>()
            );
            // One cell of the layer each, and every cell of it.
            let cells: std::collections::BTreeSet<u32> = c.source.iter().copied().collect();
            assert_eq!(cells.len(), n * n, "{lattice:?}");
            // And the face is *inside* the side that is kept, not on the plane, where the shader's
            // `f32` would discard about half of it. A millionth of the box's diagonal, 8.8e-9 m.
            let sign = if above { 1.0 } else { -1.0 };
            let worst = c
                .positions
                .iter()
                .map(|p| sign * (p[2] - at))
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(
                worst < -4e-9,
                "{lattice:?} above {above}: a vertex {worst:e} m past the plane"
            );
            // Each polygon is in the cell its colour is read from: its middle is inside that
            // cell's box across the plane. The box is level and 6 by 4 mm from (0.097, -0.202).
            let mut from = 0;
            while from < c.source.len() {
                let s = c.source[from];
                let to = from + c.source[from..].iter().take_while(|x| **x == s).count();
                let m = |k: usize| {
                    c.positions[from..to].iter().map(|p| p[k]).sum::<f64>() / (to - from) as f64
                };
                let (i, j) = (s as usize % n, s as usize / n % n);
                for (axis, index, low, size) in [(0, i, 0.097, 6e-3), (1, j, -0.202, 4e-3)] {
                    let u = (m(axis) - low) / size;
                    let owner = match lattice {
                        Lattice::Nodal => (u * (n - 1) as f64).round() as usize,
                        Lattice::Centred => ((u * n as f64) - 0.5).round() as usize,
                    };
                    assert_eq!(
                        owner,
                        index,
                        "{lattice:?}: a polygon at {} is coloured from cell {index} on axis {axis}",
                        m(axis)
                    );
                }
                from = to;
            }
        }
    }
}

/// A box turned by `θ` about `x` and cut level through its middle: the section is a rectangle
/// `a` across and `b / cos θ` along, as long as the plane leaves through the two faces `b` spans,
/// which here needs `c/2 ≥ (b/2) tan θ`: 2.5 ≥ 2 · tan 30° = 1.15. Cut through the cube the cells
/// are laid out in, so the turned box's own cells are what is cut.
#[test]
fn a_turned_box_is_cut_through_its_own_cells() {
    let n = 9;
    let values = vec![0.5; n * n * n];
    let theta = 30f64.to_radians();
    let corners = turned_box([6e-3, 4e-3, 5e-3], [0.0, 0.0, 0.0], theta);
    for at in [0.0, 4e-4, -7e-4] {
        let c = cap(
            &corners,
            n,
            Lattice::Nodal,
            &values,
            Section {
                axis: 2,
                at,
                above: true,
            },
        );
        let want = 6e-3 * 4e-3 / theta.cos();
        assert!(
            (area(&c) / want - 1.0).abs() < 1e-12,
            "at {at}: area {} against a·b/cos θ = {want}",
            area(&c)
        );
    }
}

/// A cell with no value is a hole in the cut, exactly its own share of it, and a plane that misses
/// the box cuts nothing.
#[test]
fn a_cell_with_no_value_is_a_hole_and_a_plane_that_misses_cuts_nothing() {
    let n = 5;
    let corners = turned_box([5e-3, 5e-3, 5e-3], [0.0, 0.0, 0.0], 0.0);
    let mut values = vec![0.25; n * n * n];
    // Layer 2 of 5 is the middle; take out cell (1, 3) of it, an interior cell 1 mm square.
    let gone = 1 + n * (3 + n * 2);
    values[gone] = f64::NAN;
    let through = Section {
        axis: 2,
        at: 1e-4,
        above: true,
    };
    let c = cap(&corners, n, Lattice::Centred, &values, through);
    // Centred, 5 cells: the section is 4 mm square, and an interior cell is 1 mm of it.
    let whole = 4e-3 * 4e-3;
    let cell = 1e-3 * 1e-3;
    assert!(
        (area(&c) / (whole - cell) - 1.0).abs() < 1e-12,
        "area {} against {}",
        area(&c),
        whole - cell
    );
    assert!(!c.source.contains(&(gone as u32)));

    for at in [3e-3, -3e-3] {
        for above in [true, false] {
            let c = cap(
                &corners,
                n,
                Lattice::Centred,
                &values,
                Section { axis: 2, at, above },
            );
            assert!(
                c.indices.is_empty(),
                "at {at} above {above}: drew {} indices",
                c.indices.len()
            );
        }
    }
}

/// **A plane on the boundary between two layers cuts a face from either side**, whichever way its
/// position was rounded. The middle of a box with an even number of cells is such a plane, and the
/// middle is where every shell opens a section. In exact arithmetic the kept layer touches the
/// plane; in `f64` its face can come out `1e-18` m short of it, and a rule that asked for a touch
/// drew nothing at all: a block cut open onto an empty box.
///
/// Held against what is known of the grid: the layer is the one on the kept side, all of it, once.
#[test]
fn a_plane_between_two_layers_cuts_the_kept_one_from_either_side() {
    let mut planes = 0;
    for n in [2usize, 4, 6, 12] {
        let values = vec![0.5; n * n * n];
        // Cell sizes that are not binary fractions of a metre, and a box off the origin.
        for (cell_mm, from) in [(1.0, 0.0), (1.5, 0.0), (2.0, 0.0), (0.7, 0.0), (5.0, 0.031)] {
            let side = n as f64 * cell_mm * 1e-3;
            let corners: [[f64; 3]; 8] = std::array::from_fn(|bits| {
                std::array::from_fn(|a| from + if bits >> a & 1 == 1 { side } else { 0.0 })
            });
            for axis in 0..3 {
                for boundary in 1..n {
                    let metres = from + boundary as f64 * cell_mm * 1e-3;
                    // As the shells arrive at it: in metres, and through the millimetres a flag,
                    // a slider or a page states.
                    for at in [
                        metres,
                        metres * 1e3 * 1e-3,
                        metres.next_up(),
                        metres.next_down(),
                    ] {
                        for above in [true, false] {
                            let c = cap(
                                &corners,
                                n,
                                Lattice::Centred,
                                &values,
                                Section { axis, at, above },
                            );
                            let cells: std::collections::BTreeSet<u32> =
                                c.source.iter().copied().collect();
                            let step = [1, n, n * n][axis];
                            let kept = if above { boundary - 1 } else { boundary };
                            assert!(
                                cells.len() == n * n
                                    && cells.iter().all(|s| *s as usize / step % n == kept),
                                "{n} cells of {cell_mm} mm from {from}, axis {axis} at {at:e} above \
                                 {above}: {} cells of layer {kept}, want {}",
                                cells.len(),
                                n * n
                            );
                            let want = (side * (1.0 - 1.0 / n as f64)).powi(2);
                            assert!(
                                (area(&c) / want - 1.0).abs() < 1e-9,
                                "area {} against {want}: a cell drawn twice or not whole",
                                area(&c)
                            );
                            planes += 1;
                        }
                    }
                }
            }
        }
    }
    // 1 + 3 + 5 + 11 boundaries, five boxes, three axes, four roundings, two sides.
    assert_eq!(planes, 20 * 5 * 3 * 4 * 2);
}

/// `Section::keeps` and `Section::local` say the same thing: a point is kept exactly where its
/// framing-local position is not past the local plane, which is the test the shader makes.
#[test]
fn the_shader_plane_is_the_world_plane() {
    let frame = viewer_core::Framing {
        centre: [0.2, -0.05, 0.013],
        span: 0.009,
    };
    for axis in 0..3 {
        for above in [true, false] {
            let s = Section {
                axis,
                at: frame.centre[axis] + 0.0021,
                above,
            };
            let plane = s.local(&frame);
            for step in -20..=20 {
                let mut p = frame.centre;
                p[axis] += 0.0021 + step as f64 * 1e-4;
                // Off the plane by at least 1e-4 m, 1.1% of the span, so f32 cannot tip it.
                if step == 0 {
                    continue;
                }
                let l = frame.local(p);
                let past = plane[0] * l[0] + plane[1] * l[1] + plane[2] * l[2] > plane[3];
                assert_eq!(
                    s.keeps(p),
                    !past,
                    "axis {axis} above {above} step {step}: keeps {} but the shader's plane says past {past}",
                    s.keeps(p)
                );
            }
            assert!(!s.keeps([f64::NAN; 3]), "a NaN point is on no side");
        }
    }
    // No section is no cut: the plane that removes nothing, however far out a vertex is.
    let none = Section::NONE;
    for l in [[1e6f32, -1e6, 7.0], [0.0; 3], [-0.5, 0.5, 0.5]] {
        let d = none[0] * l[0] + none[1] * l[1] + none[2] * l[2];
        assert!(d <= none[3], "{l:?} is past the plane that removes nothing");
    }
}
