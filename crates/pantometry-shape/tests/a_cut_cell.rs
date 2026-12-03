//! A mesh cut by a grid: the solid share of each cell, the open share of each face, the surface in
//! each cell — each against a closed form.
//!
//! # What is checked against what
//!
//! **A box off the grid** has fractions that are products of its overlap with each cell along each
//! axis, apertures that are products along the other two, and in each cell a surface, a normal and
//! a centroid that are sums over its faces' overlap rectangles. On a power-of-two cell every one of
//! those is exact in binary; the cut reaches them through centroids with a `/3` in them, so they
//! agree to ulps and not to the bit. The grid is not a cube and its corner is not the world's, so
//! the three axes' counts and the origin are each read rather than assumed.
//!
//! **A slab turned 30°** cuts each cell's square section by two straight lines, and the area of a
//! unit square below the line `n·p = s` is the second difference of a squared ramp,
//! `[R(s) − R(s−nₓ) − R(s−n_y) + R(s−nₓ−n_y)] / (2nₓn_y)`, `R(t) = max(t, 0)²` — a formula that
//! knows nothing of polygons or clipping.
//!
//! **A ball's sums.** The fractions sum to the mesh's volume and the wetted area to the mesh's
//! area: exact for the mesh by the divergence theorem, so rounding is the whole allowance. The
//! mesh holds a closed form of the ball, and the staircase of the same ball, on the same grid,
//! has a surface half as large again.

use glam::DVec3;
use pantometry_shape::{Axis, CutCells, Mesh, Primitive, Triangle, Voxels};
use pantometry_units::{Length, LengthVec};
use std::f64::consts::PI;

/// `2⁻⁸ m`, about 3.9 mm: a power of two, so every corner below is exact.
const DX: f64 = 1.0 / 256.0;

fn at(x: f64, y: f64, z: f64) -> LengthVec {
    LengthVec::from_si(DVec3::new(x, y, z) * DX)
}

/// A box from `low` to `high`, in cells, as twelve triangles.
fn boxed(low: [f64; 3], high: [f64; 3]) -> Mesh {
    let size = at(high[0] - low[0], high[1] - low[1], high[2] - low[2]);
    let centre = at(
        0.5 * (low[0] + high[0]),
        0.5 * (low[1] + high[1]),
        0.5 * (low[2] + high[2]),
    );
    Primitive::cuboid(size)
        .unwrap()
        .at(centre)
        .unwrap()
        .mesh(3)
        .unwrap()
}

fn cut(mesh: &Mesh, n: usize) -> CutCells {
    CutCells::onto(mesh, at(0.0, 0.0, 0.0), (n, n, n), Length::from_si(DX)).expect("it cuts")
}

/// How much of the cell `[q, q+1]` the interval `[low, high]` covers.
fn overlap(low: f64, high: f64, q: usize) -> f64 {
    (high.min(q as f64 + 1.0) - low.max(q as f64)).max(0.0)
}

/// The middle of the part of `[low, high]` in the cell `[q, q+1]`.
fn middle(low: f64, high: f64, q: usize) -> f64 {
    0.5 * (high.min(q as f64 + 1.0) + low.max(q as f64))
}

/// Rounding in a cut is ulps of the grid's extent in cells; at a few cells, a few dozen ulps is
/// this. Measured on the box below: 3.3e-16.
const ROUNDING: f64 = 1e-14;

/// **A box a quarter and a half cell off the grid** has the fraction, the apertures and, in every
/// cell, the surface, normal and centroid its overlaps give — and nothing anywhere else. On a grid
/// of 5 × 6 × 7 cells whose corner is off the world's origin on every axis.
#[test]
fn a_box_off_the_grid_is_its_overlaps() {
    let n = [5, 6, 7];
    let origin = [-2.5, 1.0, 0.75];
    // In the grid's cells.
    let (low, high) = ([0.75, 1.25, 0.5], [2.5, 3.75, 3.0]);
    let world = |p: [f64; 3]| [p[0] + origin[0], p[1] + origin[1], p[2] + origin[2]];
    // Each face its own label, `2a` for the low side across axis `a` and `2a + 1` for the high,
    // told by the triangle's normal.
    let face = |t: &Triangle| {
        let n = t.normal_area();
        let a = (0..3)
            .max_by(|&p, &q| n[p].abs().total_cmp(&n[q].abs()))
            .unwrap();
        2 * a + usize::from(n[a] > 0.0)
    };
    let c = CutCells::onto_labelled(
        &boxed(world(low), world(high)),
        at(origin[0], origin[1], origin[2]),
        (n[0], n[1], n[2]),
        Length::from_si(DX),
        face,
    )
    .expect("it cuts");
    let mut walls = c.walls();
    assert_eq!(c.counts(), (5, 6, 7));
    let mut wetted_cells = 0;
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let q = [i, j, k];
                let o: Vec<f64> = (0..3).map(|a| overlap(low[a], high[a], q[a])).collect();
                let f = o[0] * o[1] * o[2];
                assert!(
                    (c.fraction(i, j, k) - f).abs() < ROUNDING,
                    "cell {q:?}: {} against {f}",
                    c.fraction(i, j, k)
                );
                // The solid part is a box too, and its centre the middle of each overlap.
                match c.solid_centroid(i, j, k) {
                    None => assert!(f == 0.0, "cell {q:?} holds {f} and has no centre"),
                    Some(got) => {
                        assert!(f > 0.0, "cell {q:?} holds nothing and has a centre");
                        let want = DVec3::new(
                            middle(low[0], high[0], i) + origin[0],
                            middle(low[1], high[1], j) + origin[1],
                            middle(low[2], high[2], k) + origin[2],
                        );
                        let got = got.to_si() / DX;
                        assert!(
                            (got - want).length() < ROUNDING,
                            "cell {q:?}: solid centre {got:?} against {want:?}"
                        );
                    }
                }
                // A face of the box lies in this cell where the cell spans its plane, and covers
                // the cell's overlap along the other two. A face on a cell's own plane is the
                // solid side's: the low face in the cell above it, the high face in the one
                // below — `high z` is on plane 3 and belongs to cells at `k = 2`.
                let (mut area, mut normal, mut first) = (0.0, DVec3::ZERO, DVec3::ZERO);
                let mut face_walls: Vec<(usize, f64, DVec3)> = Vec::new();
                let (bottom, top) = (q.map(|q| q as f64), q.map(|q| q as f64 + 1.0));
                for a in 0..3 {
                    let (b, d) = ((a + 1) % 3, (a + 2) % 3);
                    for (side, sign, here) in [
                        (low[a], -1.0, low[a] >= bottom[a] && low[a] < top[a]),
                        (high[a], 1.0, high[a] > bottom[a] && high[a] <= top[a]),
                    ] {
                        let s = o[b] * o[d];
                        if !here || s == 0.0 {
                            continue;
                        }
                        area += s;
                        normal[a] += sign * s;
                        let mut centre = DVec3::ZERO;
                        centre[a] = side + origin[a];
                        centre[b] = middle(low[b], high[b], q[b]) + origin[b];
                        centre[d] = middle(low[d], high[d], q[d]) + origin[d];
                        first += centre * s;
                        face_walls.push((2 * a + usize::from(sign > 0.0), s, centre));
                    }
                }
                // Face by face, in label order — the order `walls` hands them out in.
                face_walls.sort_by_key(|w| w.0);
                for (name, s, centre) in face_walls {
                    let (cell, got_name, w) = walls.next().expect("a wall for every face");
                    assert_eq!((cell, got_name), ((i, j, k), name));
                    let got = w.area.to_si() / (DX * DX);
                    assert!(
                        (got - s).abs() < ROUNDING,
                        "{q:?} face {name}: {got} against {s}"
                    );
                    let got = w.centroid.to_si() / DX;
                    assert!(
                        (got - centre).length() < ROUNDING,
                        "{q:?} face {name}: centre {got:?} against {centre:?}"
                    );
                    // A flat piece's centroid is on it, and the point on the surface is that.
                    let got = w.surface.to_si() / DX;
                    assert!(
                        (got - centre).length() < ROUNDING,
                        "{q:?} face {name}: point on the surface {got:?} against {centre:?}"
                    );
                    let mut along = DVec3::ZERO;
                    along[name / 2] = if name % 2 == 1 { s } else { -s };
                    let got = w.normal / (DX * DX);
                    assert!(
                        (got - along).length() < ROUNDING,
                        "{q:?} face {name}: {got:?}"
                    );
                }
                match c.wetted(i, j, k) {
                    None => assert!(
                        area == 0.0,
                        "cell {q:?} has no surface and should have {area}"
                    ),
                    Some(w) => {
                        wetted_cells += 1;
                        let got = w.area.to_si() / (DX * DX);
                        assert!(
                            (got - area).abs() < ROUNDING,
                            "cell {q:?}: {got} against {area}"
                        );
                        let got = w.normal / (DX * DX);
                        assert!(
                            (got - normal).length() < ROUNDING,
                            "cell {q:?}: normal {got:?} against {normal:?}"
                        );
                        let got = w.centroid.to_si() / DX;
                        let want = first / area;
                        assert!(
                            (got - want).length() < ROUNDING,
                            "cell {q:?}: centroid {got:?} against {want:?}"
                        );
                    }
                }
            }
        }
    }
    assert!(wetted_cells > 20, "{wetted_cells} cells wetted");
    assert!(walls.next().is_none(), "no wall beyond the box's faces");
    // The list says where each is, and it is where `wetted` finds it.
    assert_eq!(c.cut().count(), wetted_cells);
    for ((i, j, k), w) in c.cut() {
        assert_eq!(c.wetted(i, j, k), Some(w), "({i}, {j}, {k})");
    }
    for (axis, a) in [(Axis::X, 0), (Axis::Y, 1), (Axis::Z, 2)] {
        let (b, d) = ((a + 1) % 3, (a + 2) % 3);
        for w in 0..n[d] {
            for v in 0..n[b] {
                for p in 0..=n[a] {
                    let mut f = [0; 3];
                    f[a] = p;
                    f[b] = v;
                    f[d] = w;
                    let open = if (p as f64) > low[a] && (p as f64) < high[a] {
                        overlap(low[b], high[b], v) * overlap(low[d], high[d], w)
                    } else {
                        0.0
                    };
                    let got = c.aperture(axis, f[0], f[1], f[2]);
                    assert!(
                        (got - open).abs() < ROUNDING,
                        "face {f:?} across {axis:?}: {got} against {open}"
                    );
                }
            }
        }
    }
}

/// **A face on a grid plane is the wall of the cell the solid is in.** A box on whole cells has
/// every face in a plane: the apertures there are closed, every surface is in a full cell and none
/// in an empty one, and a box filling the whole grid has its faces in the cells along the edge.
#[test]
fn a_face_on_a_grid_plane_is_the_wall_of_the_solid_cell() {
    let n = 4;
    let c = cut(&boxed([1.0, 1.0, 1.0], [3.0, 3.0, 2.0]), n);
    let mut wetted = 0;
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let solid = (1..3).contains(&i) && (1..3).contains(&j) && k == 1;
                let f = c.fraction(i, j, k);
                assert!(
                    (f - if solid { 1.0 } else { 0.0 }).abs() < ROUNDING,
                    "cell ({i}, {j}, {k}): {f}"
                );
                if c.wetted(i, j, k).is_some() {
                    assert!(solid, "surface in the empty cell ({i}, {j}, {k})");
                    wetted += 1;
                }
            }
        }
    }
    assert_eq!(wetted, 4, "the four solid cells, and only they");
    // The face between the two solid columns is open; the box's own faces are shut.
    assert!((c.aperture(Axis::X, 2, 1, 1) - 1.0).abs() < ROUNDING);
    assert!(c.aperture(Axis::X, 1, 1, 1).abs() < ROUNDING);
    assert!(c.aperture(Axis::X, 3, 1, 1).abs() < ROUNDING);
    assert!(c.aperture(Axis::Z, 1, 1, 1).abs() < ROUNDING);
    assert!(c.aperture(Axis::Z, 1, 1, 2).abs() < ROUNDING);
    // A corner cell (1, 1, 1) has four faces of the box in it — low x, low y, low z, high z.
    let w = c.wetted(1, 1, 1).expect("a corner cell is wetted");
    assert!((w.area.to_si() / (DX * DX) - 4.0).abs() < ROUNDING);
    let normal = w.normal / (DX * DX);
    assert!(
        (normal - DVec3::new(-1.0, -1.0, 0.0)).length() < ROUNDING,
        "top and bottom cancel, the two sides do not: {normal:?}"
    );

    let whole = cut(&boxed([0.0; 3], [2.0; 3]), 2);
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..2 {
                assert!((whole.fraction(i, j, k) - 1.0).abs() < ROUNDING);
                let w = whole.wetted(i, j, k).expect("every cell is on the edge");
                assert!((w.area.to_si() / (DX * DX) - 3.0).abs() < ROUNDING);
            }
        }
    }
    for p in 0..=2 {
        let open = whole.aperture(Axis::Y, 0, p, 0);
        let expect = if p == 1 { 1.0 } else { 0.0 };
        assert!(
            (open - expect).abs() < ROUNDING,
            "the grid's outer faces are walls: plane {p} reads {open}"
        );
    }
}

/// The share of a unit square `[0,1]²` where `nₓx + n_y y < s`, for `nₓ, n_y > 0`.
fn below_line(nx: f64, ny: f64, s: f64) -> f64 {
    let ramp = |t: f64| t.max(0.0) * t.max(0.0);
    (ramp(s) - ramp(s - nx) - ramp(s - ny) + ramp(s - nx - ny)) / (2.0 * nx * ny)
}

/// **A slab turned 30° about `z` cuts each cell by two lines**, and the area between them is the
/// squared ramp's second difference: cell by cell, for every cell clear of the slab's ends, with
/// the slab spanning all but the grid's top and bottom cell in `z`, so each cell between is cut
/// the same at every height.
#[test]
fn a_turned_slab_cuts_each_cell_as_two_lines_cut_a_square() {
    let n = 24;
    let (thick, long) = (2.3, 20.0);
    let centre = DVec3::new(12.0, 12.0, 0.5 * n as f64);
    // Short of the grid's top and bottom by a cell: a turn about `z` leaves a height an ulp off
    // where it was, and that is no place for an outer plane.
    let slab = Primitive::cuboid(at(thick, long, n as f64 - 2.0))
        .unwrap()
        .turned(DVec3::Z, 30.0)
        .unwrap()
        .at(LengthVec::from_si(centre * DX))
        .unwrap();
    let normal = slab.axes()[0];
    let along = slab.axes()[1];
    assert!(normal.x > 0.0 && normal.y > 0.0 && normal.z == 0.0);
    let c = cut(&slab.mesh(3).unwrap(), n);
    // A centroid off in its piece's plane cancels out of the mean fraction and not out of each
    // direction's: these are what see it. Measured 5.4e-15 and 1.1e-16.
    assert!(c.disagreement() < 1e-13, "{:e}", c.disagreement());
    assert!(c.residual() < 1e-13, "{:e}", c.residual());
    let mut checked = 0;
    let mut partial = 0;
    for j in 0..n {
        for i in 0..n {
            // Every corner well inside the slab's length.
            let corners = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)];
            let clear = corners.iter().all(|&(u, v)| {
                let p = DVec3::new(i as f64 + u, j as f64 + v, 0.0) - centre;
                p.dot(along).abs() < 0.5 * long - 1.0
            });
            if !clear {
                continue;
            }
            let s = normal.dot(centre - DVec3::new(i as f64, j as f64, 0.0));
            let f = below_line(normal.x, normal.y, s + 0.5 * thick)
                - below_line(normal.x, normal.y, s - 0.5 * thick);
            for k in 2..n - 2 {
                let got = c.fraction(i, j, k);
                // Rounding at coordinates of a few dozen cells, on both sides: the cut's and the
                // closed form's, whose ramps subtract squares of order one. Measured 6.5e-14.
                assert!(
                    (got - f).abs() < 1e-12,
                    "cell ({i}, {j}, {k}): {got} against {f}"
                );
            }
            checked += 1;
            if f > 1e-3 && f < 1.0 - 1e-3 {
                partial += 1;
            }
        }
    }
    // Most of the slab, and a cut through every row of it: the check is not run on a slab that
    // missed.
    assert!(
        checked > 50 && partial > 30,
        "{checked} columns, {partial} cut"
    );
}

/// The staircase's surface: every face between a filled cell and an empty one or the grid's edge.
fn staircase_area(v: &Voxels) -> f64 {
    let (nx, ny, nz) = v.counts();
    let filled = |i: isize, j: isize, k: isize| {
        i >= 0
            && j >= 0
            && k >= 0
            && (i as usize) < nx
            && (j as usize) < ny
            && (k as usize) < nz
            && v.contains(i as usize, j as usize, k as usize)
    };
    let mut faces = 0;
    for k in 0..nz as isize {
        for j in 0..ny as isize {
            for i in 0..nx as isize {
                if !filled(i, j, k) {
                    continue;
                }
                for (a, b, c) in [
                    (1, 0, 0),
                    (-1, 0, 0),
                    (0, 1, 0),
                    (0, -1, 0),
                    (0, 0, 1),
                    (0, 0, -1),
                ] {
                    if !filled(i + a, j + b, k + c) {
                        faces += 1;
                    }
                }
            }
        }
    }
    faces as f64 * DX * DX
}

/// The share of a ball a [`Primitive::mesh`] of `around` sides holds: the polygon's share of the
/// circle, times `(1 + cos(π/R))/2` for its `R` bands.
fn ball_share(around: usize) -> f64 {
    let (n, r) = (around as f64, (around / 2) as f64);
    n * (2.0 * PI / n).sin() / (2.0 * PI) * (1.0 + (PI / r).cos()) / 2.0
}

/// **A ball's cut sums to its mesh**: volume and area to rounding, the three directions' volumes
/// agreeing and every sweep closing — and its area is the ball's to the polygon's error, where the
/// staircase on the same grid is half as large again.
#[test]
fn a_balls_cut_sums_to_its_mesh_and_its_staircase_does_not() {
    let n = 16;
    let r = 6.3;
    let ball = Primitive::sphere(Length::from_si(r * DX))
        .unwrap()
        .at(at(8.1, 7.9, 8.27))
        .unwrap();
    let mesh = ball.mesh(96).unwrap();
    let c = cut(&mesh, n);
    // Rounding, summed over 9024 triangles cut into pieces in 756 cells: measured 6.7e-16 on the
    // volume, 2.4e-14 on the area, 6.7e-16 and 1.1e-15 on the residual and the disagreement. A
    // piece lost or counted twice would show at its own size, a share of a cell's face.
    let volume = c.volume().to_si() / mesh.volume().to_si() - 1.0;
    let area = c.area().to_si() / mesh.area().to_si() - 1.0;
    assert!(volume.abs() < 1e-13, "volume off the mesh's by {volume:e}");
    assert!(area.abs() < 1e-13, "area off the mesh's by {area:e}");
    assert!(c.residual() < 1e-13, "a sweep ended at {:e}", c.residual());
    assert!(
        c.disagreement() < 1e-13,
        "directions disagree by {:e}",
        c.disagreement()
    );
    let mut cut_cells = 0;
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let f = c.fraction(i, j, k);
                assert!(f > -1e-13 && f < 1.0 + 1e-13, "({i}, {j}, {k}): {f}");
                if c.wetted(i, j, k).is_some() {
                    cut_cells += 1;
                }
            }
        }
    }
    assert_eq!(c.cut().count(), cut_cells);

    // The solid parts' centres, weighted by what each holds, are the mesh's own first moment:
    // `Σ V_tet (a + b + c)/4` over the tetrahedra its triangles make with the origin, which the
    // cut never computes. In cells from the grid's corner, which is the origin here.
    let mut moment = DVec3::ZERO;
    for t in mesh.triangles() {
        let (a, b, cc) = (t.a / DX, t.b / DX, t.c / DX);
        moment += (a + b + cc) * (a.dot(b.cross(cc)) / 24.0);
    }
    let mut weighted = DVec3::ZERO;
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                if let Some(p) = c.solid_centroid(i, j, k) {
                    weighted += p.to_si() / DX * c.fraction(i, j, k);
                }
            }
        }
    }
    let off = (weighted - moment).length() / moment.length();
    // Measured 2.2e-15: ulps of the centre, eight cells out.
    assert!(off < 1e-13, "first moment off by {off:e}");
    // A full cell's centre is the cell's.
    let full = c
        .solid_centroid(8, 8, 8)
        .expect("the ball's middle cell is full");
    assert!((c.fraction(8, 8, 8) - 1.0).abs() < ROUNDING);
    assert!((full.to_si() / DX - DVec3::splat(8.5)).length() < ROUNDING);
    assert!(cut_cells > 400, "the surface crosses {cut_cells} cells");

    // Against the ball itself: the mesh holds its closed form of it, and its cut's area is the
    // ball's to under a part in a thousand, where the staircase's is half as large again.
    let held = c.volume().to_si() / ball.volume().to_si();
    assert!(
        (held / ball_share(96) - 1.0).abs() < 1e-12,
        "{held} against {}",
        ball_share(96)
    );
    let exact = ball.area().to_si();
    let cut_ratio = c.area().to_si() / exact;
    assert!(cut_ratio < 1.0 && cut_ratio > 0.999, "cut: {cut_ratio}");
    let voxels =
        Voxels::onto_primitive(&ball, at(0.0, 0.0, 0.0), (n, n, n), Length::from_si(DX)).unwrap();
    let stair = staircase_area(&voxels) / exact;
    assert!(
        stair > 1.35,
        "the staircase's area is {stair} of the ball's"
    );
}

/// How far `p`, in cells, is from the mesh along the normal of a triangle it lies over: the least
/// over every triangle whose own plane it projects inside, and infinite if none.
fn off_the_mesh(mesh: &Mesh, p: DVec3) -> f64 {
    let mut least = f64::INFINITY;
    for t in mesh.triangles() {
        let (a, b, c) = (t.a / DX, t.b / DX, t.c / DX);
        let n = (b - a).cross(c - a);
        let unit = n / n.length();
        let height = (p - a).dot(unit);
        let q = p - unit * height;
        let inside = [(a, b), (b, c), (c, a)]
            .iter()
            .all(|&(u, v)| (v - u).cross(q - u).dot(n) >= -1e-12 * n.length());
        if inside {
            least = least.min(height.abs());
        }
    }
    least
}

/// **The point on the surface is on the surface, and the centroid is not.** In every cell a ball's
/// surface crosses, the point lies on one of the mesh's triangles to rounding and inside its
/// cell; the centroid of the same pieces lies off the mesh, by about `a²/4r` for a
/// piece of radius `a` — up to 0.022 of a cell here, measured, which on a held wall is a share of
/// the distance its temperature is read across.
#[test]
fn a_point_on_the_surface_is_on_it_and_a_centroid_is_not() {
    let n = 16;
    let ball = Primitive::sphere(Length::from_si(6.3 * DX))
        .unwrap()
        .at(at(8.1, 7.9, 8.27))
        .unwrap();
    let mesh = ball.mesh(96).unwrap();
    let c = cut(&mesh, n);
    let mut farthest: f64 = 0.0;
    let mut cells = 0;
    for ((i, j, k), w) in c.cut() {
        cells += 1;
        let p = w.surface.to_si() / DX;
        let off = off_the_mesh(&mesh, p);
        assert!(
            off < 1e-12,
            "({i}, {j}, {k}): {p:?} is {off:e} cells off the mesh"
        );
        let low = DVec3::new(i as f64, j as f64, k as f64);
        assert!(
            p.cmpge(low - 1e-12).all() && p.cmple(low + 1.0 + 1e-12).all(),
            "({i}, {j}, {k}): {p:?} is outside its cell"
        );
        let centroid = w.centroid.to_si() / DX;
        farthest = farthest.max(off_the_mesh(&mesh, centroid));
    }
    assert!(cells > 400, "the surface crosses {cells} cells");
    assert!(
        farthest > 1e-3 && farthest.is_finite(),
        "the centroids are at most {farthest:e} cells off the mesh"
    );
}

/// **Each labelled surface's point is on its own label's part of the surface.** The same ball
/// labelled by octant, so the three planes through its centre split the cells they cross between
/// labels: every wall's point lies on a triangle of its label, to rounding, and inside its cell —
/// where a point aimed over the whole cell's pieces would lie on a neighbouring octant's.
#[test]
fn each_labelled_surface_has_its_point_on_its_own_part() {
    let n = 16;
    let centre = DVec3::new(8.1, 7.9, 8.27);
    let ball = Primitive::sphere(Length::from_si(6.3 * DX))
        .unwrap()
        .at(at(centre.x, centre.y, centre.z))
        .unwrap();
    let mesh = ball.mesh(96).unwrap();
    let octant = |t: &Triangle| {
        let p = (t.a + t.b + t.c) / (3.0 * DX) - centre;
        usize::from(p.x > 0.0) + 2 * usize::from(p.y > 0.0) + 4 * usize::from(p.z > 0.0)
    };
    let parts: Vec<Mesh> = (0..8)
        .map(|o| {
            Mesh::new(
                mesh.triangles()
                    .iter()
                    .filter(|t| octant(t) == o)
                    .cloned()
                    .collect(),
            )
        })
        .collect();
    let c = CutCells::onto_labelled(
        &mesh,
        at(0.0, 0.0, 0.0),
        (n, n, n),
        Length::from_si(DX),
        octant,
    )
    .expect("it cuts");
    let mut labels_in: std::collections::BTreeMap<(usize, usize, usize), usize> =
        Default::default();
    for ((i, j, k), label, w) in c.walls() {
        *labels_in.entry((i, j, k)).or_default() += 1;
        let p = w.surface.to_si() / DX;
        let off = off_the_mesh(&parts[label], p);
        assert!(
            off < 1e-12,
            "({i}, {j}, {k}) label {label}: {p:?} is {off:e} cells off its part"
        );
        let low = DVec3::new(i as f64, j as f64, k as f64);
        assert!(
            p.cmpge(low - 1e-12).all() && p.cmple(low + 1.0 + 1e-12).all(),
            "({i}, {j}, {k}) label {label}: {p:?} is outside its cell"
        );
    }
    let split = labels_in.values().filter(|&&l| l > 1).count();
    assert!(
        split > 50,
        "{split} cells hold more than one label, so none is under test"
    );
}

/// **A tenth of a micrometre a metre from the origin cuts as well as near it.** Cut in the world's
/// coordinates, a ball of five cells on this grid came out with cells `1 + 1.2e-9` solid and was
/// refused as two parts overlapping; cut in the grid's cells it holds its closed form.
#[test]
fn a_fine_grid_far_from_the_origin_cuts_as_well_as_near_it() {
    let dx = 1e-7;
    let corner = DVec3::splat(1.0);
    let n = 12;
    let ball = Primitive::sphere(Length::from_si(5.0 * dx))
        .unwrap()
        .at(LengthVec::from_si(corner + DVec3::new(6.1, 5.9, 6.2) * dx))
        .unwrap();
    let c = CutCells::onto(
        &ball.mesh(48).unwrap(),
        LengthVec::from_si(corner),
        (n, n, n),
        Length::from_si(dx),
    )
    .expect("a ball wound right, a metre out, is cut");
    // The vertices themselves are a metre's ulps from where the kernel put them, 2e-16 m on a
    // radius of 5e-7: up to 4e-10 of the radius, and the volume's error a mean over 2208 of them.
    // Measured 5.4e-11.
    let held = c.volume().to_si() / ball.volume().to_si();
    assert!(
        (held / ball_share(48) - 1.0).abs() < 1e-9,
        "{held} against {}",
        ball_share(48)
    );
    assert!(c.residual() < 1e-12 && c.disagreement() < 1e-12);
}

/// **Moved by a whole cell, the cut moves by a cell**, every fraction and aperture with it.
#[test]
fn moved_a_whole_cell_the_cut_moves_with_it() {
    let n = 12;
    let ball = |x: f64| {
        Primitive::sphere(Length::from_si(3.7 * DX))
            .unwrap()
            .at(at(x, 5.6, 6.2))
            .unwrap()
            .mesh(32)
            .unwrap()
    };
    let (a, b) = (cut(&ball(5.3), n), cut(&ball(6.3), n));
    for k in 0..n {
        for j in 0..n {
            assert!(
                a.fraction(n - 1, j, k).abs() < ROUNDING && b.fraction(0, j, k).abs() < ROUNDING
            );
            for i in 0..n - 1 {
                let (fa, fb) = (a.fraction(i, j, k), b.fraction(i + 1, j, k));
                // Moving the vertices rounds them anew, an ulp of a dozen cells. Measured
                // 5.6e-16.
                assert!((fa - fb).abs() < 1e-12, "({i}, {j}, {k}): {fa} and {fb}");
                for axis in [Axis::X, Axis::Y, Axis::Z] {
                    let (pa, pb) = (a.aperture(axis, i, j, k), b.aperture(axis, i + 1, j, k));
                    assert!(
                        (pa - pb).abs() < 1e-12,
                        "({i}, {j}, {k}) across {axis:?}: {pa} and {pb}"
                    );
                }
            }
        }
    }
}

/// **A primitive's mesh is closed, on its surface, and holds its closed form**: the cylinder the
/// prism on its polygon, the ball `P (1 + cos(π/R))/2`; a cuboid's is exact. And its sines are the
/// kernel's: a quarter turn around the equator is exactly on the axis, where the platform's
/// `cos(π/2)` would leave it `6e-17` of the radius off.
#[test]
fn a_primitives_mesh_is_closed_on_its_surface_and_holds_its_closed_form() {
    let r = 0.004;
    let l = 0.01;
    let centre = DVec3::new(0.01, -0.02, 0.03);
    for around in [3, 7, 64, 256] {
        let cylinder = Primitive::cylinder(Length::from_si(r), Length::from_si(l))
            .unwrap()
            .turned(DVec3::new(1.0, 1.0, 0.0), 41.0)
            .unwrap()
            .at(LengthVec::from_si(centre))
            .unwrap();
        let mesh = cylinder.mesh(around).unwrap();
        assert!(mesh.is_closed(), "{around} sides");
        assert_eq!(mesh.triangles().len(), 4 * around);
        let n = around as f64;
        let polygon = n * (2.0 * PI / n).sin() / (2.0 * PI);
        let held = mesh.volume().to_si() / cylinder.volume().to_si();
        assert!(
            (held / polygon - 1.0).abs() < 1e-12,
            "{around} sides hold {held}, the polygon {polygon}"
        );
        let axis = cylinder.axes()[2];
        for t in mesh.triangles() {
            for v in [t.a, t.b, t.c] {
                let d = v - centre;
                let h = d.dot(axis);
                let radial = (d - axis * h).length();
                let on_rim = (radial - r).abs() < 1e-15;
                let on_axis = radial < 1e-15;
                assert!(on_rim || on_axis, "{around}: a vertex at radius {radial}");
                assert!(
                    (h.abs() - 0.5 * l).abs() < 1e-15,
                    "{around}: a vertex at {h}"
                );
            }
        }
    }
    let cuboid = Primitive::cuboid(LengthVec::from_si(DVec3::new(0.003, 0.004, 0.005)))
        .unwrap()
        .mesh(3)
        .unwrap();
    assert!(cuboid.is_closed());
    assert_eq!(cuboid.triangles().len(), 12);
    // A sum of twelve tetrahedra, so to rounding and not to the bit.
    assert!((cuboid.volume().to_si() / (0.003 * 0.004 * 0.005) - 1.0).abs() < 1e-15);
    for around in [4, 5, 7, 48, 255] {
        let ball = Primitive::sphere(Length::from_si(r))
            .unwrap()
            .at(LengthVec::from_si(centre))
            .unwrap();
        let mesh = ball.mesh(around).unwrap();
        assert!(mesh.is_closed(), "a ball of {around}");
        assert_eq!(mesh.triangles().len(), 2 * around * (around / 2 - 1));
        let held = mesh.volume().to_si() / ball.volume().to_si();
        assert!(
            (held / ball_share(around) - 1.0).abs() < 1e-12,
            "a ball of {around} holds {held} against {}",
            ball_share(around)
        );
        let rows = (around / 2) as f64;
        for t in mesh.triangles() {
            for v in [t.a, t.b, t.c] {
                let d = v - centre;
                assert!((d.length() - r).abs() < 1e-15);
                // On a band: its polar angle a whole number of `π/R`.
                // By `atan2`, which keeps its precision at the poles where `acos` loses half.
                let bands = (d.x.hypot(d.y)).atan2(d.z) / (PI / rows);
                assert!(
                    (bands - bands.round()).abs() < 1e-9,
                    "{around}: {bands} bands down"
                );
            }
        }
    }
    let ball = Primitive::sphere(Length::from_si(r))
        .unwrap()
        .mesh(8)
        .unwrap();
    let quarter = ball
        .triangles()
        .iter()
        .flat_map(|t| [t.a, t.b, t.c])
        .find(|v| v.y > 0.99 * r && v.z.abs() < 1e-3 * r)
        .expect("a vertex a quarter turn round the equator");
    assert_eq!((quarter.x, quarter.y, quarter.z), (0.0, r, 0.0));
}

fn flip(m: &Mesh) -> Vec<Triangle> {
    m.triangles()
        .iter()
        .map(|t| Triangle {
            a: t.a,
            b: t.c,
            c: t.b,
        })
        .collect()
}

fn refuse(mesh: &Mesh, n: usize) -> String {
    CutCells::onto(mesh, at(0.0, 0.0, 0.0), (n, n, n), Length::from_si(DX)).expect_err("refused")
}

/// **What cannot be cut is refused, and says why**: a grid of nothing, a mesh past the grid on any
/// one side, an open one, one with a vertex that is not a number, and one wound inside out.
#[test]
fn a_grid_or_a_mesh_that_cannot_be_cut_is_refused_by_name() {
    let one = boxed([1.0; 3], [2.0; 3]);
    let onto = |origin: LengthVec, counts, cell: f64| {
        CutCells::onto(&one, origin, counts, Length::from_si(cell)).expect_err("refused")
    };
    let zero = at(0.0, 0.0, 0.0);
    for cell in [0.0, -DX, f64::NAN, f64::INFINITY] {
        assert!(onto(zero, (4, 4, 4), cell).contains("cell size"), "{cell}");
    }
    for counts in [(0, 4, 4), (4, 0, 4), (4, 4, 0)] {
        assert!(
            onto(zero, counts, DX).contains("holds nothing"),
            "{counts:?}"
        );
    }
    let nowhere = LengthVec::from_si(DVec3::new(0.0, f64::NAN, 0.0));
    assert!(onto(nowhere, (4, 4, 4), DX).contains("origin"));

    // Past the grid by a quarter cell, on one side of one axis at a time.
    for a in 0..3 {
        for (low, high) in [(-0.25, 1.0), (3.0, 4.25)] {
            let (mut l, mut h) = ([1.0; 3], [2.0; 3]);
            l[a] = low;
            h[a] = high;
            let why = refuse(&boxed(l, h), 4);
            assert!(why.contains("cut off"), "axis {a}, {low}..{high}: {why}");
        }
    }
    let mut open = one.triangles().to_vec();
    open.pop();
    assert!(refuse(&Mesh::new(open), 4).contains("not closed"));
    // Every copy of one vertex made not a number, so the mesh is still closed by its bits.
    let corner = one.triangles()[0].a;
    let lost = |v: DVec3| {
        if v == corner {
            DVec3::new(f64::NAN, v.y, v.z)
        } else {
            v
        }
    };
    let nan: Vec<Triangle> = one
        .triangles()
        .iter()
        .map(|t| Triangle {
            a: lost(t.a),
            b: lost(t.b),
            c: lost(t.c),
        })
        .collect();
    assert!(refuse(&Mesh::new(nan), 4).contains("not a number"));
    let why = refuse(&Mesh::new(flip(&one)), 4);
    assert!(why.contains("encloses"), "{why}");
}

/// **A part wound inside out among parts wound right, or two parts overlapping, is refused at the
/// cell it spoils**, down to a part a millionth of a cell thick, and the cell is named: the whole
/// encloses a positive volume and every sum closes, so the fraction is what sees it. On every one
/// of the grid's six outer planes too, where a cut in metres had a refusal of its own.
#[test]
fn a_part_inside_out_or_two_parts_overlapping_are_refused_at_the_cell() {
    let sliver = 1.0 / 1_048_576.0;
    // Two boxes sharing a sliver of cell (1, 0, 2), more than full by a millionth.
    let mut both = boxed([0.5, 0.0, 2.0], [2.0, 1.0, 3.0]).triangles().to_vec();
    both.extend(
        boxed([2.0 - sliver, 0.0, 2.0], [3.0, 1.0, 3.0])
            .triangles()
            .iter()
            .copied(),
    );
    let why = refuse(&Mesh::new(both), 4);
    assert!(
        why.contains("cell (1, 0, 2)") && why.contains("overlap"),
        "{why}"
    );
    // A big box and a sliver of one wound inside out in cell (3, 0, 1), apart.
    let mut mixed = boxed([0.0, 2.0, 2.0], [2.0, 4.0, 4.0]).triangles().to_vec();
    mixed.extend(flip(&boxed(
        [3.25, 0.25, 1.25],
        [3.25 + sliver, 0.75, 1.75],
    )));
    let mixed = Mesh::new(mixed);
    assert!(mixed.is_closed() && mixed.volume().to_si() > 0.0);
    let why = refuse(&mixed, 4);
    assert!(
        why.contains("cell (3, 0, 1)") && why.contains("inside out"),
        "{why}"
    );

    // A cell wound inside out against each outer plane, beside a box wound right.
    for a in 0..3 {
        for (low, high, cell) in [(0.0, 1.0, 0), (5.0, 6.0, 5)] {
            let mut parts = boxed([2.0; 3], [4.0; 3]).triangles().to_vec();
            let (mut l, mut h) = ([2.0; 3], [3.0; 3]);
            l[a] = low;
            h[a] = high;
            parts.extend(flip(&boxed(l, h)));
            let why = refuse(&Mesh::new(parts), 6);
            let mut at = [2; 3];
            at[a] = cell;
            let name = format!("cell ({}, {}, {})", at[0], at[1], at[2]);
            assert!(
                why.contains(&name) && why.contains("inside out"),
                "{name}: {why}"
            );
        }
    }
}

/// **Too few sides, or more triangles than a mesh should be**, refused for each shape.
#[test]
fn a_mesh_of_too_few_sides_or_too_many_triangles_is_refused() {
    let sphere = Primitive::sphere(Length::from_si(DX)).unwrap();
    assert!(sphere.mesh(3).unwrap_err().contains("at least 4"));
    // 4096 around is 16 769 024 triangles and would be taken; 4098 is 16 785 432. Neither is
    // built here, at 72 bytes a triangle.
    assert!(sphere.mesh(4098).unwrap_err().contains("16777216"));
    let cylinder = Primitive::cylinder(Length::from_si(DX), Length::from_si(DX)).unwrap();
    assert!(cylinder.mesh(2).unwrap_err().contains("at least 3"));
    assert!(cylinder
        .mesh((1 << 22) + 1)
        .unwrap_err()
        .contains("16777216"));
    let cuboid = Primitive::cuboid(at(1.0, 1.0, 1.0)).unwrap();
    assert!(cuboid.mesh(2).unwrap_err().contains("at least 3"));
    assert_eq!(cuboid.mesh(usize::MAX).unwrap().triangles().len(), 12);
}

/// **A cut is the same bits on every platform.** A ball's mesh from the kernel's sine and its cut
/// by the grid, every fraction, solid centre, aperture and wetted cell with its point on the
/// surface folded into one FNV digest, pinned; CI
/// runs this on Linux, macOS, Windows and WebAssembly.
#[test]
fn a_cut_is_the_same_bits_everywhere() {
    let n = 8;
    let ball = Primitive::sphere(Length::from_si(2.9 * DX))
        .unwrap()
        .turned(DVec3::new(1.0, 2.0, 3.0), 37.0)
        .unwrap()
        .at(at(4.1, 3.9, 4.2))
        .unwrap();
    let c = cut(&ball.mesh(24).unwrap(), n);
    let mut digest: u64 = 0xcbf2_9ce4_8422_2325;
    let mut fold = |x: f64| {
        for byte in x.to_bits().to_le_bytes() {
            digest ^= byte as u64;
            digest = digest.wrapping_mul(0x0100_0000_01b3);
        }
    };
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                if i < n && j < n && k < n {
                    fold(c.fraction(i, j, k));
                    if let Some(p) = c.solid_centroid(i, j, k) {
                        for x in p.to_si().to_array() {
                            fold(x);
                        }
                    }
                }
                if j < n && k < n {
                    fold(c.aperture(Axis::X, i, j, k));
                }
                if i < n && k < n {
                    fold(c.aperture(Axis::Y, i, j, k));
                }
                if i < n && j < n {
                    fold(c.aperture(Axis::Z, i, j, k));
                }
            }
        }
    }
    for ((i, j, k), w) in c.cut() {
        fold((i + n * (j + n * k)) as f64);
        fold(w.area.to_si());
        for x in w.normal.to_array() {
            fold(x);
        }
        for x in w.centroid.to_si().to_array() {
            fold(x);
        }
        for x in w.surface.to_si().to_array() {
            fold(x);
        }
    }
    // Without the solid centres and the points on the surface this is 2_067_530_082_574_490_482,
    // the digest before they were added: adding them moved nothing else. Measured on Windows (x86_64-pc-windows-gnu), debug and release.
    assert_eq!(digest, 15_658_369_484_730_569_324);
}
