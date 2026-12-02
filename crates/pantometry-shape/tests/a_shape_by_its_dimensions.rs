//! A box, a cylinder and a ball, stated by their dimensions, placed and turned, and rasterised onto
//! a grid somebody else chose.
//!
//! # What is checked against what
//!
//! **Exact counts.** The cell is `2⁻⁹ m`, so every centre, every offset and every square below is
//! exact in binary, and a shape's cells can be counted from its definition in integers: a ball of
//! radius `5·dx` on a cell corner holds the half-integer points with `(2i−15)² + (2j−15)² +
//! (2k−15)² < 100`, and no sum of three odd squares is 100, so no centre sits on the surface for
//! the strictness to decide. Those counts are what the rasterisation must give, cell for cell.
//!
//! **A right angle is exact.** A turned cuboid against the cuboid with two edges swapped, cell for
//! cell, with faces lying on rows of cell centres where a cosine of `6e-17` instead of zero would
//! tip a whole row.
//!
//! **What a cell can get wrong.** A cell whose centre is on the wrong side of the surface lies wholly
//! within one cell diagonal, `√3·dx`, of it; so at any angle the voxel volume is within the volume of
//! that shell of the exact one, and for a ball and a cylinder the shell has a closed form.

use glam::DVec3;
use pantometry_shape::{Form, Primitive, Voxels};
use pantometry_units::{Length, LengthVec};
use std::f64::consts::PI;

/// `2⁻⁹ m`, about 1.95 mm: a power of two, so every product below is exact.
const DX: f64 = 1.0 / 512.0;

fn at(x: f64, y: f64, z: f64) -> LengthVec {
    LengthVec::from_si(DVec3::new(x, y, z) * DX)
}

fn cells(v: &Voxels) -> Vec<(usize, usize, usize)> {
    let (nx, ny, nz) = v.counts();
    let mut out = Vec::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                if v.contains(i, j, k) {
                    out.push((i, j, k));
                }
            }
        }
    }
    out
}

fn onto(p: &Primitive, origin: LengthVec, n: usize) -> Voxels {
    Voxels::onto_primitive(p, origin, (n, n, n), Length::from_si(DX)).expect("it fits")
}

/// **A box on cell boundaries fills exactly its cells, and one with faces on cell centres leaves
/// them out.** On a grid whose origin is not the world's, so the offset is applied and not assumed.
#[test]
fn a_cuboid_fills_exactly_the_cells_its_faces_enclose() {
    let origin = at(3.0, -5.0, 2.0);
    let n = 16;
    // Faces on cell boundaries: the shape is 6 × 4 × 10 cells starting at cell (5, 6, 3).
    let boundaries = Primitive::cuboid(at(6.0, 4.0, 10.0))
        .unwrap()
        .at(at(3.0 + 8.0, -5.0 + 8.0, 2.0 + 8.0))
        .unwrap();
    let v = onto(&boundaries, origin, n);
    let mut want = Vec::new();
    for k in 3..13 {
        for j in 6..10 {
            for i in 5..11 {
                want.push((i, j, k));
            }
        }
    }
    assert_eq!(cells(&v), want);
    let loss = v.loss();
    assert_eq!(
        loss.volume_error, 0.0,
        "a box on cell boundaries is held exactly"
    );
    assert_eq!(
        (loss.retried_rows, loss.ambiguous_rows, loss.small_triangles),
        (0, 0, 0)
    );
    assert!(loss.is_clean());
    // Every cell but the 4 × 2 × 8 interior has a face on the outside: 176 of 240.
    assert_eq!(loss.boundary_fraction, 176.0 / 240.0);

    // One cell thick, it is a slab a stencil has no interior in, and the loss says so.
    let slab = Primitive::cuboid(at(6.0, 4.0, 1.0))
        .unwrap()
        .at(at(3.0 + 8.0, -5.0 + 8.0, 2.0 + 8.5))
        .unwrap();
    let thin = onto(&slab, origin, n).loss();
    assert_eq!(thin.volume_error, 0.0);
    assert_eq!(
        thin.thin_runs,
        6 * 4,
        "every column through the slab is a run of one"
    );
    assert!(!thin.is_clean());

    // Faces on cell centres: 5 × 3 × 9 about the same centre puts each face on a row of centres,
    // which are outside, so 4 × 2 × 8 cells remain.
    let centres = Primitive::cuboid(at(5.0, 3.0, 9.0))
        .unwrap()
        .at(at(3.0 + 8.0, -5.0 + 8.0, 2.0 + 8.0))
        .unwrap();
    let v = onto(&centres, origin, n);
    let mut want = Vec::new();
    for k in 4..12 {
        for j in 7..9 {
            for i in 6..10 {
                want.push((i, j, k));
            }
        }
    }
    assert_eq!(cells(&v), want, "a centre on a face is outside");
}

/// **A ball and a cylinder are their integer counts.** Centred on a cell corner, a centre's offset
/// is an odd number of half cells, so whether it is inside is a comparison of integers.
#[test]
fn a_ball_and_a_cylinder_hold_exactly_the_centres_inside_them() {
    let n = 16;
    let origin = at(0.0, 0.0, 0.0);
    let odd = |i: usize| 2 * i as i64 - 15;
    let ball = Primitive::sphere(Length::from_si(5.0 * DX))
        .unwrap()
        .at(at(8.0, 8.0, 8.0))
        .unwrap();
    let want: Vec<_> = (0..n)
        .flat_map(|k| (0..n).flat_map(move |j| (0..n).map(move |i| (i, j, k))))
        .filter(|&(i, j, k)| odd(i).pow(2) + odd(j).pow(2) + odd(k).pow(2) < 100)
        .collect();
    let voxels = onto(&ball, origin, n);
    let got = cells(&voxels);
    assert_eq!(got.len(), want.len(), "the ball's count");
    assert_eq!(got, want);
    // Against the ball's exact volume, 4π·5³/3 cells, signed.
    let exact_cells = 4.0 / 3.0 * PI * 125.0;
    let error = voxels.loss().volume_error;
    assert!(
        (error - (want.len() as f64 / exact_cells - 1.0)).abs() < 1e-14,
        "{error} for {} cells of {exact_cells}",
        want.len()
    );

    // Along z, radius 5 cells, 12 cells long: |2k − 15| < 12.
    let rod = Primitive::cylinder(Length::from_si(5.0 * DX), Length::from_si(12.0 * DX))
        .unwrap()
        .at(at(8.0, 8.0, 8.0))
        .unwrap();
    let along_z: Vec<_> = (0..n)
        .flat_map(|k| (0..n).flat_map(move |j| (0..n).map(move |i| (i, j, k))))
        .filter(|&(i, j, k)| odd(i).pow(2) + odd(j).pow(2) < 100 && odd(k).abs() < 12)
        .collect();
    let rod_voxels = onto(&rod, origin, n);
    assert_eq!(cells(&rod_voxels), along_z);
    // Against the cylinder's exact volume, π·5²·12 cells: the one check of its volume that does not
    // come from the same formula as its area.
    let exact_cells = PI * 25.0 * 12.0;
    let error = rod_voxels.loss().volume_error;
    assert!(
        (error - (along_z.len() as f64 / exact_cells - 1.0)).abs() < 1e-14,
        "{error} for {} cells of {exact_cells}",
        along_z.len()
    );

    // Turned a quarter about y, its axis is x, and the count is the same with i and k swapped.
    let turned = rod.turned(DVec3::Y, 90.0).unwrap();
    assert_eq!(
        turned.axes()[2],
        DVec3::X,
        "z turned a quarter about y is x, exactly"
    );
    let along_x: Vec<_> = (0..n)
        .flat_map(|k| (0..n).flat_map(move |j| (0..n).map(move |i| (i, j, k))))
        .filter(|&(i, j, k)| odd(k).pow(2) + odd(j).pow(2) < 100 && odd(i).abs() < 12)
        .collect();
    assert_eq!(cells(&onto(&turned, origin, n)), along_x);
}

/// **A centre on a round surface is outside.** The counts above were chosen so that no centre lies
/// on the surface, which is why they cannot tell `<` from `≤`. Centred on a cell centre instead, a
/// ball of radius 5 cells has 30 centres exactly on it — the integer points with
/// `i² + j² + k² = 25` — and a cylinder of radius 5 cells and length 8 has 12 on its rim in every
/// layer and whole layers on the planes of its ends. All of those are outside.
#[test]
fn a_centre_on_a_ball_or_a_cylinder_is_outside() {
    let n = 16;
    let origin = at(0.0, 0.0, 0.0);
    let centre = at(8.5, 8.5, 8.5);
    let off = |i: usize| i as i64 - 8;
    let every = || (0..n).flat_map(|k| (0..n).flat_map(move |j| (0..n).map(move |i| (i, j, k))));
    let ball = Primitive::sphere(Length::from_si(5.0 * DX))
        .unwrap()
        .at(centre)
        .unwrap();
    let on: usize = every()
        .filter(|&(i, j, k)| off(i).pow(2) + off(j).pow(2) + off(k).pow(2) == 25)
        .count();
    assert_eq!(on, 30, "the test's own premise");
    let inside: Vec<_> = every()
        .filter(|&(i, j, k)| off(i).pow(2) + off(j).pow(2) + off(k).pow(2) < 25)
        .collect();
    assert_eq!(cells(&onto(&ball, origin, n)), inside);

    // Ends at ±4 cells from a cell centre lie on rows of centres: |k − 8| < 4.
    let rod = Primitive::cylinder(Length::from_si(5.0 * DX), Length::from_si(8.0 * DX))
        .unwrap()
        .at(centre)
        .unwrap();
    let inside: Vec<_> = every()
        .filter(|&(i, j, k)| off(i).pow(2) + off(j).pow(2) < 25 && off(k).abs() < 4)
        .collect();
    assert_eq!(cells(&onto(&rod, origin, n)), inside);
}

/// **A quarter turn is two edges swapped, to the bit, about every axis and either way round.**
/// Odd edges about a cell-corner centre put every face on a row of cell centres, the case where an
/// inexact cosine would tip a row in or out.
#[test]
fn a_quarter_turn_is_the_cuboid_with_two_edges_swapped() {
    let n = 16;
    let origin = at(0.0, 0.0, 0.0);
    let size = [5.0, 3.0, 9.0];
    let centre = at(8.0, 8.0, 8.0);
    let cuboid = |s: [f64; 3]| {
        Primitive::cuboid(at(s[0], s[1], s[2]))
            .unwrap()
            .at(centre)
            .unwrap()
    };
    let swapped = |a: usize, b: usize| {
        let mut s = size;
        s.swap(a, b);
        cells(&onto(&cuboid(s), origin, n))
    };
    for (axis, swap) in [(DVec3::X, (1, 2)), (DVec3::Y, (0, 2)), (DVec3::Z, (0, 1))] {
        for degrees in [90.0, -90.0, 270.0, 450.0] {
            let turned = cuboid(size).turned(axis, degrees).unwrap();
            for a in turned.axes() {
                assert!(
                    a.to_array().iter().all(|c| [0.0, 1.0, -1.0].contains(c)),
                    "{degrees}° about {axis}: an axis came out {a}, not a coordinate axis"
                );
            }
            assert_eq!(
                cells(&onto(&turned, origin, n)),
                swapped(swap.0, swap.1),
                "{degrees}° about {axis}"
            );
        }
        for degrees in [180.0, 360.0, -720.0] {
            let turned = cuboid(size).turned(axis, degrees).unwrap();
            assert_eq!(
                cells(&onto(&turned, origin, n)),
                cells(&onto(&cuboid(size), origin, n)),
                "{degrees}° about {axis} is where it started"
            );
        }
    }
}

/// **Turns compose, the later about the world's axes.** A quarter about `x` and then a quarter about
/// `z` take the shape's `x` to `y`, its `y` to `z` and its `z` to `x`, exactly; done the other way
/// round they do not.
#[test]
fn turns_compose_in_order() {
    let ball = Primitive::sphere(Length::from_si(0.01)).unwrap();
    let both = ball
        .turned(DVec3::X, 90.0)
        .unwrap()
        .turned(DVec3::Z, 90.0)
        .unwrap();
    assert_eq!(both.axes(), [DVec3::Y, DVec3::Z, DVec3::X]);
    let other = ball
        .turned(DVec3::Z, 90.0)
        .unwrap()
        .turned(DVec3::X, 90.0)
        .unwrap();
    // About z first: x → y, y → −x. Then about x: y → z, −x stays, z → −y.
    assert_eq!(other.axes(), [DVec3::Z, -DVec3::X, -DVec3::Y]);
}

/// **The area is the rate the volume grows as the surface moves out.** For a convex shape, the
/// solid offset by `ε` along its normal — a box `2ε` longer each way, a cylinder `ε` wider and `2ε`
/// longer, a ball `ε` wider — has volume `V + Aε + O(ε²)`, so the area follows from the volume
/// formula alone. Central differences of a cubic in `ε` carry `V'''ε²/6`; at `ε` a millionth of the
/// size that is below `1e-11` of `A`, and the cancellation in the difference costs about `1e-10`,
/// so `1e-8` is two orders over both.
#[test]
fn the_area_is_how_fast_the_volume_grows() {
    let (a, b, c) = (0.03, 0.017, 0.011);
    let (r, l) = (0.006, 0.021);
    let eps = 1e-8;
    let offset = |e: f64| -> [(f64, Primitive); 3] {
        [
            (
                e,
                Primitive::cuboid(LengthVec::from_si(DVec3::new(
                    a + 2.0 * e,
                    b + 2.0 * e,
                    c + 2.0 * e,
                )))
                .unwrap(),
            ),
            (
                e,
                Primitive::cylinder(Length::from_si(r + e), Length::from_si(l + 2.0 * e)).unwrap(),
            ),
            (e, Primitive::sphere(Length::from_si(r + e)).unwrap()),
        ]
    };
    let (plus, minus, at) = (offset(eps), offset(-eps), offset(0.0));
    for n in 0..3 {
        let rate = (plus[n].1.volume().to_si() - minus[n].1.volume().to_si()) / (2.0 * eps);
        let area = at[n].1.area().to_si();
        assert!(
            (rate / area - 1.0).abs() < 1e-8,
            "{:?}: area {area:e} m² against the volume's rate {rate:e} m²",
            at[n].1.form()
        );
    }
}

/// **A turn is right-handed.** A rod along `x` turned 30° about `z` points into `+y`: a point
/// along the turned rod is inside it and its mirror across `x` is not.
#[test]
fn a_turn_is_right_handed() {
    let rod = Primitive::cuboid(LengthVec::from_si(DVec3::new(1.0, 0.01, 0.01)))
        .unwrap()
        .turned(DVec3::Z, 30.0)
        .unwrap();
    let r = 0.4;
    let (s, c) = (0.5, 0.75f64.sqrt());
    assert!(rod.contains(LengthVec::from_si(DVec3::new(r * c, r * s, 0.0))));
    assert!(!rod.contains(LengthVec::from_si(DVec3::new(r * c, -r * s, 0.0))));
    // And a turn is about the shape's own centre, wherever that is.
    let placed = Primitive::cuboid(LengthVec::from_si(DVec3::new(1.0, 0.01, 0.01)))
        .unwrap()
        .at(LengthVec::from_si(DVec3::new(5.0, -2.0, 1.0)))
        .unwrap()
        .turned(DVec3::Z, 30.0)
        .unwrap();
    assert!(placed.contains(LengthVec::from_si(DVec3::new(
        5.0 + r * c,
        -2.0 + r * s,
        1.0
    ))));
    assert!(!placed.contains(LengthVec::from_si(DVec3::new(
        5.0 + r * c,
        -2.0 - r * s,
        1.0
    ))));
}

/// **At any angle, the count is the volume on average over where the grid falls.** A cell is filled
/// when its centre is inside, so for a grid shifted by an offset drawn uniformly over one cell, each
/// point of the shape is some cell's centre with probability `1/dx³` and the expected count is
/// `V/dx³` **exactly** — the closed form a single grid only scatters about. A cylinder turned 37°
/// about a skew axis, a box turned 53° about another, and a ball, each on 256 offsets from
/// `Rng::for_index`: the mean count is held to `V/dx³` within `4σ/√256` of the offsets' own spread.
///
/// A single grid's error is a lattice count and partly cancels, so no bound on it is tight; this
/// one is, and a shape whose volume formula or whose cells were off by a fraction of a percent
/// would leave the mean several of its standard errors away. Every filled centre is also held to
/// lie inside the shape's bounds.
#[test]
fn at_any_angle_the_count_is_the_volume_on_average_over_the_grids_offset() {
    let (r, length) = (0.006, 0.02);
    let cells_across = 24usize;
    let dx = 0.03 / cells_across as f64;
    let grid = (cells_across, cells_across, cells_across);
    let rod = Primitive::cylinder(Length::from_si(r), Length::from_si(length))
        .unwrap()
        .at(LengthVec::from_si(DVec3::new(0.0011, -0.0007, 0.0003)))
        .unwrap()
        .turned(DVec3::new(1.0, 2.0, 3.0), 37.0)
        .unwrap();
    let ball = Primitive::sphere(Length::from_si(r))
        .unwrap()
        .at(LengthVec::from_si(DVec3::new(0.0013, 0.0004, -0.0009)))
        .unwrap();
    let block = Primitive::cuboid(LengthVec::from_si(DVec3::new(0.014, 0.009, 0.006)))
        .unwrap()
        .at(LengthVec::from_si(DVec3::new(-0.0009, 0.0012, 0.0005)))
        .unwrap()
        .turned(DVec3::new(-2.0, 1.0, 1.5), 53.0)
        .unwrap();
    const OFFSETS: u64 = 256;
    for (seed, name, shape) in [
        (1u64, "cylinder", rod),
        (2, "ball", ball),
        (3, "box", block),
    ] {
        let mut counts = Vec::new();
        for m in 0..OFFSETS {
            let mut rng = pantometry_core::Rng::for_index(seed, m);
            let shift = DVec3::new(rng.unit(), rng.unit(), rng.unit()) * dx;
            let origin = DVec3::splat(-0.015) + shift;
            let v = Voxels::onto_primitive(
                &shape,
                LengthVec::from_si(origin),
                grid,
                Length::from_si(dx),
            )
            .unwrap();
            let (lo, hi) = shape.bounds();
            let (lo, hi) = (lo.to_si(), hi.to_si());
            for (i, j, k) in cells(&v) {
                let p = origin + (DVec3::new(i as f64, j as f64, k as f64) + 0.5) * dx;
                assert!(
                    p.cmpge(lo).all() && p.cmple(hi).all(),
                    "{name}: cell ({i}, {j}, {k}) filled outside the bounds"
                );
            }
            counts.push(v.filled() as f64);
        }
        let n = counts.len() as f64;
        let mean = counts.iter().sum::<f64>() / n;
        let spread =
            (counts.iter().map(|c| (c - mean) * (c - mean)).sum::<f64>() / (n - 1.0)).sqrt();
        let want = shape.volume().to_si() / (dx * dx * dx);
        let bound = 4.0 * spread / n.sqrt();
        assert!(
            (mean - want).abs() <= bound,
            "{name}: {mean} cells on average against the {want} its volume holds, beyond \
             4σ/√{OFFSETS} = {bound} (σ = {spread})"
        );
        assert!(spread > 0.0, "{name}: every offset gave the same count");
    }
}

/// **The bounds are their closed form.** Exactly for a cylinder along `z` and turned a quarter
/// about `x`, which points its axis along `−y`; to the sum's rounding for a box turned an eighth.
#[test]
fn the_bounds_are_their_closed_form() {
    let rod = Primitive::cylinder(Length::from_si(3.0 * DX), Length::from_si(10.0 * DX))
        .unwrap()
        .at(at(8.0, 8.0, 8.0))
        .unwrap();
    assert_eq!(rod.bounds(), (at(5.0, 5.0, 3.0), at(11.0, 11.0, 13.0)));
    let turned = rod.turned(DVec3::X, 90.0).unwrap();
    assert_eq!(turned.axes()[2], -DVec3::Y);
    assert_eq!(turned.bounds(), (at(5.0, 3.0, 5.0), at(11.0, 13.0, 11.0)));
    assert!(matches!(turned.form(), Form::Cylinder { .. }));

    // A box 6 × 2 × 4 cells turned an eighth about z reaches (3 + 1)·√½ cells along x and y. The
    // kernel's sine of an eighth turn is √½ correctly rounded, and the turned axes are (√½, √½, 0)
    // and (−√½, √½, 0) to the bit, so the only rounding is the sum's.
    let slab = Primitive::cuboid(at(6.0, 2.0, 4.0))
        .unwrap()
        .at(at(8.0, 8.0, 8.0))
        .unwrap()
        .turned(DVec3::Z, 45.0)
        .unwrap();
    let reach = 4.0 * std::f64::consts::FRAC_1_SQRT_2 * DX;
    let (lo, hi) = slab.bounds();
    let want = (
        DVec3::new(8.0 * DX - reach, 8.0 * DX - reach, 6.0 * DX),
        DVec3::new(8.0 * DX + reach, 8.0 * DX + reach, 10.0 * DX),
    );
    for (got, want) in [(lo.to_si(), want.0), (hi.to_si(), want.1)] {
        assert!(
            (got - want).abs().max_element() <= 4.0 * f64::EPSILON * 16.0 * DX,
            "a box turned an eighth: {got} against {want}"
        );
    }
}

/// **A shape that does not fit is refused, and one that exactly fills the grid is not.**
#[test]
fn a_shape_past_the_grid_is_refused_and_one_filling_it_is_not() {
    let n = 8;
    let whole = Primitive::cuboid(at(8.0, 8.0, 8.0))
        .unwrap()
        .at(at(4.0, 4.0, 4.0))
        .unwrap();
    let v = onto(&whole, at(0.0, 0.0, 0.0), n);
    assert_eq!(
        v.filled(),
        n * n * n,
        "a box the size of the grid fills all of it"
    );
    let past = whole.at(at(4.0, 4.0, 4.5)).unwrap();
    let e = Voxels::onto_primitive(&past, at(0.0, 0.0, 0.0), (n, n, n), Length::from_si(DX))
        .expect_err("half a cell past the top");
    assert!(e.contains("refused rather than cropped"), "{e}");
}

/// **The fit forgives rounding and nothing more.** A shape turned at an odd angle, whose computed
/// bounds carry rounding, on a grid whose origin is four ulp inside its low corner: accepted. The
/// same grid a millionth of a cell inside: refused. And a box exactly the size of a 0.1 µm grid a
/// metre from the origin, where `n·dx` and a centre plus a half-width round in ulp of a metre, not
/// of a cell: accepted.
#[test]
fn the_fit_forgives_rounding_and_nothing_more() {
    let rod = Primitive::cylinder(Length::from_si(0.0061), Length::from_si(0.0217))
        .unwrap()
        .at(LengthVec::from_si(DVec3::new(0.0163, 0.0158, 0.0161)))
        .unwrap()
        .turned(DVec3::new(1.0, 2.0, 3.0), 37.0)
        .unwrap();
    let dx = 0.001;
    let lo = rod.bounds().0.to_si();
    assert!(
        lo.cmpgt(DVec3::ZERO).all(),
        "the premise: a corner in positive space"
    );
    let up = |v: f64, ulps: u64| f64::from_bits(v.to_bits() + ulps);
    let near = DVec3::new(up(lo.x, 4), up(lo.y, 4), up(lo.z, 4));
    Voxels::onto_primitive(
        &rod,
        LengthVec::from_si(near),
        (40, 40, 40),
        Length::from_si(dx),
    )
    .expect("four ulp is rounding");
    let far = lo + DVec3::splat(1e-6 * dx);
    Voxels::onto_primitive(
        &rod,
        LengthVec::from_si(far),
        (40, 40, 40),
        Length::from_si(dx),
    )
    .expect_err("a millionth of a cell is not");

    let n = 10;
    let small = 1e-7;
    let corner = DVec3::splat(1.0);
    let span = n as f64 * small;
    let block = Primitive::cuboid(LengthVec::from_si(DVec3::splat(span)))
        .unwrap()
        .at(LengthVec::from_si(corner + DVec3::splat(0.5 * span)))
        .unwrap();
    let v = Voxels::onto_primitive(
        &block,
        LengthVec::from_si(corner),
        (n, n, n),
        Length::from_si(small),
    )
    .expect("a box the size of the grid fits it, a metre out");
    assert_eq!(v.filled(), n * n * n);
}

/// **A dimension no shape can have is refused, by name.**
#[test]
fn a_dimension_no_shape_can_have_is_refused_by_name() {
    let one = Length::from_si(0.01);
    for (e, names) in [
        (
            Primitive::cuboid(LengthVec::from_si(DVec3::new(0.01, 0.0, 0.01))).err(),
            "edge along y",
        ),
        (
            Primitive::cuboid(LengthVec::from_si(DVec3::new(0.01, 0.01, f64::NAN))).err(),
            "edge along z",
        ),
        (
            Primitive::cylinder(Length::from_si(-1.0), one).err(),
            "cylinder's radius",
        ),
        (
            Primitive::cylinder(one, Length::from_si(f64::INFINITY)).err(),
            "cylinder's length",
        ),
        (
            Primitive::sphere(Length::from_si(0.0)).err(),
            "sphere's radius",
        ),
        // Positive and finite, and a volume a double cannot hold: 4π(1e-120)³/3 underflows to zero,
        // and π(1e200)² overflows.
        (
            Primitive::sphere(Length::from_si(1e-120)).err(),
            "a sphere of these dimensions has a volume of 0e0",
        ),
        (
            Primitive::cylinder(Length::from_si(1e200), one).err(),
            "a cylinder of these dimensions has a volume of inf",
        ),
        (
            Primitive::sphere(one)
                .unwrap()
                .at(LengthVec::from_si(DVec3::new(0.0, f64::NAN, 0.0)))
                .err(),
            "centre",
        ),
        (
            Primitive::sphere(one)
                .unwrap()
                .turned(DVec3::ZERO, 10.0)
                .err(),
            "axis",
        ),
        (
            Primitive::sphere(one)
                .unwrap()
                .turned(DVec3::Z, f64::NAN)
                .err(),
            "angle",
        ),
    ] {
        let e = e.unwrap_or_else(|| panic!("{names}: accepted"));
        assert!(e.contains(names), "{e:?} does not name {names}");
    }
}

/// **A turn is the same bits on every platform.** The axes of a shape turned 37° about a skew axis,
/// all nine components to the bit, pinned; CI runs this on Linux, macOS, Windows and WebAssembly.
/// They are what decides every cell, and they are what a platform's `sin` would move: by an ulp or
/// so, which this sees and a digest of the filled cells would not — the nearest cell centre to such
/// a surface is typically a millionth of the radius away, so an ulp tips no cell and a cell digest
/// pinned the same with the platform's sine as with the kernel's, as review measured.
#[test]
fn a_turn_is_the_same_bits_everywhere() {
    let turned = Primitive::sphere(Length::from_si(0.01))
        .unwrap()
        .turned(DVec3::new(1.0, 2.0, 3.0), 37.0)
        .unwrap();
    let bits: Vec<u64> = turned
        .axes()
        .iter()
        .flat_map(|a| a.to_array())
        .map(f64::to_bits)
        .collect();
    // Measured on Windows (x86_64-pc-windows-gnu), debug and release.
    assert_eq!(
        bits,
        vec![
            4_605_498_240_865_029_321,
            4_602_780_527_090_106_601,
            13_822_061_281_542_463_250,
            13_825_217_854_671_580_198,
            4_605_886_897_311_565_034,
            4_598_072_209_525_674_070,
            4_600_243_870_473_830_292,
            13_813_407_829_699_075_233,
            4_606_534_658_055_791_221,
        ]
    );
}
