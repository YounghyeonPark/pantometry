//! Each face a beam lands on takes the Gaussian integrated across it, and not the Gaussian's
//! value at the face's centre.
//!
//! **A centre speaks for its face only while the beam is much wider than the face.** Measured
//! before this change, a beam's share of each face was its centre's sample, normalised: at the
//! scene's own waist of 0.08 on 61 faces the middle face took 0.7% more than its integral; at
//! 0.02, about a face wide, 11% more; and on 60 faces a waist up to about 4.3e-4 of the span left
//! every centre more than nineteen waists out, every sample underflowed to zero, and the kernel
//! spread the joules evenly over all 60 faces, where half belongs on each of the two in the
//! middle.
//!
//! The checks here are the normal distribution's: the beam is `exp(−2(u − ½)²/w²)`, a normal of
//! deviation `σ = w/2`, so the faces spanning `±zσ` of its centre take `P(|Z| < z)` of it,
//! `erf(z/√2)`, over what the boundary holds; and a face spanning `jσ` to `(j + 1)σ` takes
//! `P(j < Z < j + 1)`. The values are quoted, not computed: mpmath's, at fifty digits, so the
//! beam's own `erfc`, `pantometry-forcefield`'s, is checked against nothing of its own making.
//!
//! What a share can be off by, and so the bound each is held to: an edge is placed by the area on
//! either side of it, each a running sum, good to about `n` ulp of the span on `n` faces, and the
//! beam's integrand at its steepest moves `2/√π` for each unit of `√2 u / w`; and each face's
//! `erf` is good to 3.5 ulp. On 61 faces at `w = 1/61` that is `61 × 2.2e-16 × 86 × 1.13`,
//! 1.3e-12, for each edge a sum of faces ends at.

use pantometry::prelude::*;
use pantometry::units::Area;
use pantometry_world::beam::Beam;

/// What each face of `n` equal ones takes of one joule, from a beam of `waist` centred on them.
fn landed(n: usize, waist: f64) -> Vec<f64> {
    landed_on(Interface::uniform("face", n, Area::from_si(0.5e-6)), waist)
}

/// One joule, paid in one step of a second at a watt, read back off the bus face by face.
fn landed_on(boundary: Interface, waist: f64) -> Vec<f64> {
    let mut beam = Beam::new("beam", boundary.clone(), 1.0, 1.0, waist);
    let mut bus = Exchange::new();
    beam.step(Time::from_si(0.0), Time::from_si(1.0), &mut bus)
        .expect("a beam steps");
    let per_face = bus
        .peek_on(&boundary, HEAT)
        .expect("the beam published onto its boundary")
        .per_face()
        .to_vec();
    assert_eq!(per_face.len(), boundary.faces(), "one amount per face");
    per_face
}

/// What a sum of shares can be off by, on `n` faces at `waist`, with `edges` edges it ends at:
/// the running sum's `n` ulp of the span at the integrand's steepest, and each face's `erf`.
fn bound(n: usize, waist: f64, edges: f64) -> f64 {
    let k = std::f64::consts::SQRT_2 / waist;
    let edge = n as f64 * f64::EPSILON * k * std::f64::consts::FRAC_2_SQRT_PI;
    edges * edge + n as f64 * 3.5 * f64::EPSILON
}

/// `P(|Z| < z)` for a standard normal, `erf(z/√2)`, to sixteen figures.
const WITHIN_HALF: f64 = 0.382_924_922_548_026_2;
const WITHIN_ONE: f64 = 0.682_689_492_137_085_9;
const WITHIN_ONE_AND_A_HALF: f64 = 0.866_385_597_462_283_9;
const WITHIN_TWO: f64 = 0.954_499_736_103_641_6;
const WITHIN_TWO_AND_A_HALF: f64 = 0.987_580_669_348_447_7;
const WITHIN_THREE: f64 = 0.997_300_203_936_739_8;
const WITHIN_FOUR: f64 = 0.999_936_657_516_333_8;

fn sum(shares: &[f64]) -> f64 {
    shares.iter().sum()
}

fn holds(what: &str, got: f64, want: f64, bound: f64) {
    assert!(
        (got - want).abs() <= bound,
        "{what}: {got:.17} against the normal's {want:.17}, off by {:.3e}, bound {bound:.3e}",
        got - want
    );
}

/// A beam a face or a few faces wide takes the normal's share on the faces within each `zσ`.
#[test]
fn a_beam_a_few_faces_wide_puts_the_normals_share_within_each_sigma() {
    // 61 faces, `σ` one face: the middle face spans ±½σ, the middle three ±1½σ, five ±2½σ, and the
    // boundary ±30½σ, where the normal holds all of it to the last bit.
    let (n, w) = (61, 2.0 / 61.0);
    let s = landed(n, w);
    holds(
        "61 faces, σ a face: the middle one",
        s[30],
        WITHIN_HALF,
        bound(n, w, 2.0),
    );
    holds(
        "61 faces, σ a face: the middle three",
        sum(&s[29..32]),
        WITHIN_ONE_AND_A_HALF,
        bound(n, w, 2.0),
    );
    holds(
        "61 faces, σ a face: the middle five",
        sum(&s[28..33]),
        WITHIN_TWO_AND_A_HALF,
        bound(n, w, 2.0),
    );

    // 61 faces, `w` one face, `σ` half of one: the middle face spans ±1σ.
    let (n, w) = (61, 1.0 / 61.0);
    let s = landed(n, w);
    holds(
        "61 faces, w a face: the middle one",
        s[30],
        WITHIN_ONE,
        bound(n, w, 2.0),
    );

    // 60 faces, `σ` two: no face is centred, and the middle four, eight and twelve span ±1σ, ±2σ
    // and ±3σ. The boundary is ±15σ.
    let (n, w) = (60, 4.0 / 60.0);
    let s = landed(n, w);
    holds(
        "60 faces, σ two: the middle four",
        sum(&s[28..32]),
        WITHIN_ONE,
        bound(n, w, 2.0),
    );
    holds(
        "60 faces, σ two: the middle eight",
        sum(&s[26..34]),
        WITHIN_TWO,
        bound(n, w, 2.0),
    );
    holds(
        "60 faces, σ two: the middle twelve",
        sum(&s[24..36]),
        WITHIN_THREE,
        bound(n, w, 2.0),
    );
    // And the two halves of the middle are each half of it: the beam has no side.
    holds(
        "60 faces, σ two: faces 28 and 29",
        sum(&s[28..30]),
        WITHIN_ONE / 2.0,
        bound(n, w, 2.0),
    );
    holds(
        "60 faces, σ two: faces 30 and 31",
        sum(&s[30..32]),
        WITHIN_ONE / 2.0,
        bound(n, w, 2.0),
    );

    // 60 faces, `w` two, `σ` one: the middle two span ±1σ.
    let (n, w) = (60, 2.0 / 60.0);
    let s = landed(n, w);
    holds(
        "60 faces, w two: the middle two",
        sum(&s[29..31]),
        WITHIN_ONE,
        bound(n, w, 2.0),
    );
}

/// On faces of their own areas the beam follows the boundary's cumulative area, and what the
/// boundary does not hold of the normal is shared over what it does.
#[test]
fn a_beam_on_faces_of_their_own_areas_takes_its_share_by_place_not_by_index() {
    // Areas 3, 1, 1, 3 of a span of 8, a beam of `w` a quarter, `σ` an eighth: the middle two
    // span ±1σ and the boundary ±4σ, so the middle pair takes P(|Z| < 1) of P(|Z| < 4).
    let a = 0.5e-6;
    let areas = [3.0, 1.0, 1.0, 3.0].map(|k| Area::from_si(k * a)).to_vec();
    let (n, w) = (4, 0.25);
    let s = landed_on(Interface::from_areas("face", areas), w);
    let inside = WITHIN_ONE / WITHIN_FOUR;
    holds("3 1 1 3: face 1", s[1], inside / 2.0, bound(n, w, 2.0));
    holds("3 1 1 3: face 2", s[2], inside / 2.0, bound(n, w, 2.0));
    holds(
        "3 1 1 3: face 0",
        s[0],
        (1.0 - inside) / 2.0,
        bound(n, w, 2.0),
    );
    holds(
        "3 1 1 3: face 3",
        s[3],
        (1.0 - inside) / 2.0,
        bound(n, w, 2.0),
    );

    // Areas 1, 1, 2, 4, which no mirror maps onto themselves, so a beam that took its faces in
    // the wrong order, or found its centre by counting them, would land somewhere else. The
    // same beam: the centre is the edge between faces 2 and 3, and the boundary is −4σ to 4σ.
    // Face 3 spans 0 to 4σ, face 2 −2σ to 0, face 1 −3σ to −2σ and face 0 −4σ to −3σ.
    let areas = [1.0, 1.0, 2.0, 4.0].map(|k| Area::from_si(k * a)).to_vec();
    let s = landed_on(Interface::from_areas("face", areas), w);
    let whole = WITHIN_FOUR;
    holds("1 1 2 4: face 3", s[3], 0.5, bound(n, w, 2.0));
    holds(
        "1 1 2 4: face 2",
        s[2],
        WITHIN_TWO / 2.0 / whole,
        bound(n, w, 2.0),
    );
    holds(
        "1 1 2 4: face 1",
        s[1],
        (WITHIN_THREE - WITHIN_TWO) / 2.0 / whole,
        bound(n, w, 2.0),
    );
    holds(
        "1 1 2 4: face 0",
        s[0],
        (WITHIN_FOUR - WITHIN_THREE) / 2.0 / whole,
        bound(n, w, 2.0),
    );
}

/// A beam narrower than a face lands on the face its centre is on, and where its centre is the
/// edge two faces share, half on each.
#[test]
fn a_beam_narrower_than_a_face_lands_on_the_face_its_centre_is_on() {
    // `1e-6` is what `Beam` holds a waist to, and the rest are held to it. Only some of them need
    // to be: at `1e-300` the beam's `√2/w` is still finite and lands where `1e-6` does, but at a
    // subnormal waist it overflows, the middle edge of 60 faces is `∞ × 0`, and at zero, below
    // zero, `NaN` or `−∞` no face takes a number — each was a beam spread evenly over every face.
    for w in [
        1e-4,
        1e-5,
        1e-6,
        1e-300,
        5e-324,
        0.0,
        -0.08,
        f64::NAN,
        f64::NEG_INFINITY,
    ] {
        let s = landed(61, w);
        for (i, &x) in s.iter().enumerate() {
            let want = if i == 30 { 1.0 } else { 0.0 };
            assert_eq!(x, want, "61 faces at {w:e}: face {i} took {x}");
        }
        let s = landed(60, w);
        for (i, &x) in s.iter().enumerate() {
            let want = if i == 29 || i == 30 { 0.5 } else { 0.0 };
            assert_eq!(x, want, "60 faces at {w:e}: face {i} took {x}");
        }
    }
}

/// The beam has no side: on a boundary that is its own mirror image, each face takes what its
/// mirror takes, to the bit, at any waist.
#[test]
fn a_beam_takes_on_each_face_what_it_takes_on_its_mirror() {
    let areas = [3.0, 1.0, 1.0, 3.0]
        .map(|k| Area::from_si(k * 0.5e-6))
        .to_vec();
    for boundary in [
        Interface::uniform("face", 61, Area::from_si(0.5e-6)),
        Interface::uniform("face", 60, Area::from_si(0.5e-6)),
        Interface::uniform("face", 41, Area::from_si(0.5e-6)),
        Interface::uniform("face", 10, Area::from_si(0.5e-6)),
        Interface::from_areas("face", areas),
    ] {
        let n = boundary.faces();
        for w in [1e-4, 1.0 / 61.0, 0.02, 0.08, 0.12, 0.5, 1e3, 1e300] {
            let s = landed_on(boundary.clone(), w);
            for i in 0..n / 2 {
                assert_eq!(
                    s[i].to_bits(),
                    s[n - 1 - i].to_bits(),
                    "{n} faces at {w:e}: face {i} took {} and its mirror {}",
                    s[i],
                    s[n - 1 - i]
                );
            }
        }
    }
}

/// A waist of `+∞` spreads the beam by area, which is the flat beam a waist grows toward, and a
/// finite waist far wider than the boundary lands flat to the rounding of the faces' edges; and
/// every share is a number at zero or above, summing to what was paid.
#[test]
fn a_beam_too_wide_to_tell_faces_apart_is_spread_by_area() {
    let areas = [3.0, 1.0, 1.0, 3.0]
        .map(|k| Area::from_si(k * 0.5e-6))
        .to_vec();
    // Each face's area over the boundary's, which is the closed form of a flat beam: an eighth
    // is exact, and `1/n` a rounding of it.
    let n61 = vec![1.0 / 61.0; 61];
    let n60 = vec![1.0 / 60.0; 60];
    for (boundary, by_area) in [
        (Interface::uniform("face", 61, Area::from_si(0.5e-6)), n61),
        (Interface::uniform("face", 60, Area::from_si(0.5e-6)), n60),
        (
            Interface::from_areas("face", areas),
            vec![3.0 / 8.0, 1.0 / 8.0, 1.0 / 8.0, 3.0 / 8.0],
        ),
    ] {
        let n = boundary.faces();
        // At `+∞` the kernel spreads it, `total × area / Σ areas`, the sum `n` ulp off its own.
        let s = landed_on(boundary.clone(), f64::INFINITY);
        let bound = 2.0 * n as f64 * f64::EPSILON;
        for (i, (got, want)) in s.iter().zip(&by_area).enumerate() {
            assert!(
                (got / want - 1.0).abs() <= bound,
                "{n} faces at +∞: face {i} took {got:.17}, its area's share {want:.17}, \
                 bound {bound:.2e} of it"
            );
        }
        // At 1e300 each face's share is its width times the integrand's slope at the centre,
        // and a width is two edges good to `n` ulp of the span each, against the smallest face's
        // share of it: `2n` ulp over that share at most, `2n²` on equal faces.
        let s = landed_on(boundary.clone(), 1e300);
        let smallest = by_area.iter().cloned().fold(f64::INFINITY, f64::min);
        let bound = 2.0 * n as f64 / smallest * f64::EPSILON;
        for (i, (got, want)) in s.iter().zip(&by_area).enumerate() {
            assert!(
                (got / want - 1.0).abs() <= bound,
                "{n} faces at 1e300: face {i} took {got:.17}, its area's share {want:.17}, \
                 bound {bound:.2e} of it"
            );
        }
    }

    for (n, w) in [
        (61, 0.08),
        (60, 0.08),
        (61, 0.02),
        (41, 0.12),
        (10, 0.5),
        (61, 1e3),
    ] {
        let s = landed(n, w);
        assert!(
            s.iter().all(|x| x.is_finite() && *x >= 0.0),
            "{n} faces at {w}: a share below zero or not a number: {s:?}"
        );
        holds(
            &format!("{n} faces at {w}: the total"),
            sum(&s),
            1.0,
            n as f64 * f64::EPSILON,
        );
    }
}

/// A face narrower than the arithmetic can tell takes nothing, and never less than nothing.
///
/// `erf` is good to 3.5 ulp and not promised monotone to the last bit, and is not: measured, of
/// 6,000,000 pairs of neighbouring inputs sampled across [−0.6, 0.6], 45,127 decrease. Faces of
/// areas 1, ε and 2.5 put the middle one's edges `2ε/7` apart in `u`, 1.3e-16 of `√2 u / w` at a
/// waist of 0.69, about `−0.44` out, where the Gaussian's integral across it is about 7e-17 of the
/// beam; and at 533 of the 58,841 waists swept here its two `erf`s came out the wrong way round,
/// a face the beam would cool. Each share is held at zero or above, the middle one to the bound
/// every share is held to, and the three to what was paid.
#[test]
fn a_face_narrower_than_the_arithmetic_takes_nothing_and_never_less() {
    let areas = [1.0, f64::EPSILON, 2.5].map(Area::from_si).to_vec();
    let boundary = Interface::from_areas("face", areas);
    let mut w = 0.66f64;
    while w < 0.70 {
        let s = landed_on(boundary.clone(), w);
        for (i, x) in s.iter().enumerate() {
            assert!(
                x.is_finite() && *x >= 0.0,
                "1 ε 2.5 at {w}: face {i} took {x:e}, a face the beam cools"
            );
        }
        let within = bound(3, w, 2.0);
        assert!(
            s[1] <= within,
            "1 ε 2.5 at {w}: the middle face took {:e}, bound {within:.3e}",
            s[1]
        );
        holds(
            &format!("1 ε 2.5 at {w}: the total"),
            sum(&s),
            1.0,
            3.0 * f64::EPSILON,
        );
        w *= 1.0 + 1e-6;
    }
}

/// A face far out in the beam's tail takes its share of it, and not nothing.
///
/// There `erf` is within a rounding of ±1 at both of the face's edges, and a share taken as the
/// difference of two of them is zero; `erfc` keeps it. On 60 faces with `σ` one face, face
/// `30 + j` spans `jσ` to `(j + 1)σ` and takes `P(j < Z < j + 1)`, and the boundary holds ±30σ,
/// all of the normal to the last bit.
///
/// The bound is relative: `erfc` at `x` moves by `2x` of itself for each unit `x` moves, an edge
/// is good to `n` ulp of the span and `√2/w` turns that into `x`; and the face's two `erfc`s at
/// 3.5 ulp each, over a total good to `n` of them.
#[test]
fn a_face_far_out_in_the_tail_takes_its_share_and_not_nothing() {
    let (n, w) = (60, 2.0 / 60.0);
    let s = landed(n, w);
    let k = std::f64::consts::SQRT_2 / w;
    for (j, want) in [
        (5, 2.856_649_842_341_562_3e-7),
        (10, 7.619_661_958_203_076e-24),
        (20, 2.753_624_115_326_955_5e-89),
        (25, 3.056_696_706_357_800_5e-138),
    ] {
        let x = (j + 1) as f64 / std::f64::consts::SQRT_2;
        let bound = 2.0 * x * k * n as f64 * f64::EPSILON + (7.0 + 3.5 * n as f64) * f64::EPSILON;
        for face in [30 + j, 29 - j] {
            let got = s[face];
            assert!(
                (got / want - 1.0).abs() <= bound,
                "face {face}, {j}σ to {}σ out: took {got:e}, the normal's {want:e}, off by {:.3e} \
                 of it, bound {bound:.3e}",
                j + 1,
                got / want - 1.0
            );
        }
    }
    // And every face takes something: the farthest, 29σ to 30σ out, about 1e-186 of it.
    for (i, x) in s.iter().enumerate() {
        assert!(
            *x > 0.0,
            "face {i} took {x}: the Gaussian is above zero everywhere"
        );
    }
}
