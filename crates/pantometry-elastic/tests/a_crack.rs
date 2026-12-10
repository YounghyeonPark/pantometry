//! A crack along a plane of the grid, and the energy release rate its front reads, against two
//! closed forms: one the grid meets exactly, and one it converges to at its own order.

use pantometry_core::Domain;
use pantometry_elastic::{Axis, Block, Creep, Elastic, Face, Kinematics, Yield};
use pantometry_units::{Density, Length, Pressure, Temperature};

use glam::DVec3;

const E: f64 = 2.0e8;
const CELL: f64 = 1.0e-3;
const TOL: f64 = 1.0e-12;

fn material(nu: f64) -> Elastic {
    Elastic::new(Pressure::from_si(E), nu, Density::from_si(1000.0)).expect("a material")
}

/// Lamé's `λ + 2μ`, the modulus of a strain that nothing lets the material contract across.
fn constrained_modulus(nu: f64) -> f64 {
    E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))
}

/// The strip's depth, length and width, in cells.
const DEPTH: usize = 4;
const LENGTH: usize = 96;
const WIDTH: usize = 3;

/// Half of a strip cracked for `a` cells on one face: the opposite face is clamped and moved off
/// the plane by `delta`, and nothing lets it contract across the width or along the length ahead of
/// the crack. Returns `G` and the strain energy.
///
/// `rotated` lays the same strip another way: cracked on its high `y` face rather than its low `z`
/// one, running along `z` rather than `x`, and as wide along `x` — so that the crack's normal
/// points the other way, it runs along another axis, and its width is read from a third. And it
/// holds the cracked face at a displacement first, which the crack must replace.
fn strip(nu: f64, rotated: bool, a: usize, delta: f64) -> (f64, f64) {
    let (counts, cracked, pulled, toward, ahead, sides) = if rotated {
        (
            (WIDTH, DEPTH, LENGTH),
            Face::YHigh,
            Face::YLow,
            Axis::Z,
            Face::ZHigh,
            [Face::XLow, Face::XHigh],
        )
    } else {
        (
            (LENGTH, WIDTH, DEPTH),
            Face::ZLow,
            Face::ZHigh,
            Axis::X,
            Face::XHigh,
            [Face::YLow, Face::YHigh],
        )
    };
    let mut b = Block::new("strip", counts, Length::from_si(CELL), material(nu));
    for side in sides {
        b.roller(side);
    }
    b.roller(ahead);
    b.clamp(pulled);
    b.displace(pulled, Length::from_si(delta));
    if rotated {
        b.displace(cracked, Length::from_si(delta));
    }
    assert!(b.crack(cracked, toward, a));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    // The front is where the crack was put: shut at `a` and open a cell behind it, all the way
    // across. The strip's `G` does not depend on where the front is, so nothing below would see a
    // crack a cell longer than asked for.
    let axis = cracked.axis();
    for across in 0..=WIDTH {
        let (front, behind) = if rotated {
            (
                b.displacement_at(across, DEPTH, a),
                b.displacement_at(across, DEPTH, a - 1),
            )
        } else {
            (
                b.displacement_at(a, across, 0),
                b.displacement_at(a - 1, across, 0),
            )
        };
        let (front, behind) = (front.to_si()[axis], behind.to_si()[axis]);
        assert!(
            front == 0.0 && behind.abs() > 0.0,
            "rotated {rotated}: the front at {a} moved {front:e}, the node behind it {behind:e}"
        );
    }
    let g = b
        .energy_release_rate()
        .expect("a converged, cracked, elastic body has a G");
    (g.to_si(), b.strain_energy().to_si())
}

/// **A strip pulled open ahead of a long crack releases exactly what it held** (Rice 1968, the
/// strip that makes the J-integral a one-line argument). Far ahead of the front the strip is
/// strained uniformly by `δ/h`, holding `½(λ+2μ)(δ/h)²` per unit volume; far behind, its half is
/// moved off the plane bodily and holds nothing. The crack growing by `da` turns a slice of the
/// one into the other, so `G = 2 · ½(λ+2μ)(δ/h)² · h = (λ+2μ)δ²/h` — both halves, whatever the
/// field at the front is.
///
/// **And the grid meets it exactly**, not at its order: on a uniform grid the field around the
/// front only moves with it, so the opening behind the front now *is* the one the front will have,
/// and crack closure is the energy difference itself. What is left is the ends, where the strip is
/// not yet uniform, and that decays exponentially with how far they are from the front. Measured,
/// with each end twelve depths away: `6.2e-11` at `ν = 0.3`, where six depths left `3.3e-6`. At
/// `ν = 0` the end is already below the solve: crack closure reads `2.1e-12` at this tolerance and
/// `1.6e-13` at `1e-14`, a closing force being first order in the residual where an energy is
/// second. The tolerance is the `ν = 0.3` end with a factor of sixteen to spare. Three cells wide
/// rather than one, so that the nodes at the edges of the front, which carry half a cell's force
/// each, are not the whole front.
#[test]
fn a_strip_pulled_open_releases_exactly_what_it_held() {
    let delta = 1.0e-6;
    for rotated in [false, true] {
        for nu in [0.0, 0.3] {
            let exact = constrained_modulus(nu) * delta * delta / (DEPTH as f64 * CELL);
            let (g, before) = strip(nu, rotated, LENGTH / 2, delta);
            assert!(
                (g / exact - 1.0).abs() <= 1.0e-9,
                "rotated {rotated}, ν = {nu}: crack closure reads {g:e} J/m², the strip holds \
                 {exact:e}"
            );
            // The same, by the energy the body gives up as the crack grows by one cell — the
            // definition, read from two solves rather than one. Twice the half's loss, over the
            // whole body's new crack.
            let (_, after) = strip(nu, rotated, LENGTH / 2 + 1, delta);
            let released = 2.0 * (before - after) / (CELL * WIDTH as f64 * CELL);
            assert!(
                (released / exact - 1.0).abs() <= 1.0e-9,
                "rotated {rotated}, ν = {nu}: one cell of growth released {released:e} J/m², \
                 the strip holds {exact:e}"
            );
        }
    }
}

/// One arm of a double cantilever beam — `h` cells deep, cracked for `a` and bonded for `ahead`,
/// clamped at the far end — under a shear `p` across the end at the crack's mouth, opening it.
/// Returns `G` and the strain energy.
fn cantilever(h: usize, a: usize, ahead: usize, p: f64) -> (f64, f64) {
    let mut b = Block::new(
        "arm",
        (a + ahead, 1, h),
        Length::from_si(CELL),
        material(0.0),
    );
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.clamp(Face::XHigh);
    assert!(b.crack(Face::ZLow, Axis::X, a));
    let depth = h as f64 * CELL;
    b.traction(Face::XLow, DVec3::new(0.0, 0.0, p / (depth * CELL)));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    let g = b
        .energy_release_rate()
        .expect("a converged, cracked, elastic body has a G");
    (g.to_si(), b.strain_energy().to_si())
}

/// **A double cantilever beam against beam theory, at the grid's order.** Each arm is a cantilever
/// of length `a` under its end load `P`, of compliance `4a³/(Eb h³)`, so `G = P²/2b · dC/da` is
/// `12P²a²/(Eb²h³)` — two arms, `C` the opening over the load. That is the limit of a long crack: a
/// real arm is not held rigidly where the crack ends, and the root turns and shears, which costs
/// what a crack longer by `χh` would (Kanninen 1973). So the closed form is the **slope**,
/// `d√G/da = P √(12/(Eb²h³))`, and the root's `χ` is not stated here: it is still moving at
/// sixteen cells through an arm, at first order, which is crack closure's own error (the next
/// test) and which the slope does not see. The slope between `a/h` of 15 and 20 is the one between
/// 10 and 15 within `2e-6`, so it is the slope and not the root.
///
/// **And the grid's error is a closed form too.** At `ν = 0` a column of `n` square bilinear
/// cells bends as a beam `1 + 1/(2n²)` times as stiff — the parasitic shear, which goes as the
/// square of the cell over the depth — so the slope is short by `1 − (1 + 1/(2n²))^(−½)`:
/// `5.72e-2`, `1.53e-2`, `3.88e-3` at two, four and eight cells. Measured, `5.701e-2`,
/// `1.522e-2`, `3.872e-3`: within `0.33%` of it at every depth, what is left being the root's
/// `(h/a)²`. Held to 1%.
#[test]
fn a_double_cantilever_beam_converges_to_beam_theory() {
    let p = 1.0;
    for n in [2usize, 4, 8] {
        let depth = n as f64 * CELL;
        let theory = p * (12.0 / (E * CELL * CELL * depth * depth * depth)).sqrt();
        let short = cantilever(n, 10 * n, 10 * n, p).0.sqrt();
        let long = cantilever(n, 15 * n, 10 * n, p).0.sqrt();
        let error = 1.0 - (long - short) / (5.0 * depth) / theory;
        let stiffer = 1.0 + 1.0 / (2.0 * (n * n) as f64);
        let predicted = 1.0 - 1.0 / stiffer.sqrt();
        assert!(
            (error / predicted - 1.0).abs() <= 0.01,
            "{n} cells deep, the slope is short by {error:e}, where the brick's parasitic shear \
             makes it {predicted:e}"
        );
    }
}

/// **Crack closure converges to the energy a crack's growth releases, at first order.** Away from
/// a steady state the opening the front will have is not the one the row behind it has now, and
/// the difference goes as the cell. Read against the definition in the double cantilever beam:
/// under a dead load the body gives up `−dΠ = +dU` as the crack grows (Clapeyron), so one cell of
/// growth releases `2ΔU/(Δa·b)` over both halves. Measured, crack closure is short of it by
/// `4.6e-2`, `2.3e-2`, `1.2e-2` at two, four and eight cells through an arm: ratios of `1.98` and
/// `1.99`, the two of a first-order error. Each ratio is held to within a tenth of two.
#[test]
fn crack_closure_converges_to_the_energy_released_at_first_order() {
    let p = 1.0;
    let errors: Vec<f64> = [2usize, 4, 8]
        .into_iter()
        .map(|n| {
            let (closure, before) = cantilever(n, 10 * n, 10 * n, p);
            let (_, after) = cantilever(n, 10 * n + 1, 10 * n, p);
            let released = 2.0 * (after - before) / (CELL * CELL);
            1.0 - closure / released
        })
        .collect();
    assert!(errors.iter().all(|e| *e > 0.0), "errors {errors:?}");
    for pair in errors.windows(2) {
        let rate = pair[0] / pair[1];
        assert!(
            (rate - 2.0).abs() <= 0.2,
            "halving the cell cut closure's error by {rate}, not the two of first order: \
             {errors:?}"
        );
    }
}

/// A small strip, cracked for three of its eight cells and pulled open, with `configure` done to it
/// first. Returns it solved.
fn small(configure: impl FnOnce(&mut Block)) -> Block {
    let mut b = Block::new("strip", (8, 1, 2), Length::from_si(CELL), material(0.3));
    configure(&mut b);
    assert!(b.crack(Face::ZLow, Axis::X, 3));
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.clamp(Face::XHigh);
    b.clamp(Face::ZHigh);
    b.displace(Face::ZHigh, Length::from_si(1.0e-6));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    b
}

/// **What `crack` refuses, and what has no `G`.**
#[test]
fn a_crack_is_refused_what_it_cannot_be_and_read_only_when_it_is_one() {
    let mut b = Block::new("strip", (8, 1, 2), Length::from_si(CELL), material(0.3));
    assert!(!b.crack(Face::ZLow, Axis::Z, 3), "along its own normal");
    assert!(!b.crack(Face::ZLow, Axis::X, 0), "no crack is a roller");
    assert!(
        !b.crack(Face::ZLow, Axis::X, 9),
        "past the last node, no front"
    );
    assert!(
        !b.crack(Face::ZLow, Axis::X, 8),
        "a front at the last node is the body's edge"
    );
    assert_eq!(b.crack_length(), None, "a refused crack leaves none");
    assert_eq!(b.energy_release_rate(), None, "no crack, no G");
    assert!(
        b.crack(Face::ZLow, Axis::X, 7),
        "a front a cell from the edge is a front"
    );
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.clamp(Face::XHigh);
    b.clamp(Face::ZHigh);
    b.displace(Face::ZHigh, Length::from_si(1.0e-6));
    assert_eq!(b.energy_release_rate(), None, "unsolved, no G");

    let mut b = small(|_| {});
    assert_eq!(b.crack_length(), Some(Length::from_si(3.0 * CELL)));
    let g = b.energy_release_rate().expect("solved, a G");
    assert!(
        g.to_si() > 0.0,
        "a crack pulled open releases energy: {g:?}"
    );

    // A crack moved since the solve is not the crack the solve was of.
    b.checkpoint();
    assert!(b.crack(Face::ZLow, Axis::X, 5));
    assert_eq!(
        b.crack_length(),
        Some(Length::from_si(5.0 * CELL)),
        "the crack moved"
    );
    assert_eq!(b.energy_release_rate(), None, "a moved crack, unsolved");
    // And a checkpoint keeps the crack with the holds that are it: put back, solved again, it
    // reads what it read, bit for bit.
    b.restore();
    assert_eq!(
        b.crack_length(),
        Some(Length::from_si(3.0 * CELL)),
        "the crack the checkpoint kept"
    );
    assert!(b.solve(TOL));
    assert_eq!(
        b.energy_release_rate(),
        Some(g),
        "the restored crack reads what it read"
    );

    // Something else holding the face is no longer the crack, and is not read as one: the whole
    // face rolled over, or only its mouth clamped shut.
    let mut b = small(|_| {});
    b.roller(Face::ZLow);
    assert!(b.solve(TOL));
    assert_eq!(
        b.energy_release_rate(),
        None,
        "a face rolled over its crack"
    );
    let mut b = small(|_| {});
    b.clamp(Face::XLow);
    assert!(b.solve(TOL));
    assert_eq!(b.energy_release_rate(), None, "a mouth clamped shut");

    // A body that can yield or creep gives up more than elastic energy, and a finite one's energy
    // is not the small-strain energy crack closure reads: none has this G.
    let b = small(|b| {
        let m = b.material();
        let y = Yield::new(Pressure::from_si(1.0e12), Pressure::from_si(0.0)).expect("a yield");
        assert!(b.set_yield(m, y));
    });
    assert_eq!(b.energy_release_rate(), None, "a body that can yield");
    let b = small(|b| {
        let m = b.material();
        let c = Creep::new(1.0e-60, 3.0, 1.0e5).expect("a creep law");
        assert!(b.set_creep(m, c));
        assert!(b.set_temperature(|_, _, _| Temperature::from_si(300.0)));
    });
    assert_eq!(b.energy_release_rate(), None, "a body that can creep");
    let b = small(|b| assert!(b.set_kinematics(Kinematics::Finite)));
    assert_eq!(b.energy_release_rate(), None, "a body of finite kinematics");
}
