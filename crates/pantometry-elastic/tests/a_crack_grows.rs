//! A crack grown by Griffith's criterion, `G ≥ G_c`, against the three ways a loading can answer
//! it: a strip whose `G` does not depend on the crack, an arm held at a fixed turn whose `G` falls
//! as the crack grows, and an arm under a dead load whose `G` rises.

use pantometry_core::Domain;
use pantometry_elastic::{Axis, Block, Elastic, EnergyReleaseRate, Face, Growth, Yield};
use pantometry_units::{Density, Length, Pressure};

use glam::DVec3;

const E: f64 = 2.0e8;
const CELL: f64 = 1.0e-3;
const TOL: f64 = 1.0e-12;

fn material(nu: f64) -> Elastic {
    Elastic::new(Pressure::from_si(E), nu, Density::from_si(1000.0)).expect("a material")
}

fn toughness(g: f64) -> EnergyReleaseRate {
    EnergyReleaseRate::from_si(g)
}

/// The books: what the body holds and what its crack's growth released is what was put in, so the
/// energy entry is nothing, to the rounding of the largest thing added to it.
///
/// That says the two books a cell of growth is entered in agree — the work taken in and the
/// fracture work — and **not** that the amount entered is right: any amount, entered in both,
/// balances. What checks the amount is a closed form for it, which each test states beside this.
fn balanced(b: &Block, label: &str) {
    let ledger = b.ledger();
    let (sum, scale) = (
        ledger.get("energy").expect("energy"),
        ledger.scale_of("energy").expect("a scale"),
    );
    assert!(
        sum.abs() <= 1e-12 * scale,
        "{label}: ledger {sum:e} of {scale:e}"
    );
}

/// The strip's depth, length and width, in cells, and where its crack starts.
const DEPTH: usize = 4;
const LENGTH: usize = 96;
const WIDTH: usize = 1;
const START: usize = LENGTH / 2;

/// Half of a strip cracked for `START` cells on its low `z` face, its high one clamped and moved
/// off the plane by `delta`, and held across its width and ahead of the crack. Solved.
fn strip(nu: f64, delta: f64) -> Block {
    let counts = (LENGTH, WIDTH, DEPTH);
    let mut b = Block::new("strip", counts, Length::from_si(CELL), material(nu));
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.roller(Face::XHigh);
    b.clamp(Face::ZHigh);
    b.displace(Face::ZHigh, Length::from_si(delta));
    assert!(b.crack(Face::ZLow, Axis::X, START));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    b
}

/// **A strip at its toughness: the case between.** Ahead of a long crack the strip releases
/// `(λ+2μ)δ²/h` whatever the crack's length (the first test of `a_crack.rs`), so held at its
/// opening it is neither stable nor unstable: a toughness a millionth above that, and the crack
/// does not move; a millionth below, and it runs until something other than the crack takes `G`
/// down — the strip's far end, which it has to come within a few depths of to do it. Measured,
/// the front stops at 72 cells of 96, six depths from the end, where the end has taken `1.04e-6`
/// off. The end's effect decays by `e` every `0.55` of a depth — `3.3e-6` at six depths and
/// `6.2e-11` at twelve, in `a_crack.rs` — which puts a millionth of `G` at six and a half; held to
/// stopping between five and seven and a half.
///
/// **And what it gave up was the toughness's.** Every cell of growth was taken at `G ≥ G_c`, and
/// while the field only moves with the front what a cell releases *is* the `G` closure read before
/// it. Near the far end it is not, and a last cell can release less than `G_c` — so that the energy
/// released per unit of new crack lies between `G_c` and the `G` it started at is measured, not
/// implied: `9.7e-8` below the strip's `G`, inside the `1e-6` between the two. And it is all
/// strain energy: the grip does not move, so it does no work, and what the body was put to stays
/// what it was — to the rounding of two dozen sums of the strain energy, `1e-12` of it.
#[test]
fn a_strip_at_its_toughness_runs_and_above_it_does_not() {
    let (nu, delta) = (0.3, 1.0e-6);
    let modulus = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let g = modulus * delta * delta / (DEPTH as f64 * CELL);

    let mut b = strip(nu, delta);
    let held = b.strain_energy().to_si();
    assert_eq!(
        b.grow_crack(toughness(g * (1.0 + 1e-6)), TOL),
        Some(Growth::Arrested { cells: 0 }),
        "a toughness a millionth above the strip's G"
    );
    assert_eq!(b.crack_length(), Some(Length::from_si(START as f64 * CELL)));
    assert_eq!(
        b.fracture_work().to_si(),
        0.0,
        "nothing grew, nothing released"
    );
    assert_eq!(
        b.strain_energy().to_si(),
        held,
        "nothing grew, nothing moved"
    );

    let mut b = strip(nu, delta);
    let (held, put) = (b.strain_energy().to_si(), b.work_in().to_si());
    let started = b.energy_release_rate().expect("a G").to_si();
    let gc = g * (1.0 - 1e-6);
    let cells = match b.grow_crack(toughness(gc), TOL) {
        Some(Growth::Arrested { cells }) => cells,
        other => panic!("a strip below its toughness: {other:?}"),
    };
    let front = START + cells;
    println!("  ran {cells} cells, to {front} of {LENGTH}");
    // Between five and seven and a half depths from the end, a `1e-6` of the end's decay.
    let from_end = (LENGTH - front) as f64 / DEPTH as f64;
    assert!(
        (5.0..=7.5).contains(&from_end),
        "the front stopped at {front} of {LENGTH}, {from_end} depths from the end, where the \
         end's decay puts a millionth of G at six and a half"
    );

    let released = b.fracture_work().to_si();
    let per_area = 2.0 * released / (cells as f64 * CELL * WIDTH as f64 * CELL);
    println!("  released {:.3e} of the strip's G", per_area / g - 1.0);
    assert!(
        per_area >= gc && per_area <= started,
        "{cells} cells released {per_area:e} J/m² of new crack, outside [G_c, G] = [{gc:e}, \
         {started:e}]"
    );
    let lost = held - b.strain_energy().to_si();
    assert!(
        (released - lost).abs() <= 1e-12 * held,
        "released {released:e} J, where the body lost {lost:e} J at a grip that did nothing"
    );
    let now = b.work_in().to_si();
    assert!(
        (now - put).abs() <= 1e-12 * put,
        "the grip that did not move put in {now:e} J, where it had put in {put:e} J"
    );
    balanced(&b, "the strip");
}

/// One arm of a double cantilever beam, `n` cells deep and `total` long, cracked for `a` from its
/// end and clamped at the far one, its end held turned by `theta` about `y`, opening the crack:
/// a fixed rotation, the grip of a moment. Solved.
fn turned(n: usize, total: usize, a: usize, theta: f64) -> Block {
    let mut b = Block::new("arm", (total, 1, n), Length::from_si(CELL), material(0.0));
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.clamp(Face::XHigh);
    assert!(b.turn(Face::XLow, Axis::Y, theta));
    assert!(b.crack(Face::ZLow, Axis::X, a));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    b
}

/// **An arm held at a fixed turn grows its crack stably, as beam theory says.** An arm of the
/// double cantilever beam bent by a moment `M` is a cantilever of compliance `a/EI` in rotation,
/// so `G = M²/(bEI)`; held at a turn `θ` rather than a moment, `M = EIθ/a` and
/// `G = Eh³θ²/(12a²)`, which falls as the crack grows. So the front arrests where `G = G_c`, at
/// `a* = θ √(Eh³/(12 G_c))` — and goes on only as the turn does, in proportion to it.
///
/// A real arm is not held rigidly at its root, which costs what a crack longer by some `c` would,
/// and the column of `n` bilinear cells is `1 + 1/(2n²)` times as stiff. With both, beam theory
/// says the grid's front stops at the first node past `a* − c`, so each arrest says where `c` lies
/// within one cell, and all of them must say it together. Measured, two cells deep, nine turns
/// from `θ₀` to `5θ₀/3` move the front from 31 to 52 cells and agree on a `c` between `1.123` and
/// `1.381` cells. Without the bilinear stiffening they agree on none: it is a `6.1%` change in the
/// slope, `1.3` cells across the twenty-one, where the cells they agree within are a quarter of one
/// wide.
///
/// **And `c` has a closed form of its own.** Under a moment the arm carries no shear, and the
/// material ahead of the front is a Winkler foundation of stiffness `2Eb/h` (Kanninen 1973): a
/// beam on it turned by an end moment turns at the root by `M/(λEI)` (Hetényi 1946), what a crack
/// longer by `1/λ = 6^(−1/4) h` would. That is `1.278` cells, inside the window, which is held to
/// contain it — so a front that stopped a cell early or late everywhere, which the window alone
/// would only move, is seen.
///
/// And the books: the turn does no work while the crack grows, so what each growth released is
/// exactly the strain energy the arm lost through it.
#[test]
fn an_arm_held_at_a_fixed_turn_grows_stably_as_beam_theory_says() {
    let n = 2;
    let h = n as f64 * CELL;
    let base = 1.0e-3;
    // A toughness that puts beam theory's front at thirty cells at the first turn.
    let gc = E * h * h * h * base * base / (12.0 * (30.0 * CELL) * (30.0 * CELL));
    let stiffer = 1.0 + 1.0 / (2.0 * (n * n) as f64);
    let mut b = turned(n, 80, 20, base);
    let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
    let mut last = 20;
    for step in 0..=8 {
        let theta = base * (1.0 + step as f64 / 12.0);
        if step > 0 {
            assert!(b.turn(Face::XLow, Axis::Y, theta));
            assert!(b.solve(TOL), "{:?}", b.refusal());
        }
        let (held, booked) = (b.strain_energy().to_si(), b.fracture_work().to_si());
        let grew = b.grow_crack(toughness(gc), TOL);
        let front = (b.crack_length().expect("a crack").to_si() / CELL).round() as usize;
        assert!(
            matches!(grew, Some(Growth::Arrested { cells }) if cells > 0 && front == last + cells),
            "turned to {theta:e}, the crack from {last} {grew:?}, to {front}"
        );
        last = front;
        let released = b.fracture_work().to_si() - booked;
        let lost = held - b.strain_energy().to_si();
        assert!(
            (released - lost).abs() <= 1e-12 * held,
            "turned to {theta:e}: released {released:e} J, where the arm lost {lost:e} J"
        );
        let star = theta * (E * stiffer * h * h * h / (12.0 * gc)).sqrt() / CELL;
        // The front stops at the first node past `a* − c`: `front − 1 ≤ a* − c < front`.
        low = low.max(star - front as f64);
        high = high.min(star - front as f64 + 1.0);
        println!("  θ {theta:.4e}: front {front}, beam theory's {star:.3}");
    }
    println!("  one c for every arrest: ({low:.3}, {high:.3}] cells");
    // The root of a beam on a Winkler foundation of `2Eb/h`, under a moment: `6^(−1/4) h`.
    let root = n as f64 / 6.0f64.sqrt().sqrt();
    assert!(
        low < root && root <= high,
        "the arrests agree on a root shift in ({low}, {high}] cells, where a beam on its \
         foundation turns as a crack {root} cells longer would"
    );
    balanced(&b, "the turned arm");
}

/// **Under a dead load the crack runs through.** The arm of `a_crack.rs` under a shear `P` at its
/// end gives up `G = 12P²a²/(Eb²h³)`, which rises with the crack: once it is `G_c` it is more than
/// `G_c` a cell on, and the front goes to the last node it can stand at. And what that released is
/// Clapeyron's: the load does twice the work the body keeps, so the crack takes the other half —
/// the strain energy gained, here `5.98e-2` J of a `1.30e-1` J the load put in. Clapeyron holds
/// to the solve's residual, and summed over the growth the difference telescopes to the first and
/// last solves' alone, `tol·|f|·(|u₀| + |u_f|)`: about `8e-12` of the work. Measured `4.6e-12`;
/// held to `1e-10`.
#[test]
fn under_a_dead_load_the_crack_runs_through() {
    let (n, total, start) = (2, 40, 20);
    let h = n as f64 * CELL;
    let make = || {
        let mut b = Block::new("arm", (total, 1, n), Length::from_si(CELL), material(0.0));
        b.roller(Face::YLow);
        b.roller(Face::YHigh);
        b.clamp(Face::XHigh);
        assert!(b.crack(Face::ZLow, Axis::X, start));
        b.traction(Face::XLow, DVec3::new(0.0, 0.0, 1.0 / (h * CELL)));
        assert!(b.solve(TOL), "{:?}", b.refusal());
        b
    };
    let mut b = make();
    let g = b.energy_release_rate().expect("a G").to_si();
    assert_eq!(
        b.grow_crack(toughness(g * (1.0 + 1e-6)), TOL),
        Some(Growth::Arrested { cells: 0 }),
        "a toughness above the G it starts at"
    );

    let mut b = make();
    let held = b.strain_energy().to_si();
    assert_eq!(
        b.grow_crack(toughness(g * (1.0 - 1e-6)), TOL),
        Some(Growth::Severed {
            cells: total - 1 - start
        }),
        "a toughness below the G it starts at"
    );
    assert_eq!(
        b.crack_length(),
        Some(Length::from_si((total - 1) as f64 * CELL)),
        "the front at the last node it may stand at"
    );
    let released = b.fracture_work().to_si();
    let gained = b.strain_energy().to_si() - held;
    println!(
        "  released {released:.3e} J, gained {gained:.3e} J, of {:.3e} J put in",
        b.work_in().to_si()
    );
    assert!(
        (released - gained).abs() <= 1e-10 * b.work_in().to_si(),
        "a dead load's crack released {released:e} J, where the body gained {gained:e} J"
    );
    balanced(&b, "the dead-loaded arm");
    assert_eq!(
        b.grow_crack(toughness(g * (1.0 - 1e-6)), TOL),
        Some(Growth::Severed { cells: 0 }),
        "a severed body, grown again"
    );
}

/// A small strip, cracked for three of its eight cells and pulled open, with `configure` done to it
/// first. Returns it solved, and its `G`'s worth of toughness less a little.
fn small(configure: impl FnOnce(&mut Block)) -> Block {
    let mut b = Block::new("strip", (8, 1, 2), Length::from_si(CELL), material(0.3));
    configure(&mut b);
    assert!(b.crack(Face::ZLow, Axis::X, 3));
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.roller(Face::XHigh);
    b.clamp(Face::ZHigh);
    b.displace(Face::ZHigh, Length::from_si(1.0e-6));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    b
}

/// **What `grow_crack` refuses, and what it leaves.**
#[test]
fn growth_is_refused_what_it_cannot_read_and_kept_with_the_books() {
    let b = small(|_| {});
    let g = b.energy_release_rate().expect("a G").to_si();
    for bad in [0.0, -g, f64::NAN, f64::INFINITY] {
        let mut b = small(|_| {});
        assert_eq!(
            b.grow_crack(toughness(bad), TOL),
            None,
            "a toughness of {bad}"
        );
        assert_eq!(
            b.crack_length(),
            Some(Length::from_si(3.0 * CELL)),
            "a refused toughness of {bad} grew the crack"
        );
        assert!(
            b.converged(),
            "a refused toughness of {bad} unsolved the body"
        );
    }

    let mut b = Block::new("strip", (8, 1, 2), Length::from_si(CELL), material(0.3));
    assert!(b.solve(TOL));
    assert_eq!(b.grow_crack(toughness(g), TOL), None, "no crack to grow");
    assert!(b.crack(Face::ZLow, Axis::X, 3));
    assert_eq!(b.grow_crack(toughness(g), TOL), None, "a crack unsolved");

    let mut b = small(|b| {
        let m = b.material();
        let y = Yield::new(Pressure::from_si(1.0e12), Pressure::from_si(0.0)).expect("a yield");
        assert!(b.set_yield(m, y));
    });
    assert_eq!(
        b.grow_crack(toughness(0.5 * g), TOL),
        None,
        "a body that can yield"
    );

    // A solve that fails after a cell of growth: the body is left where it was solving for, says
    // it is not solved, and books nothing for a cell whose release it could not read.
    let mut b = small(|_| {});
    assert_eq!(
        b.grow_crack(toughness(0.5 * g), -1.0),
        Some(Growth::Unsolved { cells: 1 }),
        "a tolerance no solve can meet"
    );
    assert_eq!(
        b.crack_length(),
        Some(Length::from_si(4.0 * CELL)),
        "the crack a failed solve was for"
    );
    assert!(!b.converged(), "a failed solve read as converged");
    assert_eq!(
        b.fracture_work().to_si(),
        0.0,
        "an unsolved cell's release booked"
    );
    // And it reads no `G`: a closing force from a field that is not an equilibrium is not one.
    assert!(
        !b.readings()
            .iter()
            .any(|r| r.label == "energy release rate"),
        "an unsolved body read a G"
    );

    // A front at the last node it may stand at, with `G` still above the toughness, is severed
    // before it moves.
    let mut b = small(|_| {});
    assert!(b.crack(Face::ZLow, Axis::X, 7));
    assert!(b.solve(TOL));
    assert_eq!(
        b.grow_crack(toughness(f64::MIN_POSITIVE), TOL),
        Some(Growth::Severed { cells: 0 }),
        "a front at the edge"
    );

    // A checkpoint keeps what growth released with the crack that released it.
    let mut b = small(|_| {});
    b.checkpoint();
    let grew = b.grow_crack(toughness(0.5 * g), TOL);
    assert!(
        matches!(grew, Some(Growth::Arrested { cells }) if cells > 0)
            || matches!(grew, Some(Growth::Severed { .. })),
        "half its G: {grew:?}"
    );
    let released = b.fracture_work().to_si();
    assert!(released > 0.0, "growth released {released:e} J");
    let readings = b.readings();
    let read = |label: &str| {
        readings
            .iter()
            .find(|r| r.label == label)
            .map(|r| r.value)
            .unwrap_or_else(|| panic!("{label} in {readings:?}"))
    };
    assert_eq!(read("fracture work"), released);
    assert_eq!(
        read("crack length"),
        b.crack_length().expect("a crack").to_si()
    );
    assert_eq!(read("work in"), b.work_in().to_si());
    assert_eq!(
        read("energy release rate"),
        b.energy_release_rate().expect("a G").to_si()
    );
    balanced(&b, "the small strip");
    b.restore();
    assert_eq!(
        b.fracture_work().to_si(),
        0.0,
        "the release the checkpoint kept"
    );
    assert_eq!(b.crack_length(), Some(Length::from_si(3.0 * CELL)));
}

/// **A strip pulled open by its own shrinkage releases what it lost, and nothing it did not
/// hold.** Clamped on one face and held on the crack's plane ahead of the front, a strip that
/// shrinks is pulled open by nothing but itself. No load acts and no hold moves, so what the crack
/// releases is the strain energy the body loses, and what was put in stays what it was. The
/// stress-free strain is not a load doing work: `strain_energy` already subtracts it. Counted as
/// one, a crack opened this way booked three times what it released.
#[test]
fn a_strip_opened_by_its_own_shrinkage_releases_what_it_lost() {
    let mut b = Block::new("strip", (24, 1, 4), Length::from_si(CELL), material(0.3));
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.roller(Face::XHigh);
    b.clamp(Face::ZHigh);
    b.stress_free_strain(|_, _, _| -1.0e-5);
    assert!(b.crack(Face::ZLow, Axis::X, 8));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    let g = b.energy_release_rate().expect("a G").to_si();
    assert!(g > 0.0, "a shrinking strip pulls its crack open: {g:e}");
    let (held, put) = (b.strain_energy().to_si(), b.work_in().to_si());
    // What it holds is what stating the strain and solving put in, so its ledger is nothing, to
    // the rounding of energies its size; and growth must not change that.
    let ledger = |b: &Block| b.ledger().get("energy").expect("energy");
    let books = ledger(&b);
    assert!(
        books.abs() <= 1e-12 * held,
        "its books stand at {books:e} J"
    );
    let grew = b.grow_crack(toughness(0.5 * g), TOL);
    let moved = ledger(&b) - books;
    assert!(
        moved.abs() <= 1e-12 * held,
        "growth moved the shrinking strip's ledger by {moved:e} J"
    );
    assert!(
        matches!(grew, Some(Growth::Arrested { cells } | Growth::Severed { cells }) if cells > 0),
        "half its G: {grew:?}"
    );
    let released = b.fracture_work().to_si();
    let lost = held - b.strain_energy().to_si();
    println!("  {grew:?}: released {released:.6e} J, lost {lost:.6e} J");
    assert!(
        lost > 0.0 && (released - lost).abs() <= 1e-12 * held,
        "a shrinking strip released {released:e} J, where it lost {lost:e} J"
    );
    let now = b.work_in().to_si();
    assert!(
        (now - put).abs() <= 1e-12 * held,
        "nothing outside did work, and the books say {:e} J was put in",
        now - put
    );
}

#[test]
fn a_crack_pushed_shut_reads_no_energy_release_rate() {
    // The same strip, heated rather than cooled: the layer behind the front swells into the plane
    // its other half lies across. Every load here is linear, so the closing force and the opening
    // both change sign and their product does not: read as before, it is the cooled strip's `G`.
    let strip = |strain: f64| {
        let mut b = Block::new("strip", (24, 1, 4), Length::from_si(CELL), material(0.3));
        b.roller(Face::YLow);
        b.roller(Face::YHigh);
        b.roller(Face::XHigh);
        b.clamp(Face::ZHigh);
        b.stress_free_strain(move |_, _, _| strain);
        assert!(b.crack(Face::ZLow, Axis::X, 8));
        assert!(b.solve(TOL), "{:?}", b.refusal());
        b
    };
    let cooled = strip(-1.0e-5);
    assert_eq!(cooled.crack_overlap(), None, "a crack pulled open overlaps");
    let g = cooled.energy_release_rate().expect("a G").to_si();

    let mut heated = strip(1.0e-5);
    let through = heated.crack_overlap().expect("a crack pushed shut").to_si();
    // The heated strip goes as far through the plane as the cooled one opens, at its widest: the
    // field is the cooled one's reversed, and the solve from rest negates every iterate with its
    // right-hand side, so bit for bit, measured. The low `z` face's outward normal is `−z`, so
    // opening is `+z` there.
    let widest = (0..8)
        .flat_map(|i| (0..2).map(move |j| (i, j)))
        .map(|(i, j)| cooled.displacement_at(i, j, 0).to_si().z)
        .fold(f64::NEG_INFINITY, f64::max);
    println!("heated: {through:e} m through the plane; cooled open {widest:e} m at most");
    assert!(
        widest > 0.0 && through == widest,
        "a heated strip went {through:e} m through the plane, where the cooled one opens {widest:e}"
    );
    assert_eq!(heated.energy_release_rate(), None, "a shut crack read a G");
    assert!(
        !heated
            .readings()
            .iter()
            .any(|r| r.label == "energy release rate"),
        "a shut crack read a G"
    );
    assert_eq!(
        heated.grow_crack(toughness(0.5 * g), TOL),
        None,
        "a shut crack grew"
    );
    assert_eq!(heated.crack_length(), Some(Length::from_si(8.0 * CELL)));
    assert_eq!(
        Block::new("whole", (2, 1, 2), Length::from_si(CELL), material(0.3)).crack_overlap(),
        None
    );
}
