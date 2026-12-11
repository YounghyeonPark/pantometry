//! A crack grown by fatigue, `da/dN = C G_maxᵐ`, against what the law integrates to where `G` has
//! a closed form: a strip whose `G` does not depend on the crack, an arm held at a fixed turn whose
//! `G` falls as the crack grows, and an arm under a dead load whose `G` rises to the toughness.

use pantometry_core::Domain;
use pantometry_elastic::{Axis, Block, Cycled, Elastic, EnergyReleaseRate, Face, Growth, Paris};
use pantometry_units::{Density, Length, Pressure};

use glam::DVec3;

const E: f64 = 2.0e8;
const CELL: f64 = 1.0e-3;
const TOL: f64 = 1.0e-12;

fn material(nu: f64) -> Elastic {
    Elastic::new(Pressure::from_si(E), nu, Density::from_si(1000.0)).expect("a material")
}

fn rate(g: f64) -> EnergyReleaseRate {
    EnergyReleaseRate::from_si(g)
}

/// The books: what the body holds and what its crack's growth released is what was put in. That
/// the two books agree, not that the amount is right; the amount is each test's closed form's.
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

/// The strip's depth and length, in cells, and where its crack starts.
const DEPTH: usize = 4;
const LENGTH: usize = 96;
const START: usize = LENGTH / 2;

/// Half of a strip cracked for `START` cells on its low `z` face, its high one clamped and moved
/// off the plane by `delta`, held across its width and ahead of the crack. Solved.
fn strip(nu: f64, delta: f64) -> Block {
    let mut b = Block::new(
        "strip",
        (LENGTH, 1, DEPTH),
        Length::from_si(CELL),
        material(nu),
    );
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.roller(Face::XHigh);
    b.clamp(Face::ZHigh);
    b.displace(Face::ZHigh, Length::from_si(delta));
    assert!(b.crack(Face::ZLow, Axis::X, START));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    b
}

/// **Ahead of a long crack every cell takes the same cycles.** The strip releases
/// `G = (λ+2μ)δ²/h` whatever the crack's length (`a_crack.rs`), so Paris's law grows it a cell in
/// `Δa/(C Gᵐ)` cycles, every cell, and `k` cells take `k` times that — an `m` of `2.5`, so the
/// power is not one a product could take. Measured `1.2e-9` from it over ten cells: what the
/// strip's far end takes off `G`, which decays by `e` every `0.55` of a depth (`a_crack.rs`) and is
/// `5.7e-9` at the last cell's nine and a half depths, `1.4e-8` in `G^2.5`; held to `1.5e-8`.
///
/// And a cell the cycles do not pay for is not grown, and leaves nothing behind: ten and a half
/// cells' cycles grow ten, and the body is the bits of one given exactly what those ten took.
#[test]
fn ahead_of_a_long_crack_every_cell_takes_the_same_cycles() {
    let (nu, delta) = (0.3, 1.0e-6);
    let modulus = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let g = modulus * delta * delta / (DEPTH as f64 * CELL);
    let (c, m) = (1.0e-6, 2.5);
    let law = Paris::new(c, m).expect("a law");
    let per_cell = CELL / (c * g.powf(m));

    let mut b = strip(nu, delta);
    let out = b
        .grow_crack_by_cycles(law, 10.5 * per_cell, rate(1.0e9), TOL)
        .expect("grown");
    let (cells, cycles) = match out {
        Cycled::Spent { cells, cycles } => (cells, cycles),
        other => panic!("ten and a half cells' cycles: {other:?}"),
    };
    assert_eq!(cells, 10, "ten and a half cells' cycles grew {cells}");
    let off = cycles / (10.0 * per_cell) - 1.0;
    println!("  ten cells took {off:e} off Δa/(C Gᵐ) each");
    assert!(
        off.abs() <= 1.5e-8,
        "ten cells took {cycles:e} cycles, {off:e} off ten of {per_cell:e}"
    );
    assert_eq!(
        b.crack_length(),
        Some(Length::from_si((START + 10) as f64 * CELL)),
        "the front ten cells on"
    );
    // What ten cells released, against the closed form rather than against another run: each
    // cell of a strip whose field only moves with its front releases `G Δa b`, half of it this
    // block's. Measured `4.7e-10` off it, held to the far end's `5.7e-9` at the last cell, as the
    // cycles are; a restore that kept the unpaid cell's books is an eleventh's worth, a tenth, off.
    let released = b.fracture_work().to_si() / (10.0 * g * CELL * CELL / 2.0) - 1.0;
    println!("  ten cells released {released:e} off ten of G Δa b / 2");
    assert!(
        released.abs() <= 5.7e-9,
        "ten cells released {released:e} off what the strip's G says they do"
    );
    assert!(
        b.energy_release_rate().is_some(),
        "the body the unpaid cell was taken back from reads no G"
    );
    balanced(&b, "the strip cycled");

    let mut exact = strip(nu, delta);
    let paid = exact
        .grow_crack_by_cycles(law, cycles, rate(1.0e9), TOL)
        .expect("grown");
    assert_eq!(
        paid,
        Cycled::Spent { cells, cycles },
        "given exactly what ten cells took"
    );
    for (what, got, want) in [
        ("strain energy", b.strain_energy(), exact.strain_energy()),
        ("work in", b.work_in(), exact.work_in()),
        ("fracture work", b.fracture_work(), exact.fracture_work()),
    ] {
        assert_eq!(
            got.to_si().to_bits(),
            want.to_si().to_bits(),
            "the unpaid cell left its {what} behind"
        );
    }
    assert_eq!(
        b.energy_release_rate().map(|g| g.to_si().to_bits()),
        exact.energy_release_rate().map(|g| g.to_si().to_bits()),
        "the unpaid cell left its G behind"
    );
}

/// One arm of a double cantilever beam `n` cells deep, of cells `cell` long, `total` of them long,
/// cracked for `a` from its end and clamped at the far one, its end held turned by `theta`. Solved.
fn turned(n: usize, cell: f64, total: usize, a: usize, theta: f64) -> Block {
    let mut b = Block::new("arm", (total, 1, n), Length::from_si(cell), material(0.0));
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.clamp(Face::XHigh);
    assert!(b.turn(Face::XLow, Axis::Y, theta));
    assert!(b.crack(Face::ZLow, Axis::X, a));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    b
}

/// **An arm held at a fixed turn takes the cycles beam theory integrates to.** Held at a turn `θ`
/// the arm releases `G = B/(a + c)²`, `B = Eh³θ²/12`, with the root shift `c = 6^(−1/4) h` and the
/// bilinear column's stiffening in `B` (`a_crack_grows.rs`, which holds both against the grid's
/// arrests). Paris's law then grows the crack from `a₀` to `a₁` in
///
/// ```text
///   N = ((a₁ + c)^(2m+1) − (a₀ + c)^(2m+1)) / ((2m+1) C Bᵐ)
/// ```
///
/// cycles. Given those for `20` to `50` mm the front gets there to a cell, and the cycles it took
/// to where it got are off beam theory by what the `G` it integrated is: between what the `G` at
/// its two ends, each off beam theory, would make them, signed. The `G` closure reads is `1.25%`
/// above beam theory at `a₀` two cells deep and `0.52%` at the end, `0.48%` and `0.20%` four, and
/// the cycles `1.20%` and `0.47%` below. And the deeper arm is the nearer. This is not an order:
/// the reference stiffens with the column, and eight deep `G` is below it, `−4.7e-4`. That the
/// rule is second order is `a_cells_cycles_are_second_order_in_the_cell`'s.
#[test]
fn an_arm_held_at_a_fixed_turn_takes_the_cycles_beam_theory_integrates_to() {
    let (theta, h) = (1.0e-3, 2.0e-3);
    let (c, m) = (1.0e-3, 2.0);
    let law = Paris::new(c, m).expect("a law");
    let root = h / 6.0f64.sqrt().sqrt();
    let (a0, a1) = (20.0e-3, 50.0e-3);
    let mut last = f64::INFINITY;
    for n in [2usize, 4] {
        let cell = h / n as f64;
        let stiffer = 1.0 + 1.0 / (2.0 * (n * n) as f64);
        let big = E * stiffer * h * h * h * theta * theta / 12.0;
        let beam = |a: f64| big / ((a + root) * (a + root));
        let closed = |x0: f64, x1: f64| {
            let p = 2.0 * m + 1.0;
            ((x1 + root).powf(p) - (x0 + root).powf(p)) / (p * c * big.powf(m))
        };
        let total = (80.0e-3 / cell).round() as usize;
        let start = (a0 / cell).round() as usize;
        let mut b = turned(n, cell, total, start, theta);
        let first = b.energy_release_rate().expect("a G").to_si() / beam(a0) - 1.0;
        let out = b
            .grow_crack_by_cycles(law, closed(a0, a1), rate(1.0e9), TOL)
            .expect("grown");
        let (cells, cycles) = match out {
            Cycled::Spent { cells, cycles } => (cells, cycles),
            other => panic!("{n} cells deep: {other:?}"),
        };
        let reached = a0 + cells as f64 * cell;
        let last_g = b.energy_release_rate().expect("a G").to_si() / beam(reached) - 1.0;
        let off = cycles / closed(a0, reached) - 1.0;
        println!(
            "  {n} cells deep: to {:.4} mm of {:.4}, cycles {off:.3e} off beam theory, G \
             {first:.3e} at the start and {last_g:.3e} at the end",
            reached * 1e3,
            a1 * 1e3
        );
        assert!(
            (a1 - reached) / cell < 1.0 + 1e-9 && reached <= a1 + 1e-12,
            "{n} cells deep: beam theory's cycles for {a1:e} m took the front to {reached:e}"
        );
        // The cycles are a mean of `1/Gᵐ` over what the front crossed, so the `G` they integrate,
        // off beam theory by between the smaller and the larger of its two ends, puts them between
        // what each of those would: signed, so a quadrature weighted toward either end is seen.
        let (low, high) = (first.min(last_g), first.max(last_g));
        let (least, most) = ((1.0 + high).powf(-m) - 1.0, (1.0 + low).powf(-m) - 1.0);
        assert!(
            least <= off && off <= most,
            "{n} cells deep: the cycles are {off:e} off beam theory, where the G they integrate, \
             {low:e} to {high:e} off it, puts them in [{least:e}, {most:e}]"
        );
        assert!(
            off.abs() < last,
            "{n} cells deep: {off:e} off, no nearer than {last:e} the shallower arm"
        );
        last = off.abs();
        balanced(&b, "the turned arm");
    }
}

/// One arm under a shear at its end, `n = 2` deep, cracked for `a` of `40`: `a_crack.rs`'s.
fn sheared(a: usize) -> Block {
    let h = 2.0 * CELL;
    let mut b = Block::new("arm", (40, 1, 2), Length::from_si(CELL), material(0.0));
    b.roller(Face::YLow);
    b.roller(Face::YHigh);
    b.clamp(Face::XHigh);
    assert!(b.crack(Face::ZLow, Axis::X, a));
    b.traction(Face::XLow, DVec3::new(0.0, 0.0, 1.0 / (h * CELL)));
    assert!(b.solve(TOL), "{:?}", b.refusal());
    b
}

/// **Under a dead load, fatigue brings the crack to its toughness, and Griffith takes it from
/// there.** The sheared arm's `G` rises with the crack, so a toughness between what it reads at
/// twenty-nine cells and at thirty — read from copies cracked there, the midpoint, so that a
/// solve's rounding cannot move the answer — is where cycling hands over: the front stops at
/// thirty, and the next peak, grown by Griffith's criterion, runs it to the last node it may stand
/// at. That a toughness equal to the `G` is reached is the edge test's, where the bits are one
/// body's.
#[test]
fn under_a_dead_load_fatigue_brings_the_crack_to_its_toughness() {
    let at = sheared(30).energy_release_rate().expect("a G").to_si();
    let below = sheared(29).energy_release_rate().expect("a G").to_si();
    assert!(
        below < at,
        "G rises with the crack: {below:e} at 29, {at:e} at 30"
    );
    let gc = 0.5 * (below + at);
    let law = Paris::new(1.0e-3, 2.0).expect("a law");
    let mut b = sheared(20);
    let out = b
        .grow_crack_by_cycles(law, f64::INFINITY, rate(gc), TOL)
        .expect("grown");
    let (cells, cycles) = match out {
        Cycled::Critical { cells, cycles } => (cells, cycles),
        other => panic!("a rising G under endless cycles: {other:?}"),
    };
    assert_eq!(
        cells, 10,
        "the front stopped {cells} cells on, not at thirty"
    );
    assert!(
        cycles > 0.0 && cycles.is_finite(),
        "ten cells took {cycles} cycles"
    );
    balanced(&b, "the sheared arm cycled");
    // To the last node the front may stand at, where the clamp a cell on takes `G` back below a
    // toughness this high: it arrests there rather than reporting the body severed, which a
    // toughness read at twenty cells does not (`a_crack_grows.rs`).
    assert_eq!(
        b.grow_crack(rate(gc), TOL),
        Some(Growth::Arrested { cells: 40 - 1 - 30 }),
        "the next peak, by Griffith"
    );
    balanced(&b, "the sheared arm severed");
}

/// **What the law cannot read, refused, and the ways it stops without growing.** A law of no
/// coefficient or exponent and a cycle of no `G` are refused by name; cycles that are not a
/// number, a toughness that is not one, and a body that reads no `G` are refused and change
/// nothing. No cycles grow nothing; a `G` of nothing grows nothing under any number of them; a
/// toughness equal to the `G` it starts at hands over at once; a cell on that cannot be solved
/// leaves the body as it was; and a short strip under endless cycles stops at the last node it
/// may stand at. A crack that shuts a cell on, [`Cycled::Shut`], is not reached here: no body in
/// these tests is open at its front and shut a cell on.
#[test]
fn what_the_law_cannot_read_is_refused_and_nothing_grows_for_nothing() {
    for (c, m) in [
        (0.0, 2.0),
        (-1.0, 2.0),
        (f64::NAN, 2.0),
        (f64::INFINITY, 2.0),
        (1.0, 0.0),
        (1.0, -2.0),
        (1.0, f64::NAN),
        (1.0, f64::INFINITY),
    ] {
        assert_eq!(Paris::new(c, m), None, "a law of {c} and {m}");
    }
    let law = Paris::new(3.0e-7, 2.5).expect("a law");
    assert_eq!((law.coefficient(), law.exponent()), (3.0e-7, 2.5));
    for g in [-1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(law.rate(rate(g)), None, "a cycle of G {g}");
    }
    assert_eq!(
        law.rate(rate(0.0)),
        Some(0.0),
        "a cycle that releases nothing"
    );
    for g in [1.0e-3, 0.7, 42.0, 9.0e4] {
        let want = 3.0e-7 * f64::powf(g, 2.5);
        let got = law.rate(rate(g)).expect("a rate");
        assert!(
            (got / want - 1.0).abs() <= 1e-14,
            "C Gᵐ at {g}: {got:e}, where it is {want:e}"
        );
    }

    let (nu, delta) = (0.3, 1.0e-6);
    let fresh = strip(nu, delta);
    let g = fresh.energy_release_rate().expect("a G").to_si();
    let unchanged = |b: &Block, what: &str| {
        assert_eq!(
            b.crack_length(),
            fresh.crack_length(),
            "{what}: the front moved"
        );
        assert_eq!(
            b.strain_energy().to_si().to_bits(),
            fresh.strain_energy().to_si().to_bits(),
            "{what}: the body changed"
        );
        assert_eq!(b.fracture_work().to_si(), 0.0, "{what}: something booked");
    };
    for cycles in [-1.0, f64::NAN, f64::NEG_INFINITY] {
        let mut b = fresh.clone();
        assert_eq!(
            b.grow_crack_by_cycles(law, cycles, rate(1.0e9), TOL),
            None,
            "{cycles} cycles"
        );
        unchanged(&b, "refused cycles");
    }
    for gc in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let mut b = fresh.clone();
        assert_eq!(
            b.grow_crack_by_cycles(law, 1.0e30, rate(gc), TOL),
            None,
            "a toughness of {gc}"
        );
        unchanged(&b, "a refused toughness");
    }
    let mut b = fresh.clone();
    assert_eq!(
        b.grow_crack_by_cycles(law, 0.0, rate(1.0e9), TOL),
        Some(Cycled::Spent {
            cells: 0,
            cycles: 0.0
        }),
        "no cycles"
    );
    unchanged(&b, "no cycles");
    let mut b = fresh.clone();
    assert_eq!(
        b.grow_crack_by_cycles(law, 1.0e30, rate(g), TOL),
        Some(Cycled::Critical {
            cells: 0,
            cycles: 0.0
        }),
        "a toughness the G it starts at, to the bit"
    );
    unchanged(&b, "a toughness of its G");

    // A cell on did not solve: what it takes is not known, so it is not paid for, and the body
    // is the one it was — solved, at its length, reading its `G`, with nothing booked.
    let mut b = fresh.clone();
    assert_eq!(
        b.grow_crack_by_cycles(law, 1.0e30, rate(1.0e9), -1.0),
        Some(Cycled::Unsolved {
            cells: 0,
            cycles: 0.0
        }),
        "a cell on that cannot be solved"
    );
    unchanged(&b, "an unsolved cell");
    assert!(b.converged(), "an unsolved cell left the body unsolved");
    assert_eq!(
        b.energy_release_rate().map(|g| g.to_si().to_bits()),
        Some(g.to_bits()),
        "an unsolved cell left the body reading another G"
    );

    let mut idle = strip(nu, 0.0);
    assert_eq!(idle.energy_release_rate().map(|g| g.to_si()), Some(0.0));
    assert_eq!(
        idle.grow_crack_by_cycles(law, f64::INFINITY, rate(1.0e9), TOL),
        Some(Cycled::Spent {
            cells: 0,
            cycles: 0.0
        }),
        "a crack nothing opens, under endless cycles"
    );
    assert_eq!(idle.crack_length(), fresh.crack_length());

    // A short strip under endless cycles: its front reaches the last node it may stand at and
    // goes no further, every cell paid for.
    let mut short = Block::new("strip", (8, 1, 2), Length::from_si(CELL), material(nu));
    assert!(short.crack(Face::ZLow, Axis::X, 3));
    short.roller(Face::YLow);
    short.roller(Face::YHigh);
    short.roller(Face::XHigh);
    short.clamp(Face::ZHigh);
    short.displace(Face::ZHigh, Length::from_si(delta));
    assert!(short.solve(TOL), "{:?}", short.refusal());
    match short.grow_crack_by_cycles(law, f64::INFINITY, rate(1.0e9), TOL) {
        Some(Cycled::Severed { cells: 4, cycles }) => {
            assert!(
                cycles > 0.0 && cycles.is_finite(),
                "four cells took {cycles}"
            )
        }
        other => panic!("a short strip under endless cycles: {other:?}"),
    }
    assert_eq!(short.crack_length(), Some(Length::from_si(7.0 * CELL)));
    balanced(&short, "the short strip");

    let mut unsolved = Block::new(
        "strip",
        (LENGTH, 1, DEPTH),
        Length::from_si(CELL),
        material(nu),
    );
    unsolved.clamp(Face::ZHigh);
    assert!(unsolved.crack(Face::ZLow, Axis::X, START));
    assert_eq!(
        unsolved.grow_crack_by_cycles(law, 1.0e30, rate(1.0e9), TOL),
        None,
        "a body never solved"
    );
}

/// **A cell's cycles are second order in the cell.** On a `G` that falls as `B/(a + c)²`, as an
/// arm's held at a turn does, Paris's law integrates in closed form to
/// `((a₁ + c)^(2m+1) − (a₀ + c)^(2m+1)) / ((2m+1) C Bᵐ)`; summed cell by cell with
/// [`Paris::cycles_across`], thirty cells and sixty are off it by errors whose ratio is the
/// rule's order, `2²`. Measured below; held to within a tenth of four, where a rule that took
/// either end alone, or weighted them unequally, would be two. And what it refuses.
#[test]
fn a_cells_cycles_are_second_order_in_the_cell() {
    let (c, m) = (2.0e-6, 2.5);
    let law = Paris::new(c, m).expect("a law");
    let (big, shift, a0, a1) = (3.0e-4_f64, 1.3e-3, 20.0e-3, 50.0e-3);
    let g = |a: f64| rate(big / ((a + shift) * (a + shift)));
    let p = 2.0 * m + 1.0;
    let closed = ((a1 + shift).powf(p) - (a0 + shift).powf(p)) / (p * c * big.powf(m));
    let summed = |n: usize| {
        let dx = (a1 - a0) / n as f64;
        (0..n)
            .map(|i| {
                let a = a0 + i as f64 * dx;
                law.cycles_across(g(a), g(a + dx), Length::from_si(dx))
                    .expect("cycles")
            })
            .sum::<f64>()
    };
    let (coarse, fine) = (summed(30) / closed - 1.0, summed(60) / closed - 1.0);
    let order = coarse / fine;
    println!("  off the closed form by {coarse:e} in thirty cells, {fine:e} in sixty: {order:.4}");
    assert!(
        (order - 4.0).abs() <= 0.1,
        "halving the cell took the error from {coarse:e} to {fine:e}, {order} times, where a \
         second-order rule takes it four"
    );

    let dx = Length::from_si(1.0e-3);
    assert_eq!(
        law.cycles_across(rate(0.0), rate(1.0), dx),
        Some(f64::INFINITY),
        "a start that grows nothing"
    );
    assert_eq!(
        law.cycles_across(rate(1.0), rate(0.0), dx),
        Some(f64::INFINITY),
        "an end that grows nothing"
    );
    for (start, end) in [
        (-1.0, 1.0),
        (1.0, -1.0),
        (f64::NAN, 1.0),
        (1.0, f64::INFINITY),
    ] {
        assert_eq!(
            law.cycles_across(rate(start), rate(end), dx),
            None,
            "a cell from G {start} to {end}"
        );
    }
    for length in [0.0, -1.0e-3, f64::NAN, f64::INFINITY] {
        assert_eq!(
            law.cycles_across(rate(1.0), rate(1.0), Length::from_si(length)),
            None,
            "a cell {length} long"
        );
    }
}
