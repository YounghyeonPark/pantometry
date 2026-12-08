//! An energy-based fatigue life, [`EnergyLife`], against its own closed form, and read off a body
//! cycled past yield, whose loop's area is known exactly.
//!
//! Every expected number is computed with std `ln`, `exp` and `powf`, not the kernel's.

use pantometry_elastic::{Block, Elastic, EnergyLife, Face, Yield};
use pantometry_units::{Density, Energy, Length, Pressure, Volume};

/// `|got − want| ≤ tol · |want|`, with a message naming it.
fn close(label: &str, got: f64, want: f64, tol: f64) {
    let off = (got - want).abs();
    assert!(
        off <= tol * want.abs(),
        "{label}: {got:.17e} against {want:.17e}, off {:.3e} relative",
        off / want.abs()
    );
}

fn mpa(x: f64) -> Pressure {
    Pressure::from_si(x * 1e6)
}

/// How far the kernel's `exp(−k ln(CΔW))` may sit from std's `(CΔW)^(−k)`, relative.
///
/// Both are within an ulp or two of the true power; the power's own condition number is
/// `|k ln(CΔW)|`, at most about `20` for the lives below, so the two may differ by about
/// `20 · 2 · 2⁻⁵²`, `1e-14`. Measured, the worst is `1.0e-15`; `1e-13` is ten times the bound and
/// leaves a platform's `powf` its own ulps.
const POWER: f64 = 1e-13;

/// **Syed's law at the numbers it is quoted with.** `N_f = (0.0019 ΔW)^(−1)`, `ΔW` in MPa: a cycle
/// that does 1 MPa of work a unit volume lasts `1/0.0019 = 526.3` cycles, and one that does a
/// tenth of that ten times as long.
#[test]
fn syeds_law_gives_the_lives_it_is_quoted_with() {
    let law = EnergyLife::syed_snagcu();
    assert_eq!(law.exponent(), 1.0);
    close("C, per pascal", law.coefficient(), 0.0019e-6, 1e-15);
    let mut worst = 0.0f64;
    for w in [0.01, 0.1, 0.5, 1.0, 2.0, 10.0] {
        let got = law.cycles(mpa(w)).expect("a cycle");
        let want = 1.0 / (0.0019 * w);
        worst = worst.max((got - want).abs() / want);
        close(&format!("ΔW = {w} MPa"), got, want, POWER);
    }
    println!("  worst against 1/(0.0019 ΔW): {worst:.2e}");
    close(
        "1 MPa",
        law.cycles(mpa(1.0)).expect("a cycle"),
        526.315_789_473_684_2,
        POWER,
    );
}

/// **A power law in the work.** Halving the work a cycle does multiplies the life by exactly `2^k`,
/// for any `C`; and with `C = 1/W₀` a cycle that does `W₀` lasts one cycle — the Morrow form,
/// `N_f = (ΔW/W₀)^(1/m)` with `k = −1/m`. `W₀` is a power of two so that `C W₀` is exactly one.
#[test]
fn the_life_is_a_power_of_the_work() {
    let mut worst = 0.0f64;
    for (c, k) in [(1.9e-9, 1.0), (3.0e-7, 2.5), (1e-12, 0.4)] {
        let law = EnergyLife::new(c, k).expect("a law");
        for w in [1e3, 7.5e5, 2e7] {
            let n = law.cycles(Pressure::from_si(w)).expect("a cycle");
            let half = law.cycles(Pressure::from_si(0.5 * w)).expect("a cycle");
            let want = (c * w).powf(-k);
            worst = worst.max((n - want).abs() / want);
            close(&format!("C {c:e}, k {k}, ΔW {w:e}"), n, want, POWER);
            close(
                &format!("C {c:e}, k {k}, ΔW {w:e}: halved"),
                half / n,
                2f64.powf(k),
                POWER,
            );
        }
    }
    println!("  worst against (CΔW)^(−k): {worst:.2e}");
    let w0 = 2f64.powi(20);
    let morrow = EnergyLife::new(1.0 / w0, 2.0).expect("a law");
    assert_eq!(morrow.cycles(Pressure::from_si(w0)), Some(1.0));
    // A cycle that does no inelastic work never fails by this law.
    assert_eq!(morrow.cycles(Pressure::from_si(0.0)), Some(f64::INFINITY));
}

/// **What cannot be a fatigue law, or a cycle, is refused** — each bad entry second, after a good
/// one, so a check that looks only at the first would pass it.
#[test]
fn what_cannot_be_a_life_is_refused() {
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, -0.0] {
        assert_eq!(EnergyLife::new(1e-9, bad), None, "exponent {bad}");
        assert_eq!(EnergyLife::new(bad, 1.0), None, "coefficient {bad}");
    }
    let law = EnergyLife::syed_snagcu();
    for bad in [-1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(law.cycles(mpa(1.0)).is_some());
        assert_eq!(law.cycles(Pressure::from_si(bad)), None, "work {bad}");
    }
}

/// **The same bits on every platform.** A life is computed as `exp(−k ln(CΔW))` through the
/// kernel's `math`, which is written from published methods and gives the same bits on every
/// target; std's `powf` is the platform's, and differs from it here in the last bits of three of
/// these four. Pinned, so the Linux, macOS and WebAssembly runners hold the kernel to what it gave
/// on the machine that wrote them, and a `powf` put in its place fails here, where every closed
/// form above would pass it within `1e-13`.
#[test]
fn a_life_is_the_same_bits_everywhere() {
    let syed = EnergyLife::syed_snagcu();
    let other = EnergyLife::new(3.0e-7, 2.5).expect("a law");
    let odd = EnergyLife::new(1e-12, 0.4).expect("a law");
    for (label, law, w, bits) in [
        ("Syed at 1 MPa", syed, 1e6, 0x4080_7286_bca1_af29_u64),
        (
            "(3e-7, 2.5) at 7.5e5 Pa",
            other,
            7.5e5,
            0x4044_d253_26f5_08ca,
        ),
        ("(1e-12, 0.4) at 1e3 Pa", odd, 1e3, 0x40af_1a24_b696_7f47),
    ] {
        let got = law.cycles(Pressure::from_si(w)).expect("a cycle");
        assert_eq!(
            got.to_bits(),
            bits,
            "{label}: {got:?} is not {:?}",
            f64::from_bits(bits)
        );
    }
}

/// **A bar cycled past yield does the loop's area of work each cycle, and lasts what the law says.**
///
/// A bar on rollers at its three low faces, free to stretch and narrow, so every point is in
/// uniaxial stress, of a metal with no hardening, drawn by its grip to `+εa` and `−εa` in turn.
/// Each half-cycle after the first flows from `∓σy` to `±σy`, a plastic strain of
/// `2εa − 2σy/E` at a stress of `σy`, so a cycle does
///
/// ```text
///   ΔW = 4 σy (εa − σy/E)
/// ```
///
/// a unit volume — the loop's area. The first draw, from nothing, does only `σy (εa − σy/E)`: a
/// quarter of a cycle's work, which is why a life is read from a cycle that repeats. A radial
/// return on a path whose direction does not change within a step is exact, so each reversal is one
/// solve, from `−σy` to `+σy` and back, booked as work done both ways: a booking of `σ·Δεp` at the
/// stress a step starts from would book none.
///
/// The bar is uniform, so every element reads the same: which element did which work is
/// `where_a_body_dissipates.rs`'s, whose closed forms differ from element to element. What this
/// adds is the reversal, the first draw against a repeating cycle, and the work an element books
/// divided by its volume — an [`Energy`] over a [`Volume`], which is a [`Pressure`] — read into a
/// life.
#[test]
fn a_bar_cycled_past_yield_does_its_loops_area_each_cycle() {
    let (e, nu, sy) = (40e9, 0.36, 30e6);
    let solder = Elastic::new(Pressure::from_si(e), nu, Density::from_si(7400.0)).expect("solder");
    let yielding = Yield::new(Pressure::from_si(sy), Pressure::from_si(0.0)).expect("a yield");
    let (cell, counts) = (1e-3, (2, 2, 2));
    let mut b = Block::new("bar", counts, Length::from_si(cell), solder);
    assert!(b.set_yield(solder, yielding));
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    let length = counts.0 as f64 * cell;
    let volume = Volume::from_si(cell * cell * cell);
    let strain = 3.0 * sy / e;
    let loop_area = 4.0 * sy * (strain - sy / e);
    let works = |b: &Block| -> Vec<Energy> {
        let mut out = Vec::new();
        for k in 0..counts.2 {
            for j in 0..counts.1 {
                for i in 0..counts.0 {
                    out.push(b.plastic_work_at(i, j, k).expect("an element"));
                }
            }
        }
        out
    };
    let draw = |b: &mut Block, to: f64| {
        b.displace(Face::XHigh, Length::from_si(to * length));
        assert!(
            b.solve(1e-10),
            "drawn to {to:e}: residual {:.3e}",
            b.residual()
        );
    };
    let mut worst = 0.0f64;
    draw(&mut b, strain);
    for (n, w) in works(&b).iter().enumerate() {
        let density: Pressure = *w / volume;
        let want = sy * (strain - sy / e);
        worst = worst.max((density.to_si() - want).abs() / want);
        close(
            &format!("element {n}, the first draw"),
            density.to_si(),
            want,
            CYCLE,
        );
    }
    let law = EnergyLife::syed_snagcu();
    let mut last = works(&b);
    for cycle in 1..=3 {
        draw(&mut b, -strain);
        draw(&mut b, strain);
        let now = works(&b);
        for (n, (a, z)) in last.iter().zip(&now).enumerate() {
            let label = format!("cycle {cycle}, element {n}");
            let density: Pressure = (*z - *a) / volume;
            worst = worst.max((density.to_si() - loop_area).abs() / loop_area);
            close(&format!("{label}: ΔW"), density.to_si(), loop_area, CYCLE);
            let life = law.cycles(density).expect("a cycle");
            close(
                &format!("{label}: life"),
                life,
                1.0 / (0.0019e-6 * loop_area),
                CYCLE,
            );
        }
        last = now;
    }
    println!(
        "  ΔW {:.4} MPa a cycle, {:.1} cycles to failure; worst work against the closed form {worst:.2e}",
        loop_area / 1e6,
        1.0 / (0.0019 * loop_area / 1e6)
    );
}

/// How far a work the bar books may sit from the loop's, relative to it.
///
/// Each reversal is one radial return, exact for this path, and the solve is taken to `1e-10` of
/// its load; the plastic strain a step flows is the strain drawn less the stress over `E`, so a
/// stress `1e-10` of `σy` off moves it by `1e-10 σy/E`, against a strain range of `4σy/E` — less
/// than `1e-10` of the work. Measured, the worst is `2.5e-11`; `1e-9` is forty times that and ten
/// times the bound.
const CYCLE: f64 = 1e-9;
