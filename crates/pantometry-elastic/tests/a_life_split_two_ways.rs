//! An energy-partitioning fatigue life, [`PartitionedLife`], against its own closed form.
//!
//! Every expected number is computed with std `powf`, not the kernel's `exp` and `ln`.

use pantometry_elastic::{EnergyLife, PartitionedLife};
use pantometry_units::Pressure;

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

/// The kernel's `exp(−k ln(CΔW))` against std's `powf`, as `a_life_from_a_cycle` earns it: the
/// power's condition number `|k ln(CΔW)|` is at most about 20 here, so the two may differ by about
/// `1e-14`; the harmonic sum of two adds two roundings and no condition of its own, both terms
/// being positive. `1e-13` is ten times that.
const POWER: f64 = 1e-13;

/// **Zhang, Dasgupta and Haswell's law at the numbers it is quoted with.** `W_p = 198 N_fp^−0.8`
/// and `W_c = 1.23e4 N_fc^−1.4` in MJ/m³, the damages added. A cycle doing `W_p0` of plastic work
/// alone lasts one cycle; one doing `W_c0` of creep work alone lasts one; each half is Morrow's
/// form with `k = −1/c`.
#[test]
fn the_partitioned_law_gives_the_lives_it_is_quoted_with() {
    let law = PartitionedLife::zhang_snagcu();
    close(
        "plastic C",
        law.plastic().coefficient(),
        1.0 / 198.0e6,
        1e-15,
    );
    close("plastic k", law.plastic().exponent(), 1.25, 1e-15);
    close("creep C", law.creep().coefficient(), 1.0 / 1.23e10, 1e-15);
    close("creep k", law.creep().exponent(), 1.0 / 1.4, 1e-15);

    let zero = Pressure::from_si(0.0);
    close(
        "W_p0 alone",
        law.cycles(mpa(198.0), zero).expect("a cycle"),
        1.0,
        POWER,
    );
    close(
        "W_c0 alone",
        law.cycles(zero, mpa(1.23e4)).expect("a cycle"),
        1.0,
        POWER,
    );

    let mut worst = 0.0f64;
    for (wp, wc) in [
        (0.6, 1.0),
        (0.06, 0.1),
        (0.047, 0.0765),
        (1e-3, 5.0),
        (3.0, 1e-4),
    ] {
        let got = law.cycles(mpa(wp), mpa(wc)).expect("a cycle");
        let n_p = (wp / 198.0f64).powf(1.0 / -0.8);
        let n_c = (wc / 1.23e4f64).powf(1.0 / -1.4);
        let want = 1.0 / (1.0 / n_p + 1.0 / n_c);
        worst = worst.max((got - want).abs() / want);
        close(&format!("W_p {wp}, W_c {wc} MPa"), got, want, POWER);
        // Two damages added is shorter than either alone, and longer than half the shorter. Implied
        // by the line above when it passes, and kept because it holds whatever the constants are:
        // a law that took the shorter half alone fails it even were the written-out form wrong
        // the same way.
        assert!(
            got < n_p.min(n_c) && got > 0.5 * n_p.min(n_c),
            "{wp}, {wc}: {got}"
        );
    }
    println!("  worst against the harmonic sum of the two powers: {worst:.2e}");
}

/// **A half with no work adds no damage**, so the law is that half's [`EnergyLife`] to the bit,
/// and a cycle doing neither never fails. The halves are not interchangeable: the same work as
/// plastic or as creep gives a different life.
#[test]
fn a_half_with_no_work_leaves_the_other_alone() {
    let law = PartitionedLife::zhang_snagcu();
    let zero = Pressure::from_si(0.0);
    for w in [1e3, 7.5e5, 2e7] {
        let w = Pressure::from_si(w);
        assert_eq!(law.cycles(w, zero), law.plastic().cycles(w), "plastic only");
        assert_eq!(law.cycles(zero, w), law.creep().cycles(w), "creep only");
        assert_ne!(
            law.cycles(w, zero),
            law.cycles(zero, w),
            "the halves are one law"
        );
    }
    assert_eq!(law.cycles(zero, zero), Some(f64::INFINITY));
    let made = PartitionedLife::new(
        EnergyLife::new(2.0e-7, 1.5).expect("a law"),
        EnergyLife::new(3.0e-9, 0.5).expect("a law"),
    );
    assert_eq!(made.plastic(), EnergyLife::new(2.0e-7, 1.5).expect("a law"));
    assert_eq!(made.creep(), EnergyLife::new(3.0e-9, 0.5).expect("a law"));
}

/// **What cannot be a cycle is refused**, in either half — each bad entry second, after a good one,
/// so a check that looked only at the first would pass it.
#[test]
fn what_cannot_be_a_cycle_is_refused_in_either_half() {
    let law = PartitionedLife::zhang_snagcu();
    for bad in [-1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(law.cycles(mpa(0.5), mpa(0.5)).is_some());
        let bad = Pressure::from_si(bad);
        assert_eq!(law.cycles(bad, mpa(0.5)), None, "plastic {bad:?}");
        assert_eq!(law.cycles(mpa(0.5), bad), None, "creep {bad:?}");
    }
}
