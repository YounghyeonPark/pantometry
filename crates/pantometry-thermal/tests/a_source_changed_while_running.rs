//! A block's source changed while it runs: a die switched on and off, the load a power cycle is.
//!
//! `dissipating` is a builder, so a running block could not have its watts changed at all, and a
//! power cycle could only be written as two blocks. `set_dissipation` is the same rules on a block
//! already stepping. Held here against what an isolated block must do with the joules it is given,
//! stage by stage, and against the builder itself, to the bit.

use pantometry_core::units::{Length, Temperature, Time};
use pantometry_core::{Domain, Exchange, Substance};
use pantometry_thermal::{Environment, Face, Solid3D};

fn block(counts: (usize, usize, usize)) -> Solid3D {
    Solid3D::new(
        "die",
        Substance::copper(),
        counts,
        Length::mm(2.0),
        Temperature::celsius(25.0),
    )
}

fn bits(b: &Solid3D) -> Vec<u64> {
    let (nx, ny, nz) = b.counts();
    let mut out = Vec::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                out.push(b.temperature_at(i, j, k).to_si().to_bits());
            }
        }
    }
    out
}

/// Within `1e-12` of `want`, and false for a `NaN` on either side.
fn close(got: f64, want: f64) -> bool {
    (got - want).abs() <= 1e-12 * want
}

/// The heat the block holds above where it started, `Σ Cᵢ (Tᵢ − T₀)`, in joules.
fn held(b: &Solid3D, start: &[u64]) -> f64 {
    let (nx, ny, nz) = b.counts();
    let mut total = 0.0;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let c = i + nx * (j + ny * k);
                let t = b.temperature_at(i, j, k).to_si();
                total += b.cell_capacities()[c] * (t - f64::from_bits(start[c]));
            }
        }
    }
    total
}

/// **Given before the first step, a running block's watts are the builder's, to the bit.**
///
/// The builder is this and the rebuild every builder ends with, and the setter skips the rebuild
/// because nothing it derives reads a source. A block with a film, two materials and a void, so
/// that the rebuild has something to derive: if anything it derives did read the source, the block
/// that was never rebuilt after its watts would step to other bits.
#[test]
fn a_source_set_before_the_first_step_is_the_builders_to_the_bit() {
    let shape = || {
        let mut b = block((5, 4, 3))
            .empty(|i, j, _| i == 4 && j == 3)
            .losing_from(
                Face::ZMax,
                Environment {
                    ambient: Temperature::celsius(25.0),
                    convection_w_per_m2_k: 400.0,
                    area: pantometry_core::units::Area::from_si(4e-6 * 20.0),
                },
            );
        b.fill(Substance::aluminium_6061(), |i, _, _| i < 2);
        b
    };
    let at = |i: usize, j: usize, k: usize| k == 0 && i >= 1 && j <= 2;
    let mut built = shape().dissipating(12.0, at);
    let mut set = shape();
    set.set_dissipation(12.0, at);

    assert_eq!(
        built.generated_power().to_si().to_bits(),
        set.generated_power().to_si().to_bits(),
        "the same watts read back"
    );
    let dt = built.max_stable_dt(Time::ZERO);
    assert_eq!(
        dt.to_si().to_bits(),
        set.max_stable_dt(Time::ZERO).to_si().to_bits()
    );
    let (mut a, mut b) = (Exchange::new(), Exchange::new());
    for _ in 0..300 {
        built.step(Time::ZERO, dt, &mut a).expect("a stable step");
        set.step(Time::ZERO, dt, &mut b).expect("a stable step");
    }
    // It moved, or the comparison holds nothing.
    let rise = built.peak_temperature().to_si() - Temperature::celsius(25.0).to_si();
    assert!(
        rise > 1.0,
        "the source should have heated the block: {rise} K"
    );
    assert_eq!(bits(&built), bits(&set), "every cell, to the bit");
    assert_eq!(
        built.generated_energy().to_si().to_bits(),
        set.generated_energy().to_si().to_bits()
    );
    assert_eq!(
        built.lost_energy().to_si().to_bits(),
        set.lost_energy().to_si().to_bits()
    );
}

/// **An isolated block holds the joules every stage put in, and nothing between stages.**
///
/// Switched on, off, on harder, and onto half of itself: `Σ Cᵢ ΔTᵢ` is `Σ Pₛ tₛ` over the stages,
/// and the generated energy is the same sum. Off after a stage spread over every cell, the block is
/// uniform and nothing flows, so off has to leave every cell's bits exactly where they were — the
/// check a setter that changed nothing until a rebuild would fail at once, as would one that
/// applied a stage a step late.
///
/// Each step adds `Pₛ dt` once; the books are three hundred such sums of numbers near a few
/// joules and a difference of temperatures near 298 K, `C ΔT` rounded where `T` is: `1e-12` of the
/// heat is a thousand roundings of headroom, measured `3.9e-14` at worst, and a stage a step late
/// is `P dt` out, `2e-3` of it.
#[test]
fn an_isolated_block_holds_the_joules_every_stage_put_in() {
    let mut b = block((4, 3, 2));
    let start = bits(&b);
    let dt = Time::from_si(0.5 * b.max_stable_dt(Time::ZERO).to_si());
    let steps = 100;
    let mut bus = Exchange::new();
    let mut given = 0.0;
    let mut run = |b: &mut Solid3D, watts: f64, given: &mut f64| {
        for _ in 0..steps {
            b.step(Time::ZERO, dt, &mut bus).expect("a stable step");
            *given += watts * dt.to_si();
        }
    };
    let mut wrong = Vec::new();
    let check = |b: &Solid3D, given: f64, stage: &str, wrong: &mut Vec<String>| {
        let made = b.generated_energy().to_si();
        let heat = held(b, &start);
        println!(
            "{stage:12} generated {:.1e}, held {:.1e} of the heat",
            (made - given).abs() / given,
            (heat - given).abs() / given
        );
        if !close(made, given) {
            wrong.push(format!(
                "{stage}: generated {made:e} J, the stages gave {given:e}"
            ));
        }
        if !close(heat, given) {
            wrong.push(format!(
                "{stage}: the block holds {heat:e} J, the stages gave {given:e}"
            ));
        }
    };

    b.set_dissipation(20.0, |_, _, _| true);
    run(&mut b, 20.0, &mut given);
    check(&b, given, "20 W", &mut wrong);

    let uniform = bits(&b);
    b.set_dissipation(0.0, |_, _, _| true);
    if b.generated_power().to_si() != 0.0 {
        wrong.push(format!("off reads {} W", b.generated_power().to_si()));
    }
    run(&mut b, 0.0, &mut given);
    if bits(&b) != uniform {
        wrong.push("off moved a uniform block".to_string());
    }
    check(&b, given, "off", &mut wrong);

    b.set_dissipation(50.0, |_, _, _| true);
    run(&mut b, 50.0, &mut given);
    check(&b, given, "50 W", &mut wrong);

    // Half the block at 6 W, the other half left at its 50 W share: the cells it does not select
    // keep what they generated.
    b.set_dissipation(6.0, |i, _, _| i < 2);
    let half = 6.0 + 25.0;
    if !close(b.generated_power().to_si(), half) {
        wrong.push(format!(
            "half at 6 W reads {} W, not {half}",
            b.generated_power().to_si()
        ));
    }
    run(&mut b, half, &mut given);
    check(&b, given, "6 W on half", &mut wrong);
    // Not uniform any more, or the half stage held nothing.
    let spread = b.peak_temperature().to_si() > b.coldest_temperature().to_si();
    if !spread {
        wrong.push("a source on half the block left it uniform".to_string());
    }

    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// **What a running block is given is held to the builder's rules.**
///
/// Watts that are not a number, given to a block mid-run, are refused by the next step by the cell
/// they were asked of, before anything moves, and a later finite source over that cell clears it.
/// A sink given mid-run that would take its cell below absolute zero is refused by that cell.
/// Asked of no cell, they are refused as a source that selects none. A void cell takes no share.
#[test]
fn what_a_running_block_is_given_is_held_to_the_builders_rules() {
    let mut b = block((4, 3, 2)).empty(|i, _, _| i == 3);
    let dt = b.max_stable_dt(Time::ZERO);
    let mut bus = Exchange::new();
    // Nine watts over the eighteen solid cells is half a watt each, exactly, so the reading is
    // exact; over all twenty-four it would read 6.75.
    b.set_dissipation(9.0, |_, _, _| true);
    assert_eq!(
        b.generated_power().to_si(),
        9.0,
        "the void cells took a share of the watts"
    );
    b.step(Time::ZERO, dt, &mut bus).expect("a stable step");

    b.set_dissipation(f64::NAN, |i, j, k| (i, j, k) == (2, 1, 0));
    let before = bits(&b);
    let refusal = b
        .step(Time::ZERO, dt, &mut bus)
        .expect_err("NaN watts must be refused");
    assert!(
        refusal.quantity.contains("cell (2, 1, 0)") && refusal.before.is_nan(),
        "refused by the cell it was asked of: {refusal}"
    );
    assert_eq!(bits(&b), before, "a refused step moved the block");

    b.set_dissipation(1.0, |i, j, k| (i, j, k) == (2, 1, 0));
    b.step(Time::ZERO, dt, &mut bus)
        .expect("a finite source over the cell clears it");

    // A sink given mid-run is a sink the next step answers for: one that takes out of a cell in a
    // step ten times the heat it holds would take it below absolute zero, and is refused by that
    // cell, before anything moves.
    let (nx, ny) = (4, 3);
    let held_there = b.cell_capacities()[1 + nx * (2 + ny)] * b.temperature_at(1, 2, 1).to_si();
    let sink = -10.0 * held_there / dt.to_si();
    b.set_dissipation(sink, |i, j, k| (i, j, k) == (1, 2, 1));
    let before = bits(&b);
    let refusal = b
        .step(Time::ZERO, dt, &mut bus)
        .expect_err("a sink past what the cell holds must be refused");
    assert!(
        refusal
            .quantity
            .contains("cell (1, 2, 1) below absolute zero")
            && refusal.before < 0.0,
        "refused by the cell the sink would take below absolute zero: {refusal}"
    );
    assert_eq!(bits(&b), before, "a refused step moved the block");
    b.set_dissipation(0.5, |i, j, k| (i, j, k) == (1, 2, 1));
    b.step(Time::ZERO, dt, &mut bus)
        .expect("the sink replaced by a source steps");

    b.set_dissipation(f64::INFINITY, |_, _, _| false);
    let refusal = b
        .step(Time::ZERO, dt, &mut bus)
        .expect_err("infinite watts asked of no cell must be refused");
    assert!(
        refusal.quantity.contains("selects no cell") && refusal.before == f64::INFINITY,
        "refused as a source that selects no cell: {refusal}"
    );
}

fn labels(b: &Solid3D) -> Vec<String> {
    b.readings().into_iter().map(|r| r.label).collect()
}

fn generated(b: &Solid3D) -> Option<f64> {
    b.readings()
        .into_iter()
        .find(|r| r.label == "generated")
        .map(|r| r.value)
}

/// **A block switched off keeps the readings it started with.**
///
/// `generated` was reported while any cell's source was not zero, read off the source as it stood,
/// which was a condition fixed at construction until a running block's watts could change. Then a
/// block switched off dropped the reading, and a table that takes its columns from the first frame
/// — `readings_csv` does — wrote every value after it one column early, under the wrong heading.
/// Kept once the block has generated: off, it reports the joules it made, which stop moving. A
/// block given nothing but zero never reports it, which is what a block with no source always did.
#[test]
fn a_block_switched_off_keeps_the_readings_it_started_with() {
    let mut b = block((3, 2, 2)).dissipating(5.0, |_, _, _| true);
    let first = labels(&b);
    assert!(
        first.iter().any(|l| l == "generated"),
        "a block with a source reports what it made: {first:?}"
    );
    let dt = b.max_stable_dt(Time::ZERO);
    let mut bus = Exchange::new();
    for _ in 0..10 {
        b.step(Time::ZERO, dt, &mut bus).expect("a stable step");
    }
    b.set_dissipation(0.0, |_, _, _| true);
    let made = generated(&b);
    for _ in 0..10 {
        b.step(Time::ZERO, dt, &mut bus).expect("a stable step");
    }
    assert_eq!(
        labels(&b),
        first,
        "switched off, the block reports other columns"
    );
    // What it made, and no more once off: a reading kept as a column of the right number.
    let after = generated(&b);
    assert!(
        made.is_some_and(|m| m > 0.0) && after == made,
        "off, generated should hold at what was made: {made:?} then {after:?}"
    );

    let mut none = block((3, 2, 2));
    let bare = labels(&none);
    none.set_dissipation(0.0, |_, _, _| true);
    none.step(Time::ZERO, dt, &mut bus).expect("a stable step");
    assert_eq!(
        labels(&none),
        bare,
        "zero watts is no source, and reports none"
    );
    assert!(!bare.iter().any(|l| l == "generated"));
}
