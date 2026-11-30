//! **What a block's step refuses before anything moves can be asked without stepping it**, and the
//! answer is the step's own: the same refusal, word for word, in the same order.
//!
//! `pantometry-gpu` runs a block's operator on a device and asked none of these: a source of `NaN`,
//! a cell at −10 K, a step of `NaN` seconds, `NaN` joules on the bus and a conductivity of −1 each
//! answered `Ok` there and were refused here, and a scene's block started at −300 °C ran there at
//! −300 °C. `Solid3D::refusal` is the one copy of them, and `step` asks it too — so what is held
//! here is that the two cannot drift: each refusal asked is the refusal the step gives.

use pantometry_core::units::{Length, Temperature, ThermalConductivity, Time};
use pantometry_core::{Domain, Exchange, Substance};
use pantometry_thermal::{Axis, Solid3D};

const N: usize = 12;
const HEAT: &str = pantometry_core::conserved::quantity::ENERGY;

fn block() -> Solid3D {
    Solid3D::new(
        "block",
        Substance::aluminium_6061(),
        (N, N, N),
        Length::from_si(1e-3),
        Temperature::celsius(20.0),
    )
}

fn dt() -> Time {
    Time::from_si(block().max_stable_dt(Time::from_si(0.0)).to_si() * 0.5)
}

fn bus(heat: Option<f64>) -> Exchange {
    let mut bus = Exchange::new();
    if let Some(joules) = heat {
        bus.publish(HEAT, joules);
    }
    bus
}

/// The block's cells as a caller holding them elsewhere would: kelvin in index order, a void's a
/// number, since it holds a placeholder and not a temperature.
fn cells_of(b: &Solid3D) -> Vec<f64> {
    let mut out = Vec::with_capacity(N * N * N);
    for k in 0..N {
        for j in 0..N {
            for i in 0..N {
                let c = i + N * (j + N * k);
                out.push(if b.cell_capacities()[c] == 0.0 {
                    0.0
                } else {
                    b.temperature_at(i, j, k).to_si()
                });
            }
        }
    }
    out
}

/// One block, one step, one bus: a name, the block, the step and the heat waiting.
type Case = (&'static str, Solid3D, Time, Option<f64>);

fn cases() -> Vec<Case> {
    let mut negative_k = Substance::aluminium_6061();
    negative_k
        .thermal
        .as_mut()
        .expect("thermal properties")
        .conductivity = ThermalConductivity::from_si(-1.0);
    let mut cold = block();
    cold.set_temperature(3, 4, 5, Temperature::from_si(-10.0));
    let mut nan_cell = block();
    nan_cell.set_temperature(3, 4, 5, Temperature::from_si(f64::NAN));
    let corner = |i: usize, j: usize, k: usize| i < 2 && j < 2 && k < 2;
    vec![
        (
            "a source of NaN",
            block().dissipating(f64::NAN, |i, _, _| i < 2),
            dt(),
            None,
        ),
        (
            "a source of +inf",
            block().dissipating(f64::INFINITY, |i, _, _| i < 2),
            dt(),
            None,
        ),
        (
            "a source of NaN in a void",
            block().empty(corner).dissipating(f64::NAN, corner),
            dt(),
            None,
        ),
        (
            "a source of NaN in no cell",
            block().dissipating(f64::NAN, |_, _, _| false),
            dt(),
            None,
        ),
        (
            "a conductivity of -1",
            Solid3D::new(
                "block",
                negative_k,
                (N, N, N),
                Length::from_si(1e-3),
                Temperature::celsius(20.0),
            ),
            dt(),
            None,
        ),
        (
            "a cell size of -1 mm",
            Solid3D::new(
                "block",
                Substance::aluminium_6061(),
                (N, N, N),
                Length::from_si(-1e-3),
                Temperature::celsius(20.0),
            ),
            dt(),
            None,
        ),
        ("a cell set to -10 K", cold, dt(), None),
        ("a cell set to NaN", nan_cell, dt(), None),
        (
            "a block started at -300 C",
            Solid3D::new(
                "block",
                Substance::aluminium_6061(),
                (N, N, N),
                Length::from_si(1e-3),
                Temperature::celsius(-300.0),
            ),
            dt(),
            None,
        ),
        ("a step of NaN", block(), Time::from_si(f64::NAN), None),
        ("a step of -1 ms", block(), Time::from_si(-1e-3), None),
        (
            "a step of +inf",
            block(),
            Time::from_si(f64::INFINITY),
            None,
        ),
        ("NaN joules on the bus", block(), dt(), Some(f64::NAN)),
        ("+inf joules on the bus", block(), dt(), Some(f64::INFINITY)),
        (
            "a joint of NaN",
            block().joined(|axis, i, _, _| (axis == Axis::X && i == N / 2).then_some(f64::NAN)),
            dt(),
            None,
        ),
        // Three at once, in the order the step asks them: the source, then the step, then the cell.
        (
            "a source, a step and a cell",
            {
                let mut b = block().dissipating(f64::NAN, |i, _, _| i < 2);
                b.set_temperature(3, 4, 5, Temperature::from_si(-10.0));
                b
            },
            Time::from_si(f64::NAN),
            None,
        ),
    ]
}

/// **Each refusal asked is the step's**, word for word and value for value.
#[test]
fn what_is_asked_before_a_step_is_what_the_step_refuses() {
    for (what, b, dt, heat) in cases() {
        let asked = b
            .refusal(dt, &bus(heat), Some(&cells_of(&b)))
            .map(|v| v.to_string());
        let stepped = b
            .clone()
            .step(Time::from_si(0.0), dt, &mut bus(heat))
            .err()
            .map(|v| v.to_string());
        assert!(stepped.is_some(), "{what}: the step took it");
        assert_eq!(asked, stepped, "{what}: asked one thing, stepped another");
    }
    // And a block with nothing wrong is asked nothing, and steps.
    let b = block();
    assert_eq!(
        b.refusal(dt(), &bus(None), Some(&cells_of(&b)))
            .map(|v| v.to_string()),
        None
    );
    b.clone()
        .step(Time::from_si(0.0), dt(), &mut bus(None))
        .expect("a block with nothing wrong steps");
}

/// **`None` takes the cells as asked**, and the cells asked are the ones given, not the block's.
#[test]
fn the_cells_asked_are_the_ones_given() {
    let mut b = block();
    b.set_temperature(3, 4, 5, Temperature::from_si(-10.0));
    assert!(
        b.refusal(dt(), &bus(None), None).is_none(),
        "asked of no cells, a cell was refused"
    );
    // The block's own cell is below zero, and the cells given are not: nothing is refused.
    let good = cells_of(&block());
    assert!(
        b.refusal(dt(), &bus(None), Some(&good)).is_none(),
        "the block's own cells were asked, not the ones given"
    );
    // And the other way: a clean block, given a cell below zero somewhere else, refuses that one.
    let mut held = cells_of(&block());
    held[7 + N * (8 + N * 9)] = -5.0;
    let why = block()
        .refusal(dt(), &bus(None), Some(&held))
        .expect("a cell given at -5 K")
        .to_string();
    assert!(
        why.contains("cell (7, 8, 9)'s temperature") && why.ends_with("(-5)"),
        "the cell given, by its place and its value: {why}"
    );
}

/// **A void holds a placeholder**, which has only to be a number; a solid cell, a temperature.
#[test]
fn a_void_given_is_asked_only_to_be_a_number() {
    let b = block().empty(|i, j, k| i < 2 && j < 2 && k < 2);
    let mut held = cells_of(&b);
    // Far below absolute zero, in a void: a number, so nothing is refused.
    held[0] = -1e6;
    assert!(
        b.refusal(dt(), &bus(None), Some(&held)).is_none(),
        "a void's placeholder was asked to be a temperature"
    );
    held[0] = f64::INFINITY;
    let why = b
        .refusal(dt(), &bus(None), Some(&held))
        .expect("a void holding +inf")
        .to_string();
    assert!(
        why.contains("cell (0, 0, 0) is void"),
        "the void, by its place: {why}"
    );
}

/// **A slice shorter than the grid is asked as `NaN` beyond its end**, refused by the first cell it
/// does not reach — a short mirror is a bug worth seeing, as `sample_with` reads it.
#[test]
fn a_short_slice_is_refused_by_the_first_cell_it_does_not_reach() {
    let b = block();
    let held = cells_of(&b);
    let why = b
        .refusal(dt(), &bus(None), Some(&held[..10]))
        .expect("ten cells of 1728")
        .to_string();
    assert!(
        why.contains("cell (10, 0, 0)'s temperature") && why.ends_with("(NaN)"),
        "the first cell the slice does not reach: {why}"
    );
}

/// **The order is the step's, at each boundary**: a number the block was given, then the step and
/// the bus, then a cell, then the conduction rate. Asked against the words each refusal must give,
/// because asked against the step alone an order both had wrong would pass.
#[test]
fn the_refusals_come_in_the_steps_order() {
    let cold = |b: Solid3D| {
        let mut b = b;
        b.set_temperature(3, 4, 5, Temperature::from_si(-10.0));
        b
    };
    let joint = || block().joined(|a, i, _, _| (a == Axis::X && i == N / 2).then_some(f64::NAN));
    let order: Vec<(&str, Solid3D, Time, Option<f64>, &str)> = vec![
        (
            "a source, a step and a cell",
            cold(block().dissipating(f64::NAN, |i, _, _| i < 2)),
            Time::from_si(f64::NAN),
            None,
            "the source in cell (0, 0, 0) must be finite, in watts",
        ),
        (
            "a step and a cell",
            cold(block()),
            Time::from_si(f64::NAN),
            None,
            "the step must be finite and zero or more seconds",
        ),
        (
            "the bus's heat and a cell",
            cold(block()),
            dt(),
            Some(f64::NAN),
            "the heat waiting on the bus must be finite, in joules",
        ),
        (
            "a cell and a joint",
            cold(joint()),
            dt(),
            None,
            "cell (3, 4, 5)'s temperature must be finite",
        ),
        (
            "a joint",
            joint(),
            dt(),
            None,
            "a joint's contact conductance is not a number",
        ),
    ];
    for (what, b, dt, heat, words) in order {
        let asked = b
            .refusal(dt, &bus(heat), Some(&cells_of(&b)))
            .unwrap_or_else(|| panic!("{what}: asked nothing"))
            .to_string();
        let stepped = b
            .clone()
            .step(Time::from_si(0.0), dt, &mut bus(heat))
            .expect_err(what)
            .to_string();
        assert!(asked.contains(words), "{what}: asked {asked}");
        assert_eq!(asked, stepped, "{what}: asked one thing, stepped another");
    }
}

/// **A void's own placeholder is asked too**: a void the block was given `NaN` in before its cells
/// were held elsewhere is refused, whatever the cells given hold there.
#[test]
fn a_void_the_block_holds_as_not_a_number_is_asked_whatever_is_given() {
    let mut b = block().empty(|i, j, k| i < 2 && j < 2 && k < 2);
    b.set_temperature(1, 0, 0, Temperature::from_si(f64::NAN));
    // `cells_of` gives every void as zero.
    let why = b
        .refusal(dt(), &bus(None), Some(&cells_of(&b)))
        .expect("a void the block holds as NaN")
        .to_string();
    let stepped = b
        .clone()
        .step(Time::from_si(0.0), dt(), &mut bus(None))
        .expect_err("a void the block holds as NaN")
        .to_string();
    assert!(
        why.contains("cell (1, 0, 0) is void") && why.ends_with("(NaN)"),
        "the void, by its place and what the block holds: {why}"
    );
    assert_eq!(why, stepped, "asked one thing, stepped another");
}
