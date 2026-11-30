//! **What the CPU domain refuses before a step, the device refuses, in its words.**
//!
//! The device asked none of it. Measured before, each stepped on the device and answering `Ok`:
//! a source of `NaN` (the mean read `NaN`, the peak and the coldest 20 °C, since a fold over `f32`
//! steps over one), a source of `+∞`, a cell at −10 K (the coldest read −207 °C a step later), a
//! cell of `NaN`, a step of `NaN` seconds or of −1 ms, `NaN` or `+∞` joules on the bus, and a
//! conductivity of −1; and a scene's block started at −300 °C ran on the device at −300 °C for the
//! whole run, where the CPU refused its first step.
//!
//! Skipped without an adapter, loudly, and only without one: a block or a scene the device refuses
//! on its own terms is a failure here.

use pantometry_core::units::{Energy, Length, Temperature, ThermalConductivity, Time};
use pantometry_core::{Domain, Exchange, Substance};
use pantometry_gpu::{GpuSolid, OnTheGpu, Unavailable, HEAT};
use pantometry_thermal::{Axis, Solid3D};
use pantometry_world::{OnDisk, Scene, World};

const N: usize = 12;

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

/// The block on the device, or `None` with the reason printed when this machine has none. Only a
/// missing device is a skip.
fn on_the_device(cpu: Solid3D) -> Option<GpuSolid> {
    match GpuSolid::mirroring(cpu) {
        Ok(g) => Some(g),
        Err(why @ (Unavailable::NoAdapter | Unavailable::NoDevice(_))) => {
            println!("skipped: {why}");
            None
        }
        Err(why) => panic!("the device refused a block it can run: {why}"),
    }
}

/// A refusal's words, and the number in brackets at its end.
fn split(why: &str) -> (String, f64) {
    let (words, value) = why.rsplit_once(" (").expect("a value, in brackets");
    let value = value
        .trim_end_matches(')')
        .parse()
        .expect("a number, or NaN, or inf");
    (words.to_string(), value)
}

/// One block, one step, one bus.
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
    // A void's placeholder is the block's: the device holds its voids at zero, so what the block
    // was told of one before the device took it is asked of the block.
    let mut void_nan = block().empty(corner);
    void_nan.set_temperature(1, 0, 0, Temperature::from_si(f64::NAN));
    let started_at = |t: f64| {
        Solid3D::new(
            "block",
            Substance::aluminium_6061(),
            (N, N, N),
            Length::from_si(1e-3),
            Temperature::from_si(t),
        )
    };
    vec![
        (
            "a void set to NaN before the device took it",
            void_nan,
            dt(),
            None,
        ),
        // No solid cell is a number, so the device's reference is its fallback, and every solid
        // cell arrives as itself.
        ("a block started at NaN", started_at(f64::NAN), dt(), None),
        // And its voids, emptied after, hold the `NaN` it started at, which the CPU names first.
        (
            "a block started at NaN, with a void",
            started_at(f64::NAN).empty(corner),
            dt(),
            None,
        ),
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
        // Its rise is `NaN · 0`, so the device's books were `NaN` from the first step.
        (
            "a source of NaN in a void",
            block().empty(corner).dissipating(f64::NAN, corner),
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
        ("a step of NaN", block(), Time::from_si(f64::NAN), None),
        ("a step of -1 ms", block(), Time::from_si(-1e-3), None),
        ("NaN joules on the bus", block(), dt(), Some(f64::NAN)),
        ("+inf joules on the bus", block(), dt(), Some(f64::INFINITY)),
        (
            "a joint of NaN",
            block().joined(|axis, i, _, _| (axis == Axis::X && i == N / 2).then_some(f64::NAN)),
            dt(),
            None,
        ),
    ]
}

/// **Each refusal is the CPU's, word for word**, and refused again at the next step from cells
/// that did not move.
#[test]
fn every_refusal_before_a_step_is_the_cpus() {
    for (what, cpu, dt, heat) in cases() {
        let stepped = cpu
            .clone()
            .step(Time::from_si(0.0), dt, &mut bus(heat))
            .expect_err(what)
            .to_string();
        let Some(mut gpu) = on_the_device(cpu) else {
            return;
        };
        let before: Vec<u32> = gpu.deviations().iter().map(|d| d.to_bits()).collect();
        let first = gpu
            .step(Time::from_si(0.0), dt, &mut bus(heat))
            .err()
            .unwrap_or_else(|| panic!("{what}: the device stepped what the cpu refuses"))
            .to_string();
        // The cells the device holds are `f32` deviations, so a cell that is a number is the
        // CPU's to that: a deviation of 303 K is held to 3e-5 K. Everything else — a cell that is
        // not a number, the inputs, the step, the bus — is the CPU's exactly, to the character.
        if what == "a cell set to -10 K" {
            let ((cpu_words, cpu_value), (gpu_words, gpu_value)) = (split(&stepped), split(&first));
            assert_eq!(gpu_words, cpu_words, "{what}: the device's words");
            assert!(
                (gpu_value - cpu_value).abs() < 3.1e-5,
                "{what}: the device says {gpu_value}, the cpu {cpu_value}"
            );
        } else {
            assert_eq!(first, stepped, "{what}: the device's refusal");
        }
        let second = gpu
            .step(Time::from_si(0.0), dt, &mut bus(heat))
            .err()
            .unwrap_or_else(|| panic!("{what}: refused once, then stepped"))
            .to_string();
        assert_eq!(second, first, "{what}: the second refusal differs");
        let after: Vec<u32> = gpu.deviations().iter().map(|d| d.to_bits()).collect();
        assert_eq!(after, before, "{what}: a refused step moved the cells");
    }
}

/// **A cell set or given heat on the device is asked at the next step**, as the CPU's is, and only
/// until a step has asked it.
/// What is done to the same cell of both blocks before each is stepped.
enum Change {
    Nothing,
    /// Cell (3, 4, 5) set to this many kelvin.
    Set(f64),
    /// This many joules given to cell (6, 6, 6).
    Give(f64),
}

/// The change made to each block, then each stepped: `None` when both step, both refusals when
/// both refuse, and a failure when they disagree.
fn step_both(
    cpu: &mut Solid3D,
    gpu: &mut GpuSolid,
    change: Change,
    what: &str,
) -> Option<(String, String)> {
    match change {
        Change::Nothing => {}
        Change::Set(t) => {
            cpu.set_temperature(3, 4, 5, Temperature::from_si(t));
            gpu.set_temperature(3, 4, 5, Temperature::from_si(t));
        }
        Change::Give(joules) => {
            cpu.deposit(6, 6, 6, Energy::from_si(joules));
            gpu.deposit(6, 6, 6, Energy::from_si(joules));
        }
    }
    let c = cpu.step(Time::from_si(0.0), dt(), &mut bus(None));
    let g = gpu.step(Time::from_si(0.0), dt(), &mut bus(None));
    match (c, g) {
        (Ok(()), Ok(())) => None,
        (Err(c), Err(g)) => Some((c.to_string(), g.to_string())),
        (c, g) => panic!("{what}: the cpu said {c:?} and the device {g:?}"),
    }
}

#[test]
fn a_cell_set_or_given_heat_on_the_device_is_asked_at_the_next_step() {
    let Some(mut gpu) = on_the_device(block()) else {
        return;
    };
    let mut cpu = block();
    assert_eq!(
        step_both(&mut cpu, &mut gpu, Change::Nothing, "a first step"),
        None
    );
    let cases: [(&str, f64); 2] = [("-10 K", -10.0), ("NaN", f64::NAN)];
    for (what, t) in cases {
        let (c, g) = step_both(
            &mut cpu,
            &mut gpu,
            Change::Set(t),
            &format!("a cell set to {what}"),
        )
        .unwrap_or_else(|| panic!("a cell set to {what} stepped"));
        let ((cw, cv), (gw, gv)) = (split(&c), split(&g));
        assert_eq!(gw, cw, "a cell set to {what}: the device's words");
        assert!(
            gv.to_bits() == cv.to_bits() || (gv - cv).abs() < 3.1e-5,
            "a cell set to {what}: the device says {gv}, the cpu {cv}"
        );
        // Put right, and asked again: it steps.
        assert_eq!(
            step_both(
                &mut cpu,
                &mut gpu,
                Change::Set(293.15),
                &format!("a cell set to {what}, put right")
            ),
            None
        );
    }
    // Heat out of a cell past what it holds: 2.4 mJ/K at 293 K holds 0.71 J.
    let (c, g) = step_both(
        &mut cpu,
        &mut gpu,
        Change::Give(-1.0),
        "a joule out of one cell",
    )
    .expect("a joule out of a cell that holds 0.71 J stepped");
    assert_eq!(split(&g).0, split(&c).0, "a joule out: the device's words");
}

/// **Heat given to a void, which has no capacity to hold it**, is refused on the device as on the
/// CPU: the CPU's void holds `+∞` and refuses it by name, and the device's held `+∞` too, which a
/// face that carries nothing multiplies into `NaN` beside it.
#[test]
fn heat_given_to_a_void_is_refused_on_the_device() {
    let corner = |i: usize, j: usize, k: usize| i < 2 && j < 2 && k < 2;
    let mut cpu = block().empty(corner);
    let Some(mut gpu) = on_the_device(cpu.clone()) else {
        return;
    };
    cpu.deposit(0, 0, 0, Energy::from_si(1e-3));
    gpu.deposit(0, 0, 0, Energy::from_si(1e-3));
    let c = cpu
        .step(Time::from_si(0.0), dt(), &mut bus(None))
        .expect_err("heat in a void")
        .to_string();
    let g = gpu
        .step(Time::from_si(0.0), dt(), &mut bus(None))
        .expect_err("heat in a void, on the device")
        .to_string();
    assert_eq!(g, c, "the device's refusal");
}

/// **A scene's block started below absolute zero is refused on the device**, where it ran at
/// −300 °C for the whole run.
#[test]
fn a_scene_started_below_absolute_zero_is_refused_on_the_device() {
    let scene = |device: &str| -> Scene {
        serde_json::from_str(&format!(
            r#"{{ "title": "a block below absolute zero", "duration_s": 0.02, "frames": 3,
              "conservation_tolerance": 1e-4,
              "domains": [ {{ "kind": "block", "name": "part", "cells": [12, 12, 12],
                 "cell_mm": 1.0, "material": "aluminium", "initial_c": -300.0{device} }} ] }}"#
        ))
        .expect("the scene parses")
    };
    let mut on_device =
        match World::build_with_accelerator(scene(r#", "device": "gpu""#), &OnDisk, &OnTheGpu) {
            Ok(w) => w,
            Err(why) if why.contains("no GPU adapter") || why.contains("no GPU device") => {
                return println!("skipped: {why}");
            }
            Err(why) => panic!("the device refused a scene it can run: {why}"),
        };
    assert!(
        on_device
            .simulation()
            .domain("part")
            .and_then(|d| d.as_any())
            .is_some_and(|a| a.is::<GpuSolid>()),
        "the scene's block is not on the device"
    );
    let g = on_device
        .run()
        .expect_err("a block at -26.85 K, on the device")
        .to_string();
    let c = World::build(scene(""))
        .expect("the cpu scene builds")
        .run()
        .expect_err("a block at -26.85 K")
        .to_string();
    let ((cw, cv), (gw, gv)) = (split(&c), split(&g));
    assert_eq!(gw, cw, "the device's words");
    assert!(
        (gv - cv).abs() < 3.1e-5,
        "the device says {gv} K, the cpu {cv} K"
    );
}

/// **The cells are read back to be asked once after each change, and not at a step that changed
/// nothing.** Asking them every step gives the same answers and costs the device a whole grid's
/// transfer a step, which only a count of transfers can see.
#[test]
fn the_cells_are_read_back_to_be_asked_only_after_a_change() {
    let Some(mut gpu) = on_the_device(block()) else {
        return;
    };
    let step = |gpu: &mut GpuSolid| {
        gpu.step(Time::from_si(0.0), dt(), &mut bus(None))
            .expect("a block with nothing wrong")
    };
    step(&mut gpu);
    let settled = gpu.readbacks();
    for _ in 0..5 {
        step(&mut gpu);
    }
    assert_eq!(
        gpu.readbacks(),
        settled,
        "five steps that changed nothing read the grid back"
    );
    // A cell set: `set_temperature` reads the grid back to write into it, and the next step reads
    // it once more, to ask it. Then nothing again.
    gpu.set_temperature(3, 4, 5, Temperature::celsius(40.0));
    let set = gpu.readbacks();
    step(&mut gpu);
    assert_eq!(
        gpu.readbacks(),
        set + 1,
        "the step after a set read the grid back other than once"
    );
    for _ in 0..5 {
        step(&mut gpu);
    }
    assert_eq!(
        gpu.readbacks(),
        set + 1,
        "steps after the one that asked the set cell read the grid back"
    );
}

/// **A block of nothing steps on the device as on the CPU**, and a void the block held as `NaN`
/// is put right on both by a number set there on the device.
#[test]
fn a_void_is_asked_as_the_block_holds_it_and_put_right_on_both() {
    // Every cell void: no solid cell is a number, the reference is the fallback, and nothing is
    // refused, as nothing is on the CPU.
    let nothing = block().empty(|_, _, _| true);
    nothing
        .clone()
        .step(Time::from_si(0.0), dt(), &mut bus(None))
        .expect("the cpu steps a block of nothing");
    let Some(mut gpu) = on_the_device(nothing) else {
        return;
    };
    gpu.step(Time::from_si(0.0), dt(), &mut bus(None))
        .expect("the device steps a block of nothing");

    let mut held = block().empty(|i, j, k| i < 2 && j < 2 && k < 2);
    held.set_temperature(1, 0, 0, Temperature::from_si(f64::NAN));
    let Some(mut gpu) = on_the_device(held) else {
        return;
    };
    let why = gpu
        .step(Time::from_si(0.0), dt(), &mut bus(None))
        .expect_err("a void the block holds as NaN")
        .to_string();
    assert!(why.contains("cell (1, 0, 0) is void"), "the void: {why}");
    gpu.set_temperature(1, 0, 0, Temperature::celsius(20.0));
    gpu.step(Time::from_si(0.0), dt(), &mut bus(None))
        .expect("the void put right, on the device and on the block it mirrors");
}
