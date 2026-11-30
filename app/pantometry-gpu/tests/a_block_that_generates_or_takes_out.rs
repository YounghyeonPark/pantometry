//! **A block that generates heat, or has it taken out, on the device.**
//!
//! The device's books recorded the heat it held and not the heat it made, so a block with a source
//! grew its books by its own output and the audit stopped every such scene as energy created —
//! 30 W and 0.3 W alike, a relative change of 1.0, while the CPU ran them. And a step that took a
//! cell below absolute zero answered `Ok`: a sink of 1000 W in eight cells was stopped only because
//! those books were wrong, as energy *destroyed*.
//!
//! Skipped without an adapter, loudly, and **only** without one: a block or a scene the device
//! refuses on its own terms is a failure here. A software rasteriser would be checking an
//! implementation nobody runs.

use pantometry_core::units::{Energy, Length, Temperature, Time};
use pantometry_core::{Domain, Exchange, Substance};
use pantometry_gpu::{GpuSolid, OnTheGpu, Unavailable, HEAT};
use pantometry_thermal::Solid3D;
use pantometry_world::{Frame, OnDisk, Scene, World};

const N: usize = 12;

/// The words both domains refuse a step with, before the cell and the kelvin.
const BELOW: &str = "the heat taken out in this step would take cell";

fn block() -> Solid3D {
    Solid3D::new(
        "block",
        Substance::aluminium_6061(),
        (N, N, N),
        Length::from_si(1e-3),
        Temperature::celsius(20.0),
    )
}

/// The block on the device, or `None` with the reason printed when this machine has none.
///
/// **Only a missing device is a skip.** A block the device refused on its own terms passed as a
/// skip once — `a_block_that_is_not_one_material.rs` records a void slab refused as a gap that
/// "reported itself skipped" — and here it would be a test that checked nothing and said `ok`.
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

/// A 12³ block of aluminium at 20 °C for 0.02 s, with `watts` in the eight cells of one corner.
fn scene(watts: f64, device: &str) -> Scene {
    let text = format!(
        r#"{{ "title": "a block that makes or loses its own heat", "duration_s": 0.02,
          "frames": 3, "conservation_tolerance": 1e-4,
          "domains": [ {{ "kind": "block", "name": "part", "cells": [12, 12, 12],
             "cell_mm": 1.0, "material": "aluminium", "initial_c": 20.0{device},
             "dissipation": [{{ "watts": {watts}, "from": [0, 0, 0], "to": [2, 2, 2] }}] }} ] }}"#
    );
    serde_json::from_str(&text).expect("the scene parses")
}

/// A run's frames, or the reason it stopped.
type Run = Result<Vec<Frame>, String>;

/// The scene on the device and on the CPU, or `None` with the reason printed when there is no
/// device. Each run's own result, so a refusal is the test's to read.
fn both_ways(watts: f64) -> Option<(Run, Run)> {
    let mut on_device = match World::build_with_accelerator(
        scene(watts, r#", "device": "gpu""#),
        &OnDisk,
        &OnTheGpu,
    ) {
        Ok(w) => w,
        // The two reasons `Unavailable` gives for a machine without a device, and nothing else.
        Err(why) if why.contains("no GPU adapter") || why.contains("no GPU device") => {
            println!("skipped: {why}");
            return None;
        }
        Err(why) => panic!("the device refused a scene it can run: {why}"),
    };
    // **And the device is what runs it.** An accelerator that handed back the CPU's block would
    // pass every comparison below, the CPU's answer against itself.
    assert!(
        on_device
            .simulation()
            .domain("part")
            .and_then(|d| d.as_any())
            .is_some_and(|a| a.is::<GpuSolid>()),
        "the scene's block is not on the device"
    );
    let device = on_device.run().map_err(|v| v.to_string());
    let cpu = World::build(scene(watts, ""))
        .expect("the cpu scene builds")
        .run()
        .map_err(|v| v.to_string());
    Some((device, cpu))
}

/// The two runs of one scene read the same scalars, in the same order, each as near as single
/// precision puts it — and what the block generated is `P·t`.
///
/// **Temperatures in kelvin, not as a share of a reading in celsius.** This borrowed the thousandth
/// of the value `a_scene_that_says_where_to_run.rs` uses, and a thousandth of 20 °C is 0.02 K —
/// more than the whole 0.014 K the −3 W sink takes off the mean, so a device that skipped the
/// sink read as the CPU on its mean. That test's block starts uniform and stays so, where the two
/// agree to the bit and its bound is never asked anything.
///
/// The bound is single precision's. The scene is 0.02 s in three frames, and a frame of 6.67 ms is
/// three steps of 2.22 ms under the block's 2.41 ms limit — `substeps_for`, `⌈dt/limit⌉` — so
/// nine steps, each rounding a cell's update some seven times, six faces and the cell, at most
/// `2⁻²⁴` of the largest deviation either scene reaches, 23.14 K: 9 × 7 × 2⁻²⁴ × 23.2 K = 8.7e-5 K.
/// Joules both domains read off their books, to the `P·t` check's two roundings.
fn reads_as_the_cpu(watts: f64, device: &[Frame], cpu: &[Frame]) {
    assert_eq!(device.len(), cpu.len(), "the same scene, the same frames");
    for (d, c) in device.iter().zip(cpu) {
        let labels = |f: &Frame| {
            f.readings
                .iter()
                .map(|r| r.label.clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(labels(d), labels(c), "the same scalars, in the same order");
        for (g, r) in d.readings.iter().zip(&c.readings) {
            let gap = (g.value - r.value).abs();
            let bound = if r.unit == "C" {
                9.0 * 7.0 * (f32::EPSILON as f64 / 2.0) * 23.2
            } else {
                (f32::EPSILON as f64 + 1e-12) * r.value.abs()
            };
            assert!(
                gap <= bound,
                "{}: device {} against cpu {} {}, {gap:.3e} apart, past {bound:.3e}",
                g.label,
                g.value,
                r.value,
                r.unit
            );
        }
    }
    // **`P·t`, a closed form**, to two roundings to `f32`: the rise each cell's watts become, and
    // the step the kernel is given — each at most `2⁻²⁴` of what it rounds, so `2⁻²³` together,
    // and `1e-12` for the `f64` arithmetic around them, which is some `1e-15`.
    let generated = device
        .last()
        .expect("a last frame")
        .readings
        .iter()
        .find(|r| r.label == "generated")
        .expect("a block with a source says what it generated")
        .value;
    let made = watts * 0.02;
    assert!(
        (generated - made).abs() <= (f32::EPSILON as f64 + 1e-12) * made.abs(),
        "generated {generated} J of {made} J"
    );
}

/// **A scene with a source runs on the device**, and reads as the CPU reads it.
#[test]
fn a_generating_scene_runs_on_the_device_and_reads_as_the_cpu() {
    let Some((device, cpu)) = both_ways(30.0) else {
        return;
    };
    let cpu = cpu.expect("the cpu runs it");
    let device = device.expect("the device holds its books with a source in them");
    reads_as_the_cpu(30.0, &device, &cpu);
}

/// **A sink the block can afford runs on the device too**, and takes out what the CPU's takes out:
/// a device that skipped it would read a coldest cell of 20 °C against the CPU's colder one.
#[test]
fn a_sink_that_leaves_every_cell_above_absolute_zero_runs_on_the_device() {
    let Some((device, cpu)) = both_ways(-3.0) else {
        return;
    };
    let cpu = cpu.expect("the cpu runs it");
    let device = device.expect("the device runs a sink that leaves its cells above 0 K");
    reads_as_the_cpu(-3.0, &device, &cpu);
}

/// **A sink the block cannot afford is refused on the device**, with the CPU's words, at the cell
/// the CPU names, at the temperature it names.
#[test]
fn a_sink_that_would_take_a_cell_below_absolute_zero_is_refused_on_the_device() {
    let Some((device, cpu)) = both_ways(-1000.0) else {
        return;
    };
    let cpu = cpu.expect_err("the cpu refuses a sink that takes a cell below 0 K");
    let device = device.expect_err("so must the device");
    let split = |why: &str| -> (String, f64) {
        let (words, value) = why.rsplit_once(" (").expect("the kelvin, in brackets");
        let value = value
            .trim_end_matches(')')
            .parse()
            .expect("a number of kelvin");
        (words.to_string(), value)
    };
    let (cpu_words, cpu_k) = split(&cpu);
    let (device_words, device_k) = split(&device);
    assert!(cpu_words.contains(BELOW), "the cpu's reason: {cpu}");
    assert_eq!(
        device_words, cpu_words,
        "the device's reason, not the audit's"
    );
    // The crossing is the third step of 2.22 ms. `f32` holds a deviation of 336 K to 3e-5 K, and
    // each step rounds the rise and the step it is given at `2⁻²⁴` of the some 340 K the sink
    // takes, 2e-5 K each: a millikelvin is those with room.
    assert!(
        cpu_k < 0.0 && (device_k - cpu_k).abs() < 1e-3,
        "the device would take it to {device_k} K, the cpu to {cpu_k} K"
    );
}

/// `4 W` in two planes of a 12³ block, stepped 200 times at half its limit.
#[test]
fn a_generating_blocks_books_hold_on_the_device() {
    let cpu = block().dissipating(4.0, |i, _, _| i < 2);
    let dt = Time::from_si(cpu.max_stable_dt(Time::from_si(0.0)).to_si() * 0.5);
    let Some(mut gpu) = on_the_device(cpu) else {
        return;
    };
    let mut bus = Exchange::new();
    let opened = gpu.ledger().get(HEAT).expect("an energy entry");
    for _ in 0..200 {
        gpu.step(Time::from_si(0.0), dt, &mut bus)
            .expect("a source takes nothing out");
    }
    let closed = gpu.ledger();
    let (net, scale) = (
        closed.get(HEAT).expect("an energy entry") - opened,
        closed.scale_of(HEAT).expect("a scale"),
    );
    // A cell is rounded to `f32` where each step's update is added to it, at most `2⁻²⁴` of what it
    // holds, and the update is rounded on the way, relative to the terms it is built from, which
    // the heat held bounds here. Four of `2⁻²⁴` of the heat held a step is a ceiling on both, not
    // a count of either — 200 × 4 × 2⁻²⁴ = 4.8e-5 of it — and the books that missed the source
    // moved by the whole of it, a relative 1.0.
    let bound = 200.0 * 4.0 * (f32::EPSILON as f64 / 2.0);
    println!("  4 W, 200 steps: books moved {net:.3e} J of a scale {scale:.3e} J");
    assert!(
        net.abs() <= bound * scale,
        "the books moved {net} J against {scale} J held: the block's own heat is in them"
    );
    // And what it says it made is `P·t`, to the rounding of the rise and the step.
    let made = 4.0 * 200.0 * (dt.to_si() as f32) as f64;
    let generated = gpu.generated_energy().to_si();
    // One rounding: every cell's rise is the same `f32` and the step is the one given. `1e-12` for
    // the `f64` arithmetic around it, which is some `1e-15`.
    assert!(
        (generated - made).abs() <= (f32::EPSILON as f64 / 2.0 + 1e-12) * made,
        "generated {generated} J of {made} J"
    );
}

/// **A refused step did not happen**: the cells, the books and the bus are as it found them.
#[test]
fn a_refused_step_on_the_device_leaves_the_block_its_books_and_the_bus() {
    // 1250 W out of each of eight cells of 2.4 mJ/K, for 1.2 ms: 620 K out of 293 K, in one step,
    // and the same in each, since the conduction a step reads starts uniform. **Away from the
    // origin**, so the cell named is its index split into three and not index zero, which every
    // order of the split reads as (0, 0, 0): the first sink in index order is the box's lowest
    // corner, (9, 4, 1).
    let cpu = block().dissipating(-1e4, |i, j, k| {
        (9..11).contains(&i) && (4..6).contains(&j) && (1..3).contains(&k)
    });
    let dt = Time::from_si(cpu.max_stable_dt(Time::from_si(0.0)).to_si() * 0.5);
    let Some(mut gpu) = on_the_device(cpu) else {
        return;
    };
    let mut bus = Exchange::new();
    let cells = gpu.deviations();
    let field = gpu.cells();
    let books = gpu.ledger().get(HEAT).expect("an energy entry");
    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();

    let first = gpu
        .step(Time::from_si(0.0), dt, &mut bus)
        .expect_err("10 kW out of eight cells takes them below 0 K in a step")
        .to_string();
    assert!(first.contains(BELOW), "the reason: {first}");
    assert!(first.contains("cell (9, 4, 1)"), "the first sink: {first}");
    // The kelvin the field is drawn from too, which a refusal that marked its copy current left at
    // the refused step: measured, its coldest cell at −330.6 K.
    let kelvin = gpu.cells();
    assert!(
        kelvin
            .iter()
            .map(|t| t.to_bits())
            .eq(field.iter().map(|t| t.to_bits())),
        "the cells the field draws moved: coldest {} K",
        kelvin.iter().fold(f64::INFINITY, |m, t| m.min(*t))
    );
    assert_eq!(bits(&gpu.deviations()), bits(&cells), "the cells moved");
    assert_eq!(
        gpu.ledger().get(HEAT).expect("an energy entry").to_bits(),
        books.to_bits(),
        "the books moved"
    );
    assert_eq!(
        gpu.generated_energy().to_si(),
        0.0,
        "it counted what it did not make"
    );
    // And again, the same: a step that did not happen left nothing for the next to start from.
    let second = gpu
        .step(Time::from_si(0.0), dt, &mut bus)
        .expect_err("the same step from the same cells")
        .to_string();
    assert_eq!(second, first, "the second step started somewhere else");
}

/// **The bus taking heat out is asked of every solid cell**, and refused, it leaves the heat on
/// the bus; afforded, it is taken.
#[test]
fn heat_the_bus_takes_out_is_refused_below_absolute_zero_and_taken_above_it() {
    let dt = Time::from_si(block().max_stable_dt(Time::from_si(0.0)).to_si() * 0.5);
    let (Some(mut gpu), Some(mut twin)) = (on_the_device(block()), on_the_device(block())) else {
        return;
    };
    // **Somewhere other than where it started, and not read back since**: half a joule in the far
    // corner and a step that took nothing out, the same for both. So the cells a refusal puts back
    // are the device's as the step found them, not a copy from a step before — and the twin, which
    // is never refused, is what they are put back to.
    for g in [&mut gpu, &mut twin] {
        g.deposit(N - 1, N - 1, N - 1, Energy::from_si(0.5));
        g.step(Time::from_si(0.0), dt, &mut Exchange::new())
            .expect("a step that takes nothing out");
    }
    let cells = twin.deviations();
    let field = twin.cells();
    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();

    // About 4.2 J/K at 293 K holds about 1230 J above absolute zero, so 10 kJ out is too much.
    let mut bus = Exchange::new();
    bus.publish(HEAT, -1e4);
    let why = gpu
        .step(Time::from_si(0.0), dt, &mut bus)
        .expect_err("10 kJ out of a block that holds 1.2 kJ")
        .to_string();
    assert!(why.contains(BELOW), "the reason: {why}");
    assert!(
        why.contains("cell (0, 0, 0)"),
        "the first cell in order: {why}"
    );
    assert_eq!(
        bus.peek(HEAT),
        -1e4,
        "a refused step took the heat off the bus"
    );
    assert_eq!(bits(&gpu.deviations()), bits(&cells), "the cells moved");
    assert!(
        gpu.cells()
            .iter()
            .map(|t| t.to_bits())
            .eq(field.iter().map(|t| t.to_bits())),
        "the cells the field draws moved"
    );
    // The half joule `deposit` counts, as the CPU's does, and nothing of the refused step.
    assert_eq!(
        gpu.absorbed_energy().to_si(),
        0.5,
        "it counted what it did not take"
    );

    // One joule out is affordable, and is taken.
    let mut bus = Exchange::new();
    bus.publish(HEAT, -1.0);
    gpu.step(Time::from_si(0.0), dt, &mut bus)
        .expect("a joule out of 1.2 kJ");
    assert_eq!(bus.peek(HEAT), 0.0, "the joule is still on the bus");
    assert_eq!(
        gpu.absorbed_energy().to_si(),
        -0.5,
        "the joule was not counted"
    );
    let stored = gpu.stored_heat().to_si();
    // Half a joule in and one out. The corner cell is at most 206 K up, which `f32` holds to
    // 1.5e-5 K of its 2.4 mJ/K, 4e-8 J, and the rest less, so a microjoule is room.
    assert!(
        (stored + 0.5).abs() < 1e-6,
        "the block holds {stored} J, not −0.5 J"
    );
}

/// **A void holds a placeholder, not a temperature**, so the bus taking heat out is asked of the
/// solid cells and not of it: a void at the block's starting temperature, below solid cells 100 K
/// warmer, crosses 0 K first, and a step that leaves every solid cell at 93 K stands.
#[test]
fn a_void_below_absolute_zero_is_not_a_cell_below_it() {
    let cpu = block().empty(|i, j, k| i < 2 && j < 2 && k < 2);
    let dt = Time::from_si(cpu.max_stable_dt(Time::from_si(0.0)).to_si() * 0.5);
    let capacity: f64 = cpu.cell_capacities().iter().sum();
    let Some(mut gpu) = on_the_device(cpu) else {
        return;
    };
    for k in 0..N {
        for j in 0..N {
            for i in 0..N {
                if !(i < 2 && j < 2 && k < 2) {
                    gpu.set_temperature(i, j, k, Temperature::from_si(393.15));
                }
            }
        }
    }
    let mut bus = Exchange::new();
    bus.publish(HEAT, -300.0 * capacity);
    gpu.step(Time::from_si(0.0), dt, &mut bus)
        .expect("every solid cell is left at 93 K; the void is not a cell");
    let coldest_solid = gpu.temperature_at(N - 1, N - 1, N - 1).to_si();
    assert!(
        (coldest_solid - 93.15).abs() < 1e-3,
        "a solid cell is at {coldest_solid} K, not 93.15 K"
    );
    // And the void did cross 0 K, so the step was asked of it and declined to count it. A spread
    // that left voids alone, as the CPU's does, would leave this test asking nothing.
    let void = gpu.temperature_at(0, 0, 0).to_si();
    assert!(
        void < 0.0,
        "the void's placeholder is at {void} K, so nothing here asked whether a void is a cell"
    );
}
