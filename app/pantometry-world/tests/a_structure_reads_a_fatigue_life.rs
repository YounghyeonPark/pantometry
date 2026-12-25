//! A structure's `fatigue` key: the creep work each cycle does in one of its materials, averaged
//! over every element made of it, and the life an energy-based law reads from the last cycle.
//!
//! Checked on the copper bar of `a_structure_creeps`, held at both ends along `x`, warmed by a
//! source a stage switches on and off. What is held is the bookkeeping, against the body's own
//! totals and its own per-element work read through its public API at the instants the cycles
//! end: the mean over the material times its volume is the creep work the body did in the cycle,
//! the element named the worst is the one whose work rose the most, the material is the elements
//! the body holds as it, and the life is the law's at that mean.

use pantometry::units::Time;
use pantometry_world::verify::verify;
use pantometry_world::{Scene, World};

/// The gas constant, as the library's.
const R: f64 = 8.314_462_618_153_24;
const REFERENCE_C: f64 = 220.0;
const START_C: f64 = 20.0;
/// One element's volume, 2 mm a side.
const ELEMENT: f64 = 2e-3 * 2e-3 * 2e-3;
/// The bar's elements, `x` fastest, as the reading walks them.
const CELLS: [usize; 3] = [4, 2, 2];

/// The bar of `a_structure_creeps`, `cycle_s` 10 s on a 1 s window, 2 W on for the first half of
/// every cycle and off for the second, with `extra` keys after the body's reference and `fatigue`
/// as written.
fn bar(extra: &str, fatigue: &str, duration: f64) -> Scene {
    let (e, _) = copper();
    let (n, q_kj) = (1.0, 20.0);
    // `E A' Δt` about 0.05 at the start, as the creep tests choose it.
    let rate = 0.05 / (e * 1e-6 * (-q_kj * 1e3 / (R * (START_C + 273.15))).exp());
    let mut stages = Vec::new();
    let mut t = 5.0;
    while t < duration {
        let on = ((t / 5.0).round() as usize).is_multiple_of(2);
        stages.push(format!(
            r#"{{ "at_s": {t:?}, "watts": {} }}"#,
            if on { 2.0 } else { 0.0 }
        ));
        t += 5.0;
    }
    let text = format!(
        r#"{{
  "title": "a bonded bar cycled",
  "duration_s": {duration:?},
  "frames": {frames},
  "conservation_tolerance": 1e-6,
  "domains": [
    {{ "kind": "block", "name": "hot", "cells": [4, 2, 2], "cell_mm": 2.0,
      "initial_c": {START_C}, "material": "copper",
      "dissipation": [{{ "watts": 2.0, "from": [0, 0, 0], "to": [4, 2, 2] }}] }},
    {{ "kind": "structure", "name": "body", "cells": [4, 2, 2], "cell_mm": 2.0,
      "material": "copper", "follows": "hot", "reference_c": {REFERENCE_C}{extra},
      "held": [{{ "face": "x-min", "as": "roller" }}, {{ "face": "x-max", "as": "roller" }},
               {{ "face": "y-min", "as": "roller" }}, {{ "face": "z-min", "as": "roller" }}],
      "creep": [{{ "material": "copper", "rate_at_1_mpa_per_s": {rate:e},
                  "exponent": {n:?}, "activation_kj_per_mol": {q_kj:?} }}]{fatigue} }}
  ],
  "stages": {{ "hot": [ {stages} ] }}
}}"#,
        frames = duration as usize,
        stages = stages.join(", "),
    );
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

const COPPER_LIFE: &str =
    r#", "fatigue": { "material": "copper", "law": "syed-snagcu", "cycle_s": 10.0 }"#;

fn copper() -> (f64, f64) {
    let c = pantometry::core::Substance::copper();
    (
        c.mechanical
            .expect("copper is mechanical")
            .youngs_modulus
            .to_si(),
        c.thermal.expect("copper expands").expansion.to_si(),
    )
}

/// The scene as JSON, edited, and read back.
fn edited(scene: Scene, edit: impl FnOnce(&mut serde_json::Value)) -> Scene {
    let mut value = serde_json::to_value(scene).expect("it writes");
    edit(&mut value);
    serde_json::from_value(value).expect("it reads")
}

fn body(world: &World) -> &pantometry::elastic::Block {
    world
        .simulation()
        .domain_as::<pantometry::elastic::Block>("body")
        .expect("the structure is a block")
}

/// What the body says at one instant: its creep and plastic work totals, and every element's creep
/// work and plastic work, `x` fastest.
struct Taken {
    creep: f64,
    plastic: f64,
    each: Vec<f64>,
    flow: Vec<f64>,
}

fn take(world: &World) -> Taken {
    let b = body(world);
    let (mut each, mut flow) = (Vec::new(), Vec::new());
    for k in 0..CELLS[2] {
        for j in 0..CELLS[1] {
            for i in 0..CELLS[0] {
                each.push(b.creep_work_at(i, j, k).expect("in the body").to_si());
                flow.push(b.plastic_work_at(i, j, k).expect("in the body").to_si());
            }
        }
    }
    Taken {
        creep: b.creep_work().to_si(),
        plastic: b.plastic_work().to_si(),
        each,
        flow,
    }
}

/// The run stepped through `World::advance` on the scene's own step, with the body taken at the
/// start and at every cycle's end: the reading's own instants, from the body's own accounts.
fn run_taking(world: &mut World, duration: f64) -> Vec<Taken> {
    let steps = world.steps();
    let dt = duration / steps as f64;
    let per = (10.0 / dt).round() as usize;
    let mut taken = vec![take(world)];
    for s in 1..=steps {
        world.advance(Time::from_si(dt)).expect("it conserves");
        if s % per == 0 {
            taken.push(take(world));
        }
    }
    taken
}

/// **What a sum taken in another order may differ by.** The reading adds each element's running
/// sum; the body's total is one running sum of the same terms — every Gauss point of every element
/// at every step — in another order. Two orders of `m` additions differ by at most `m ε` times the
/// sum of the magnitudes added, and a cycle is the difference of two such totals, so its error is
/// bounded by `m ε (|before| + |after|)`, in joules: the totals' scale, not the cycle's. `m` is
/// 16 elements, 8 points and the run's steps.
fn earned(got: f64, want: f64, before: f64, after: f64, steps: usize) -> bool {
    let m = (16 * 8 * steps) as f64;
    (got - want).abs() <= m * f64::EPSILON * (before.abs() + after.abs())
}

/// The element whose creep work rose most between two instants, the first of equals in the order
/// the reading walks, out of `among`; and how much, in joules.
fn most(a: &Taken, b: &Taken, among: impl Fn([usize; 3]) -> bool) -> (f64, [usize; 3]) {
    let mut best = (f64::NEG_INFINITY, [0, 0, 0]);
    for k in 0..CELLS[2] {
        for j in 0..CELLS[1] {
            for i in 0..CELLS[0] {
                if !among([i, j, k]) {
                    continue;
                }
                let e = i + CELLS[0] * (j + CELLS[1] * k);
                let did = b.each[e] - a.each[e];
                if did > best.0 {
                    best = (did, [i, j, k]);
                }
            }
        }
    }
    best
}

/// `N_f = 1 / (0.0019 ΔW)`, `ΔW` in MPa, written out. The library takes it as `exp(−ln(CΔW))`
/// through the kernel's `exp` and `ln`, a few ulp from a division, so `1e-12` is loose for it.
fn syed(creep: f64) -> f64 {
    1.0 / (0.0019 * creep * 1e-6)
}

fn close(got: f64, want: f64, rel: f64) -> bool {
    (got - want).abs() <= rel * want.abs()
}

/// **The mean over a body made of the material is the body's creep work a cycle, over its
/// volume**, cycle by cycle, at the instants the cycles end; and the element named the worst is
/// the one whose own work rose the most.
///
/// Every element of this bar is copper, so the material's volume is the bar's and the creep work
/// summed over its elements is the body's total, `Block::creep_work`. A cycle read a step early or
/// late, or differenced against the wrong start, is a different number of joules from the total's
/// change across the cycle. The bar warms through the run, so no two cycles are alike.
///
/// It did no plastic work, having no `plastic` key, so that column is zero exactly.
#[test]
fn the_mean_over_the_whole_body_is_its_creep_work_a_cycle() {
    let duration = 30.0;
    let mut world = World::build(bar("", COPPER_LIFE, duration)).expect("it builds");
    let taken = run_taking(&mut world, duration);
    let read = world.fatigue();
    assert_eq!(read.len(), 1, "{read:?}");
    let f = &read[0];
    assert_eq!(f.structure, "body");
    assert_eq!(f.elements, 16);
    assert_eq!(
        f.cycles.len(),
        3,
        "three cycles of 10 s in 30 s: {:?}",
        f.cycles
    );
    for (n, c) in f.cycles.iter().enumerate() {
        let (a, b) = (&taken[n], &taken[n + 1]);
        let did = b.creep - a.creep;
        assert!(did > 0.0, "cycle {} crept nothing", n + 1);
        let got = c.creep * 16.0 * ELEMENT;
        assert!(
            earned(got, did, a.creep, b.creep, 30),
            "cycle {}: the reading's {got:e} J against the body's {did:e} J",
            n + 1
        );
        assert_eq!(c.plastic, 0.0, "cycle {}: nothing here flows", n + 1);
        let (worst, at) = most(a, b, |_| true);
        assert_eq!(c.worst_at, at, "cycle {}: the worst element", n + 1);
        assert!(
            close(c.worst * ELEMENT, worst, 1e-15),
            "cycle {}: the worst element's {:e} J against its own {worst:e} J",
            n + 1,
            c.worst * ELEMENT
        );
    }
    assert!(f.cycles[0].creep != f.cycles[1].creep && f.cycles[1].creep != f.cycles[2].creep);
}

/// **A body that also flows reports its plastic work beside the creep, and the life counts only
/// the creep.**
///
/// The bar given a `plastic` key for copper too, which yields at its catalogue strength under the
/// 200 K it starts below its reference, and at 20 W rather than 2 so its cycles flow as well: at
/// 2 W it flowed at the build and never again, its plastic work 0.0242 J from the first frame to
/// the last. Each cycle warms it about 110 K, which takes its stress through zero and on to
/// yield in compression. Both columns against the body's own totals, and the life the law's at
/// the creep mean alone.
#[test]
fn a_body_that_also_flows_reports_the_plastic_beside_and_counts_only_the_creep() {
    let duration = 30.0;
    let flows = r#", "plastic": [{ "material": "copper", "hardening_mpa": 0.0 }]"#;
    // Every 2 W the bar is given, declared and staged, made 20.
    let scene = edited(bar(flows, COPPER_LIFE, duration), |v| {
        v["domains"][0]["dissipation"][0]["watts"] = 20.0.into();
        for stage in v["stages"]["hot"].as_array_mut().expect("the profile") {
            if stage["watts"] == 2.0 {
                stage["watts"] = 20.0.into();
            }
        }
    });
    let mut world = World::build(scene).expect("it builds");
    let taken = run_taking(&mut world, duration);
    let f = &world.fatigue()[0];
    assert_eq!(f.cycles.len(), 3);
    let mut flowed = 0.0;
    for (n, c) in f.cycles.iter().enumerate() {
        let (a, b) = (&taken[n], &taken[n + 1]);
        for (what, got, before, after) in [
            ("creep", c.creep, a.creep, b.creep),
            ("plastic", c.plastic, a.plastic, b.plastic),
        ] {
            let got = got * 16.0 * ELEMENT;
            assert!(
                earned(got, after - before, before, after, 30),
                "cycle {}: {what} {got:e} J against the body's {:e} J",
                n + 1,
                after - before
            );
        }
        flowed += b.plastic - a.plastic;
    }
    assert!(flowed > 0.0, "the bar was meant to flow in some cycle");
    let life = f.life().expect("a life");
    let want = syed(f.cycles[2].creep);
    assert!(close(life, want, 1e-12), "{life:e} against {want:e}");
    assert!(format!("{f}").contains("(not counted)"), "{f}");
}

/// **The partitioned law counts both works**, each through its own half, and says so.
///
/// The same flowing bar as above with `zhang-snagcu`: the life is `1/(1/N_p + 1/N_c)` with
/// `W_p = 198 N_p^−0.8` and `W_c = 1.23e4 N_c^−1.4` in MJ/m³, written out, and the cycles' works
/// are the same numbers Syed's law was given — the law reads the body and does not change it. The
/// settling it reports is of the two works together, the work it reads.
#[test]
fn the_partitioned_law_counts_the_plastic_and_the_creep() {
    let duration = 30.0;
    let flows = r#", "plastic": [{ "material": "copper", "hardening_mpa": 0.0 }]"#;
    let hot = |law: &str| {
        let fatigue = COPPER_LIFE.replace("syed-snagcu", law);
        edited(bar(flows, &fatigue, duration), |v| {
            v["domains"][0]["dissipation"][0]["watts"] = 20.0.into();
            for stage in v["stages"]["hot"].as_array_mut().expect("the profile") {
                if stage["watts"] == 2.0 {
                    stage["watts"] = 20.0.into();
                }
            }
        })
    };
    let read = |law: &str| {
        let mut world = World::build(hot(law)).expect("it builds");
        let taken = run_taking(&mut world, duration);
        (world.fatigue()[0].clone(), taken)
    };
    let ((syed_read, _), (zhang, taken)) = (read("syed-snagcu"), read("zhang-snagcu"));
    let works = |f: &pantometry_world::Fatigue| -> Vec<[f64; 2]> {
        f.cycles.iter().map(|c| [c.creep, c.plastic]).collect()
    };
    assert_eq!(
        works(&syed_read),
        works(&zhang),
        "the law changed what the body did"
    );
    let last = zhang.cycles[2];
    assert!(last.plastic > 0.0 && last.creep > 0.0, "{last:?}");
    let n_p = (last.plastic * 1e-6 / 198.0f64).powf(-1.0 / 0.8);
    let n_c = (last.creep * 1e-6 / 1.23e4f64).powf(-1.0 / 1.4);
    let want = 1.0 / (1.0 / n_p + 1.0 / n_c);
    let life = zhang.life().expect("a life");
    assert!(close(life, want, 1e-12), "{life:e} against {want:e}");
    assert_ne!(Some(life), syed_read.life(), "two laws, one life");

    let before = zhang.cycles[1];
    let (a, b) = (before.creep + before.plastic, last.creep + last.plastic);
    let moved = zhang.unsettled().expect("three cycles");
    assert!(
        close(moved, (b - a).abs() / a.abs().max(b.abs()), 1e-15),
        "{moved:e}: not the settling of the two works together"
    );
    let printed = format!("{zhang}");
    assert!(
        printed.contains("zhang-snagcu") && printed.contains("(counted)"),
        "{printed}"
    );

    // **The worst element is the one the law gives the shortest life**, each read from its own
    // two works and the law written out: not the most creep, which is Syed's worst. The bar is
    // made so the two differ in some cycle, or a reading ranked by creep alone would pass here.
    // **What it cannot tell apart is a ranking by the two works added**: in this bar the element
    // with the most work is the one with the most damage in every cycle, measured, and a bar of
    // one copper cannot make an element that flows more and creeps less than another by enough.
    let damage = |c: f64, p: f64| {
        let n_p = (p * 1e-6 / 198.0f64).powf(-1.0 / 0.8);
        let n_c = (c * 1e-6 / 1.23e4f64).powf(-1.0 / 1.4);
        1.0 / n_p + 1.0 / n_c
    };
    let mut differ = false;
    for (n, c) in zhang.cycles.iter().enumerate() {
        let (a, b) = (&taken[n], &taken[n + 1]);
        let (mut best, mut at, mut work) = (f64::NEG_INFINITY, [0, 0, 0], 0.0);
        for k in 0..CELLS[2] {
            for j in 0..CELLS[1] {
                for i in 0..CELLS[0] {
                    let e = i + CELLS[0] * (j + CELLS[1] * k);
                    let (cw, pw) = (
                        (b.each[e] - a.each[e]) / ELEMENT,
                        (b.flow[e] - a.flow[e]) / ELEMENT,
                    );
                    let d = damage(cw, pw);
                    if d > best {
                        (best, at, work) = (d, [i, j, k], cw + pw);
                    }
                }
            }
        }
        assert_eq!(
            c.worst_at,
            at,
            "cycle {}: the element the law ranks worst",
            n + 1
        );
        assert!(
            close(c.worst, work, 1e-12),
            "cycle {}: {:e} J/m3 against the element's own {work:e}",
            n + 1,
            c.worst
        );
        differ |= syed_read.cycles[n].worst_at != at;
    }
    assert!(
        differ,
        "no cycle's worst element differs between the laws: {zhang}"
    );
}

/// **The life is the law's at the last cycle's mean**, and what is printed says which branch it
/// is in: no cycle yet, one, or several.
#[test]
fn the_life_is_syeds_at_the_last_cycles_mean() {
    let duration = 30.0;
    let mut world = World::build(bar("", COPPER_LIFE, duration)).expect("it builds");
    let at_build = format!("{}", world.fatigue()[0]);
    assert!(
        at_build.contains("no life: no cycle completed"),
        "{at_build}"
    );
    for _ in 0..10 {
        world.advance(Time::from_si(1.0)).expect("it conserves");
    }
    let one = world.fatigue()[0].clone();
    assert_eq!(one.cycles.len(), 1);
    assert_eq!(one.unsettled(), None);
    assert!(
        format!("{one}").contains("cycles from the one cycle read"),
        "{one}"
    );
    for _ in 0..20 {
        world.advance(Time::from_si(1.0)).expect("it conserves");
    }
    let f = &world.fatigue()[0];
    let last = f.cycles[2].creep;
    let life = f.life().expect("a life");
    assert!(
        close(life, syed(last), 1e-12),
        "{life:e} against {:e}",
        syed(last)
    );
    let printed = format!("{f}");
    assert!(printed.contains("cycle   3"), "{printed}");
    assert!(
        printed.contains(&format!("life {life:.4e} cycles from the last")),
        "{printed}"
    );
}

/// **The material is the elements the body holds as it**, the last region over the first, and the
/// worst element is one of them.
///
/// The bar is aluminium, with copper over `x` 0 to 2 and `y` 0 to 1, and aluminium again over `x`
/// 1 to 2: copper is the two elements at `x` 0, `y` 0, along `z`. No axis of the bar maps that
/// pair onto itself, so an element read by the wrong index is a different element. Only copper
/// creeps, so the pair did all the body's creep work.
#[test]
fn the_material_is_the_elements_the_body_holds_as_it() {
    let duration = 20.0;
    let regions = r#", "regions": [
        { "material": "copper", "from": [0, 0, 0], "to": [2, 1, 2] },
        { "material": "aluminium", "from": [1, 0, 0], "to": [2, 1, 2] } ]"#;
    let scene = edited(bar(regions, COPPER_LIFE, duration), |v| {
        v["domains"][1]["material"] = "aluminium".into();
    });
    let mut world = World::build(scene).expect("it builds");
    let taken = run_taking(&mut world, duration);
    let f = &world.fatigue()[0];
    assert_eq!(f.elements, 2);
    assert_eq!(f.cycles.len(), 2, "{:?}", f.cycles);
    let copper = |[i, j, _]: [usize; 3]| i == 0 && j == 0;
    for (n, c) in f.cycles.iter().enumerate() {
        let (a, b) = (&taken[n], &taken[n + 1]);
        let did = b.creep - a.creep;
        assert!(did > 0.0, "cycle {} crept nothing", n + 1);
        let got = c.creep * 2.0 * ELEMENT;
        assert!(
            earned(got, did, a.creep, b.creep, 20),
            "cycle {}: {got:e} J over the copper against {did:e} J over the body",
            n + 1
        );
        let (worst, at) = most(a, b, copper);
        assert_eq!(c.worst_at, at, "cycle {}", n + 1);
        assert!(close(c.worst * ELEMENT, worst, 1e-15), "cycle {}", n + 1);
    }
}

/// **Two names with one set of constants are one material**, as the `creep` key makes them.
///
/// The body is `cu_a` with `cu_b` over half of it, the two declared with the same numbers, and the
/// law and the life both name `cu_a`. The body cannot tell the two apart, so both halves creep;
/// read by name, the life would be the mean over half the work and half the volume, and nothing
/// would say a half was left out. It is every element, and the body's whole creep work.
#[test]
fn two_names_with_one_set_of_constants_are_one_material() {
    let duration = 20.0;
    let declared = r#"{ "density": 8960.0,
        "thermal": { "conductivity": 400.0, "specific_heat": 385.0, "expansion": 1.7e-05,
                     "emissivity": 0.1 },
        "mechanical": { "youngs_modulus": 1.17e11, "poisson_ratio": 0.34,
                        "yield_strength": 7.0e7 } }"#;
    let declared: serde_json::Value = serde_json::from_str(declared).expect("it parses");
    let scene = edited(bar("", COPPER_LIFE, duration), |v| {
        let mut a = declared.clone();
        a["name"] = "copper, one".into();
        let mut b = declared.clone();
        b["name"] = "copper, two".into();
        v["materials"] = serde_json::json!({ "cu_a": a, "cu_b": b });
        let s = &mut v["domains"][1];
        s["material"] = "cu_a".into();
        s["regions"] =
            serde_json::json!([{ "material": "cu_b", "from": [2, 0, 0], "to": [4, 2, 2] }]);
        s["creep"][0]["material"] = "cu_a".into();
        s["fatigue"]["material"] = "cu_a".into();
    });
    let mut world = World::build(scene).expect("it builds");
    let taken = run_taking(&mut world, duration);
    let f = &world.fatigue()[0];
    assert_eq!(f.elements, 16, "both names are one material to the body");
    assert_eq!(f.cycles.len(), 2);
    for (n, c) in f.cycles.iter().enumerate() {
        let (a, b) = (&taken[n], &taken[n + 1]);
        let (did, got) = (b.creep - a.creep, c.creep * 16.0 * ELEMENT);
        assert!(
            earned(got, did, a.creep, b.creep, 20),
            "cycle {}: {got:e} J against the body's {did:e} J",
            n + 1
        );
    }
}

/// **A cycle's end stepped over is no cycle read, and no life**, rather than two cycles' work read
/// as one.
///
/// `World::advance` takes whatever step it is handed. At 15 s a step the first advance passes the
/// end at 10 s and stops five seconds into the next cycle, so what it did is a cycle and a half;
/// at 20 s it lands on the end at 20 and has passed the one at 10, so it is two cycles' work. Read
/// as cycles, either would be a life a half or two thirds what it is. Each is every cycle reached
/// unread, a NaN, and no life. And on the scene's own step the same world reads every cycle.
#[test]
fn a_cycle_end_stepped_over_is_no_cycle_and_no_life() {
    let duration = 30.0;
    for step in [15.0, 20.0] {
        let mut world = World::build(bar("", COPPER_LIFE, duration)).expect("it builds");
        let mut t = 0.0;
        while t + step <= duration {
            world.advance(Time::from_si(step)).expect("it conserves");
            t += step;
        }
        let f = &world.fatigue()[0];
        let reached = (t / 10.0).floor() as usize;
        assert_eq!(
            f.cycles.len(),
            reached,
            "at {step} s a step: {:?}",
            f.cycles
        );
        assert!(
            f.cycles
                .iter()
                .all(|c| c.creep.is_nan() && c.plastic.is_nan()),
            "at {step} s a step every cycle reached is unread: {:?}",
            f.cycles
        );
        assert_eq!(f.life(), None, "at {step} s a step");
        let printed = format!("{f}");
        assert!(
            printed.contains("a cycle's end fell between two steps"),
            "{printed}"
        );
    }
    let mut world = World::build(bar("", COPPER_LIFE, duration)).expect("it builds");
    world.run().expect("it conserves");
    let f = &world.fatigue()[0];
    assert!(f.cycles.iter().all(|c| c.creep > 0.0) && f.life().is_some());
    assert!(format!("{f}").contains("a cycle of 10 s, syed-snagcu"));
}

/// **`verify` prints it**, every cycle and the life, under a heading of its own.
#[test]
fn verify_prints_every_cycle_and_the_life() {
    let scene = bar("", COPPER_LIFE, 20.0);
    let battery = verify(&scene, false).expect("the battery runs");
    let report = battery.render();
    assert!(report.contains("\nfatigue ("), "{report}");
    assert!(report.contains("cycle   2"), "{report}");
    assert!(
        report.contains("cycles from the last cycle's mean"),
        "{report}"
    );
}

/// **The frames say nothing of it**, so the readings a table takes its columns from are the same
/// with the key as without.
#[test]
fn the_key_adds_no_reading_to_a_frame() {
    let labels = |fatigue: &str| -> Vec<Vec<String>> {
        let mut world = World::build(bar("", fatigue, 20.0)).expect("it builds");
        world
            .run()
            .expect("it conserves")
            .iter()
            .map(|f| f.readings.iter().map(|r| r.label.clone()).collect())
            .collect()
    };
    assert_eq!(labels(COPPER_LIFE), labels(""));
}

/// Every way the key can be asked of something it cannot read is refused by name.
#[test]
fn a_life_that_could_not_be_read_is_refused_by_name() {
    let refused = |scene: Scene, says: &str| {
        let why = World::build(scene)
            .err()
            .unwrap_or_else(|| panic!("this should be refused: {says}"));
        assert!(
            why.contains("body/fatigue"),
            "the refusal names no key: {why}"
        );
        assert!(why.contains(says), "expected {says:?} in: {why}");
    };
    let cycle = |s: f64| {
        format!(
            r#", "fatigue": {{ "material": "copper", "law": "syed-snagcu", "cycle_s": {s:?} }}"#
        )
    };
    refused(
        bar(
            "",
            r#", "fatigue": { "material": "aluminium", "law": "syed-snagcu", "cycle_s": 10.0 }"#,
            30.0,
        ),
        "has no law in this body's `creep`",
    );
    for bad in [0.0, -10.0, f64::NAN, f64::INFINITY] {
        // JSON has no NaN or infinity, so those two are set on the scene a program would build.
        let mut scene = bar("", &cycle(10.0), 30.0);
        if let pantometry_world::DomainSpec::Structure {
            fatigue: Some(f), ..
        } = &mut scene.domains[1]
        {
            f.cycle_s = bad;
        }
        refused(scene, "a cycle is a positive number of seconds");
    }
    refused(
        bar("", &cycle(10.5), 30.0),
        "would be read at the step after it ends",
    );
    refused(bar("", COPPER_LIFE, 15.0), "completes 1 of them");
    // Within the slack of a step once and not twenty-nine times: 1 s plus a third of a 30 s run's
    // 3e-8 s slack lands, and its twenty-ninth end, the last the run completes, is nearly ten
    // slacks off.
    refused(bar("", &cycle(1.0 + 1e-8), 30.0), "drift off the steps");

    // A body that follows no block has no temperature to creep at. With no `creep` key either, so
    // the creep key's own refusal of that is not what answers.
    let scene = edited(bar("", COPPER_LIFE, 30.0), |v| {
        let structure = v["domains"][1].as_object_mut().expect("the structure");
        for key in ["follows", "reference_c", "creep"] {
            assert!(structure.remove(key).is_some(), "the scene has no {key}");
        }
    });
    refused(scene, "this body follows no block");

    // A law not named, and a key misspelled, are serde's to refuse, and it says what it expected.
    let text = serde_json::to_string(&bar("", COPPER_LIFE, 30.0)).expect("it writes");
    let e = serde_json::from_str::<Scene>(&text.replace("syed-snagcu", "syed"))
        .expect_err("an unknown law must not parse");
    assert!(e.to_string().contains("syed-snagcu"), "{e}");
    let e = serde_json::from_str::<Scene>(&text.replace("cycle_s", "period_s"))
        .expect_err("a misspelled key must not parse");
    assert!(e.to_string().contains("unknown field `period_s`"), "{e}");
}

/// The bar's `fatigue` with a joint for each `(name, from, to)`.
fn jointed(joints: &str) -> String {
    COPPER_LIFE.replace(
        r#""cycle_s": 10.0"#,
        &format!(r#""cycle_s": 10.0, "joints": [{joints}]"#),
    )
}

const TWO_HALVES: &str = r#"{ "name": "near", "from": [0, 0, 0], "to": [1, 2, 2] },
                            { "name": "far", "from": [1, 0, 0], "to": [4, 2, 2] }"#;

/// A bar heated at one end only, so that no two slices of it do the same work.
fn heated_at_one_end(fatigue: &str) -> Scene {
    edited(bar("", fatigue, 30.0), |v| {
        v["domains"][0]["dissipation"][0]["to"] = serde_json::json!([1, 2, 2]);
    })
}

/// **Each joint is read as a body of its own**: the works of its own elements, against the body's
/// per-element account, over its own volume; the worst of its own elements; and the law's life at
/// its own mean. The two are unequal, 4 elements and 12, and the bar is heated at one end, so the
/// mean of either is neither the other's nor the bar's.
///
/// **And together they are the bar**: the means weighted by their elements add up to the reading
/// with no joints, which is how a joint that dropped an element, or read one twice, shows.
#[test]
fn each_joint_reads_its_own_elements() {
    let mut world = World::build(heated_at_one_end(&jointed(TWO_HALVES))).expect("it builds");
    assert!(
        !world.notes().iter().any(|n| n.contains("fatigue")),
        "every element is in a joint: {:?}",
        world.notes()
    );
    let taken = run_taking(&mut world, 30.0);
    let read = world.fatigue();
    let names: Vec<_> = read.iter().map(|f| f.joint.as_deref()).collect();
    assert_eq!(names, [Some("near"), Some("far")]);
    assert_eq!([read[0].elements, read[1].elements], [4, 12]);
    for (f, slices) in read.iter().zip([0..1usize, 1..4]) {
        assert_eq!(f.cycles.len(), 3);
        for (n, c) in f.cycles.iter().enumerate() {
            let (a, b) = (&taken[n], &taken[n + 1]);
            let of = |t: &Taken| -> f64 {
                (0..16)
                    .filter(|e| slices.contains(&(e % CELLS[0])))
                    .map(|e| t.each[e])
                    .sum()
            };
            let (before, after) = (of(a), of(b));
            let got = c.creep * f.elements as f64 * ELEMENT;
            assert!(
                earned(got, after - before, before, after, 30),
                "{:?} cycle {}: {got:e} J against its elements' {:e} J",
                f.joint,
                n + 1,
                after - before
            );
            let (_, at) = most(a, b, |p| slices.contains(&p[0]));
            assert_eq!(c.worst_at, at, "{:?} cycle {}", f.joint, n + 1);
        }
        let life = f.life().expect("a life");
        assert!(close(life, syed(f.cycles[2].creep), 1e-12), "{f}");
    }
    let (near, far) = (read[0].cycles[2].creep, read[1].cycles[2].creep);
    assert!(
        (near - far).abs() > 0.01 * near.max(far),
        "the two joints do the same work, {near:e} and {far:e}, and could be read as one another"
    );

    let mut whole = World::build(heated_at_one_end(COPPER_LIFE)).expect("it builds");
    let _ = run_taking(&mut whole, 30.0);
    let whole = &whole.fatigue()[0];
    assert_eq!((whole.joint.as_deref(), whole.elements), (None, 16));
    for (n, c) in whole.cycles.iter().enumerate() {
        let parts = (4.0 * read[0].cycles[n].creep + 12.0 * read[1].cycles[n].creep) / 16.0;
        // The same sixteen differences added in two orders.
        assert!(
            close(parts, c.creep, 32.0 * f64::EPSILON),
            "cycle {}: {parts:e} from the joints and {:e} from the bar",
            n + 1,
            c.creep
        );
    }
    let printed = format!("{}", read[0]);
    assert!(printed.contains("body / near"), "{printed}");
}

/// **The sweep's finer scene reads the same joints**, the same boxes of twice the elements a side.
#[test]
fn a_refined_scene_reads_the_same_joints() {
    let finer = heated_at_one_end(&jointed(TWO_HALVES))
        .refined()
        .expect("it refines");
    let world = World::build(finer).expect("it builds");
    let read: Vec<_> = world
        .fatigue()
        .iter()
        .map(|f| (f.joint.clone().expect("a joint"), f.elements))
        .collect();
    assert_eq!(read, [("near".to_string(), 32), ("far".to_string(), 96)]);
}

/// **Elements in no joint are counted and said**, because a joint left out of the list is a joint
/// whose life nobody reads.
#[test]
fn elements_in_no_joint_are_said() {
    let world = World::build(heated_at_one_end(&jointed(
        r#"{ "name": "near", "from": [0, 0, 0], "to": [1, 2, 2] }"#,
    )))
    .expect("it builds");
    assert!(
        world
            .notes()
            .iter()
            .any(|n| n.contains("body/fatigue: 12 of the 16 elements")),
        "{:?}",
        world.notes()
    );
}

/// A joint that could not be read, or whose life could not be told from another's, is refused by
/// name. The bad one is second each time, so a check of the first alone passes nothing here.
#[test]
fn a_joint_that_cannot_be_read_is_refused() {
    let ok = r#"{ "name": "near", "from": [0, 0, 0], "to": [1, 2, 2] }"#;
    for (bad, says) in [
        (
            r#"{ "name": " ", "from": [1, 0, 0], "to": [4, 2, 2] }"#,
            "no name",
        ),
        (
            r#"{ "name": "near", "from": [1, 0, 0], "to": [4, 2, 2] }"#,
            "the name of joints[0] too",
        ),
        (
            r#"{ "name": "far", "from": [1, 0, 0], "to": [1, 2, 2] }"#,
            "at least one element",
        ),
        (
            r#"{ "name": "far", "from": [1, 0, 0], "to": [5, 2, 2] }"#,
            "stays inside the body's",
        ),
    ] {
        let why = World::build(heated_at_one_end(&jointed(&format!("{ok}, {bad}"))))
            .err()
            .unwrap_or_else(|| panic!("this should be refused: {bad}"));
        assert!(
            why.contains("body/fatigue/joints[1]") && why.contains(says),
            "expected {says:?} in: {why}"
        );
    }
    // The far half made of something else, which leaves the second joint no copper.
    let silicon = edited(heated_at_one_end(&jointed(TWO_HALVES)), |v| {
        v["domains"][1]["regions"] =
            serde_json::json!([{ "material": "silicon", "from": [1, 0, 0], "to": [4, 2, 2] }]);
    });
    let why = World::build(silicon).err().expect("no copper to read");
    assert!(
        why.contains("joints[1]") && why.contains("no volume"),
        "{why}"
    );
}
