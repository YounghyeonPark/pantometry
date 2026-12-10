//! A structure's `crack` key: a crack on a symmetry plane of the body, read by its energy release
//! rate and grown by Griffith's criterion against a stated toughness.
//!
//! Checked on a bond line of epoxy cooled from its cure: half of a layer `2h` thick between two
//! rigid adherends, clamped at `z = h`, the mid-plane `z = 0` the crack's face, a flaw at the
//! `x = 0` edge. Held across its width by rollers, so it is a strip in plane strain. Ahead of a long
//! crack the layer is held at no strain and carries `σ = (3λ + 2μ)·α·ΔT` every way; behind it the
//! layer is free across its thickness, `σzz = 0`, and the energy between the two, over both halves,
//! is the energy release rate a long crack reaches — Rice's strip, opened by a shrinkage rather than
//! a grip:
//!
//! ```text
//!   G_ss = h σ² / (λ + 2μ)
//! ```
//!
//! A long crack in a long bond reads it, to the decay of the two ends' effect. A flaw a couple of
//! thicknesses long reads less, and so does a front near the far edge, where the layer is free to
//! shrink along its length; measured on this grid, 0.904 of `G_ss` at two depths from the mouth,
//! 0.992 at most, 0.73 one depth from a free end.

use pantometry::core::Domain;
use pantometry_world::{Scene, World};

/// The epoxy's constants, as the scene states them.
const E: f64 = 3.0e9;
const NU: f64 = 0.35;
const ALPHA: f64 = 3.0e-5;
/// The cure and the room: the layer is stress-free at the first and sits at the second.
const CURE_C: f64 = 120.0;
const ROOM_C: f64 = 20.0;
/// The half layer: elements along `x` and through `z`, the side of one in millimetres, and the
/// flaw's length in elements.
const LENGTH: usize = 48;
const DEPTH: usize = 4;
const CELL_MM: f64 = 0.125;
const FLAW: usize = 8;

/// The steady-state energy release rate of the half layer `DEPTH` cells of `cell_mm` thick, cooled
/// by `cooled` kelvin from its cure, J/m².
fn steady_of(cell_mm: f64, cooled: f64) -> f64 {
    let lambda = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU));
    let mu = E / (2.0 * (1.0 + NU));
    let sigma = (3.0 * lambda + 2.0 * mu) * ALPHA * cooled;
    let h = DEPTH as f64 * cell_mm * 1e-3;
    h * sigma * sigma / (lambda + 2.0 * mu)
}

/// The bond line of this file, cooled to the room.
fn steady() -> f64 {
    steady_of(CELL_MM, CURE_C - ROOM_C)
}

/// A bond line, as a scene states it.
struct Bond<'a> {
    /// Elements along `x`.
    length: usize,
    /// The side of one, millimetres.
    cell_mm: f64,
    /// Where the block starts, °C.
    start_c: f64,
    /// Keys after the block's material: its `cooling`, if it has any.
    block: &'a str,
    /// Held entries after the three every bond has: `""` leaves the far end free.
    far: &'a str,
    /// Keys after the structure's last: its `crack`, and anything else.
    crack: &'a str,
    /// How long it runs and in how many frames.
    run: (f64, usize),
}

impl Default for Bond<'_> {
    fn default() -> Self {
        Bond {
            length: LENGTH,
            cell_mm: CELL_MM,
            start_c: ROOM_C,
            block: "",
            far: "",
            crack: "",
            run: (1.0, 1),
        }
    }
}

impl Bond<'_> {
    fn text(&self) -> String {
        let Bond {
            length,
            cell_mm,
            start_c,
            block,
            far,
            crack,
            run: (duration, frames),
        } = self;
        format!(
            r#"{{
  "title": "a bond line cooled from its cure",
  "duration_s": {duration:?},
  "frames": {frames},
  "materials": {{
    "epoxy": {{
      "name": "an epoxy",
      "density": 1200.0,
      "thermal": {{ "conductivity": 0.2, "specific_heat": 1100.0, "expansion": {ALPHA:?},
                    "emissivity": 0.9 }},
      "mechanical": {{ "youngs_modulus": {E:?}, "poisson_ratio": {NU:?},
                       "yield_strength": 8.0e7 }}
    }}
  }},
  "domains": [
    {{ "kind": "block", "name": "heat", "cells": {cells:?}, "cell_mm": {cell_mm:?},
      "initial_c": {start_c:?}, "material": "epoxy"{block} }},
    {{ "kind": "structure", "name": "bond", "cells": {cells:?}, "cell_mm": {cell_mm:?},
      "material": "epoxy",
      "held": [{{ "face": "y-min", "as": "roller" }}, {{ "face": "y-max", "as": "roller" }},
               {{ "face": "z-max", "as": "clamp" }}{far}],
      "follows": "heat", "reference_c": {CURE_C:?}{crack} }}
  ]
}}"#,
            cells = [*length, 1, DEPTH],
        )
    }

    fn scene(&self) -> Scene {
        let text = self.text();
        serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
    }

    fn build(&self) -> Result<World, String> {
        World::build(self.scene())
    }
}

/// A `crack` key on the mid-plane from the `x = 0` edge, `cells` of `cell_mm` long, with
/// `toughness` in J/m² or none.
fn key(cells: f64, cell_mm: f64, toughness: Option<f64>) -> String {
    let gc = toughness.map_or(String::new(), |t| {
        format!(r#", "toughness_j_per_m2": {t:?}"#)
    });
    format!(
        r#", "crack": {{ "face": "z-min", "toward": "x", "length_mm": {:?}{gc} }}"#,
        cells * cell_mm
    )
}

/// This file's flaw, with `toughness` the share of `G_ss` it grows against, or none.
fn flaw(toughness: Option<f64>) -> String {
    key(FLAW as f64, CELL_MM, toughness.map(|t| t * steady()))
}

fn body(world: &World) -> &pantometry::elastic::Block {
    world
        .simulation()
        .domain_as::<pantometry::elastic::Block>("bond")
        .expect("the bond is a block")
}

fn read(world: &World, label: &str) -> f64 {
    let readings = body(world).readings();
    readings
        .iter()
        .find(|r| r.label == label)
        .map(|r| r.value)
        .unwrap_or_else(|| panic!("{label} in {readings:?}"))
}

fn cells(world: &World, cell_mm: f64) -> f64 {
    read(world, "crack length") / (cell_mm * 1e-3)
}

/// `body` cracked `length` cells along its mid-plane and solved: its `G`.
fn g_at(body: &pantometry::elastic::Block, length: usize) -> f64 {
    let mut b = body.clone();
    assert!(b.crack(
        pantometry::elastic::Face::ZLow,
        pantometry::elastic::Axis::X,
        length
    ));
    assert!(b.solve(1e-10), "{:?}", b.refusal());
    b.energy_release_rate().expect("a G").to_si()
}

#[test]
fn a_long_crack_in_a_long_bond_reads_the_closed_form() {
    // Twenty depths of layer either side of the front: the mouth's effect and the far end's decay
    // by an e-fold every 1.2 depths or so, measured, so `G` is `G_ss` to the rounding of the solve.
    // At twelve depths either side it read 6.1e-5 short, which a tolerance of 1e-5 refuses.
    let far = r#", { "face": "x-max", "as": "roller" }"#;
    let crack = key(80.0, CELL_MM, None);
    let world = Bond {
        length: 160,
        far,
        crack: &crack,
        ..Bond::default()
    }
    .build()
    .expect("a long bond builds");
    let g = read(&world, "energy release rate");
    let gss = steady();
    println!("a long crack: G/G_ss = {:.9}", g / gss);
    assert!(
        (g / gss - 1.0).abs() < 1e-5,
        "a long crack in a long bond read {g:e} J/m² where G_ss is {gss:e}"
    );
}

#[test]
fn a_crack_with_no_toughness_or_above_it_is_read_and_stays() {
    let gss = steady();
    let world = World::build(bond(&flaw(None))).expect("the flaw builds");
    let g = read(&world, "energy release rate");
    println!("G at the flaw {g:.6e} J/m², G_ss {gss:.6e}, {:.4}", g / gss);
    assert_eq!(
        Some(g),
        body(&world).energy_release_rate().map(|g| g.to_si()),
        "the reading is the body's"
    );
    // A plausibility band and no more: `a_long_crack_in_a_long_bond_reads_the_closed_form` holds
    // the scale. The flaw is two depths long, where the layer behind it has nearly come free.
    assert!(
        g > 0.5 * gss && g < gss,
        "G {g:e} at a flaw two depths long, against G_ss {gss:e}"
    );
    assert_eq!(
        cells(&world, CELL_MM),
        FLAW as f64,
        "a crack with no toughness grew"
    );
    assert_eq!(read(&world, "fracture work"), 0.0);

    let world = World::build(bond(&flaw(Some(1.5)))).expect("a tough bond builds");
    assert_eq!(
        cells(&world, CELL_MM),
        FLAW as f64,
        "a crack below its toughness grew"
    );
    assert_eq!(read(&world, "fracture work"), 0.0);
    assert_eq!(
        read(&world, "energy release rate"),
        g,
        "the same flaw read differently"
    );
}

/// This file's bond, with `crack` its structure's last keys.
fn bond(crack: &str) -> Scene {
    Bond {
        crack,
        ..Bond::default()
    }
    .scene()
}

#[test]
fn past_its_toughness_a_crack_runs_and_arrests_where_griffith_says() {
    let gss = steady();
    let gc = 0.85 * gss;
    let before = World::build(bond(&flaw(None))).expect("the flaw builds");
    let g0 = read(&before, "energy release rate");
    assert!(
        g0 >= gc,
        "the flaw must start past its toughness: {g0:e} < {gc:e}"
    );
    let mut world = World::build(bond(&flaw(Some(0.85)))).expect("the bond builds");
    let front = cells(&world, CELL_MM) as usize;
    println!(
        "arrested at {front} of {LENGTH} cells, G {:.4} of G_ss",
        read(&world, "energy release rate") / gss
    );
    assert!(front > FLAW, "past its toughness and did not grow: {front}");
    assert!(
        front < LENGTH - 1,
        "the front stopped at the last node it may stand at, {front}: that is a run through"
    );

    // Griffith's criterion, at the node the front stopped on and the one before it: the first
    // node where `G < G_c`, read on the body itself and on a copy cracked a cell shorter. That
    // fixes the arrest against `G`; what fixes `G` is the closed form above.
    let g = read(&world, "energy release rate");
    assert!(g < gc, "arrested at G {g:e} >= G_c {gc:e}");
    let back = g_at(body(&world), front - 1);
    assert!(
        back >= gc,
        "a cell before the front, G {back:e} < G_c {gc:e}: it should have stopped there"
    );

    // What the growth released is the energy a toughness turned into crack: over each cell the
    // `G` the front read as it left it, times the cell's area, half of it this half's. Crack
    // closure reads that `G` from the field before the cell goes and the release is the field
    // after it, a difference first order in the cell — 1.2% to 4.6% a cell on the library's
    // double cantilever beam at eight cells through an arm to two. Here the sum measured 5.5e-4
    // off, and is held to 2%, the beam's at four. It is not the strain energy lost, which is the
    // same arithmetic as the booking.
    let width = CELL_MM * 1e-3;
    let dx = CELL_MM * 1e-3;
    let predicted: f64 = (FLAW..front)
        .map(|a| 0.5 * g_at(body(&before), a) * dx * width)
        .sum();
    let released = read(&world, "fracture work");
    println!(
        "released {released:.6e} J over {} cells; Σ G·Δa·b/2 {predicted:.6e} J ({:+.2e})",
        front - FLAW,
        released / predicted - 1.0
    );
    assert!(
        (released - predicted).abs() <= 0.02 * predicted,
        "released {released:e} J where the G the front read over its cells says {predicted:e}"
    );

    // And the books: no load did work, so what was released is what the body lost, and the work
    // put in did not move. Counting the stress-free strain as a load, which `strain_energy`
    // already subtracts, would book three times it; the tolerance is the sum's rounding.
    let lost = body(&before).strain_energy().to_si() - body(&world).strain_energy().to_si();
    assert!(
        (released - lost).abs() <= 1e-10 * lost,
        "released {released:e} J where the body lost {lost:e} J"
    );
    assert_eq!(
        read(&world, "work in"),
        read(&before, "work in"),
        "growth moved the work put in"
    );

    // A window on: the temperature has not moved, so neither does the crack.
    world
        .advance(pantometry::units::Time::from_si(1.0))
        .expect("a window on an arrested crack");
    assert_eq!(cells(&world, CELL_MM) as usize, front);
    assert_eq!(read(&world, "fracture work"), released);
}

#[test]
fn a_crack_grows_in_the_window_that_cools_it_far_enough() {
    // The bond starts at its cure, stress-free, and its adherend side is cooled to the room: its
    // `G` is nothing at the build and rises as it cools, so the crack waits for the window in
    // which it reaches the toughness, and then goes on as the bond cools on. Eight tenths of
    // `G_ss`, which the cooled flaw passes at 0.90.
    let gc = 0.8 * steady();
    let crack = key(FLAW as f64, CELL_MM, Some(gc));
    let cooling = format!(
        r#", "cooling": [{{ "face": "z-max", "ambient_c": {ROOM_C:?},
             "convection_w_per_m2_k": 1.0e5, "area_cm2": {:?} }}]"#,
        LENGTH as f64 * CELL_MM * CELL_MM * 1e-2
    );
    let mut world = Bond {
        start_c: CURE_C,
        block: &cooling,
        crack: &crack,
        run: (4.0, 16),
        ..Bond::default()
    }
    .build()
    .expect("a bond at its cure builds");
    assert_eq!(
        read(&world, "energy release rate"),
        0.0,
        "a bond at its cure"
    );
    assert_eq!(cells(&world, CELL_MM), FLAW as f64);
    // The length at the build, then after each window.
    let mut lengths = vec![FLAW];
    for _ in 0..16 {
        world
            .advance(pantometry::units::Time::from_si(0.25))
            .expect("a window of cooling");
        lengths.push(cells(&world, CELL_MM) as usize);
        let g = read(&world, "energy release rate");
        assert!(
            g < gc,
            "a window ended at G {g:e} >= G_c {gc:e}: it did not grow"
        );
    }
    println!("crack length by window: {lengths:?}");
    let grew = lengths.windows(2).filter(|w| w[1] > w[0]).count();
    assert!(
        grew >= 2,
        "the crack grew in {grew} windows as the bond cooled: {lengths:?}"
    );
    assert!(read(&world, "fracture work") > 0.0);
}

#[test]
fn a_crack_that_runs_through_the_body_stops_the_run_by_name() {
    // The far end on a roller is the middle of a joint twice as long, where the layer is held as
    // it is ahead of the crack: `G` falls as the front nears it, to 0.88 of `G_ss` a cell short,
    // and a toughness of half stops it nowhere.
    let roller = r#", { "face": "x-max", "as": "roller" }"#;
    let crack = flaw(Some(0.5));
    let built = Bond {
        far: roller,
        crack: &crack,
        ..Bond::default()
    }
    .build();
    let Err(why) = built else {
        panic!("a crack through the joint built");
    };
    println!("{why}");
    assert!(why.contains("crack run through the body"), "{why}");
    // The length it reached, the last node a front may stand at: a cell short of the far end.
    let reached: f64 = why
        .rsplit_once('(')
        .and_then(|(_, n)| n.strip_suffix(')'))
        .and_then(|n| n.parse().ok())
        .unwrap_or_else(|| panic!("no length in {why}"));
    let last = (LENGTH - 1) as f64 * CELL_MM * 1e-3;
    assert!(
        (reached - last).abs() <= 1e-12 * last,
        "a run through reached {reached} m, where the last node is at {last} m"
    );
}

#[test]
fn a_crack_pushed_shut_stops_the_run_by_name() {
    // Heated past its cure rather than cooled, the layer swells and the free face behind the
    // front goes into the plane: read as an open crack, the same `G` the cooled one reads.
    for toughness in [None, Some(0.5)] {
        let crack = flaw(toughness);
        let built = Bond {
            start_c: CURE_C + (CURE_C - ROOM_C),
            crack: &crack,
            ..Bond::default()
        }
        .build();
        let Err(why) = built else {
            panic!("a heated bond built, with toughness {toughness:?}");
        };
        assert!(why.contains("crack shut"), "{toughness:?}: {why}");
    }
}

#[test]
fn a_crack_is_refused_what_it_cannot_be() {
    let refused = |far: &str, crack: &str, says: &str| {
        let built = Bond {
            far,
            crack,
            ..Bond::default()
        }
        .build();
        let Err(why) = built else {
            panic!("{far} {crack} built");
        };
        assert!(why.contains(says), "{far} {crack}: {why}");
    };
    let at = |face: &str, toward: &str, mm: f64, more: &str| {
        format!(
            r#", "crack": {{ "face": "{face}", "toward": "{toward}", "length_mm": {mm:?}{more} }}"#
        )
    };
    let flaw_mm = FLAW as f64 * CELL_MM;
    for how in ["roller", "clamp"] {
        refused(
            &format!(r#", {{ "face": "z-min", "as": "{how}" }}"#),
            &flaw(None),
            &format!("z-min is also held, as a {how}"),
        );
    }
    // A clamp where the crack's face meets another: at the mouth, and at a side.
    refused(
        r#", { "face": "x-min", "as": "clamp" }"#,
        &flaw(None),
        "x-min is clamped, and it meets the crack's face at its mouth",
    );
    refused(
        r#", { "face": "y-max", "as": "clamp" }"#,
        &flaw(None),
        "y-max is clamped, and it meets the crack's face at a side its front ends at",
    );
    refused("", &at("z-min", "z", flaw_mm, ""), "z is the face's normal");
    refused("", &at("z-min", "x", 0.0, ""), "length_mm must be positive");
    refused(
        "",
        &at("z-min", "x", -flaw_mm, ""),
        "length_mm must be positive",
    );
    for cells in [1.5, 0.5, FLAW as f64 + 1e-6] {
        refused(
            "",
            &at("z-min", "x", cells * CELL_MM, ""),
            "a whole number of cells",
        );
    }
    refused(
        "",
        &at("z-min", "x", LENGTH as f64 * CELL_MM, ""),
        "far edge along x, 48 cells away",
    );
    for t in ["0.0", "-1.0"] {
        refused(
            "",
            &at(
                "z-min",
                "x",
                flaw_mm,
                &format!(r#", "toughness_j_per_m2": {t}"#),
            ),
            "toughness_j_per_m2 must be positive",
        );
    }
    // A key spelled wrong is refused as the file is read, before anything is built.
    let misspelled = at("z-min", "x", flaw_mm, r#", "toughnes": 1.0"#);
    let text = Bond {
        crack: &misspelled,
        ..Bond::default()
    }
    .text();
    let why = serde_json::from_str::<Scene>(&text)
        .expect_err("a misspelled toughness read")
        .to_string();
    assert!(why.contains("unknown field `toughnes`"), "{why}");
    // What a body carries that `G` cannot be read beside, each by its key.
    refused(
        "",
        &format!(
            r#"{}, "plastic": [{{ "material": "epoxy", "hardening_mpa": 0.0 }}]"#,
            flaw(None)
        ),
        "a body with `plastic`",
    );
    refused(
        "",
        &format!(
            r#"{}, "creep": [{{ "material": "epoxy", "rate_at_1_mpa_per_s": 1e-9,
                 "exponent": 3.0, "activation_kj_per_mol": 50.0 }}]"#,
            flaw(None)
        ),
        "a body with `creep`",
    );
    refused(
        "",
        &format!(r#"{}, "kinematics": "finite""#, flaw(None)),
        "a body with kinematics \"finite\"",
    );
}

#[test]
fn a_crack_is_built_where_it_is_meant() {
    // The far end clamped, which the front never reaches, builds.
    let crack = flaw(None);
    Bond {
        far: r#", { "face": "x-max", "as": "clamp" }"#,
        crack: &crack,
        ..Bond::default()
    }
    .build()
    .expect("a bond clamped at its far end");
    // A length that is a whole number of cells only to rounding: 0.3 mm over 0.1 mm is
    // 2.9999999999999996, and is the three cells it means.
    assert_eq!(
        0.3_f64 / 0.1,
        2.9999999999999996,
        "the rounding this case is for"
    );
    let crack = r#", "crack": { "face": "z-min", "toward": "x", "length_mm": 0.3 }"#;
    let world = Bond {
        cell_mm: 0.1,
        crack,
        ..Bond::default()
    }
    .build()
    .expect("a 0.3 mm crack on 0.1 mm cells");
    assert_eq!(read(&world, "crack length"), 3.0 * 0.1e-3);
}

#[test]
fn a_crack_is_kept_through_the_file_and_the_finer_grid() {
    let scene = bond(&flaw(Some(0.85)));
    let text = serde_json::to_string(&scene).expect("a scene writes");
    let again: Scene = serde_json::from_str(&text).expect("and reads");
    assert_eq!(
        serde_json::to_string(&again).expect("a scene writes"),
        text,
        "the crack did not survive the file"
    );
    assert!(text.contains(r#""toughness_j_per_m2""#), "{text}");
    assert!(
        !serde_json::to_string(&bond("")).unwrap().contains("crack"),
        "a whole body wrote a crack key"
    );

    // The finer grid `verify` builds has the same crack, in millimetres.
    let finer = bond(&flaw(None)).refined().expect("the bond refines");
    let world = World::build(finer).expect("the finer bond builds");
    assert_eq!(
        read(&world, "crack length"),
        FLAW as f64 * CELL_MM * 1e-3,
        "the finer grid's crack"
    );
    let coarse = World::build(bond(&flaw(None))).expect("the flaw builds");
    let (fine, coarse) = (
        read(&world, "energy release rate"),
        read(&coarse, "energy release rate"),
    );
    // Measured 7.5e-4 apart. A crack the finer grid had read in cells, twice as long or half,
    // would stand at four depths or one, where this layer reads 0.98 of `G_ss` or 0.69 against
    // the flaw's 0.90: 8% and 24% off, which a hundredth tells from the grid's own error.
    println!("G at the flaw: {coarse:.6e} coarse, {fine:.6e} fine");
    assert!(
        (fine - coarse).abs() < 0.01 * coarse,
        "the same flaw at half the cell read {fine:e} against {coarse:e}"
    );

    // And grows against the same toughness: the finer bond's crack runs and arrests too.
    let finer = bond(&flaw(Some(0.85))).refined().expect("the bond refines");
    let world = World::build(finer).expect("the finer bond builds");
    let reached = read(&world, "crack length");
    println!("the finer bond arrested at {reached:e} m");
    assert!(
        reached > FLAW as f64 * CELL_MM * 1e-3,
        "the finer grid's crack did not grow against the toughness the coarse one grew against"
    );
    assert!(read(&world, "energy release rate") < 0.85 * steady());
}
