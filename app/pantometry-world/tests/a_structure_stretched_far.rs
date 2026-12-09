//! A structure's `kinematics` and `formulation` keys: a body read as the neo-Hookean solid at any
//! stretch, each element's volume change its own or the element's mean.
//!
//! Checked on a rubber bar on three rollers, pulled or pressed along `x` by a dead load, against
//! the closed form of uniaxial stress in the compressible neo-Hookean solid the library
//! integrates — the form `pantometry-elastic`'s own free-bar test reaches by a held stretch, here
//! reached by a load, which is what a scene can state:
//!
//! ```text
//!   F = diag(a, t, t),  J = a t²
//!   σyy = 0:   μ(t² − 1) + λ ln J = 0                 t for a given a
//!   P₁₁ = μ(a − 1/a) + λ ln J / a = μ(a² − t²)/a      the load per drawn area, for that a
//! ```
//!
//! Both solved here by bisection, which is the closed form's own arithmetic and not a second solver
//! of the body: each finds the root of one scalar function this file writes out.

use pantometry_world::{Scene, World};

/// The rubber's constants, as the scene states them.
const E: f64 = 2.0e6;
const NU: f64 = 0.45;
/// The bar: elements along each axis and the side of one, in metres.
const CELLS: [usize; 3] = [3, 2, 2];
const CELL: f64 = 2e-3;
const FINITE: &str = r#", "kinematics": "finite""#;
const FINITE_MD: &str = r#", "kinematics": "finite", "formulation": "mean-dilatation""#;

/// The bar on rollers at its three low faces, pulled on its high `x` face by `pull_mpa` — pressed,
/// for a negative one — with `extra` keys after its held faces.
fn bar(pull_mpa: f64, extra: &str) -> Scene {
    let text = format!(
        r#"{{
  "title": "a rubber bar pulled far",
  "duration_s": 1.0,
  "frames": 1,
  "materials": {{
    "rubber": {{
      "name": "a soft rubber",
      "density": 1100.0,
      "mechanical": {{ "youngs_modulus": {E:?}, "poisson_ratio": {NU:?},
                       "yield_strength": 1.0e7 }}
    }}
  }},
  "domains": [
    {{ "kind": "structure", "name": "bar", "cells": {cells:?}, "cell_mm": {mm:?},
      "material": "rubber",
      "held": [{{ "face": "x-min", "as": "roller" }}, {{ "face": "y-min", "as": "roller" }},
               {{ "face": "z-min", "as": "roller" }}],
      "pressed": [{{ "face": "x-max", "mpa": {pressed:?} }}]{extra} }}
  ]
}}"#,
        cells = CELLS,
        mm = CELL * 1e3,
        pressed = -pull_mpa,
    );
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

fn body(world: &World) -> &pantometry::elastic::Block {
    world
        .simulation()
        .domain_as::<pantometry::elastic::Block>("bar")
        .expect("the bar is a block")
}

/// The far corner's place over where it was built, along each axis: the three diagonal entries
/// of a uniform `F`.
fn stretches(world: &World) -> [f64; 3] {
    let far = body(world)
        .displacement_at(CELLS[0], CELLS[1], CELLS[2])
        .to_si();
    [
        1.0 + far.x / (CELLS[0] as f64 * CELL),
        1.0 + far.y / (CELLS[1] as f64 * CELL),
        1.0 + far.z / (CELLS[2] as f64 * CELL),
    ]
}

fn lame() -> (f64, f64) {
    (
        E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU)),
        E / (2.0 * (1.0 + NU)),
    )
}

/// The root of `f` between `lo` and `hi`, where `f(lo)` and `f(hi)` differ in sign.
fn bisect(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let rising = f(hi) > f(lo);
    assert!(
        (f(lo) < 0.0) == rising && (f(hi) > 0.0) == rising,
        "no root between"
    );
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if (f(mid) > 0.0) == rising {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The side stretch at which a bar stretched `a` along its length carries nothing across it.
fn side(a: f64) -> f64 {
    let (lambda, mu) = lame();
    bisect(
        |t| mu * (t * t - 1.0) + lambda * (a * t * t).ln(),
        1e-6,
        10.0,
    )
}

/// The stretch `(a, t)` at which uniaxial stress carries `p` per drawn area, `p` positive pulling,
/// on the branch through `a = 1`.
fn uniaxial(p: f64) -> (f64, f64) {
    let (_, mu) = lame();
    let load = |a: f64| {
        let t = side(a);
        mu * (a * a - t * t) / a - p
    };
    let a = bisect(load, 1e-3, 1e3);
    (a, side(a))
}

/// `got` within `rel` of `want`, relative to `scale`, with every number in the message.
fn close(label: &str, got: f64, want: f64, scale: f64, rel: f64) {
    let off = (got - want).abs() / scale;
    println!("  {label}: {got:.12} against {want:.12}, off {off:.2e} of {scale:.3e}");
    assert!(
        off <= rel,
        "{label}: {got} against {want}, off {off:e}, past {rel:e}"
    );
}

/// **Pulled at half its modulus, the bar reaches the closed form's 1.78 of its length**, and the
/// key is what moved it there: without it the same file reads Hooke's `1 + P/E = 1.5`. Under
/// either formulation, which reads a uniform stretch alike.
///
/// The tolerance is the solve's. It stops at a relative residual of `1e-10`, and the stretch it is
/// then off by is that over the bar's stiffness at the stretch: measured, at most `1.03e-10` here
/// and `2.81e-10` in the test below, each of the strain it is read against. `1e-8` is 36 times the
/// larger.
#[test]
fn a_bar_pulled_far_is_the_neo_hookean_closed_form() {
    let pull = 0.5 * E;
    let (a, t) = uniaxial(pull);
    for extra in [FINITE, FINITE_MD] {
        let world = World::build(bar(pull * 1e-6, extra)).expect("the bar builds");
        let [x, y, z] = stretches(&world);
        close(&format!("{extra}: along"), x - 1.0, a - 1.0, a - 1.0, 1e-8);
        close(
            &format!("{extra}: across y"),
            y - 1.0,
            t - 1.0,
            1.0 - t,
            1e-8,
        );
        close(
            &format!("{extra}: across z"),
            z - 1.0,
            t - 1.0,
            1.0 - t,
            1e-8,
        );
    }
    // The same file without the key: Hooke's law, and the closed form's answer is not it.
    let small = World::build(bar(pull * 1e-6, "")).expect("the bar builds");
    let [x, y, _] = stretches(&small);
    close("small: along", x - 1.0, pull / E, pull / E, 1e-8);
    close(
        "small: across",
        y - 1.0,
        -NU * pull / E,
        NU * pull / E,
        1e-8,
    );
    assert!(
        a - 1.0 > 1.5 * (x - 1.0),
        "the finite bar, {a}, is not far from the small one, {x}"
    );
}

/// **A dead load pressing hard can be carried by the bar turned through its own supports.**
/// `pressed` on a finite body is a force per drawn area along the drawn normal, and it does not
/// turn with the face. At 1 MPa, half the modulus, the bar is shortened to the closed form's
/// compressed stretch. At 5 MPa it is found turned half a turn about `z` — the turn that keeps both
/// roller planes — and **stretched**, the same load now a pull: `F = diag(−a, −t, t)` with
/// `(a, t)` the closed form's at 5 MPa pulling. Both are equilibria of what was stated, and the
/// solve went the whole way at once rather than along the load, so nothing says which it finds.
/// This holds what it found, so that a change to which is a change somebody sees.
#[test]
fn a_dead_load_pressing_hard_is_carried_by_the_bar_turned_through_its_supports() {
    let pressed = 0.5 * E;
    let (a, t) = uniaxial(-pressed);
    assert!(a < 1.0 && t > 1.0, "the compressed branch: a {a}, t {t}");
    let world = World::build(bar(-pressed * 1e-6, FINITE)).expect("the bar builds");
    let [x, y, z] = stretches(&world);
    close("1 MPa: along", x - 1.0, a - 1.0, 1.0 - a, 1e-8);
    close("1 MPa: across y", y - 1.0, t - 1.0, t - 1.0, 1e-8);
    close("1 MPa: across z", z - 1.0, t - 1.0, t - 1.0, 1e-8);

    let pressed = 2.5 * E;
    let (a, t) = uniaxial(pressed);
    let world = World::build(bar(-pressed * 1e-6, FINITE)).expect("the bar builds");
    let [x, y, z] = stretches(&world);
    close("5 MPa: along, turned", x, -a, a, 1e-8);
    close("5 MPa: across y, turned", y, -t, t, 1e-8);
    close("5 MPa: across z", z, t, t, 1e-8);

    // **And it is read against its yield**, which a structure that followed no block never was:
    // the Cauchy stress along it is the load over the area it now has, `P/t²`, and the rubber is
    // stated to yield at 10 MPa. Uniform, so an element's mean is the closed form's.
    let read = world.past_yield();
    assert_eq!(read.len(), 1, "one structure read: {read:?}");
    close(
        "5 MPa: past yield",
        read[0].1,
        pressed / (t * t) / 1e7,
        1.0,
        1e-8,
    );
    assert!(read[0].1 > 3.0, "{read:?}");
}

/// **A finite structure runs, not only builds**: two windows advanced, the audit passing, the bar
/// where its build left it — the loads do not change, so a step re-solves a body already in
/// balance — and `verify` running its battery over it, the resolution sweep's doubled body
/// included.
#[test]
fn a_finite_structure_advances_and_verifies() {
    use pantometry::units::Time;
    let mut scene = bar(0.5 * E * 1e-6, FINITE_MD);
    scene.duration_s = 2.0;
    scene.frames = 2;
    let mut world = World::build(scene.clone()).expect("the bar builds");
    let built = stretches(&world);
    for _ in 0..2 {
        world
            .advance(Time::from_si(1.0))
            .expect("a window conserves");
    }
    let after = stretches(&world);
    for axis in 0..3 {
        close(
            &format!("advanced, axis {axis}"),
            after[axis],
            built[axis],
            1.0,
            1e-10,
        );
    }
    let battery = pantometry_world::verify::verify(&scene, false).expect("the battery runs");
    println!("{}", battery.render());
    assert!(
        matches!(
            battery.resolution,
            pantometry_world::verify::SweepOutcome::Ran(_)
        ),
        "the doubled finite bar was not compared"
    );
}

/// What a finite body cannot carry yet is refused by the key that gave it, and a finite body that
/// runs out of steps is not said to have met a limit.
#[test]
fn what_a_finite_body_cannot_carry_is_refused_by_its_key() {
    let refused = |scene: Scene| match World::build(scene) {
        Ok(_) => panic!("it built"),
        Err(why) => why.to_string(),
    };
    let plastic = refused(bar(
        0.1,
        r#", "kinematics": "finite", "plastic": [{ "material": "rubber", "hardening_mpa": 0.0 }]"#,
    ));
    println!("  {plastic}");
    assert!(
        plastic.contains("a yield strength (`plastic`)"),
        "plastic: {plastic}"
    );

    // `follows` needs a block to follow and a reference, so this one is written whole — and with
    // a creep law beside it, the refusal is still `follows`'s: creep needs it.
    let following = |creeps: bool| {
        let text = serde_json::to_string(&bar(0.1, FINITE)).expect("a scene serialises");
        let mut value: serde_json::Value = serde_json::from_str(&text).expect("and reads back");
        value["domains"][0]["follows"] = "warm".into();
        value["domains"][0]["reference_c"] = 20.0.into();
        if creeps {
            value["domains"][0]["creep"] = serde_json::json!([{ "material": "rubber",
                "rate_at_1_mpa_per_s": 1e-6, "exponent": 3.0, "activation_kj_per_mol": 50.0 }]);
        }
        let block = serde_json::json!({ "kind": "block", "name": "warm", "cells": CELLS,
            "cell_mm": CELL * 1e3, "initial_c": 20.0, "material": "aluminium" });
        value["domains"]
            .as_array_mut()
            .expect("domains")
            .insert(0, block);
        let scene: Scene = serde_json::from_value(value).expect("the scene with a block reads");
        refused(scene)
    };
    for creeps in [false, true] {
        let follows = following(creeps);
        println!("  {follows}");
        assert!(
            follows.contains("kinematics \"finite\" and follows \"warm\""),
            "follows, creeping {creeps}: {follows}"
        );
    }

    // Pulled at twenty-five times its modulus the bar runs out of steps; the words say whose.
    let budget = refused(bar(50.0, FINITE));
    println!("  {budget}");
    assert!(
        budget.contains("steps of dynamic relaxation") && !budget.contains("past what"),
        "budget: {budget}"
    );

    // A spelling the format does not have is refused when it is read, not taken as the default.
    let text = serde_json::to_string(&bar(0.1, "")).expect("serialises");
    let wrong = text.replace(
        r#""material":"rubber""#,
        r#""material":"rubber","kinematics":"large""#,
    );
    assert_ne!(wrong, text, "the edit applied");
    let why = serde_json::from_str::<Scene>(&wrong)
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(
        why.contains("large"),
        "\"large\" read, or refused for another reason: {why}"
    );
}

/// **Each key reaches the body it names**, in all four pairs. A uniform stretch reads alike under
/// either formulation, so the closed-form tests above cannot see whether `formulation` arrived;
/// the body's own answer can.
#[test]
fn each_key_reaches_the_body() {
    use pantometry::elastic::{Formulation, Kinematics};
    for (extra, kinematics, formulation) in [
        ("", Kinematics::Small, Formulation::Full),
        (FINITE, Kinematics::Finite, Formulation::Full),
        (
            r#", "formulation": "mean-dilatation""#,
            Kinematics::Small,
            Formulation::MeanDilatation,
        ),
        (FINITE_MD, Kinematics::Finite, Formulation::MeanDilatation),
    ] {
        let world = World::build(bar(0.1, extra)).expect("the bar builds");
        let b = body(&world);
        assert_eq!(
            (b.kinematics(), b.formulation()),
            (kinematics, formulation),
            "{extra:?}"
        );
    }
}

/// The keys survive a save, and a body that states neither saves as it did before them.
#[test]
fn the_keys_are_written_only_when_stated() {
    let plain = serde_json::to_string(&bar(0.1, "")).expect("serialises");
    assert!(
        !plain.contains("kinematics") && !plain.contains("formulation"),
        "{plain}"
    );
    let stated = serde_json::to_string(&bar(0.1, FINITE_MD)).expect("serialises");
    assert!(
        stated.contains(r#""kinematics":"finite""#)
            && stated.contains(r#""formulation":"mean-dilatation""#),
        "{stated}"
    );
    let again: Scene = serde_json::from_str(&stated).expect("reads back");
    let pantometry_world::DomainSpec::Structure {
        kinematics,
        formulation,
        ..
    } = &again.domains[0]
    else {
        panic!("the bar is a structure");
    };
    assert_eq!(*kinematics, pantometry_world::KinematicsSpec::Finite);
    assert_eq!(
        *formulation,
        pantometry_world::FormulationSpec::MeanDilatation
    );
}

/// The resolution sweep's doubled body is the same kind of body: a finite one stays finite.
#[test]
fn a_refined_body_keeps_its_keys() {
    let finer = bar(0.1, FINITE_MD)
        .refined()
        .expect("a lone structure refines");
    let text = serde_json::to_string(&finer).expect("serialises");
    assert!(
        text.contains(r#""kinematics":"finite""#)
            && text.contains(r#""formulation":"mean-dilatation""#)
            && text.contains(r#""cells":[6,4,4]"#),
        "{text}"
    );
    // And the body built from it is that body.
    let world = World::build(finer).expect("the finer bar builds");
    let b = body(&world);
    assert_eq!(b.elements(), (6, 4, 4));
    assert_eq!(
        (b.kinematics(), b.formulation()),
        (
            pantometry::elastic::Kinematics::Finite,
            pantometry::elastic::Formulation::MeanDilatation
        )
    );
}
