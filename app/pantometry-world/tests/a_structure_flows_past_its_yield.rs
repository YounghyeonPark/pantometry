//! A structure's `plastic` key: the materials of a body that flow past their yield strength.
//!
//! Checked on a copper bar held to its length while it cools 200 K from where it was assembled,
//! which has a closed form whether it flows or not: on rollers at both ends along `x` and free to
//! contract across, every element carries uniaxial stress, so its von Mises stress is `|σ|`, and
//! with a hardening `H` the return gives `|σ| = (σy + H·|ε|) / (1 + H/E)` for a held strain `ε`,
//! the plastic strain `|ε| − |σ|/E`, and the plastic work `σy·εp + H·εp²/2` a unit volume, all
//! from the catalogue's numbers and none of this pipeline.

use pantometry_world::{Scene, World};

/// The bar, with `plastic` as written and the block it follows `200 K` below its reference.
fn bar(plastic: &str, pressed: &str) -> Scene {
    let text = format!(
        r#"{{
  "title": "a bonded bar",
  "duration_s": 1.0,
  "frames": 1,
  "conservation_tolerance": 1e-6,
  "domains": [
    {{ "kind": "block", "name": "hot", "cells": [4, 2, 2], "cell_mm": 2.0,
      "initial_c": 20.0, "material": "copper" }},
    {{ "kind": "structure", "name": "body", "cells": [4, 2, 2], "cell_mm": 2.0,
      "material": "copper", "follows": "hot", "reference_c": 220.0,
      "held": [{{ "face": "x-min", "as": "roller" }}, {{ "face": "x-max", "as": "roller" }},
               {{ "face": "y-min", "as": "roller" }}, {{ "face": "z-min", "as": "roller" }}]{pressed}
      {plastic} }}
  ]
}}"#
    );
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

/// Copper's `E`, `σy` and the strain 200 K of cooling asks of it, from the catalogue.
fn copper() -> (f64, f64, f64) {
    let c = pantometry::core::Substance::copper();
    let m = c.mechanical.expect("copper is mechanical");
    let alpha = c.thermal.expect("copper expands").expansion.to_si();
    (
        m.youngs_modulus.to_si(),
        m.yield_strength.to_si(),
        alpha * 200.0,
    )
}

/// **A bar that flows carries its strength, and is read against the strength it reached.**
///
/// Without hardening, `|σ| = σy` in every element and the ratio `World::past_yield` reports is
/// one. With `H = E/100` the bar carries `4.5%` more than its *initial* strength — which is what
/// hardening is — and the ratio is still one, because it is read against `σy + H·εp`. Read against
/// `σy`, it said 1.045 and named a body doing exactly what it was told to.
///
/// # The bounds
///
/// The closed forms against the solve's: `World` solves to `1e-10`, and the plastic strain is the
/// held strain less the elastic one, so the displacement's error comes back in it and in the work.
/// Measured, the worst is the plastic work at `H = E/100`, `1.8e-10`; `1e-9` is five times that.
///
/// The ratio against rounding, because the return is taken at the very displacement accepted:
/// the solve's tolerance decides how near equilibrium the field is, not whether each point is on
/// its surface. Measured over one by `1.1e-15` and `1.3e-15`; `1e-12` is a thousand times that,
/// and a state one pass stale would show at the size of the last correction instead.
#[test]
fn a_bar_held_to_its_length_flows_at_the_strength_it_reached() {
    let (e, sy, strain) = copper();
    assert!(strain > 5.0 * sy / e, "the bar has to be well past yield");
    let volume = 8.0e-3 * 4.0e-3 * 4.0e-3;
    for h in [0.0, e / 100.0] {
        let world = World::build(bar(
            &format!(
                r#", "plastic": [{{ "material": "copper", "hardening_mpa": {} }}]"#,
                h / 1e6
            ),
            "",
        ))
        .expect("the bar builds");
        let body = world
            .simulation()
            .domain_as::<pantometry::elastic::Block>("body")
            .expect("the structure is a block");
        let carried = (sy + h * strain) / (1.0 + h / e);
        let plastic = strain - carried / e;
        let work = (sy * plastic + h * plastic * plastic / 2.0) * volume;
        let (nx, ny, nz) = body.elements();
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let vm = body
                        .stress_at(i, j, k)
                        .expect("in the block")
                        .von_mises()
                        .to_si();
                    assert!(
                        (vm / carried - 1.0).abs() <= 1e-9,
                        "H {h:e}: element {:?} carries {vm:.6e}, the closed form {carried:.6e}",
                        [i, j, k]
                    );
                }
            }
        }
        let peak = body.peak_plastic_strain().0;
        assert!(
            (peak / plastic - 1.0).abs() <= 1e-9,
            "H {h:e}: plastic strain {peak:.9e} against {plastic:.9e}"
        );
        let dissipated = body.plastic_work().to_si();
        assert!(
            (dissipated / work - 1.0).abs() <= 1e-9,
            "H {h:e}: plastic work {dissipated:.9e} J against {work:.9e} J"
        );
        let (which, ratio, _) = world
            .past_yield()
            .into_iter()
            .next()
            .expect("a structure with a yield strength is measured");
        println!(
            "  H {h:.3e}: carries {carried:.6e} Pa, {:.4}x the initial strength; past_yield \
             over one by {:e}; stress {:e}, plastic strain {:e}, work {:e} off",
            carried / sy,
            ratio - 1.0,
            (0..nx)
                .map(
                    |i| (body.stress_at(i, 0, 0).expect("in").von_mises().to_si() / carried - 1.0)
                        .abs()
                )
                .fold(0.0, f64::max),
            (peak / plastic - 1.0).abs(),
            (dissipated / work - 1.0).abs()
        );
        assert_eq!(which, "body");
        assert!(
            (ratio - 1.0).abs() <= 1e-12,
            "H {h:e}: a bar flowing at its strength reads {ratio:.15}x"
        );
    }
    // The same bar with no key is the linear one, past yield by the strain it was asked for. Its
    // stress is the displacement's, so the solve's `1e-10` is in it; `1e-8` is the line
    // `verify_battery` holds the same bar to.
    let linear = World::build(bar("", "")).expect("builds");
    let (_, ratio, _) = linear.past_yield().into_iter().next().expect("measured");
    assert!(
        (ratio / (e * strain / sy) - 1.0).abs() <= 1e-8,
        "linear, the bar reads {ratio} against E eps / sy = {}",
        e * strain / sy
    );

    // **And `verify` names the linear bar and not the hardened one**, whose every element sits on
    // the strength it reached — measured *over* one, by `1.3e-15`, so a line drawn at exactly one
    // would name it for a rounding.
    let finding = |plastic: &str| {
        pantometry_world::verify::verify(&bar(plastic, ""), false)
            .expect("it runs")
            .findings
            .into_iter()
            .find(|f| f.contains("comes back from"))
    };
    assert!(
        finding("").is_some(),
        "the linear bar past yield was not named"
    );
    let hardened = format!(
        r#", "plastic": [{{ "material": "copper", "hardening_mpa": {} }}]"#,
        e / 100.0 / 1e6
    );
    assert_eq!(
        finding(&hardened),
        None,
        "a bar flowing at its strength was named"
    );
}

/// **A load past what a body can carry has no answer, and the build says whose.** A dead load
/// with no hardening past `σy` cannot be balanced by any stress the material allows; the solve
/// runs out of passes, and that used to be ignored — the last field stayed, shaped like an answer.
/// Half the load builds, so the refusal is the load and not the key.
#[test]
fn a_load_a_flowing_body_cannot_carry_is_refused_by_name() {
    let (_, sy, _) = copper();
    let pushed = |mpa: f64| {
        let mut s = bar(
            r#", "plastic": [{ "material": "copper", "hardening_mpa": 0.0 }]"#,
            &format!(r#", "pressed": [{{ "face": "x-max", "mpa": {mpa} }}]"#),
        );
        // Free along x at the pressed end, so the load is a dead one rather than a held length.
        // The block's temperature is the reference's, so nothing but the load strains it.
        for d in &mut s.domains {
            if let pantometry_world::DomainSpec::Structure {
                held, reference_c, ..
            } = d
            {
                held.retain(|h| h.face != pantometry_world::FaceSpec::XMax);
                *reference_c = Some(20.0);
            }
        }
        World::build(s)
    };
    pushed(0.5 * sy / 1e6).expect("half its strength is carried");
    let refused = match pushed(1.5 * sy / 1e6) {
        Ok(_) => panic!("a load past the limit built"),
        Err(why) => why,
    };
    println!("  refused: {refused}");
    // By its site, which `Violation` prints first, and by the words only this refusal uses: the
    // block's own step refuses an unconverged solve too, as "equilibrium residual", and "body"
    // alone is in the sentence itself.
    assert!(
        refused.starts_with("at body: equilibrium not reached in "),
        "the refusal names the structure and what it could not reach: {refused}"
    );
}

/// **A body hardening unevenly, through several solves, stays inside the strength it reached.**
/// The bar above is uniform and is solved once. Clamped at one end and heated from where it was
/// assembled instead, the clamp holds the face's expansion and the flow gathers at it, unevenly
/// inside each element — the points' plastic strains differ by 72% in one — and each of four
/// frames solves from the strength the last one left.
///
/// # What this cannot tell apart
///
/// An element is read against `σy + H·mean(εp)` of its points, because that is what convexity
/// bounds its stress by. Read against its **least** point instead — not a bound — it would still
/// pass here: measured, the worst is 0.958 that way, against 0.948 by the mean. An element's mean
/// stress sits well inside its points' surfaces wherever they differ by a load, so this holds only
/// that hardening carried across solves does not push an element over.
///
/// What does tell the two apart, measured by sabotage, is the hardened *uniform* bar above: its
/// points differ by the solve's own error, so read against the least it is over one by `1.7e-12`,
/// past that test's `1e-12`. A margin of under two, from rounding rather than from a load — the
/// mean is held by the argument first, and by that only narrowly.
#[test]
fn a_bar_flowing_unevenly_is_read_against_the_mean_strength_of_its_points() {
    let (e, sy, _) = copper();
    let h = e / 100.0;
    let text = format!(
        r#"{{
  "title": "a clamped bar",
  "duration_s": 1.0,
  "frames": 4,
  "conservation_tolerance": 1e-6,
  "domains": [
    {{ "kind": "block", "name": "hot", "cells": [4, 2, 2], "cell_mm": 2.0,
      "initial_c": 20.0, "material": "copper",
      "dissipation": [{{ "watts": 50.0, "from": [0, 0, 0], "to": [4, 2, 2] }}] }},
    {{ "kind": "structure", "name": "body", "cells": [4, 2, 2], "cell_mm": 2.0,
      "material": "copper", "follows": "hot", "reference_c": 20.0,
      "held": [{{ "face": "x-min", "as": "clamp" }}],
      "plastic": [{{ "material": "copper", "hardening_mpa": {} }}] }}
  ]
}}"#,
        h / 1e6
    );
    let mut world = World::build(serde_json::from_str(&text).expect("parses")).expect("builds");
    world.run().expect("it runs");
    let body = world
        .simulation()
        .domain_as::<pantometry::elastic::Block>("body")
        .expect("a block");
    // The premise, read here and not taken on trust: inside some element the points' plastic
    // strains differ by a lot. What the least point would read is printed, for the doc above.
    let (nx, ny, nz) = body.elements();
    let (mut spread, mut against_least) = (0.0f64, 0.0f64);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let points = body.plastic_at(i, j, k).expect("in the block");
                let most = points.iter().map(|p| p.equivalent).fold(0.0, f64::max);
                let least = points
                    .iter()
                    .map(|p| p.equivalent)
                    .fold(f64::INFINITY, f64::min);
                if most > 0.0 {
                    spread = spread.max((most - least) / most);
                }
                let vm = body.stress_at(i, j, k).expect("in").von_mises().to_si();
                against_least = against_least.max(vm / (sy + h * least));
            }
        }
    }
    let (_, ratio, at) = world.past_yield().into_iter().next().expect("measured");
    println!(
        "  spread {spread:.3}, against the least point {against_least:.6}; past_yield \
         {ratio:.15} at {at:?}"
    );
    assert!(
        spread > 0.5,
        "the flow is not uneven inside any element: {spread}"
    );
    // Flowing, and read near its strength rather than far inside it: a gross guard against a
    // strength read too high, not a precision claim — the gap below one is the stress varying
    // inside an element, a mesh effect.
    assert!(
        ratio <= 1.0 + 1e-12 && ratio > 0.9,
        "an unevenly hardened element reads {ratio:.15}x the mean strength of its points"
    );
}

/// **A structure refined with its block still flows.** `verify`'s resolution sweep doubles a
/// structure field by field; one that dropped the key would compare a linear body at the finer
/// grid against a flowing one at the shipped grid, and call the difference discretisation.
#[test]
fn a_refined_structure_still_flows() {
    let s = bar(
        r#", "plastic": [{ "material": "copper", "hardening_mpa": 0.0 }]"#,
        "",
    );
    let fine = s.refined().expect("a structure refines with its block");
    let kept: Vec<_> = fine
        .domains
        .iter()
        .filter_map(|d| match d {
            pantometry_world::DomainSpec::Structure { plastic, .. } => Some(plastic.clone()),
            _ => None,
        })
        .collect();
    assert_eq!(
        kept,
        [vec![pantometry_world::PlasticSpec {
            material: "copper".into(),
            hardening_mpa: 0.0
        }]],
        "a refined structure dropped its plastic key"
    );
}

/// **Each wrong entry is refused by what is wrong with it**, and the bad entry second in its list,
/// so a check that looked only at the first would pass it.
#[test]
fn a_plastic_entry_that_cannot_flow_is_refused() {
    let first = r#"{ "material": "copper", "hardening_mpa": 0.0 }"#;
    let refused = |second: &str| {
        let text = serde_json::to_string(&bar("", "")).expect("serialises");
        let mut value: serde_json::Value = serde_json::from_str(&text).expect("parses");
        value["domains"][1]["plastic"] =
            serde_json::from_str(&format!("[{first}, {second}]")).expect("the list parses");
        match serde_json::from_value::<Scene>(value) {
            Err(e) => e.to_string(),
            Ok(scene) => match World::build(scene) {
                Ok(_) => panic!("{second} built"),
                Err(why) => why,
            },
        }
    };
    for (second, wanted) in [
        (
            r#"{ "material": "aluminium", "hardening_mpa": 0.0 }"#,
            &[
                "body/plastic[1]",
                "not a material this body is made of",
                "\"copper\"",
            ][..],
        ),
        (
            r#"{ "material": "water", "hardening_mpa": 0.0 }"#,
            &["body/plastic[1]", "states no yield strength"][..],
        ),
        (
            r#"{ "material": "copper", "hardening_mpa": -1.0 }"#,
            &["body/plastic[1]", "hardening_mpa is -1"][..],
        ),
        (
            r#"{ "material": "copper", "hardening": 0.0 }"#,
            &["unknown field", "hardening"][..],
        ),
    ] {
        let why = refused(second);
        println!("  {second}: {why}");
        for w in wanted {
            assert!(why.contains(w), "{second}: wanted {w:?} in: {why}");
        }
    }
}
