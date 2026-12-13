//! A structure's fields in a frame: its displacement along each axis, its von Mises stress, and its
//! plastic and creep strain where a material of it can flow or creep, each a panel of its own after
//! every panel the kernel captured.
//!
//! What a field *is* is `pantometry-elastic`'s to check, and `the_fields_a_block_holds.rs` checks it
//! against closed forms. What is checked here is the wiring a frame adds: that each panel is the
//! body's own numbers at the place the sampler put them, under the structure's pose, at the
//! structure's resolution, and present exactly when the body has that field to show.
//!
//! The bar is heated over half its length, so no two elements along it carry the same stress and a
//! panel that read the wrong element, or one element for all of them, cannot match.

use pantometry::core::Lattice;
use pantometry::scene::{Frame, Panel, PanelData};
use pantometry::units::Time;
use pantometry_world::{Scene, World};

/// Copper's elements, 2 mm each and `8 × 4 × 4 mm` in all.
const CELLS: [usize; 3] = [4, 2, 2];
const CELL: f64 = 2e-3;

/// A copper bar held to its length along `x` while its first half warms, bonded stress-free at
/// 20 °C, with `keys` written after the holds.
fn bar(keys: &str) -> Scene {
    let text = format!(
        r#"{{
  "title": "a bar that shows its fields",
  "duration_s": 4.0,
  "frames": 4,
  "conservation_tolerance": 1e-6,
  "domains": [
    {{ "kind": "block", "name": "hot", "cells": [4, 2, 2], "cell_mm": 2.0,
      "initial_c": 20.0, "material": "copper",
      "dissipation": [{{ "watts": 40.0, "from": [0, 0, 0], "to": [2, 2, 2] }}] }},
    {{ "kind": "structure", "name": "body", "cells": [4, 2, 2], "cell_mm": 2.0,
      "material": "copper", "follows": "hot", "reference_c": 20.0,
      "held": [{{ "face": "x-min", "as": "clamp" }}, {{ "face": "x-max", "as": "roller" }}]
      {keys} }}
  ],
  "poses": {{ "body": {{ "at_m": [0.005, -0.003, 0.001],
                         "turn": {{ "axis": [0.0, 0.0, 1.0], "degrees": 30.0 }} }} }}
}}"#
    );
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

const PLASTIC: &str = r#", "plastic": [{ "material": "copper", "hardening_mpa": 1000.0 }]"#;
const CREEP: &str = r#", "creep": [{ "material": "copper", "rate_at_1_mpa_per_s": 1e-9,
    "exponent": 3.0, "activation_kj_per_mol": 20.0 }]"#;

fn panel<'a>(frame: &'a Frame, name: &str) -> Option<&'a Panel> {
    frame.panels.iter().find(|p| p.name == name)
}

/// A field panel's grid, extent, lattice and values.
fn grid(p: &Panel) -> ((usize, usize, usize), [f64; 6], Lattice, &[f64]) {
    match &p.data {
        PanelData::Field {
            nx,
            ny,
            nz,
            extent_m,
            lattice,
            values,
        } => ((*nx, *ny, *nz), *extent_m, *lattice, values),
        other => panic!("{} is not a field: {other:?}", p.name),
    }
}

/// Run `keys`' bar and check every structure panel of its last frame against the body. Returns the
/// names of the panels the structure added, in order.
fn check(keys: &str) -> Vec<String> {
    let mut world = World::build(bar(keys)).expect("the bar builds");
    for _ in 0..4 {
        world.advance(Time::from_si(1.0)).expect("a window");
    }
    let frame = world.capture();
    let body = world
        .simulation()
        .domain_as::<pantometry::elastic::Block>("body")
        .expect("the structure is a block");

    // The body's own panel, `|u|`, is where the kernel put it, and the fields come after every
    // panel it captured.
    let own = frame
        .panels
        .iter()
        .position(|p| p.name == "body")
        .expect("the structure's own panel");
    let added: Vec<String> = frame.panels[own + 1..]
        .iter()
        .map(|p| p.name.clone())
        .collect();
    // Moved and turned, or every panel's place would be the identity and agree with it by default.
    assert!(!frame.panels[own].place.is_here(), "the body is posed");
    let (nodes, node_box, _, _) = grid(&frame.panels[own]);
    let size = [
        CELLS[0] as f64 * CELL,
        CELLS[1] as f64 * CELL,
        CELLS[2] as f64 * CELL,
    ];

    // Displacements: at the nodes, on the structure's own extent, the solve's own numbers. Not to
    // the bit: a node's position is the extent times `i/(n − 1)` divided back by the cell, which
    // can land an ulp off the node and blend in that much of its neighbour.
    let mut largest = 0.0f64;
    for (a, axis) in ["x", "y", "z"].iter().enumerate() {
        let p = panel(&frame, &format!("body - displacement {axis}")).expect("a displacement");
        assert_eq!(p.place, frame.panels[own].place, "posed where the body is");
        assert_eq!(p.unit, "m");
        let (n, extent, lattice, values) = grid(p);
        assert_eq!((n, extent, lattice), (nodes, node_box, Lattice::Nodal));
        for k in 0..n.2 {
            for j in 0..n.1 {
                for i in 0..n.0 {
                    let want = body.displacement_at(i, j, k).to_si()[a];
                    let got = values[i + n.0 * (j + n.1 * k)];
                    largest = largest.max(want.abs());
                    assert!(
                        (got - want).abs() <= 1e-12 * want.abs().max(1e-12),
                        "u{axis} at node ({i},{j},{k}): {got:e} against {want:e}"
                    );
                }
            }
        }
    }
    assert!(largest > 1e-9, "the bar has to move: {largest:e} m");

    // Every added panel is another field of the body, and the body's own is not: a picture draws
    // the body and offers these as its colours, rather than drawing them over it.
    assert_eq!(
        frame.panels[own].of, None,
        "the body's own panel stands alone"
    );
    for p in &frame.panels[own + 1..] {
        assert_eq!(
            p.of.as_deref(),
            Some("body"),
            "{} is another field of body",
            p.name
        );
    }

    // Element fields: one sample per element, at its centre, that element's own value to the bit.
    type OwnValue = fn(&pantometry::elastic::Block, [usize; 3]) -> f64;
    let element_fields: [(&str, &str, OwnValue); 3] = [
        ("von Mises", "Pa", |b, [i, j, k]| {
            b.stress_at(i, j, k)
                .expect("an element")
                .von_mises()
                .to_si()
        }),
        ("plastic strain", "", |b, [i, j, k]| {
            b.plastic_at(i, j, k)
                .expect("an element")
                .iter()
                .map(|p| p.equivalent)
                .sum::<f64>()
                / 8.0
        }),
        ("creep strain", "", |b, [i, j, k]| {
            b.creep_at(i, j, k)
                .expect("an element")
                .iter()
                .map(|p| p.equivalent)
                .sum::<f64>()
                / 8.0
        }),
    ];
    for (label, unit, own_value) in element_fields {
        let Some(p) = panel(&frame, &format!("body - {label}")) else {
            continue;
        };
        assert_eq!(
            p.place, frame.panels[own].place,
            "{label}: posed where the body is"
        );
        assert_eq!(p.unit, unit, "{label}");
        let (n, extent, lattice, values) = grid(p);
        assert_eq!(
            (n, extent, lattice),
            (
                (CELLS[0], CELLS[1], CELLS[2]),
                [0.0, 0.0, 0.0, size[0], size[1], size[2]],
                Lattice::Centred
            ),
            "{label}: one sample per element"
        );
        let mut seen = Vec::new();
        for k in 0..CELLS[2] {
            for j in 0..CELLS[1] {
                for i in 0..CELLS[0] {
                    let want = own_value(body, [i, j, k]);
                    let got = values[i + CELLS[0] * (j + CELLS[1] * k)];
                    assert_eq!(got.to_bits(), want.to_bits(), "{label} in ({i},{j},{k})");
                    seen.push(got.to_bits());
                }
            }
        }
        // Along the bar the elements differ, or a panel that read one element for all of them
        // would pass.
        seen.sort_unstable();
        seen.dedup();
        assert!(seen.len() > 1, "{label}: every element alike");
    }
    added
}

/// **A structure that can neither flow nor creep shows its displacement and its stress**, and no
/// strain it cannot have: a column of zeros would read as *did not flow* where the truth is
/// *cannot*.
#[test]
fn an_elastic_structure_shows_its_displacement_and_its_stress() {
    assert_eq!(
        check(""),
        [
            "body - displacement x",
            "body - displacement y",
            "body - displacement z",
            "body - von Mises",
        ]
    );
}

/// **A structure whose material flows shows its plastic strain, and one whose material creeps
/// shows its creep strain** — each where it is, which a peak among the readings cannot.
#[test]
fn a_structure_that_flows_or_creeps_shows_where() {
    let displacements_and_stress = [
        "body - displacement x",
        "body - displacement y",
        "body - displacement z",
        "body - von Mises",
    ];
    let with = |extra: &[&str]| {
        displacements_and_stress
            .iter()
            .chain(extra)
            .map(|s| s.to_string())
            .collect::<Vec<_>>()
    };
    assert_eq!(check(PLASTIC), with(&["body - plastic strain"]));
    assert_eq!(check(CREEP), with(&["body - creep strain"]));
    assert_eq!(
        check(&format!("{PLASTIC}{CREEP}")),
        with(&["body - plastic strain", "body - creep strain"])
    );
}
