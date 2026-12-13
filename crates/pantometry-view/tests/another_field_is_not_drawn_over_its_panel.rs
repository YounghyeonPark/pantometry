//! **A panel that is another field of one is left out of a picture and kept in a file of numbers.**
//!
//! A structure has a displacement, a stress and a strain at once, on the same cells, and a frame
//! carries each as a panel; the stress and the strain say [`Panel::of`] the structure. Drawn as
//! panels of their own they are the same solid three times in one place, which in a glTF or a USD
//! stage is coincident surfaces fighting for the same pixels — the last one written on top, under
//! the name of the first. So the two picture formats leave them out and say so, and VTK and the
//! JSON run, which carry numbers, keep every one.
//!
//! The picture with the other fields in the frame has to be **the picture without them, byte for
//! byte**: anything less and a writer that drew them anyway, or drew them in place of the panel,
//! would pass.

use pantometry_scene::{Frame, Lattice, Panel, PanelData, Placed};
use pantometry_view::{gltf, to_json, usda, vtk};

/// A 2x2x2 field on one box, named `name` and another field of `of`.
fn field(name: &str, of: Option<&str>, unit: &'static str, first: f64) -> Panel {
    Panel {
        name: name.into(),
        unit,
        place: Placed {
            at_m: [0.01, 0.0, 0.0],
            turn: [0.0, 0.0, 0.0, 1.0],
        },
        of: of.map(str::to_string),
        data: PanelData::Field {
            nx: 2,
            ny: 2,
            nz: 2,
            extent_m: [0.0, 0.0, 0.0, 0.004, 0.002, 0.002],
            lattice: Lattice::Nodal,
            values: (0..8).map(|i| first + i as f64).collect(),
        },
    }
}

fn frame(panels: Vec<Panel>) -> Frame {
    Frame {
        time_s: 1.0,
        panels,
        readings: Vec::new(),
    }
}

/// The structure alone, and the structure with its stress and its strain.
fn alone_and_with() -> (Frame, Frame) {
    let body = || field("body", None, "m", 0.0);
    (
        frame(vec![body()]),
        frame(vec![
            body(),
            field("body - von Mises", Some("body"), "Pa", 1e6),
            field("body - creep strain", Some("body"), "", 0.5),
        ]),
    )
}

/// **glTF draws the structure and not its other fields, and names each one it left out.**
#[test]
fn a_gltf_draws_the_panel_and_names_the_fields_it_left_out() {
    let (alone, with) = alone_and_with();
    let (a, w) = (gltf("a body", &alone), gltf("a body", &with));
    assert_eq!(w.document, a.document, "the other fields changed the glTF");
    assert_eq!(w.skipped.len(), a.skipped.len() + 2, "{:?}", w.skipped);
    for name in ["body - von Mises", "body - creep strain"] {
        assert!(
            w.skipped
                .iter()
                .any(|s| s.starts_with(name) && s.contains("another field of body")),
            "{name} left out without saying so: {:?}",
            w.skipped
        );
    }
}

/// **USD stages the structure and not its other fields, and names each one it left out.**
#[test]
fn a_usd_stage_holds_the_panel_and_names_the_fields_it_left_out() {
    let (alone, with) = alone_and_with();
    let (a, w) = (usda("a body", &[alone]), usda("a body", &[with]));
    assert_eq!(w.document, a.document, "the other fields changed the stage");
    assert_eq!(w.skipped.len(), a.skipped.len() + 2, "{:?}", w.skipped);
    for name in ["body - von Mises", "body - creep strain"] {
        assert!(
            w.skipped
                .iter()
                .any(|s| s.starts_with(name) && s.contains("another field of body")),
            "{name} left out without saying so: {:?}",
            w.skipped
        );
    }
}

/// **VTK keeps every field**, because a `.vtm` is numbers a person colours in ParaView rather
/// than a picture drawn here — as arrays of the structure's own dataset, since they are on its
/// image. `vtk_is_vtk` holds where each array's values land.
#[test]
fn vtk_keeps_every_field() {
    let (_, with) = alone_and_with();
    let written = vtk(&with, "run");
    let files: Vec<&str> = written.datasets.iter().map(|d| d.file.as_str()).collect();
    assert_eq!(written.datasets.len(), 1, "{files:?}");
    assert!(written.index.contains("name=\"body\""), "{}", written.index);
    for name in ["body [m]", "body - von Mises [Pa]", "body - creep strain"] {
        assert!(
            written.datasets[0]
                .document
                .contains(&format!("Name=\"{name}\"")),
            "the dataset holds no {name}"
        );
    }
    assert!(written.skipped.is_empty(), "{:?}", written.skipped);
    assert!(written.notes.is_empty(), "{:?}", written.notes);
}

/// **The JSON run says which panel each field belongs to**, and only where it belongs to one: a
/// panel that stands for its domain writes no `of`, so a run with none keeps its panels' bytes.
#[test]
fn a_json_run_names_the_panel_each_field_is_of() {
    let (alone, with) = alone_and_with();
    let a = to_json("a body", &[alone]);
    assert!(!a.contains("\"of\""), "a panel with no `of` wrote one");
    let w = to_json("a body", &[with]);
    assert_eq!(w.matches("\"of\": \"body\"").count(), 2, "{w}");
    assert!(w.contains("\"name\": \"body - von Mises\""));
}
