//! The material library: names a scene may use without declaring them, each number with its source.
//!
//! What is held here is the library's promise, not its physics. The physics of a substance is the
//! same whether a scene declared it or named it, and the scenes that use these four are checked
//! against their closed forms in `tests/scene.rs`. The promise is three things: a name means one
//! substance in every file, every number in it says where it came from, and nothing about how a
//! scene gets a material changes what the material is.

use pantometry::prelude::Substance;
use pantometry_world::{from_library, library_entry, Palette, LIBRARY, MATERIALS};
use std::collections::BTreeMap;

/// Every number in a JSON value, by its dotted path.
fn numbers(v: &serde_json::Value, at: &str, out: &mut Vec<String>) {
    match v {
        serde_json::Value::Object(map) => {
            for (k, x) in map {
                let path = if at.is_empty() {
                    k.clone()
                } else {
                    format!("{at}.{k}")
                };
                numbers(x, &path, out);
            }
        }
        serde_json::Value::Number(_) => out.push(at.to_string()),
        _ => {}
    }
}

/// **Every number in every entry has a source, and every source is for a number there.**
///
/// Read from the substance as it serialises, not from the file's text, so a number the type holds
/// and the file spelled some other way is still asked for. Both directions, because a source left
/// behind by a removed number is a citation for something the library no longer says.
#[test]
fn every_number_in_the_library_says_where_it_came_from() {
    for name in LIBRARY {
        let entry =
            library_entry(name).unwrap_or_else(|| panic!("{name:?} is listed and not held"));
        let value = serde_json::to_value(&entry.substance).expect("a substance serialises");
        let mut paths = Vec::new();
        numbers(&value, "", &mut paths);
        assert!(paths.len() >= 2, "{name}: {paths:?} is not a material");
        for path in &paths {
            let source = entry.sources.get(path).map(|s| s.trim()).unwrap_or("");
            assert!(
                source.len() >= 20,
                "{name}: {path} has no source worth the name: {source:?}"
            );
        }
        for path in entry.sources.keys() {
            assert!(
                paths.contains(path),
                "{name}: a source for {path}, which the substance does not have"
            );
        }
    }
}

/// **Every entry is a substance [`Substance::check`] accepts, and none is a catalogue name.**
///
/// A library entry is resolved before a scene's declarations and after the catalogue, and the order
/// is harmless only because no name is in two of them: a library `copper` would never be reached and
/// nothing would say so.
#[test]
fn every_entry_is_a_substance_and_no_name_is_in_two_places() {
    for name in LIBRARY {
        let substance = from_library(name).expect("held");
        substance
            .check()
            .unwrap_or_else(|e| panic!("{name} is not a substance: {e}"));
        assert!(
            Substance::from_name(name).is_none(),
            "{name} is in the catalogue too, which would answer first"
        );
    }
    let mut sorted = LIBRARY.to_vec();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted, LIBRARY.to_vec(), "listed once each and in order");
    assert!(from_library("unobtainium").is_none());
    assert!(
        from_library("copper").is_none(),
        "the catalogue's names are the catalogue's"
    );

    let mut both: Vec<&str> = Substance::CATALOGUE.to_vec();
    both.extend(LIBRARY);
    assert_eq!(
        MATERIALS.to_vec(),
        both,
        "the catalogue's names and then the library's"
    );
}

/// **A scene naming a library material gets that entry, and is told of the library when it guesses
/// wrong.**
///
/// Through [`Palette`], which is where every material name in a scene goes, so this is the
/// resolution a block, a part, a shape and a composite's part all get.
#[test]
fn a_scene_names_a_library_material_and_gets_its_entry() {
    let mut palette = Palette::new(&BTreeMap::new()).expect("no declarations");
    for name in LIBRARY {
        let got = palette.get("domains[0]", name).expect("resolves");
        assert_eq!(Some(got), from_library(name), "{name}");
    }
    assert!(
        palette.unused().is_empty(),
        "a library name is not a declaration"
    );

    let error = palette
        .get("domains[0]", "silicone")
        .expect_err("not a material");
    for name in LIBRARY {
        assert!(
            error.contains(&format!("{name:?}")),
            "the list of what would have worked leaves out {name:?}: {error}"
        );
    }
}

/// **The library is the files in `materials/`, both ways.**
///
/// A file there and not in [`LIBRARY`] is a material nothing can name; a name in [`LIBRARY`] with no
/// file there does not compile, which is why only the first direction needs a test. The text half
/// holds each name to its own file: cargo rebuilds when an included file changes, so it is not
/// about staleness, and what it catches is an arm of the `include_str!` match pointing at another
/// name's file — which parses, checks and has every source it needs.
#[cfg(not(target_family = "wasm"))]
#[test]
fn the_library_is_the_files_in_its_directory() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("materials");
    let mut files: Vec<String> = std::fs::read_dir(&dir)
        .unwrap_or_else(|e| panic!("{}: {e}", dir.display()))
        .map(|f| {
            f.expect("an entry")
                .file_name()
                .into_string()
                .expect("utf-8")
        })
        .collect();
    files.sort_unstable();
    let named: Vec<String> = LIBRARY.iter().map(|n| format!("{n}.json")).collect();
    assert_eq!(
        files, named,
        "materials/ holds what LIBRARY names, and nothing else"
    );
    for name in LIBRARY {
        let text = std::fs::read_to_string(dir.join(format!("{name}.json"))).expect("reads");
        assert_eq!(
            Some(text.as_str()),
            pantometry_world::library::library_text(name),
            "{name}: the compiled-in text is not the file's"
        );
    }
}

/// Every number in the library, typed a second time from its source in the source's own units and
/// converted here. `(name, path, as the source gives it, to SI)`.
const TRANSCRIBED: [(&str, &str, f64, f64); 35] = [
    ("alumina", "density", 3.70, 1e3),                    // g/cm³
    ("alumina", "thermal.conductivity", 24.0, 1.0),       // W/m/K
    ("alumina", "thermal.specific_heat", 0.78, 1e3),      // J/g/K
    ("alumina", "thermal.expansion", 7.2, 1e-6),          // ×10⁻⁶/K
    ("alumina", "thermal.emissivity", 0.90, 1.0),         //
    ("alumina", "mechanical.youngs_modulus", 320.0, 1e9), // GPa
    ("alumina", "mechanical.poisson_ratio", 0.23, 1.0),   //
    ("alumina", "mechanical.yield_strength", 350.0, 1e6), // MPa, flexural
    ("octadecane", "density", 867.9, 1.0),                // kg/m³
    ("octadecane", "thermal.conductivity", 0.334, 1.0),   // W/m/K
    ("octadecane", "thermal.specific_heat", 1.892, 1e3),  // J/g/K at 298.15 K
    ("octadecane", "thermal.expansion", 9.9, 1e-5),       // linear, a third of the volumetric
    ("octadecane", "thermal.emissivity", 0.9, 1.0),       // assumed
    ("octadecane", "fusion.melting_point", 301.13, 1.0),  // K
    ("octadecane", "fusion.latent_heat", 236.98, 1e3),    // J/g
    ("octadecane", "fusion.liquid.conductivity", 0.152, 1.0),
    ("octadecane", "fusion.liquid.specific_heat", 2.23, 1e3),
    ("octadecane", "fusion.liquid.expansion", 2.89, 1e-4),
    ("octadecane", "fusion.liquid.emissivity", 0.9, 1.0),
    ("sac305", "density", 7.40, 1e3), // specific gravity
    ("sac305", "thermal.conductivity", 61.0, 1.0), // W/m/K
    ("sac305", "thermal.specific_heat", 0.232, 1e3), // J/g/K
    ("sac305", "thermal.expansion", 21.9, 1e-6), // µm/m/°C
    ("sac305", "thermal.emissivity", 0.04, 1.0), // unoxidised tin
    ("sac305", "mechanical.youngs_modulus", 50.7, 1e9), // GPa
    ("sac305", "mechanical.poisson_ratio", 0.35, 1.0), //
    ("sac305", "mechanical.yield_strength", 22.0, 1e6), // MPa
    ("silicon", "density", 2329.0, 1.0), // kg/m³
    ("silicon", "thermal.conductivity", 148.0, 1.0), // W/m/K at 300 K
    ("silicon", "thermal.specific_heat", 0.712, 1e3), // J/g/K
    ("silicon", "thermal.expansion", 2.6, 1e-6), // ×10⁻⁶/K
    ("silicon", "thermal.emissivity", 0.67, 1.0), //
    ("silicon", "mechanical.youngs_modulus", 130.0, 1e9), // GPa, along <100>
    ("silicon", "mechanical.poisson_ratio", 0.28, 1.0), //
    ("silicon", "mechanical.yield_strength", 329.0, 1e6), // MPa, die strength
];

/// **The library says what its sources say**, every number against a second typing of it.
///
/// The scenes that use these materials read their closed forms' inputs from the library, so a
/// number mistyped in a file — a factor of ten, a dropped digit — would move a scene and its
/// expectation together and nothing there would see it; the test above asks only that a source
/// is named. This table is the one place the sources' numbers are typed beside the files', each
/// in the source's own units, and both ways: every number held, and nothing held that is not here.
/// The conversion is one product, so the bound is a rounding of each.
#[test]
fn the_library_says_what_its_sources_say() {
    let mut held = Vec::new();
    for name in LIBRARY {
        let entry = library_entry(name).expect("held");
        let value = serde_json::to_value(&entry.substance).expect("a substance serialises");
        let mut paths = Vec::new();
        numbers(&value, "", &mut paths);
        for path in paths {
            let got = path
                .split('.')
                .fold(&value, |v, k| &v[k])
                .as_f64()
                .expect("a number");
            held.push((name, path, got));
        }
    }
    for (name, path, got) in &held {
        let row = TRANSCRIBED
            .iter()
            .find(|r| r.0 == *name && r.1 == path)
            .unwrap_or_else(|| {
                panic!("{name}: {path} = {got} is in the library and not transcribed")
            });
        let want = row.2 * row.3;
        assert!(
            (got - want).abs() <= 2.0 * f64::EPSILON * want.abs(),
            "{name}: {path} is {got} where its source says {want}"
        );
    }
    for (name, path, ..) in TRANSCRIBED {
        assert!(
            held.iter().any(|h| h.0 == name && h.1 == path),
            "{name}: {path} is transcribed and not in the library"
        );
    }
}
