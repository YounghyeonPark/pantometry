//! `Scene::references` against the builder that resolves the same names.
//!
//! The table in `src/references.rs` is written by hand, and a hand-written list of which keys are
//! names goes wrong the day a key is added. So it is held against the one authority on what is a
//! name: the builder's refusal. Every string in every shipped scene is replaced with a word nothing
//! defines and the scene built. A refusal that quotes the word means the builder looked it up.
//!
//! # Not under `wasm32`
//!
//! It reads the scenes directory and the parts beside it.

#![cfg(not(target_family = "wasm"))]

use pantometry_world::{Beside, Scene, World};
use std::collections::BTreeSet;
use std::path::PathBuf;

/// A word no scene defines.
const PROBE: &str = "pantometry-references-probe";

/// Strings the builder looks up that do not refer to another entry of the scene, by their key:
/// a `name` or `label` *defines* a name, and the builder's refusal quotes the probe in the list of
/// what is defined; `material` is the catalogue the editor already offers; `stl` and `pdb` name
/// files and `ccd` a dictionary entry.
const NOT_REFERENCES: &[&str] = &["name", "label", "material", "stl", "pdb", "ccd"];

/// Every shipped scene: its path and its JSON.
fn shipped() -> Vec<(PathBuf, serde_json::Value)> {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("scenes");
    let mut paths: Vec<PathBuf> = std::fs::read_dir(&dir)
        .expect("the scenes directory reads")
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|x| x == "json"))
        .collect();
    paths.sort();
    assert!(paths.len() >= 39, "only {} scenes", paths.len());
    paths
        .into_iter()
        .map(|p| {
            let text = std::fs::read_to_string(&p).expect("a scene reads");
            let json = serde_json::from_str(&text).expect("a scene is JSON");
            (p, json)
        })
        .collect()
}

/// Every string leaf under `value`, as (pointer, key).
fn strings(value: &serde_json::Value, pointer: &str, key: &str, out: &mut Vec<(String, String)>) {
    match value {
        serde_json::Value::String(_) => out.push((pointer.to_string(), key.to_string())),
        serde_json::Value::Array(items) => {
            for (i, x) in items.iter().enumerate() {
                strings(x, &format!("{pointer}/{i}"), key, out);
            }
        }
        serde_json::Value::Object(members) => {
            for (k, x) in members {
                let seg = k.replace('~', "~0").replace('/', "~1");
                strings(x, &format!("{pointer}/{seg}"), k, out);
            }
        }
        _ => {}
    }
}

/// `json` with the string at `pointer` replaced by `word`, as a scene, if it still parses.
fn with(json: &serde_json::Value, pointer: &str, word: &str) -> Option<Scene> {
    let mut changed = json.clone();
    *changed
        .pointer_mut(pointer)
        .expect("the pointer is in the scene") = serde_json::Value::String(word.to_string());
    serde_json::from_value(changed).ok()
}

/// **Every string the builder looks up as another entry's name has a menu, and every menu is on
/// a string the builder looks up.** In both directions, over every shipped scene.
#[test]
fn every_name_the_builder_looks_up_is_offered() {
    let mut unlisted = Vec::new();
    let mut not_names = Vec::new();
    let mut checked = 0;
    for (path, json) in shipped() {
        let scene: Scene = serde_json::from_value(json.clone()).expect("a shipped scene parses");
        let listed: BTreeSet<String> = scene.references().into_iter().map(|r| r.pointer).collect();
        let mut leaves = Vec::new();
        strings(&json, "", "", &mut leaves);
        let mut looked_up = BTreeSet::new();
        for (pointer, key) in leaves {
            if key == "title" {
                continue;
            }
            // A word the format does not parse is an enum's, and `editor_core::form` asks serde
            // for those; it never reaches the builder.
            let Some(probed) = with(&json, &pointer, PROBE) else {
                continue;
            };
            let Err(refusal) = World::build_with(probed, &Beside::of(&path)) else {
                continue;
            };
            if !refusal.contains(PROBE) {
                continue;
            }
            looked_up.insert(pointer.clone());
            if !listed.contains(&pointer) && !NOT_REFERENCES.contains(&key.as_str()) {
                unlisted.push(format!("{}: {pointer}: {refusal}", path.display()));
            }
        }
        for pointer in &listed {
            checked += 1;
            if !looked_up.contains(pointer) {
                not_names.push(format!("{}: {pointer}", path.display()));
            }
        }
    }
    assert!(
        unlisted.is_empty(),
        "the builder looks these up by name and `Scene::references` offers no menu:\n{}",
        unlisted.join("\n")
    );
    assert!(
        not_names.is_empty(),
        "`Scene::references` offers a menu on strings the builder never looks up:\n{}",
        not_names.join("\n")
    );
    // Measured: the shipped scenes state this many references. Zero would pass the two checks
    // above over nothing.
    assert_eq!(checked, REFERENCES_IN_SHIPPED_SCENES, "references checked");
}

/// How many references the shipped scenes state, counted by the test above.
const REFERENCES_IN_SHIPPED_SCENES: usize = 39;

/// **What a shipped scene says is among what it is offered.** Every shipped scene builds, so
/// every reference in one resolves; a menu that left its own value out would be a rule narrower
/// than the builder's.
#[test]
fn what_a_scene_says_is_offered() {
    for (path, json) in shipped() {
        let scene: Scene = serde_json::from_value(json.clone()).expect("a shipped scene parses");
        for r in scene.references() {
            let now = json
                .pointer(&r.pointer)
                .and_then(|v| v.as_str())
                .unwrap_or_else(|| panic!("{}: {} is not a string", path.display(), r.pointer));
            assert!(
                r.names.iter().any(|n| n == now),
                "{}: {} says {now:?} and is offered {:?}",
                path.display(),
                r.pointer,
                r.names
            );
        }
    }
}

/// **No name a scene is offered is refused as a name it does not define.** A rule wider than the
/// builder's would offer a name the builder then cannot find.
///
/// Not "every offered name builds": a link from a node to itself is refused, and so is a tissue
/// perfused twice, and neither refusal is about whether the name resolves — see the module
/// documentation of `references`. What is compared is the refusal itself. The builder's refusal of
/// a name nothing defines, with that name written in, is the refusal an offered name must never
/// get; so the probe's refusal is taken, the probe replaced by the name, and the two compared.
#[test]
fn no_name_offered_is_refused_as_undefined() {
    let mut built = 0;
    let mut refused_otherwise = 0;
    let mut undefined = Vec::new();
    for (path, json) in shipped() {
        let scene: Scene = serde_json::from_value(json.clone()).expect("a shipped scene parses");
        for r in scene.references() {
            let now = json.pointer(&r.pointer).and_then(|v| v.as_str());
            let probed = with(&json, &r.pointer, PROBE).expect("the probe parses");
            let unknown = World::build_with(probed, &Beside::of(&path))
                .err()
                .unwrap_or_else(|| panic!("{}: {} takes any word", path.display(), r.pointer));
            for name in r.names.iter().filter(|n| Some(n.as_str()) != now) {
                let trial = with(&json, &r.pointer, name).expect("a name parses");
                match World::build_with(trial, &Beside::of(&path)) {
                    Ok(_) => built += 1,
                    Err(e) if e == unknown.replace(PROBE, name) => {
                        undefined.push(format!("{}: {} = {name:?}: {e}", path.display(), r.pointer))
                    }
                    Err(_) => refused_otherwise += 1,
                }
            }
        }
    }
    assert!(
        undefined.is_empty(),
        "offered, and then refused as a name the scene does not define:\n{}",
        undefined.join("\n")
    );
    // Measured. The first is the menu doing what it is for; the second is the self-links and the
    // perfusion rules above, refused by name when the scene is checked.
    assert_eq!(
        (built, refused_otherwise),
        OTHER_NAMES_IN_SHIPPED_SCENES,
        "(built, refused for another reason)"
    );
}

/// The names other than the one stated that the shipped scenes are offered: how many build, and
/// how many are refused for a reason that is not the name.
const OTHER_NAMES_IN_SHIPPED_SCENES: (usize, usize) = (25, 32);
