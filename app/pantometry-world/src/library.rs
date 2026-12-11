//! Materials a scene may name without declaring them, beyond the kernel's catalogue.
//!
//! # Why this is here and not in the kernel
//!
//! [`Substance::CATALOGUE`] is nine entries and says of itself that a catalogue is not the answer to
//! "any material": a `Substance` is data, so anything with a datasheet can be declared. That stays true.
//! What it left was the same datasheet typed into every scene that needed it — silicon into three, the
//! solder and the substrate into two each — and copies that had already drifted: one silicon had no
//! stiffness and one octadecane had no liquid. Two files that both say `"silicon"` have to mean the
//! same silicon, which is the rule the catalogue already holds itself to, and nothing held a declaration
//! to it.
//!
//! So the library is data too, one file per material under `materials/`, compiled in so a wasm build
//! has it, and every number in it carries the source it came from. That last part is the reason it is
//! a library and not a list of copies: a value nobody can trace is a value nobody can be answerable for.
//!
//! # The file
//!
//! ```json
//! {
//!   "substance": { "name": "...", "density": 2329.0, "thermal": { ... } },
//!   "sources": { "density": "...", "thermal.conductivity": "..." }
//! }
//! ```
//!
//! `sources` is keyed by the path of every number in `substance`, dotted, and a test holds the two to
//! each other in both directions: a number with no source and a source for no number are both refused.

use pantometry::prelude::Substance;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The names the library answers to, in the order a menu lists them.
///
/// A test reads `materials/` and holds this to the files there in both directions, so a file added
/// without a name here, or a name left behind by a file removed, fails.
pub const LIBRARY: [&str; 4] = ["alumina", "octadecane", "sac305", "silicon"];

/// One material in the library: the substance a scene gets, and where each of its numbers came from.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LibraryEntry {
    /// What a scene naming it resolves to, exactly as a declaration of it would.
    pub substance: Substance,
    /// The source of every number in [`substance`](LibraryEntry::substance), by its dotted path:
    /// `density`, `thermal.conductivity`, `fusion.liquid.specific_heat`.
    pub sources: BTreeMap<String, String>,
}

/// The text of one library file, or `None` for a name the library does not hold.
///
/// The files are compiled in rather than read, because the editor runs in a browser with no disk and
/// a scene must resolve the same way there as here.
pub fn library_text(name: &str) -> Option<&'static str> {
    Some(match name {
        "alumina" => include_str!("../materials/alumina.json"),
        "octadecane" => include_str!("../materials/octadecane.json"),
        "sac305" => include_str!("../materials/sac305.json"),
        "silicon" => include_str!("../materials/silicon.json"),
        _ => return None,
    })
}

/// The library's entry for a name, with its sources, or `None` if it holds no such material.
///
/// # Panics
///
/// If a compiled-in file does not parse, which is a defect in this crate and not in any scene: a test
/// parses every one of them.
pub fn library_entry(name: &str) -> Option<LibraryEntry> {
    let text = library_text(name)?;
    Some(
        serde_json::from_str(text)
            .unwrap_or_else(|e| panic!("materials/{name}.json does not parse: {e}")),
    )
}

/// The substance a scene naming `name` gets from the library, or `None`.
pub fn from_library(name: &str) -> Option<Substance> {
    library_entry(name).map(|e| e.substance)
}
