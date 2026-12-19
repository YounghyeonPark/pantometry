//! Which strings in a scene name something else in it, and what each may name.
//!
//! A link's `from`, a dose's `into`, a structure's `follows`: each is a string, and each is only
//! right if it is a name the scene defines somewhere else. The builder finds out when it resolves
//! them, and its refusal lists what the scene does define — after the run was asked for. An editor
//! can offer the list *before*, as a menu, and the list belongs here, beside the rules that resolve
//! it, rather than in an editor that would have to learn which keys are names.
//!
//! # What is offered is what the builder would accept as that name
//!
//! Not every name in the scene. A dose's `into` is offered the compartments of its own domain,
//! because those are all it is looked up among; a structure's `follows` is offered the blocks whose
//! grid is the structure's own, because a block with another grid is refused by name; a probe's
//! `in` is offered the domains [`Scene::check_probes`] accepts with the probe where it is.
//!
//! Only what *resolving the name* decides. Two compartments a link joins being the same one is
//! refused by the library for a reason that is not about either name, and a menu that left a name
//! out of one row because of a value in another would be a menu that changes under a person's
//! hand for reasons it cannot show. That refusal still comes, by name, when the scene is checked.
//!
//! A lamp's `finish`, a channel's `fluid` and a cavity's `medium` are here too. They name nothing
//! in the scene — they name one of [`FINISHES`], [`FLUIDS`] or [`MEDIA`] — but they are strings the
//! builder looks up by name, and were free text in the editor for the same reason the others were:
//! nothing listed them.
//!
//! `tests/references.rs` holds this table against the builder itself: every string in every
//! shipped scene is replaced with a word nothing defines, and every one the builder then refuses
//! by quoting that word is either listed here or is one of the strings that *define* a name or
//! name a file or a material. That is how the three catalogues were found.

use crate::{DomainSpec, FluidSpec, MediumSpec, Scene, FINISHES, FLUIDS, MEDIA};

/// A catalogue's words, owned.
fn owned(words: &[&str]) -> Vec<String> {
    words.iter().map(|w| w.to_string()).collect()
}

/// One string in a scene that names something else in it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Reference {
    /// Where it is, as an RFC 6901 pointer into the scene's JSON: `/domains/2/links/0/from`.
    pub pointer: String,
    /// Every name it may be, in the order the scene defines them.
    pub names: Vec<String>,
}

/// A key as an RFC 6901 pointer segment.
fn escape(key: &str) -> String {
    key.replace('~', "~0").replace('/', "~1")
}

/// `names` in order with repeats dropped, owned.
fn distinct<'a>(names: impl IntoIterator<Item = &'a str>) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for n in names {
        if !out.iter().any(|o| o == n) {
            out.push(n.to_string());
        }
    }
    out
}

impl Scene {
    /// Every string in the scene that names something else in it, with what it may name.
    ///
    /// In file order within a domain, domains in file order, then the probes. A key the scene does
    /// not state has no entry: `follows` is absent from a structure that follows nothing, and
    /// offering a menu for it would be offering to add a key, which is the form's **add**, not this.
    pub fn references(&self) -> Vec<Reference> {
        let mut out = Vec::new();
        let mut push = |pointer: String, names: &[String]| {
            out.push(Reference {
                pointer,
                names: names.to_vec(),
            });
        };
        for (i, spec) in self.domains.iter().enumerate() {
            let at = format!("/domains/{i}");
            match spec {
                DomainSpec::Compartments {
                    volumes,
                    links,
                    perfusions,
                    boluses,
                    infusions,
                    depots,
                    oral,
                    ..
                } => {
                    let labels = distinct(volumes.iter().map(|v| v.label.as_str()));
                    for j in 0..links.len() {
                        for side in 0..2 {
                            push(format!("{at}/links/{j}/between/{side}"), &labels);
                        }
                    }
                    for j in 0..perfusions.len() {
                        push(format!("{at}/perfusions/{j}/blood"), &labels);
                        push(format!("{at}/perfusions/{j}/tissue"), &labels);
                    }
                    for j in 0..boluses.len() {
                        push(format!("{at}/boluses/{j}/into"), &labels);
                    }
                    for j in 0..infusions.len() {
                        push(format!("{at}/infusions/{j}/into"), &labels);
                    }
                    for j in 0..depots.len() {
                        push(format!("{at}/depots/{j}/into"), &labels);
                    }
                    let routes = distinct(depots.iter().map(|d| d.label.as_str()));
                    for j in 0..oral.len() {
                        push(format!("{at}/oral/{j}/depot"), &routes);
                    }
                }
                DomainSpec::Network { nodes, links, .. } => {
                    let names = distinct(nodes.iter().map(|n| n.name.as_str()));
                    for j in 0..links.len() {
                        push(format!("{at}/links/{j}/from"), &names);
                        push(format!("{at}/links/{j}/to"), &names);
                    }
                    push(format!("{at}/absorbing"), &names);
                }
                DomainSpec::Winding {
                    tracks: Some(_), ..
                } => {
                    // `"network/node"`: every node of every network, spelled the way `tracks` is.
                    let mut paths = Vec::new();
                    for d in &self.domains {
                        if let DomainSpec::Network { name, nodes, .. } = d {
                            for n in nodes {
                                paths.push(format!("{name}/{}", n.name));
                            }
                        }
                    }
                    let paths = distinct(paths.iter().map(String::as_str));
                    push(format!("{at}/tracks"), &paths);
                }
                DomainSpec::Structure {
                    cells,
                    cell_mm,
                    follows: Some(_),
                    ..
                } => {
                    // The builder's rule, and its tolerance: an element and a cell are one box.
                    let blocks = distinct(self.domains.iter().filter_map(|d| match d {
                        DomainSpec::Block {
                            name,
                            cells: bc,
                            cell_mm: bmm,
                            ..
                        } if bc == cells && (bmm - cell_mm).abs() <= 1e-12 => Some(name.as_str()),
                        _ => None,
                    }));
                    push(format!("{at}/follows"), &blocks);
                }
                // Three names that are the format's rather than the scene's: a catalogue, like a
                // material, and free text until now.
                DomainSpec::Light { .. } => push(format!("{at}/finish"), &owned(&FINISHES)),
                DomainSpec::Channel {
                    fluid: FluidSpec::Named(_),
                    ..
                } => push(format!("{at}/fluid"), &owned(&FLUIDS)),
                DomainSpec::Cavity {
                    medium: MediumSpec::Named(_),
                    ..
                } => push(format!("{at}/medium"), &owned(&MEDIA)),
                DomainSpec::Beam { .. } => {
                    let boundaries = distinct(self.domains.iter().filter_map(|d| match d {
                        DomainSpec::Bar {
                            exposes: Some(b), ..
                        } => Some(b.name.as_str()),
                        _ => None,
                    }));
                    push(format!("{at}/onto"), &boundaries);
                }
                _ => {}
            }
        }
        // A probe may read any domain the scene's own check accepts it in, from where it is.
        for key in self.probes.keys() {
            let mut names = Vec::new();
            for d in &self.domains {
                let mut trial = self.clone();
                if let Some(p) = trial.probes.get_mut(key) {
                    p.domain = d.name().to_string();
                }
                // Only this probe is in question; another probe's refusal is not about its name.
                trial.probes.retain(|k, _| k == key);
                if trial.check_probes().is_ok() {
                    names.push(d.name().to_string());
                }
            }
            let names = distinct(names.iter().map(String::as_str));
            push(format!("/probes/{}/in", escape(key)), &names);
        }
        out
    }
}
