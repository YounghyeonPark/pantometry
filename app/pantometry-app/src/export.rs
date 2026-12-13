//! A run, written to a file of the kind its extension names.
//!
//! **One function, called from two doors.** `pantometry run scene.json out.EXT` and the editor's
//! File → Export… both come here, so a run exported from the window is the file the command line
//! writes for it and not a second implementation that agrees with the first until one of them is
//! changed. The command line had the only copy, inline among its `println!`s and exits, and the
//! editor could export nothing at all.
//!
//! [`export`] decides what to write and says what it decided; [`Export::write`] writes it. Split,
//! so a refusal is a value before anything reaches a disk — the editor shows it in its status line
//! and the command line prints it and exits non-zero, the way it always did.

use pantometry::view::mesh::{Designed, Drawing, Surfaces};
use pantometry::view::{html_with, readings_csv, svg as filmstrip, to_json};
use pantometry_world::{Frame, Parts, Scene};
use std::path::{Path, PathBuf};

/// Every extension [`export`] writes, in the order a chooser offers them.
pub const KINDS: [(&str, &str); 9] = [
    ("html", "a report that opens in a browser"),
    ("svg", "a filmstrip: every frame, one page"),
    ("csv", "every domain's scalars over time"),
    ("json", "the frames themselves"),
    ("gltf", "the last frame's geometry"),
    ("usda", "the whole run as USD"),
    ("usd", "the whole run as USD"),
    ("vtm", "the last frame's fields, for ParaView"),
    ("pvd", "every frame's fields, for ParaView"),
];

/// What a run becomes in one file, before it is written.
#[derive(Debug)]
pub struct Export {
    /// What to write and where, the file named first-written last: a `.vtm` or `.pvd` index is
    /// written after the datasets it names, so an index never names a file not yet there.
    pub files: Vec<(PathBuf, String)>,
    /// The file that was asked for, whose directory is not created: a path into a directory that
    /// does not exist is refused by the disk, as it always was.
    pub asked: PathBuf,
    /// What was left out and what was chosen, one line each, `not exported: …` and `note: …`.
    pub said: Vec<String>,
    /// The line that says what was written, with sizes.
    pub wrote: String,
}

impl Export {
    /// Write every file, the datasets' directories made as they are needed.
    pub fn write(&self) -> Result<(), String> {
        for (at, bytes) in &self.files {
            if at != &self.asked {
                if let Some(parent) = at.parent() {
                    std::fs::create_dir_all(parent)
                        .map_err(|e| format!("{}: {e}", parent.display()))?;
                }
            }
            std::fs::write(at, bytes).map_err(|e| format!("{}: {e}", at.display()))?;
        }
        Ok(())
    }
}

/// The shapes a scene designed, for the writers that draw geometry, over the surface asked for.
///
/// A run is the simulation's *output* and an STL is its input, so the mesh is not in the run at
/// all and the exporters are handed it here — see `mesh::Designed` for the three ways of putting
/// it in the run instead and why each is worse. Read through `editor-core` because that is where
/// the reader already lives and the editor's viewport is its other caller.
pub fn drawing(scene: &Scene, files: &dyn Parts, surfaces: Surfaces) -> Drawing {
    Drawing::of(surfaces).and(
        editor_core::designed(scene, files)
            .into_iter()
            .map(|m| Designed {
                // The site, `bracket/parts[0]`, which is the string a rasterisation finding
                // already carries — so a loss printed by `--check` names the node in the file.
                name: m.site,
                domain: m.name,
                place: m.place,
                surface: pantometry::view::mesh::mesh_surface(&m.triangles, 0),
            })
            .collect(),
    )
}

/// What `frames` become at `path`, chosen by its extension — or why nothing should be written.
///
/// A run has several shapes and only one of them is a picture. A field is a raster, a body is a
/// point in space, and a source is a number over time — and for eight of the fourteen shipped
/// scenes at least one domain is that last thing, which the SVG could not draw at all. `.csv` is
/// the asset those domains always had and nothing collected.
///
/// Extension rather than a format argument because the caller is already naming the file, and two
/// ways to say the same thing is one way to disagree with yourself. A file that would open empty
/// is refused rather than written, with the kind that would have something in it.
pub fn export(
    path: &str,
    title: &str,
    frames: &[Frame],
    drawing: &Drawing,
) -> Result<Export, String> {
    let ext = Path::new(path)
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let asked = PathBuf::from(path);
    let one = |bytes: String, said: Vec<String>, wrote: String| Export {
        files: vec![(asked.clone(), bytes)],
        asked: asked.clone(),
        said,
        wrote,
    };
    match ext.as_str() {
        "svg" => {
            let svg = filmstrip(title, frames, 6);
            // A zero-byte file used to be written and reported as "0 KiB" — which a legitimate
            // 937-byte strip also reports, so the one number on the line could not tell them
            // apart. Bytes now, and an empty picture is refused rather than saved.
            if svg.is_empty() {
                return Err(
                    "nothing to draw: no domain in this run has a field or bodies. Try a \
                            .csv, which every domain can fill."
                        .to_string(),
                );
            }
            let wrote = format!("wrote {path} ({} bytes, filmstrip)", svg.len());
            Ok(one(svg, Vec::new(), wrote))
        }
        "csv" => {
            let csv = readings_csv(frames);
            let wrote = format!(
                "wrote {path} ({} bytes, {} columns over {} rows)",
                csv.len(),
                frames.first().map_or(0, |f| f.readings.len()),
                frames.len()
            );
            Ok(one(csv, Vec::new(), wrote))
        }
        "html" => {
            // The report draws the design over the volume render, which is the one card where a
            // designed part has cells to be over.
            let page = html_with(title, frames, drawing);
            let wrote = format!(
                "wrote {path} ({} bytes, a report that opens in a browser)",
                page.len()
            );
            Ok(one(page, Vec::new(), wrote))
        }
        "gltf" => {
            // The last frame, because glTF is geometry and not an animation: it moves node
            // transforms and morph targets, and a field whose values change is neither. The
            // frames themselves are what `.json` is for.
            let Some(last) = frames.last() else {
                return Err("nothing to export: the run produced no frames".to_string());
            };
            let out = pantometry::view::gltf_with(title, last, drawing);
            if out.document.contains("\"nodes\":[]") {
                return Err(
                    "nothing in this scene is geometry, so the file would open empty. \
                            Try .html or .csv."
                        .to_string(),
                );
            }
            // The choices, not only the omissions. A sphere has a radius that no body set
            // carries, a subsampled surface is a coarser object than the one that ran, and the
            // colour scale here is one frame's where every other view's is the run's. A reader
            // who is not told is a reader who assumes otherwise.
            let said = said(&out.skipped, &out.notes);
            let wrote = format!(
                "wrote {path} ({} bytes, geometry for Blender, three.js or a USD tool)",
                out.document.len()
            );
            Ok(one(out.document, said, wrote))
        }
        "usda" | "usd" => {
            // **The whole run, not one frame.** USD has time samples on any attribute, so a
            // field's colours animate and a body's positions animate, which is exactly what glTF
            // cannot express and why `.gltf` above takes the last frame only.
            let out = pantometry::view::usda_with(title, frames, drawing);
            let said = said(&out.skipped, &out.notes);
            let wrote = format!(
                "wrote {path} ({} bytes, {} frames on the timeline). Open it with `usdview \
                 {path}`, or in Omniverse, Houdini or Maya; `usdcat -o out.usdc {path}` if a \
                 pipeline wants the binary crate",
                out.document.len(),
                frames.len()
            );
            Ok(one(out.document, said, wrote))
        }
        "vtm" | "pvd" => {
            // **The field's numbers, not a picture of them**, for ParaView. `.vtm` is the last
            // frame, as `.gltf` is; `.pvd` is every frame on ParaView's time slider. Either way
            // the datasets go in a directory named for the file and beside it, `out.pvd` and
            // `out/`, which is where the index's relative paths point.
            let dir = asked
                .file_stem()
                .and_then(|s| s.to_str())
                .filter(|s| !s.is_empty())
                .ok_or_else(|| format!("{path}: no file name to name its directory by"))?;
            let (index, files, skipped, notes) = if ext == "pvd" {
                let s = pantometry::view::vtk_series(frames, dir);
                (s.collection, s.files, s.skipped, s.notes)
            } else {
                let Some(last) = frames.last() else {
                    return Err("nothing to export: the run produced no frames".to_string());
                };
                let w = pantometry::view::vtk(last, dir);
                (w.index, w.datasets, w.skipped, w.notes)
            };
            let datasets = files.iter().filter(|d| !d.file.ends_with(".vtm")).count();
            if datasets == 0 {
                return Err(
                    "nothing in this scene has a field, bodies or geometry, so ParaView \
                            would open nothing. Try .csv, which every domain can fill."
                        .to_string(),
                );
            }
            let beside = asked.parent().unwrap_or(Path::new(""));
            let bytes = index.len() + files.iter().map(|d| d.document.len()).sum::<usize>();
            let wrote = format!(
                "wrote {path} and {datasets} dataset(s) in {} ({bytes} bytes{}). Open it in \
                 ParaView or VisIt",
                beside.join(dir).display(),
                if ext == "pvd" {
                    format!(", {} frames on the time slider", frames.len())
                } else {
                    ", the last frame".to_string()
                }
            );
            let mut out: Vec<(PathBuf, String)> = files
                .into_iter()
                .map(|d| (beside.join(&d.file), d.document))
                .collect();
            out.push((asked.clone(), index));
            Ok(Export {
                files: out,
                asked,
                said: said(&skipped, &notes),
                wrote,
            })
        }
        "json" => {
            let json = to_json(title, frames);
            let wrote = format!(
                "wrote {path} ({} bytes, {} frames)",
                json.len(),
                frames.len()
            );
            Ok(one(json, Vec::new(), wrote))
        }
        other => Err(format!(
            "don't know how to write {other:?}. Known: .html a report, .svg a filmstrip, .csv \
             every domain's scalars over time, .json the frames themselves, .gltf the last frame's \
             geometry, .usda the whole run as USD, .vtm the last frame's fields for ParaView, .pvd \
             every frame's."
        )),
    }
}

/// `not exported: …` for each omission, then `note: …` for each choice.
fn said(skipped: &[String], notes: &[String]) -> Vec<String> {
    skipped
        .iter()
        .map(|s| format!("not exported: {s}"))
        .chain(notes.iter().map(|n| format!("note: {n}")))
        .collect()
}
