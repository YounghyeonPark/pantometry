//! The same editor machinery, compiled for a browser — no server, no bindings generator.
//!
//! The whole library compiles to `wasm32-unknown-unknown`: kernel, eleven domains, the scene
//! format, the builder and the view layer. So a scene can be checked, run, verified and drawn
//! entirely inside a page, and nothing here talks to a backend because there is nothing for a
//! backend to do. The physics that answers the question is the physics that shipped.
//!
//! # A second shell, not a second implementation
//!
//! Checking, placement geometry, running, verifying and the colour of a field's cells are
//! [`editor_core`]'s — the same machinery the native window uses and the same tests cover. The
//! camera and framing are `viewer-core`'s, as they are in the native shell and the HTML report.
//! What is only here is marshalling and one projection loop. That split is the reason this
//! crate is a workspace member beside `editor` rather than a workspace of its own: two shells
//! over one core is a structure, and two copies of a colour rule is a defect waiting.
//!
//! # Why raw exports rather than `wasm-bindgen`
//!
//! Because the whole surface is **text in, text out**: a scene is JSON, a run is JSON, a report
//! is a string. That needs one allocator pair and a length prefix, which is the code below, and
//! it costs the workspace no new dependency and the reader no new toolchain — `cargo build
//! --release -p editor-wasm --target wasm32-unknown-unknown` is the entire build. A bindings
//! generator earns its place when the boundary carries structs; this one carries bytes.
//!
//! # The contract with the page
//!
//! Every export returns a pointer to a **length-prefixed** buffer: four little-endian bytes of
//! length, then that many bytes of UTF-8. The page reads the length, decodes the body, then
//! calls [`pantometry_free`] with the pointer and `4 + length`. Every return is JSON, errors
//! included, so a caller has one shape to parse rather than two.

// **The one crate in the tree without this, until it was counted.** Four documents said the rule
// held in "all eighteen crates"; measured, it held in seventeen of `crates/` and four of the five
// libraries in `app/`. A count that is checked is worth more than a count that is round.
#![deny(missing_docs)]

/// What the page keeps between calls, held here so a megabyte of frames does not cross the
/// boundary once per repaint.
struct State {
    checked: editor_core::Checked,
    run: Option<viewer_core::Run>,
    text: String,
    /// CAD the page has handed over, by the name the scene will use for it. There is no
    /// filesystem here, so this is the only place a part's bytes can live.
    files: editor_core::Uploaded,
    /// The sweep last started, run a value at a time by [`pantometry_sweep`].
    sweep: Option<Sweep>,
}

/// A sweep in this page: the scene and the files as they were when it started, so the table is of
/// the sweep that ran rather than of whatever the text box says by the time a value comes back.
struct Sweep {
    text: String,
    files: editor_core::Uploaded,
    parameter: editor_core::sweep::Parameter,
    values: Vec<f64>,
    points: Vec<editor_core::sweep::Point>,
    /// Stop was asked for: no further value runs.
    stopped: bool,
}

static mut STATE: Option<State> = None;

/// The state, created on first use.
///
/// `unsafe` because a `static mut` is, and sound because this is compiled for a
/// single-threaded target with no re-entrancy: the page calls one export, it returns, the page
/// calls the next. A `thread_local!` would say the same thing with more ceremony and no more
/// safety on a target that has one thread.
#[allow(static_mut_refs)]
fn state() -> &'static mut State {
    unsafe {
        if STATE.is_none() {
            STATE = Some(State {
                checked: editor_core::Checked::default(),
                run: None,
                text: String::new(),
                files: editor_core::Uploaded::new(),
                sweep: None,
            });
        }
        STATE.as_mut().expect("just set")
    }
}

/// Give the page a buffer to write a scene into.
#[no_mangle]
pub extern "C" fn pantometry_alloc(len: usize) -> *mut u8 {
    let mut buf = Vec::<u8>::with_capacity(len);
    let ptr = buf.as_mut_ptr();
    std::mem::forget(buf);
    ptr
}

/// Take a buffer back.
///
/// # Safety
///
/// `ptr` and `len` must be a pair this module handed out and that has not been freed.
#[no_mangle]
pub unsafe extern "C" fn pantometry_free(ptr: *mut u8, len: usize) {
    if !ptr.is_null() && len > 0 {
        drop(Vec::from_raw_parts(ptr, len, len));
    }
}

/// The uploaded set, cloned so a `&mut` state borrow is not held across the call.
fn s_files() -> editor_core::Uploaded {
    state().files.clone()
}

/// Take one uploaded file: a name and its bytes.
///
/// This is the whole reason the browser can do CAD at all. A scene's `parts` name a file, and on
/// a machine that means a path — in a page there is no path and no filesystem, only bytes that
/// arrived because somebody dropped a file on the window. The name is whatever the page calls it,
/// and a scene that says `"stl": "bracket.stl"` finds it if the page uploaded it under that name.
///
/// Replaces silently on a repeat, which is what re-dropping an edited export should do.
///
/// # Safety
///
/// `name` must be valid for `name_len` bytes of UTF-8 and `data` for `data_len` bytes.
#[no_mangle]
pub unsafe extern "C" fn pantometry_part(
    name: *const u8,
    name_len: usize,
    data: *const u8,
    data_len: usize,
) -> *mut u8 {
    let label = borrow(name, name_len);
    if label.is_empty() {
        return give(serde_json::json!({ "error": "a part needs a name" }).to_string());
    }
    let bytes = if data.is_null() || data_len == 0 {
        Vec::new()
    } else {
        std::slice::from_raw_parts(data, data_len).to_vec()
    };
    // An empty upload is refused here rather than at build time. A zero-byte file is what a
    // failed read in the page looks like, and `Mesh::from_stl` would report it as a malformed
    // mesh — true, and about the wrong thing.
    if bytes.is_empty() {
        return give(
            serde_json::json!({ "error": format!("{label}: the upload was empty") }).to_string(),
        );
    }
    let s = state();
    s.files.insert(label, bytes);
    give(parts_summary(&s.files))
}

/// Measure a ladder of grids for the uploaded parts.
///
/// The step between "I dropped a CAD file on this" and "here is a scene": a user has no way to
/// know what `cells` and `cell_mm` hold their part, and getting it wrong does not fail — a part
/// finer than the grid rasterises to **nothing** and the run is well behaved about a different
/// object. Every row in the table was rasterised rather than predicted, because
/// `Loss::volume_error` is erratic under refinement and extrapolating it would be confidently
/// wrong.
///
/// Returns `{table, fragment, cell_mm, cells}` or `{error}`. `fragment` is null when no grid holds
/// every part under half its volume in boundary cells, which is an answer and not a failure.
///
/// # Safety
///
/// `material` must be valid for `material_len` bytes of UTF-8.
#[no_mangle]
pub unsafe extern "C" fn pantometry_fit(
    budget_cells: u32,
    material: *const u8,
    material_len: usize,
) -> *mut u8 {
    let name = borrow(material, material_len);
    let name = if name.is_empty() {
        "aluminium".to_string()
    } else {
        name
    };
    let budget = if budget_cells == 0 {
        2_000_000
    } else {
        budget_cells as usize
    };
    match editor_core::fit(&s_files(), budget, &name) {
        Ok(json) => give(json),
        Err(e) => give(serde_json::json!({ "error": e }).to_string()),
    }
}

/// The material names a scene can use without declaring them.
///
/// Asked for rather than hardcoded in the page: a list of substances copied into a dropdown is a
/// list that drifts, and the failure is a menu offering something the builder then refuses. This is
/// `Substance::CATALOGUE` itself, so the two cannot disagree.
#[no_mangle]
pub extern "C" fn pantometry_materials() -> *mut u8 {
    give(serde_json::json!({ "materials": editor_core::MATERIALS }).to_string())
}

/// Forget one uploaded file, or all of them when given an empty name.
///
/// # Safety
///
/// `name` must be valid for `name_len` bytes of UTF-8.
#[no_mangle]
pub unsafe extern "C" fn pantometry_forget_part(name: *const u8, name_len: usize) -> *mut u8 {
    let label = borrow(name, name_len);
    let s = state();
    if label.is_empty() {
        s.files = editor_core::Uploaded::new();
    } else {
        s.files.remove(&label);
    }
    give(parts_summary(&s.files))
}

/// What the page shows in its upload list: the names, in order, and the total size.
fn parts_summary(files: &editor_core::Uploaded) -> String {
    serde_json::json!({
        "error": serde_json::Value::Null,
        "names": files.names(),
        "bytes": files.total_bytes(),
    })
    .to_string()
}

/// Read a caller's buffer as a string, replacing invalid UTF-8 rather than refusing it: a
/// mangled byte in a scene should reach the parser and be reported as bad JSON, not vanish
/// here.
///
/// # Safety
///
/// `ptr` must be valid for `len` bytes.
unsafe fn borrow(ptr: *const u8, len: usize) -> String {
    if ptr.is_null() || len == 0 {
        return String::new();
    }
    String::from_utf8_lossy(std::slice::from_raw_parts(ptr, len)).into_owned()
}

/// A frame's time as the page's clock says it, in the unit the run's charts are labelled in —
/// the native editor's words, from the same `editor_core::chart::time_of_run`. `t = —` with no run.
fn clock(run: Option<&viewer_core::Run>, t: f64) -> String {
    match run.and_then(|r| Some((r.frames.first()?.t, r.frames.last()?.t))) {
        Some((first, last)) => format!("t = {}", editor_core::chart::time_of_run(last - first, t)),
        None => "t = —".to_string(),
    }
}

/// Hand a string back, length-prefixed, and forget it — the page frees it.
fn give(s: String) -> *mut u8 {
    let body = s.into_bytes();
    let mut out = Vec::with_capacity(4 + body.len());
    out.extend_from_slice(&(body.len() as u32).to_le_bytes());
    out.extend_from_slice(&body);
    let ptr = out.as_mut_ptr();
    std::mem::forget(out);
    ptr
}

/// Check a scene and keep it: the same parse-then-build the CLI's `--check` runs.
///
/// Returns `{error, summary, notes, boxes, bounds, places}` — every field present on success and
/// failure alike, because a page redraws from whatever it has and an error must not blank the
/// viewport the last good parse filled.
///
/// **The last run is let go**, as the native editor lets go of it: it is a run of another text, and
/// kept, it was drawn over the scene that replaced it, inside bounds stretched to hold both.
///
/// # Safety
///
/// `ptr` must be valid for `len` bytes of UTF-8.
#[no_mangle]
pub unsafe extern "C" fn pantometry_check(ptr: *const u8, len: usize) -> *mut u8 {
    let text = borrow(ptr, len);
    let checked = editor_core::check(&text, &s_files());
    let boxes: Vec<serde_json::Value> = checked
        .boxes
        .iter()
        .map(|b| serde_json::json!({ "name": b.name, "corners": b.corners }))
        .collect();
    // The entries that say where, for the page to offer to point at: it has no model tree, and
    // this is the tree's selection for the one thing the view can set.
    let places: Vec<serde_json::Value> = editor_core::pick::places(&text)
        .into_iter()
        .map(|p| {
            let placing = match p.placing {
                editor_core::pick::Placing::Face => "face",
                editor_core::pick::Placing::FacePatch => "face-patch",
                editor_core::pick::Placing::Cells => "cells",
            };
            serde_json::json!({ "path": p.path, "label": p.label, "placing": placing })
        })
        .collect();
    let out = serde_json::json!({
        "error": checked.error,
        "summary": checked.summary,
        "notes": checked.notes,
        "boxes": boxes,
        "bounds": checked.bounds,
        "places": places,
    });
    let s = state();
    s.text = text;
    s.checked = checked;
    s.run = None;
    give(out.to_string())
}

/// Run the scene last handed to [`pantometry_check`], and keep the frames.
///
/// Returns `{frames, status}` or `{error}`; `status` is [`editor_core::ran`]'s line. It is the
/// CLI's run — same builder, same audit — so a violation arrives worded by the kernel rather than
/// paraphrased here.
#[no_mangle]
pub extern "C" fn pantometry_run() -> *mut u8 {
    let s = state();
    // The text is stored whether or not it checked, because a shell re-checks from it — but a
    // scene that did not check must not be run off the back of that. The page disables the
    // button; a module that relied on the page to remember would run a scene the reader has
    // already been told is broken, and report it in a second, worse wording than the first.
    if let Some(why) = &s.checked.error {
        return give(serde_json::json!({ "error": why }).to_string());
    }
    let out = match editor_core::run(&s.text, &s.files.clone()) {
        Ok(json) => match viewer_core::Run::from_json(&json).map(viewer_core::Run::in_celsius) {
            Ok(run) => {
                let n = run.frames.len();
                s.run = Some(run);
                serde_json::json!({ "frames": n, "status": editor_core::ran(n) })
            }
            // This module wrote that JSON one call ago, so failing to read it back is a wire
            // format defect rather than a user's mistake, and it says so.
            Err(e) => {
                serde_json::json!({ "error": format!("the run's own JSON did not read back: {e}") })
            }
        },
        Err(e) => {
            s.run = None;
            serde_json::json!({ "error": e })
        }
    };
    give(out.to_string())
}

/// Run the verification battery on the current scene.
///
/// Returns `{report, findings}` or `{error}` — the same report the CLI prints, because it is
/// the same battery.
#[no_mangle]
pub extern "C" fn pantometry_verify(deep: u32) -> *mut u8 {
    let s = state();
    // The same refusal as `pantometry_run`, and for the same reason.
    if let Some(why) = &s.checked.error {
        return give(serde_json::json!({ "error": why }).to_string());
    }
    let out = match editor_core::verify(&s.text, deep != 0, &s.files.clone()) {
        Ok((report, findings)) => serde_json::json!({ "report": report, "findings": findings }),
        Err(e) => serde_json::json!({ "error": e }),
    };
    give(out.to_string())
}

/// Project one frame for the page to paint.
///
/// Takes the camera as JSON — `{azimuth, elevation, distance, scale, aspect, frame, fit}`, and
/// `colour_by`, a panel's name to another field of it to draw in its place — and returns
/// primitives with every colour resolved: `lines`, `dots`, `labels`, `readings`. `colourings`
/// lists every panel with another field, its choices and what is shown, for the page to offer.
/// With `aim`, the path of an entry being pointed at, `aim` comes back too: `faces`, the names of
/// its domain's faces toward the eye at their centres; `quads`, what the entry states, each
/// `[corners, filled, strong]` — the whole face, then its patch; `edges`, a box of cells; and
/// `hint`. Or `unaimed`, why it cannot be pointed at. **The page paints and decides nothing**,
/// which is what keeps one camera and one colour rule across the native window and the browser.
///
/// With `section`, a plane as [`viewer_core::Section::read`] writes it, `z,6` or `-x,2.5`, one side
/// of it is left out; an axis alone, `z` or `-z`, cuts through the middle of what is framed. The
/// scene's edges, a surface's and a ray's are ended on the plane, a body or a field's cell is drawn
/// where its centre is kept, and `caps` holds the field on the plane, each cell's cross-section a
/// polygon and its colour. `caps_over` says when to paint them: everything drawn is on the kept
/// side, so from the removed side the plane is in front of all of it, and otherwise behind all of
/// it. `section` comes back with `axis`, `above`, `mm`, the `range` in millimetres and `said`.
/// Labels and what an `aim` states are not cut. A word that does not read is an `error`.
///
/// `x` and `y` come back in the projection's own normalised units, `-1..1` across the shorter
/// side, so the page maps them exactly as the native shell does: `px = cx + x·w/2`,
/// `py = cy − y·h/2`.
///
/// # Safety
///
/// `ptr` must be valid for `len` bytes of UTF-8 JSON.
#[no_mangle]
pub unsafe extern "C" fn pantometry_draw(ptr: *const u8, len: usize) -> *mut u8 {
    let req: serde_json::Value = match serde_json::from_str(&borrow(ptr, len)) {
        Ok(v) => v,
        Err(e) => return give(serde_json::json!({ "error": e.to_string() }).to_string()),
    };
    let num = |k: &str, d: f64| req.get(k).and_then(|v| v.as_f64()).unwrap_or(d);
    let aspect = num("aspect", 1.0).max(1e-6);
    let want_fit = req.get("fit").and_then(|v| v.as_bool()).unwrap_or(false);
    let frame_index = num("frame", 0.0).max(0.0) as usize;

    let s = state();

    let Some(bounds) = bounds_of(s) else {
        // **Nothing to place, so the readings against time**, as strokes and text in the canvas's
        // own pixels — `editor_core::chart` computes every coordinate, the same one the native
        // shell paints, and the page draws what it is handed.
        let log = req.get("log").and_then(|v| v.as_bool()).unwrap_or(false);
        if let Some((run, d)) = s.run.as_ref().and_then(|run| {
            let d = editor_core::diagram::view(
                &s.checked.bodies,
                run,
                log,
                num("width", 800.0),
                num("height", 600.0),
                frame_index,
            )?;
            Some((run, d))
        }) {
            // The frame's readings too, for the page's readings pane: the chart is the history
            // and the pane is the value at the cursor.
            let frame = run.frames.get(frame_index);
            let readings: Vec<serde_json::Value> = frame
                .map(|f| {
                    f.readings
                        .iter()
                        .map(|r| {
                            serde_json::json!({
                                "domain": r.domain, "label": r.label, "value": r.value,
                                "unit": r.unit
                            })
                        })
                        .collect()
                })
                .unwrap_or_default();
            return give(
                serde_json::json!({
                    "chart": drawing(&d),
                    "readings": readings,
                    "t": frame.map_or(0.0, |f| f.t),
                    "clock": clock(Some(run), frame.map_or(0.0, |f| f.t)),
                })
                .to_string(),
            );
        }
        return give(
            serde_json::json!({
                "empty": editor_core::nothing_to_draw(s.checked.error.is_none(), s.run.is_some())
            })
            .to_string(),
        );
    };

    let cut = match req.get("section").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => match v.as_str().and_then(|word| cut_of(word, bounds)) {
            Some(cut) => Some(cut),
            None => {
                return give(
                    serde_json::json!({ "error": format!(
                        "a section is an axis and millimetres, such as z,6 or -x,2.5; got {v}"
                    ) })
                    .to_string(),
                )
            }
        },
    };
    let section = cut.map(|(s, _)| s);

    let (camera, framing) = camera_of(&req, bounds, aspect, want_fit);
    let project = |p: [f64; 3]| camera.project(p, &framing, aspect);
    // A stroke between two world points, ended where the section cuts it.
    let stroke = |a: [f64; 3], b: [f64; 3], colour: &str, width: f64| {
        let (a, b) = match &section {
            Some(s) => s.clip(a, b)?,
            None => (a, b),
        };
        let (a, b) = (project(a), project(b));
        Some(serde_json::json!([a.x, a.y, b.x, b.y, colour, width]))
    };
    let kept = |p: [f64; 3]| section.is_none_or(|s| s.keeps(p));

    let mut caps: Vec<serde_json::Value> = Vec::new();
    let mut lines: Vec<serde_json::Value> = Vec::new();
    let mut dots: Vec<serde_json::Value> = Vec::new();
    let mut labels: Vec<serde_json::Value> = Vec::new();
    let mut notes: Vec<&str> = Vec::new();
    let mut readings: Vec<serde_json::Value> = Vec::new();
    let mut t = 0.0;

    // The scene's own geometry, drawn from the text rather than the run, so a layout is visible
    // while editing and before anything is computed.
    for b in &s.checked.boxes {
        for (i, j) in editor_core::EDGES {
            lines.extend(stroke(b.corners[i], b.corners[j], "#6b7683", 1.0));
        }
        let at = project(b.corners[0]);
        labels.push(serde_json::json!([at.x, at.y, b.name]));
    }

    // **What each panel is coloured by**, `{"strip": "strip - von Mises"}`: the page's choice,
    // kept by the page and handed over with the camera. `editor_core::coloured` decides what it
    // means, so a name that is not one of the panel's fields draws the panel itself.
    let colour_by = req.get("colour_by").and_then(|v| v.as_object());
    let chosen = |panel: &str| {
        colour_by
            .and_then(|m| m.get(panel))
            .and_then(|v| v.as_str())
    };
    let mut colourings: Vec<serde_json::Value> = Vec::new();

    if let Some(run) = &s.run {
        // **The choices, for the page to offer**: every drawn panel that has another field, its
        // own first, and what is shown now with its unit and run-wide range — this page has no
        // colour bar, so the range is how a reader knows what a colour is worth.
        for drawn in run.drawn() {
            let others = run.fields_of(&drawn);
            if others.is_empty() {
                continue;
            }
            let shown = chosen(&drawn)
                .filter(|f| others.iter().any(|o| o == f))
                .unwrap_or(&drawn)
                .to_string();
            let unit = run
                .frames
                .iter()
                .flat_map(|f| &f.panels)
                .find(|p| p.name() == shown)
                .map_or(String::new(), |p| p.unit().to_string());
            let range = match run.scale_of(&shown) {
                Some((lo, hi)) if hi > lo => format!(
                    "{} .. {}",
                    editor_core::magnitude(lo),
                    editor_core::magnitude(hi)
                ),
                Some((lo, _)) => format!("{} throughout", editor_core::magnitude(lo)),
                None => String::new(),
            };
            let mut fields = vec![drawn.clone()];
            fields.extend(others);
            colourings.push(serde_json::json!({
                "panel": drawn, "fields": fields, "shown": shown, "unit": unit, "range": range,
            }));
        }
        let index = frame_index.min(run.frames.len().saturating_sub(1));
        if let Some(frame) = run.frames.get(index) {
            t = frame.t;
            // Not another field of a panel drawn here: the same cells again, coloured by
            // something else, drawn over the domain they belong to. Drawn *in its place* when
            // the page chose it, which is `editor_core::coloured`, the native editor's call.
            for panel in frame.panels.iter().filter(|p| p.of().is_none()) {
                let host = panel.name();
                let panel = editor_core::coloured(frame, panel, chosen(host));
                let scale = run.scale_of(panel.name());
                match panel {
                    // The browser editor draws dots and strokes on a 2D canvas; a solid has
                    // no dot to stand for it and its edges are the honest line drawing.
                    viewer_core::Panel::Surface { values, .. } => {
                        let placed = panel.placed_surface_points();
                        for t in panel.surface_faces() {
                            let v = values.get(t[0]).copied().unwrap_or(0.0);
                            for k in 0..3 {
                                let (a, b) = (placed[t[k]], placed[t[(k + 1) % 3]]);
                                lines.extend(stroke(a, b, &shade(v, scale), 0.7));
                            }
                        }
                    }
                    viewer_core::Panel::Points { values, .. } => {
                        // Where the run put them: these were the panel's own coordinates, so a
                        // placed set was drawn at the origin.
                        let placed = panel.placed_positions();
                        let depths: Vec<f64> = placed.iter().map(|p| project(*p).depth).collect();
                        for i in editor_core::far_to_near(&depths) {
                            if !kept(placed[i]) {
                                continue;
                            }
                            let q = project(placed[i]);
                            // The page multiplies by half its **shorter** side and `looks` is in
                            // half heights, which differ on a page taller than it is wide.
                            let size = panel.radii().get(i).map_or(0.012, |r| {
                                camera.looks(*r, q.depth, &framing) / aspect.min(1.0)
                            });
                            dots.push(serde_json::json!([q.x, q.y, size, shade(values[i], scale)]));
                        }
                    }
                    viewer_core::Panel::Paths {
                        starts,
                        vertices,
                        values,
                        ..
                    } => {
                        for (r, v) in values.iter().enumerate() {
                            let lo = starts[r] as usize;
                            let hi = starts
                                .get(r + 1)
                                .map_or(vertices.len() / 3, |x| *x as usize);
                            for w in lo..hi.saturating_sub(1) {
                                let at = |i: usize| {
                                    [vertices[3 * i], vertices[3 * i + 1], vertices[3 * i + 2]]
                                };
                                lines.extend(stroke(at(w), at(w + 1), &shade(*v, scale), 1.5));
                            }
                        }
                    }
                    viewer_core::Panel::Field {
                        unit,
                        nx,
                        ny,
                        nz,
                        lattice,
                        values,
                        ..
                    } => {
                        // The run's own extent first, the scene's placed box second: a field
                        // carries the box it was sampled over now, so a run opened without the
                        // file that produced it still draws where and how big it is.
                        let from_run = panel.extent_m().map(editor_core::corners_of);
                        let corners = match from_run {
                            Some(c) => c,
                            // By the panel's name: a field of it has none of its own in the scene.
                            None => match s.checked.boxes.iter().find(|b| b.name == host) {
                                Some(b) => b.corners,
                                None => continue,
                            },
                        };
                        let out = editor_core::field_splats(
                            &corners,
                            (*nx, *ny, *nz),
                            *lattice,
                            values,
                            unit,
                            scale,
                        );
                        notes.push(out.note);
                        // **The field on the plane**, the native editor's cut face: the dots are
                        // cell centres, and without it a cut through a layer shows only gaps.
                        if let Some(s) = &section {
                            let cap = editor_core::field_cap(
                                &corners,
                                (*nx, *ny, *nz),
                                *lattice,
                                values,
                                unit,
                                scale,
                                s,
                            );
                            let mut from = 0;
                            while from < cap.source.len() {
                                let cell = cap.source[from];
                                let n = cap.source[from..].iter().take_while(|c| **c == cell);
                                let to = from + n.count();
                                let ring: Vec<[f64; 2]> = cap.positions[from..to]
                                    .iter()
                                    .map(|p| project(*p))
                                    .map(|q| [q.x, q.y])
                                    .collect();
                                caps.push(serde_json::json!([ring, encoded(cap.colours[from])]));
                                from = to;
                            }
                        }
                        // The splat's screen size from the box's own projected span, so a coarse
                        // field draws fat cells and a fine one small ones.
                        let (p0, p7) = (project(corners[0]), project(corners[7]));
                        let span = ((p0.x - p7.x).powi(2) + (p0.y - p7.y).powi(2)).sqrt();
                        let radius = (span / (*nx).max(*ny).max(*nz) as f64 * 0.35
                            / out.stride.max(1) as f64)
                            .clamp(0.002, 0.1);
                        // Painter's algorithm: far to near, so a translucent volume composites
                        // in the right order. `depth` grows away from the eye.
                        //
                        // This shell always sorted by the depth the projection returned and was
                        // right; the native one recovered a stand-in and ordered 26% of a lattice
                        // backwards. Both call the same function now, so there is one copy left
                        // to be wrong. The `NaN` handling is the other reason: `partial_cmp`
                        // with an `Ordering::Equal` fallback is not a total order, and a sort
                        // over one is allowed to do anything.
                        let placed: Vec<(viewer_core::Projected, [u8; 4])> = out
                            .splats
                            .iter()
                            .filter(|sp| kept(sp.at))
                            .map(|sp| (project(sp.at), sp.rgba))
                            .collect();
                        let depths: Vec<f64> = placed.iter().map(|(q, _)| q.depth).collect();
                        for i in editor_core::far_to_near(&depths) {
                            let (q, c) = placed[i];
                            dots.push(serde_json::json!([
                                q.x,
                                q.y,
                                radius,
                                format!(
                                    "rgba({},{},{},{:.3})",
                                    c[0],
                                    c[1],
                                    c[2],
                                    c[3] as f64 / 255.0
                                )
                            ]));
                        }
                    }
                }
            }
            readings = frame
                .readings
                .iter()
                .map(|r| {
                    serde_json::json!({
                        "domain": r.domain, "label": r.label, "value": r.value, "unit": r.unit
                    })
                })
                .collect();
        }
    }

    // **The entry being pointed at**, when the page has one: the names of its domain's faces toward
    // the eye, where a click lands, and what the entry states drawn on the model — the native
    // editor's view of a selected entry, made of the same calls.
    let aim = req.get("aim").and_then(|v| v.as_str()).map(|path| {
        match aimed(s, path) {
            Err(why) => serde_json::json!({ "unaimed": why }),
            Ok(a) => {
                let xy = |p: [f64; 3]| {
                    let q = project(p);
                    [q.x, q.y]
                };
                let eye = camera.ray(0.0, 0.0, &framing, aspect).origin;
                let front = editor_core::pick::facing(a.target.extent, a.target.place, eye);
                let faces: Vec<serde_json::Value> = front
                    .iter()
                    .map(|(f, c)| {
                        let [x, y] = xy(*c);
                        serde_json::json!([x, y, f.spelled()])
                    })
                    .collect();
                // A face turned away is an outline only: a fill on it would read as the face in
                // front.
                let mut quads: Vec<serde_json::Value> = Vec::new();
                let mut edges: Vec<serde_json::Value> = Vec::new();
                match editor_core::pick::stated(&s.text, path) {
                    Some(editor_core::pick::Stated::Face { face, patch }) => {
                        let seen = front.iter().any(|(f, _)| *f == face);
                        let whole = a.target.patch_corners(face, a.target.whole(face));
                        quads.push(serde_json::json!([whole.map(xy), seen, false]));
                        if let Some(p) = patch {
                            let corners = a.target.patch_corners(face, p);
                            quads.push(serde_json::json!([corners.map(xy), seen, true]));
                        }
                    }
                    Some(editor_core::pick::Stated::Cells { from, to }) => {
                        let c = a.target.cells_corners(from, to);
                        for (i, j) in editor_core::EDGES {
                            let ([x1, y1], [x2, y2]) = (xy(c[i]), xy(c[j]));
                            edges.push(serde_json::json!([x1, y1, x2, y2]));
                        }
                    }
                    None => {}
                }
                serde_json::json!({
                    "faces": faces, "quads": quads, "edges": edges,
                    "hint": editor_core::pick::hint(a.placing),
                })
            }
        }
    });

    let eye = camera.ray(0.0, 0.0, &framing, aspect).origin;
    let cut = cut.map(|(s, mm)| {
        serde_json::json!({
            "axis": (["x", "y", "z"][s.axis]), "above": s.above, "mm": mm,
            "range": [bounds[s.axis] * 1e3, bounds[s.axis + 3] * 1e3], "said": s.said(),
        })
    });

    give(
        serde_json::json!({
            "lines": lines, "dots": dots, "labels": labels, "notes": notes,
            "caps": caps, "caps_over": !kept(eye), "section": cut,
            "readings": readings, "t": t, "clock": clock(s.run.as_ref(), t),
            "colourings": colourings, "aim": aim,
            "camera": { "azimuth": camera.azimuth, "elevation": camera.elevation,
                        "distance": camera.distance, "scale": camera.scale },
        })
        .to_string(),
    )
}

/// The world a paint frames: the scene's geometry, widened by whatever the run reached — an orbit's
/// bodies live far outside any placed extent. `None` when there is nothing to place.
fn bounds_of(s: &State) -> Option<[f64; 6]> {
    let mut bounds = s.checked.bounds;
    if let Some(run) = &s.run {
        if let Some(f) = run.frames.first() {
            for p in &f.panels {
                bounds = Some(union(bounds, p.world_bounds()));
            }
        }
    }
    bounds
}

/// A request's section, and where it is in millimetres as the page is told it: a plane written out,
/// or an axis alone, which cuts through the middle of `bounds`.
///
/// The middle goes through the same words a page would send back, so the plane it is told is the
/// plane that was drawn: a middle in metres, returned in millimetres and read again, can come back
/// one rounding away, and through an odd number of layers the middle is a layer of cell centres,
/// which that rounding keeps or drops.
fn cut_of(word: &str, bounds: [f64; 6]) -> Option<(viewer_core::Section, f64)> {
    let word = if word.contains(',') {
        word.to_string()
    } else {
        let axis = match word.trim_start_matches(['+', '-']) {
            "x" => 0,
            "y" => 1,
            "z" => 2,
            _ => return None,
        };
        format!("{word},{}", 0.5 * (bounds[axis] + bounds[axis + 3]) * 1e3)
    };
    let mm = word.split_once(',')?.1.trim().parse().ok()?;
    Some((viewer_core::Section::read(&word)?, mm))
}

/// The camera a request states, over `bounds`, fitted to them when it asks. One function for the
/// paint and the pointer, so what is drawn is what is hit.
fn camera_of(
    req: &serde_json::Value,
    bounds: [f64; 6],
    aspect: f64,
    fit: bool,
) -> (viewer_core::Camera, viewer_core::Framing) {
    let num = |k: &str, d: f64| req.get(k).and_then(|v| v.as_f64()).unwrap_or(d);
    let framing = viewer_core::Framing::of(bounds);
    let mut camera = viewer_core::Camera {
        azimuth: num("azimuth", 0.7),
        elevation: num("elevation", 0.4),
        distance: num("distance", 2.5),
        scale: num("scale", 1.0),
    };
    if fit {
        camera.fit(bounds, &framing, aspect, 0.85);
    }
    (camera, framing)
}

/// An entry the page is pointing at, resolved against the scene last checked.
struct Aimed {
    target: editor_core::pick::Target,
    key: String,
    index: usize,
    placing: editor_core::pick::Placing,
}

/// The entry at `path`, with its domain's grid, or why it cannot be pointed at — in the native
/// editor's words, from the same functions.
fn aimed(s: &State, path: &str) -> Result<Aimed, String> {
    let placing = editor_core::pick::placing_of(&s.text, path)
        .ok_or_else(|| format!("{path} is not an entry of this scene that says where it is"))?;
    let (domain, key, index) = editor_core::pick::entry_of(path)
        .ok_or_else(|| format!("{path} is not an entry of this scene"))?;
    let target = s
        .checked
        .targets
        .iter()
        .find(|t| t.name == domain)
        .cloned()
        .ok_or_else(|| editor_core::pick::no_grid(&domain))?;
    Ok(Aimed {
        target,
        key,
        index,
        placing,
    })
}

/// **Point at the model**: what the pointer is over, and what a click or a shift-drag there writes.
///
/// Takes the camera as [`pantometry_draw`] does, `aim` — the path of an entry that says where, one
/// of `places` from [`pantometry_check`] — and `at`, the pointer in the projection's normalised
/// units, which is `pantometry_draw`'s mapping read backwards. `act` is one of:
///
/// - `"hover"`: returns `over`, the face and cell under the pointer as the native readout says
///   them, and `cell`, the four corners of that cell on the face; neither when it is over nothing;
/// - `"click"`: sets the entry's `face` to the one under the pointer;
/// - `"outline"` and `"drag"`, with `to`, where the pointer is now: the patch a shift-drag from `at`
///   spans on the face it began on — `outline` returns its corners and writes nothing, `drag`
///   writes it, as a patch on a cooled face and as the box's footprint for a heat source or a
///   region.
///
/// A write returns `text`, the whole scene with the edit made, and `said`, the status line; the
/// page puts the text in its box and checks it, which is what makes the edit the module's to
/// keep. A click that writes nothing returns `said` alone, and `refused: true` when it was refused
/// rather than already so. Every word is `editor_core::pick`'s, which the native viewport calls.
///
/// # Safety
///
/// `ptr` must be valid for `len` bytes of UTF-8 JSON.
#[no_mangle]
pub unsafe extern "C" fn pantometry_point(ptr: *const u8, len: usize) -> *mut u8 {
    let req: serde_json::Value = match serde_json::from_str(&borrow(ptr, len)) {
        Ok(v) => v,
        Err(e) => return give(serde_json::json!({ "error": e.to_string() }).to_string()),
    };
    let s = state();
    let Some(path) = req.get("aim").and_then(|v| v.as_str()) else {
        return give(serde_json::json!({ "error": "no entry is being pointed at" }).to_string());
    };
    let a = match aimed(s, path) {
        Ok(a) => a,
        Err(why) => return give(serde_json::json!({ "unaimed": why }).to_string()),
    };
    let Some(bounds) = bounds_of(s) else {
        return give(
            serde_json::json!({ "unaimed": editor_core::pick::no_grid(&a.target.name) })
                .to_string(),
        );
    };
    let aspect = req
        .get("aspect")
        .and_then(|v| v.as_f64())
        .unwrap_or(1.0)
        .max(1e-6);
    let (camera, framing) = camera_of(&req, bounds, aspect, false);
    let point = |k: &str| {
        let xy = req.get(k)?.as_array()?;
        Some((xy.first()?.as_f64()?, xy.get(1)?.as_f64()?))
    };
    let ray = |(x, y): (f64, f64)| camera.ray(x, y, &framing, aspect);
    let xy = |p: [f64; 3]| {
        let q = camera.project(p, &framing, aspect);
        [q.x, q.y]
    };
    let hit = point("at").and_then(|at| a.target.hit(&ray(at)));
    let hint = editor_core::pick::hint(a.placing);
    let what = editor_core::pick::named(&a.target.name, &a.key, a.index);
    let wrote =
        |result: Result<Option<(String, String)>, String>, note: Option<String>| match result {
            Ok(Some((text, said))) => serde_json::json!({ "text": text, "said": said }),
            Ok(None) => serde_json::json!({ "said": editor_core::pick::already(&what, note) }),
            Err(why) => serde_json::json!({ "said": why, "refused": true }),
        };
    use editor_core::pick::Placing;
    let out = match req.get("act").and_then(|v| v.as_str()).unwrap_or("hover") {
        "hover" => match hit {
            Some(h) => {
                let [u, v] = a.target.on(h.face, a.target.cell_at(h.local));
                let cell = a
                    .target
                    .patch_corners(h.face, ([u, v], [u + 1, v + 1]))
                    .map(xy);
                serde_json::json!({
                    "over": a.target.readout(a.placing, &h), "cell": cell, "hint": hint,
                })
            }
            None => serde_json::json!({ "hint": hint }),
        },
        "click" => match (hit, a.placing) {
            (None, _) => serde_json::json!({ "said": editor_core::pick::missed(&a.target) }),
            (Some(_), Placing::Cells) => {
                serde_json::json!({ "said": editor_core::pick::cells_need_a_drag(&a.target) })
            }
            (Some(h), Placing::Face | Placing::FacePatch) => {
                let set =
                    editor_core::pick::set_face(&s.text, &a.target, &a.key, a.index, h.face, None);
                // Read before the edit is taken in: the note is about the file as it stands when
                // nothing is written.
                let note = editor_core::pick::area_note(&s.text, &a.target, &a.key, a.index);
                wrote(set, note)
            }
        },
        act @ ("outline" | "drag") => {
            // A box stays on the face it was begun on, so its end is the ray against that face's
            // plane, held to the face: a pointer past the edge is the edge.
            let end = hit.zip(point("to")).and_then(|(h, to)| {
                let e =
                    editor_core::pick::on_plane(a.target.extent, a.target.place, h.face, &ray(to))?;
                Some((h, e))
            });
            match end {
                None => serde_json::json!({ "said": editor_core::pick::missed(&a.target) }),
                Some((h, e)) => {
                    let patch = a.target.patch_across(h.face, h.local, e);
                    if act == "outline" {
                        serde_json::json!({
                            "outline": a.target.patch_corners(h.face, patch).map(xy),
                        })
                    } else {
                        let set = match a.placing {
                            Placing::Face | Placing::FacePatch => editor_core::pick::set_face(
                                &s.text,
                                &a.target,
                                &a.key,
                                a.index,
                                h.face,
                                Some(patch),
                            ),
                            Placing::Cells => editor_core::pick::set_cells(
                                &s.text, &a.target, &a.key, a.index, h.face, patch,
                            ),
                        };
                        wrote(set, None)
                    }
                }
            }
        }
        other => serde_json::json!({ "error": format!("no such act: {other}") }),
    };
    give(out.to_string())
}

/// A chart or a diagram as the page paints it: `strokes` as `[points, colour, width]`, `discs` as
/// `[centre, radius, fill, outline]` and `texts` as `[at, text, anchor, colour]`, in the drawing's
/// own pixels and painting order.
fn drawing(d: &editor_core::chart::Drawing) -> serde_json::Value {
    use editor_core::chart::Anchor;
    let hex = |c: [u8; 3]| format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2]);
    let strokes: Vec<serde_json::Value> = d
        .strokes
        .iter()
        .map(|s| serde_json::json!([s.points, hex(s.colour), s.width]))
        .collect();
    let discs: Vec<serde_json::Value> = d
        .discs
        .iter()
        .map(|c| serde_json::json!([c.centre, c.radius, c.fill.map(hex), hex(c.outline)]))
        .collect();
    let texts: Vec<serde_json::Value> = d
        .texts
        .iter()
        .map(|t| {
            let anchor = match t.anchor {
                Anchor::Left => "left",
                Anchor::Right => "right",
                Anchor::Top => "top",
                Anchor::TopLeft => "top-left",
                Anchor::TopRight => "top-right",
                Anchor::Bottom => "bottom",
                Anchor::BottomLeft => "bottom-left",
                Anchor::BottomRight => "bottom-right",
            };
            serde_json::json!([t.at, t.text, anchor, hex(t.colour)])
        })
        .collect();
    serde_json::json!({ "strokes": strokes, "discs": discs, "texts": texts })
}

/// **A parametric sweep, a value at a time.** One number of the scene, a run per value, and the
/// readings of each run's last frame against it — `editor_core::sweep`, which the native window
/// and `pantometry sweep` call too.
///
/// A page has one thread and a run blocks it, so the module does not loop: `start` keeps the
/// sweep, each `step` runs one value and returns, and the page asks for the next after it has
/// painted. That is what lets it show `2 of 5` and offer a Stop that takes effect between values,
/// as the native window's background thread does.
///
/// Takes `{act, …}`:
/// - `list` — `{parameters, chosen, now, range}`: every number the scene last checked states, the
///   one to offer (`pointer` while it is still there), what it is now, and the range to start it
///   at, `{from, to, count}`.
/// - `values` with `{pointer, from, to, count, log, listed}` — `{values, said}`, what a sweep
///   would run, or `{error}`.
/// - `start`, the same — `{label, asked, said}`, or `{error}` and the last sweep kept. The scene
///   and the uploaded files are taken as they are now.
/// - `step` — `{ran, asked, done, value, refused}` after running the next value, or `{done}`
///   when there is none.
/// - `stop` — no further value runs; `{ran, asked, ended}`.
/// - `view` with `{column, width, height}` — the sweep that ran: `{label, unit, asked, ran,
///   running, ended, columns, pick, reported, untabulated, rows, chart, nothing}`, the rows as
///   `[value, what it read, refused]` and the chart in the page's pixels.
/// - `csv` — `{csv, name}`, the table as `pantometry sweep` writes it.
///
/// **A run that panics stops the sweep here.** The native sweep catches a panic and keeps it as
/// that value's answer; `wasm32-unknown-unknown` aborts on one instead, and the module traps.
///
/// # Safety
///
/// `ptr` must be valid for `len` bytes of UTF-8 JSON.
#[no_mangle]
pub unsafe extern "C" fn pantometry_sweep(ptr: *const u8, len: usize) -> *mut u8 {
    use editor_core::sweep;
    let req: serde_json::Value = match serde_json::from_str(&borrow(ptr, len)) {
        Ok(v) => v,
        Err(e) => return give(serde_json::json!({ "error": e.to_string() }).to_string()),
    };
    let text_of = |k: &str| {
        req.get(k)
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string()
    };
    let num = |k: &str, d: f64| req.get(k).and_then(|v| v.as_f64()).unwrap_or(d);
    let s = state();
    let act = text_of("act");
    // The values a request asks for, by the window's own reading of its inputs.
    let wanted = |s: &State| -> Result<(sweep::Parameter, Vec<f64>), String> {
        let pointer = text_of("pointer");
        let p = sweep::parameters(&s.text)
            .into_iter()
            .find(|p| p.pointer == pointer)
            .ok_or_else(|| format!("the scene states no number at {pointer:?} to sweep"))?;
        let values = sweep::wanted(
            &s.text,
            &p,
            num("from", f64::NAN),
            num("to", f64::NAN),
            num("count", 0.0).max(0.0) as usize,
            req.get("log").and_then(|v| v.as_bool()).unwrap_or(false),
            &text_of("listed"),
        )?;
        Ok((p, values))
    };
    let out = match act.as_str() {
        "list" => {
            let params = sweep::parameters(&s.text);
            let pointer = text_of("pointer");
            let chosen = sweep::chosen(&params, Some(pointer.as_str()).filter(|p| !p.is_empty()));
            let listed: Vec<serde_json::Value> = params
                .iter()
                .map(|p| {
                    serde_json::json!({
                        "pointer": p.pointer, "label": p.label, "unit": p.unit,
                        "now": p.now, "integral": p.integral,
                    })
                })
                .collect();
            match chosen {
                Some(c) => {
                    let (from, to, count) = sweep::range_for(c);
                    serde_json::json!({
                        "parameters": listed,
                        "chosen": c.pointer,
                        "now": format!("now {} {}", editor_core::short(c.now), c.unit).trim_end(),
                        "range": { "from": from, "to": to, "count": count },
                    })
                }
                None => serde_json::json!({
                    "parameters": listed,
                    "chosen": null,
                    "nothing": "this scene states no number to sweep — it has to parse first",
                }),
            }
        }
        "values" => match wanted(s) {
            Ok((p, v)) => serde_json::json!({ "values": v, "said": sweep::preview(&v, p.unit) }),
            Err(e) => serde_json::json!({ "error": e }),
        },
        "start" => match wanted(s) {
            Ok((p, values)) => {
                let said = sweep::preview(&values, p.unit);
                let out = serde_json::json!({
                    "label": p.label, "asked": values.len(), "said": said,
                });
                s.sweep = Some(Sweep {
                    text: s.text.clone(),
                    files: s.files.clone(),
                    parameter: p,
                    values,
                    points: Vec::new(),
                    stopped: false,
                });
                out
            }
            Err(e) => serde_json::json!({ "error": e }),
        },
        "step" => match s.sweep.as_mut() {
            None => serde_json::json!({ "error": "no sweep has started" }),
            Some(w) => {
                let k = w.points.len();
                match w.values.get(k).copied().filter(|_| !w.stopped) {
                    None => serde_json::json!({
                        "done": true, "ran": k, "asked": w.values.len(),
                    }),
                    Some(v) => {
                        let p = sweep::run_point(&w.text, &w.parameter.pointer, v, &w.files);
                        let refused = p.error.clone();
                        w.points.push(p);
                        serde_json::json!({
                            "ran": k + 1, "asked": w.values.len(),
                            "done": k + 1 == w.values.len(), "value": v, "refused": refused,
                        })
                    }
                }
            }
        },
        "stop" => match s.sweep.as_mut() {
            None => serde_json::json!({ "error": "no sweep has started" }),
            Some(w) => {
                w.stopped = true;
                serde_json::json!({
                    "ran": w.points.len(), "asked": w.values.len(),
                    "ended": sweep::ended(&w.points, w.values.len()),
                })
            }
        },
        "view" => match s.sweep.as_ref() {
            None => {
                serde_json::json!({ "none": "no sweep yet: choose a value and a range, and run it" })
            }
            Some(w) => {
                let p = &w.parameter;
                let cols = sweep::columns(&w.points);
                let ran_ok = sweep::ran(&w.points);
                let pick = req
                    .get("column")
                    .and_then(|v| v.as_u64())
                    .map(|k| k as usize)
                    .filter(|k| *k < cols.len())
                    .or_else(|| sweep::moving(&w.points, &cols))
                    .unwrap_or(0);
                let running = !w.stopped && w.points.len() < w.values.len();
                let rows: Vec<serde_json::Value> = w
                    .points
                    .iter()
                    .map(|q| {
                        let (said, refused) = match (&q.error, sweep::at(q, &cols, pick)) {
                            (Some(e), _) => (format!("refused: {e}"), true),
                            (None, Some(v)) => (editor_core::magnitude(v), false),
                            (None, None) => ("not reported at this value".to_string(), false),
                        };
                        serde_json::json!([editor_core::short(q.value), said, refused])
                    })
                    .collect();
                let chart = sweep::chart(p, &w.points, pick)
                    .map(|c| drawing(&c.draw(num("width", 560.0), num("height", 240.0), None)));
                let nothing = (chart.is_none() && !cols.is_empty())
                    .then_some("nothing to chart: no value reported this reading");
                serde_json::json!({
                    "label": p.label,
                    "unit": p.unit,
                    "asked": w.values.len(),
                    "ran": w.points.len(),
                    "running": running,
                    "ended": (!running).then(|| sweep::ended(&w.points, w.values.len())),
                    "columns": cols.iter().map(|c| c.name()).collect::<Vec<_>>(),
                    "pick": pick,
                    "reported": cols.get(pick).filter(|c| c.reported < ran_ok)
                        .map(|c| format!("reported by {} of {ran_ok}", c.reported)),
                    "untabulated": sweep::untabulated(&w.points, &p.label),
                    "head": if p.unit.is_empty() { p.label.clone() } else { format!("{} / {}", p.label, p.unit) },
                    "rows": rows,
                    "chart": chart,
                    "nothing": nothing,
                })
            }
        },
        "csv" => match s.sweep.as_ref() {
            None => serde_json::json!({ "error": "no sweep has run" }),
            Some(w) => serde_json::json!({
                "csv": sweep::csv(&w.parameter.label, &w.points),
                "name": format!("sweep-{}.csv", w.parameter.label),
            }),
        },
        other => serde_json::json!({
            "error": format!("{other:?} is not something a sweep does: list, values, start, step, stop, view or csv")
        }),
    };
    give(out.to_string())
}

/// A value on the run-wide scale as a CSS colour, for the shapes that are not fields.
///
/// `editor_core::value_colour`, which is `pantometry::view::ramp`. This file held the fourth copy
/// of a straight blue-to-red line in sRGB — the native shell had the third — and that line covered
/// 16.6 L\* against the library scale's 74, so it survived neither a greyscale print nor the one
/// colour pair a deficiency collapses. Two shells drawing the same run in different colours is
/// its own answer to whether this belonged here.
fn shade(value: f64, scale: Option<(f64, f64)>) -> String {
    let [r, g, b] = editor_core::value_colour(value, scale);
    format!("rgb({r},{g},{b})")
}

/// A linear colour, which is what the native shader is handed, as the sRGB a canvas takes.
fn encoded(linear: [f32; 3]) -> String {
    let [r, g, b] = linear.map(|c| {
        let c = c.clamp(0.0, 1.0);
        let s = if c <= 0.003_130_8 {
            12.92 * c
        } else {
            1.055 * c.powf(1.0 / 2.4) - 0.055
        };
        (255.0 * s).round() as u8
    });
    format!("rgb({r},{g},{b})")
}

/// Union of an optional box with another box.
fn union(a: Option<[f64; 6]>, b: [f64; 6]) -> [f64; 6] {
    match a {
        None => b,
        Some(a) => [
            a[0].min(b[0]),
            a[1].min(b[1]),
            a[2].min(b[2]),
            a[3].max(b[3]),
            a[4].max(b[4]),
            a[5].max(b[5]),
        ],
    }
}
