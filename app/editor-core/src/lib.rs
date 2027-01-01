//! The GUI-free half of the scene editor, for the same reason `viewer-core` is the GUI-free
//! half of the viewer: everything that could be got wrong the same way twice lives where a
//! test can reach it, and the shell is left holding a text box, a canvas and an event loop.
//!
//! What lives here:
//!
//! - **Checking** — the same two steps `pantometry check` runs, parse then build, with the
//!   parse error carried as `line:column` because that is what an editor puts a squiggle
//!   under.
//! - **Placement geometry** — every placed extent as eight posed corners, ready to wireframe,
//!   with the union bounds a camera fits to, and every designed part's triangles posed the same
//!   way. Both go through [`pantometry::core::Pose::point_to_world`], which was written here
//!   before any scene stated a pose and needed no change when one did — and they have to go
//!   through the *same* one, because a part drawn away from its own box is two pictures of one
//!   object with nothing to say which moved. See [`PlacedMesh`].
//! - **Editing** — the inspector's half of the loop: which values a selected row lets a person
//!   change, and the splices that change them in the text without touching any other byte —
//!   a number, a string, a domain added or removed, and a placement, which is the one that
//!   *creates* a key rather than replacing one. See [`edit`] for why they are splices and not a
//!   `Value` round trip.
//! - **The arithmetic behind a handle** — [`drag_along_axis`], which turns a drag on the screen
//!   into a distance along an axis in the world. Here rather than in the shell because it is a
//!   function of a camera and two vectors, and because its error has an *order* that a test can
//!   measure — which is how it was caught moving things 77% of the way.
//! - **Running and verifying** — thin passes over [`World::run`] and
//!   [`pantometry_world::verify::verify`], returning the run's JSON (which `viewer-core` reads)
//!   and the battery's rendered report.
//! - **A chart of the readings**, for a run with nothing to place — see [`chart`]. Both shells
//!   paint the strokes it hands them, so neither computes where a point goes.
//! - **A diagram of a compartment model** above that chart — see [`diagram`]: each compartment a
//!   disc whose area is its volume and whose colour is its concentration, joined by its vessels.
//!
//! # The two halves, and which one this is
//!
//! ARCHITECTURE.md's platform rules split an editor into an authoring half, which is the
//! composition root and may name domains, and an inspection half, which must dispatch on the
//! shape of the data so that an eleventh physics costs no editor edit. This crate is the
//! authoring half's machinery: it consumes `Scene` and `DomainSpec` through `pantometry-world`'s
//! public API — `DomainSpec::placement()` is where domain knowledge already legitimately
//! lives — and hands the shell *shapes*: boxes, points, paths, readings. The shell's painting
//! code never sees a domain name except to label things, which is what keeps the viewport
//! open to domains that do not exist yet.

#![deny(missing_docs)]

pub mod chart;
pub mod diagram;
pub mod edit;
pub mod form;
pub mod pick;
pub mod post;
pub mod sweep;

pub use edit::{
    add_domain, add_domain_json, add_entry, asset_domain, caption, domain_named, drag_along_axis,
    duplicate_entry, editable, pose_of, remove_domain, remove_entry, set_number, set_pose,
    set_text, set_turn, turn_of, Editable, Value, ASSET_EXTENSIONS,
};
pub use form::{form, model, Form, Model, Row};

/// A starting example of every domain the format defines, re-exported so a shell talks to this
/// crate and not past it. See [`pantometry_world::templates`] for how the list is kept in step.
pub use pantometry_world::templates::TEMPLATES;

use pantometry::units::LengthVec;
use pantometry_world::{DomainSpec, Parts, Scene, World};

/// Where a scene's `parts` come from, re-exported so a shell talks to this crate and not past it.
///
/// The native editor has a filesystem and uses [`OnDisk`]; the browser has uploads and uses
/// [`Uploaded`]. Both are the same scene format and the same builder — see [`Parts`].
pub use pantometry_world::{Beside, OnDisk, Uploaded};

/// The material names a scene can use without declaring them, re-exported for a shell's menus.
///
/// Asked for rather than copied: a list of substances typed into a dropdown is a list that drifts,
/// and the failure is a menu offering something the builder then refuses.
pub use pantometry_world::MATERIALS;

/// One placed extent, as the eight corners of its box in world coordinates, in metres.
///
/// Corner order is the binary one — bit 0 is x, bit 1 is y, bit 2 is z, low corner for a
/// clear bit — which is the same order `Camera::fit` walks and the order [`EDGES`] indexes.
#[derive(Clone, Debug, PartialEq)]
pub struct PlacedBox {
    /// The domain this box belongs to, for a label beside the wireframe.
    pub name: String,
    /// Eight corners, `[x, y, z]` each, in metres.
    pub corners: [[f64; 3]; 8],
}

/// One designed part's triangles, posed into world coordinates, in metres.
///
/// The wireframe beside it is the *grid* the part was rasterised onto; this is the part. A
/// staircase and the shape it approximates are different pictures and a person authoring an
/// assembly wants the second one, before there is a run and therefore before there is a field
/// to draw a surface of.
///
/// # Placed the way the rasteriser places it, or not at all
///
/// `Voxels::onto` reads the mesh's coordinates as written — an STL carries absolute positions —
/// against a grid whose origin is the block's local zero, and the *domain* is what a `Pose`
/// moves. So the only transform here is that same pose, and it has to be that one: a mesh drawn
/// a millimetre from its own voxels is two pictures of one part that disagree, which `mesh`'s
/// header calls worse than either being wrong, because nothing says which to believe.
#[derive(Clone, Debug, PartialEq)]
pub struct PlacedMesh {
    /// The domain the part belongs to. The same string [`PlacedBox::name`] carries, so hiding a
    /// domain hides its parts with it rather than leaving them floating over a hidden box.
    pub name: String,
    /// `name/parts[n]` — the site the build's notes and `verify`'s findings already use, so a
    /// reader can carry a rasterisation loss straight to the thing on screen.
    pub site: String,
    /// The file, for a label.
    pub stl: String,
    /// Where the domain's own coordinates sit in the world.
    ///
    /// **Stated, not baked**, which is the convention `Panel::place` established for a run and
    /// which this now shares. A rigid motion loses nothing when it is multiplied into a vertex
    /// list — unlike a box, where it does — so baking would not be *wrong* here. It would be a
    /// second convention in a workspace that has just spent four commits removing one.
    pub place: pantometry::scene::Placed,
    /// Triangles in the **domain's own** metres, three vertices each, wound as the file wound
    /// them. [`PlacedMesh::place`] is where they go.
    pub triangles: Vec<[[f64; 3]; 3]>,
}

/// A ball of a `balls` or a `clumps` domain where it starts, in world metres.
///
/// A body made of balls was drawn by a run and by nothing else, so one being put together was a
/// list of coordinates beside an empty viewport. Drawn from the text, like a designed part, and
/// from a scene the build refuses too: two bodies that start overlapping are refused, and that is
/// when a person wants to see them.
#[derive(Clone, Debug, PartialEq)]
pub struct PlacedBall {
    /// The domain it belongs to.
    pub name: String,
    /// Its row in the tree: `/domains/columns/clumps/0/balls/3`.
    pub path: String,
    /// Its centre.
    pub at: [f64; 3],
    /// Its radius.
    pub radius_m: f64,
}

/// The box around `balls`, each whole, or `None` when there is none.
pub fn around<'a>(balls: impl IntoIterator<Item = &'a PlacedBall>) -> Option<[f64; 6]> {
    balls.into_iter().fold(None, |sum, b| {
        let mut out = sum.unwrap_or([
            f64::INFINITY,
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ]);
        for a in 0..3 {
            out[a] = out[a].min(b.at[a] - b.radius_m);
            out[a + 3] = out[a + 3].max(b.at[a] + b.radius_m);
        }
        Some(out)
    })
}

/// The twelve edges of a box, as index pairs into [`PlacedBox::corners`].
///
/// Written out rather than generated because twelve constant pairs cannot be wrong quietly,
/// and a loop that generates them can — an edge between corners differing in two bits draws a
/// diagonal, and a wireframe with a diagonal in it still looks like geometry.
pub const EDGES: [(usize, usize); 12] = [
    (0, 1),
    (2, 3),
    (4, 5),
    (6, 7), // along x
    (0, 2),
    (1, 3),
    (4, 6),
    (5, 7), // along y
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7), // along z
];

/// What checking the editor's text produced. Every field is present on both success and
/// failure, because an editor redraws from whatever state it has: an error should not blank
/// the viewport that was drawn from the last good parse.
#[derive(Clone, Debug, Default)]
pub struct Checked {
    /// The parse or build error, `None` when the scene is runnable. A parse error leads with
    /// `line:column`, which is what an editor puts a squiggle under.
    pub error: Option<String>,
    /// One line of what the scene is — title, domains, duration, frames — for the header.
    pub summary: Option<String>,
    /// What the build dismissed and why — a stated condition a domain correctly ignored,
    /// with the measurement that earns it. Shown under the summary, because a dismissal
    /// nobody can see is the silence it exists to replace.
    pub notes: Vec<String>,
    /// Every placed extent, posed into world coordinates.
    pub boxes: Vec<PlacedBox>,
    /// Every designed part's triangles, posed the same way. Empty for a scene with no `parts`,
    /// and empty for one whose STLs could not be read — in which case `error` says so, because
    /// this is laid out from the same `files` the build used and fails for the same reasons.
    pub meshes: Vec<PlacedMesh>,
    /// Every ball of every `balls` and `clumps` domain, where it starts. Not in
    /// [`Checked::bounds`], which is what the browser's canvas frames and it draws none of these:
    /// see [`around`].
    pub balls: Vec<PlacedBall>,
    /// The union of every box, `[x0, y0, z0, x1, y1, z1]`, for the camera to fit. `None` when
    /// nothing in the scene has geometry — which the shell must say rather than draw an empty
    /// viewport that reads as "framed on nothing".
    pub bounds: Option<[f64; 6]>,
    /// Every `compartments` domain, laid out as a diagram for the viewport to colour from a run.
    /// Empty for a scene with none, and for one that does not parse.
    pub bodies: Vec<diagram::Body>,
    /// Every domain a click can point at a face or a cell of — a block, a structure — with its
    /// grid and, when the scene built, which of its cells are void. See [`pick`].
    pub targets: Vec<pick::Target>,
    /// What the scene states, as the model tree shows it: every domain and the lists it holds.
    ///
    /// Read from the **JSON**, not from the parsed scene, so a scene the format refuses — an
    /// unknown key, a kind written out of tree — still has a tree to select from while it is
    /// being fixed. Empty only when the text is not JSON at all.
    pub model: form::Model,
}

/// Every designed part a scene names, as triangles in its domain's own frame.
///
/// # Why this is public, and why the STL is read twice
///
/// [`check`] draws these in the editor's viewport and the CLI hands them to `.gltf` and `.usda`,
/// which are two callers with one question. `World::build_with` already read **and** rasterised
/// every one of them, so a second parse is a small fraction of what a build costs, and the
/// alternative — carrying every mesh out of the build — would put a million triangles inside every
/// `World` for the sake of the callers that draw them.
///
/// # What the exporters do with it
///
/// They draw it beside the cells it became. That is the only picture that shows the rasterisation
/// loss instead of printing it: [`pantometry_world::Rasterised`] has reported a volume error per
/// part since parts existed, and a number in a terminal is not a thing a designer looks at.
///
/// It is drawn **uncoloured**, and deliberately so. The solver ran on the cells; a smooth surface
/// tinted from the field would claim a resolution the computation never had, which is the same
/// mistake as renormalising a colour scale per frame in a different dress. The editor already made
/// this decision — see the grey in its viewport, chosen to be unlike any scale in this workspace —
/// and this is the exporters agreeing with it.
///
/// A part whose file is missing or unreadable is **skipped silently here**, because this runs on a
/// scene that may not build; `World::build_with` is where a bad part is refused, and `check` calls
/// it first.
pub fn designed(scene: &Scene, files: &dyn Parts) -> Vec<PlacedMesh> {
    let placed = scene.placements();
    let mut out = Vec::new();
    for spec in &scene.domains {
        let DomainSpec::Block {
            parts, grid_origin, ..
        } = spec
        else {
            continue;
        };
        let placement = placed
            .get(spec.name())
            .copied()
            .unwrap_or_else(|| spec.placement());
        let read: Vec<(usize, &pantometry_world::PartSpec, pantometry::shape::Mesh)> = parts
            .iter()
            .enumerate()
            .filter_map(|(n, part)| {
                let bytes = files.bytes(&part.stl).ok()?;
                // Placed by the builder's own function, so the surface is drawn where its cells are.
                let mesh = part.placed(&bytes).ok()?;
                Some((n, part, mesh))
            })
            .collect();
        // **Drawn in the grid's frame, where the cells are.** The block's cells run from its own
        // corner, and with `grid_origin: "parts"` that corner is not the origin of the STL's
        // coordinates — so the surface is moved by exactly what the builder moved the grid by,
        // through the one function both use. Drawn where the file put it, a part off the origin
        // would float beside the cells it became by the distance of its own corner.
        let meshes: Vec<pantometry::shape::Mesh> = read.iter().map(|(_, _, m)| m.clone()).collect();
        let [ox, oy, oz] = grid_origin.resolve(&meshes);
        for (n, part, mesh) in &read {
            let n = *n;
            let triangles = mesh
                .triangles()
                .iter()
                .map(|t| {
                    // By component rather than by vertex: a `Triangle` holds `glam::DVec3`, which
                    // `pantometry` does not re-export, and adding a dependency to name a type in a
                    // closure signature is the wrong reason to add one.
                    [
                        [t.a.x - ox, t.a.y - oy, t.a.z - oz],
                        [t.b.x - ox, t.b.y - oy, t.b.z - oz],
                        [t.c.x - ox, t.c.y - oy, t.c.z - oz],
                    ]
                })
                .collect();
            out.push(PlacedMesh {
                name: spec.name().to_string(),
                site: format!("{}/parts[{n}]", spec.name()),
                stl: part.stl.clone(),
                place: pantometry::scene::Placed::of(placement.pose),
                triangles,
            });
        }
        // **The shapes, in the same frame.** Their `at_mm` is in the grid's coordinates, which with
        // parts are the parts' — so the same corner comes off them as off a mesh.
        //
        // Only the **filled** ones. A hole drawn as a grey surface is the same picture as a rod of
        // metal, and the viewport cannot shade the two apart; the cells it cut are what shows it.
        let DomainSpec::Block { shapes, .. } = spec else {
            continue;
        };
        for (n, s) in shapes.iter().enumerate() {
            if s.material == pantometry_world::VOID {
                continue;
            }
            // A shape the format refuses has nothing to draw, and the build says why.
            let Ok(shape) = s.primitive("") else {
                continue;
            };
            let triangles = surface(&shape)
                .into_iter()
                .map(|t| t.map(|[x, y, z]| [x - ox, y - oy, z - oz]))
                .collect();
            out.push(PlacedMesh {
                name: spec.name().to_string(),
                site: format!("{}/shapes[{n}]", spec.name()),
                stl: s.shape.as_str().to_string(),
                place: pantometry::scene::Placed::of(placement.pose),
                triangles,
            });
        }
    }
    out
}

/// Segments around a cylinder or a sphere's equator. 48 puts a polygon's flat 0.21% inside the
/// circle it stands for, `1 − cos(π/48)`, which is under a pixel on any viewport this draws.
const AROUND: usize = 48;

/// A [`pantometry::shape::Primitive`]'s surface as triangles, in metres, wound outward.
///
/// [`pantometry::shape::Primitive::mesh`] at 48 sides, the tessellation a cut-cell domain cuts, so
/// what is drawn is a mesh the library itself can measure rather than a second one kept here.
pub fn surface(shape: &pantometry::shape::Primitive) -> Vec<[[f64; 3]; 3]> {
    // Every primitive takes 48 sides, so this refuses only if the library's bounds move, and an
    // empty picture would hide that.
    shape
        .mesh(AROUND)
        .expect("every primitive takes 48 sides")
        .triangles()
        .iter()
        .map(|t| [t.a, t.b, t.c].map(|v| [v.x, v.y, v.z]))
        .collect()
}

/// A point in a domain's own frame, in the world's.
///
/// A thin pass to [`pantometry::scene::Placed::apply`], kept as a free function because the
/// editor's call sites read better without naming the type. It used to be the quaternion sandwich
/// written out again; `viewer-core` holds the only other copy, and that one is paid for -- the wire
/// format is the boundary between the two crates, which `the_wire_format_is_enough` explains.
pub fn place(at: pantometry::scene::Placed, p: [f64; 3]) -> [f64; 3] {
    at.apply(p)
}

/// What an empty viewport says, which depends on **why** it is empty.
///
/// It was one sentence for every case — "nothing in this scene has geometry — sources, lumps and
/// networks are readings, not places; run to see what they report" — and it was wrong twice over
/// for the protein opened from New project: the scene had not checked, because its PDB was not
/// found, and a protein is not a reading, it is forty-six residues that exist once a run places
/// them. Three cases, and each says the one thing that is true of it:
///
/// - the scene does not check, so nothing was laid out and the error is the thing to read;
/// - it checks and has not run, and what it draws — a protein, a fluid, an orbit — only exists once
///   a run has placed it;
/// - it has run and still has nothing to draw — no panel, and no reading to chart either, since a
///   run with readings is drawn as them (see [`chart`]).
///
/// One function for both editors, because two copies of this sentence is how the desktop and the
/// browser would come to say different things about the same scene.
pub fn nothing_to_draw(checks: bool, ran: bool) -> &'static str {
    match (checks, ran) {
        (false, _) => "nothing to draw — the scene does not check, and its error says why",
        (true, false) => {
            "nothing here has a place until it runs — press run to see what it draws or reports"
        }
        (true, true) => {
            "this run has nothing to place and reported no readings to plot against time"
        }
    }
}

/// What the status line says when a run has finished, given how many frames it holds.
///
/// **The count the form asks for, not the count the run holds.** It said `ran: 14 frames` for a
/// scene whose `frames` is 13, because a run keeps its initial condition as frame zero and then
/// captures `frames` more. Both numbers are right, and the reader was shown the one that matches
/// nothing they typed. The slider still runs 0 to 13, and frame zero is the start.
///
/// One function for both editors, for the reason [`nothing_to_draw`] is one.
pub fn ran(held: usize) -> String {
    format!("ran: {} frames after the start", held.saturating_sub(1))
}

/// Parse and build the text, and lay out its geometry.
///
/// The same two steps `pantometry check` runs, in the same order, so the editor and the
/// CLI cannot disagree about what a valid scene is. Geometry is laid out from the *parsed*
/// scene even when the build fails, because "the beam's face count disagrees with the bar's"
/// is exactly when a person wants to be looking at the boxes.
pub fn check(text: &str, files: &dyn Parts) -> Checked {
    let model = form::model(text);
    let scene: Scene = match serde_json::from_str(text) {
        Ok(s) => s,
        Err(e) => {
            return Checked {
                error: Some(format!("{}:{}: {e}", e.line(), e.column())),
                model,
                ..Checked::default()
            }
        }
    };

    // Which cells of each block are void, read off the build while it is here: a cooled face's
    // area is shared among its solid cells, and only the rasteriser knows which those are.
    let mut voids: std::collections::BTreeMap<String, Vec<bool>> = Default::default();
    let (error, notes) = match World::build_with(scene.clone(), files) {
        Ok(world) => {
            for spec in &scene.domains {
                let DomainSpec::Block { cells, .. } = spec else {
                    continue;
                };
                let Some(solid) = world
                    .simulation()
                    .domain_as::<pantometry::thermal::Solid3D>(spec.name())
                else {
                    continue;
                };
                if solid.counts() != (cells[0], cells[1], cells[2]) {
                    continue;
                }
                let mut void = Vec::with_capacity(cells[0] * cells[1] * cells[2]);
                for k in 0..cells[2] {
                    for j in 0..cells[1] {
                        for i in 0..cells[0] {
                            void.push(solid.is_void(i, j, k));
                        }
                    }
                }
                voids.insert(spec.name().to_string(), void);
            }
            (None, world.notes().to_vec())
        }
        Err(e) => (Some(e), Vec::new()),
    };
    let mut out = Checked {
        error,
        notes,
        model,
        summary: Some(format!(
            "{}: {} domain(s), {:.3} s in {} frames",
            scene.title,
            scene.domains.len(),
            scene.duration_s,
            scene.frames
        )),
        ..Checked::default()
    };

    // The scene's own placements, so a pose the file states moves the box on screen — and so
    // this shell and `World` cannot disagree about where anything is.
    let placed = scene.placements();
    // Parts before the extents, because a part is geometry whether or not its domain states a box
    // to wireframe -- and because an assembly is the picture somebody authoring one is looking at.
    out.meshes = designed(&scene, files);
    out.bodies = diagram::bodies(&scene);
    for spec in &scene.domains {
        let placement = placed
            .get(spec.name())
            .copied()
            .unwrap_or_else(|| spec.placement());
        let pose = pantometry::scene::Placed::of(placement.pose);
        for ball in spec.starting_balls() {
            let row = match ball.ball {
                Some(k) => format!("clumps/{}/balls/{k}", ball.entry),
                None => format!("balls/{}", ball.entry),
            };
            out.balls.push(PlacedBall {
                name: spec.name().to_string(),
                path: format!("/domains/{}/{row}", spec.name()),
                at: place(pose, ball.at_m),
                radius_m: ball.radius_m,
            });
        }
        let Some(extent) = placement.extent else {
            continue;
        };
        let (lo, hi) = (extent.min.to_si(), extent.max.to_si());
        let mut corners = [[0.0; 3]; 8];
        for (i, corner) in corners.iter_mut().enumerate() {
            let local = LengthVec::m(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
            let world = placement.pose.point_to_world(local).to_si();
            *corner = [world.x, world.y, world.z];
        }
        out.boxes.push(PlacedBox {
            name: spec.name().to_string(),
            corners,
        });
        let grid = match spec {
            DomainSpec::Block { cells, cell_mm, .. } => Some(("block", *cells, *cell_mm)),
            DomainSpec::Structure { cells, cell_mm, .. } => Some(("structure", *cells, *cell_mm)),
            _ => None,
        };
        if let Some((kind, cells, cell_mm)) = grid {
            // **Solid throughout, when nothing in the file can make a cell void** — no part, no
            // `void` region — which holds whether or not the scene builds. A block with either has
            // its void map from the build or not at all: guessing it solid would write a face's
            // whole grid area where the solver shares it among fewer cells.
            let can_be_void = match spec {
                DomainSpec::Block {
                    parts,
                    regions,
                    shapes,
                    ..
                } => {
                    !parts.is_empty()
                        || regions.iter().any(|r| r.material == pantometry_world::VOID)
                        || shapes.iter().any(|s| s.material == pantometry_world::VOID)
                }
                _ => false,
            };
            let void = voids
                .get(spec.name())
                .cloned()
                .or_else(|| (!can_be_void).then(|| vec![false; cells[0] * cells[1] * cells[2]]));
            out.targets.push(pick::Target {
                name: spec.name().to_string(),
                kind: kind.to_string(),
                extent: [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z],
                cells,
                cell_mm,
                place: pantometry::scene::Placed::of(placement.pose),
                void,
                cut: matches!(
                    spec,
                    DomainSpec::Block {
                        surface: pantometry_world::Surface::Cut,
                        ..
                    }
                ),
            });
        }
    }

    let mut bounds = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for b in &out.boxes {
        for c in &b.corners {
            for a in 0..3 {
                bounds[a] = bounds[a].min(c[a]);
                bounds[a + 3] = bounds[a + 3].max(c[a]);
            }
        }
    }
    // Meshes too, so a domain that states parts and no extent is still framed. A part is inside
    // its grid by construction -- `Voxels::onto` refuses one that is not -- so this widens
    // nothing when both are present, and is the whole of the answer when only the parts are.
    for m in &out.meshes {
        for t in &m.triangles {
            for c in t {
                // In the domain's frame, so the placement has to be applied before a corner is a
                // corner of anything. It used to be baked in and this loop read it straight.
                let w = place(m.place, *c);
                for a in 0..3 {
                    bounds[a] = bounds[a].min(w[a]);
                    bounds[a + 3] = bounds[a + 3].max(w[a]);
                }
            }
        }
    }
    if bounds[0].is_finite() {
        out.bounds = Some(bounds);
    }
    out
}

/// Measure a ladder of grids for the uploaded parts, and say which row to use.
///
/// `pantometry_world::fit` with the shell's own framing: the names come from `files` rather than from a
/// scene, because this is the step *before* there is a scene — somebody has dropped CAD on the
/// window and does not yet know what `cells` and `cell_mm` to write.
pub fn fit(files: &Uploaded, budget_cells: usize, material: &str) -> Result<String, String> {
    let mut parts = Vec::new();
    for name in files.names() {
        let bytes = files.bytes(name)?;
        let mesh = pantometry::shape::Mesh::from_stl(&bytes).map_err(|e| format!("{name}: {e}"))?;
        parts.push((name.to_string(), mesh));
    }
    let fit = pantometry_world::fit::propose(&parts, budget_cells)?;
    let picked = fit.recommended(0.5);
    Ok(serde_json::json!({
        "table": fit.render(),
        "fragment": picked.map(|c| fit.scene_fragment(c, material)),
        "cell_mm": picked.map(|c| c.cell_m * 1e3),
        "cells": picked.map(|c| [c.counts.0, c.counts.1, c.counts.2]),
    })
    .to_string())
}

/// Run the scene and return the run as JSON — the same bytes `pantometry run scene.json out.json`
/// writes, which is the format `viewer-core` reads. A violation is the error, worded by the
/// kernel.
pub fn run(text: &str, files: &dyn Parts) -> Result<String, String> {
    let (title, frames) = run_frames(text, files)?;
    Ok(pantometry::view::to_json(&title, &frames))
}

/// The scene's title and its frames, run: what [`run`] writes out, before it is written out.
///
/// One place, so the run button and a sweep's points are one run. The sweep reads its readings
/// here rather than back out of [`run`]'s JSON, which writes seven significant figures — enough for
/// a picture and not for a table a design is read off.
pub(crate) fn run_frames(
    text: &str,
    files: &dyn Parts,
) -> Result<(String, Vec<pantometry_world::Frame>), String> {
    let scene: Scene =
        serde_json::from_str(text).map_err(|e| format!("{}:{}: {e}", e.line(), e.column()))?;
    let title = scene.title.clone();
    let mut world = World::build_with(scene, files)?;
    let frames = world.run().map_err(|v| {
        format!(
            "the audit stopped the run at t = {:.4} s: {v}",
            world.time().to_si()
        )
    })?;
    Ok((title, frames))
}

/// How a streamed run ended, when it did not fail.
///
/// Its own type rather than a bare `Ok(())`, because a stopped run and a finished one must
/// not be confusable: a partial run that reads as complete is a picture of something that did
/// not happen, which is this workspace's oldest failure shape wearing a scrub slider.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RunEnd {
    /// Every frame the scene asked for was captured.
    Finished,
    /// The stop flag was raised between frames; what was emitted is a prefix, and the caller
    /// must say so wherever the frames are shown.
    Stopped,
}

/// One payload of a streaming run.
///
/// Both are a complete, readable run — `viewer-core` parses either — and they differ in what a
/// shell does with them, which is why they are two variants and not a string whose meaning
/// depends on where it arrived.
#[derive(Clone, Debug, PartialEq)]
pub enum Streamed {
    /// A run holding **only the frame captured since the last payload**. Append its frames.
    Frame(String),
    /// The finished run, framing settled. Replaces everything appended; byte-identical to
    /// what [`run`] returns for the same text.
    Whole(String),
}

/// Run the scene, emitting each captured frame as it is taken, and the settled run at the end.
///
/// This is what makes a run **watchable while it happens**: each [`Streamed::Frame`] is one new
/// frame, which a shell appends, and the [`Streamed::Whole`] at the end is byte-identical to what
/// [`run`] returns for the same text, which the tests pin — `the_two_run_paths_are_one_run`,
/// which measured them at 15459 bytes against 15463 before this path learned to read `window_s`.
/// Frames are the run *unsettled*: `settle_framing` runs once at the end, exactly as
/// [`World::run`] does, so a shell scrubbing mid-run sees each frame's own framing and the
/// picture settles when the run does — the honest rendering of a run that is not finished yet.
///
/// **This emitted the whole run so far after every frame**, which is quadratic in the frame
/// count. The cavity scene captures 1600 frames into a 38.5 MB run, so watching it serialised
/// about 31 GB, and the test that streams every scene took 26 minutes where running them all
/// takes under two. Each frame's JSON depends on that frame alone — the header is the format
/// and the title — so a run of one frame, appended, is the same run.
///
/// `stop` is read between frames. A violation still emits nothing extra: the frames already
/// emitted stand, and the error carries the kernel's own words, so a shell can leave the
/// partial run on screen *beside* the reason it ended — which is precisely the view somebody
/// debugging a violation wants.
pub fn run_streaming(
    text: &str,
    files: &dyn Parts,
    stop: &std::sync::atomic::AtomicBool,
    emit: impl FnMut(Streamed),
) -> Result<RunEnd, String> {
    run_streaming_kept(text, files, stop, emit).map(|ran| ran.end)
}

/// What a streamed run ran and what it captured, kept for a shell that writes it out.
///
/// The JSON a shell is streamed carries seven significant figures, which is enough for a picture
/// and not for a file whose point is the numbers: a `.vtm` written from that JSON would hold the
/// run rounded. So the frames themselves come back, the ones [`Streamed::Whole`] was written
/// from, beside the scene that produced them.
#[derive(Debug)]
pub struct Ran {
    /// Finished, or stopped between frames.
    pub end: RunEnd,
    /// The scene as it was parsed when the run started — not the text in a buffer since edited.
    pub scene: Scene,
    /// Every frame captured: the settled whole when [`RunEnd::Finished`], a prefix with each
    /// frame's own framing when [`RunEnd::Stopped`].
    pub frames: Vec<pantometry_world::Frame>,
}

/// [`run_streaming`], handing back the scene and its frames as well — see [`Ran`].
pub fn run_streaming_kept(
    text: &str,
    files: &dyn Parts,
    stop: &std::sync::atomic::AtomicBool,
    mut emit: impl FnMut(Streamed),
) -> Result<Ran, String> {
    use std::sync::atomic::Ordering;

    let scene: Scene =
        serde_json::from_str(text).map_err(|e| format!("{}:{}: {e}", e.line(), e.column()))?;
    let title = scene.title.clone();
    let mut world = World::build_with(scene.clone(), files)?;
    // **Steps are physics and frames are pictures**, and this took `duration_s / frames` as its
    // step — which ignores [`Scene::window_s`](pantometry_world::Scene::window_s), the key that
    // exists so the step can be shorter than a frame. Any scene using it for what it is for ran
    // one experiment here and a different one in [`run`]. The paragraph above claimed the last
    // payload was byte-identical to `run`'s "which the tests pin", and nothing pinned it: the only
    // test on this path checked that the JSON *reads back*. Measured at 15459 bytes against 15463
    // on a scene whose window is a quarter of its frame, and the first frame identical to the same
    // scene with no window at all — the step was never shortened.
    //
    // The schedule below is `World::run`'s, step for step: `steps` whole steps of
    // `duration_s / steps`, photographed at `round(i * steps / frames)` by the same integer
    // arithmetic, so two runs of one scene take the same path whichever call made them.
    let steps = world.steps();
    let dt = pantometry::units::Time::from_si(scene.duration_s / steps as f64);

    let mut frames = vec![world.capture()];
    emit(Streamed::Frame(pantometry::view::to_json(&title, &frames)));
    let mut taken = 0usize;
    for i in 1..=scene.frames {
        if stop.load(Ordering::Relaxed) {
            return Ok(Ran {
                end: RunEnd::Stopped,
                scene,
                frames,
            });
        }
        let want = (i * steps).div_ceil(scene.frames);
        for _ in taken..want {
            world.advance(dt).map_err(|v| {
                format!(
                    "the audit stopped the run at t = {:.4} s: {v}",
                    world.time().to_si()
                )
            })?;
        }
        taken = want;
        frames.push(world.capture());
        emit(Streamed::Frame(pantometry::view::to_json(
            &title,
            &frames[frames.len() - 1..],
        )));
    }
    pantometry::scene::settle_framing(&mut frames);
    emit(Streamed::Whole(pantometry::view::to_json(&title, &frames)));
    Ok(Ran {
        end: RunEnd::Finished,
        scene,
        frames,
    })
}

/// Run the verification battery and return its rendered report, with the findings count so
/// the shell can be as loud as the CLI's exit code.
pub fn verify(text: &str, deep: bool, files: &dyn Parts) -> Result<(String, usize), String> {
    let scene: Scene =
        serde_json::from_str(text).map_err(|e| format!("{}:{}: {e}", e.line(), e.column()))?;
    let battery = pantometry_world::verify::verify_with(&scene, deep, files)?;
    Ok((battery.render(), battery.findings.len()))
}

/// One drawn cell of a field: where it is in the world, and what colour it is.
///
/// World space and no camera, deliberately. Two shells draw these now — the native window and
/// the browser — and the projection is `viewer-core`'s in both, so what lives here is the half
/// that could be got wrong the same way twice: **where the samples sit inside the placed box,
/// and what colour a value is.** The camera was already shared for that reason; this is the
/// same argument one layer along.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Splat {
    /// Where, in world metres.
    pub at: [f64; 3],
    /// Colour and coverage, straight sRGB with an alpha.
    pub rgba: [u8; 4],
}

/// What a field's splats are, and the sentence a reader needs beside them.
#[derive(Clone, Debug)]
pub struct Splatted {
    /// The cells to draw, in grid order. A shell projects, sorts by depth and paints.
    pub splats: Vec<Splat>,
    /// Cells skipped per axis. One means every cell is drawn.
    pub stride: usize,
    /// Whether the colours are Planck's or the conventional ramp — see [`field_splats`].
    pub physical: bool,
    /// Whether the conventional ramp used was the diverging one, so a shell's colour bar can say
    /// so and label its ends with the deflection rather than with the data's range.
    pub signed: bool,
    /// The note the canvas must carry, saying which of the two a reader is looking at.
    pub note: &'static str,
}

/// How a field's values become colours: the decision, made once and shared.
///
/// Two callers need it and must not disagree — [`field_splats`], which the flat painter used, and
/// [`field_shell`], which the shaded viewport uses. The decision is not a preference: whether a
/// field glows is a fact about its temperature, and a viewport that answered it differently from
/// the picture beside it would be showing two physics.
#[derive(Clone, Debug)]
pub struct Colouring {
    /// Whether the colours are Planck's rather than a ramp.
    physical: bool,
    /// The glow fraction of the hottest cell, which brightness is relative to.
    peak_glow: f64,
    /// How to read a value as kelvin, or `None` if the unit is not a temperature.
    kelvin_offset: Option<f64>,
    scale: Option<(f64, f64)>,
    signed: bool,
}

impl Colouring {
    /// Decide, from the unit and what the field actually holds.
    ///
    /// The dispatch is on the **unit**, which is data rather than a domain name, so a physics added
    /// next year is coloured correctly with no edit here.
    pub fn of(unit: &str, values: &[f64], scale: Option<(f64, f64)>) -> Colouring {
        let kelvin_offset = match unit {
            "K" => Some(0.0),
            // What the file says, and what `viewer_core::Run::in_celsius` makes either of them.
            "C" => Some(273.15),
            viewer_core::CELSIUS => Some(273.15),
            _ => None,
        };
        let hottest = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let peak_glow = kelvin_offset
            .filter(|_| hottest.is_finite())
            .map_or(0.0, |o| pantometry::view::glow_fraction(hottest + o));
        Colouring {
            physical: peak_glow > 1e-6,
            peak_glow,
            kelvin_offset,
            scale,
            signed: scale_is_signed(scale),
        }
    }

    /// Whether these colours are Planck's. Public because the note a canvas carries depends on it.
    pub fn physical(&self) -> bool {
        self.physical
    }

    /// Whether the ramp in use is the diverging one, so a colour bar can label its ends right.
    pub fn signed(&self) -> bool {
        self.signed
    }

    /// A value's place in the run-wide range, `0..=1`. `0.5` when there is no range.
    pub fn place(&self, v: f64) -> f64 {
        match self.scale {
            Some((lo, hi)) if hi > lo => ((v - lo) / (hi - lo)).clamp(0.0, 1.0),
            _ => 0.5,
        }
    }

    /// The colour of a value, straight sRGB.
    pub fn srgb(&self, v: f64) -> [u8; 3] {
        if self.physical {
            let kelvin = v + self.kelvin_offset.unwrap_or(0.0);
            pantometry::view::blackbody_srgb(kelvin)
        } else {
            value_colour(v, self.scale)
        }
    }

    /// How bright a glowing cell is relative to this field's hottest, `0..=1`.
    ///
    /// A cool corner of a glowing block should be dark rather than merely bluer, which is what a
    /// photograph of it looks like. One for a field that is not glowing: a ramp carries its own
    /// lightness and dimming it would undo the property the ramp was built for.
    pub fn brightness(&self, v: f64) -> f64 {
        if !self.physical {
            return 1.0;
        }
        let kelvin = v + self.kelvin_offset.unwrap_or(0.0);
        (pantometry::view::glow_fraction(kelvin) / self.peak_glow.max(f64::MIN_POSITIVE))
            .clamp(0.0, 1.0)
            .sqrt()
    }

    /// The colour of a value in **linear** RGB, dimmed by [`Colouring::brightness`].
    ///
    /// Linear because a shader interpolates across a triangle and multiplies by a light, and both
    /// of those are wrong in sRGB — the glTF exporter shipped that defect and every export came out
    /// about 2.3× too bright in the midtones.
    pub fn linear(&self, v: f64) -> [f32; 3] {
        let srgb = self.srgb(v);
        let b = self.brightness(v) as f32;
        std::array::from_fn(|a| {
            let c = srgb[a] as f32 / 255.0;
            let linear = if c <= 0.04045 {
                c / 12.92
            } else {
                ((c + 0.055) / 1.055).powf(2.4)
            };
            linear * b
        })
    }

    /// The sentence a canvas must carry, saying which of the two colourings a reader is looking at.
    pub fn note(&self, stride: usize) -> &'static str {
        match (self.physical, stride) {
            (true, 1) => "field: colour is Planck's, not a palette",
            (true, _) => "field: Planck colour, subsampled — see the report for every cell",
            (false, 1) => "field: false colour — nothing here is hot enough to glow",
            (false, _) => "field: false colour, subsampled — see the report for every cell",
        }
    }
}

/// The most cells one field may draw in a frame.
///
/// A 100³ field is a million splats and a painter that stops painting. Past this the field is
/// subsampled with a stride and the note says so — a silently decimated picture is a picture of
/// a coarser simulation than the one that ran.
pub const MAX_SPLATS: usize = 8000;

/// Turn a field panel into cells to draw, coloured by physics where physics gives a colour.
///
/// # Two colourings, and the physics decides which
///
/// A temperature field is drawn in the colour a body at that temperature **actually is** —
/// Planck's law through the CIE matching functions, from [`pantometry::view::colour`] — whenever
/// anything in it is hot enough to emit visible light. That is not a palette: a melting block
/// glows the orange a melting block glows, and nothing here picked it.
///
/// Below that, physics gives no colour. A body at 300 K emits nothing visible and this
/// workspace holds no visible reflectance for it to have instead, so the field falls back to a
/// conventional ramp — which says *more* and *less* and does not pretend to say *looks like* —
/// and [`Splatted::note`] states which, because a false colour mistaken for a real one is a
/// wrong answer that looks right.
///
/// The dispatch is on the panel's **unit**, which is data rather than a domain name, so a
/// physics added next year is coloured correctly with no edit here.
pub fn field_splats(
    corners: &[[f64; 3]; 8],
    counts: (usize, usize, usize),
    lattice: viewer_core::Lattice,
    values: &[f64],
    unit: &str,
    scale: Option<(f64, f64)>,
) -> Splatted {
    let (nx, ny, nz) = counts;
    if nx == 0 || ny == 0 || nz == 0 || values.len() < nx * ny * nz {
        return Splatted {
            splats: Vec::new(),
            stride: 1,
            physical: false,
            signed: false,
            note: "field: the panel's values do not fill its grid — not drawn",
        };
    }

    let colouring = Colouring::of(unit, values, scale);
    let physical = colouring.physical();

    let total = nx * ny * nz;
    let stride = if total > MAX_SPLATS {
        ((total as f64 / MAX_SPLATS as f64).cbrt().ceil() as usize).max(1)
    } else {
        1
    };

    // **Where each sample is, from the one place that knows.** This function carried the walk —
    // corner 0 as origin, `i / (n - 1)` along each axis, non-finite skipped — and then the viewer
    // needed the same thing to draw a field at all. Two copies of *where is sample `i`* are two
    // pictures of one run that can disagree about it, so there is one, in the crate that owns the
    // panel: [`viewer_core::field_points`].
    let mut splats = Vec::new();
    for (at, v) in viewer_core::field_points(corners, counts, lattice, values, stride) {
        // One scale across the whole run, never per frame, for the reason
        // `viewer-core` states.
        let s = colouring.place(v);
        let [r, g, b] = colouring.srgb(v);
        let rgba = if physical {
            [r, g, b, ((colouring.brightness(v) * 235.0) as u8).max(6)]
        } else {
            // Opacity climbs with the value's place in the range, so the quiet bulk
            // of a field clears out of the way. The colour is not computed from
            // that place: a signed field's colour is placed about **zero** and its
            // opacity about the middle of the deflection, and those are not the same
            // point unless the range happens to be symmetric.
            let a = if colouring.signed() {
                (2.0 * s - 1.0).abs()
            } else {
                s
            };
            [r, g, b, (30.0 + 200.0 * a * a) as u8]
        };
        splats.push(Splat { at, rgba });
    }

    Splatted {
        splats,
        stride,
        physical,
        signed: colouring.signed(),
        note: colouring.note(stride),
    }
}

/// A field's boundary as a shaded surface, in world metres, ready for a GPU.
///
/// # Why the boundary and not the cells
///
/// The flat painter drew every cell as a translucent circle sorted far to near. It composites
/// correctly and it reads as a point cloud, which is the criticism the HTML report's first draft
/// earned and the difference between this viewport and the one in usdview. A solid has a surface,
/// and one quad per cell face whose neighbour is absent is that surface: on a solid 9 cubed that is
/// 486 quads against 4374, so 89% of the work was hidden anyway.
///
/// # The geometry is the library's
///
/// [`pantometry::view::mesh::field_surface`] builds it -- the same function that writes glTF and
/// USD, so this viewport cannot disagree with an export about how big a solid is. That arithmetic
/// has been wrong once: a 40 mm cube exported 80 mm across, because a field sampled corner to
/// corner means the end node owns half a cell. A second copy here would be a second chance at it.
///
/// The box may be **placed**, so it is not axis-aligned in general. The mesh is built in the unit
/// cube and mapped through the box's own three axes; the normals are mapped as the cross products
/// of the axis pairs, which is exact for a rotated and non-uniformly scaled box where transforming
/// the normal by the same matrix would not be.
/// # Two surfaces, one mapping
///
/// `level` chooses **which** surface, and nothing else changes. `None` is the boundary of the
/// cells that hold a value — the outside of the object. `Some(v)` is the isosurface where the
/// field reaches `v`, which is a different question: not *where is the block* but *where is it
/// 100 °C*.
///
/// One function rather than two because everything after the mesh is the same, and the part that
/// is the same is the part that has been wrong before: mapping the unit cube through a placed
/// box's own axes, with normals as cross products of the axis pairs. A second copy of that would
/// be a second chance at the 40 mm cube that exported 80 mm across.
pub fn field_shell(
    corners: &[[f64; 3]; 8],
    counts: (usize, usize, usize),
    lattice: viewer_core::Lattice,
    values: &[f64],
    unit: &str,
    scale: Option<(f64, f64)>,
    level: Option<f64>,
) -> Shelled {
    let colouring = Colouring::of(unit, values, scale);
    // **Where the samples are inside the box**, in the unit cube this meshes over. A centred
    // field's values are cell averages with nothing on the boundary, and meshing them corner to
    // corner stretched every block to its faces.
    let unit_cube = pantometry::view::mesh::sampled_box(
        counts,
        [0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        match lattice {
            viewer_core::Lattice::Nodal => pantometry::scene::Lattice::Nodal,
            viewer_core::Lattice::Centred => pantometry::scene::Lattice::Centred,
        },
    );
    let mesh = match level {
        Some(v) => pantometry::view::mesh::isosurface(counts, unit_cube, values, v),
        None => pantometry::view::mesh::field_surface(counts, unit_cube, values),
    };
    if mesh.indices.is_empty() {
        return Shelled {
            positions: Vec::new(),
            normals: Vec::new(),
            colours: Vec::new(),
            source: Vec::new(),
            indices: Vec::new(),
            stride: mesh.stride,
            // A field of one dimension is a graph, not geometry -- `field_surface` says so by
            // returning nothing, and saying nothing here would leave a reader with an empty
            // viewport and no reason for it.
            // **The same condition `field_surface` uses**, not a paraphrase of it. The first
            // spelling here asked whether *any* axis had more than one cell, which a 32-by-1-by-1
            // row of samples satisfies -- so a graph was reported as an empty solid.
            note: if [counts.0, counts.1, counts.2]
                .iter()
                .filter(|&&n| n > 1)
                .count()
                < 2
            {
                "field: one dimension -- a graph, not geometry"
            } else {
                "field: nothing present to draw a surface of"
            },
            physical: colouring.physical(),
            signed: colouring.signed(),
        };
    }

    // The box's origin and three edge vectors. Corner 0 is the low one and bits 0, 1, 2 step one
    // axis each, which is the order `EDGES` is written against.
    let o = corners[0];
    let axis = |c: [f64; 3]| [c[0] - o[0], c[1] - o[1], c[2] - o[2]];
    let e = [axis(corners[1]), axis(corners[2]), axis(corners[4])];

    // The world normal of each local face direction. `+x` faces along `e1 x e2`, and so round,
    // with the sign following the local direction.
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let unit_of = |v: [f64; 3]| {
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if n > 0.0 {
            [(v[0] / n) as f32, (v[1] / n) as f32, (v[2] / n) as f32]
        } else {
            [0.0, 0.0, 1.0]
        }
    };
    let faces = [
        unit_of(cross(e[1], e[2])),
        unit_of(cross(e[2], e[0])),
        unit_of(cross(e[0], e[1])),
    ];

    let mut out = Shelled {
        positions: Vec::with_capacity(mesh.positions.len()),
        normals: Vec::with_capacity(mesh.positions.len()),
        colours: Vec::with_capacity(mesh.positions.len()),
        source: mesh.source.clone(),
        indices: mesh.indices.clone(),
        stride: mesh.stride,
        note: colouring.note(mesh.stride),
        physical: colouring.physical(),
        signed: colouring.signed(),
    };
    for (i, p) in mesh.positions.iter().enumerate() {
        let (u, v, w) = (p[0] as f64, p[1] as f64, p[2] as f64);
        out.positions.push([
            o[0] + e[0][0] * u + e[1][0] * v + e[2][0] * w,
            o[1] + e[0][1] * u + e[1][1] * v + e[2][1] * w,
            o[2] + e[0][2] * u + e[1][2] * v + e[2][2] * w,
        ]);

        // The local normal is one of the six axis directions, so the axis it names is the one
        // whose component is largest, and the sign carries straight through.
        let n = mesh.normals.get(i).copied().unwrap_or([0.0, 0.0, 1.0]);
        let a = (0..3)
            .max_by(|x, y| n[*x].abs().total_cmp(&n[*y].abs()))
            .unwrap_or(2);
        let s = if n[a] < 0.0 { -1.0 } else { 1.0 };
        out.normals
            .push([faces[a][0] * s, faces[a][1] * s, faces[a][2] * s]);

        let value = mesh
            .source
            .get(i)
            .and_then(|c| values.get(*c as usize))
            .copied()
            .unwrap_or(f64::NAN);
        out.colours.push(if value.is_finite() {
            colouring.linear(value)
        } else {
            // A vertex whose cell has no value is not a vertex `field_surface` emits -- a cell has
            // to be present to have a face. Mid-ramp rather than black, so if that ever changes
            // the picture says something instead of drawing a hole.
            colouring.linear(0.0)
        });
    }
    out
}

/// The face a section plane cuts through a field, coloured by the field: what a cut shows.
///
/// [`field_shell`] draws the boundary of the cells that hold a value, so a section through it
/// shows the inside of an empty box — the shell's far walls, and nothing of the field the walls
/// enclose. This is the field on the plane, so the hot spot at the middle of a block is where the
/// cut is looked at.
///
/// **The cells are [`field_shell`]'s.** Each sample owns the box `field_surface` draws for it:
/// its place in the sampled box, half a spacing either side, clipped to that box. Every one the
/// plane passes through contributes its exact cross-section — a polygon of three to six corners,
/// found from where the plane crosses the box's twelve edges — in that sample's colour. So the cut
/// face meets the shell's walls where they are, and a box that is placed or turned is cut through
/// its own cells, because the plane is crossed in the cube the cells are laid out in.
///
/// A cell the plane only touches on its removed side is not drawn, and one it touches on its kept
/// face is, so a plane on the boundary between two layers draws that boundary once. The polygons
/// are moved a millionth of the box toward the kept side, because a face exactly on the plane is
/// on it only to the shader's `f32` and would be half discarded.
///
/// No stride: a cut through `n³` samples has `n²` cells on it, which is the budget the shell's
/// stride was invented to keep a whole surface inside.
pub fn field_cap(
    corners: &[[f64; 3]; 8],
    counts: (usize, usize, usize),
    lattice: viewer_core::Lattice,
    values: &[f64],
    unit: &str,
    scale: Option<(f64, f64)>,
    section: &viewer_core::Section,
) -> Shelled {
    let colouring = Colouring::of(unit, values, scale);
    let mut out = Shelled {
        positions: Vec::new(),
        normals: Vec::new(),
        colours: Vec::new(),
        source: Vec::new(),
        indices: Vec::new(),
        stride: 1,
        note: colouring.note(1),
        physical: colouring.physical(),
        signed: colouring.signed(),
    };
    let (nx, ny, nz) = counts;
    if nx == 0 || ny == 0 || nz == 0 || values.len() < nx * ny * nz {
        return out;
    }
    // Where the samples sit in the unit cube, as `field_shell` hands it to `field_surface`.
    let sampled = pantometry::view::mesh::sampled_box(
        counts,
        [0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        match lattice {
            viewer_core::Lattice::Nodal => pantometry::scene::Lattice::Nodal,
            viewer_core::Lattice::Centred => pantometry::scene::Lattice::Centred,
        },
    );
    let n = [nx, ny, nz];
    // One sample's box along one axis, `field_surface`'s arithmetic: its place, half a spacing
    // either side, clipped to the sampled box; a single sample gets a sliver about the middle.
    let cell = |a: usize, i: usize| -> (f64, f64) {
        let (lo, hi) = (sampled[a], sampled[a + 3]);
        if n[a] > 1 {
            let size = hi - lo;
            let at = lo + size * i as f64 / (n[a] - 1) as f64;
            let half = 0.5 * size / (n[a] - 1) as f64;
            ((at - half).max(lo.min(hi)), (at + half).min(lo.max(hi)))
        } else {
            (lo + 0.5 * (hi - lo) - 1e-3, lo + 0.5 * (hi - lo) + 1e-3)
        }
    };

    // The box: corner 0 and the three edge vectors, as `field_shell` reads them.
    let o = corners[0];
    let edge = |c: [f64; 3]| [c[0] - o[0], c[1] - o[1], c[2] - o[2]];
    let e = [edge(corners[1]), edge(corners[2]), edge(corners[4])];
    let world = |u: [f64; 3]| -> [f64; 3] {
        std::array::from_fn(|k| o[k] + e[0][k] * u[0] + e[1][k] * u[1] + e[2][k] * u[2])
    };
    // Signed distance past the plane, positive on the side that is removed. Affine in the cube's
    // coordinates, so a cell's nearest and furthest corners are found one axis at a time.
    let a = section.axis.min(2);
    let sign = if section.above { 1.0 } else { -1.0 };
    let d0 = sign * (o[a] - section.at);
    let g = [sign * e[0][a], sign * e[1][a], sign * e[2][a]];
    let diagonal = (0..3)
        .map(|k| {
            let s = e[0][k] + e[1][k] + e[2][k];
            s * s
        })
        .sum::<f64>()
        .sqrt();
    let nudge = 1e-6 * diagonal;
    // **Within rounding of the plane is on it.** A plane through the middle of an even number of
    // layers is on the boundary between two, and in `f64` the kept layer's face came out short of
    // it by a rounding, so nothing was cut and the box opened empty. A thousandth of the nudge,
    // which moves the face further than this can, plus what the box's distance from the origin
    // costs the subtraction in `d0`.
    let on = 1e-9 * diagonal + 4.0 * f64::EPSILON * (o[a].abs() + section.at.abs());
    let snapped = |d: f64| if d.abs() <= on { 0.0 } else { d };
    let past = |u: [f64; 3]| snapped(d0 + g[0] * u[0] + g[1] * u[1] + g[2] * u[2]);
    let mut normal = [0.0f32; 3];
    normal[a] = sign as f32;
    // The two world axes the plane spans, for ordering a polygon's corners around its middle.
    let (p, q) = ((a + 1) % 3, (a + 2) % 3);

    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let index = i + nx * (j + ny * k);
                let value = values[index];
                if !value.is_finite() {
                    continue;
                }
                let span = [cell(0, i), cell(1, j), cell(2, k)];
                let (mut lo, mut hi) = (d0, d0);
                for axis in 0..3 {
                    let (x, y) = (g[axis] * span[axis].0, g[axis] * span[axis].1);
                    lo += x.min(y);
                    hi += x.max(y);
                }
                // Through it, or on its kept face — see above.
                if !(snapped(lo) < 0.0 && snapped(hi) >= 0.0) {
                    continue;
                }
                let corner = |bits: usize| -> [f64; 3] {
                    std::array::from_fn(|axis| {
                        if bits >> axis & 1 == 1 {
                            span[axis].1
                        } else {
                            span[axis].0
                        }
                    })
                };
                let mut ring: Vec<[f64; 3]> = Vec::with_capacity(6);
                for from in 0..8usize {
                    for axis in 0..3 {
                        let to = from | 1 << axis;
                        if to == from {
                            continue;
                        }
                        let (u, w) = (corner(from), corner(to));
                        let (du, dw) = (past(u), past(w));
                        // A corner on the plane is a corner of the polygon, once; an edge that
                        // crosses it contributes where it crosses.
                        let hit = if du == 0.0 {
                            Some(u)
                        } else if dw == 0.0 {
                            Some(w)
                        } else if (du < 0.0) != (dw < 0.0) {
                            let t = du / (du - dw);
                            Some(std::array::from_fn(|c| u[c] + t * (w[c] - u[c])))
                        } else {
                            None
                        };
                        if let Some(h) = hit {
                            let at = world(h);
                            if !ring
                                .iter()
                                .any(|r| (0..3).all(|c| (r[c] - at[c]).abs() <= 1e-12 * diagonal))
                            {
                                ring.push(at);
                            }
                        }
                    }
                }
                if ring.len() < 3 {
                    continue;
                }
                let mid: [f64; 3] = std::array::from_fn(|c| {
                    ring.iter().map(|r| r[c]).sum::<f64>() / ring.len() as f64
                });
                ring.sort_by(|x, y| {
                    let ax = (x[q] - mid[q]).atan2(x[p] - mid[p]);
                    let ay = (y[q] - mid[q]).atan2(y[p] - mid[p]);
                    ax.total_cmp(&ay)
                });
                let first = out.positions.len() as u32;
                let colour = colouring.linear(value);
                for mut r in ring.iter().copied() {
                    r[a] -= sign * nudge;
                    out.positions.push(r);
                    out.normals.push(normal);
                    out.colours.push(colour);
                    out.source.push(index as u32);
                }
                for t in 1..ring.len() as u32 - 1 {
                    out.indices.extend([first, first + t, first + t + 1]);
                }
            }
        }
    }
    out
}

/// The most surface vertices one field offers the cursor.
///
/// A readout has to walk its candidates, and a 128 cubed boundary is 200 000 faces and 800 000
/// vertices — a walk per pointer position at sixty frames a second. The old splat path had the same
/// bound for the same reason and called it `MAX_SPLATS`; this is the same idea about a surface, and
/// the readout names the nearest *sampled* vertex rather than pretending to the nearest cell.
pub const MAX_PROBES: usize = 3000;

impl Shelled {
    /// Vertices to offer the cursor, as `(world position, index into the panel's values)`.
    ///
    /// Strided, so a fine field costs the same as a coarse one. Deduplicating by cell would be the
    /// nicer answer and is not free either: a flat-shaded quad has four vertices of one cell, so the
    /// stride is four times coarser than it looks and that is stated rather than hidden.
    pub fn probes(&self) -> Vec<([f64; 3], u32)> {
        if self.positions.is_empty() {
            return Vec::new();
        }
        let stride = self.positions.len().div_ceil(MAX_PROBES).max(1);
        self.positions
            .iter()
            .zip(&self.source)
            .step_by(stride)
            .map(|(p, c)| (*p, *c))
            .collect()
    }
}

/// A field's boundary, mapped into the world.
#[derive(Clone, Debug)]
pub struct Shelled {
    /// Vertex positions in world metres.
    pub positions: Vec<[f64; 3]>,
    /// Unit world normals, one per vertex.
    pub normals: Vec<[f32; 3]>,
    /// Linear RGB, one per vertex, already dimmed by the glow where the colour is Planck's.
    pub colours: Vec<[f32; 3]>,
    /// For each vertex, the index into the panel's values that coloured it -- for a readout.
    pub source: Vec<u32>,
    /// Triangles, three indices to a face.
    pub indices: Vec<u32>,
    /// Cells skipped per axis. One means every cell's faces are drawn.
    pub stride: usize,
    /// The note the canvas must carry.
    pub note: &'static str,
    /// Whether the colours are Planck's.
    pub physical: bool,
    /// Whether the ramp is the diverging one.
    pub signed: bool,
}

/// The colour of a value on a run-wide scale, for a quantity physics gives no colour to.
///
/// **`pantometry::view::ramp`, not a formula written here.** What was here was a straight line in
/// sRGB from blue to red, and both shells kept their own copy of it, so the workspace held four
/// spellings of "cool to warm". Measured over 256 steps, that line covered **16.6 L\*** — 44.1 to
/// 60.7 — against the 74 the library's scale covers. Lightness is where a scale survives a
/// greyscale print, a projector, and the eight per cent of men with a colour-vision deficiency,
/// and a scale carrying its whole signal on the blue-red axis is the one pair those readers
/// cannot separate. Seventy-five of its 255 steps also ran backwards.
///
/// The library's scale is built in CIE LCh with lightness linear in the value, and its properties
/// are pinned by tests there rather than asserted here.
///
/// **Which scale is chosen by the numbers.** A range that straddles zero is a signed quantity —
/// a pressure, a component of **E** — and gets the diverging scale with its neutral at the value
/// **zero**, not at the middle of the range: for -100 to +300 those are a quarter of the scale
/// apart. Anything else gets the sequential one. Nothing here reads the domain's name.
pub fn value_colour(value: f64, scale: Option<(f64, f64)>) -> [u8; 3] {
    let Some((lo, hi)) = scale.filter(|(lo, hi)| hi > lo) else {
        // A panel holding one constant has no scale to place a value on. Mid-ramp rather than
        // invisible: the cell is there and the picture should say so.
        return pantometry::view::ramp::sequential(0.5);
    };
    if pantometry::view::ramp::is_signed(lo, hi) {
        let reach = lo.abs().max(hi.abs()).max(f64::MIN_POSITIVE);
        pantometry::view::ramp::diverging(0.5 + 0.5 * value / reach)
    } else {
        pantometry::view::ramp::sequential((value - lo) / (hi - lo))
    }
}

/// The panel a picture of `drawn` shows: the field named `by` when that is
/// [another field](viewer_core::Panel::of) of `drawn` in this frame, and `drawn` itself otherwise.
///
/// **The other field in place of the panel, never beside it**, for the reason
/// [`viewer_core::Run::drawn`] gives: it is the same solid in the same place, and drawn as well it
/// covers the panel. `None`, a name the frame lacks, and a name that is some other panel's field all
/// fall back to `drawn`, so a choice made on one run can be carried to the next without drawing a
/// stranger's field on this one.
pub fn coloured<'a>(
    frame: &'a viewer_core::Frame,
    drawn: &'a viewer_core::Panel,
    by: Option<&str>,
) -> &'a viewer_core::Panel {
    by.and_then(|by| {
        frame
            .panels
            .iter()
            .find(|p| p.name() == by && p.of() == Some(drawn.name()))
    })
    .unwrap_or(drawn)
}

/// Whether a run-wide scale is a swing about zero, so a shell can say which scale its bar shows.
pub fn scale_is_signed(scale: Option<(f64, f64)>) -> bool {
    scale.is_some_and(|(lo, hi)| hi > lo && pantometry::view::ramp::is_signed(lo, hi))
}

/// The value at a position `u` in `0..=1` along the colour bar, inverting [`value_colour`].
///
/// A bar a reader cannot read a number off is a decoration. For a diverging scale this spans
/// `-reach..=+reach` rather than `lo..=hi`, because that is the range the scale actually covers:
/// it is symmetric by construction and labelling it with the data's range would mislabel it.
pub fn bar_value(u: f64, scale: Option<(f64, f64)>) -> f64 {
    let Some((lo, hi)) = scale.filter(|(lo, hi)| hi > lo) else {
        return 0.0;
    };
    if pantometry::view::ramp::is_signed(lo, hi) {
        let reach = lo.abs().max(hi.abs());
        (2.0 * u - 1.0) * reach
    } else {
        lo + u * (hi - lo)
    }
}

/// Indices of `depths`, furthest from the eye first.
///
/// **Painter's algorithm needs the depth the projection computed, and one shell had one that did
/// not.** `Camera::project` returns a `depth` — "distance from the eye, larger is further" — and
/// the native shell discarded it, then recovered a stand-in by projecting each point a second
/// time one millimetre along **world z** and taking the reciprocal of how far the two landed
/// apart on screen.
///
/// That separation is proportional to how far off the view axis a point is, not to how far away
/// it is. On a 6x6x6 field of splats it ordered **6,026 of 23,220 pairs backwards — 26%** — at the
/// camera the app opened on then, and 13% at today's, which puts `z` up the screen rather than
/// mostly into it. Either way a large share of a translucent volume composited in the wrong order, and worst at the centre of the
/// screen, which is where the object is. The browser shell sorted by the real depth and was
/// right; the native one kept its own copy and was not. This is that copy, written once.
///
/// A `NaN` sorts to the far end rather than panicking: `sort_by` over a partial order containing
/// one is a panic inside a paint loop, and a splat with no depth is a splat to draw first.
pub fn far_to_near(depths: &[f64]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..depths.len()).collect();
    order.sort_by(|&a, &b| {
        let (x, y) = (depths[a], depths[b]);
        y.partial_cmp(&x)
            .unwrap_or_else(|| y.is_nan().cmp(&x.is_nan()))
    });
    order
}

/// A position or a setting, to four significant figures and no trailing zeros: `4.5`, `0.5`,
/// `12.25`.
///
/// Not [`magnitude`], which is for a value and gives every one the same width: a cell centre half
/// a millimetre in read `0.500000`, three times over on one line. Here rather than in a shell so a
/// sweep's values read the same in the native window and the browser.
pub fn short(v: f64) -> String {
    if !v.is_finite() {
        return "-".to_string();
    }
    let a = v.abs();
    if a == 0.0 {
        return "0".to_string();
    }
    if !(1e-3..1e5).contains(&a) {
        return format!("{v:.3e}");
    }
    let mut decimals = 0usize;
    let mut scaled = a;
    while scaled < 1000.0 && decimals < 6 {
        scaled *= 10.0;
        decimals += 1;
    }
    let t = format!("{v:.decimals$}");
    if t.contains('.') {
        t.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        t
    }
}

/// A number with its magnitude intact, for a panel of readings.
///
/// **Significant figures, not decimal places.** The native shell printed readings `{:.4}`, so a
/// cavity holding 3.19e-10 J showed `0.0000` beside a field the same run reported at 921 V/m —
/// the same erasure `readings_csv` was fixed for, and then `to_json`, and now here in the third
/// writer. A scene format spanning nanoseconds to hours and femtojoules to kilowatts has no one
/// scale at which a fixed-point format is right.
pub fn magnitude(v: f64) -> String {
    if !v.is_finite() {
        return "-".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    let a = v.abs();
    if !(1e-3..1e6).contains(&a) {
        format!("{v:.4e}")
    } else if a >= 100.0 {
        format!("{v:.2}")
    } else if a >= 1.0 {
        format!("{v:.4}")
    } else {
        format!("{v:.6}")
    }
}

/// What kind of thing a node in the outliner is.
///
/// Dispatched on the **shape of the data**, never on a domain's name — the same rule the viewport
/// paints by, and the reason an eleventh physics costs no edit here. `Placed` is the exception
/// that proves it: a box a scene declared but no run has filled yet is a shape too.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NodeKind {
    /// The scene itself.
    Scene,
    /// A grouping row with no geometry of its own.
    Group,
    /// A domain the scene states, with its extent when it has one.
    Domain,
    /// A list of entries a domain holds: its cooled faces, its regions, its doses.
    List,
    /// One entry of a list, or of a scene-level map such as `materials`.
    Entry,
    /// A field sampled on a grid.
    Field,
    /// Bodies at positions.
    Points,
    /// Runs of connected points.
    Paths,
    /// A triangle mesh bounding a solid.
    Surface,
    /// A named scalar a domain reports.
    Reading,
}

impl NodeKind {
    /// A short word for the type column, or nothing where the row's own name already says it.
    ///
    /// **The column named the data structure, not the thing.** Scene 29's outliner read `Scene`,
    /// `Group`, `List`, `Entry` and `Scalar` down its right edge, on seventeen of its nineteen
    /// rows: beside `Domains`, `Parts (1)`, `z-min` and `peak`, which say what they are, in words a
    /// reader of the scene uses and those five are not. The column is kept for what a name cannot
    /// say — a domain's kind, and what a run draws: a field, bodies, paths or a surface.
    pub fn label(self) -> &'static str {
        match self {
            NodeKind::Scene
            | NodeKind::Group
            | NodeKind::List
            | NodeKind::Entry
            | NodeKind::Reading => "",
            NodeKind::Domain => "Domain",
            NodeKind::Field => "Field",
            NodeKind::Points => "Bodies",
            NodeKind::Paths => "Paths",
            NodeKind::Surface => "Surface",
        }
    }
}

/// One row of the outliner.
///
/// Flat with parent indices rather than nested, because that is what an immediate-mode shell can
/// walk without allocating a closure per level, and because a stable index is the only selection
/// handle that survives a rebuild — the tree is rebuilt on every check and every streamed frame,
/// and a selection keyed by pointer or by row number would move under the reader's hand.
///
/// The handle is [`Node::path`]: a slash-joined name like `/room/pressure`, stable across
/// rebuilds for as long as the scene calls the thing that.
#[derive(Clone, Debug, PartialEq)]
pub struct Node {
    /// The stable handle, `/`-joined. What a selection is stored as.
    pub path: String,
    /// The name shown in the row.
    pub name: String,
    /// What it is.
    pub kind: NodeKind,
    /// What the type column says when it can say more than [`NodeKind::label`]: a domain's
    /// `kind` as the file spells it, `block` rather than `Domain`. Shown, never dispatched on.
    pub tag: Option<String>,
    /// Index of the parent row, or `None` for the root.
    pub parent: Option<usize>,
    /// How deep to indent.
    pub depth: usize,
    /// The box it occupies in world metres, if it has one.
    pub bounds: Option<[f64; 6]>,
    /// What its values are in, for the inspector's header.
    pub unit: String,
    /// The lines the inspector shows for this row, in order: label and value.
    ///
    /// Built here rather than in the shell because they are the answer to "what is this", and
    /// two shells asking that question should not get two answers.
    pub detail: Vec<(String, String)>,
}

/// The outliner, and what the inspector says about each row.
///
/// Built from the scene's placed extents and, when there is one, the run's panels and readings.
/// A scene that has been checked but not run still has a tree: the boxes are there, and being
/// able to select and inspect one before anything is computed is most of what an outliner is for.
#[derive(Clone, Debug, Default)]
pub struct Tree {
    /// The rows, parents before children, in the order an outliner draws them.
    pub nodes: Vec<Node>,
}

impl Tree {
    /// The row with this path, if it is still in the tree.
    pub fn find(&self, path: &str) -> Option<&Node> {
        self.nodes.iter().find(|n| n.path == path)
    }

    /// Whether `path` is `ancestor` or sits under it, by path prefix.
    ///
    /// A prefix test on `/`-joined names, with the separator required — so `/room` contains
    /// `/room/pressure` and does **not** contain `/roomier`, which a bare `starts_with` would
    /// have said it did.
    pub fn contains(ancestor: &str, path: &str) -> bool {
        path == ancestor
            || (path.starts_with(ancestor) && path.as_bytes().get(ancestor.len()) == Some(&b'/'))
    }
}

fn fmt_box(b: [f64; 6]) -> String {
    format!(
        "({:.4}, {:.4}, {:.4}) .. ({:.4}, {:.4}, {:.4})",
        b[0], b[1], b[2], b[3], b[4], b[5]
    )
}

fn fmt_span(b: [f64; 6]) -> String {
    format!(
        "{} x {} x {}",
        metres(b[3] - b[0]),
        metres(b[4] - b[1]),
        metres(b[5] - b[2])
    )
}

/// A length in metres, on the unit an engineer would say it in.
///
/// Trailing zeros count as trailing only **after a decimal point**: stripping them without that
/// check turns 500 into 5, which captioned a 500 um channel as a 5 um one in the HTML report
/// before it was found.
pub fn metres(m: f64) -> String {
    let a = m.abs();
    let body = |x: f64| {
        let t = format!("{x:.3}");
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t
        }
    };
    if !a.is_finite() {
        "-".to_string()
    } else if a >= 1e4 {
        format!("{m:.3e} m")
    } else if a >= 1.0 || a == 0.0 {
        format!("{} m", body(m))
    } else if a >= 1e-3 {
        format!("{} mm", body(m * 1e3))
    } else if a >= 1e-6 {
        format!("{} um", body(m * 1e6))
    } else {
        // Below a micron, three decimals of one is a nanometre and a molecule is a fraction of
        // that: aspirin, relaxed, is 0.81 x 0.40 x 0.94 nm, and it read `0.001 x 0 x 0.001 um`.
        format!("{} nm", body(m * 1e9))
    }
}

/// Build the outliner from a checked scene and, if there is one, a run.
///
/// A scene that has been checked but never run still has a tree — the placed extents are there,
/// and selecting one to read its size before anything is computed is most of what an outliner is
/// for. A run adds what it actually produced, which is not the same list: a domain can be placed
/// and draw nothing, and a domain with no placement at all can still report scalars.
///
/// `frame` picks which frame's numbers the inspector shows. The **range** it shows is the run's,
/// not the frame's, for the reason the colour scale is: a per-frame range makes a decaying mode
/// look constant.
pub fn tree(checked: &Checked, run: Option<&viewer_core::Run>, frame: usize) -> Tree {
    let mut nodes: Vec<Node> = Vec::new();
    let mut push = |n: Node| -> usize {
        nodes.push(n);
        nodes.len() - 1
    };

    let root = push(Node {
        path: "/".into(),
        name: checked
            .summary
            .as_deref()
            .map(|s| s.split(" \u{2014} ").next().unwrap_or(s).to_string())
            .unwrap_or_else(|| "scene".into()),
        kind: NodeKind::Scene,
        tag: None,
        parent: None,
        depth: 0,
        bounds: checked.bounds,
        unit: String::new(),
        detail: {
            let mut d = vec![
                ("domains".into(), checked.model.domains.len().to_string()),
                (
                    "frames".into(),
                    run.map_or("-".into(), |r| r.frames.len().to_string()),
                ),
            ];
            if let Some(b) = checked.bounds {
                d.push(("bounds".into(), fmt_box(b)));
                d.push(("size".into(), fmt_span(b)));
            }
            if let Some(e) = &checked.error {
                d.push(("error".into(), e.clone()));
            }
            for (i, note) in checked.notes.iter().enumerate() {
                d.push((format!("note {}", i + 1), note.clone()));
            }
            d
        },
    });

    // The scene-level maps of things — declared materials, composites, poses — each a group with a
    // row per entry, so a declared substance has a row to select and a form to change it in.
    for g in &checked.model.groups {
        let group = push(Node {
            path: format!("/scene/{}", g.key),
            name: title_case(&g.key),
            kind: NodeKind::Group,
            tag: None,
            parent: Some(root),
            depth: 1,
            bounds: None,
            unit: String::new(),
            detail: vec![("entries".into(), g.entries.len().to_string())],
        });
        for e in &g.entries {
            push(Node {
                path: format!("/scene/{}/{e}", g.key),
                name: e.clone(),
                kind: NodeKind::Entry,
                tag: None,
                parent: Some(group),
                depth: 2,
                bounds: None,
                unit: String::new(),
                detail: Vec::new(),
            });
        }
    }

    // **Every domain the scene states**, placed or not, and under each the lists it holds. It was
    // every *placed extent*, which left a thermal network or a compartment model out of the tree
    // until a run had reported something about it — and a domain that is not in the tree cannot be
    // selected, so it cannot be changed from anywhere but the text.
    if !checked.model.domains.is_empty() {
        let group = push(Node {
            path: "/domains".into(),
            name: "Domains".into(),
            kind: NodeKind::Group,
            tag: None,
            parent: Some(root),
            depth: 1,
            bounds: checked.bounds,
            unit: String::new(),
            detail: vec![("count".into(), checked.model.domains.len().to_string())],
        });
        for d in &checked.model.domains {
            let placed = checked.boxes.iter().find(|b| b.name == d.name);
            let bb = placed.map(|b| box_of(&b.corners));
            let mut detail = vec![("kind".into(), d.kind.clone())];
            match (placed, bb) {
                (Some(b), Some(bb)) => {
                    detail.push(("bounds".into(), fmt_box(bb)));
                    detail.push(("size".into(), fmt_span(bb)));
                    detail.push(("origin".into(), fmt_point(b.corners[0])));
                }
                _ => detail.push(("extent".into(), "none: it is not at anywhere".into())),
            }
            let row = push(Node {
                path: format!("/domains/{}", d.name),
                name: d.name.clone(),
                kind: NodeKind::Domain,
                tag: Some(d.kind.clone()),
                parent: Some(group),
                depth: 2,
                bounds: bb,
                unit: String::new(),
                detail,
            });
            for l in &d.lists {
                let list = push(Node {
                    path: format!("/domains/{}/{}", d.name, l.key),
                    name: format!("{} ({})", title_case(&l.key), l.entries.len()),
                    kind: NodeKind::List,
                    tag: None,
                    parent: Some(row),
                    depth: 3,
                    bounds: None,
                    unit: String::new(),
                    detail: vec![("entries".into(), l.entries.len().to_string())],
                });
                for (j, e) in l.entries.iter().enumerate() {
                    let entry = push(Node {
                        path: format!("/domains/{}/{}/{j}", d.name, l.key),
                        name: e.clone(),
                        kind: NodeKind::Entry,
                        tag: None,
                        parent: Some(list),
                        depth: 4,
                        bounds: None,
                        unit: String::new(),
                        detail: Vec::new(),
                    });
                    // The lists inside the entry: the balls of a body, one row each.
                    let within = format!("{}/{j}/", l.key);
                    for m in &d.inner {
                        let Some(key) = m.key.strip_prefix(&within) else {
                            continue;
                        };
                        let sub = push(Node {
                            path: format!("/domains/{}/{}", d.name, m.key),
                            name: format!("{} ({})", title_case(key), m.entries.len()),
                            kind: NodeKind::List,
                            tag: None,
                            parent: Some(entry),
                            depth: 5,
                            bounds: None,
                            unit: String::new(),
                            detail: vec![("entries".into(), m.entries.len().to_string())],
                        });
                        for (k, e) in m.entries.iter().enumerate() {
                            push(Node {
                                path: format!("/domains/{}/{}/{k}", d.name, m.key),
                                name: e.clone(),
                                kind: NodeKind::Entry,
                                tag: None,
                                parent: Some(sub),
                                depth: 6,
                                bounds: None,
                                unit: String::new(),
                                detail: Vec::new(),
                            });
                        }
                    }
                }
            }
        }
    }

    let Some(run) = run else {
        return Tree { nodes };
    };
    let Some(f) = run
        .frames
        .get(frame.min(run.frames.len().saturating_sub(1)))
    else {
        return Tree { nodes };
    };

    if !f.panels.is_empty() {
        let group = push(Node {
            path: "/run".into(),
            name: "Run".into(),
            kind: NodeKind::Group,
            tag: None,
            parent: Some(root),
            depth: 1,
            bounds: None,
            unit: String::new(),
            detail: vec![
                ("frames".into(), run.frames.len().to_string()),
                (
                    "frame".into(),
                    format!("{} of {}", frame + 1, run.frames.len()),
                ),
                (
                    "t".into(),
                    chart::time_of_run(run.frames[run.frames.len() - 1].t - run.frames[0].t, f.t),
                ),
            ],
        });
        // **A row per panel the viewport draws.** Another field of one — a structure's stress
        // beside its displacement — is the same cells again; as a row of its own its eye would
        // show it over the domain it belongs to. It is named on that domain's row, and Results
        // reads it like any field.
        for panel in f.panels.iter().filter(|p| p.of().is_none()) {
            let scale = run.scale_of(panel.name());
            let bounds = panel.bounds();
            // **The row's box is where the panel is drawn**, which is the world box and not the
            // panel's own: `Node::bounds` says "in world metres", and "Frame selection" re-frames
            // the viewport on it, so a placed panel's local box would frame empty space where the
            // panel would be if it had no pose. The detail lines keep the panel's own box.
            let world = panel.world_bounds();
            let mut detail: Vec<(String, String)> = vec![
                ("unit".into(), panel.unit().to_string()),
                ("samples".into(), panel.values().len().to_string()),
            ];
            let kind = match panel {
                viewer_core::Panel::Field {
                    nx,
                    ny,
                    nz,
                    extent_m,
                    ..
                } => {
                    detail.push(("grid".into(), format!("{nx} x {ny} x {nz}")));
                    match extent_m {
                        Some(e) => {
                            detail.push(("extent".into(), fmt_box(*e)));
                            detail.push(("size".into(), fmt_span(*e)));
                        }
                        None => detail.push((
                            "extent".into(),
                            "not in this run file — framed in cell units".into(),
                        )),
                    }
                    NodeKind::Field
                }
                viewer_core::Panel::Points { positions, .. } => {
                    detail.push(("bodies".into(), (positions.len() / 3).to_string()));
                    detail.push(("bounds".into(), fmt_box(bounds)));
                    NodeKind::Points
                }
                viewer_core::Panel::Paths {
                    starts, vertices, ..
                } => {
                    detail.push(("paths".into(), starts.len().to_string()));
                    detail.push(("vertices".into(), (vertices.len() / 3).to_string()));
                    detail.push(("bounds".into(), fmt_box(bounds)));
                    NodeKind::Paths
                }
                viewer_core::Panel::Surface {
                    positions,
                    triangles,
                    ..
                } => {
                    detail.push(("triangles".into(), (triangles.len() / 3).to_string()));
                    detail.push(("vertices".into(), (positions.len() / 3).to_string()));
                    detail.push(("bounds".into(), fmt_box(bounds)));
                    NodeKind::Surface
                }
            };
            // The run's range, and this frame's — both, labelled, because they answer different
            // questions and a picture drawn on one is often read as the other.
            match scale {
                Some((lo, hi)) => detail.push((
                    "range (run)".into(),
                    format!("{} .. {}", magnitude(lo), magnitude(hi)),
                )),
                None => detail.push(("range (run)".into(), "one value throughout".into())),
            }
            let finite: Vec<f64> = panel
                .values()
                .iter()
                .copied()
                .filter(|v| v.is_finite())
                .collect();
            if finite.is_empty() {
                detail.push(("this frame".into(), "no finite samples".into()));
            } else {
                let lo = finite.iter().copied().fold(f64::MAX, f64::min);
                let hi = finite.iter().copied().fold(f64::MIN, f64::max);
                let mean = finite.iter().sum::<f64>() / finite.len() as f64;
                detail.push((
                    "this frame".into(),
                    format!(
                        "{} .. {}, mean {}",
                        magnitude(lo),
                        magnitude(hi),
                        magnitude(mean)
                    ),
                ));
            }
            let absent = panel.values().len() - finite.len();
            if absent > 0 {
                // A hole is not a value, and a count of them is the difference between "the
                // picture has gaps" and "the picture is wrong".
                detail.push(("absent".into(), format!("{absent} sample(s) with no value")));
            }
            detail.push((
                "colour".into(),
                if scale_is_signed(scale) {
                    "diverging, neutral at zero".into()
                } else {
                    "sequential".into()
                },
            ));
            let others = run.fields_of(panel.name());
            if !others.is_empty() {
                detail.push((
                    "other fields".into(),
                    format!("{} — read in Results", others.join(", ")),
                ));
            }
            push(Node {
                path: format!("/run/{}", panel.name()),
                name: panel.name().to_string(),
                kind,
                tag: None,
                parent: Some(group),
                depth: 2,
                bounds: Some(world),
                unit: panel.unit().to_string(),
                detail,
            });
        }
    }

    // Readings, grouped by the domain that reports them — including domains with no geometry at
    // all, which is the half of a scene an outliner built from boxes alone would lose.
    if !f.readings.is_empty() {
        let group = push(Node {
            path: "/readings".into(),
            name: "Readings".into(),
            kind: NodeKind::Group,
            tag: None,
            parent: Some(root),
            depth: 1,
            bounds: None,
            unit: String::new(),
            detail: vec![("count".into(), f.readings.len().to_string())],
        });
        let mut domains: Vec<&str> = Vec::new();
        for r in &f.readings {
            if !domains.contains(&r.domain.as_str()) {
                domains.push(&r.domain);
            }
        }
        for domain in domains {
            let mine: Vec<_> = f.readings.iter().filter(|r| r.domain == domain).collect();
            let d = push(Node {
                path: format!("/readings/{domain}"),
                name: domain.to_string(),
                kind: NodeKind::Group,
                tag: None,
                parent: Some(group),
                depth: 2,
                bounds: checked
                    .boxes
                    .iter()
                    .find(|b| b.name == domain)
                    .map(|b| box_of(&b.corners)),
                unit: String::new(),
                detail: vec![("scalars".into(), mine.len().to_string())],
            });
            for r in mine {
                // The whole history, not just now: the range over the run and where this frame
                // sits in it, which is what a scalar's row is actually asked.
                let series: Vec<f64> = run
                    .frames
                    .iter()
                    .filter_map(|fr| {
                        fr.readings
                            .iter()
                            .find(|q| q.domain == r.domain && q.label == r.label)
                            .map(|q| q.value)
                    })
                    .filter(|v| v.is_finite())
                    .collect();
                let mut detail = vec![
                    ("value".into(), format!("{} {}", magnitude(r.value), r.unit)),
                    ("unit".into(), r.unit.clone()),
                ];
                if !series.is_empty() {
                    let lo = series.iter().copied().fold(f64::MAX, f64::min);
                    let hi = series.iter().copied().fold(f64::MIN, f64::max);
                    detail.push((
                        "range (run)".into(),
                        format!("{} .. {}", magnitude(lo), magnitude(hi)),
                    ));
                    detail.push((
                        "first, last".into(),
                        format!(
                            "{}, {}",
                            magnitude(series[0]),
                            magnitude(series[series.len() - 1])
                        ),
                    ));
                }
                if series.len() < run.frames.len() {
                    detail.push((
                        "absent".into(),
                        format!("{} frame(s)", run.frames.len() - series.len()),
                    ));
                }
                push(Node {
                    path: format!("/readings/{}/{}", r.domain, r.label),
                    name: r.label.clone(),
                    kind: NodeKind::Reading,
                    tag: None,
                    parent: Some(d),
                    depth: 3,
                    bounds: None,
                    unit: r.unit.clone(),
                    detail,
                });
            }
        }
    }

    Tree { nodes }
}

/// `cooling` as a row's name: `Cooling`. The key is the file's word, and only its first letter is
/// the tree's.
fn title_case(key: &str) -> String {
    let mut chars = key.chars();
    match chars.next() {
        Some(first) => first.to_uppercase().chain(chars).collect(),
        None => String::new(),
    }
}

fn box_of(corners: &[[f64; 3]; 8]) -> [f64; 6] {
    let mut b = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
    for c in corners {
        for a in 0..3 {
            b[a] = b[a].min(c[a]);
            b[a + 3] = b[a + 3].max(c[a]);
        }
    }
    b
}

fn fmt_point(p: [f64; 3]) -> String {
    format!("({:.4}, {:.4}, {:.4})", p[0], p[1], p[2])
}

/// The eight corners of an axis-aligned box, in the order [`PlacedBox::corners`] uses.
///
/// Bit 0 is x, bit 1 is y, bit 2 is z, and a clear bit takes the low face — the order [`EDGES`]
/// is written against, so a box built here wireframes correctly with no further agreement.
///
/// Here because a **run** can now say where its field was sampled: `extent_m` travels in the wire
/// format, so a shell drawing a run needs a box from six numbers without a scene beside it. That
/// is the case the standalone viewer has always been in and the editor is in whenever a run is
/// opened without the file that produced it.
pub fn corners_of(extent: [f64; 6]) -> [[f64; 3]; 8] {
    let pick = |i: usize, a: usize| {
        if i & (1 << a) == 0 {
            extent[a]
        } else {
            extent[a + 3]
        }
    };
    std::array::from_fn(|i| [pick(i, 0), pick(i, 1), pick(i, 2)])
}

#[cfg(test)]
mod tests {
    use super::*;

    const ROOM: &str = r#"{
  "title": "a room",
  "duration_s": 0.005,
  "frames": 2,
  "domains": [
    { "kind": "room", "name": "room", "width_m": 4.0, "height_m": 2.0,
      "cells_across": 21 }
  ]
}"#;

    /// The check mirrors `--check`: a valid scene has no error, a summary, and geometry.
    #[test]
    fn a_valid_scene_checks_clean_and_lays_out() {
        let c = check(ROOM, &OnDisk);
        assert!(c.error.is_none(), "{:?}", c.error);
        assert_eq!(c.boxes.len(), 1);
        let b = c.bounds.expect("a room has geometry");
        assert_eq!(b[3] - b[0], 4.0, "the box spans the stated width");
        assert_eq!(b[4] - b[1], 2.0);
    }

    /// A parse error carries `line:column`, which is what an editor puts a squiggle under —
    /// and the failure must not blank the rest of the state, it IS the state.
    #[test]
    fn a_parse_error_names_its_line_and_column() {
        let c = check("{ \"title\": ", &OnDisk);
        let e = c.error.expect("truncated JSON is an error");
        assert!(
            e.starts_with("1:"),
            "no position an editor could squiggle: {e}"
        );
        assert!(c.boxes.is_empty() && c.bounds.is_none());
    }

    /// A build error keeps the parsed geometry, because a cross-domain disagreement is
    /// exactly when a person wants to be looking at the boxes.
    #[test]
    fn a_build_error_keeps_the_geometry() {
        let two_names = ROOM.replace(
            "\"domains\": [",
            r#""domains": [
    { "kind": "room", "name": "room", "width_m": 1.0, "height_m": 1.0, "cells_across": 5 },"#,
        );
        let c = check(&two_names, &OnDisk);
        assert!(
            c.error
                .as_deref()
                .is_some_and(|e| e.contains("both called")),
            "{:?}",
            c.error
        );
        assert_eq!(c.boxes.len(), 2, "the boxes survive the refusal");
    }

    /// Every edge joins corners differing in exactly one bit — an edge, not a diagonal.
    #[test]
    fn the_edges_are_edges_and_cover_the_box() {
        for (a, b) in EDGES {
            assert_eq!((a ^ b).count_ones(), 1, "{a}-{b} is a diagonal");
        }
        // Each corner is touched by exactly three edges, as a cube's corners are.
        for corner in 0..8 {
            let touching = EDGES
                .iter()
                .filter(|(a, b)| *a == corner || *b == corner)
                .count();
            assert_eq!(touching, 3);
        }
    }

    /// The run's JSON is the wire format: `viewer-core` — which never links `pantometry` — reads
    /// it back whole. This is the editor standing on the same contract the viewer proved.
    #[test]
    fn a_run_round_trips_through_the_wire_format() {
        let json = run(ROOM, &OnDisk).expect("the room runs");
        let run = viewer_core::Run::from_json(&json).expect("the viewer's reader accepts it");
        assert_eq!(run.frames.len(), 3, "two frames plus the initial capture");
        assert!(run.frames[0].panels.iter().any(|p| p.name() == "room"));
    }

    /// The verify pass returns the same report the CLI prints, findings counted.
    #[test]
    fn verify_reports_and_counts_findings() {
        let (report, findings) = verify(ROOM, false, &OnDisk).expect("the battery runs");
        assert_eq!(findings, 0, "{report}");
        assert!(report.contains("determinism     two runs, identical bytes"));
    }

    /// Streaming emits one readable frame per capture, and its last payload is the whole run,
    /// byte-identical to [`run`]'s — the stream lands exactly where the batch does, so watching
    /// a run happen and reading it afterwards are the same run.
    #[test]
    fn a_streamed_run_is_watchable_and_lands_on_the_batch_answer() {
        let stop = std::sync::atomic::AtomicBool::new(false);
        let mut payloads = Vec::new();
        let end = run_streaming(ROOM, &OnDisk, &stop, |j| payloads.push(j)).expect("the room runs");
        assert_eq!(end, RunEnd::Finished);
        // The initial capture, one per frame, and the settled final.
        assert_eq!(payloads.len(), 4);
        let (last, frames) = payloads.split_last().expect("payloads");
        let mut appended = 0;
        for p in frames {
            let Streamed::Frame(json) = p else {
                panic!("a payload before the last was not a frame: {p:?}")
            };
            let one = viewer_core::Run::from_json(json).expect("every payload is a readable run");
            // **One frame each**, not the run so far: that was 31 GB for the cavity scene.
            assert_eq!(
                one.frames.len(),
                1,
                "a streamed frame carried {}",
                one.frames.len()
            );
            appended += 1;
        }
        assert_eq!(
            last,
            &Streamed::Whole(run(ROOM, &OnDisk).unwrap()),
            "the stream must land on the batch answer to the byte"
        );
        let Streamed::Whole(whole) = last else {
            unreachable!()
        };
        let whole = viewer_core::Run::from_json(whole).expect("the whole run reads");
        assert_eq!(
            appended,
            whole.frames.len(),
            "a frame was streamed twice or not at all"
        );
    }

    /// The stop flag ends a run between frames, and the ending says Stopped — a prefix must
    /// never be confusable with the run.
    #[test]
    fn a_stopped_run_says_so() {
        use std::sync::atomic::{AtomicBool, Ordering};
        let stop = AtomicBool::new(false);
        let mut emitted = 0;
        let end = run_streaming(ROOM, &OnDisk, &stop, |_| {
            emitted += 1;
            stop.store(true, Ordering::Relaxed);
        })
        .expect("stopping is not a violation");
        assert_eq!(end, RunEnd::Stopped);
        assert_eq!(emitted, 1, "stopped after the first capture");
    }
}
