//! Reads a pantometry run and turns it into something a renderer can draw.
//!
//! No GPU, no window, no `pantometry` dependency. That last one is deliberate and is the point of the
//! crate: if a viewer can be written against the **file** a run produces and nothing else, then
//! the wire format is complete. If it needed to reach back into the library for something the
//! file did not carry, the format would be the thing to fix — and finding that out is worth more
//! than the convenience of linking.
//!
//! # What a run is
//!
//! What `pantometry_view::to_json` writes: a title and a list of frames, each with a time, some
//! panels and some readings. A panel is one of four shapes — a field on a grid, a set of points,
//! runs of connected points, or a surface of triangles — and the reader below accepts all four by
//! name.
//!
//! # What this crate is responsible for
//!
//! Everything a renderer would otherwise get wrong the same way twice:
//!
//! - **One colour scale across the whole run.** A frame normalised to itself makes a decay look
//!   like a steady state, which is the one thing a picture of a simulation must never do. The
//!   scale is computed once, over every frame, per panel.
//! - **One framing across the whole run**, from the geometry rather than from the current frame,
//!   so a body moving is a body moving and not the camera chasing it.
//! - **The projection**, so the window and any test agree about where a point lands.

#![deny(missing_docs)]
#![forbid(unsafe_code)]

use serde::Deserialize;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

/// Where a panel's own coordinates sit in the world.
///
/// The reader's copy of `pantometry_scene::Placed`. Two types rather than one because this crate
/// deliberately does not link `pantometry` -- a viewer that could reach the library could come to
/// depend on it, and then the wire format would stop being the boundary. The wire is the shared
/// thing, and `one_run_format_two_crates` is what holds the two ends of it together.
#[derive(Clone, Copy, Debug, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Placed {
    /// The origin of the panel's own frame, in world metres.
    #[serde(default)]
    pub at_m: [f64; 3],
    /// The rotation about it, as a unit quaternion `[x, y, z, w]` -- glTF's order.
    #[serde(default = "no_turn")]
    pub turn: [f64; 4],
}

fn no_turn() -> [f64; 4] {
    [0.0, 0.0, 0.0, 1.0]
}

impl Default for Placed {
    fn default() -> Placed {
        Placed {
            at_m: [0.0; 3],
            turn: no_turn(),
        }
    }
}

impl Placed {
    /// Whether this is the identity: a panel whose own coordinates are already the world's.
    pub fn is_here(&self) -> bool {
        *self == Placed::default()
    }

    /// A point in the panel's own frame, in the world's.
    ///
    /// **Turn first, then move**, which is a glTF node's composition and a USD
    /// `xformOpOrder = [translate, orient]`, so a viewer and an exporter put the same run in the
    /// same place. Written as `v + 2 q⃗ × (q⃗ × v + w v)` rather than through a matrix because
    /// there is no matrix type here and building one for eight corners is more code than the
    /// identity is.
    ///
    /// This exists because every caller was writing it. The editor's viewport draws a run's
    /// panels over the scene's own boxes, and the boxes are placed by `editor-core` while the
    /// panels were not placed at all — so a scene that states a pose drew its outline in the
    /// right place and its colours at the origin, which is worse than either alone.
    pub fn apply(&self, p: [f64; 3]) -> [f64; 3] {
        let [qx, qy, qz, qw] = self.turn;
        let t = [
            qy * p[2] - qz * p[1] + qw * p[0],
            qz * p[0] - qx * p[2] + qw * p[1],
            qx * p[1] - qy * p[0] + qw * p[2],
        ];
        [
            p[0] + 2.0 * (qy * t[2] - qz * t[1]) + self.at_m[0],
            p[1] + 2.0 * (qz * t[0] - qx * t[2]) + self.at_m[1],
            p[2] + 2.0 * (qx * t[1] - qy * t[0]) + self.at_m[2],
        ]
    }

    /// The eight corners of a `[x0, y0, z0, x1, y1, z1]` box, in the world.
    ///
    /// Eight corners and not a box, deliberately. Under a rotation the axis-aligned box *around*
    /// a cell is not the cell — a quarter turn of a unit cube gives one √2 across on two axes —
    /// and that information loss is exactly what `Panel::place` was introduced to stop. Anything
    /// that draws the shape wants these; only a camera fitting to what is on screen wants
    /// [`Panel::world_bounds`], where a bounding box is the right answer.
    pub fn corners_of(&self, extent: [f64; 6]) -> [[f64; 3]; 8] {
        std::array::from_fn(|i| {
            self.apply([
                if i & 1 == 0 { extent[0] } else { extent[3] },
                if i & 2 == 0 { extent[1] } else { extent[4] },
                if i & 4 == 0 { extent[2] } else { extent[5] },
            ])
        })
    }
}

/// The highest run format this build understands.
///
/// Written by `pantometry_view::data::FORMAT` and read here, and the two are held together by
/// `the_writer_and_the_reader_agree_on_the_version` rather than by anyone remembering. They are
/// in different workspaces on purpose -- this crate does not link the library -- so a constant
/// each is the only way, and a test comparing them is the only thing that makes it one number.
/// What each number added is tabled beside the writer's.
pub const FORMAT: u32 = 5;

/// The unit every temperature is shown in once [`Run::in_celsius`] has read it.
///
/// A run says a temperature two ways: a field's values are kelvin, `K`, because a field's `at`
/// answers in the SI base unit, and a reading is celsius, `C`, because that is the unit a column of
/// them is read in. Both are the file's business. Shown side by side they are the same number in
/// two units: scene 29's editor gave its peak as `51.8655 C` among the readings and `325.02 K` in
/// the region table beside them, and a scene's own inputs are typed in `°C`.
pub const CELSIUS: &str = "°C";

/// Kelvin at 0 °C.
const ZERO_CELSIUS: f64 = 273.15;

/// Read an array of numbers in which a hole is written `null`.
///
/// **JSON has no NaN, and a field with a hole is the ordinary case.** A `block` filled from an STL
/// marks every cell outside the part not-a-number; `pantometry_view::data::compact` writes any
/// non-finite value as `null`, which is the only thing JSON offers; and this reader demanded
/// `f64` and refused the file. So `pantometry run 29-a-designed-bracket-becomes-cells.json out.json`
/// wrote 56 168 of them and neither `pantometry view` nor the editor could open what it wrote —
/// *"invalid type: null, expected f64 at line 7 column 5"*, on the status bar of an editor that had
/// just run the scene.
///
/// `null` reads back as `f64::NAN`, which is the value the writer had. The round trip is exact
/// again for everything except the *kind* of non-finite: an infinity is written `null` too and
/// comes back NaN. Nothing here produces one — a field value is a temperature or a pressure — and
/// distinguishing them would need a spelling JSON does not have either.
fn holes_are_nan<'de, D>(d: D) -> Result<Vec<f64>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    let raw: Vec<Option<f64>> = serde::Deserialize::deserialize(d)?;
    Ok(raw.into_iter().map(|x| x.unwrap_or(f64::NAN)).collect())
}

/// A whole run, as read from a file.
#[derive(Clone, Debug, Deserialize)]
pub struct Run {
    /// What the run was called.
    pub title: String,
    /// Every captured instant, in order.
    pub frames: Vec<Frame>,
}

/// One instant.
#[derive(Clone, Debug, Deserialize)]
pub struct Frame {
    /// Simulation time, in seconds.
    pub t: f64,
    /// One per drawable domain.
    pub panels: Vec<Panel>,
    /// Named scalars, drawable or not.
    #[serde(default)]
    pub readings: Vec<Reading>,
}

/// One named scalar.
#[derive(Clone, Debug, Deserialize)]
pub struct Reading {
    /// Which domain it came from.
    pub domain: String,
    /// What it is.
    pub label: String,
    /// Its value.
    pub value: f64,
    /// Its unit.
    pub unit: String,
}

/// Where a field's samples sit inside the box it was sampled over.
///
/// This crate does not link `pantometry`, so it carries its own copy of the wire format's types —
/// see the crate docs. The library's `pantometry_core::Lattice` is the same two cases and this
/// reads the same two strings.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Lattice {
    /// Sample `i` of `n` at `i/(n-1)` of the box: the first and last **on** the boundary.
    #[default]
    Nodal,
    /// Sample `i` of `n` at `(i+0.5)/n` of the box: cell averages, none on the boundary.
    Centred,
}

impl Lattice {
    /// Where sample `i` of `n` sits along an axis, as a fraction of the box.
    ///
    /// One sample sits at the middle whichever the lattice, which is what a flat axis wants.
    pub fn along(self, i: usize, n: usize) -> f64 {
        if n <= 1 {
            return 0.5;
        }
        match self {
            Lattice::Nodal => i as f64 / (n - 1) as f64,
            Lattice::Centred => (i as f64 + 0.5) / n as f64,
        }
    }
}

/// One domain, captured, in whichever shape it has.
///
/// Tagged by `kind`, which is what the writer emits. An unknown kind is an **error** rather than a
/// panel that is silently skipped: a viewer that quietly drops a shape it does not know shows a
/// page with something missing and no way to tell.
#[derive(Clone, Debug, Deserialize)]
#[serde(tag = "kind", rename_all = "lowercase", deny_unknown_fields)]
pub enum Panel {
    /// A field sampled on a grid of one, two or three dimensions.
    Field {
        /// Which domain this came from.
        name: String,
        /// What the values are in.
        unit: String,
        /// Where this panel's own coordinates sit in the world.
        ///
        /// **Optional, for the reason `extent_m` above is.** A run written before the key has
        /// none, and its panels are already in world coordinates because that is what a run
        /// without a placement meant. Absent reads as the identity, which is the same thing.
        #[serde(default)]
        place: Placed,
        /// The panel this one is another field of, by name; see [`Panel::of`]. Absent in a run
        /// written before format 4, and in any panel that stands for its domain.
        #[serde(default)]
        of: Option<String>,
        /// Samples along x.
        nx: usize,
        /// Along y.
        ny: usize,
        /// Along z.
        nz: usize,
        /// The box the field was sampled over, `[x0, y0, z0, x1, y1, z1]` in metres — or `None`
        /// for a run written before the format carried it.
        ///
        /// **Optional, and that is the compatibility story.** This enum is
        /// `deny_unknown_fields`, deliberately: a wire format that silently discards a key it
        /// does not know is how a renamed field once went unnoticed here. The price is that
        /// adding a key breaks every existing reader, and it did — the day `pantometry-view`
        /// began writing `extent_m`, this crate refused every run file the library produced,
        /// with the library's own twenty-step gate unable to see it because the viewer is a
        /// separate workspace with a separate job. `Option` with a `default` is what makes the
        /// direction work both ways: a new reader takes an old file, and an old reader is the
        /// thing that cannot be helped.
        #[serde(default)]
        extent_m: Option<[f64; 6]>,
        /// Where the samples sit inside `extent_m`.
        ///
        /// **Optional, and absent means `nodal`** — the convention every run written before this
        /// key used, and the one this crate assumed for all of them. A cell-based field's values
        /// are averages with nothing on the boundary, and drawing them corner to corner put every
        /// sample half a cell out; the library says which now instead of leaving it to be
        /// guessed. Same compatibility story as `extent_m` above, and the same reason the enum
        /// stays `deny_unknown_fields`: a key this crate has not heard of should stop it.
        #[serde(default)]
        lattice: Lattice,
        /// `nx*ny*nz` values, x fastest then y then z. A cell the domain does not occupy is
        /// `null` in the file and [`f64::NAN`] here.
        #[serde(deserialize_with = "holes_are_nan")]
        values: Vec<f64>,
    },
    /// A countable set of bodies.
    Points {
        /// Which domain this came from.
        name: String,
        /// What the values are in.
        unit: String,
        /// Where this panel's own coordinates sit in the world.
        ///
        /// **Optional, for the reason `extent_m` above is.** A run written before the key has
        /// none, and its panels are already in world coordinates because that is what a run
        /// without a placement meant. Absent reads as the identity, which is the same thing.
        #[serde(default)]
        place: Placed,
        /// The panel this one is another field of, by name; see [`Panel::of`]. Absent in a run
        /// written before format 4, and in any panel that stands for its domain.
        #[serde(default)]
        of: Option<String>,
        /// Whether the bounding box is a real wall.
        boxed: bool,
        /// `[x0,y0,z0,x1,y1,z1]`.
        bounds: [f64; 6],
        /// Flattened `xyz` per body.
        positions: Vec<f64>,
        /// One per body.
        #[serde(deserialize_with = "holes_are_nan")]
        values: Vec<f64>,
        /// What each body **is**, when the domain could say — `A:12:GLY` for a residue.
        ///
        /// **Optional, and absent means absent.** Most domains have no name for their bodies
        /// beyond their order — the third planet in an orbit is the third planet — and a run
        /// written before this key had none at all. Empty reads as "this run does not say",
        /// which is different from "these bodies have no identity".
        #[serde(default)]
        labels: Vec<String>,
        /// Flattened index pairs: bodies `bonds[2k]` and `bonds[2k+1]` are joined.
        ///
        /// **Flat, like `positions`**, because the wire format writes numbers and not tuples.
        /// Empty for bodies that are not joined, which is most of them. A protein's backbone is
        /// here, broken where its residue numbering breaks.
        #[serde(default)]
        bonds: Vec<u32>,
        /// How big each body is, in metres: one per body, or empty when the run gives its bodies
        /// no size, as every run before format 5 does. See [`Panel::radii`].
        #[serde(default)]
        radii: Vec<f64>,
    },
    /// Runs of connected points — rays, trajectories, field lines.
    Paths {
        /// Which domain this came from.
        name: String,
        /// What the values are in.
        unit: String,
        /// Where this panel's own coordinates sit in the world.
        ///
        /// **Optional, for the reason `extent_m` above is.** A run written before the key has
        /// none, and its panels are already in world coordinates because that is what a run
        /// without a placement meant. Absent reads as the identity, which is the same thing.
        #[serde(default)]
        place: Placed,
        /// The panel this one is another field of, by name; see [`Panel::of`]. Absent in a run
        /// written before format 4, and in any panel that stands for its domain.
        #[serde(default)]
        of: Option<String>,
        /// `[x0,y0,z0,x1,y1,z1]`.
        bounds: [f64; 6],
        /// Where each run begins, as an index into `vertices` divided by three.
        starts: Vec<f64>,
        /// Flattened `xyz` per vertex.
        vertices: Vec<f64>,
        /// One per run.
        values: Vec<f64>,
    },
    /// A triangle mesh: a surface that bounds a solid.
    ///
    /// Named for what the wire format tags it, which is what `PanelData::Surface` is called on
    /// the other side of the boundary. It was `Solid` here and `surface` there for about an hour,
    /// and nothing in either workspace could see it: the writer wrote a tag the reader refused,
    /// and the only place the two met was a parse error at run time.
    ///
    /// The shape that can be **lit**. Every other one here is points or lines, and the renderer's
    /// triangle pass had exactly one producer -- a field's isosurface -- so an instrument drawn as
    /// its real surfaces still arrived as a wireframe.
    Surface {
        /// Which domain this came from.
        name: String,
        /// What the values are in.
        unit: String,
        /// Where this panel's own coordinates sit in the world.
        #[serde(default)]
        place: Placed,
        /// The panel this one is another field of, by name; see [`Panel::of`]. Absent in a run
        /// written before format 4, and in any panel that stands for its domain.
        #[serde(default)]
        of: Option<String>,
        /// `[x0,y0,z0,x1,y1,z1]`.
        bounds: [f64; 6],
        /// Flattened `xyz` per vertex.
        positions: Vec<f64>,
        /// Three vertex indices per triangle, flattened.
        triangles: Vec<f64>,
        /// One per vertex.
        values: Vec<f64>,
    },
}

impl Panel {
    /// Which domain this panel came from.
    pub fn name(&self) -> &str {
        match self {
            Panel::Field { name, .. }
            | Panel::Points { name, .. }
            | Panel::Paths { name, .. }
            | Panel::Surface { name, .. } => name,
        }
    }

    /// What its values are in.
    pub fn unit(&self) -> &str {
        match self {
            Panel::Field { unit, .. }
            | Panel::Points { unit, .. }
            | Panel::Paths { unit, .. }
            | Panel::Surface { unit, .. } => unit,
        }
    }

    /// The values, whichever shape this is.
    pub fn values(&self) -> &[f64] {
        match self {
            Panel::Field { values, .. }
            | Panel::Points { values, .. }
            | Panel::Paths { values, .. }
            | Panel::Surface { values, .. } => values,
        }
    }

    /// Its unit and its values, to change together or not at all.
    fn unit_and_values_mut(&mut self) -> (&mut String, &mut Vec<f64>) {
        match self {
            Panel::Field { unit, values, .. }
            | Panel::Points { unit, values, .. }
            | Panel::Paths { unit, values, .. }
            | Panel::Surface { unit, values, .. } => (unit, values),
        }
    }

    /// The panel this one is **another field of**, or `None` for one that stands for its domain.
    ///
    /// A structure's stress and strain are the same solid as its displacement, in the same place,
    /// and a view that drew every panel drew them one over another with the last one written on
    /// top. So a picture draws the panels with none of these — [`Run::drawn`] — and offers the
    /// rest as colours for the one they name — [`Run::fields_of`].
    pub fn of(&self) -> Option<&str> {
        match self {
            Panel::Field { of, .. }
            | Panel::Points { of, .. }
            | Panel::Paths { of, .. }
            | Panel::Surface { of, .. } => of.as_deref(),
        }
    }

    /// Where this panel's own coordinates sit in the world.
    ///
    /// Every shape carries one. Absent in the file is the identity, which is what a run written
    /// before format 2 means and what all but one of the shipped scenes still are.
    pub fn place(&self) -> Placed {
        match self {
            Panel::Field { place, .. }
            | Panel::Points { place, .. }
            | Panel::Paths { place, .. }
            | Panel::Surface { place, .. } => *place,
        }
    }

    /// The box this panel occupies, **in the panel's own frame**, in metres.
    ///
    /// This said "in world coordinates" and stopped being true the day a run gained a coordinate
    /// frame: the writer stopped baking each domain's pose into its numbers and started stating
    /// it, so a placed domain's samples and bodies are its own again and [`Panel::place`] is
    /// where they go. A doc that names the wrong frame is worse than none, because the number is
    /// perfectly usable and silently in the wrong place — which is how the editor's viewport came
    /// to draw a placed part's outline where the scene put it and its colours at the origin.
    ///
    /// Use [`Panel::world_bounds`] for anything that has to agree with another panel.
    ///
    /// A field says its extent directly now. It did not: the run file recorded a grid and not the
    /// extent it was sampled over, so this returned **the grid in cell units** — a 9x9x9 block
    /// framed as a nine-metre cube, and a slab asked for at more slices drawn taller for it. The
    /// cell-unit box is still the answer for a file written before the format carried the extent,
    /// and [`Panel::extent_m`] is how a caller tells the two apart rather than being handed a
    /// plausible number with no provenance.
    pub fn bounds(&self) -> [f64; 6] {
        match self {
            Panel::Field {
                nx,
                ny,
                nz,
                extent_m,
                ..
            } => extent_m.unwrap_or([0.0, 0.0, 0.0, *nx as f64, *ny as f64, *nz as f64]),
            Panel::Points { bounds, .. }
            | Panel::Paths { bounds, .. }
            | Panel::Surface { bounds, .. } => *bounds,
        }
    }

    /// The same box after [`Panel::place`], as an axis-aligned box in world metres.
    ///
    /// **A bounding box, and only for callers that want one.** Under a rotation the box around a
    /// placed cell is bigger than the cell, which is information this format went out of its way
    /// to stop losing — so this is right for fitting a camera to what is on screen and wrong for
    /// drawing anything. Use [`Placed::corners_of`] to draw.
    ///
    /// Identical to [`Panel::bounds`] to the last bit when the placement is the identity, which
    /// is every run this workspace wrote before format 2.
    pub fn world_bounds(&self) -> [f64; 6] {
        let place = self.place();
        if place.is_here() {
            return self.bounds();
        }
        let corners = place.corners_of(self.bounds());
        let mut out = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
        for c in corners {
            for a in 0..3 {
                out[a] = out[a].min(c[a]);
                out[a + 3] = out[a + 3].max(c[a]);
            }
        }
        out
    }

    /// The bodies' positions, in the world.
    ///
    /// Empty for a panel that is not a body set.
    ///
    /// # Why this is a method and not four lines at each call site
    ///
    /// It was four lines at each call site — **six of them**, three in the editor's shaded pass and
    /// three in its flat painter — and six places each applying the same rule is the mechanism that
    /// produced the defect this exists to fix. Three readers of a run each decided for themselves
    /// what to do with `place` and each decided differently; the answer is not a fourth careful
    /// reader, it is one function.
    ///
    /// A `Vec` per call, deliberately: both painters already built one, so this allocates nothing
    /// that was not allocated before, and the alternative — an iterator borrowing `self` — makes
    /// every caller name a lifetime to save a copy neither of them was avoiding.
    pub fn placed_positions(&self) -> Vec<[f64; 3]> {
        let Panel::Points {
            place, positions, ..
        } = self
        else {
            return Vec::new();
        };
        positions
            .as_chunks::<3>()
            .0
            .iter()
            .map(|p| place.apply(*p))
            .collect()
    }

    /// How big each body is, in metres, or empty when the run does not say.
    ///
    /// **Empty is an answer.** A point mass has no size, and a shell that draws one as a sphere has
    /// chosen how big. A list that is not empty has one radius per body, finite and above zero:
    /// [`Run::from_json`] refuses any other. A placement turns and moves and does not scale, so
    /// these are world metres as they stand.
    pub fn radii(&self) -> &[f64] {
        match self {
            Panel::Points { radii, .. } => radii,
            _ => &[],
        }
    }

    /// A path panel's vertices, in the world, in the order the file states them.
    ///
    /// Empty for a panel that is not a set of paths. `starts` indexes this the same way it indexes
    /// the raw array, because the placement moves points and does not reorder them.
    pub fn placed_vertices(&self) -> Vec<[f64; 3]> {
        let Panel::Paths {
            place, vertices, ..
        } = self
        else {
            return Vec::new();
        };
        vertices
            .as_chunks::<3>()
            .0
            .iter()
            .map(|v| place.apply(*v))
            .collect()
    }

    /// Every vertex of a solid, placed into the world. Empty for every other shape.
    pub fn placed_surface_points(&self) -> Vec<[f64; 3]> {
        let Panel::Surface {
            place, positions, ..
        } = self
        else {
            return Vec::new();
        };
        positions
            .as_chunks::<3>()
            .0
            .iter()
            .map(|v| place.apply(*v))
            .collect()
    }

    /// The three vertex indices of each triangle of a solid. Empty for every other shape.
    ///
    /// Separate from [`Panel::placed_surface_points`] because a caller that only wants the box, or
    /// only the vertices, should not walk the faces to get them.
    pub fn surface_faces(&self) -> Vec<[usize; 3]> {
        let Panel::Surface { triangles, .. } = self else {
            return Vec::new();
        };
        triangles
            .as_chunks::<3>()
            .0
            .iter()
            .map(|t| [t[0] as usize, t[1] as usize, t[2] as usize])
            .collect()
    }

    /// Every sample of a field, as a placed world point and its value.
    ///
    /// **One walk, because two shells were about to have one each.** `editor_core::field_splats`
    /// had this loop and the viewer's `segments` needed it, and a second copy of "where is sample
    /// `i` in the world" is two pictures of the same run that can disagree. The mapping is the
    /// one the editor established: corner 0 is the origin, bits 0, 1 and 2 of the corner index
    /// step one axis each, and a sample sits at `i / (n - 1)` along its axis — **on** the box's
    /// faces, not at cell centres, because that is where a `Room`'s samples are and the format
    /// does not distinguish.
    ///
    /// A single sample along an axis sits at the middle of it, which is the only place it can be.
    /// Non-finite values are skipped: a cell the domain does not occupy has no position worth
    /// drawing, and `null` in the file reads back as `f64::NAN` here.
    ///
    /// `stride` takes every `stride`-th sample along each axis, which is what a shell with a
    /// budget wants; 1 takes all of them.
    pub fn field_samples(&self, stride: usize) -> Vec<([f64; 3], f64)> {
        let Panel::Field {
            nx,
            ny,
            nz,
            lattice,
            values,
            ..
        } = self
        else {
            return Vec::new();
        };
        let Some(corners) = self.placed_corners() else {
            return Vec::new();
        };
        field_points(&corners, (*nx, *ny, *nz), *lattice, values, stride)
    }

    /// A field's sampled box as **eight world corners**, or `None` for a run written before the
    /// format carried the extent.
    ///
    /// Eight corners rather than a box: under a rotation the axis-aligned box around a placed cell
    /// is bigger than the cell, and not losing that is why a run states a placement at all. A
    /// caller drawing the field maps a unit cube through these; a caller fitting a camera wants
    /// [`Panel::world_bounds`] instead.
    ///
    /// `None` and not an empty box, so a caller has to say what it does about a run that cannot
    /// place its own field — the editor falls back to the scene's own box, which it only has when
    /// the scene that produced the run is open beside it.
    pub fn placed_corners(&self) -> Option<[[f64; 3]; 8]> {
        let Panel::Field { place, .. } = self else {
            return None;
        };
        self.extent_m().map(|e| place.corners_of(e))
    }

    /// The box a field was sampled over, in metres, or `None` if this is not a field or the run
    /// predates the format carrying it.
    ///
    /// The distinction matters to anything that would put a number on screen: [`Panel::bounds`]
    /// falls back to cell units, and a scale bar reading "9 m" under a 40 mm part is worse than
    /// no scale bar.
    pub fn extent_m(&self) -> Option<[f64; 6]> {
        match self {
            Panel::Field { extent_m, .. } => *extent_m,
            _ => None,
        }
    }
}

impl Run {
    /// Read a run from the JSON a `pantometry` run wrote.
    ///
    /// # The version is read before the panels, and that ordering is the point
    ///
    /// A run states a `format`. This reads **that key alone** first, and refuses a number it
    /// does not understand before trying to parse anything else.
    ///
    /// The order matters because of what fails otherwise. `PanelData` is `deny_unknown_fields`
    /// and tagged by `kind`, so a run carrying a shape this build has never heard of fails
    /// inside serde with a message about an unknown variant — which is what a *corrupt* file
    /// says too, and the two want different words in front of a person. The scene format checks
    /// its version after parsing and has exactly this gap; this does not.
    ///
    /// An absent `format` is **1**, because every run written before the key existed is one.
    pub fn from_json(text: &str) -> Result<Run, String> {
        /// Just the version, from a reader that ignores everything else in the file.
        #[derive(Deserialize)]
        struct Stamp {
            #[serde(default = "one")]
            format: u32,
        }
        fn one() -> u32 {
            1
        }

        // A file that is not JSON at all fails here, and says so as "not a pantometry run"
        // rather than as a complaint about a version.
        let stamp: Stamp =
            serde_json::from_str(text).map_err(|e| format!("not a pantometry run: {e}"))?;
        if stamp.format == 0 || stamp.format > FORMAT {
            return Err(format!(
                "this run is format {}, and this build reads {FORMAT}. Upgrade pantometry to open it",
                stamp.format
            ));
        }
        let run: Run =
            serde_json::from_str(text).map_err(|e| format!("not a pantometry run: {e}"))?;
        for panel in run.frames.iter().flat_map(|f| &f.panels) {
            let (radii, bodies) = (panel.radii(), panel.values().len());
            if !radii.is_empty() && radii.len() != bodies {
                return Err(format!(
                    "{} has {} radii for {bodies} bodies",
                    panel.name(),
                    radii.len()
                ));
            }
            if let Some(i) = radii.iter().position(|r| !(r.is_finite() && *r > 0.0)) {
                return Err(format!(
                    "body {i} of {} has a radius of {} m",
                    panel.name(),
                    radii[i]
                ));
            }
        }
        Ok(run)
    }

    /// The same run with every temperature in [`CELSIUS`]: a panel in `K` less 273.15, and a
    /// reading in `C` relabelled, its value already celsius.
    ///
    /// **For showing, after reading, and not in [`Run::from_json`].** The file is the library's and
    /// says what the library wrote; a viewer that converted as it read would leave nothing that
    /// reads the file as it is. Every `K` and `C` the library writes is an absolute temperature —
    /// a temperature rise would be the same in both and is written in neither — so the shift is
    /// right for each. A hole stays a hole: NaN less anything is NaN.
    pub fn in_celsius(mut self) -> Run {
        for frame in &mut self.frames {
            for panel in &mut frame.panels {
                let (unit, values) = panel.unit_and_values_mut();
                if unit == "K" {
                    *unit = CELSIUS.to_string();
                    for v in values.iter_mut() {
                        *v -= ZERO_CELSIUS;
                    }
                }
            }
            for r in &mut frame.readings {
                if r.unit == "C" {
                    r.unit = CELSIUS.to_string();
                }
            }
        }
        self
    }

    /// The value range of one panel **across every frame**.
    ///
    /// The whole run, not the current frame. A per-frame scale makes a decaying mode look
    /// constant and a constant one look like noise, and it is what a renderer does if nobody
    /// stops it. Returns `None` for a panel name the run does not have.
    pub fn scale_of(&self, panel: &str) -> Option<(f64, f64)> {
        let mut lo = f64::MAX;
        let mut hi = f64::MIN;
        let mut seen = false;
        for frame in &self.frames {
            for p in &frame.panels {
                if p.name() != panel {
                    continue;
                }
                seen = true;
                for v in p.values() {
                    lo = lo.min(*v);
                    hi = hi.max(*v);
                }
            }
        }
        seen.then_some((lo, hi))
    }

    /// The box one panel occupies **across every frame**, widened to hold all of them.
    ///
    /// Same reason as the scale: a camera framed to the current frame follows a moving body and
    /// makes it look still.
    pub fn framing_of(&self, panel: &str) -> Option<[f64; 6]> {
        let mut out = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
        let mut seen = false;
        for frame in &self.frames {
            for p in &frame.panels {
                if p.name() != panel {
                    continue;
                }
                seen = true;
                let b = p.bounds();
                for a in 0..3 {
                    out[a] = out[a].min(b[a]);
                    out[a + 3] = out[a + 3].max(b[a + 3]);
                }
            }
        }
        seen.then_some(out)
    }

    /// Every panel name in the run, in the order they first appear.
    pub fn panels(&self) -> Vec<String> {
        let mut names: Vec<String> = Vec::new();
        for frame in &self.frames {
            for p in &frame.panels {
                if !names.iter().any(|n| n == p.name()) {
                    names.push(p.name().to_string());
                }
            }
        }
        names
    }

    /// Every panel a picture draws, in the order they first appear: those that are not
    /// [another field](Panel::of) of one.
    ///
    /// What a view frames, steps through and colours by default. [`Run::panels`] is every name
    /// the file holds, which is what a format that keeps numbers wants and what a picture does
    /// not: two panels of one solid in one place are one drawn over the other.
    pub fn drawn(&self) -> Vec<String> {
        let mut names: Vec<String> = Vec::new();
        for frame in &self.frames {
            for p in &frame.panels {
                if p.of().is_none() && !names.iter().any(|n| n == p.name()) {
                    names.push(p.name().to_string());
                }
            }
        }
        names
    }

    /// The other fields of panel `name`, in the order they first appear: what a picture of it can
    /// be coloured by instead. Empty for a panel that has none, and for a name the run lacks.
    pub fn fields_of(&self, name: &str) -> Vec<String> {
        let mut names: Vec<String> = Vec::new();
        for frame in &self.frames {
            for p in &frame.panels {
                if p.of() == Some(name) && !names.iter().any(|n| n == p.name()) {
                    names.push(p.name().to_string());
                }
            }
        }
        names
    }
}

/// Where the eye is, in orbit around what it is looking at.
///
/// # Which way is up
///
/// **`+z`, and the picture is right-handed.** A scene's gravity pulls along `−z` and its turns are
/// right-handed, so a camera has to put `z` up the screen and show `x`, `y`, `z` as a right-handed
/// set. This one used to do neither: it put `y` up and `z` into the screen, so `right × up` pointed
/// *away* from the eye and every picture was a mirror image, and at the angles every scene opens on
/// a ball falling along `−z` moved **up** the screen — the screen's up direction had a `z`
/// component of `−0.30`. `the_picture_is_right_handed_with_z_up` holds both now.
///
/// The eye sits at `(−cos e sin a, −cos e cos a, sin e)` from the pivot, `a` the azimuth and `e`
/// the elevation: azimuth zero and elevation zero is the front view, from `−y` with `x` to the
/// right, and a positive elevation is above. Every [`StandardView`] is one pair of angles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera {
    /// Azimuth, radians. Growing it moves the eye towards `−x`, so a drag to the right turns the
    /// subject to the right.
    pub azimuth: f64,
    /// Elevation, radians, at most a right angle either way: straight down and straight up are
    /// views like any other, because the up direction is built from the angles and not from a
    /// cross product with a fixed world axis that would vanish there.
    pub elevation: f64,
    /// Distance, in units of the framed box's longest side. This is how strong the perspective
    /// is; it is **not** the knob for how big the subject looks — see [`Camera::fit`].
    pub distance: f64,
    /// Focal length, as a multiple of the default. One is the field of view the HTML report uses,
    /// so the two open on the same picture; [`Camera::fit`] moves it to frame the subject.
    pub scale: f64,
}

impl Default for Camera {
    /// Three-quarter view from slightly above, front and left: the eye along `(−0.59, −0.70, 0.39)`.
    ///
    /// The same two numbers the HTML report opens at, through the same rotation, so a reader
    /// moving between the two is not re-orienting. The report's copy is JavaScript in
    /// `pantometry-view`, and `tools/report-check` runs it and holds it to this convention.
    fn default() -> Camera {
        Camera {
            azimuth: 0.7,
            elevation: 0.4,
            distance: 2.5,
            scale: 1.0,
        }
    }
}

impl Camera {
    /// Turn by a drag, in radians. Elevation is clamped to straight up and straight down;
    /// azimuth wraps.
    pub fn turn(&mut self, d_az: f64, d_el: f64) {
        self.azimuth += d_az;
        self.elevation = (self.elevation + d_el).clamp(-FRAC_PI_2, FRAC_PI_2);
    }

    /// Look from one of the standard directions, keeping the distance and the focal length.
    pub fn look(&mut self, view: StandardView) {
        let (azimuth, elevation) = view.angles();
        self.azimuth = azimuth;
        self.elevation = elevation;
    }

    /// Where each world axis points on the screen, for an axis triad: `x`, `y`, `z` in turn, each
    /// as `[right, up, towards the eye]`, a unit vector.
    ///
    /// Without perspective, because a triad says which way the axes go and not where anything is;
    /// drawn with perspective it would lean differently in each corner of the window. The third
    /// component orders the three: the axis pointing furthest towards the eye is drawn last.
    pub fn axes(&self) -> [[f64; 3]; 3] {
        let r = self.rotation();
        [0, 1, 2].map(|i| [r[0][i], r[1][i], -r[2][i]])
    }

    /// Zoom by a scroll. Bounded, so a viewer cannot be scrolled inside the subject or into
    /// the next county and left with a blank window and no way back.
    pub fn zoom(&mut self, factor: f64) {
        self.distance = (self.distance * factor).clamp(1.2, 9.0);
    }

    /// Choose the focal length that makes the run's bounding box fill the frame.
    ///
    /// # Why this is the focal length and not the distance
    ///
    /// [`Framing`] normalises by the box's **longest** side, so a run that is tall and thin fills
    /// the unit along one axis and a fraction of it along the other two. A fixed camera is
    /// therefore a camera set up for a cube: a portafilter, 67 mm across and 118 mm tall, came out
    /// at 15% of the frame height and 0.29% of its pixels.
    ///
    /// Backing *in* to fix that does not work. At this field of view a subject one unit across
    /// fills the frame at a distance of about 0.35, which is inside its own bounding box — the
    /// eye ends up between the near and far faces, [`Camera::project`]'s depth clamp starts firing
    /// and the near geometry stretches across the window. Distance is the wrong knob; it sets how
    /// strong the perspective is, and here that was never the problem.
    ///
    /// So this sets the focal length, and the projection is **linear** in it. One pass gives the
    /// exact answer, with no iteration and no convergence test to get wrong.
    ///
    /// `fill` is where the furthest corner should land, with 1.0 the edge of the shorter side.
    pub fn fit(&mut self, bounds: [f64; 6], frame: &Framing, aspect: f64, fill: f64) {
        self.scale = 1.0;
        let mut worst: f64 = 0.0;
        for i in 0..8 {
            let corner = [
                if i & 1 == 0 { bounds[0] } else { bounds[3] },
                if i & 2 == 0 { bounds[1] } else { bounds[4] },
                if i & 4 == 0 { bounds[2] } else { bounds[5] },
            ];
            let q = self.project(corner, frame, aspect);
            worst = worst.max(q.x.abs()).max(q.y.abs());
        }
        if worst > 0.0 {
            self.scale = fill.clamp(0.05, 0.98) / worst;
        }
    }

    /// The rotation this camera applies, as three rows.
    ///
    /// **Written once** because two things need it: [`Camera::project`], which a 2D painter uses a
    /// point at a time, and [`Camera::matrix`], which a GPU uses for every vertex at once. A camera
    /// with two ideas of which way is up puts the labels somewhere the geometry is not.
    ///
    /// The rows are the screen's right, its up, and the direction from the eye into the screen,
    /// and `right × up` is the direction *towards* the eye, which is what makes the picture
    /// right-handed. Up has a `cos e` along `z`, so it is `+z` whenever the eye is not straight
    /// above or below, and there it is the horizontal direction the eye was facing.
    fn rotation(&self) -> [[f64; 3]; 3] {
        let (ca, sa) = (self.azimuth.cos(), self.azimuth.sin());
        let (ce, se) = (self.elevation.cos(), self.elevation.sin());
        [
            [ca, -sa, 0.0],
            [se * sa, se * ca, ce],
            [ce * sa, ce * ca, -se],
        ]
    }

    /// The near plane. The same number [`Camera::project`] clamps its divisor to, so the flat path
    /// and the GPU path lose a point at the same place.
    pub const NEAR: f64 = 0.05;

    /// The far plane. The framed box is a unit cube, so its half-diagonal is 0.87 and two units
    /// past the pivot clears it with room for a run that reached outside the box it was framed on.
    pub fn far(&self) -> f64 {
        self.distance + 2.0
    }

    /// Whether a projected point lies between the near and far planes — the depth half of the
    /// clip test [`Camera::matrix`] puts a GPU through.
    ///
    /// **For the painters that project on the CPU.** A GPU clips what is behind the eye or past
    /// the far plane; [`Camera::project`] can only clamp, so a painter that draws its output as
    /// given draws a point behind the eye at an enormous coordinate, and a point a billion
    /// framings away wherever its direction happens to land. That never arose while the framing
    /// was always the whole run, because nothing in a fitted run is outside these planes. It
    /// arises the moment the framing is one object: framed on scene 14's 20 mm bar, one of its
    /// planets is behind the eye, its depth is clamped to the near plane, and it projects to
    /// `(-2.8e14, -8.8e14)` — and a box edge or a label anchored there is drawn from it.
    ///
    /// A CPU painter drops a primitive with any vertex that fails this, where a GPU would cut it
    /// at the plane. That loses the part of a primitive that straddles a plane, which is the price
    /// of not writing a clipper: framed on the same bar, the room's cells that reach past the far
    /// plane are dropped whole rather than cut there.
    pub fn sees(&self, q: &Projected) -> bool {
        q.depth > Camera::NEAR && q.depth < self.far()
    }

    /// The projection as a 4×4, column-major, ready for `glUniformMatrix4fv`.
    ///
    /// Clip space, so `w` is exactly the depth [`Camera::project`] reports and `x/w`, `y/w` are
    /// exactly its `x` and `y` — `the_matrix_and_the_projection_agree` holds that. What the matrix
    /// adds is a `z` for a depth buffer and honest clipping at the near plane, where `project` can
    /// only clamp because a 2D painter has nothing to clip against.
    ///
    /// # It takes framing-local coordinates, not world ones
    ///
    /// Feed it [`Framing::local`]. There is no centre or span in here, and that is deliberate: a
    /// matrix that folded them in would carry `centre / span` as an `f32`, and a pantometry scene is
    /// routinely a 9 mm block sitting 200 mm from the origin. Measured, that arrangement disagreed
    /// with [`Camera::project`] by `4.4e-6` — two numbers near 22 subtracting to 0.1, which is
    /// `f32` keeping two digits of seven. `runtime/gpu`'s README has the same finding about storing
    /// absolute kelvin, and it is the same fix: subtract in `f64`, hand the GPU the small number.
    pub fn matrix(&self, aspect: f64) -> [f32; 16] {
        let r = self.rotation();
        let fy = 0.6 * self.scale;
        let fx = fy / aspect.max(1e-6);

        // Depth: `z/w` runs -1 at the near plane to 1 at the far one, the OpenGL convention, and
        // `w` is the eye distance so the mapping is the usual `1/z` one.
        let (n, f) = (Camera::NEAR, self.far());
        let a = (f + n) / (f - n);
        let b = -2.0 * f * n / (f - n);

        let rows = [
            [fx * r[0][0], fx * r[0][1], fx * r[0][2], 0.0],
            [fy * r[1][0], fy * r[1][1], fy * r[1][2], 0.0],
            [a * r[2][0], a * r[2][1], a * r[2][2], a * self.distance + b],
            [r[2][0], r[2][1], r[2][2], self.distance],
        ];

        // Column-major: `m[4 * column + row]`.
        let mut m = [0.0f32; 16];
        for (i, r) in rows.iter().enumerate() {
            for (j, v) in r.iter().enumerate() {
                m[4 * j + i] = *v as f32;
            }
        }
        m
    }

    /// Project a world point into normalised device coordinates, with its depth.
    ///
    /// `x` and `y` run `-1..1` across the shorter side; `depth` grows away from the eye and is
    /// what a renderer sorts or tests by. `aspect` is width over height.
    pub fn project(&self, p: [f64; 3], frame: &Framing, aspect: f64) -> Projected {
        let d = frame.span.max(1e-12);
        let v = [
            (p[0] - frame.centre[0]) / d,
            (p[1] - frame.centre[1]) / d,
            (p[2] - frame.centre[2]) / d,
        ];
        let r = self.rotation();
        let at = |row: [f64; 3]| row[0] * v[0] + row[1] * v[1] + row[2] * v[2];
        let (x1, y1, z2) = (at(r[0]), at(r[1]), at(r[2]));

        // Never divide by a depth at or behind the eye: a point there has no screen position, and
        // returning a huge coordinate instead of clamping is how a renderer draws a streak across
        // the window and calls it geometry.
        let depth = (z2 + self.distance).max(Camera::NEAR);
        let f = 0.6 * self.scale / depth;
        Projected {
            x: x1 * f / aspect.max(1e-6),
            y: y1 * f,
            depth,
        }
    }

    /// How big a length looks at a depth, in the units of [`Projected::y`]: half the picture's
    /// height is 1.
    ///
    /// For a ball, `length` is its radius and `depth` the [`Projected::depth`] of its centre. The
    /// outline a camera sees of a ball is a hair larger, by half the square of the radius over the
    /// distance, which is 1 part in 200 for a ball a tenth of the way to the eye.
    pub fn looks(&self, length: f64, depth: f64, frame: &Framing) -> f64 {
        length / frame.span.max(1e-12) * 0.6 * self.scale / depth.max(Camera::NEAR)
    }

    /// The line of sight through a point of the screen, in world metres: where the eye is, and
    /// the unit direction it looks along through `(x, y)`.
    ///
    /// **The inverse of [`Camera::project`], through the same rotation.** A viewport that draws a
    /// face with one camera and picks it with another puts a click on the face beside the one under
    /// the pointer, and nothing on screen says which was meant. Every point `origin + t direction`
    /// in front of the eye projects back to `(x, y)`, which `a_ray_lands_on_the_pixel_it_left`
    /// measures over the same sweep of cameras the matrix is checked against.
    ///
    /// `x` and `y` are normalised device coordinates as [`Camera::project`] returns them: `-1..1`
    /// across the width and up the height. The eye is `distance` spans behind the framing's
    /// centre along the view direction, and the ray through `(0, 0)` passes through that centre.
    ///
    /// The near plane plays no part: a point closer than [`Camera::NEAR`] is on the ray and is not
    /// drawn, which is [`Camera::sees`]'s business and not this one's.
    pub fn ray(&self, x: f64, y: f64, frame: &Framing, aspect: f64) -> Ray {
        let r = self.rotation();
        let d = frame.span.max(1e-12);
        let f = 0.6 * self.scale;
        // In view coordinates the eye is at `(0, 0, -distance)` and a point at depth `D` on this
        // pixel is at `(u D, w D, D - distance)`: `project` read backwards.
        let (u, w) = (x * aspect.max(1e-6) / f, y / f);
        let along = |a: f64, b: f64, c: f64| {
            [
                a * r[0][0] + b * r[1][0] + c * r[2][0],
                a * r[0][1] + b * r[1][1] + c * r[2][1],
                a * r[0][2] + b * r[1][2] + c * r[2][2],
            ]
        };
        let eye = along(0.0, 0.0, -self.distance);
        let dir = along(u, w, 1.0);
        let length = (dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]).sqrt();
        Ray {
            origin: [
                frame.centre[0] + d * eye[0],
                frame.centre[1] + d * eye[1],
                frame.centre[2] + d * eye[2],
            ],
            direction: [dir[0] / length, dir[1] / length, dir[2] / length],
        }
    }

    /// How far one metre reaches across the screen, in normalised device `x`, at the framing's
    /// centre and square to the view. `None` when the centre is outside the clip planes or the
    /// answer is not a positive number.
    ///
    /// **Measured through [`Camera::project`], the function the geometry goes through**, by
    /// projecting the framing's centre and a point one span from it along the screen's own right
    /// direction. A scale bar sized any other way is a second idea of the projection, and the
    /// viewer had one: it assumed half the screen was half the subject, which ignores the focal
    /// length [`Camera::fit`] chooses and the perspective. Framed on scene 14's 20 mm bar, its
    /// `10 MM` ruler came out 137 px against a bar 1018 px long, 3.7 times short.
    ///
    /// **Square to the view, and at the centre's depth**, because that is the one length a scale
    /// bar can name: both probes are at the same distance from the eye, so the perspective divide
    /// is the same for both and the answer is exact rather than a linearisation. A probe along a
    /// world axis is foreshortened by however that axis is turned, and moves off the centre's depth
    /// as well. A length nearer the eye than the centre is drawn longer than this, and one further
    /// away shorter, which is what perspective means and no single ruler can undo.
    ///
    /// The `x` of the result is width-relative, so a renderer drawing in pixels multiplies by half
    /// the width; the vertical scale is the same length in pixels, because the projection divides
    /// `x` by the aspect for exactly that reason.
    pub fn across_per_metre(&self, frame: &Framing, aspect: f64) -> Option<f64> {
        let r = self.rotation();
        // One span, so the probe is the subject's own size and its difference from the centre is
        // order one in device units -- nowhere near either end of an f64.
        let probe = frame.span.max(1e-12);
        let c = frame.centre;
        let right = [
            c[0] + probe * r[0][0],
            c[1] + probe * r[0][1],
            c[2] + probe * r[0][2],
        ];
        let (a, b) = (
            self.project(c, frame, aspect),
            self.project(right, frame, aspect),
        );
        if !self.sees(&a) {
            return None;
        }
        let per = (b.x - a.x) / probe;
        (per.is_finite() && per > 0.0).then_some(per)
    }
}

/// The seven directions a CAD tool offers to look from, as [`Camera::look`] takes them.
///
/// Named for where the **eye** is, the way a drawing's views are: the front view is from `−y`
/// with `x` to the right and `z` up, the top view from `+z` with `x` to the right and `y` up, and
/// the isometric view from `(1, −1, 1)`, front, right and above at once.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StandardView {
    /// From `−y`: `x` right, `z` up.
    Front,
    /// From `+y`: `−x` right, `z` up.
    Back,
    /// From `−x`: `−y` right, `z` up.
    Left,
    /// From `+x`: `y` right, `z` up.
    Right,
    /// From `+z`: `x` right, `y` up.
    Top,
    /// From `−z`: `x` right, `−y` up.
    Bottom,
    /// From `(1, −1, 1)`: the three axes drawn at equal length.
    Isometric,
}

impl StandardView {
    /// All seven, in the order a toolbar would show them.
    pub const ALL: [StandardView; 7] = [
        StandardView::Front,
        StandardView::Back,
        StandardView::Left,
        StandardView::Right,
        StandardView::Top,
        StandardView::Bottom,
        StandardView::Isometric,
    ];

    /// A short name for a button.
    pub fn name(self) -> &'static str {
        match self {
            StandardView::Front => "Front",
            StandardView::Back => "Back",
            StandardView::Left => "Left",
            StandardView::Right => "Right",
            StandardView::Top => "Top",
            StandardView::Bottom => "Bottom",
            StandardView::Isometric => "Iso",
        }
    }

    /// Azimuth and elevation, in radians.
    ///
    /// The isometric elevation is `atan(1/√2)`, the angle a cube's diagonal makes with its base,
    /// written as `asin(1/√3)`: the eye is along `(1, −1, 1)`, whose `z` share is `1/√3`.
    pub fn angles(self) -> (f64, f64) {
        match self {
            StandardView::Front => (0.0, 0.0),
            StandardView::Back => (PI, 0.0),
            StandardView::Left => (FRAC_PI_2, 0.0),
            StandardView::Right => (-FRAC_PI_2, 0.0),
            StandardView::Top => (0.0, FRAC_PI_2),
            StandardView::Bottom => (0.0, -FRAC_PI_2),
            StandardView::Isometric => (-FRAC_PI_4, (1.0 / 3.0f64.sqrt()).asin()),
        }
    }
}

/// A section plane: everything on one side of an axis-aligned plane is left out of the picture, so
/// what is inside shows.
///
/// **Axis-aligned, in world metres.** The plane is `x`, `y` or `z` = [`Section::at`], and it does
/// not move when the view is refitted or framed on a selection: a cut at `z = 6 mm` is a statement
/// about the model, and one that slid with the framing would cut a different part every time the
/// picture was fitted. [`Section::above`] says which side goes: `true` removes everything past the
/// plane in `+axis`, so looking down on a model cut in `z` shows its inside.
///
/// Nothing is capped. A closed boundary cut open shows its inside faces, which the shaded pass
/// lights from both sides so a face seen from behind reads as turned away rather than as a hole.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Section {
    /// `0`, `1` or `2`: the plane is normal to `x`, `y` or `z`.
    pub axis: usize,
    /// Where the plane is along that axis, in world metres.
    pub at: f64,
    /// Which side is removed: `true` the side toward `+axis`, `false` the side toward `−axis`.
    pub above: bool,
}

impl Section {
    /// The plane in [`Section::local`]'s form that removes nothing: `0·p > 1` is never true.
    pub const NONE: [f32; 4] = [0.0, 0.0, 0.0, 1.0];

    /// Whether a world point is on the side that is kept. A point exactly on the plane is kept,
    /// and a point with a NaN coordinate is not, because it is on no side.
    pub fn keeps(&self, p: [f64; 3]) -> bool {
        let s = p[self.axis.min(2)] - self.at;
        if self.above {
            s <= 0.0
        } else {
            s >= 0.0
        }
    }

    /// A plane as a flag or a page writes it: `z,6` cuts away everything above `z = 6 mm`, and
    /// `-z,6` everything below it. Millimetres because a scene states its sizes in them; `None` for
    /// anything else, so what asked can refuse it by name rather than draw an uncut picture.
    pub fn read(word: &str) -> Option<Section> {
        let (side, at) = word.split_once(',')?;
        let (above, name) = match side.strip_prefix('-') {
            Some(name) => (false, name),
            None => (true, side.strip_prefix('+').unwrap_or(side)),
        };
        let axis = ["x", "y", "z"].iter().position(|n| *n == name)?;
        let mm: f64 = at.trim().parse().ok().filter(|v: &f64| v.is_finite())?;
        Some(Section {
            axis,
            at: mm * 1e-3,
            above,
        })
    }

    /// What is cut, in words: a cut model must not be mistaken for one with a part missing.
    pub fn said(&self) -> String {
        let name = ["x", "y", "z"][self.axis.min(2)];
        let sign = if self.above { "+" } else { "-" };
        format!(
            "section in {name} at {:.4} mm, the {sign}{name} side cut away",
            self.at * 1e3
        )
    }

    /// The part of the segment from `a` to `b` that is kept, its ends in that order, or `None` when
    /// none of it is.
    ///
    /// **Cut where it crosses the plane**, for a shell that draws strokes and can end one anywhere.
    /// The new end has the plane's own coordinate rather than an interpolated one, so
    /// [`Section::keeps`] says it is kept, and the other side's piece of the same segment ends at
    /// the same point. A segment with a coordinate that is not finite is on no side.
    pub fn clip(&self, a: [f64; 3], b: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
        if !a.iter().chain(&b).all(|v| v.is_finite()) {
            return None;
        }
        let axis = self.axis.min(2);
        let crossing = || {
            let t = (self.at - a[axis]) / (b[axis] - a[axis]);
            let mut p: [f64; 3] = std::array::from_fn(|k| a[k] + t * (b[k] - a[k]));
            p[axis] = self.at;
            p
        };
        match (self.keeps(a), self.keeps(b)) {
            (true, true) => Some((a, b)),
            (true, false) => Some((a, crossing())),
            (false, true) => Some((crossing(), b)),
            (false, false) => None,
        }
    }

    /// The plane in a framing's own units, for a shader that has framing-local positions: a
    /// position `p` is removed where `dot(n, p) > w`, for `[n.x, n.y, n.z, w]`.
    ///
    /// The offset is taken from the centre in `f64` and only the result narrows, for the reason
    /// [`Framing::local`] does: a plane 200 mm from the origin through a 9 mm block keeps its
    /// place to `f32`'s precision of the block, not of the 200 mm.
    pub fn local(&self, frame: &Framing) -> [f32; 4] {
        let axis = self.axis.min(2);
        let w = (self.at - frame.centre[axis]) / frame.span.max(1e-12);
        let sign: f64 = if self.above { 1.0 } else { -1.0 };
        let mut plane = [0.0f32; 4];
        plane[axis] = sign as f32;
        plane[3] = (sign * w) as f32;
        plane
    }
}

/// A line of sight, from [`Camera::ray`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ray {
    /// Where the eye is, in world metres.
    pub origin: [f64; 3],
    /// Which way it looks, a unit vector.
    pub direction: [f64; 3],
}

/// A projected point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Projected {
    /// Normalised device x.
    pub x: f64,
    /// Normalised device y.
    pub y: f64,
    /// Distance from the eye. Larger is further.
    pub depth: f64,
}

impl Framing {
    /// A world point in this framing's own units: centred on the subject, one unit across.
    ///
    /// The subtraction happens in `f64` and only the result narrows, which is the whole point —
    /// see [`Camera::matrix`]. Vertices are then order one however far from the origin the scene
    /// sits and however small it is, which is the range `f32` is good at.
    pub fn local(&self, p: [f64; 3]) -> [f32; 3] {
        let d = self.span.max(1e-12);
        [
            ((p[0] - self.centre[0]) / d) as f32,
            ((p[1] - self.centre[1]) / d) as f32,
            ((p[2] - self.centre[2]) / d) as f32,
        ]
    }
}

/// The box a panel is drawn in, reduced to a centre and one span.
///
/// **One span for all three axes**, so a cube is drawn as a cube. Scaling each axis to fill the
/// window independently is the easiest way to make a picture that is not of the thing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Framing {
    /// The centre of the box.
    pub centre: [f64; 3],
    /// The longest side.
    pub span: f64,
}

impl Framing {
    /// From a bounding box.
    pub fn of(bounds: [f64; 6]) -> Framing {
        let centre = [
            0.5 * (bounds[0] + bounds[3]),
            0.5 * (bounds[1] + bounds[4]),
            0.5 * (bounds[2] + bounds[5]),
        ];
        let span = (bounds[3] - bounds[0])
            .max(bounds[4] - bounds[1])
            .max(bounds[5] - bounds[2]);
        Framing {
            centre,
            span: if span > 0.0 { span } else { 1.0 },
        }
    }
}

/// One line segment, ready to hand to a renderer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Segment {
    /// Both ends, projected.
    pub from: Projected,
    /// The other end.
    pub to: Projected,
    /// Where this segment's value sits in the run's range, `0..1`.
    pub shade: f64,
}

/// Where each sample of a field sits in the world, and what it holds.
///
/// **One walk, because two shells had one each.** `editor_core::field_splats` carried this loop
/// and the viewer's `segments` needed it, and a second copy of *where is sample `i`* is two
/// pictures of the same run that can disagree about it. The editor cannot use
/// [`Panel::field_samples`] — it draws a field against the *scene's* box when the run has no
/// placement of its own — so the shared thing is this, over plain arrays.
///
/// The mapping is the one the editor established: corner 0 is the origin, bits 0, 1 and 2 of the
/// corner index step one axis each, and a sample sits at `i / (n - 1)` along its axis — **on** the
/// box's faces rather than at cell centres, because that is where a `Room`'s samples are and the
/// format does not distinguish the two. One sample along an axis sits at its middle, which is the
/// only place it can be.
///
/// Non-finite values are skipped: a cell the domain does not occupy has no position worth drawing,
/// and `null` in the file reads back as `f64::NAN` here. `stride` takes every `stride`-th sample
/// along each axis; 1 takes all of them.
pub fn field_points(
    corners: &[[f64; 3]; 8],
    counts: (usize, usize, usize),
    lattice: Lattice,
    values: &[f64],
    stride: usize,
) -> Vec<([f64; 3], f64)> {
    let (nx, ny, nz) = counts;
    if nx == 0 || ny == 0 || nz == 0 || values.len() < nx * ny * nz {
        return Vec::new();
    }
    let o = corners[0];
    let axis = |c: [f64; 3]| [c[0] - o[0], c[1] - o[1], c[2] - o[2]];
    let (ax, ay, az) = (axis(corners[1]), axis(corners[2]), axis(corners[4]));
    // **Where the field says its samples are**, not where a corner-to-corner grid would put
    // them. A centred field's values are cell averages with nothing on the boundary, and drawing
    // them at `i/(n-1)` stretched every block to its faces and put every sample half a cell out.
    let frac = |i: usize, n: usize| lattice.along(i, n);
    let step = stride.max(1);
    let mut out = Vec::new();
    for k in (0..nz).step_by(step) {
        for j in (0..ny).step_by(step) {
            for i in (0..nx).step_by(step) {
                let v = values[i + nx * (j + ny * k)];
                if !v.is_finite() {
                    continue;
                }
                let (u, w, t) = (frac(i, nx), frac(j, ny), frac(k, nz));
                out.push((
                    [
                        o[0] + ax[0] * u + ay[0] * w + az[0] * t,
                        o[1] + ax[1] * u + ay[1] * w + az[1] * t,
                        o[2] + ax[2] * u + ay[2] * w + az[2] * t,
                    ],
                    v,
                ));
            }
        }
    }
    out
}

/// Build the segments for one panel at one frame, shaded against `span`.
///
/// Sorted **back to front**, so a renderer without a depth buffer still draws them in an order
/// that reads. A renderer with one can ignore the order and lose nothing.
///
/// Returns an empty list for a field, which is not a set of lines — a field view is a different
/// pipeline and pretending otherwise here would produce a plausible picture of nothing.
///
/// # `span` is the run's, not the frame's
///
/// It was the frame's, computed here from the values in hand, and that is the mistake
/// [`Run::scale_of`] exists to prevent — a method this crate had, tested, and never called from
/// the renderer. A scale that re-fits every frame makes a quantity look **constant while it
/// changes by orders of magnitude**: water that leaves a shower screen clean and arrives at the
/// spout at 83 kg/m³ renders mid-ramp the whole way down, because at every instant it is halfway
/// between that instant's lightest and darkest.
///
/// Pass `run.scale_of(name)`. Passing a degenerate span is allowed and shades everything at the
/// bottom of the ramp, which is the honest picture of a quantity that does not vary.
pub fn segments(
    panel: &Panel,
    camera: &Camera,
    framing: &Framing,
    aspect: f64,
    span: (f64, f64),
) -> Vec<Segment> {
    segments_cut(panel, camera, framing, aspect, span, None)
}

/// [`segments`], less what a [`Section`] cuts away.
///
/// **Decided in the world, before the projection**, because a [`Segment`] carries only where its
/// ends land on the screen and a plane is somewhere in the scene. A sample's cross goes with its
/// sample; a path's piece and a bond's half go when either end is cut away, which drops the piece
/// that straddles the plane rather than shortening it — the same rule the editor's painter applies
/// to a line, and a line is too thin for the difference to be a picture.
pub fn segments_cut(
    panel: &Panel,
    camera: &Camera,
    framing: &Framing,
    aspect: f64,
    span: (f64, f64),
    section: Option<&Section>,
) -> Vec<Segment> {
    let kept = |p: [f64; 3]| section.is_none_or(|s| s.keeps(p));
    let mut out = Vec::new();

    // **A cross, for the two panels that are not lines.** A body and a field sample are points,
    // and this shell has one pipeline, which draws segments — so each becomes two of them, in
    // *screen* space so a sample near the eye is no larger than one far from it. Depth comes from
    // the projection and the sort below is what puts the far ones behind.
    //
    // Written because the shell refused every scene that ships. It drew `Panel::Paths` only, and
    // `PanelData::paths` is built by two examples and by tests and by no `Domain` at all: none of
    // the thirty scenes could be drawn by `pantometry view` or captured by its `--snapshot`.
    let mut cross = |at: [f64; 3], shade: f64| {
        if !kept(at) {
            return;
        }
        let c = camera.project(at, framing, aspect);
        const ARM: f64 = 0.006;
        let tick = |dx: f64, dy: f64| Projected {
            x: c.x + dx,
            y: c.y + dy,
            depth: c.depth,
        };
        out.push(Segment {
            from: tick(-ARM, 0.0),
            to: tick(ARM, 0.0),
            shade,
        });
        out.push(Segment {
            from: tick(0.0, -ARM),
            to: tick(0.0, ARM),
            shade,
        });
    };

    let (lo, hi) = span;
    let width = if hi > lo { hi - lo } else { 1.0 };
    let shade_of = |v: f64| ((v - lo) / width).clamp(0.0, 1.0);

    // Not for a body whose size the run says: that one is a ball, which is triangles and the
    // caller's to draw, and a cross would stick out of a small one.
    if let (Panel::Points { values, .. }, []) = (panel, panel.radii()) {
        let placed = panel.placed_positions();
        for (at, v) in placed.iter().zip(values) {
            if v.is_finite() {
                cross(*at, shade_of(*v));
            }
        }
    }

    if matches!(panel, Panel::Field { .. }) {
        // **A stride, because a field is not a handful of bodies.** Scene 29 is 26 x 26 x 12 and
        // scene 16 is larger; every sample would be two segments each and most of them behind
        // another. The budget is the same shape `editor_core::field_splats` uses and the walk is
        // the same walk — `Panel::field_samples`, so the two pictures cannot disagree about where
        // a sample is.
        const MOST: usize = 20_000;
        let (nx, ny, nz) = match panel {
            Panel::Field { nx, ny, nz, .. } => (*nx, *ny, *nz),
            _ => (0, 0, 0),
        };
        let total = nx * ny * nz;
        let stride = if total > MOST {
            ((total as f64 / MOST as f64).cbrt().ceil() as usize).max(1)
        } else {
            1
        };
        for (at, v) in panel.field_samples(stride) {
            cross(at, shade_of(v));
        }
    }

    if let Panel::Paths {
        starts,
        vertices,
        values,
        ..
    } = panel
    {
        let placed = panel.placed_vertices();
        for (k, start) in starts.iter().enumerate() {
            let from = *start as usize;
            let to = starts
                .get(k + 1)
                .map(|s| *s as usize)
                .unwrap_or(vertices.len() / 3);
            let shade = shade_of(values.get(k).copied().unwrap_or(0.0));
            for i in from..to.saturating_sub(1) {
                if !kept(placed[i]) || !kept(placed[i + 1]) {
                    continue;
                }
                // Through `placed_vertices` like the editor's two painters, so every place that
                // turns a panel into geometry applies the placement in one function rather than in
                // its own four lines. This was the last one that did not.
                let a = camera.project(placed[i], framing, aspect);
                let b = camera.project(placed[i + 1], framing, aspect);
                out.push(Segment {
                    from: a,
                    to: b,
                    shade,
                });
            }
        }
    }
    // **What joins the bodies, from the file.** A run carrying a protein said only "here are
    // forty-six points", and a picture of that is forty-six separate balls -- grapes, not a
    // chain. The connectivity is in the wire format now, so the chain is drawn from the data
    // rather than guessed from how close two bodies happen to be.
    //
    // Here rather than in the branch above because `cross` borrows `out` for as long as it is
    // callable. The order does not matter: the whole list is depth-sorted below.
    if let Panel::Points { values, bonds, .. } = panel {
        let placed = panel.placed_positions();
        // whole list is depth-sorted at the end.
        for pair in bonds.as_chunks::<2>().0 {
            let (a, b) = (pair[0] as usize, pair[1] as usize);
            // A bond naming a body that is not there is refused where the panel is built. A run
            // somebody else wrote is not somebody this trusts, so it is checked again here.
            let (Some(from), Some(to)) = (placed.get(a), placed.get(b)) else {
                continue;
            };
            let (Some(va), Some(vb)) = (values.get(a).copied(), values.get(b).copied()) else {
                continue;
            };
            if !va.is_finite() || !vb.is_finite() {
                continue;
            }
            // Each half in its own end's colour, so a bond between a mobile residue and a still
            // one reads as the gradient it is rather than as one or the other.
            let mid = [
                (from[0] + to[0]) / 2.0,
                (from[1] + to[1]) / 2.0,
                (from[2] + to[2]) / 2.0,
            ];
            for (p, q, v) in [(*from, mid, va), (mid, *to, vb)] {
                if !kept(p) || !kept(q) {
                    continue;
                }
                out.push(Segment {
                    from: camera.project(p, framing, aspect),
                    to: camera.project(q, framing, aspect),
                    shade: shade_of(v),
                });
            }
        }
    }

    out.sort_by(|a, b| {
        let (da, db) = (a.from.depth + a.to.depth, b.from.depth + b.to.depth);
        db.total_cmp(&da)
    });
    out
}
