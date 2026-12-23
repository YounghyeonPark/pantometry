//! One frame as VTK XML, so ParaView and VisIt are the post-processor.
//!
//! # Why VTK, when glTF and USD are already here
//!
//! glTF and USD carry **geometry**: a surface, coloured. What a field becomes there is the boundary
//! of its cells or one level of it, and the values arrive as colours on a ramp this crate chose.
//! The numbers themselves do not survive the trip, and a person who wants to slice the part, plot
//! along a line or threshold at a value has nothing to do it with.
//!
//! VTK carries the **field**: every sample, at the place it was taken, as the number the solver
//! held. ParaView is the post-processor most people who would run this already have, and it slices,
//! clips, thresholds and plots over lines on its own. This writes what it reads and lets it do the
//! rest.
//!
//! # What each shape becomes
//!
//! | panel | file | where the values go |
//! | --- | --- | --- |
//! | a field, [`Lattice::Nodal`] | `.vti` image data | point data, one per sample |
//! | a field, [`Lattice::Centred`] | `.vti` image data | **cell** data, one per cell |
//! | bodies | `.vtp` poly data, a vertex each and a line per bond | point data |
//! | paths | `.vtp` poly data, a polyline each | cell data, one per path |
//! | a surface | `.vtp` poly data, its triangles | point data |
//!
//! A frame of several domains is a `.vtm` multiblock that names one file per panel — except a
//! panel that is another field of one, below.
//!
//! # Another field of a panel, on its image
//!
//! A panel that is [another field of](Panel::of) one — a structure's displacement components and
//! its stress, beside the `|u|` the structure is drawn as — goes into that panel's `.vti` as one
//! more array when its image is that panel's to the bit, rather than into a file of its own. One
//! dataset is what ParaView needs to **warp a part by its displacement and colour the warped part
//! by its stress**: a filter acts on one dataset, and two datasets of the same solid are two
//! solids in one place. Three such fields named `"… x"`, `"… y"` and `"… z"` are also written as
//! one three-component vector, the attribute's `Vectors`, which is what *Warp By Vector* reads.
//! A field of a panel on another image keeps its own file, and a note says so.
//!
//! **A centred field is written as cells, not as points**, and that is the decision the rest
//! follows from. A finite-volume solver's value is the average over a cell; written as a point at
//! the cell's centre, ParaView would interpolate between centres and draw a block that stops half
//! a cell short of its own surface — the defect `Lattice` was introduced to stop. As cell data the
//! value fills the cell it is the average of, and the image's points sit on the cell boundaries,
//! where the box the domain occupies says they are.
//!
//! # Binary, and why it is not optional
//!
//! Every data array is `format="binary"`: base64 of the raw little-endian bytes. Two reasons, and
//! the first decides it. **VTK's ASCII reader parses with a C++ stream**, which does not read
//! `nan` or `inf`; a void cell is `NaN` in this workspace, so an ASCII file of any part with a hole
//! in it would not open. And binary is the bits: a value read back is the value written, with
//! nothing to round, which is what a test can then hold to equality.
//!
//! # Absence, hidden rather than coloured
//!
//! A cell no solid occupies holds no value and the field says so with a non-finite number. It is
//! written as it is — the bits are the record — and marked in a `vtkGhostType` array as **hidden**:
//! `HIDDENCELL` for a cell, `HIDDENPOINT` for a point. ParaView then draws the part's real shape and
//! leaves the void empty, where a `NaN` drawn in the NaN colour would read as a material.
//!
//! The array is written only when something is absent, so a solid block gains nothing.
//!
//! # Placed, in the file's own terms
//!
//! A panel's pose is written as the image's `Origin` and `Direction`, which is what VTK's image
//! data has for exactly this: point `(i, j, k)` sits at `Origin + Direction · (i·sx, j·sy, k·sz)`.
//! The extent stays the domain's own, as [`PanelData::Field`] keeps it. Poly data has no transform,
//! so bodies, paths and surfaces are written **posed** — in world coordinates — through
//! [`Placed::apply`], the one place a pose becomes a position.
//!
//! # One frame, or the run
//!
//! [`vtk`] writes one frame. [`vtk_series`] writes a run: a `.pvd` collection — ParaView's
//! time-series index — naming each frame's `.vtm` at its time, so the time slider steps through
//! the run and every frame is the same multiblock [`vtk`] would have written for it alone.

use pantometry_scene::{Frame, Lattice, Panel, PanelData, Placed};

/// One file of a frame: where it goes, relative to the `.vtm` that names it, and what it holds.
pub struct Dataset {
    /// The path the `.vtm` names, relative to the `.vtm`'s own directory — `dir/01-plate.vti`.
    pub file: String,
    /// The VTK XML document.
    pub document: String,
}

/// A frame as VTK, and what the writer left out or decided.
pub struct Written {
    /// The `.vtm` multiblock that names every dataset. Write it beside the directory the
    /// datasets' paths start with.
    pub index: String,
    /// One file per panel that has something to write, in the frame's order.
    pub datasets: Vec<Dataset>,
    /// Panels that produced no file, and why.
    pub skipped: Vec<String>,
    /// Choices this export made that a reader should know about.
    pub notes: Vec<String>,
}

/// `vtkDataSetAttributes::HIDDENPOINT`: a point no cell should be drawn through.
const HIDDEN_POINT: u8 = 2;
/// `vtkDataSetAttributes::HIDDENCELL`: a cell that is not drawn.
const HIDDEN_CELL: u8 = 32;

/// Write one frame as a VTK multiblock.
///
/// `dir` is the directory the datasets go in, relative to wherever the caller writes the index —
/// `"run"` for a `run.vtm` beside a `run/`. Each dataset is named for its place in the frame and
/// its domain, `run/01-plate.vti`, so two domains whose names differ only in characters a file
/// name cannot hold still get two files.
pub fn vtk(frame: &Frame, dir: &str) -> Written {
    let mut datasets = Vec::new();
    let mut skipped = Vec::new();
    let mut notes = Vec::new();
    let mut index = String::new();
    index.push_str("<?xml version=\"1.0\"?>\n");
    index.push_str(
        "<VTKFile type=\"vtkMultiBlockDataSet\" version=\"1.0\" byte_order=\"LittleEndian\" \
         header_type=\"UInt64\">\n  <vtkMultiBlockDataSet>\n",
    );
    // Every field's image, worked out once: whether it can be written, and where its points are.
    let grids: Vec<Option<Grid>> = frame.panels.iter().map(|p| grid(p, &mut skipped)).collect();
    let hosts = hosts(&frame.panels, &grids, &mut notes);
    for (n, panel) in frame.panels.iter().enumerate() {
        if hosts[n].is_some() {
            continue;
        }
        let riders: Vec<&Panel> = (0..frame.panels.len())
            .filter(|&m| hosts[m] == Some(n))
            .map(|m| &frame.panels[m])
            .collect();
        let Some((ext, document)) =
            dataset(frame, panel, grids[n], &riders, &mut skipped, &mut notes)
        else {
            continue;
        };
        let file = format!("{dir}/{:02}-{}.{ext}", n + 1, file_name(&panel.name));
        index.push_str(&format!(
            "    <DataSet index=\"{}\" name=\"{}\" file=\"{}\"/>\n",
            datasets.len(),
            attr(&panel.name),
            attr(&file)
        ));
        datasets.push(Dataset { file, document });
    }
    index.push_str("  </vtkMultiBlockDataSet>\n</VTKFile>\n");
    let unshaped = frame
        .readings
        .iter()
        .filter(|r| !frame.panels.iter().any(|p| p.name == r.domain))
        .count();
    if unshaped > 0 {
        notes.push(format!(
            "{unshaped} reading(s) belong to domains with no field, bodies or geometry, so no \
             dataset carries them: a .csv has every reading"
        ));
    }
    Written {
        index,
        datasets,
        skipped,
        notes,
    }
}

/// A run as VTK, and what the writer left out or decided.
pub struct Series {
    /// The `.pvd` collection, one entry per frame at its time. Write it beside the directory every
    /// path in `files` starts with.
    pub collection: String,
    /// Every file the collection reaches, paths relative to the `.pvd`'s own directory: each
    /// frame's `.vtm`, followed by that frame's datasets.
    pub files: Vec<Dataset>,
    /// What produced no file, and why — each reason once, however many frames gave it.
    pub skipped: Vec<String>,
    /// Choices this export made that a reader should know about, each once.
    pub notes: Vec<String>,
}

/// Write a run as a `.pvd` time series of multiblocks.
///
/// `dir` is the directory everything goes in, relative to wherever the caller writes the
/// collection — `"run"` for a `run.pvd` beside a `run/`. Frame `k` is `run/0007.vtm` with its
/// datasets in `run/0007/`, and that `.vtm` is, byte for byte, what [`vtk`] writes for the frame
/// with `"0007"` as its directory: the series is the frames, not a second writer of them.
///
/// The index has at least four digits and more when the run needs them, so a directory listing
/// sorts in time order.
pub fn vtk_series(frames: &[Frame], dir: &str) -> Series {
    let digits = frames.len().saturating_sub(1).to_string().len().max(4);
    let mut collection = header("Collection");
    collection.push_str("  <Collection>\n");
    let mut files = Vec::new();
    let mut skipped: Vec<String> = Vec::new();
    let mut notes: Vec<String> = Vec::new();
    let mut last: Option<f64> = None;
    let mut shared = 0usize;
    for (k, frame) in frames.iter().enumerate() {
        let name = format!("{k:0digits$}");
        if !frame.time_s.is_finite() {
            once(
                &mut skipped,
                vec![format!(
                    "frame {k}: its time {} is not one ParaView can place on the slider",
                    frame.time_s
                )],
            );
            continue;
        }
        // Both times are finite here, so `<=` names a time that went backwards as well as one
        // that stood still.
        if last.is_some_and(|t| frame.time_s <= t) {
            shared += 1;
        }
        last = Some(frame.time_s);
        let written = vtk(frame, &name);
        let index = format!("{dir}/{name}.vtm");
        collection.push_str(&format!(
            "    <DataSet timestep=\"{}\" group=\"\" part=\"0\" file=\"{}\"/>\n",
            list(&[frame.time_s]),
            attr(&index)
        ));
        files.push(Dataset {
            file: index,
            document: written.index,
        });
        for d in written.datasets {
            files.push(Dataset {
                file: format!("{dir}/{}", d.file),
                document: d.document,
            });
        }
        once(&mut skipped, written.skipped);
        once(&mut notes, written.notes);
    }
    collection.push_str("  </Collection>\n</VTKFile>\n");
    if shared > 0 {
        notes.push(format!(
            "{shared} frame(s) are no later than the frame before them; every frame is written, \
             and ParaView's slider shows one dataset per time"
        ));
    }
    Series {
        collection,
        files,
        skipped,
        notes,
    }
}

/// Add what was said to `into`, each line once: a panel skipped for the same reason in every
/// frame is one line, not one per frame.
fn once(into: &mut Vec<String>, said: Vec<String>) {
    for s in said {
        if !into.contains(&s) {
            into.push(s);
        }
    }
}

/// For each panel, the panel whose dataset it is written into, or `None` for a panel that is a
/// dataset of its own.
///
/// A panel goes into another's when it [is another field of](Panel::of) that panel and its image
/// is that panel's **to the bit**: the same points in the same place. Then it is the same solid
/// and the values are one more array on it, which is what lets ParaView warp a structure by its
/// displacement and colour the warped shape by its stress. A field of a panel on any other image
/// keeps a dataset of its own, and the note says so — a stress array on the wrong points would
/// be drawn on the wrong points, with nothing to show it.
fn hosts(panels: &[Panel], grids: &[Option<Grid>], notes: &mut Vec<String>) -> Vec<Option<usize>> {
    panels
        .iter()
        .enumerate()
        .map(|(i, panel)| {
            let (Some(of), Some(own)) = (&panel.of, grids[i]) else {
                return None;
            };
            // A host is a panel of its own: a field of a field would ride on a panel that is not
            // written, and be lost with it.
            let host = panels.iter().enumerate().position(|(j, p)| {
                j != i && p.of.is_none() && &p.name == of && grids[j].is_some_and(|g| g.same(&own))
            });
            if host.is_none() {
                notes.push(format!(
                    "{} is another field of {of} but not on the image {of} is written as, so it \
                     is a dataset of its own",
                    panel.name
                ));
            }
            host
        })
        .collect()
}

/// One panel as a VTK document and the extension it wants, or `None` with the reason in
/// `skipped`. `riders` are the other fields written into it as arrays of their own; only a field
/// has any.
fn dataset(
    frame: &Frame,
    panel: &Panel,
    grid: Option<Grid>,
    riders: &[&Panel],
    skipped: &mut Vec<String>,
    notes: &mut Vec<String>,
) -> Option<(&'static str, String)> {
    match &panel.data {
        // The reason a field has no image was said when its grid was worked out.
        PanelData::Field { .. } => grid.map(|g| ("vti", image(frame, panel, g, riders))),
        PanelData::Points {
            positions,
            values,
            labels,
            bonds,
            radii,
            ..
        } => {
            if positions.is_empty() {
                skipped.push(format!("{} holds no bodies", panel.name));
                return None;
            }
            if !labels.is_empty() {
                notes.push(format!(
                    "{}: the bodies' {} labels are not written — VTK's string arrays are a format \
                     of their own, and the .json carries them",
                    panel.name,
                    labels.len()
                ));
            }
            let verts: Vec<Vec<u32>> = (0..positions.len() as u32).map(|i| vec![i]).collect();
            let lines: Vec<Vec<u32>> = bonds.iter().map(|b| vec![b[0], b[1]]).collect();
            Some((
                "vtp",
                poly(
                    frame,
                    panel,
                    positions,
                    &verts,
                    &lines,
                    &[],
                    Values::Bodies(values, radii),
                ),
            ))
        }
        PanelData::Paths {
            vertices,
            starts,
            values,
            ..
        } => {
            if starts.is_empty() {
                skipped.push(format!("{} holds no paths", panel.name));
                return None;
            }
            let lines: Vec<Vec<u32>> = starts
                .iter()
                .enumerate()
                .map(|(k, &from)| {
                    let to = starts.get(k + 1).copied().unwrap_or(vertices.len());
                    (from as u32..to as u32).collect()
                })
                .collect();
            Some((
                "vtp",
                poly(
                    frame,
                    panel,
                    vertices,
                    &[],
                    &lines,
                    &[],
                    Values::Cells(values),
                ),
            ))
        }
        PanelData::Surface {
            positions,
            triangles,
            values,
            ..
        } => {
            if triangles.is_empty() {
                skipped.push(format!("{} is a surface with no triangles", panel.name));
                return None;
            }
            let polys: Vec<Vec<u32>> = triangles.iter().map(|t| t.to_vec()).collect();
            Some((
                "vtp",
                poly(
                    frame,
                    panel,
                    positions,
                    &[],
                    &[],
                    &polys,
                    Values::Points(values),
                ),
            ))
        }
    }
}

/// Where an image's points are: how many along each axis, how far apart, the first one's place in
/// the world and the turn of its axes.
#[derive(Clone, Copy, Debug)]
struct Grid {
    points: [usize; 3],
    spacing: [f64; 3],
    origin: [f64; 3],
    direction: [f64; 9],
}

impl Grid {
    /// The same points in the same place, to the bit.
    fn same(&self, other: &Grid) -> bool {
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        self.points == other.points
            && bits(&self.spacing) == bits(&other.spacing)
            && bits(&self.origin) == bits(&other.origin)
            && bits(&self.direction) == bits(&other.direction)
    }
}

/// A field's image, or `None` — with the reason in `skipped` — for a field that cannot be one.
/// `None` and nothing said for a panel that is not a field.
fn grid(panel: &Panel, skipped: &mut Vec<String>) -> Option<Grid> {
    let PanelData::Field {
        nx,
        ny,
        nz,
        extent_m,
        lattice,
        values,
    } = &panel.data
    else {
        return None;
    };
    let (counts, extent, lattice) = ([*nx, *ny, *nz], *extent_m, *lattice);
    let total = counts[0] * counts[1] * counts[2];
    if total == 0 || values.len() != total {
        skipped.push(format!(
            "{} is a {}x{}x{} field holding {} values",
            panel.name,
            counts[0],
            counts[1],
            counts[2],
            values.len()
        ));
        return None;
    }
    if extent.iter().any(|v| !v.is_finite()) {
        skipped.push(format!(
            "{}: the box it was sampled in is not finite, {extent:?}",
            panel.name
        ));
        return None;
    }
    // Per axis: how many image points, how far apart, and where the first one sits as a fraction
    // of the box.
    //
    // **Nodal**: one point per sample, `n − 1` gaps across the box. **Centred**: one *cell* per
    // sample, so `n + 1` points on the cell boundaries, `n` gaps. One sample along an axis is the
    // case `Lattice::along` puts at the middle; for a nodal field that is one point at the middle,
    // and for a centred one it is one cell spanning the box — unless the box has no thickness
    // there, when it is a flat image and its one layer of points lies in that plane.
    let mut points = [0usize; 3];
    let mut spacing = [0.0f64; 3];
    let mut first = [0.0f64; 3];
    for a in 0..3 {
        let (n, lo, hi) = (counts[a], extent[a], extent[a + 3]);
        let width = hi - lo;
        match (lattice, n) {
            (Lattice::Nodal, 1) | (Lattice::Centred, 1) if width == 0.0 => {
                points[a] = 1;
                spacing[a] = 1.0;
                first[a] = 0.0;
            }
            (Lattice::Nodal, 1) => {
                points[a] = 1;
                spacing[a] = width;
                first[a] = 0.5;
            }
            (Lattice::Nodal, n) => {
                points[a] = n;
                spacing[a] = width / (n - 1) as f64;
            }
            (Lattice::Centred, n) => {
                points[a] = n + 1;
                spacing[a] = width / n as f64;
            }
        }
        // A NaN width fails this as well as a zero or negative one.
        let spaced = spacing[a] > 0.0 && spacing[a].is_finite();
        if !spaced {
            skipped.push(format!(
                "{}: {n} samples across a box {width} m wide along axis {a}",
                panel.name
            ));
            return None;
        }
    }
    let local = [
        extent[0] + first[0] * (extent[3] - extent[0]),
        extent[1] + first[1] * (extent[4] - extent[1]),
        extent[2] + first[2] * (extent[5] - extent[2]),
    ];
    Some(Grid {
        points,
        spacing,
        origin: panel.place.apply(local),
        direction: rotation(panel.place),
    })
}

/// A field's lattice and values. Only called on fields.
fn values_of(panel: &Panel) -> (Lattice, &[f64]) {
    match &panel.data {
        PanelData::Field {
            lattice, values, ..
        } => (*lattice, values),
        _ => unreachable!("only a field has an image"),
    }
}

/// A field as image data, with each of `riders` — other fields of it on the same image — as an
/// array beside its own: point data for a nodal one, cell data for a centred one.
///
/// **Three riders that name one vector are written once more as that vector.** Fields named
/// `"{stem} x"`, `"{stem} y"` and `"{stem} z"`, on one lattice and in one unit, are the
/// components of `"{stem}"`, and the three-component array is what ParaView's *Warp By Vector*
/// reads. It is named as the attribute's `Vectors`, so it is the vector the filter picks first.
/// The components stay as arrays of their own, because a person who wants `x` alone should not
/// have to take it apart.
fn image(frame: &Frame, panel: &Panel, grid: Grid, riders: &[&Panel]) -> String {
    let points = grid.points;
    let whole = format!(
        "0 {} 0 {} 0 {}",
        points[0] - 1,
        points[1] - 1,
        points[2] - 1
    );

    let mut out = header("ImageData");
    out.push_str(&format!(
        "  <ImageData WholeExtent=\"{whole}\" Origin=\"{}\" Spacing=\"{}\" Direction=\"{}\">\n",
        list(&grid.origin),
        list(&grid.spacing),
        list(&grid.direction)
    ));
    field_data(&mut out, frame, panel);
    out.push_str(&format!("    <Piece Extent=\"{whole}\">\n"));
    let (own, _) = values_of(panel);
    // Point data before cell data, the order VTK's own writer puts them in.
    for (lattice, tag, hidden) in [
        (Lattice::Nodal, "PointData", HIDDEN_POINT),
        (Lattice::Centred, "CellData", HIDDEN_CELL),
    ] {
        let here: Vec<&Panel> = std::iter::once(panel)
            .filter(|_| own == lattice)
            .chain(riders.iter().copied().filter(|r| values_of(r).0 == lattice))
            .collect();
        let Some(first) = here.first() else {
            continue;
        };
        let vectors = vectors(&here);
        let mut open = format!("      <{tag} Scalars=\"{}\"", attr(&array_name(first)));
        if let Some((name, _)) = vectors.first() {
            open.push_str(&format!(" Vectors=\"{}\"", attr(name)));
        }
        out.push_str(&open);
        out.push_str(">\n");
        for p in &here {
            array(
                &mut out,
                "Float64",
                &array_name(p),
                1,
                &f64_bytes(values_of(p).1),
            );
        }
        for (name, interleaved) in &vectors {
            array(&mut out, "Float64", name, 3, &f64_bytes(interleaved));
        }
        // A value is hidden where any array of this attribute is absent there: a point whose
        // displacement is missing along one axis has no place to be drawn at.
        let absent: Vec<bool> = (0..values_of(first).1.len())
            .map(|k| here.iter().any(|p| !values_of(p).1[k].is_finite()))
            .collect();
        if absent.iter().any(|&a| a) {
            let ghost: Vec<u8> = absent.iter().map(|&a| if a { hidden } else { 0 }).collect();
            array(&mut out, "UInt8", "vtkGhostType", 1, &ghost);
        }
        out.push_str(&format!("      </{tag}>\n"));
    }
    out.push_str("    </Piece>\n  </ImageData>\n</VTKFile>\n");
    out
}

/// The vectors among one attribute's fields: each stem whose `" x"`, `" y"` and `" z"` are all
/// there in one unit, as its array name and its values interleaved `x y z` per sample, in the
/// order the `x` components appear.
fn vectors(fields: &[&Panel]) -> Vec<(String, Vec<f64>)> {
    let mut out = Vec::new();
    for x in fields {
        let Some(stem) = x.name.strip_suffix(" x") else {
            continue;
        };
        let find = |axis: &str| {
            fields
                .iter()
                .find(|p| p.name == format!("{stem} {axis}") && p.unit == x.unit)
        };
        let (Some(y), Some(z)) = (find("y"), find("z")) else {
            continue;
        };
        let (vx, vy, vz) = (values_of(x).1, values_of(y).1, values_of(z).1);
        let interleaved: Vec<f64> = (0..vx.len()).flat_map(|k| [vx[k], vy[k], vz[k]]).collect();
        let name = if x.unit.is_empty() {
            stem.to_string()
        } else {
            format!("{stem} [{}]", x.unit)
        };
        out.push((name, interleaved));
    }
    out
}

/// Where a poly dataset's values belong.
enum Values<'a> {
    /// One per point.
    Points(&'a [f64]),
    /// One per point, and how big each point is, when the run says: a second array to scale a
    /// sphere glyph by.
    Bodies(&'a [f64], &'a [f64]),
    /// One per cell, in the order the cells are written.
    Cells(&'a [f64]),
}

/// Points and their cells as poly data, posed into world coordinates.
fn poly(
    frame: &Frame,
    panel: &Panel,
    positions: &[[f64; 3]],
    verts: &[Vec<u32>],
    lines: &[Vec<u32>],
    polys: &[Vec<u32>],
    values: Values,
) -> String {
    let mut out = header("PolyData");
    out.push_str("  <PolyData>\n");
    field_data(&mut out, frame, panel);
    out.push_str(&format!(
        "    <Piece NumberOfPoints=\"{}\" NumberOfVerts=\"{}\" NumberOfLines=\"{}\" \
         NumberOfStrips=\"0\" NumberOfPolys=\"{}\">\n",
        positions.len(),
        verts.len(),
        lines.len(),
        polys.len()
    ));
    let name = array_name(panel);
    let (tag, v, radii) = match values {
        Values::Points(v) => ("PointData", v, &[][..]),
        Values::Bodies(v, radii) => ("PointData", v, radii),
        Values::Cells(v) => ("CellData", v, &[][..]),
    };
    out.push_str(&format!("      <{tag} Scalars=\"{}\">\n", attr(&name)));
    array(&mut out, "Float64", &name, 1, &f64_bytes(v));
    if !radii.is_empty() {
        array(&mut out, "Float64", "radius [m]", 1, &f64_bytes(radii));
    }
    out.push_str(&format!("      </{tag}>\n"));
    let posed: Vec<f64> = positions
        .iter()
        .flat_map(|p| panel.place.apply(*p))
        .collect();
    out.push_str("      <Points>\n");
    array(&mut out, "Float64", "Points", 3, &f64_bytes(&posed));
    out.push_str("      </Points>\n");
    for (tag, cells) in [("Verts", verts), ("Lines", lines), ("Polys", polys)] {
        if cells.is_empty() {
            continue;
        }
        let connectivity: Vec<i64> = cells.iter().flatten().map(|&i| i as i64).collect();
        // Where each cell **ends** in the connectivity, which is what the XML format means by
        // an offset: the first is the first cell's size, and there is no leading zero.
        let offsets: Vec<i64> = cells
            .iter()
            .scan(0i64, |end, c| {
                *end += c.len() as i64;
                Some(*end)
            })
            .collect();
        out.push_str(&format!("      <{tag}>\n"));
        array(
            &mut out,
            "Int64",
            "connectivity",
            1,
            &i64_bytes(&connectivity),
        );
        array(&mut out, "Int64", "offsets", 1, &i64_bytes(&offsets));
        out.push_str(&format!("      </{tag}>\n"));
    }
    out.push_str("    </Piece>\n  </PolyData>\n</VTKFile>\n");
    out
}

/// The opening of a VTK XML file of one dataset type.
fn header(kind: &str) -> String {
    format!(
        "<?xml version=\"1.0\"?>\n<VTKFile type=\"{kind}\" version=\"1.0\" \
         byte_order=\"LittleEndian\" header_type=\"UInt64\">\n"
    )
}

/// The frame's time, as `TimeValue` — the name ParaView reads a dataset's time from — and every
/// reading of this panel's domain, one array of one value each.
fn field_data(out: &mut String, frame: &Frame, panel: &Panel) {
    out.push_str("    <FieldData>\n");
    array(out, "Float64", "TimeValue", 1, &f64_bytes(&[frame.time_s]));
    for r in frame.readings.iter().filter(|r| r.domain == panel.name) {
        let name = if r.unit.is_empty() {
            r.label.clone()
        } else {
            format!("{} [{}]", r.label, r.unit)
        };
        array(out, "Float64", &name, 1, &f64_bytes(&[r.value]));
    }
    out.push_str("    </FieldData>\n");
}

/// What a panel's values are called in the file: the domain, and the unit when it has one.
fn array_name(panel: &Panel) -> String {
    if panel.unit.is_empty() {
        panel.name.clone()
    } else {
        format!("{} [{}]", panel.name, panel.unit)
    }
}

/// One `DataArray`, binary.
///
/// **The header and the data are encoded separately**, each with its own padding: the eight-byte
/// length first, then the bytes. That is what VTK's own writer does and what its reader expects —
/// encoded as one stream, a reader decoding the header's twelve characters would take the first
/// bytes of the data with it.
///
/// **`NumberOfTuples` on every array**, though point and cell data could do without it. A field
/// data array has no points or cells to be counted against, and without the attribute VTK 9.7
/// reads one as **empty**: the first file this wrote had a `TimeValue` that ParaView saw as no
/// value at all, and a reader of this crate's own could not tell.
fn array(out: &mut String, kind: &str, name: &str, components: usize, bytes: &[u8]) {
    let size = match kind {
        "UInt8" => 1,
        _ => 8,
    };
    let comps = if components > 1 {
        format!(" NumberOfComponents=\"{components}\"")
    } else {
        String::new()
    };
    out.push_str(&format!(
        "        <DataArray type=\"{kind}\" Name=\"{}\"{comps} NumberOfTuples=\"{}\" \
         format=\"binary\">",
        attr(name),
        bytes.len() / (size * components)
    ));
    out.push_str(&crate::gltf::base64(&(bytes.len() as u64).to_le_bytes()));
    out.push_str(&crate::gltf::base64(bytes));
    out.push_str("</DataArray>\n");
}

fn f64_bytes(v: &[f64]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

fn i64_bytes(v: &[i64]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

/// A pose's rotation as VTK's `Direction`: row-major, so **column** `j` is where index axis `j`
/// points in the world.
///
/// Each column is a unit axis put through [`Placed::apply`] with the move left out, so the turn
/// written here is the one every other writer applies, to the bit.
fn rotation(place: Placed) -> [f64; 9] {
    let turn = Placed {
        at_m: [0.0; 3],
        turn: place.turn,
    };
    let c = [
        turn.apply([1.0, 0.0, 0.0]),
        turn.apply([0.0, 1.0, 0.0]),
        turn.apply([0.0, 0.0, 1.0]),
    ];
    [
        c[0][0], c[1][0], c[2][0], c[0][1], c[1][1], c[2][1], c[0][2], c[1][2], c[2][2],
    ]
}

/// Numbers for an attribute: shortest round-trip form, exponent when it is shorter, so a reader
/// parsing them gets the same doubles back.
fn list(v: &[f64]) -> String {
    v.iter()
        .map(|x| format!("{x:e}"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// A string as an XML attribute value.
fn attr(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if c.is_control() => out.push(' '),
            c => out.push(c),
        }
    }
    out
}

/// A domain's name as a file name: letters, digits, `-` and `_`, the rest `_`.
fn file_name(s: &str) -> String {
    let out: String = s
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if out.is_empty() {
        "panel".into()
    } else {
        out
    }
}
