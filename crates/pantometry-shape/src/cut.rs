//! A mesh cut by a grid: how much of each cell is solid, how much of each face is open, and how
//! much surface runs through each cell.

use crate::mesh::{Mesh, Triangle};
use glam::DVec3;
use pantometry_units::{Area, Length, LengthVec, Volume};
use std::collections::BTreeMap;

/// One of the grid's three directions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Axis {
    /// Along `i`.
    X,
    /// Along `j`.
    Y,
    /// Along `k`.
    Z,
}

impl Axis {
    fn index(self) -> usize {
        match self {
            Axis::X => 0,
            Axis::Y => 1,
            Axis::Z => 2,
        }
    }
}

/// The part of the surface that runs through one cell.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wetted {
    /// How much surface, summed over every piece in the cell.
    pub area: Area,
    /// `∫ n dA` over those pieces, in m²: the outward normal weighted by area. Its length is the
    /// area when the surface is flat in the cell, and less when it folds — a thin wall wholly
    /// inside one cell has two faces whose normals cancel.
    pub normal: DVec3,
    /// The area-weighted centre of the pieces. Off a curved surface, on the side it curves
    /// toward: see [`Wetted::surface`].
    pub centroid: LengthVec,
    /// A point **on** the surface, by the centroid: where the line through the centroid along the
    /// normal meets the nearest piece.
    ///
    /// The centroid of a curved piece lies off it by about `a²/4r`, for a piece of radius `a` on a
    /// surface of radius `r` — `1/(12π)`, 0.027 of a cell, for a piece of one cell² on a ball three
    /// cells in radius — and a wall's temperature is known only on the surface. Measured from the
    /// centroid, a distance to the surface is wrong by a share of the cell, and on a held shell
    /// the heat through its bore's walls came out 5.7% to 2.9% wrong as the bore went from 2.5 to
    /// 9 cells — barely shrinking with the cell. The centroid where the line meets no piece: a
    /// surface folded so that its normal is nothing.
    pub surface: LengthVec,
}

/// A closed mesh cut by a structured grid, cell by cell and face by face.
///
/// [`Voxels`](crate::Voxels) answers *is this cell solid*, one bit a cell, and a round bar drawn
/// that way has a surface `4/π` as large as the bar's at every cell size, a ball `3/2` — the
/// staircase does not converge to the area, so neither does anything a film does on it. This
/// answers how much: per cell the solid **fraction** of its volume, per face the **aperture**, the
/// share of the face inside the solid, and the **wetted** surface that runs through the cell. A
/// finite-volume scheme on a grid of these is what the commercial Cartesian solvers run, and the
/// geometry is the part a solver cannot get back later.
///
/// # Exact, from one operation
///
/// Each triangle is cut by the grid's planes into convex pieces, each piece in one cell. Their
/// areas sum to the mesh's. Everything else follows from the divergence theorem on the solid part
/// of a cell, so there is no sampling and no tolerance in it:
///
/// - with the field `(1, 0, 0)`, the flux through a cell's solid part is zero, so the aperture of
///   its high `x` face is its low face's minus `∫ n_x dA` over the pieces inside. Swept along a row
///   from the grid's edge, where nothing is solid, that gives every `x` aperture; `y` and `z` the
///   same way;
/// - with the field `(x − x_low, 0, 0)` the divergence is one, so the solid volume is
///   `∫ (x − x_low) n_x dA` over the pieces plus `dx` times the high face's aperture.
///
/// The second works along any axis and the three must agree; the fraction is their mean, and
/// [`CutCells::disagreement`] says by how much they did not. The sweep must also end where it
/// began, at nothing, on the far side of the grid: [`CutCells::residual`] is how far it did not.
/// Both are rounding for a closed mesh. They see a piece the cut lost or put in the wrong row, at
/// its own size; they do **not** see a piece put on the wrong side of a plane it lies in, which
/// moves the surface and the apertures consistently and leaves both at zero.
///
/// # Cut in the grid's own units
///
/// Every vertex is taken to the grid's frame in cells, `(v − origin) / dx`, before anything is
/// cut, so each plane is a whole number and the rounding is ulps of the grid's extent in cells
/// rather than of the world's coordinates. Cut in metres, a ball of radius five cells on a
/// `1e-7` m grid a metre from the origin came out with cells `1 + 1.2e-9` solid and was refused as
/// two parts overlapping. Shared vertices go through one expression and stay one set of bits, so
/// the mesh is still closed.
///
/// # A face on a grid plane is the solid's wall
///
/// A box placed on whole cells has faces lying exactly in the grid's planes, and a piece there
/// belongs to two cells. It goes to the one the solid is in — the side its normal points away
/// from — so an aperture there is zero and the face is wetted area of the solid cell. Given to the
/// other cell it would be surface in a cell with nothing in it. The grid's own outer faces are
/// therefore never open: a solid that fills the grid has its faces as wetted area in the cells
/// along the edge, which is where a boundary condition acts.
///
/// # The numbers are not clamped
///
/// A fraction is in `[0, 1]` up to rounding, and a cell the surface only touches can come out as
/// `−1e-17`. Clamping it would break the sums the type is built on — [`CutCells::volume`] equal to
/// the mesh's — for nothing a solver can use, so it is left as computed.
#[derive(Clone, Debug)]
pub struct CutCells {
    counts: (usize, usize, usize),
    origin: DVec3,
    dx: f64,
    fraction: Vec<f64>,
    /// Per axis, the face on the low side of each cell, with one more along that axis for the far
    /// side: `(n_x + 1) n_y n_z` for `x`.
    aperture: [Vec<f64>; 3],
    /// The cells the surface runs through, sorted by index.
    wetted: Vec<(usize, Wetted)>,
    /// The same surface by cell and label, sorted by both.
    walls: Vec<(usize, usize, Wetted)>,
    /// Per cell, the centre of its solid part from its low corner, in cells.
    solid: Vec<DVec3>,
    residual: f64,
    disagreement: f64,
}

/// What the pieces in one cell add up to, in cells, while they are being cut.
#[derive(Clone, Copy, Debug, Default)]
struct Sum {
    area: f64,
    /// `∫ n dA`.
    normal: DVec3,
    /// `∫ x dA`.
    first: DVec3,
    /// Per axis `a`, `∫ (x_a − low_a) n_a dA`.
    moment: DVec3,
    /// Per axis `a`, `∫ (x_a − low_a)² n_a dA`.
    second: DVec3,
}

/// One piece, in cells, added to its cell's sums. A piece of no area adds nothing, and no cell is
/// started for it.
#[cfg(test)]
fn add_piece(sums: &mut BTreeMap<usize, Sum>, key: usize, cell: [usize; 3], piece: &[DVec3]) {
    let low = DVec3::new(cell[0] as f64, cell[1] as f64, cell[2] as f64);
    if let Some(m) = measure(piece, low) {
        add(sums.entry(key).or_default(), &m, low);
    }
}

fn add(s: &mut Sum, m: &Measured, low: DVec3) {
    s.area += m.area;
    s.normal += m.vector;
    s.first += m.centroid * m.area;
    s.moment += m.vector * (m.centroid - low);
    s.second += m.second;
}

/// A cell's summed surface, back in metres, with the point on it `aim` found.
fn wetted_of(s: &Sum, aim: &Aim, o: DVec3, dx: f64) -> Wetted {
    Wetted {
        area: Area::from_si(s.area * dx * dx),
        normal: s.normal * (dx * dx),
        centroid: LengthVec::from_si(o + s.first / s.area * dx),
        surface: LengthVec::from_si(o + aim.point() * dx),
    }
}

/// The line through a cell's centroid along its normal, in cells, and the nearest point on it
/// that lies on a piece so far.
#[derive(Clone, Copy, Debug)]
struct Aim {
    from: DVec3,
    /// Unit, or zero where the normal is nothing.
    along: DVec3,
    /// The distance along the line and the point.
    best: Option<(f64, DVec3)>,
}

impl Aim {
    fn new(s: &Sum) -> Aim {
        let length = s.normal.length();
        Aim {
            from: s.first / s.area,
            along: if length > 0.0 {
                s.normal / length
            } else {
                DVec3::ZERO
            },
            best: None,
        }
    }

    /// Where the line meets `piece`, a planar convex polygon, if it does and nearer than any
    /// before. A piece facing against the cell's normal is passed over: it is the far side of a
    /// fold, not the surface the normal says.
    fn offer(&mut self, piece: &[DVec3]) {
        let p0 = piece[0];
        let mut normal = DVec3::ZERO;
        for w in piece[1..].windows(2) {
            normal += (w[0] - p0).cross(w[1] - p0);
        }
        let facing = normal.dot(self.along);
        if facing.is_nan() || facing <= 0.0 {
            return;
        }
        let s = (p0 - self.from).dot(normal) / facing;
        let x = self.from + self.along * s;
        let size = normal.length();
        // Inside every edge, to rounding: in cells, an edge and the piece are at most a cell.
        let inside = (0..piece.len()).all(|i| {
            let (a, b) = (piece[i], piece[(i + 1) % piece.len()]);
            (b - a).cross(x - a).dot(normal) >= -1e-12 * size
        });
        // Strictly nearer, so the first of two equally near is kept whatever the platform.
        let nearer = match self.best {
            None => true,
            Some((d, _)) => s.abs() < d,
        };
        if inside && nearer {
            self.best = Some((s.abs(), x));
        }
    }

    fn point(&self) -> DVec3 {
        self.best.map_or(self.from, |(_, x)| x)
    }
}

/// The larger of two, and `NaN` if either is: `f64::max` drops a `NaN`, which in a check is a
/// failure reported as a pass.
fn worse(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

/// The apertures, the three volumes' mean, the solid parts' centres, the residual and the
/// disagreement, from the sums.
struct Swept {
    fraction: Vec<f64>,
    aperture: [Vec<f64>; 3],
    solid: Vec<DVec3>,
    residual: f64,
    disagreement: f64,
}

fn sweep(sums: &BTreeMap<usize, Sum>, n: [usize; 3]) -> Swept {
    let cells = n[0] * n[1] * n[2];
    let index = |c: [usize; 3]| c[0] + n[0] * (c[1] + n[1] * c[2]);
    let mut aperture: [Vec<f64>; 3] = [
        vec![0.0; (n[0] + 1) * n[1] * n[2]],
        vec![0.0; n[0] * (n[1] + 1) * n[2]],
        vec![0.0; n[0] * n[1] * (n[2] + 1)],
    ];
    let mut volume_by = [vec![0.0; cells], vec![0.0; cells], vec![0.0; cells]];
    // Per axis `a`, `∫ (x_a − low_a) dV` over the solid part: the field `(x_a − low_a)²/2` along
    // `a` has that divergence, and its flux is the pieces' half second moment plus half the high
    // face's aperture, the low face's being at zero.
    let mut first = vec![DVec3::ZERO; cells];
    let mut residual: f64 = 0.0;
    for a in 0..3 {
        // The face counts along each axis for this axis's array.
        let mut m = n;
        m[a] += 1;
        let face = |f: [usize; 3]| f[0] + m[0] * (f[1] + m[1] * f[2]);
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        for v in 0..n[c] {
            for u in 0..n[b] {
                // The open share of the face on the low side of the cell being swept.
                let mut open = 0.0;
                for q in 0..n[a] {
                    let mut cell = [0; 3];
                    cell[a] = q;
                    cell[b] = u;
                    cell[c] = v;
                    let s = sums.get(&index(cell)).copied().unwrap_or_default();
                    aperture[a][face(cell)] = open;
                    let high = open - s.normal[a];
                    volume_by[a][index(cell)] = s.moment[a] + high;
                    first[index(cell)][a] = 0.5 * (s.second[a] + high);
                    open = high;
                    cell[a] = q + 1;
                    aperture[a][face(cell)] = open;
                }
                residual = worse(residual, open.abs());
            }
        }
    }
    let mut disagreement: f64 = 0.0;
    let fraction: Vec<f64> = (0..cells)
        .map(|i| {
            let (x, y, z) = (volume_by[0][i], volume_by[1][i], volume_by[2][i]);
            disagreement = worse(
                disagreement,
                worse((x - y).abs(), worse((y - z).abs(), (z - x).abs())),
            );
            (x + y + z) / 3.0
        })
        .collect();
    // A solid part's centre is inside its cell. Held there, because a part of a billionth of the
    // cell divides one rounding by another and can land anywhere.
    let solid = (0..cells)
        .map(|i| {
            if fraction[i] > 0.0 {
                (first[i] / fraction[i]).clamp(DVec3::ZERO, DVec3::ONE)
            } else {
                DVec3::splat(0.5)
            }
        })
        .collect();
    Swept {
        fraction,
        aperture,
        solid,
        residual,
        disagreement,
    }
}

impl CutCells {
    /// Cut `mesh` by a grid somebody else chose: a stated origin, cell count and cell.
    ///
    /// Refuses what [`Voxels::onto`](crate::Voxels::onto) refuses — a cell size that is not a
    /// positive number, an empty grid, an open mesh, and a mesh that does not fit, with both boxes
    /// named — and a vertex that is not a number, a mesh wound inside out, and one whose parts
    /// leave a cell less than empty or more than full: a part wound inside out among others wound
    /// right, or two parts overlapping.
    ///
    /// For a [`Primitive`](crate::Primitive), cut its [`Primitive::mesh`](crate::Primitive::mesh).
    pub fn onto(
        mesh: &Mesh,
        origin: LengthVec,
        counts: (usize, usize, usize),
        cell: Length,
    ) -> Result<CutCells, String> {
        CutCells::onto_labelled(mesh, origin, counts, cell, |_| 0)
    }

    /// [`CutCells::onto`], with each triangle given a label by `label`, and the surface in each
    /// cell kept apart by label as well as summed: see [`CutCells::walls`].
    ///
    /// **Why the surface needs labels.** A boundary condition belongs to a surface, and one cell
    /// can hold pieces of two: where a cylinder's end meets its side, the cell's sum is one area
    /// with one normal pointing between them, and an end held at one temperature and a side
    /// insulated cannot both be said of it. The mesh carries no labels — STL has none — so the
    /// caller states them, by whatever a triangle can be told by: its normal, where it is.
    pub fn onto_labelled(
        mesh: &Mesh,
        origin: LengthVec,
        counts: (usize, usize, usize),
        cell: Length,
        label: impl Fn(&Triangle) -> usize,
    ) -> Result<CutCells, String> {
        let dx = cell.to_si();
        if !(dx.is_finite() && dx > 0.0) {
            return Err(format!("a cell size must be finite and positive, is {dx}"));
        }
        if counts.0 == 0 || counts.1 == 0 || counts.2 == 0 {
            return Err(format!("a grid of {counts:?} cells holds nothing"));
        }
        let o = origin.to_si();
        if !o.is_finite() {
            return Err(format!("a grid's origin must be finite, is {o:?} m"));
        }
        // Before `is_closed`, which matches a NaN vertex to itself by its bits, and before the
        // bounds, whose `min` and `max` step over one.
        if let Some(t) = mesh
            .triangles()
            .iter()
            .find(|t| !(t.a.is_finite() && t.b.is_finite() && t.c.is_finite()))
        {
            return Err(format!(
                "the mesh has a vertex that is not a number, in the triangle {t:?}"
            ));
        }
        if !mesh.is_closed() {
            return Err(
                "the mesh is not closed: some edge is not shared by exactly two triangles, so \
                 it has no inside to cut"
                    .to_string(),
            );
        }
        let (low, high) = mesh
            .bounds()
            .ok_or_else(|| "an empty mesh has nothing to cut".to_string())?;
        let (low, high) = (low.to_si(), high.to_si());
        let n = [counts.0, counts.1, counts.2];
        let far = o + DVec3::new(n[0] as f64, n[1] as f64, n[2] as f64) * dx;
        let fits = low.x >= o.x
            && low.y >= o.y
            && low.z >= o.z
            && high.x <= far.x
            && high.y <= far.y
            && high.z <= far.z;
        if !fits {
            return Err(format!(
                "the mesh spans ({:.4}, {:.4}, {:.4}) to ({:.4}, {:.4}, {:.4}) m and the grid \
                 covers ({:.4}, {:.4}, {:.4}) to ({:.4}, {:.4}, {:.4}) m, so part of it would be \
                 cut off — a part with its corner missing runs and audits and answers about a \
                 different shape, so it is refused rather than cropped",
                low.x, low.y, low.z, high.x, high.y, high.z, o.x, o.y, o.z, far.x, far.y, far.z
            ));
        }
        // In cells, from the grid's corner. Held to the grid, which moves a vertex the fit above
        // let through at most the rounding of the division: a far face computed as `o + n·dx`
        // and divided back need not land on `n` exactly.
        let top = DVec3::new(n[0] as f64, n[1] as f64, n[2] as f64);
        let local = |v: DVec3| ((v - o) / dx).clamp(DVec3::ZERO, top);
        let triangles: Vec<[DVec3; 3]> = mesh
            .triangles()
            .iter()
            .map(|t| [local(t.a), local(t.b), local(t.c)])
            .collect();
        // About the grid's corner, not the world's origin: summed from a point a metre away, the
        // tetrahedra of a small part cancel to their rounding and a part wound right reads as
        // wound inside out.
        let volume: f64 = triangles
            .iter()
            .map(|t| t[0].dot(t[1].cross(t[2])) / 6.0)
            .sum();
        if volume.is_nan() || volume <= 0.0 {
            return Err(format!(
                "the mesh encloses {:e} m³: wound inside out, every fraction would be negative",
                volume * dx * dx * dx
            ));
        }

        let index = |c: [usize; 3]| c[0] + n[0] * (c[1] + n[1] * c[2]);
        let mut sums: BTreeMap<usize, Sum> = BTreeMap::new();
        // The same pieces by cell and label; only their surface is read from these.
        let mut labelled: BTreeMap<(usize, usize), Sum> = BTreeMap::new();
        let names: Vec<usize> = mesh.triangles().iter().map(&label).collect();
        for (t, &name) in triangles.iter().zip(&names) {
            let normal = (t[1] - t[0]).cross(t[2] - t[0]);
            for_each_piece(t, normal, n, &mut |cell, piece| {
                let low = DVec3::new(cell[0] as f64, cell[1] as f64, cell[2] as f64);
                if let Some(m) = measure(piece, low) {
                    add(sums.entry(index(cell)).or_default(), &m, low);
                    add(labelled.entry((index(cell), name)).or_default(), &m, low);
                }
            });
        }
        let Swept {
            fraction,
            aperture,
            solid,
            residual,
            disagreement,
        } = sweep(&sums, n);
        // A whole mesh can enclose a positive volume and still have a part wound inside out, or two
        // parts that overlap: a cell then holds less than nothing or more than itself, and every
        // sum above still closes. Rounding here is ulps of the grid's extent in cells — `1e-13`
        // across a thousand cells — so a billionth of a cell is far above it and far below any
        // part a grid could hold.
        if let Some((at, f)) = fraction
            .iter()
            .enumerate()
            .find(|(_, f)| f.is_nan() || **f < -1e-9 || **f > 1.0 + 1e-9)
        {
            let (i, j, k) = (at % n[0], (at / n[0]) % n[1], at / (n[0] * n[1]));
            let why = if *f > 1.0 {
                "more than the whole cell: two parts of the mesh overlap and count the same \
                 space twice"
            } else {
                "less than nothing: some part of the mesh is wound inside out"
            };
            return Err(format!("cell ({i}, {j}, {k}) comes out {f} solid, {why}"));
        }
        // A point on the surface by each centroid, from the pieces cut again: keeping them from
        // the first cut would hold the whole cut mesh at once.
        let mut aim: BTreeMap<usize, Aim> = sums
            .iter()
            .filter(|(_, s)| s.area > 0.0)
            .map(|(&i, s)| (i, Aim::new(s)))
            .collect();
        let mut aim_labelled: BTreeMap<(usize, usize), Aim> = labelled
            .iter()
            .filter(|(_, s)| s.area > 0.0)
            .map(|(&key, s)| (key, Aim::new(s)))
            .collect();
        for (t, &name) in triangles.iter().zip(&names) {
            let normal = (t[1] - t[0]).cross(t[2] - t[0]);
            for_each_piece(t, normal, n, &mut |cell, piece| {
                if let Some(a) = aim.get_mut(&index(cell)) {
                    a.offer(piece);
                }
                if let Some(a) = aim_labelled.get_mut(&(index(cell), name)) {
                    a.offer(piece);
                }
            });
        }
        // Back to metres. The index order of the map is the order of the list.
        let wetted: Vec<(usize, Wetted)> = sums
            .iter()
            .filter(|(_, s)| s.area > 0.0)
            .map(|(&i, s)| (i, wetted_of(s, &aim[&i], o, dx)))
            .collect();
        let walls: Vec<(usize, usize, Wetted)> = labelled
            .iter()
            .filter(|(_, s)| s.area > 0.0)
            .map(|(&(i, name), s)| (i, name, wetted_of(s, &aim_labelled[&(i, name)], o, dx)))
            .collect();
        Ok(CutCells {
            counts,
            origin: o,
            dx,
            fraction,
            aperture,
            wetted,
            walls,
            solid,
            residual,
            disagreement,
        })
    }

    /// Cells along each axis.
    pub fn counts(&self) -> (usize, usize, usize) {
        self.counts
    }

    /// The cell side.
    pub fn cell(&self) -> Length {
        Length::from_si(self.dx)
    }

    /// The low corner of cell `(0, 0, 0)`.
    pub fn origin(&self) -> LengthVec {
        LengthVec::from_si(self.origin)
    }

    fn at(&self, i: usize, j: usize, k: usize) -> usize {
        let (nx, ny, nz) = self.counts;
        assert!(
            i < nx && j < ny && k < nz,
            "cell ({i}, {j}, {k}) is outside a grid of {:?}",
            self.counts
        );
        i + nx * (j + ny * k)
    }

    /// The share of cell `(i, j, k)` that is solid: 1 inside, 0 outside, between where the surface
    /// cuts it. Panics outside the grid.
    pub fn fraction(&self, i: usize, j: usize, k: usize) -> f64 {
        self.fraction[self.at(i, j, k)]
    }

    /// The share of a face inside the solid: the face on the **low** side of cell `(i, j, k)`
    /// across `axis`. The index along `axis` runs one past the cells, to the grid's far side.
    /// Panics outside that.
    pub fn aperture(&self, axis: Axis, i: usize, j: usize, k: usize) -> f64 {
        let a = axis.index();
        let mut m = [self.counts.0, self.counts.1, self.counts.2];
        m[a] += 1;
        assert!(
            i < m[0] && j < m[1] && k < m[2],
            "face ({i}, {j}, {k}) across {axis:?} is outside a grid of {:?}",
            self.counts
        );
        self.aperture[a][i + m[0] * (j + m[1] * k)]
    }

    /// The surface in cell `(i, j, k)`, or `None` where none runs through it. Panics outside the
    /// grid.
    pub fn wetted(&self, i: usize, j: usize, k: usize) -> Option<Wetted> {
        let at = self.at(i, j, k);
        self.wetted
            .binary_search_by_key(&at, |(i, _)| *i)
            .ok()
            .map(|n| self.wetted[n].1)
    }

    /// The centre of the solid part of cell `(i, j, k)`, or `None` where the cell holds nothing.
    /// The centre of the cell where it is full. Panics outside the grid.
    ///
    /// Where a conduction scheme measures a cut cell from: a cell's centre can lie outside its solid
    /// part, and a distance from it to the surface can be nothing or negative. From the divergence
    /// theorem again, with the field `(x − x_low)²/2`, so exact as the fraction is; held inside the
    /// cell, which a part of a billionth of a cell can need, since its centre is then one rounding
    /// divided by another.
    pub fn solid_centroid(&self, i: usize, j: usize, k: usize) -> Option<LengthVec> {
        let at = self.at(i, j, k);
        (self.fraction[at] > 0.0).then(|| {
            let low = DVec3::new(i as f64, j as f64, k as f64);
            LengthVec::from_si(self.origin + (low + self.solid[at]) * self.dx)
        })
    }

    /// Every cell the surface runs through, as `((i, j, k), wetted)`, in index order.
    pub fn cut(&self) -> impl Iterator<Item = ((usize, usize, usize), Wetted)> + '_ {
        let (nx, ny, _) = self.counts;
        self.wetted
            .iter()
            .map(move |&(n, w)| ((n % nx, (n / nx) % ny, n / (nx * ny)), w))
    }

    /// The surface in every cell it runs through, kept apart by the label
    /// [`CutCells::onto_labelled`] gave its triangles, as `((i, j, k), label, wetted)` in index
    /// order and then label order. A cell's entries sum to its [`CutCells::wetted`]; with
    /// [`CutCells::onto`] every label is 0 and they are the same list.
    pub fn walls(&self) -> impl Iterator<Item = ((usize, usize, usize), usize, Wetted)> + '_ {
        let (nx, ny, _) = self.counts;
        self.walls
            .iter()
            .map(move |&(n, name, w)| ((n % nx, (n / nx) % ny, n / (nx * ny)), name, w))
    }

    /// The solid volume, `Σ fraction · dx³`: the mesh's own, to rounding.
    pub fn volume(&self) -> Volume {
        Volume::from_si(self.fraction.iter().sum::<f64>() * self.dx * self.dx * self.dx)
    }

    /// The wetted area over every cell: the mesh's own, to rounding.
    pub fn area(&self) -> Area {
        Area::from_si(self.wetted.iter().map(|(_, w)| w.area.to_si()).sum())
    }

    /// How far a sweep ended from nothing on the grid's far side, as a share of one face: the
    /// largest over every row in all three directions. Rounding for a closed mesh; a piece the cut
    /// lost or put in the wrong row shows here at its own size. `NaN` if any row was.
    pub fn residual(&self) -> f64 {
        self.residual
    }

    /// The largest difference between two of the three volumes a cell gets from the three
    /// directions, as a share of the cell. Rounding when the cut is right; `NaN` if any was.
    pub fn disagreement(&self) -> f64 {
        self.disagreement
    }
}

/// What one piece contributes.
struct Measured {
    /// `∫ n dA`.
    vector: DVec3,
    area: f64,
    centroid: DVec3,
    /// Per axis `a`, `∫ (x_a − low_a)² n_a dA`.
    second: DVec3,
}

/// A planar convex polygon's `∫ n dA`, its area, its centroid, and its second moments from
/// `low`; `None` for one of no area.
fn measure(piece: &[DVec3], low: DVec3) -> Option<Measured> {
    let p0 = piece[0];
    let mut vector = DVec3::ZERO;
    let mut fans: Vec<(DVec3, [DVec3; 3])> = Vec::with_capacity(piece.len());
    for w in piece[1..].windows(2) {
        let v = 0.5 * (w[0] - p0).cross(w[1] - p0);
        vector += v;
        fans.push((v, [p0, w[0], w[1]]));
    }
    let area = vector.length();
    if area == 0.0 {
        return None;
    }
    // Each fan triangle's share signed along the piece's normal: in a convex piece they all have
    // its orientation, and a sliver turned the other way by rounding counts against it.
    let unit = vector / area;
    let mut first = DVec3::ZERO;
    let mut square = DVec3::ZERO;
    let mut weight = 0.0;
    for (v, [a, b, c]) in fans {
        let w = v.dot(unit);
        first += (a + b + c) / 3.0 * w;
        // `∫ u² dA` over a triangle is its area times the mean of the six products of its
        // corners' `u`, taken in pairs with repetition, over the six of them.
        let (a, b, c) = (a - low, b - low, c - low);
        square += (a * a + b * b + c * c + a * b + b * c + c * a) * (w / 6.0);
        weight += w;
    }
    let centroid = if weight != 0.0 { first / weight } else { p0 };
    Some(Measured {
        vector,
        area,
        centroid,
        second: unit * square,
    })
}

/// Cut a triangle, in cells, into one convex piece per cell it crosses, handing each to `emit`
/// with the cell.
fn for_each_piece(
    triangle: &[DVec3; 3],
    normal: DVec3,
    n: [usize; 3],
    emit: &mut dyn FnMut([usize; 3], &[DVec3]),
) {
    let mut slabs: Vec<(usize, Vec<DVec3>)> = Vec::new();
    cut_along(triangle, 0, normal, n, &mut slabs);
    for (i, slab) in slabs {
        let mut rows: Vec<(usize, Vec<DVec3>)> = Vec::new();
        cut_along(&slab, 1, normal, n, &mut rows);
        for (j, row) in rows {
            let mut cells: Vec<(usize, Vec<DVec3>)> = Vec::new();
            cut_along(&row, 2, normal, n, &mut cells);
            for (k, piece) in cells {
                emit([i, j, k], &piece);
            }
        }
    }
}

/// Cut `polygon`, in cells, by the whole-number planes across axis `a`, pushing each non-empty
/// piece with the index of the slab it is in. A piece lying in a plane goes to the slab its normal
/// points away from — and a piece the grid's outer plane would send outside, which only a sliver
/// that rounding laid in that plane can be, goes to the edge slab: a part really wound inward there
/// leaves its cells less than empty, and that is refused by the fraction.
fn cut_along(
    polygon: &[DVec3],
    a: usize,
    normal: DVec3,
    n: [usize; 3],
    out: &mut Vec<(usize, Vec<DVec3>)>,
) {
    let edge = n[a] - 1;
    let least = polygon.iter().map(|v| v[a]).fold(f64::INFINITY, f64::min);
    let most = polygon
        .iter()
        .map(|v| v[a])
        .fold(f64::NEG_INFINITY, f64::max);
    // The planes are whole numbers, so the floor is the plane at or below the lowest vertex, and
    // the slab below it is where a piece lying in that plane may go.
    let mut plane = least.floor() as usize;
    let mut rest: Vec<DVec3> = polygon.to_vec();
    loop {
        let p = plane as f64;
        if p > most || plane > n[a] {
            if rest.len() >= 3 {
                out.push((plane.saturating_sub(1).min(edge), rest));
            }
            return;
        }
        let (below, above) = split(&rest, a, p, normal[a]);
        if below.len() >= 3 {
            out.push((plane.saturating_sub(1).min(edge), below));
        }
        rest = above;
        if rest.len() < 3 {
            return;
        }
        plane += 1;
    }
}

/// `polygon` split by the plane `x_a = p` into the part below and the part above. A vertex on the
/// plane is in both; a polygon wholly in the plane goes below when its normal points up — the
/// solid is below it — and above otherwise.
fn split(polygon: &[DVec3], a: usize, p: f64, normal_a: f64) -> (Vec<DVec3>, Vec<DVec3>) {
    let d: Vec<f64> = polygon.iter().map(|v| v[a] - p).collect();
    let below_any = d.iter().any(|&x| x < 0.0);
    let above_any = d.iter().any(|&x| x > 0.0);
    if !below_any && !above_any {
        return if normal_a > 0.0 {
            (polygon.to_vec(), Vec::new())
        } else {
            (Vec::new(), polygon.to_vec())
        };
    }
    if !above_any {
        return (polygon.to_vec(), Vec::new());
    }
    if !below_any {
        return (Vec::new(), polygon.to_vec());
    }
    let (mut below, mut above) = (Vec::new(), Vec::new());
    let count = polygon.len();
    for k in 0..count {
        let (u, du) = (polygon[k], d[k]);
        let (w, dw) = (polygon[(k + 1) % count], d[(k + 1) % count]);
        if du <= 0.0 {
            below.push(u);
        }
        if du >= 0.0 {
            above.push(u);
        }
        if (du < 0.0 && dw > 0.0) || (du > 0.0 && dw < 0.0) {
            // From the end below to the end above whichever way the edge runs, so the two
            // triangles sharing the edge cut it at the same point, and the point on the plane
            // exactly rather than an ulp either side of it.
            let ((s, ds), (e, de)) = if du < 0.0 {
                ((u, du), (w, dw))
            } else {
                ((w, dw), (u, du))
            };
            let mut x = s + (e - s) * (-ds / (de - ds));
            x[a] = p;
            below.push(x);
            above.push(x);
        }
    }
    (below, above)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Primitive;

    /// **The residual and the disagreement see a lost piece at its size.** A ball cut and one
    /// cell's sums dropped before the sweep: the row through it ends open by that cell's flux,
    /// which is what a cut that lost the piece would leave. They cannot be read as zero by
    /// construction — the tests that hold them small would hold nothing otherwise.
    #[test]
    fn a_lost_piece_shows_in_the_residual_and_the_disagreement() {
        let n = [8, 8, 8];
        let ball = Primitive::sphere(Length::from_si(2.9))
            .unwrap()
            .at(LengthVec::from_si(DVec3::new(4.1, 3.9, 4.2)))
            .unwrap()
            .mesh(24)
            .unwrap();
        let index = |c: [usize; 3]| c[0] + n[0] * (c[1] + n[1] * c[2]);
        let mut sums: BTreeMap<usize, Sum> = BTreeMap::new();
        for t in ball.triangles() {
            let t = [t.a, t.b, t.c];
            let normal = (t[1] - t[0]).cross(t[2] - t[0]);
            for_each_piece(&t, normal, n, &mut |cell, piece| {
                add_piece(&mut sums, index(cell), cell, piece);
            });
        }
        let whole = sweep(&sums, n);
        assert!(whole.residual < 1e-13 && whole.disagreement < 1e-13);
        // The cell with the largest flux along x, removed.
        let (&lost, s) = sums
            .iter()
            .max_by(|a, b| a.1.normal.x.abs().total_cmp(&b.1.normal.x.abs()))
            .unwrap();
        let flux = s.normal.x.abs();
        assert!(flux > 0.1, "the piece is a tenth of a face or more: {flux}");
        sums.remove(&lost);
        let broken = sweep(&sums, n);
        assert!(
            (broken.residual - flux).abs() < 1e-12,
            "the residual is {} for a flux of {flux}",
            broken.residual
        );
        assert!(broken.disagreement > 0.01, "{}", broken.disagreement);
    }

    /// **A piece lying in an outer plane stays in the grid**, whichever way it faces. Facing out it
    /// is the wall of the edge cell; facing in, which only a sliver rounding laid in the plane can
    /// do, it goes to the edge cell too — slab `n` would alias the next row's first cell, and slab
    /// `−1` does not exist — and a part really wound inward is refused by its fraction instead.
    #[test]
    fn a_piece_in_an_outer_plane_stays_in_the_edge_slab() {
        let n = [4, 4, 4];
        let at = |x: f64| {
            vec![
                DVec3::new(x, 0.2, 0.2),
                DVec3::new(x, 0.8, 0.2),
                DVec3::new(x, 0.2, 0.8),
            ]
        };
        for (x, facing, slab) in [
            (0.0, -1.0, 0),
            (0.0, 1.0, 0),
            (4.0, 1.0, 3),
            (4.0, -1.0, 3),
            (2.0, 1.0, 1),
            (2.0, -1.0, 2),
        ] {
            let mut out = Vec::new();
            cut_along(&at(x), 0, DVec3::new(facing, 0.0, 0.0), n, &mut out);
            let slabs: Vec<usize> = out.iter().map(|(s, _)| *s).collect();
            assert_eq!(slabs, vec![slab], "in plane {x}, facing {facing}");
        }
    }

    /// **A `NaN` is reported, not stepped over**, as `f64::max` would.
    #[test]
    fn worse_keeps_a_nan() {
        assert!(worse(0.0, f64::NAN).is_nan());
        assert!(worse(f64::NAN, 1.0).is_nan());
        assert_eq!(worse(1.0, 2.0), 2.0);
    }
}
