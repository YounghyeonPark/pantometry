//! Conduction on cut cells: a structured grid whose cells hold a share of a solid, whose faces are
//! open by a share, and whose surface runs through them where the solid's does.
//!
//! # A trial, held to closed forms
//!
//! This is the smallest scheme that can say whether cut cells beat the staircase, and it is here to
//! be measured: one substance, conduction only, a wall per labelled surface that is held at a
//! temperature, loses to a film that may radiate, or is insulated, a source spread over chosen cells by the solid
//! each holds, and the steady state or an explicit step. It is a [`Domain`] of its own, which
//! steps under a schedule's conservation audit and restores, and takes no heat off the bus.
//! [`Solid3D`](crate::Solid3D) is the domain a scene builds by default and this one the domain it
//! builds under `"surface": "cut"`; whether this becomes part of `Solid3D` is decided by what the
//! tests in `crates/pantometry/tests/cut_cells_against_the_staircase.rs` measure.
//!
//! Generating heat evenly, every node of a ball, a rod and a shell is 4.4 to 44 times nearer its
//! closed form at its own point than the staircase's, and the ball's and the rod's worst node
//! converge at second order. The temperatures are at points, which the mean of a curved field
//! is not: see [`CutSolid::temperature_at`].
//!
//! # The scheme
//!
//! Each node sits at the centre of its solid, not of its cell, which can lie outside the solid.
//!
//! - **Capacity** `f ρc dx³`, `f` the cell's solid share.
//! - **Across a face**, `kA [(T_q − T_p)/dx + ∇T·(e − Δ/dx)]`, `A = a dx²` the face's open part
//!   and `Δ` from one node to the other: the difference a cell apart, corrected by the gradient
//!   for the nodes not lying a cell apart along `e`. Exact for a linear field.
//! - **To a wall**, `kA [2(T_w − T_p)/d + …]`, `A` the surface in the cell, `T_w` held at a point
//!   on the surface, and `d` the node's distance in front of it along the normal but never under
//!   a quarter of a cell. The rest is the correction that makes it exact for a quadratic: the
//!   flux is read one-sided to second order from a probe `d` straight behind the wall's point,
//!   the probe's temperature and gradient taken from the node's by its gradient and second
//!   derivatives `H`. A film is in series with the first term's conductance.
//! - **The gradient and `H`** are a least-squares quadratic, weighted by the inverse square of the
//!   distance, through the nodes two faces away or nearer and the held walls there. A second
//!   derivative those points cannot tell — two layers of cells give `z` and `z²` the same column
//!   — is left out and the rest kept; a linear fit through the nearest where even the gradient
//!   cannot be told by a quadratic's points.
//!
//! The first terms are the matrix, symmetric and positive definite; the rest is a correction
//! taken from the last temperatures — explicitly in [`CutSolid::step`], and repeated to a fixed
//! point in [`CutSolid::steady_state`].
//!
//! # Why the wall needs all of that
//!
//! Each part was measured on a ball's shell held hot inside and cold outside, its bore 2.5 to 9
//! cells in radius, by putting the exact field on the nodes and reading the heat through each
//! surface, alone, against the closed form's:
//!
//! - **the point on the surface**, not the centroid of the cell's piece of it, which on a curve
//!   lies off it by a share of the cell: the bore's walls 5.7% to 2.9% off over that range, barely
//!   shrinking with the cell;
//! - **one-sided to second order**, not the secant `(T_w − T_p)/d`, which is the gradient halfway
//!   to the wall: solved, the shell's heat at a bore of 3 cells was 4.4% off with the secant and
//!   1.7% with this, before the changes after it;
//! - **the quadratic fit and `H`**. With a linear fit the bore's walls were 0.1% to 1.3% off,
//!   growing, and the outside's 9.5% to 1.8%, first order; the solved heat was within 0.32% only
//!   because the two cancelled, which a body with one wall would not have;
//! - **the probe**. A node merged across a curve can sit behind its wall's plane, 0.12 of a cell
//!   on a shell moved a third of a cell, and was refused; measured instead from its cell's own
//!   solid, a sliver's, the bore was 74% off.
//!
//! With all of them the bore's heat is 6.4% off at 3 cells and 0.61% at 9, and the outside's
//! 0.47% and 0.14%: over three placements the bore's error falls 9.4-fold for a threefold cell,
//! second order, and the outside's 3.95-fold, because its fit's error and its wall's, each about
//! second order, have opposite signs. Solved, the shell's heat is within 0.97% from a bore of 2.5
//! cells and 9 to 51 times nearer than the staircase; a tube's bore falls 18.3-fold for a
//! fourfold cell.
//!
//! # A cell holding less than half of itself is merged
//!
//! An explicit step is stable below `C / ΣG` in every cell, and a cell the surface only clips holds
//! almost nothing while its faces and its wall conduct as much as a whole cell's: the step would
//! go to nothing with it. So a cell less than half solid joins the neighbour it is most open to,
//! and the cells merged share one temperature, one capacity, and one centre — the weighted mean of
//! theirs, from which their walls are measured. Conservation is exact: what is merged is summed.
//! A cell open to no neighbour stays as it is, and its limit is what [`CutSolid::stable_step`]
//! says.
//!
//! # A staircase on the same footing
//!
//! [`CutGeometry::staircase`] builds the same description from a cell predicate — every cell whole
//! or empty, every face between two solid cells open, and each exposed face a wall half a cell from
//! its cell's centre. With [`CutSolid::secant_walls`] every correction is then zero and it is the
//! usual scheme, `kA/dx` a face and `kA/(dx/2)` a wall, so the two are compared through one
//! solver.

use pantometry_core::conserved::quantity;
use pantometry_core::{
    Domain, Exchange, Lattice, Ledger, Reading, ScalarField, Substance, Violation,
};
use pantometry_units::{Area, Energy, Length, LengthVec, Power, Temperature, Time};

use crate::solid::{radiating_film, radiating_film_slope};
use crate::HEAT;
use pantometry_units::STEFAN_BOLTZMANN;

use glam::DVec3;

/// A cell less than this share solid is merged into a neighbour: see the [module](self).
pub const MERGED_BELOW: f64 = 0.5;

/// A face open by no more than this share is shut. A cut's sweep comes back across an empty bore
/// to `±1e-16`, not to zero, and a face open by that would join two cells of nothing to each
/// other. The bound `pantometry-shape`'s `CutCells` refuses a cell's share outside `[0, 1]` by:
/// far above the rounding, which is ulps of the grid's extent in cells, and far below any opening
/// a grid could carry heat through.
pub const SHUT_AT: f64 = 1e-9;

/// One piece of a cell's surface, as a geometry hands it over.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallPiece {
    /// The cell it runs through.
    pub cell: (usize, usize, usize),
    /// Which surface it is part of: the index into the walls [`CutSolid::new`] is given.
    pub label: usize,
    /// How much of it there is.
    pub area: Area,
    /// `∫ n dA` over it, in m², outward from the solid.
    pub normal: DVec3,
    /// A point on it, where its temperature is held and its heat read: `Wetted::surface` from a
    /// cut, not the centroid, which on a curve is off the surface — see the [module](self).
    pub point: LengthVec,
}

/// A solid described cell by cell on a structured grid: the share of each cell it holds, the
/// share of each face open through it, the centre of its part of each cell, and its surface.
///
/// Built with [`CutGeometry::new`] from a cut — `pantometry-shape`'s `CutCells` gives each of
/// these — or with [`CutGeometry::staircase`] from a predicate.
#[derive(Clone, Debug)]
pub struct CutGeometry {
    counts: (usize, usize, usize),
    dx: f64,
    /// The grid's low corner, m: where cell `(0, 0, 0)` starts.
    origin: DVec3,
    fraction: Vec<f64>,
    aperture: [Vec<f64>; 3],
    /// Per cell, in metres.
    solid: Vec<DVec3>,
    walls: Vec<WallPiece>,
}

impl CutGeometry {
    /// A geometry from its parts, in the grid's index order `i + nx (j + ny k)`, the grid's low
    /// corner at `origin`.
    ///
    /// `aperture[a]` holds the face on the low side of each cell across axis `a`, with one more
    /// along that axis for the far side, in the same order over the face counts. `solid` is the
    /// centre of each cell's solid part and is read only where the cell holds some.
    ///
    /// Refuses arrays of the wrong length, a share that is not a number or is outside `[0, 1]` by
    /// more than a billionth, a solid centre that is not a finite place in a cell holding some, a
    /// wall outside the grid, of an area that is not a finite non-negative number, or whose point
    /// or normal is not finite, a cell or a cell size that is not a positive number, and an origin
    /// that is not a finite place.
    pub fn new(
        counts: (usize, usize, usize),
        cell: Length,
        origin: LengthVec,
        fraction: Vec<f64>,
        aperture: [Vec<f64>; 3],
        solid: Vec<LengthVec>,
        walls: Vec<WallPiece>,
    ) -> Result<CutGeometry, String> {
        let dx = cell.to_si();
        if !(dx.is_finite() && dx > 0.0) {
            return Err(format!("a cell size must be finite and positive, is {dx}"));
        }
        let origin = origin.to_si();
        if !origin.is_finite() {
            return Err(format!("a grid's origin must be finite, is {origin:?} m"));
        }
        let n = [counts.0, counts.1, counts.2];
        let cells = n[0] * n[1] * n[2];
        if cells == 0 {
            return Err(format!("a grid of {counts:?} cells holds nothing"));
        }
        let share = |what: &str, v: &[f64], want: usize| -> Result<(), String> {
            if v.len() != want {
                return Err(format!("{what} has {} entries for {want}", v.len()));
            }
            if let Some((at, x)) = v
                .iter()
                .enumerate()
                .find(|(_, x)| !(**x >= -1e-9 && **x <= 1.0 + 1e-9))
            {
                return Err(format!("{what} {at} is {x}, not a share of anything"));
            }
            Ok(())
        };
        share("cell", &fraction, cells)?;
        for (a, name) in ["x", "y", "z"].iter().enumerate() {
            let mut m = n;
            m[a] += 1;
            share(
                &format!("face across {name}"),
                &aperture[a],
                m[0] * m[1] * m[2],
            )?;
        }
        if solid.len() != cells {
            return Err(format!("{} solid centres for {cells} cells", solid.len()));
        }
        let solid: Vec<DVec3> = solid.iter().map(|p| p.to_si()).collect();
        if let Some((at, p)) = solid
            .iter()
            .zip(&fraction)
            .enumerate()
            .find(|(_, (p, f))| **f > 0.0 && !p.is_finite())
            .map(|(at, (p, _))| (at, p))
        {
            return Err(format!("the solid in cell {at} is centred at {p:?} m"));
        }
        for w in &walls {
            let (i, j, k) = w.cell;
            if i >= n[0] || j >= n[1] || k >= n[2] {
                return Err(format!("a wall in cell {:?}, outside {counts:?}", w.cell));
            }
            let area = w.area.to_si();
            if !(area.is_finite() && area >= 0.0) {
                return Err(format!(
                    "a wall in cell {:?} has an area of {area} m²",
                    w.cell
                ));
            }
            // Checked here and not where it is used: `f64::max` drops a NaN, so a distance read
            // from a point that is nowhere comes out as the floor it is held to.
            if !(w.point.to_si().is_finite() && w.normal.is_finite()) {
                return Err(format!(
                    "a wall in cell {:?} is at {:?} m with a normal of {:?} m²",
                    w.cell,
                    w.point.to_si(),
                    w.normal
                ));
            }
        }
        Ok(CutGeometry {
            counts,
            dx,
            origin,
            fraction,
            aperture,
            solid,
            walls,
        })
    }

    /// The staircase of a solid: every cell where `inside` says whole, every other empty, a face
    /// open where it lies between two whole cells, and each face between a whole cell and an empty
    /// one or the grid's edge a wall of one face's area, its centre half a cell from the cell's,
    /// labelled by `label` from that centre and its outward normal.
    pub fn staircase(
        counts: (usize, usize, usize),
        cell: Length,
        origin: LengthVec,
        inside: impl Fn(usize, usize, usize) -> bool,
        label: impl Fn(LengthVec, DVec3) -> usize,
    ) -> CutGeometry {
        let dx = cell.to_si();
        let o = origin.to_si();
        let n = [counts.0, counts.1, counts.2];
        let cells = n[0] * n[1] * n[2];
        let mut fraction = vec![0.0; cells];
        let mut solid = vec![LengthVec::from_si(DVec3::ZERO); cells];
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let at = i + n[0] * (j + n[1] * k);
                    let centre = o + (DVec3::new(i as f64, j as f64, k as f64) + 0.5) * dx;
                    solid[at] = LengthVec::from_si(centre);
                    if inside(i, j, k) {
                        fraction[at] = 1.0;
                    }
                }
            }
        }
        let filled = |c: [isize; 3]| {
            (0..3).all(|a| c[a] >= 0 && (c[a] as usize) < n[a])
                && fraction[c[0] as usize + n[0] * (c[1] as usize + n[1] * c[2] as usize)] > 0.0
        };
        let mut aperture: [Vec<f64>; 3] = [
            vec![0.0; (n[0] + 1) * n[1] * n[2]],
            vec![0.0; n[0] * (n[1] + 1) * n[2]],
            vec![0.0; n[0] * n[1] * (n[2] + 1)],
        ];
        let mut walls = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let c = [i as isize, j as isize, k as isize];
                    if !filled(c) {
                        continue;
                    }
                    for a in 0..3 {
                        let mut m = n;
                        m[a] += 1;
                        for side in [-1isize, 1] {
                            let mut next = c;
                            next[a] += side;
                            // The face on this side, indexed by the cell above it.
                            let mut f = [i, j, k];
                            if side > 0 {
                                f[a] += 1;
                            }
                            if filled(next) {
                                aperture[a][f[0] + m[0] * (f[1] + m[1] * f[2])] = 1.0;
                                continue;
                            }
                            let mut out = DVec3::ZERO;
                            out[a] = side as f64;
                            let centre = o
                                + (DVec3::new(i as f64, j as f64, k as f64) + 0.5 + out * 0.5) * dx;
                            let centre = LengthVec::from_si(centre);
                            walls.push(WallPiece {
                                cell: (i, j, k),
                                label: label(centre, out),
                                area: Area::from_si(dx * dx),
                                normal: out * (dx * dx),
                                point: centre,
                            });
                        }
                    }
                }
            }
        }
        CutGeometry {
            counts,
            dx,
            origin: o,
            fraction,
            aperture,
            solid: solid.iter().map(|p| p.to_si()).collect(),
            walls,
        }
    }

    /// Cells along each axis.
    pub fn counts(&self) -> (usize, usize, usize) {
        self.counts
    }
}

/// What a labelled surface does.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Wall {
    /// Nothing crosses it.
    Insulated,
    /// Held at a temperature.
    Held(Temperature),
    /// Loses to surroundings at `ambient` through a film of this coefficient, and radiates to them
    /// with this emissivity.
    ///
    /// The surface sheds `A[h(T − T∞) + εσ(T⁴ − T∞⁴)]` at **its own** temperature, which is
    /// found where that equals what conduction brings it — `Solid3D`'s radiating film, read from
    /// the node through the wall's correction: see [`CutSolid::steady_state`]. An emissivity of
    /// zero takes the linear film's path, which is the series form of the same balance.
    Film {
        /// The surroundings.
        ambient: Temperature,
        /// The film, W·m⁻²·K⁻¹.
        w_per_m2_k: f64,
        /// The surface's emissivity, `0..=1`. Given and not read off the substance, as a scene
        /// reads it, so that a film said to be convective is.
        emissivity: f64,
    },
}

/// Conduction on a [`CutGeometry`], cells less than half solid merged: see the [module](self).
#[derive(Clone, Debug)]
pub struct CutSolid {
    counts: (usize, usize, usize),
    /// The grid's low corner and its cell, m: where a place is in it, for its field.
    origin: DVec3,
    dx: f64,
    /// Per cell, the node it belongs to; `usize::MAX` for a cell that holds nothing.
    node_of: Vec<usize>,
    /// Per node, J/K.
    capacity: Vec<f64>,
    links: Vec<Link>,
    walls: Vec<WallLink>,
    /// Per node, the points its gradient is fitted to — another node or a held wall, by index into
    /// `walls` — and each one's weight in it: `∇T = Σ c (T − T_p)`. Empty where none can be.
    around: Vec<Vec<(Point, [f64; 9])>>,
    boundary: Vec<Wall>,
    /// Per node, kelvin.
    kelvin: Vec<f64>,
    merged: usize,
    /// `m` in the wall flux: 2, or 1 after [`CutSolid::secant_walls`].
    order: f64,
    /// Per node, the centre of its solid, m.
    centre: Vec<DVec3>,
    /// What it is called, as a domain.
    name: String,
    /// Per cell, its solid share where it belongs to a node, and nothing where it does not: what
    /// a source is spread by.
    share: Vec<f64>,
    /// Per cell, the watts it generates, as [`CutSolid::dissipating`] last set them.
    cell_power: Vec<f64>,
    /// Per node, the watts its cells generate.
    power: Vec<f64>,
    /// The temperature its stored heat is counted from: the start's.
    reference: f64,
    /// Joules out through its walls, and generated, by the steps taken.
    lost: f64,
    supplied: f64,
    /// What [`Domain::checkpoint`] saved: the temperatures and the two counts.
    saved: Option<(Vec<f64>, f64, f64)>,
    /// Per node, W/K: how much its own correction stiffens it beyond its row of the matrix — see
    /// [`CutSolid::stiffening`].
    stiff: Vec<f64>,
}

/// A point a gradient is fitted to.
#[derive(Clone, Copy, Debug)]
enum Point {
    Node(usize),
    Wall(usize),
}

/// A face between two nodes, `p` on its low side across the axis `e` points along.
///
/// The heat into `p` is `kA [(T_q − T_p)/dx + ∇T·(e − Δ/dx)]`, `Δ` from `p`'s centre to `q`'s:
/// exact for any linear field, whatever `Δ` is, because the two `Δ` terms cancel and leave
/// `kA ∇T·e`. The first term is the matrix and the second the correction.
#[derive(Clone, Copy, Debug)]
struct Link {
    p: usize,
    q: usize,
    /// `kA / dx`, W/K.
    g: f64,
    /// `kA`, W·m/K.
    ka: f64,
    /// `e − Δ/dx`.
    bend: DVec3,
}

/// A surface bounding a node, its point `Δ` from the node and `d = n·Δ` in front of it along the
/// surface's normal `n`, held to a quarter of a cell at the least.
///
/// The heat into the node through it is, before the probe, `kA [m (T_w − T_p)/d + ∇T·(n − mΔ/d)]`,
/// exact for a linear field for the same reason a face's is, for either `m`:
///
/// - `m = 1`, **the secant**: the difference across the gap, which is the gradient halfway to the
///   surface and not at it. For a staircase face it is the usual `kA/(dx/2)`.
/// - `m = 2`, **one-sided to second order**: along the normal `T_w = T_p + d ∂T/∂n + ½d²∂²T/∂n²`,
///   and the gradient at the surface is `∂T/∂n + d ∂²T/∂n²`, which is `2(T_w − T_p)/d − ∂T/∂n`.
///   A field curved toward its wall — a shell's `1/r` at its bore — is read where it is. Only
///   along the normal, though, so it is read from a probe `d` straight behind the wall's point,
///   brought from the node by its fit: see `wall_correction`, which is exact for a quadratic.
#[derive(Clone, Copy, Debug)]
struct WallLink {
    node: usize,
    label: usize,
    area: f64,
    ka: f64,
    /// `d`, m.
    d: f64,
    /// `n`.
    unit: DVec3,
    /// `(x_w − x_r)/d`, which is `n`: the probe `x_r` is `d` straight behind the wall's point.
    reach: DVec3,
    /// `x_r − x_p`: from the node's centre to the probe the wall is measured from. Nothing where
    /// the node is straight behind the wall's point, and `d` is then the node's own distance.
    from: DVec3,
}

/// Union-find, by the smaller index, so the grouping is the same whatever order it is built in.
fn root(parent: &mut [usize], mut c: usize) -> usize {
    while parent[c] != c {
        parent[c] = parent[parent[c]];
        c = parent[c];
    }
    c
}

impl CutSolid {
    /// Conduction on `geometry` in `substance`, every node at `start`, each wall's label an index
    /// into `walls`.
    ///
    /// Refuses a substance with no thermal properties or ones that are not positive numbers, a
    /// wall label with no entry in `walls`, a film or a held temperature that is not a number, a
    /// negative film, an emissivity outside `0..=1`, a radiating film whose surroundings are
    /// below absolute zero, a start that is not a number, and a wall that passes heat whose
    /// surface folds back on itself so that it has no normal.
    pub fn new(
        geometry: &CutGeometry,
        substance: &Substance,
        walls: &[Wall],
        start: Temperature,
    ) -> Result<CutSolid, String> {
        let thermal = substance
            .thermal
            .as_ref()
            .ok_or_else(|| format!("{} has no thermal properties", substance.name))?;
        let k = thermal.conductivity.to_si();
        let rho_c = substance.density.to_si() * thermal.specific_heat.to_si();
        if !(k.is_finite() && k > 0.0 && rho_c.is_finite() && rho_c > 0.0) {
            return Err(format!(
                "{} conducts at {k} W/m/K and holds {rho_c} J/m³/K: both must be positive",
                substance.name
            ));
        }
        for (n, w) in walls.iter().enumerate() {
            let fine = match *w {
                Wall::Insulated => true,
                Wall::Held(t) => t.to_si().is_finite(),
                Wall::Film {
                    ambient,
                    w_per_m2_k,
                    emissivity,
                } => {
                    if !(0.0..=1.0).contains(&emissivity) {
                        return Err(format!(
                            "wall {n} radiates with an emissivity of {emissivity}, which must be \
                             from 0 to 1"
                        ));
                    }
                    // What it radiates to is `σT∞⁴` of a room, and a room below absolute zero has
                    // no `T∞⁴` that means anything.
                    if emissivity > 0.0 && ambient.to_si() < 0.0 {
                        return Err(format!(
                            "wall {n} radiates to surroundings at {} K, below absolute zero",
                            ambient.to_si()
                        ));
                    }
                    ambient.to_si().is_finite() && w_per_m2_k.is_finite() && w_per_m2_k >= 0.0
                }
            };
            if !fine {
                return Err(format!("wall {n} is {w:?}, which no surface can be"));
            }
        }
        let start = start.to_si();
        if !start.is_finite() {
            return Err(format!("a start of {start} K"));
        }
        let g = geometry;
        let n = [g.counts.0, g.counts.1, g.counts.2];
        let dx = g.dx;
        let cells = n[0] * n[1] * n[2];
        let index = |c: [usize; 3]| c[0] + n[0] * (c[1] + n[1] * c[2]);
        let face = |a: usize, c: [usize; 3]| {
            let mut m = n;
            m[a] += 1;
            c[0] + m[0] * (c[1] + m[1] * c[2])
        };

        // A cell holds something only if something bounds it: an open face or a piece of surface.
        // A cell the surface only grazes can come out of a cut `1e-17` full and bounded by
        // neither, which is rounding of nothing — and a node with no face and no wall, which no
        // steady state can decide.
        let mut bounded = vec![false; cells];
        for w in &g.walls {
            bounded[index([w.cell.0, w.cell.1, w.cell.2])] = true;
        }
        for (a, apertures) in g.aperture.iter().enumerate() {
            let mut m = n;
            m[a] += 1;
            for (at, open) in apertures.iter().enumerate() {
                if *open <= SHUT_AT {
                    continue;
                }
                let f = [at % m[0], (at / m[0]) % m[1], at / (m[0] * m[1])];
                for side in [false, true] {
                    let mut c = f;
                    if side {
                        if c[a] == n[a] {
                            continue;
                        }
                    } else if c[a] == 0 {
                        continue;
                    } else {
                        c[a] -= 1;
                    }
                    bounded[index(c)] = true;
                }
            }
        }
        let holds = |c: usize| g.fraction[c] > 0.0 && bounded[c];

        // Merge each cell less than half solid into the neighbour it is most open to.
        let mut parent: Vec<usize> = (0..cells).collect();
        for kk in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let c = [i, j, kk];
                    if !(holds(index(c)) && g.fraction[index(c)] < MERGED_BELOW) {
                        continue;
                    }
                    let mut best: Option<(f64, usize)> = None;
                    for a in 0..3 {
                        for up in [false, true] {
                            if (!up && c[a] == 0) || (up && c[a] + 1 == n[a]) {
                                continue;
                            }
                            let mut through = c;
                            if up {
                                through[a] += 1;
                            }
                            let open = g.aperture[a][face(a, through)];
                            let mut next = c;
                            if up {
                                next[a] += 1;
                            } else {
                                next[a] -= 1;
                            }
                            // Strictly more open, so the first of equals wins and the merging is
                            // the same whatever the platform.
                            let better = match best {
                                None => true,
                                Some((most, _)) => open > most,
                            };
                            if open > SHUT_AT && holds(index(next)) && better {
                                best = Some((open, index(next)));
                            }
                        }
                    }
                    if let Some((_, other)) = best {
                        let (p, q) = (root(&mut parent, index(c)), root(&mut parent, other));
                        if p != q {
                            parent[p.max(q)] = p.min(q);
                        }
                    }
                }
            }
        }
        let mut node_of = vec![usize::MAX; cells];
        let mut capacity = Vec::new();
        let mut weighted: Vec<DVec3> = Vec::new();
        let mut held: Vec<f64> = Vec::new();
        let mut first_of = vec![usize::MAX; cells];
        let mut merged = 0;
        let mut share = vec![0.0; cells];
        for c in 0..cells {
            if !holds(c) {
                continue;
            }
            let f = g.fraction[c];
            share[c] = f;
            let r = root(&mut parent, c);
            if first_of[r] == usize::MAX {
                first_of[r] = capacity.len();
                capacity.push(0.0);
                weighted.push(DVec3::ZERO);
                held.push(0.0);
            } else {
                merged += 1;
            }
            let node = first_of[r];
            node_of[c] = node;
            capacity[node] += f * rho_c * dx * dx * dx;
            weighted[node] += g.solid[c] * f;
            held[node] += f;
        }
        let centre: Vec<DVec3> = weighted.iter().zip(&held).map(|(w, f)| *w / *f).collect();

        let mut links = Vec::new();
        for a in 0..3 {
            for kk in 0..n[2] {
                for j in 0..n[1] {
                    for i in 0..n[0] {
                        let c = [i, j, kk];
                        if c[a] == 0 {
                            continue;
                        }
                        let open = g.aperture[a][face(a, c)];
                        if open <= SHUT_AT {
                            continue;
                        }
                        let mut below = c;
                        below[a] -= 1;
                        let (p, q) = (node_of[index(below)], node_of[index(c)]);
                        if p == usize::MAX || q == usize::MAX || p == q {
                            continue;
                        }
                        let mut e = DVec3::ZERO;
                        e[a] = 1.0;
                        let ka = k * open * dx * dx;
                        links.push(Link {
                            p,
                            q,
                            g: ka / dx,
                            ka,
                            bend: e - (centre[q] - centre[p]) / dx,
                        });
                    }
                }
            }
        }
        let mut wall_list = Vec::new();
        for w in &g.walls {
            let c = index([w.cell.0, w.cell.1, w.cell.2]);
            let node = node_of[c];
            let area = w.area.to_si();
            if node == usize::MAX || area == 0.0 {
                continue;
            }
            if w.label >= walls.len() {
                return Err(format!(
                    "a wall in cell {:?} is labelled {}, and {} walls were given",
                    w.cell,
                    w.label,
                    walls.len()
                ));
            }
            // Nothing crosses it, so nothing is measured from it.
            if walls[w.label] == Wall::Insulated {
                continue;
            }
            let length = w.normal.length();
            if length.is_nan() || length <= 0.0 {
                return Err(format!(
                    "the surface in cell {:?} folds back on itself and has no normal",
                    w.cell
                ));
            }
            let unit = w.normal / length;
            // Measured along the normal from a probe `d` behind the wall's point, `d` the node's
            // own distance in front of the wall's plane but never under a quarter of a cell: a
            // node merged across a curve can have its centre past that plane — measured, 0.12 of
            // a cell past it, on a shell whose bore is 3 cells moved a third of a cell — and one
            // nearly on it divides everything rebuilt for it by nearly nothing. Measured from the
            // centre of each cell's own solid instead, a sliver's, the bore's walls were 74% off.
            let point = w.point.to_si();
            let d = unit.dot(point - centre[node]).max(0.25 * dx);
            wall_list.push((
                WallLink {
                    node,
                    label: w.label,
                    area,
                    ka: k * area,
                    d,
                    unit,
                    reach: unit,
                    from: point - unit * d - centre[node],
                },
                point,
            ));
        }
        let nodes = capacity.len();

        // Each node's gradient and second derivatives are a quadratic fitted, by least squares
        // weighted by the inverse square of the distance, to the nodes two faces away or nearer and
        // the held surfaces bounding any of them, whose temperatures are known; a film's surface
        // temperature is not, and is left out. Where those fit no quadratic, the gradient alone is
        // fitted to the nodes it shares a face with and its own held surfaces. Each list is sorted,
        // so the fit is the same whatever order the links were built in.
        let mut next_to: Vec<Vec<usize>> = vec![Vec::new(); nodes];
        for l in &links {
            next_to[l.p].push(l.q);
            next_to[l.q].push(l.p);
        }
        let mut held_of: Vec<Vec<usize>> = vec![Vec::new(); nodes];
        for (at, (wall, _)) in wall_list.iter().enumerate() {
            if let Wall::Held(_) = walls[wall.label] {
                held_of[wall.node].push(at);
            }
        }
        let wall_at: Vec<DVec3> = wall_list.iter().map(|(_, point)| *point).collect();
        let mut around: Vec<Vec<(Point, [f64; 9])>> = Vec::with_capacity(nodes);
        for p in 0..nodes {
            let mut near: Vec<usize> = next_to[p].clone();
            for &q in &next_to[p] {
                near.extend(next_to[q].iter().copied());
            }
            near.sort_unstable();
            near.dedup();
            near.retain(|&q| q != p);
            let mut held: Vec<usize> = held_of[p].clone();
            for &q in &next_to[p] {
                held.extend(held_of[q].iter().copied());
            }
            held.sort_unstable();
            held.dedup();
            let points: Vec<(Point, DVec3)> = near
                .iter()
                .map(|&q| (Point::Node(q), centre[q] - centre[p]))
                .chain(
                    held.iter()
                        .map(|&w| (Point::Wall(w), wall_at[w] - centre[p])),
                )
                .filter(|(_, d)| d.length_squared() > 0.0)
                .collect();
            let first: Vec<(Point, DVec3)> = next_to[p]
                .iter()
                .map(|&q| (Point::Node(q), centre[q] - centre[p]))
                .chain(
                    held_of[p]
                        .iter()
                        .map(|&w| (Point::Wall(w), wall_at[w] - centre[p])),
                )
                // A point at the node tells nothing of a gradient and weighs `1/0`: a held end
                // moved onto its cells' centres put the linear fit 4.8 K off a line it is exact for.
                .filter(|(_, d)| d.length_squared() > 0.0)
                .collect();
            let fit = fit_quadratic(&points, dx).or_else(|| fit_linear(&first));
            around.push(fit.unwrap_or_default());
        }
        let mut solid = CutSolid {
            counts: g.counts,
            origin: g.origin,
            dx: g.dx,
            node_of,
            capacity,
            links,
            walls: wall_list.into_iter().map(|(w, _)| w).collect(),
            around,
            boundary: walls.to_vec(),
            kelvin: vec![start; nodes],
            merged,
            order: 2.0,
            centre,
            name: "cut solid".to_string(),
            share,
            cell_power: vec![0.0; cells],
            power: vec![0.0; nodes],
            reference: start,
            lost: 0.0,
            supplied: 0.0,
            saved: None,
            stiff: Vec::new(),
        };
        solid.stiff = solid.stiffening();
        Ok(solid)
    }

    /// The same, called `name` as a domain. It is `"cut solid"` until given one.
    pub fn named(mut self, name: impl Into<String>) -> CutSolid {
        self.name = name.into();
        self
    }

    /// Generate `watts` spread over the cells `where_` selects **by the solid each holds**,
    /// replacing what those cells generated before.
    ///
    /// By the solid and not by the cell, so a uniform source is uniform per volume: a cell a wall
    /// cuts in half generates half of what a whole one does, and a source over a ball is the
    /// `q = P/V` a closed form states. On whole cells that is [`Solid3D::dissipating`]'s even
    /// spread. A cell merged into a neighbour gives its share to the node it joined.
    ///
    /// The total is the watts given, so a source does not move when the grid refines.
    ///
    /// Refuses watts that are not a number or are below zero — taking heat out needs a guard
    /// against going below absolute zero that this does not have — and a selection holding no
    /// solid, whose watts would have nowhere to go: a scene saying 20 W and meaning none.
    ///
    /// [`Solid3D::dissipating`]: crate::Solid3D::dissipating
    pub fn dissipating(
        mut self,
        watts: Power,
        where_: impl Fn(usize, usize, usize) -> bool,
    ) -> Result<CutSolid, String> {
        let w = watts.to_si();
        if !(w.is_finite() && w >= 0.0) {
            return Err(format!(
                "a source of {w} W: it must be a number, and zero or more"
            ));
        }
        let (nx, ny, nz) = self.counts;
        let mut chosen = Vec::new();
        let mut held = 0.0;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    if where_(i, j, k) {
                        let c = i + nx * (j + ny * k);
                        chosen.push(c);
                        held += self.share[c];
                    }
                }
            }
        }
        if held <= 0.0 {
            return Err(format!(
                "a source of {w} W over {} cells holding no solid, which has nowhere to go",
                chosen.len()
            ));
        }
        for c in chosen {
            self.cell_power[c] = w * self.share[c] / held;
        }
        self.power = vec![0.0; self.nodes()];
        for (c, p) in self.cell_power.iter().enumerate() {
            let node = self.node_of[c];
            if node != usize::MAX {
                self.power[node] += p;
            }
        }
        Ok(self)
    }

    /// The watts it generates.
    pub fn generated_power(&self) -> Power {
        Power::from_si(self.power.iter().sum())
    }

    /// The joules it has generated over the steps taken.
    pub fn generated_energy(&self) -> Energy {
        Energy::from_si(self.supplied)
    }

    /// The joules that have left through its walls over the steps taken.
    pub fn lost_energy(&self) -> Energy {
        Energy::from_si(self.lost)
    }

    /// Every node set to `field` at the centre of its solid: a starting field that is not
    /// uniform, or a closed form put on the nodes to read what the scheme makes of it.
    ///
    /// Refuses a temperature that is not a finite number, naming where it was asked for; nothing
    /// is set then.
    pub fn set_field(&mut self, field: impl Fn(LengthVec) -> Temperature) -> Result<(), String> {
        let kelvin: Vec<f64> = self
            .centre
            .iter()
            .map(|c| field(LengthVec::from_si(*c)).to_si())
            .collect();
        if let Some((c, t)) = self
            .centre
            .iter()
            .zip(&kelvin)
            .find(|(_, t)| !t.is_finite())
        {
            return Err(format!("the field is {t} K at {c:?} m"));
        }
        self.kelvin = kelvin;
        Ok(())
    }

    /// How many temperatures it solves for: cells holding something, less those merged.
    pub fn nodes(&self) -> usize {
        self.capacity.len()
    }

    /// The same, with every wall's flux the secant across the gap to it rather than one-sided to
    /// second order: the first-order wall, which for a staircase is the usual `kA/(dx/2)` a face.
    /// For comparing against; see the wall flux on the private `WallLink` for the two.
    pub fn secant_walls(mut self) -> CutSolid {
        self.order = 1.0;
        self.stiff = self.stiffening();
        self
    }

    /// Per node, how much the correction's dependence on the node's **own** temperature stiffens
    /// it beyond what its row of the matrix says, W/K: `−∂c/∂T_p` where it is positive, and
    /// nothing where the correction loosens it instead.
    ///
    /// The correction is read from a fit through the node itself, `∇T = Σ c (T_q − T_p)`, so it
    /// has a part in `T_p`. On a whole cell it is small. On a node merged from slivers, whose
    /// centre lies far from its cells' and whose faces therefore bend far from their axes, it is
    /// not: **measured, 0.85 of the node's diagonal** on a ball of 9 cells, nearly all of it from
    /// the faces' corrections and 1% of it from the walls'. Taken a round late, as deferred
    /// correction takes it, that part is what the last rounds move: on that ball the move between
    /// rounds came to lie on that one node, every other under 0.08 of it, and fell by 0.78 a
    /// round. A ball 3, 6 and 9 cells in radius at three placements each, losing to 30 W/m²K,
    /// took 34 to 246 rounds, and four of the nine did not settle in the 100 it is held to;
    /// radiating, 29 to 199, and two did not. A share above the diagonal would never settle.
    ///
    /// So this part is in the matrix of [`CutSolid::steady_state`], as `CutSolid::stiff_links`
    /// spreads it, balanced on the right by the same times the last temperatures, which leaves the
    /// answer where it was and keeps the matrix symmetric and definite: the same balls then settle
    /// in 15 to 26 rounds, and radiating in 18 to 27. A part that loosens is left in the
    /// correction: in the matrix it could take the definiteness away. A radiating wall's is left
    /// out, since its share follows the temperatures; the walls' part is the small one.
    fn stiffening(&self) -> Vec<f64> {
        let own: Vec<Local> = self
            .around
            .iter()
            .map(|around| {
                let mut g = [0.0; 9];
                for &(_, c) in around {
                    for (a, v) in g.iter_mut().enumerate() {
                        *v -= c[a];
                    }
                }
                Local(g)
            })
            .collect();
        let mut loosens = vec![0.0; self.nodes()];
        for l in &self.links {
            loosens[l.p] += l.ka * (0.5 * own[l.p].gradient()).dot(l.bend);
            loosens[l.q] -= l.ka * (0.5 * own[l.q].gradient()).dot(l.bend);
        }
        for w in &self.walls {
            if let Some((_, _, share)) = self.wall(w) {
                loosens[w.node] += share * w.ka * wall_correction(self.order, w, &own[w.node]);
            }
        }
        loosens
            .iter()
            .map(|b| if *b < 0.0 { -b } else { 0.0 })
            .collect()
    }

    /// The stiffening as conductances: per link, each end's share of its own spread over its
    /// links; per node, a node with no link keeps its own.
    ///
    /// **Over the links and not on the diagonal**, because the correction of a uniform field is
    /// nothing, and so must be anything standing in for a part of it. On the diagonal it held
    /// every node to the last round's temperature like an implicit step of time, and a body
    /// losing to a weak film moves as a whole: measured, a ball 3 mm in radius on a 1 mm grid,
    /// losing to 30 W/m²K, took 120 to 138 rounds where it had taken 34 to 43. A conductance added
    /// to a link
    /// stiffens each end at least by its own share and leaves a uniform shift free.
    fn stiff_links(&self) -> (Vec<f64>, Vec<f64>) {
        let mut degree = vec![0usize; self.nodes()];
        for l in &self.links {
            degree[l.p] += 1;
            degree[l.q] += 1;
        }
        let share = |n: usize| self.stiff[n] / degree[n] as f64;
        let links = self.links.iter().map(|l| share(l.p) + share(l.q)).collect();
        let alone = self
            .stiff
            .iter()
            .zip(&degree)
            .map(|(s, d)| if *d == 0 { *s } else { 0.0 })
            .collect();
        (links, alone)
    }

    /// How many cells were merged into another.
    pub fn merged(&self) -> usize {
        self.merged
    }

    /// A wall's conductance in the matrix, the temperature it pulls toward, and the share of its
    /// conduction correction that reaches the node — all of it through a held surface, and
    /// through a film the share the conduction's resistance is of the two in series. `None` for
    /// a wall that passes nothing and for one that radiates, which [`CutSolid::radiating`] has.
    fn wall(&self, w: &WallLink) -> Option<(f64, f64, f64)> {
        let conduction = self.order * w.ka / w.d;
        match self.boundary[w.label] {
            Wall::Insulated => None,
            Wall::Held(t) => Some((conduction, t.to_si(), 1.0)),
            Wall::Film { emissivity, .. } if emissivity > 0.0 => None,
            Wall::Film {
                ambient,
                w_per_m2_k,
                ..
            } => {
                let film = w_per_m2_k * w.area;
                (film > 0.0).then(|| {
                    let (rc, rf) = (1.0 / conduction, 1.0 / film);
                    (1.0 / (rc + rf), ambient.to_si(), rc / (rc + rf))
                })
            }
        }
    }

    /// A radiating film's `(h, εσ, T∞)`; `None` for every other wall.
    fn radiating(&self, w: &WallLink) -> Option<(f64, f64, f64)> {
        match self.boundary[w.label] {
            Wall::Film {
                ambient,
                w_per_m2_k,
                emissivity,
            } if emissivity > 0.0 => Some((
                w_per_m2_k,
                emissivity * STEFAN_BOLTZMANN.to_si(),
                ambient.to_si(),
            )),
            _ => None,
        }
    }

    /// Where a radiating wall's conduction reads the node from, `T_e`, and its conductance.
    ///
    /// The heat in through a wall is `G (T_w − T_p) + kA c`, the correction `c` from the fit, which
    /// is `G (T_w − T_e)` with `T_e = T_p − kA c / G`: conduction from a node at `T_e`, with nothing
    /// else. That is what `Solid3D`'s radiating film solves, the surface found between `T_e` and
    /// the room, and for a linear film it is the series form [`CutSolid::wall`] gives.
    ///
    /// It takes the one node's fit and not every node's: [`CutSolid::stable_step`] needs it only
    /// where a wall radiates, and it fitted all 4108 nodes of scene 29's bracket, cut, to read
    /// those — 192 µs of a substep's 800, measured, asked three times a substep.
    fn effective(&self, w: &WallLink, kelvin: &[f64], local: &Local) -> (f64, f64) {
        let conduction = self.order * w.ka / w.d;
        let c = w.ka * wall_correction(self.order, w, local);
        (kelvin[w.node] - c / conduction, conduction)
    }

    /// The heat into a node through a radiating wall, and how fast it falls as the node warms,
    /// W/K: the series of the conduction and the surface's tangent, read at the surface.
    fn radiated_into(
        &self,
        w: &WallLink,
        kelvin: &[f64],
        gradient: &[Local],
    ) -> Option<(f64, f64)> {
        let (h, er, ambient) = self.radiating(w)?;
        let (at, conduction) = self.effective(w, kelvin, &gradient[w.node]);
        let g = radiating_film(conduction, w.area, h, er, at, ambient);
        let slope = radiating_film_slope(conduction, w.area, h, er, at, ambient);
        Some((g * (ambient - at), slope))
    }

    /// Each node's gradient, fitted to `kelvin`, and its second derivatives **where it holds a
    /// wall**; zero where none can be, and the second derivatives zero at every other node.
    ///
    /// Only a wall reads them, through `wall_correction`; a face between two nodes reads the
    /// gradients alone. Fitting all nine terms everywhere was two thirds of the fit spent on numbers
    /// no one read, in `flows`, once a step. The three kept are summed as they were, so they are
    /// the same bits.
    fn gradients(&self, kelvin: &[f64]) -> Vec<Local> {
        let mut walled = vec![false; self.nodes()];
        for w in &self.walls {
            walled[w.node] = true;
        }
        (0..self.nodes())
            .map(|p| self.fit(p, kelvin, if walled[p] { 9 } else { 3 }))
            .collect()
    }

    /// One node's, of [`CutSolid::gradients`], all nine terms.
    fn local(&self, p: usize, kelvin: &[f64]) -> Local {
        self.fit(p, kelvin, 9)
    }

    /// One node's first `terms` of nine: 3 is the gradient, 9 adds the second derivatives.
    fn fit(&self, p: usize, kelvin: &[f64], terms: usize) -> Local {
        let mut g = [0.0; 9];
        for &(point, c) in &self.around[p] {
            let t = match point {
                Point::Node(q) => kelvin[q],
                Point::Wall(at) => match self.boundary[self.walls[at].label] {
                    Wall::Held(t) => t.to_si(),
                    _ => unreachable!("only a held wall is fitted to"),
                },
            };
            for (a, x) in g.iter_mut().enumerate().take(terms) {
                *x += c[a] * (t - kelvin[p]);
            }
        }
        Local(g)
    }

    /// The node holding the cell `p` is in, the cell clamped into the grid; `None` where that cell
    /// holds nothing or `p` is not a place.
    fn node_holding(&self, p: LengthVec) -> Option<usize> {
        let x = (p.to_si() - self.origin) / self.dx;
        if !x.is_finite() {
            return None;
        }
        let n = [self.counts.0, self.counts.1, self.counts.2];
        // `as usize` saturates, so a place below the grid is its first cell, and `min` takes one
        // past the far side to the last.
        let c: [usize; 3] = std::array::from_fn(|a| (x[a].floor() as usize).min(n[a] - 1));
        self.node_at(c[0], c[1], c[2])
    }

    /// The correction's heat into each node, from the gradients.
    fn corrections(&self, gradient: &[Local]) -> Vec<f64> {
        let mut into = vec![0.0; self.nodes()];
        for l in &self.links {
            let c =
                l.ka * (0.5 * (gradient[l.p].gradient() + gradient[l.q].gradient())).dot(l.bend);
            into[l.p] += c;
            into[l.q] -= c;
        }
        for w in &self.walls {
            if let Some((_, _, share)) = self.wall(w) {
                into[w.node] += share * w.ka * wall_correction(self.order, w, &gradient[w.node]);
            }
        }
        into
    }

    /// The heat into a node through one wall, the correction included; `None` for a wall that
    /// passes nothing.
    fn wall_into(&self, w: &WallLink, kelvin: &[f64], gradient: &[Local]) -> Option<f64> {
        if let Some((into, _)) = self.radiated_into(w, kelvin, gradient) {
            return Some(into);
        }
        self.wall(w).map(|(g, t, share)| {
            g * (t - kelvin[w.node])
                + share * w.ka * wall_correction(self.order, w, &gradient[w.node])
        })
    }

    /// The heat into each node through every face and wall, the correction included, and the
    /// heat out through the walls in all.
    fn flows(&self, kelvin: &[f64]) -> (Vec<f64>, f64) {
        let gradient = self.gradients(kelvin);
        let mut into = vec![0.0; self.nodes()];
        for l in &self.links {
            let f = l.g * (kelvin[l.q] - kelvin[l.p])
                + l.ka * (0.5 * (gradient[l.p].gradient() + gradient[l.q].gradient())).dot(l.bend);
            into[l.p] += f;
            into[l.q] -= f;
        }
        let mut out = 0.0;
        for w in &self.walls {
            if let Some(f) = self.wall_into(w, kelvin, &gradient) {
                into[w.node] += f;
                out -= f;
            }
        }
        (into, out)
    }

    /// The longest explicit step for which the matrix's part keeps every node between its
    /// neighbours' temperatures and its walls': the least `C / ΣG`. The correction is not in it;
    /// it is a share of the same flows, measured small against them on the tests' shapes — except
    /// on a node merged from slivers, where its part in the node's own temperature was 0.85 of the
    /// node's `ΣG` (see `CutSolid::stiffening`). Such a node was never the one that sets the
    /// limit: put in the sum, that part left the limit the same to the bit on a ball of 3, 6 and 9
    /// cells at three placements each. Were one to set it, the step would still be stable while
    /// the part stays under `ΣG`, and would swing that node past its neighbours.
    ///
    /// A radiating wall's `G` is its conduction in series with the surface's tangent
    /// `A(h + 4εσT³)` at the hottest of the node, the temperature its conduction reads it at
    /// through the wall's correction, `T_e`, and the room — the surface lies between the last two
    /// — which bounds the secant the surface sheds by as long as none moves past it, as `Solid3D`
    /// bounds its own. So the limit is the temperatures' now, and shortens as a radiating body
    /// warms.
    pub fn stable_step(&self) -> Time {
        let mut sum = vec![0.0; self.nodes()];
        for l in &self.links {
            sum[l.p] += l.g;
            sum[l.q] += l.g;
        }
        for w in &self.walls {
            if let Some((g, _, _)) = self.wall(w) {
                sum[w.node] += g;
            } else if let Some((h, er, ambient)) = self.radiating(w) {
                let (at, _) = self.effective(w, &self.kelvin, &self.local(w.node, &self.kelvin));
                // Not `f64::max`, which would drop a `NaN` and give a limit for a field that has
                // none.
                let hottest = |a: f64, b: f64| if a.is_nan() || a > b { a } else { b };
                let t = hottest(hottest(self.kelvin[w.node], at), ambient);
                let tangent = w.area * (h + 4.0 * er * t * t * t);
                let conduction = self.order * w.ka / w.d;
                if tangent > 0.0 {
                    sum[w.node] += 1.0 / (1.0 / conduction + 1.0 / tangent);
                }
            }
        }
        Time::from_si(
            self.capacity
                .iter()
                .zip(&sum)
                .filter(|(_, s)| **s > 0.0)
                .map(|(c, s)| c / s)
                .fold(f64::INFINITY, f64::min),
        )
    }

    /// One explicit step, its sources included. Refuses a step longer than
    /// [`CutSolid::stable_step`] or not a finite positive number: the limit is infinite for a body
    /// nothing leaves yet, a radiating one at a room at absolute zero, and a step of forever
    /// would take it to infinity.
    pub fn step(&mut self, dt: Time) -> Result<(), String> {
        let dt = dt.to_si();
        let limit = self.stable_step().to_si();
        if !(dt > 0.0 && dt.is_finite() && dt <= limit) {
            return Err(format!("a step of {dt} s, where {limit} s is stable"));
        }
        self.advance(dt);
        Ok(())
    }

    /// [`CutSolid::step`] once its step is known to be stable, which `Domain::step` has checked
    /// by then: checking again cost a third `stable_step` a substep.
    fn advance(&mut self, dt: f64) {
        let (flow, out) = self.flows(&self.kelvin);
        for (t, ((f, p), c)) in self
            .kelvin
            .iter_mut()
            .zip(flow.iter().zip(&self.power).zip(&self.capacity))
        {
            *t += dt * (f + p) / c;
        }
        self.lost += dt * out;
        self.supplied += dt * self.power.iter().sum::<f64>();
    }

    /// Solve for the steady state, its sources included.
    ///
    /// The matrix is the faces' and walls' first terms, symmetric and positive definite once every
    /// connected body has a wall that passes heat, and solved by conjugate gradients; the
    /// correction is a source taken from the last solution's gradients, and the two are repeated
    /// until the temperatures stop moving — deferred correction, which keeps the solver symmetric.
    /// Refuses a body no wall passes heat to, whose temperature is whatever it started at, and a
    /// correction that does not settle.
    ///
    /// A radiating wall is linearised in the same rounds, by Newton: what it carries at the last
    /// temperatures and its slope there, `radiating_film_slope`, on the diagonal — the surface
    /// read where it is, between `T_e` and the room. So a radiating body settles in the rounds the
    /// correction would take, or in Newton's from the start's temperatures if that is more.
    pub fn steady_state(&mut self) -> Result<(), String> {
        let nodes = self.nodes();
        let mut diagonal = vec![0.0; nodes];
        let mut fixed = vec![0.0; nodes];
        let mut parent: Vec<usize> = (0..nodes).collect();
        for l in &self.links {
            diagonal[l.p] += l.g;
            diagonal[l.q] += l.g;
            let (a, b) = (root(&mut parent, l.p), root(&mut parent, l.q));
            if a != b {
                parent[a.max(b)] = a.min(b);
            }
        }
        let mut anchored = vec![false; nodes];
        // A body a linear wall holds, which every round's matrix anchors whatever it radiates.
        let mut linear = vec![false; nodes];
        for w in &self.walls {
            if let Some((g, t, _)) = self.wall(w) {
                diagonal[w.node] += g;
                fixed[w.node] += g * t;
                anchored[w.node] = true;
                linear[w.node] = true;
            }
            // By what it is and not by its conductance now, which for a surface at a room at
            // absolute zero is nothing until it warms: see the round below.
            if self.radiating(w).is_some() {
                anchored[w.node] = true;
            }
        }
        let radiates = self.walls.iter().any(|w| self.radiating(w).is_some());
        let (extra, alone) = self.stiff_links();
        for (l, e) in self.links.iter().zip(&extra) {
            diagonal[l.p] += e;
            diagonal[l.q] += e;
        }
        for (d, a) in diagonal.iter_mut().zip(&alone) {
            *d += a;
        }
        let mut body_anchored = vec![false; nodes];
        for (node, &held) in anchored.iter().enumerate() {
            if held {
                let r = root(&mut parent, node);
                body_anchored[r] = true;
            }
        }
        if let Some(node) = (0..nodes).find(|&n| !body_anchored[root(&mut parent, n)]) {
            return Err(format!(
                "node {node} is in a body no wall passes heat to, which has no steady state"
            ));
        }
        let body: Vec<usize> = (0..nodes).map(|n| root(&mut parent, n)).collect();
        let mut held_linear = vec![false; nodes];
        for (n, &l) in linear.iter().enumerate() {
            if l {
                held_linear[body[n]] = true;
            }
        }
        let links = &self.links;
        let apply = |diagonal: &[f64], x: &[f64], out: &mut [f64]| {
            for (o, (d, v)) in out.iter_mut().zip(diagonal.iter().zip(x)) {
                *o = d * v;
            }
            for (l, e) in links.iter().zip(&extra) {
                out[l.p] -= (l.g + e) * x[l.q];
                out[l.q] -= (l.g + e) * x[l.p];
            }
        };
        let mut x = self.kelvin.clone();
        // A correction that settles does so geometrically, by the share of each flow it is; a
        // hundred rounds is far past what the tests' shapes measured needing.
        for _ in 0..100 {
            let gradient = self.gradients(&x);
            let correction = self.corrections(&gradient);
            let mut rhs: Vec<f64> = fixed
                .iter()
                .zip(&correction)
                .zip(&self.power)
                .zip(alone.iter().zip(&x))
                .map(|(((f, c), p), (a, t))| f + c + p + a * t)
                .collect();
            // The stiffening in the matrix, balanced here at the last temperatures.
            for (l, e) in self.links.iter().zip(&extra) {
                let across = e * (x[l.p] - x[l.q]);
                rhs[l.p] += across;
                rhs[l.q] -= across;
            }
            // A radiating wall is Newton's: what it carries at the last temperatures, and its
            // slope there on the diagonal, so the matrix stays symmetric.
            let mut round = None;
            if radiates {
                let mut d = diagonal.clone();
                let mut sloped = held_linear.clone();
                for w in &self.walls {
                    if let Some((into, slope)) = self.radiated_into(w, &x, &gradient) {
                        d[w.node] += slope;
                        rhs[w.node] += into + slope * x[w.node];
                        if slope > 0.0 {
                            sloped[body[w.node]] = true;
                        }
                    }
                }
                // A surface at absolute zero radiating to a room there, with no film, carries
                // nothing and has no slope, and a body held by nothing else is a matrix with no
                // anchor against a source: conjugate gradients, asked, said only that they had not
                // converged.
                if let Some(node) = (0..nodes).find(|&n| !sloped[body[n]]) {
                    return Err(format!(
                        "node {node} is in a body whose only walls radiate from absolute zero to a \
                         room there, which carry nothing and give Newton nothing to start from: \
                         start it above absolute zero"
                    ));
                }
                round = Some(d);
            }
            let diagonal = round.as_deref().unwrap_or(&diagonal);
            let next = conjugate_gradients(
                &|v: &[f64], out: &mut [f64]| apply(diagonal, v, out),
                diagonal,
                &rhs,
                x.clone(),
            )?;
            // `f64::max` drops a NaN, so a fold with it would read a field gone to NaN as settled.
            let largest = |m: f64, v: f64| if v.is_nan() || v > m { v } else { m };
            let moved = next
                .iter()
                .zip(&x)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, largest);
            let scale = next.iter().map(|t| t.abs()).fold(0.0, largest);
            if moved.is_nan() || scale.is_nan() {
                return Err("the steady state went to a temperature that is not a number".into());
            }
            x = next;
            if moved <= 1e-11 * scale {
                self.kelvin = x;
                return Ok(());
            }
        }
        Err("the steady state's correction did not settle in 100 rounds".to_string())
    }

    /// Put this solid **at** its steady state, and say how far it had to move: the largest change
    /// any node took, in kelvin. [`Solid3D::settle`]'s contract, so a caller asking whether a run
    /// has arrived asks both the same way: a run that settled moves by nothing.
    ///
    /// Refuses what [`CutSolid::steady_state`] refuses, and leaves the temperatures as they were.
    ///
    /// [`Solid3D::settle`]: crate::Solid3D::settle
    pub fn settle(&mut self) -> Result<f64, String> {
        let before = self.kelvin.clone();
        self.steady_state()?;
        Ok(before
            .iter()
            .zip(&self.kelvin)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, |m: f64, v| if v.is_nan() || v > m { v } else { m }))
    }

    /// The temperature of cell `(i, j, k)`, or `None` where it holds nothing. Panics outside the
    /// grid.
    ///
    /// It is the temperature **at a point**, [`CutSolid::point_at`], and not the cell's mean: the
    /// two differ by the field's curvature over the cell. Averaged over a ball three cells in
    /// radius generating heat, the nodes' temperatures stood 8.1% of its mean rise above the closed
    /// form's mean, 6.9% of it `0.625/R²`, `R` in cells, the gap between a quadratic at a cell's
    /// centre and its mean over the cell; every node was within 1.4% of the hottest point's rise
    /// of the field at its own point.
    pub fn temperature_at(&self, i: usize, j: usize, k: usize) -> Option<Temperature> {
        self.node_at(i, j, k)
            .map(|node| Temperature::from_si(self.kelvin[node]))
    }

    /// Where the temperature of cell `(i, j, k)` is: the centre of the solid of the node it belongs
    /// to, which for a cell merged into another is not its own. `None` where it holds nothing.
    /// Panics outside the grid.
    pub fn point_at(&self, i: usize, j: usize, k: usize) -> Option<LengthVec> {
        self.node_at(i, j, k)
            .map(|node| LengthVec::from_si(self.centre[node]))
    }

    fn node_at(&self, i: usize, j: usize, k: usize) -> Option<usize> {
        let (nx, ny, nz) = self.counts;
        assert!(
            i < nx && j < ny && k < nz,
            "cell ({i}, {j}, {k}) is outside"
        );
        let node = self.node_of[i + nx * (j + ny * k)];
        (node != usize::MAX).then_some(node)
    }

    /// The heat leaving the solid through the walls labelled `label`, now, the correction
    /// included.
    pub fn heat_out_through(&self, label: usize) -> Power {
        self.heat_out_where(|l| l == label)
    }

    /// The heat leaving the solid through every wall whose label `which` takes, now.
    pub fn heat_out_where(&self, which: impl Fn(usize) -> bool) -> Power {
        let gradient = self.gradients(&self.kelvin);
        Power::from_si(
            self.walls
                .iter()
                .filter(|w| which(w.label))
                .filter_map(|w| self.wall_into(w, &self.kelvin, &gradient))
                .map(|into| -into)
                .sum(),
        )
    }

    /// The heat it holds above absolute zero, `Σ C T`.
    pub fn heat(&self) -> f64 {
        self.capacity
            .iter()
            .zip(&self.kelvin)
            .map(|(c, t)| c * t)
            .sum()
    }

    /// The hottest node.
    pub fn peak_temperature(&self) -> Temperature {
        // `f64::max` would drop a NaN.
        let hotter = |m: f64, v: f64| if v.is_nan() || v > m { v } else { m };
        Temperature::from_si(self.kelvin.iter().copied().fold(f64::NEG_INFINITY, hotter))
    }

    /// The coldest node.
    pub fn coldest_temperature(&self) -> Temperature {
        let colder = |m: f64, v: f64| if v.is_nan() || v < m { v } else { m };
        Temperature::from_si(self.kelvin.iter().copied().fold(f64::INFINITY, colder))
    }

    /// The mean over the solid, each node weighed by the solid it holds: a cell a wall cuts in
    /// half counts for half. Of the nodes' temperatures, which are at points: see
    /// [`CutSolid::temperature_at`] for how far that is from the mean of the field.
    pub fn mean_temperature(&self) -> Temperature {
        let held: f64 = self.capacity.iter().sum();
        Temperature::from_si(self.heat() / held)
    }

    /// `Σ C (T − T_start)`: the heat stored since it started, counted from the start's temperature
    /// so the books' scale is the heat that moved and not the heat above absolute zero.
    fn stored(&self) -> f64 {
        self.capacity
            .iter()
            .zip(&self.kelvin)
            .map(|(c, t)| c * (t - self.reference))
            .sum()
    }
}

impl Domain for CutSolid {
    fn name(&self) -> &str {
        &self.name
    }

    fn max_stable_dt(&self, _now: Time) -> Time {
        self.stable_step()
    }

    /// [`CutSolid::step`] from the bus's point of view. A step of nothing moves nothing.
    ///
    /// **Heat on the bus is refused**, naming this domain: where in the solid it would go is not
    /// decided here, and a step that left it on the bus would lose it from the books without a
    /// word.
    fn step(&mut self, _t: Time, dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
        if let Some((what, value)) = crate::step_fault(dt).or_else(|| crate::heat_fault(bus)) {
            return Err(Violation::at(&self.name, what, value));
        }
        let offered = bus.peek_share(HEAT, dt);
        if offered != 0.0 {
            return Err(Violation::at(
                &self.name,
                "heat on the bus, which a cut solid has nowhere to put, in joules",
                offered,
            ));
        }
        if dt.to_si() == 0.0 {
            return Ok(());
        }
        let limit = self.stable_step().to_si();
        // `dt > limit` alone a `NaN` limit passes: this is the only check before the step now,
        // where `CutSolid::step`'s own used to catch that.
        if limit.is_nan() || dt.to_si() > limit {
            return Err(Violation {
                quantity: "explicit step, in seconds".to_string(),
                site: format!("{} (cut-cell conduction)", self.name),
                before: limit,
                after: dt.to_si(),
                scale: limit,
                tolerance: 0.0,
            });
        }
        self.advance(dt.to_si());
        Ok(())
    }

    fn books_balance(&self) -> bool {
        true
    }

    /// `stored + lost − generated`, three entries and not their sum, so the audit judges a change
    /// against the largest of them: see [`Solid3D`](crate::Solid3D)'s.
    fn ledger(&self) -> Ledger {
        Ledger::new()
            .with(quantity::ENERGY, self.stored())
            .with(quantity::ENERGY, self.lost)
            .with(quantity::ENERGY, -self.supplied)
    }

    fn checkpoint(&mut self) {
        self.saved = Some((self.kelvin.clone(), self.lost, self.supplied));
    }

    /// Back to the last checkpoint, which is kept. Nothing to go back to before one.
    fn restore(&mut self) {
        if let Some((kelvin, lost, supplied)) = &self.saved {
            self.kelvin.clone_from(kelvin);
            self.lost = *lost;
            self.supplied = *supplied;
        }
    }

    fn supports_restore(&self) -> bool {
        true
    }

    /// Peak, mean and coldest, in celsius, and what it generated where it generates anything or
    /// has: a source replaced by nothing keeps the joules it made in the report.
    fn readings(&self) -> Vec<Reading> {
        let celsius = |t: Temperature| t.to_si() - 273.15;
        let mut out = vec![
            Reading::new(&self.name, "peak", celsius(self.peak_temperature()), "C"),
            Reading::new(&self.name, "mean", celsius(self.mean_temperature()), "C"),
            Reading::new(
                &self.name,
                "coldest",
                celsius(self.coldest_temperature()),
                "C",
            ),
        ];
        if self.supplied != 0.0 || self.power.iter().any(|p| *p != 0.0) {
            out.push(Reading::new(&self.name, "generated", self.supplied, "J"));
        }
        out
    }

    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }

    fn as_any_mut(&mut self) -> Option<&mut dyn std::any::Any> {
        Some(self)
    }

    /// A temperature field, so a viewer, a probe or a report can read it without knowing it is
    /// cut.
    fn as_field(&self) -> Option<&dyn ScalarField> {
        Some(self)
    }
}

/// **The node's own temperature over every cell it holds**, `NaN` over a cell that holds nothing,
/// in kelvin.
///
/// Not interpolated, because a cut field has nothing between its nodes to interpolate on that the
/// scheme itself uses: a node's temperature is at the centre of its solid, which is not its cell's
/// centre, and a cell merged into a neighbour has none of its own. So a sample anywhere in a cell
/// is that cell's node, exactly — which is what makes a picture of it agree with
/// [`peak`](CutSolid::peak_temperature) and [`coldest`](CutSolid::coldest_temperature): the
/// hottest sample on the field's own grid *is* the hottest node. A sample between centres is off
/// by up to the gradient across half a cell; a reading that needs better asks
/// [`temperature_at`](CutSolid::temperature_at) and [`point_at`](CutSolid::point_at) together.
impl ScalarField for CutSolid {
    /// **Centred**: one sample a cell, at its centre, and none on the grid's boundary.
    fn lattice(&self) -> Lattice {
        Lattice::Centred
    }

    /// **Kelvin**, because that is what the nodes hold.
    fn unit(&self) -> &'static str {
        "K"
    }

    /// The temperature of the node holding the cell `p` is in, clamped into the grid at its faces
    /// as [`Solid3D`](crate::Solid3D)'s is; `NaN` over a cell holding nothing and at a place that
    /// is not one.
    fn at(&self, p: LengthVec, _t: Time) -> f64 {
        self.node_holding(p).map_or(f64::NAN, |n| self.kelvin[n])
    }

    /// The node's own fitted gradient — the one its faces and walls are corrected by, not a
    /// difference of [`at`](ScalarField::at), which is flat across a cell and jumps between them.
    /// `NaN` over a cell holding nothing, and for a node with nothing around it to fit to.
    fn gradient(&self, p: LengthVec, _t: Time, _h: Length) -> DVec3 {
        match self.node_holding(p) {
            Some(n) if !self.around[n].is_empty() => self.local(n, &self.kelvin).gradient(),
            _ => DVec3::splat(f64::NAN),
        }
    }

    /// **`NaN`: not offered.** A difference of [`at`](ScalarField::at), which is what the trait
    /// would otherwise take, is nothing inside a cell and a spike across a face between two, and a
    /// number would be plotted.
    fn laplacian(&self, _p: LengthVec, _t: Time, _h: Length) -> f64 {
        f64::NAN
    }

    /// **`NaN`: not offered**, for the reason [`laplacian`](ScalarField::laplacian) is not: a
    /// difference of a stored field over a time it does not step is nothing, and would be read as
    /// a field holding still.
    fn rate(&self, _p: LengthVec, _t: Time, _dt: Time) -> f64 {
        f64::NAN
    }
}

/// The inverse of a symmetric 3 × 3 matrix by its rows, or `None` when its determinant is not a
/// part in a billion of the product of its diagonal: points around a node that lie in a plane or
/// on a line fit no gradient across it.
fn invert(m: [DVec3; 3]) -> Option<[DVec3; 3]> {
    let (a, b, c) = (m[0], m[1], m[2]);
    let det = a.dot(b.cross(c));
    let scale = a.x * b.y * c.z;
    if !(det.is_finite() && scale > 0.0 && det > 1e-9 * scale) {
        return None;
    }
    // The cofactors' columns are the inverse's rows times the determinant; for a symmetric
    // matrix they are the cross products of its rows.
    Some([b.cross(c) / det, c.cross(a) / det, a.cross(b) / det])
}

/// A node's fit: the gradient, then the second derivatives `xx, yy, zz, xy, yz, zx`.
#[derive(Clone, Copy, Debug)]
struct Local([f64; 9]);

impl Local {
    fn gradient(&self) -> DVec3 {
        DVec3::new(self.0[0], self.0[1], self.0[2])
    }

    /// `H v`.
    fn hessian(&self, v: DVec3) -> DVec3 {
        let h = &self.0;
        DVec3::new(
            h[3] * v.x + h[6] * v.y + h[8] * v.z,
            h[6] * v.x + h[4] * v.y + h[7] * v.z,
            h[8] * v.x + h[7] * v.y + h[5] * v.z,
        )
    }
}

/// A wall's correction per `kA`, `m` its order, from its node's fit, the wall measured from the
/// probe `x_r`, `δ = x_r − x_p` from the node's centre and `Δ = x_w − x_r = d n`:
///
/// - `−m (T_r − T_p)/d`, the matrix's `m (T_w − T_p)/d` brought to `m (T_w − T_r)/d`, with
///   `T_r − T_p = g·δ + ½δᵀHδ`;
/// - `g_r·(n − mΔ/d)`, the gradient at the probe, `g_r = g + Hδ`;
/// - `n·HΔ − m ΔᵀHΔ/(2d)`.
///
/// Exact for a quadratic field at `m = 2`. With the secant, `m = 1`, the second derivatives are
/// left out, and it is exact for a linear one.
fn wall_correction(m: f64, w: &WallLink, fit: &Local) -> f64 {
    let (offset, from) = (w.reach * w.d, w.from);
    let g = fit.gradient();
    let (mut lift, mut at) = (g.dot(from), g);
    if m == 2.0 {
        let h = fit.hessian(from);
        lift += 0.5 * from.dot(h);
        at += h;
    }
    let mut c = -m * lift / w.d + at.dot(w.unit - w.reach * m);
    if m == 2.0 {
        let h = fit.hessian(offset);
        c += w.unit.dot(h) - m * offset.dot(h) / (2.0 * w.d);
    }
    c
}

/// A linear least-squares gradient, weighted by the inverse square of the distance, as weights per
/// point; `None` where the points do not span three dimensions.
fn fit_linear(points: &[(Point, DVec3)]) -> Option<Vec<(Point, [f64; 9])>> {
    let mut m = [DVec3::ZERO; 3];
    for (_, d) in points {
        let w = 1.0 / d.length_squared();
        for (r, row) in m.iter_mut().enumerate() {
            *row += *d * (d[r] * w);
        }
    }
    let inverse = invert(m)?;
    Some(
        points
            .iter()
            .map(|(p, d)| {
                let w = 1.0 / d.length_squared();
                let mut c = [0.0; 9];
                for (a, x) in c.iter_mut().take(3).enumerate() {
                    *x = inverse[a].dot(*d) * w;
                }
                (*p, c)
            })
            .collect(),
    )
}

/// A quadratic least-squares fit — the gradient and the six second derivatives — weighted by the
/// inverse square of the distance, as the gradient's weight per point; `None` where the points
/// fit no quadratic.
fn fit_quadratic(points: &[(Point, DVec3)], dx: f64) -> Option<Vec<(Point, [f64; 9])>> {
    if points.len() < 9 {
        return None;
    }
    let row = |d: DVec3| {
        let s = d / dx;
        [
            s.x,
            s.y,
            s.z,
            0.5 * s.x * s.x,
            0.5 * s.y * s.y,
            0.5 * s.z * s.z,
            s.x * s.y,
            s.y * s.z,
            s.z * s.x,
        ]
    };
    let mut m = [[0.0; 9]; 9];
    for (_, d) in points {
        let (r, w) = (row(*d), dx * dx / d.length_squared());
        for a in 0..9 {
            for b in 0..9 {
                m[a][b] += w * r[a] * r[b];
            }
        }
    }
    let inverse = solve9(m)?;
    Some(
        points
            .iter()
            .map(|(p, d)| {
                let (r, w) = (row(*d), dx * dx / d.length_squared());
                let mut c = [0.0; 9];
                for (a, x) in c.iter_mut().enumerate() {
                    let scale = if a < 3 { w / dx } else { w / (dx * dx) };
                    *x = (0..9).map(|b| inverse[a][b] * r[b]).sum::<f64>() * scale;
                }
                (*p, c)
            })
            .collect(),
    )
}

/// The inverse of a symmetric 9 × 9 least-squares matrix, by Gauss–Jordan elimination with
/// partial pivoting, the gradient's three unknowns first.
///
/// A second derivative whose pivot is not a part in 1e12 of the largest diagonal is one the points
/// cannot tell — two layers of cells give `z` and `z²` the same column — and it is set to nothing
/// rather than the whole fit dropped: a tube two cells long fell back to a linear fit everywhere,
/// and its bore's heat, with the exact field on its nodes, was 0.79% to 0.52% off over a fourfold
/// cell, hardly converging. Its symmetric row is then as empty as its column, so nothing is lost.
/// `None` where a gradient's pivot is that small.
fn solve9(m: [[f64; 9]; 9]) -> Option<[[f64; 9]; 9]> {
    let largest = (0..9).map(|i| m[i][i]).fold(0.0, f64::max);
    if !(largest > 0.0 && largest.is_finite()) {
        return None;
    }
    let mut a = [[0.0; 18]; 9];
    for i in 0..9 {
        a[i][..9].copy_from_slice(&m[i]);
        a[i][9 + i] = 1.0;
    }
    for col in 0..9 {
        let pivot = (col..9)
            .max_by(|&x, &y| a[x][col].abs().total_cmp(&a[y][col].abs()))
            .unwrap_or(col);
        let size = a[pivot][col].abs();
        if size.is_nan() {
            return None;
        }
        if size <= 1e-12 * largest {
            if col < 3 {
                return None;
            }
            a[col] = [0.0; 18];
            a[col][col] = 1.0;
        } else {
            a.swap(col, pivot);
        }
        for r in 0..9 {
            if r != col {
                let f = a[r][col] / a[col][col];
                if f != 0.0 {
                    for c in col..18 {
                        a[r][c] -= f * a[col][c];
                    }
                }
            }
        }
    }
    let mut out = [[0.0; 9]; 9];
    for (k, row) in out.iter_mut().enumerate() {
        for (i, x) in row.iter_mut().enumerate() {
            *x = a[i][9 + k] / a[i][i];
        }
    }
    Some(out)
}

/// Conjugate gradients with a diagonal preconditioner, from `x`, to twelve digits of the
/// right-hand side, in at most ten passes per unknown — exact arithmetic needs one.
fn conjugate_gradients(
    apply: &dyn Fn(&[f64], &mut [f64]),
    diagonal: &[f64],
    rhs: &[f64],
    mut x: Vec<f64>,
) -> Result<Vec<f64>, String> {
    let nodes = rhs.len();
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut ax = vec![0.0; nodes];
    apply(&x, &mut ax);
    let mut r: Vec<f64> = rhs.iter().zip(&ax).map(|(b, a)| b - a).collect();
    let mut z: Vec<f64> = r.iter().zip(diagonal).map(|(r, d)| r / d).collect();
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    let scale = dot(rhs, rhs).sqrt();
    let mut ap = vec![0.0; nodes];
    for _ in 0..10 * nodes.max(1) {
        if dot(&r, &r).sqrt() <= 1e-12 * scale {
            return Ok(x);
        }
        apply(&p, &mut ap);
        let alpha = rz / dot(&p, &ap);
        for i in 0..nodes {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        for i in 0..nodes {
            z[i] = r[i] / diagonal[i];
        }
        let next = dot(&r, &z);
        let beta = next / rz;
        rz = next;
        for i in 0..nodes {
            p[i] = z[i] + beta * p[i];
        }
    }
    Err(format!(
        "the steady state did not converge in {} passes",
        10 * nodes
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use pantometry_core::units::Density;

    const DX: f64 = 1e-3;

    /// `T = g·x + ½xᵀHx`, its gradient, and its fit as a node at `x` holds it: `H` as
    /// `xx, yy, zz, xy, yz, zx`.
    struct Quadratic {
        g: DVec3,
        h: [f64; 6],
    }

    impl Quadratic {
        fn h(&self, v: DVec3) -> DVec3 {
            Local([
                0.0, 0.0, 0.0, self.h[0], self.h[1], self.h[2], self.h[3], self.h[4], self.h[5],
            ])
            .hessian(v)
        }
        fn at(&self, x: DVec3) -> f64 {
            self.g.dot(x) + 0.5 * x.dot(self.h(x))
        }
        fn gradient(&self, x: DVec3) -> DVec3 {
            self.g + self.h(x)
        }
        fn local(&self, x: DVec3) -> Local {
            let g = self.gradient(x);
            let h = self.h;
            Local([g.x, g.y, g.z, h[0], h[1], h[2], h[3], h[4], h[5]])
        }
    }

    /// Every second derivative a different size, so a pair swapped is seen; `K/m` and `K/m²`
    /// with the curvature's share of the gradient across a cell about a tenth.
    fn curved() -> Quadratic {
        Quadratic {
            g: DVec3::new(1.3e3, -0.7e3, 2.1e3),
            h: [3.1e5, -1.7e5, 2.3e5, 1.1e5, -0.6e5, 0.9e5],
        }
    }

    /// What a fit makes of `field` around a node at `x`, from the points `x + d`.
    fn fitted(fit: &[(Point, [f64; 9])], at: &[DVec3], x: DVec3, field: &Quadratic) -> Local {
        let mut out = [0.0; 9];
        for ((_, c), d) in fit.iter().zip(at) {
            let dt = field.at(x + *d) - field.at(x);
            for (o, c) in out.iter_mut().zip(c) {
                *o += c * dt;
            }
        }
        Local(out)
    }

    /// The nodes two faces away or nearer, moved off the grid by up to a sixth of a cell — a cut
    /// cell's centre is not its cell's — differently in each; along `z` too only if `in_z`, as a
    /// shape uniform along `z` would not move them.
    fn around(layers: std::ops::RangeInclusive<i32>, in_z: bool) -> Vec<DVec3> {
        let mut out = Vec::new();
        for k in layers {
            for j in -2i32..=2 {
                for i in -2i32..=2 {
                    if i.abs() + j.abs() + k.abs() > 2 || (i, j, k) == (0, 0, 0) {
                        continue;
                    }
                    let (a, b, c) = (i as f64, j as f64, k as f64);
                    let z = if in_z { c * a - b } else { 0.0 };
                    let moved = DVec3::new(a * b - c, b * c + a, z) / 24.0;
                    out.push((DVec3::new(a, b, c) + moved) * DX);
                }
            }
        }
        out
    }

    fn worst(a: &Local, b: &Local) -> (f64, f64) {
        let g = (a.gradient() - b.gradient()).length() / b.gradient().length();
        let size = b.0[3..].iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let h = a.0[3..]
            .iter()
            .zip(&b.0[3..])
            .map(|(x, y)| (x - y).abs() / size)
            .fold(0.0, |m: f64, v| if v.is_nan() || v > m { v } else { m });
        (g, h)
    }

    /// **The fit is exact for a quadratic**: its gradient and all six second derivatives, from
    /// nodes off the grid. Measured 1.2e-16 and 1.3e-15: rounding.
    #[test]
    fn a_quadratic_is_fitted_exactly() {
        let at = around(-2..=2, true);
        let points: Vec<(Point, DVec3)> = at.iter().map(|d| (Point::Node(0), *d)).collect();
        let fit = fit_quadratic(&points, DX).expect("a full neighbourhood fits a quadratic");
        let x = DVec3::new(0.3, -0.2, 0.7) * DX;
        let (g, h) = worst(&fitted(&fit, &at, x, &curved()), &curved().local(x));
        assert!(
            g < 1e-12 && h < 1e-10,
            "gradient {g:e}, second derivatives {h:e}"
        );
    }

    /// **Two layers of cells fit what they can tell**: `z` and `z²` are the same column on them,
    /// so the fit drops `∂²T/∂z²` and keeps the rest exact for a field without it. Before the drop
    /// the whole fit went, and a tube two cells long was read to first order everywhere.
    /// Measured 4.4e-16 and 8.9e-16. The layers are exactly a cell apart, as a shape uniform along
    /// `z` puts them: moved off it as the other axes are, `z²` is not `z` but nearly, the drop
    /// does not fire, and the fit is ill-conditioned — 2.5e-5 off in the gradient, measured.
    #[test]
    fn two_layers_fit_all_but_what_they_cannot_tell() {
        let at = around(0..=1, false);
        let points: Vec<(Point, DVec3)> = at.iter().map(|d| (Point::Node(0), *d)).collect();
        let fit = fit_quadratic(&points, DX).expect("two layers fit all but one derivative");
        let mut field = curved();
        field.h[2] = 0.0;
        let x = DVec3::new(0.3, -0.2, 0.0) * DX;
        let got = fitted(&fit, &at, x, &field);
        let (g, h) = worst(&got, &field.local(x));
        assert!(
            g < 1e-12 && h < 1e-10,
            "gradient {g:e}, second derivatives {h:e}"
        );
        assert_eq!(got.0[5], 0.0, "the derivative they cannot tell is dropped");
    }

    /// A wall link as [`CutSolid::new`] builds one, for a node at `x_p` and a wall's point `x_w`.
    fn link(x_p: DVec3, x_w: DVec3, normal: DVec3) -> WallLink {
        let unit = normal.normalize();
        let d = unit.dot(x_w - x_p).max(0.25 * DX);
        WallLink {
            node: 0,
            label: 0,
            area: DX * DX,
            ka: DX * DX,
            d,
            unit,
            reach: unit,
            from: x_w - unit * d - x_p,
        }
    }

    /// `∇T·n` at the wall as the scheme reads it: the matrix's part and the correction.
    fn read(m: f64, field: &Quadratic, x_p: DVec3, x_w: DVec3, normal: DVec3) -> (f64, f64) {
        let w = link(x_p, x_w, normal);
        let scheme =
            m * (field.at(x_w) - field.at(x_p)) / w.d + wall_correction(m, &w, &field.local(x_p));
        (scheme, field.gradient(x_w).dot(w.unit))
    }

    /// A node straight behind its wall, one off to the side, and one past the wall's plane whose
    /// distance is held to a quarter of a cell.
    fn walls() -> [(DVec3, DVec3, DVec3); 3] {
        [
            (DVec3::ZERO, DVec3::new(0.0, 0.0, 0.6) * DX, DVec3::Z),
            (
                DVec3::new(0.2, -0.3, 0.1) * DX,
                DVec3::new(0.5, 0.4, 0.9) * DX,
                DVec3::new(0.3, 0.2, 1.0),
            ),
            (
                DVec3::new(0.1, 0.1, 0.2) * DX,
                DVec3::new(0.4, 0.0, 0.1) * DX,
                DVec3::new(-0.2, 0.5, 0.8),
            ),
        ]
    }

    /// **A wall reads a quadratic exactly at second order, and a linear field at the secant** —
    /// and the secant does *not* read the quadratic, so the test can tell the two. Measured
    /// within 5.3e-16 of the gradient for both exact cases, and the secant 0.33% to 5.6% off,
    /// least at the quarter-cell floor, where the gap is shortest.
    #[test]
    fn a_wall_reads_a_quadratic_exactly() {
        let field = curved();
        let linear = Quadratic {
            g: field.g,
            h: [0.0; 6],
        };
        for (at, (x_p, x_w, n)) in walls().into_iter().enumerate() {
            let size = field.g.length();
            let (scheme, exact) = read(2.0, &field, x_p, x_w, n);
            assert!(
                (scheme - exact).abs() <= 1e-12 * size,
                "wall {at}, second order: {scheme} for {exact}"
            );
            let (scheme, exact) = read(1.0, &linear, x_p, x_w, n);
            assert!(
                (scheme - exact).abs() <= 1e-12 * size,
                "wall {at}, secant on a linear field: {scheme} for {exact}"
            );
            let (scheme, exact) = read(1.0, &field, x_p, x_w, n);
            assert!(
                (scheme - exact).abs() > 1e-3 * size,
                "wall {at}: the secant read a curved field, so this cannot tell the orders apart"
            );
        }
        assert!(
            link(walls()[2].0, walls()[2].1, walls()[2].2).d == 0.25 * DX,
            "the floor is reached"
        );
    }

    /// A block of 3 × 2 × 2 whole cells, held at 300 K on its low `x` face and 400 K on its high
    /// one, the rest insulated: label 0 low, 1 high, 2 the sides.
    fn block() -> CutGeometry {
        CutGeometry::staircase(
            (3, 2, 2),
            Length::from_si(DX),
            LengthVec::from_si(DVec3::ZERO),
            |_, _, _| true,
            |_, n| {
                if n.x < -0.5 {
                    0
                } else if n.x > 0.5 {
                    1
                } else {
                    2
                }
            },
        )
    }

    fn sides() -> [Wall; 3] {
        [
            Wall::Held(Temperature::from_si(300.0)),
            Wall::Held(Temperature::from_si(400.0)),
            Wall::Insulated,
        ]
    }

    fn rebuilt(g: &CutGeometry) -> Result<CutGeometry, String> {
        CutGeometry::new(
            g.counts,
            Length::from_si(g.dx),
            LengthVec::from_si(g.origin),
            g.fraction.clone(),
            g.aperture.clone(),
            g.solid.iter().map(|p| LengthVec::from_si(*p)).collect(),
            g.walls.clone(),
        )
    }

    fn refused(what: &str, got: Result<impl std::fmt::Debug, String>, naming: &str) {
        match got {
            Ok(x) => panic!("{what} was taken: {x:?}"),
            Err(e) => assert!(e.contains(naming), "{what}: {e:?} does not name {naming:?}"),
        }
    }

    /// **The block's steady state is the line between its ends**, so the refusals below are
    /// refusals of something that works. Within 1.0e-9 K, measured: the solver stops once a round
    /// moves the temperatures less than 1e-11 of themselves, 4e-9 K here.
    /// **A staircase's field is read against its own corner**, which is not the origin here, and a
    /// place past a face is the cell at that face: clamped, as `Solid3D`'s is.
    #[test]
    fn a_staircase_is_read_against_its_own_corner() {
        let corner = DVec3::new(0.37, -1.25, 2.0);
        let g = CutGeometry::staircase(
            (3, 2, 2),
            Length::from_si(DX),
            LengthVec::from_si(corner),
            |_, _, _| true,
            |_, n| {
                if n.x < -0.5 {
                    0
                } else if n.x > 0.5 {
                    1
                } else {
                    2
                }
            },
        );
        let mut s = CutSolid::new(
            &g,
            &Substance::copper(),
            &sides(),
            Temperature::from_si(350.0),
        )
        .expect("the block");
        s.steady_state().expect("held at both ends");
        let now = Time::from_si(0.0);
        let field = s.as_field().expect("a field");
        let t = |i, j, k| s.temperature_at(i, j, k).expect("whole").to_si();
        let at = |x: f64, y: f64, z: f64| {
            field.at(LengthVec::from_si(corner + DVec3::new(x, y, z) * DX), now)
        };
        for k in 0..2 {
            for j in 0..2 {
                for i in 0..3 {
                    let (x, y, z) = (i as f64 + 0.5, j as f64 + 0.5, k as f64 + 0.5);
                    assert!(at(x, y, z) == t(i, j, k), "cell ({i}, {j}, {k})");
                }
            }
        }
        assert!(t(0, 0, 0) < t(2, 0, 0) - 50.0, "the ends are not apart");
        assert!(at(-5.0, -5.0, -5.0) == t(0, 0, 0), "below the grid");
        assert!(at(10.0, 0.5, 0.5) == t(2, 0, 0), "past its far face");
        // Every cell holds a node, so a place that is not one has no empty cell to land in.
        assert!(
            at(f64::NAN, 0.5, 0.5).is_nan(),
            "a place that is not one was read"
        );
    }

    #[test]
    fn a_block_conducts_in_a_line() {
        let mut s = CutSolid::new(
            &block(),
            &Substance::copper(),
            &sides(),
            Temperature::from_si(350.0),
        )
        .expect("the block");
        s.steady_state().expect("held at both ends");
        let t = |i| s.temperature_at(i, 1, 1).expect("whole").to_si();
        for (i, want) in [
            (0, 300.0 + 100.0 / 6.0),
            (1, 350.0),
            (2, 400.0 - 100.0 / 6.0),
        ] {
            assert!(
                (t(i) - want).abs() < 1e-8,
                "cell {i} at {} for {want}",
                t(i)
            );
        }
        assert!(rebuilt(&block()).is_ok(), "the block's own parts");
    }

    /// **A film at one end is in series with the block**: held at 300 K at one end and losing to
    /// 400 K through a film at the other, the block's steady state is the line through the held end
    /// whose far end balances the film, `k (T_s − 300)/L = h (400 − T_s)`. The wall's correction
    /// reaches the node through the film by the conduction's share of the two resistances; all of
    /// it would put the line elsewhere.
    #[test]
    fn a_film_at_one_end_is_in_series_with_the_block() {
        let cu = Substance::copper();
        let k = cu
            .thermal
            .as_ref()
            .expect("copper conducts")
            .conductivity
            .to_si();
        let h = 1e5;
        let walls = [
            Wall::Held(Temperature::from_si(300.0)),
            Wall::Film {
                ambient: Temperature::from_si(400.0),
                w_per_m2_k: h,
                emissivity: 0.0,
            },
            Wall::Insulated,
        ];
        let mut s =
            CutSolid::new(&block(), &cu, &walls, Temperature::from_si(350.0)).expect("the block");
        s.steady_state().expect("held at one end");
        let g = k / (3.0 * DX);
        let surface = (300.0 * g + 400.0 * h) / (g + h);
        for i in 0..3 {
            let want = 300.0 + (surface - 300.0) * (i as f64 + 0.5) / 3.0;
            let got = s.temperature_at(i, 1, 1).expect("whole").to_si();
            assert!((got - want).abs() < 1e-8, "cell {i} at {got} for {want}");
        }
    }

    /// **A wall through its node's centre is read from a quarter of a cell**, not from nothing: the
    /// block's held end moved to the plane of its cells' centres, where `d` would be zero and its
    /// conductance infinite. Floored, the probe is a quarter cell behind it, the scheme still
    /// exact for the line, and the step finite.
    #[test]
    fn a_wall_through_its_nodes_centre_is_read_from_a_quarter_cell() {
        let mut g = block();
        let mut moved = 0;
        for w in g.walls.iter_mut().filter(|w| w.label == 0) {
            let mut p = w.point.to_si();
            p.x = 0.5 * DX;
            w.point = LengthVec::from_si(p);
            moved += 1;
        }
        assert_eq!(moved, 4, "the low end's four faces");
        let mut s = CutSolid::new(
            &g,
            &Substance::copper(),
            &sides(),
            Temperature::from_si(350.0),
        )
        .expect("the block");
        let step = s.stable_step().to_si();
        assert!(step.is_finite() && step > 0.0, "a step of {step} s");
        s.steady_state().expect("held at both ends");
        for (i, want) in [(0, 300.0), (1, 340.0), (2, 380.0)] {
            let got = s.temperature_at(i, 1, 1).expect("whole").to_si();
            assert!((got - want).abs() < 1e-8, "cell {i} at {got} for {want}");
        }
    }

    /// **Each impossible part of a geometry is refused by name**, the bad entry second so that a
    /// check of the first alone is seen.
    #[test]
    fn an_impossible_geometry_is_refused_by_name() {
        let mut g = block();
        g.fraction[1] = f64::NAN;
        refused("a share of NaN", rebuilt(&g), "cell 1 ");
        let mut g = block();
        g.fraction[1] = 1.1;
        refused("a share over one", rebuilt(&g), "cell 1 ");
        let mut g = block();
        g.aperture[0][1] = -0.5;
        refused(
            "a face open by less than nothing",
            rebuilt(&g),
            "face across x 1 ",
        );
        let mut g = block();
        g.aperture[2].pop();
        refused("a face short", rebuilt(&g), "face across z has");
        let mut g = block();
        g.solid[1] = DVec3::NAN;
        refused("a solid centred nowhere", rebuilt(&g), "cell 1 ");
        let mut g = block();
        g.walls[1].area = Area::from_si(f64::NAN);
        let at = format!("{:?}", g.walls[1].cell);
        refused("an area of NaN", rebuilt(&g), &at);
        let mut g = block();
        g.walls[1].point = LengthVec::from_si(DVec3::new(0.0, f64::NAN, 0.0));
        refused("a wall nowhere", rebuilt(&g), &at);
        let mut g = block();
        g.walls[1].normal = DVec3::new(f64::INFINITY, 0.0, 0.0);
        refused("an infinite normal", rebuilt(&g), &at);
        let mut g = block();
        g.walls[1].cell = (3, 0, 0);
        refused("a wall outside", rebuilt(&g), "(3, 0, 0)");
        let mut g = block();
        g.dx = 0.0;
        refused("a cell of nothing", rebuilt(&g), "cell size");
        for bad in [f64::NAN, f64::INFINITY] {
            let mut g = block();
            g.origin.y = bad;
            refused("a corner nowhere", rebuilt(&g), "origin");
        }
        assert!(rebuilt(&block()).is_ok(), "the block itself is refused");
    }

    /// **Each impossible way of conducting on one is refused by name**, the bad entry second.
    #[test]
    fn an_impossible_solid_is_refused_by_name() {
        let (g, cu, start) = (block(), Substance::copper(), Temperature::from_si(350.0));
        let mut walls = sides();
        walls[1] = Wall::Held(Temperature::from_si(f64::NAN));
        refused(
            "a wall held at NaN",
            CutSolid::new(&g, &cu, &walls, start),
            "wall 1 ",
        );
        walls[1] = Wall::Film {
            ambient: Temperature::from_si(300.0),
            w_per_m2_k: -1.0,
            emissivity: 0.0,
        };
        refused(
            "a negative film",
            CutSolid::new(&g, &cu, &walls, start),
            "wall 1 ",
        );
        for e in [1.5, -0.1, f64::NAN] {
            walls[1] = Wall::Film {
                ambient: Temperature::from_si(300.0),
                w_per_m2_k: 10.0,
                emissivity: e,
            };
            refused(
                "an emissivity outside 0 to 1",
                CutSolid::new(&g, &cu, &walls, start),
                "wall 1 radiates with an emissivity",
            );
        }
        walls[1] = Wall::Film {
            ambient: Temperature::from_si(-1.0),
            w_per_m2_k: 10.0,
            emissivity: 0.5,
        };
        refused(
            "radiating to a room below absolute zero",
            CutSolid::new(&g, &cu, &walls, start),
            "wall 1 radiates to surroundings at -1 K",
        );
        // The bounds are in it: a black surface, and a room at absolute zero.
        walls[1] = Wall::Film {
            ambient: Temperature::from_si(0.0),
            w_per_m2_k: 0.0,
            emissivity: 1.0,
        };
        assert!(CutSolid::new(&g, &cu, &walls, start).is_ok());
        // The refusal is radiation's: a film that only convects is a line in its room's
        // temperature, which can be anywhere, as it was before films radiated.
        walls[1] = Wall::Film {
            ambient: Temperature::from_si(-1.0),
            w_per_m2_k: 10.0,
            emissivity: 0.0,
        };
        assert!(CutSolid::new(&g, &cu, &walls, start).is_ok());
        refused(
            "a start of NaN",
            CutSolid::new(&g, &cu, &sides(), Temperature::from_si(f64::NAN)),
            "NaN",
        );
        let none = Substance::bulk("nothing", Density::from_si(1000.0));
        refused(
            "no thermal properties",
            CutSolid::new(&g, &none, &sides(), start),
            "nothing",
        );
        let mut cold = Substance::copper();
        if let Some(t) = cold.thermal.as_mut() {
            t.conductivity = pantometry_units::ThermalConductivity::w_per_m_k(0.0);
        }
        refused(
            "a substance that conducts nothing",
            CutSolid::new(&g, &cold, &sides(), start),
            "conducts at 0",
        );

        let mut g = block();
        g.walls[1].label = 7;
        let at = format!("{:?}", g.walls[1].cell);
        refused(
            "a label with no wall",
            CutSolid::new(&g, &cu, &sides(), start),
            "labelled 7",
        );
        let mut g = block();
        g.walls[1].label = 0;
        g.walls[1].normal = DVec3::ZERO;
        refused(
            "a held wall with no normal",
            CutSolid::new(&g, &cu, &sides(), start),
            &at,
        );
        g.walls[1].label = 2;
        assert!(
            CutSolid::new(&g, &cu, &sides(), start).is_ok(),
            "an insulated one needs none"
        );
    }

    /// **A body no wall passes heat to has no steady state, a step past the limit is not taken,
    /// and a field that is not a number is not set** — each refused, the state untouched.
    #[test]
    fn what_cannot_be_solved_is_refused() {
        let cu = Substance::copper();
        let start = Temperature::from_si(350.0);
        let mut s = CutSolid::new(&block(), &cu, &[Wall::Insulated; 3], start).expect("sealed");
        assert!(
            s.steady_state().is_err(),
            "a sealed block has no steady state"
        );

        let mut s = CutSolid::new(&block(), &cu, &sides(), start).expect("the block");
        let limit = s.stable_step().to_si();
        assert!(limit.is_finite() && limit > 0.0, "a limit of {limit} s");
        for dt in [1.01 * limit, 0.0, f64::NAN] {
            refused("a step outside", s.step(Time::from_si(dt)), "stable");
        }
        s.step(Time::from_si(limit)).expect("the limit itself");

        let before = s.heat();
        let second = s.centre[1];
        let got = s.set_field(|x| {
            Temperature::from_si(if x.to_si() == second { f64::NAN } else { 300.0 })
        });
        refused("a field of NaN", got, "NaN");
        assert_eq!(s.heat(), before, "nothing set");
    }

    /// **A radiating wall's slope is how fast what it carries falls as its node warms**, the fit
    /// held: a central difference of `radiated_into`, whose error is `δ²` of the third derivative.
    /// Newton's fixed point does not depend on the slope, so nothing else here would see one that
    /// is wrong but still converges. On a block curved enough that every wall's correction moves
    /// `T_e` off its node.
    #[test]
    fn a_radiating_walls_slope_is_what_it_carries_rising() {
        let walls = [
            Wall::Held(Temperature::from_si(300.0)),
            Wall::Film {
                ambient: Temperature::from_si(300.0),
                w_per_m2_k: 20.0,
                emissivity: 0.9,
            },
            Wall::Insulated,
        ];
        let mut s = CutSolid::new(
            &block(),
            &Substance::copper(),
            &walls,
            Temperature::from_si(300.0),
        )
        .expect("the block");
        s.set_field(|x| {
            let x = x.to_si();
            Temperature::from_si(500.0 + 4e7 * x.x * x.x + 2e7 * x.y * x.z)
        })
        .expect("a field");
        let gradient = s.gradients(&s.kelvin);
        let (mut checked, mut moved) = (0, 0.0f64);
        for w in &s.walls {
            let Some((_, slope)) = s.radiated_into(w, &s.kelvin, &gradient) else {
                continue;
            };
            let (at, _) = s.effective(w, &s.kelvin, &gradient[w.node]);
            moved = moved.max((at - s.kelvin[w.node]).abs());
            let delta = 1e-3;
            let into = |by: f64| {
                let mut k = s.kelvin.clone();
                k[w.node] += by;
                s.radiated_into(w, &k, &gradient).expect("radiating").0
            };
            let difference = (into(-delta) - into(delta)) / (2.0 * delta);
            assert!(
                (difference / slope - 1.0).abs() < 1e-6,
                "a slope of {slope} W/K where what it carries falls by {difference}"
            );
            checked += 1;
        }
        assert_eq!(checked, 4, "the high face's four walls");
        assert!(
            moved > 0.1,
            "T_e within {moved} K of its node: no correction in it"
        );
    }

    /// **A body radiating to a room at absolute zero, from absolute zero**, where its surface
    /// carries nothing: it steps, by what its source makes, and a step of forever is refused; its
    /// steady state is refused by name from there, and found once it has warmed.
    #[test]
    fn a_body_radiating_to_a_room_at_absolute_zero() {
        let one = CutGeometry::staircase(
            (1, 1, 1),
            Length::from_si(DX),
            LengthVec::from_si(DVec3::ZERO),
            |_, _, _| true,
            |_, _| 0,
        );
        let black = Wall::Film {
            ambient: Temperature::from_si(0.0),
            w_per_m2_k: 0.0,
            emissivity: 1.0,
        };
        let s = CutSolid::new(
            &one,
            &Substance::copper(),
            &[black],
            Temperature::from_si(0.0),
        )
        .expect("a cell")
        .dissipating(Power::from_si(1e-3), |_, _, _| true)
        .expect("a source");
        let mut stepped = s.clone();
        assert_eq!(
            stepped.stable_step().to_si(),
            f64::INFINITY,
            "nothing leaves it yet"
        );
        refused(
            "a step of forever",
            stepped.step(Time::from_si(f64::INFINITY)),
            "a step of inf s",
        );
        stepped.step(Time::from_si(1.0)).expect("a second");
        let warmed = 1e-3 / stepped.capacity[0];
        assert_eq!(stepped.kelvin, vec![warmed], "all it made, kept");
        let mut cold = s.clone();
        refused(
            "a steady state from absolute zero",
            cold.steady_state(),
            "start it above absolute zero",
        );
        assert_eq!(cold.kelvin, vec![0.0], "nothing moved");
        stepped.steady_state().expect("from above absolute zero");
        let out = stepped.heat_out_through(0).to_si() / 1e-3 - 1.0;
        assert!(out.abs() < 1e-9, "radiating {out:e} off what it makes");
    }

    /// **A cell less than half solid is merged** into its neighbour, and the two hold what both
    /// did between them.
    #[test]
    fn a_cell_less_than_half_full_is_merged() {
        let cu = Substance::copper();
        let start = Temperature::from_si(350.0);
        let whole = CutSolid::new(&block(), &cu, &sides(), start).expect("the block");
        let mut g = block();
        g.fraction[1] = 0.3;
        let s = CutSolid::new(&g, &cu, &sides(), start).expect("a thin cell");
        assert_eq!((s.merged(), s.nodes()), (1, whole.nodes() - 1));
        let rho_c = whole.capacity[0];
        assert!(
            (s.capacity.iter().sum::<f64>() - (whole.nodes() as f64 - 0.7) * rho_c).abs()
                < 1e-12 * rho_c
        );
    }

    /// The block's source that lifts its middle `rise` kelvin above the line between its ends:
    /// `q L²/(8k)`, over its twelve whole cells.
    fn lifting(rise: f64) -> Power {
        let k = Substance::copper()
            .thermal
            .expect("copper")
            .conductivity
            .to_si();
        let long = 3.0 * DX;
        Power::from_si(8.0 * k * rise / (long * long) * 12.0 * DX * DX * DX)
    }

    /// **A source in the block makes its parabola**, `T = line + q x (L − x)/(2k)`: a quadratic,
    /// which every face of a staircase and its one-sided walls carry exactly, so this is the source
    /// checked and not the scheme. Within the solver's stopping point, as the line is.
    #[test]
    fn a_source_in_the_block_makes_its_parabola() {
        let k = Substance::copper()
            .thermal
            .expect("copper")
            .conductivity
            .to_si();
        let rise = 50.0;
        let mut s = CutSolid::new(
            &block(),
            &Substance::copper(),
            &sides(),
            Temperature::from_si(350.0),
        )
        .expect("the block")
        .dissipating(lifting(rise), |_, _, _| true)
        .expect("a source");
        s.steady_state().expect("held at both ends");
        let long = 3.0 * DX;
        let q = 8.0 * k * rise / (long * long);
        for i in 0..3 {
            let x = (i as f64 + 0.5) * DX;
            let want = 300.0 + 100.0 * x / long + q * x * (long - x) / (2.0 * k);
            let got = s.temperature_at(i, 1, 1).expect("whole").to_si();
            assert!((got - want).abs() < 1e-8, "cell {i} at {got} for {want}");
        }
        // And what the source makes leaves: through both ends together, all of it.
        let out = s.heat_out_where(|l| l < 2).to_si();
        let made = lifting(rise).to_si();
        assert!(
            (out - made).abs() < 1e-9 * made,
            "{out} W out of {made} W made"
        );
    }

    /// **A source is spread by the solid each cell holds, and a second replaces the first where
    /// they meet**: a cell 0.6 solid takes 0.6 of a whole one's share, and a cell 0.3 solid, merged
    /// into its neighbour, gives its share to the node it joined.
    #[test]
    fn a_source_is_spread_by_the_solid_each_cell_holds() {
        let cu = Substance::copper();
        let start = Temperature::from_si(350.0);
        let mut g = block();
        g.fraction[1] = 0.6;
        g.fraction[4] = 0.3;
        let s = CutSolid::new(&g, &cu, &sides(), start)
            .expect("cut cells")
            .dissipating(Power::from_si(11.0), |_, _, _| true)
            .expect("a source");
        assert_eq!(s.merged(), 1, "the 0.3 cell merged");
        // Twelve cells, ten whole: 11.0 W over 10.9 cells' worth of solid.
        let per = 11.0 / 10.9;
        let at = |i: usize, j: usize, k: usize| s.cell_power[i + 3 * (j + 2 * k)];
        assert!((at(0, 0, 0) - per).abs() < 1e-14 * per);
        assert!((at(1, 0, 0) - 0.6 * per).abs() < 1e-14 * per);
        assert!((at(1, 1, 0) - 0.3 * per).abs() < 1e-14 * per);
        let joined = s.node_of[4];
        let sum = |s: &CutSolid| s.power.iter().sum::<f64>();
        assert!((sum(&s) - 11.0).abs() < 1e-14 * 11.0, "{} W", sum(&s));
        // The node the merged cell joined generates both cells' shares.
        let shares: f64 = (0..12)
            .filter(|c| s.node_of[*c] == joined)
            .map(|c| s.cell_power[c])
            .sum();
        assert_eq!(s.power[joined], shares);
        // It joined one whole cell, so its node makes 1.3 cells' worth.
        assert!(
            (s.power[joined] - 1.3 * per).abs() < 1e-14 * per,
            "the merged cell's node makes {} W, for {} W",
            s.power[joined],
            1.3 * per
        );

        // A second source over one column replaces those cells' shares and leaves the rest.
        let s = s
            .dissipating(Power::from_si(2.0), |i, _, _| i == 0)
            .expect("a second");
        assert!((at_of(&s, 0, 0, 0) - 0.5).abs() < 1e-15, "replaced");
        assert!((at_of(&s, 2, 0, 0) - per).abs() < 1e-14 * per, "kept");
        assert!((sum(&s) - (11.0 - 4.0 * per + 2.0)).abs() < 1e-13 * 11.0);
    }

    fn at_of(s: &CutSolid, i: usize, j: usize, k: usize) -> f64 {
        s.cell_power[i + 3 * (j + 2 * k)]
    }

    /// **The mean is weighed by the solid each node holds**: over a linear field it is the field at
    /// the solid's centroid, which with one cell 0.6 solid lies off the middle of the block.
    #[test]
    fn the_mean_is_weighed_by_the_solid() {
        let mut g = block();
        g.fraction[0] = 0.6;
        let mut s = CutSolid::new(
            &g,
            &Substance::copper(),
            &sides(),
            Temperature::from_si(350.0),
        )
        .expect("a 0.6 cell");
        s.set_field(|p| Temperature::from_si(300.0 + 1e5 * p.to_si().x))
            .expect("a line");
        // Four cells a slice, one of the first slice's 0.6. Not the middle slice's: taking solid
        // from it leaves the centroid where it was.
        let x = (0.5 * 3.6 + 1.5 * 4.0 + 2.5 * 4.0) / 11.6 * DX;
        let want = 300.0 + 1e5 * x;
        let got = s.mean_temperature().to_si();
        assert!((got - want).abs() < 1e-12 * want, "{got} for {want}");
        let even = 300.0 + 1e5 * 1.5 * DX;
        assert!((got - even).abs() > 0.1, "{got} is the unweighted {even}");
    }

    /// **A source that cannot be is refused by name**, and the solid it was asked of is gone with
    /// it rather than generating something else.
    #[test]
    fn an_impossible_source_is_refused_by_name() {
        let cu = Substance::copper();
        let start = Temperature::from_si(350.0);
        let fresh = || CutSolid::new(&block(), &cu, &sides(), start).expect("the block");
        for w in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
            refused(
                "watts that cannot be",
                fresh().dissipating(Power::from_si(w), |_, _, _| true),
                &format!("{w} W"),
            );
        }
        refused(
            "a source over no cell",
            fresh().dissipating(Power::from_si(1.0), |_, _, _| false),
            "nowhere",
        );
        // Cells that are there and hold nothing.
        let mut g = block();
        g.fraction[0] = 0.0;
        let s = CutSolid::new(&g, &cu, &sides(), start).expect("one cell empty");
        refused(
            "a source over an empty cell",
            s.dissipating(Power::from_si(1.0), |i, j, k| (i, j, k) == (0, 0, 0)),
            "over 1 cells",
        );
        fresh()
            .dissipating(Power::from_si(0.0), |_, _, _| true)
            .expect("nothing generated is a source of nothing, not a mistake");
    }

    /// **As a domain, it steps as itself, keeps its books, and refuses what it cannot take.**
    #[test]
    fn as_a_domain_it_keeps_its_books_and_refuses_what_it_cannot_take() {
        let cu = Substance::copper();
        let start = Temperature::from_si(350.0);
        let built = CutSolid::new(&block(), &cu, &sides(), start)
            .expect("the block")
            .dissipating(lifting(50.0), |_, _, _| true)
            .expect("a source")
            .named("cut block");
        assert_eq!(built.name(), "cut block");
        let dt = built.stable_step();

        // The same bits as the step it wraps.
        let (mut a, mut b) = (built.clone(), built.clone());
        let mut bus = Exchange::new();
        for n in 0..20 {
            Domain::step(&mut a, dt * n as f64, dt, &mut bus).expect("inside the limit");
            b.step(dt).expect("inside the limit");
        }
        assert_eq!(a.kelvin, b.kelvin, "a domain's step is the solid's");

        // Its books: what it stores, less what it made, plus what it lost, stays where it began.
        let total = |s: &CutSolid| {
            let l = s.ledger();
            l.get(quantity::ENERGY).expect("energy")
        };
        let scale = a.generated_energy().to_si();
        assert!(scale > 0.0 && a.lost_energy().to_si() != 0.0);
        // Measured exactly zero here; the bound is rounding's, about an ulp of each of twelve
        // temperatures a step, times twenty steps, of a scale far smaller than what crossed the
        // ends. They balance by construction, so this sees the books kept, not the flux right.
        assert!(
            total(&a).abs() <= 1e-12 * scale,
            "the books are {} J out of {scale} J made",
            total(&a)
        );
        let (peak, mean, cold) = (
            a.peak_temperature().to_si(),
            a.mean_temperature().to_si(),
            a.coldest_temperature().to_si(),
        );
        assert!(cold < mean && mean < peak, "{cold} {mean} {peak}");
        let readings = a.readings();
        let generated = readings
            .iter()
            .find(|r| r.label == "generated")
            .expect("a source is in its readings");
        assert_eq!(generated.value, a.generated_energy().to_si());
        // A source replaced by nothing keeps what it made in the report.
        let off = a
            .clone()
            .dissipating(Power::from_si(0.0), |_, _, _| true)
            .expect("none");
        let kept = off.readings();
        let kept = kept
            .iter()
            .find(|r| r.label == "generated")
            .expect("what was made is still reported");
        assert_eq!(kept.value, a.generated_energy().to_si());

        // A step of nothing moves nothing.
        let state = |s: &CutSolid| (s.kelvin.clone(), s.lost, s.supplied);
        let before = state(&a);
        Domain::step(&mut a, Time::ZERO, Time::ZERO, &mut bus).expect("a step of nothing");
        assert_eq!(state(&a), before);

        // Refused, each by name, and nothing moved by any of them.
        let over = Time::from_si(dt.to_si() * 1.01);
        let v = Domain::step(&mut a, Time::ZERO, over, &mut bus).expect_err("over the limit");
        assert_eq!((v.before, v.after), (dt.to_si(), over.to_si()));
        assert!(v.site.contains("cut block"), "{v:?}");
        for bad in [f64::NAN, -1.0, f64::INFINITY] {
            let v = Domain::step(&mut a, Time::ZERO, Time::from_si(bad), &mut bus)
                .expect_err("a step that is not one");
            // The step's own refusal, not the limit's or the solid's, which both say "step" too.
            assert!(v.quantity.contains("finite and zero or more"), "{v:?}");
            assert!(v.before.to_bits() == v.after.to_bits(), "{v:?}");
        }
        let mut heated = Exchange::new();
        heated.publish(HEAT, 1.0);
        let v = Domain::step(&mut a, Time::ZERO, dt, &mut heated).expect_err("heat on the bus");
        assert!(v.quantity.contains("nowhere to put"), "{v:?}");
        assert_eq!(heated.peek(HEAT), 1.0, "left on the bus");
        let mut poisoned = Exchange::new();
        poisoned.publish(HEAT, f64::NAN);
        let v = Domain::step(&mut a, Time::ZERO, dt, &mut poisoned).expect_err("NaN heat");
        assert!(v.quantity.contains("finite"), "{v:?}");
        assert_eq!(state(&a), before, "nothing moved by a refusal");

        // Back to a checkpoint, the books with it, as many times as asked.
        a.checkpoint();
        let (kelvin, books) = (a.kelvin.clone(), (a.lost, a.supplied));
        for _ in 0..2 {
            Domain::step(&mut a, Time::ZERO, dt, &mut bus).expect("a step");
            assert_ne!(a.kelvin, kelvin);
            a.restore();
            assert_eq!((&a.kelvin, (a.lost, a.supplied)), (&kelvin, books));
        }
    }
}
