//! A cut handed to the conduction that runs on it: `pantometry-shape`'s [`CutCells`] as
//! `pantometry-thermal`'s [`CutGeometry`].
//!
//! Here because it has to be, as [`candidate`](crate::candidate) is: the cut is geometry and the
//! solver is a domain, neither may depend on the other, and a scene that builds a solid from a
//! designed part needs both. It was a function in one test file until something outside a test
//! needed it, and two copies of a handover are two places for an axis to be read in a different
//! order.
//!
//! ```
//! use pantometry::cut::geometry;
//! use pantometry::prelude::*;
//! use pantometry::shape::{CutCells, Primitive};
//! use pantometry::thermal::{CutSolid, Wall};
//!
//! // A ball 3 mm across on a 1 mm grid, its whole surface one film.
//! let ball = Primitive::sphere(Length::mm(1.5)).unwrap().mesh(48).unwrap();
//! let corner = LengthVec::m(-0.002, -0.002, -0.002);
//! let cut = CutCells::onto(&ball, corner, (4, 4, 4), Length::mm(1.0)).unwrap();
//! let film = Wall::Film {
//!     ambient: Temperature::celsius(20.0),
//!     w_per_m2_k: 50.0,
//!     emissivity: 0.0,
//! };
//! let solid = CutSolid::new(
//!     &geometry(&cut).unwrap(),
//!     &Substance::aluminium_6061(),
//!     &[film],
//!     Temperature::celsius(60.0),
//! )
//! .unwrap();
//! assert!(solid.nodes() > 0);
//! ```

use crate::shape::{Axis, CutCells};
use crate::thermal::{CutGeometry, WallPiece};
use crate::units::LengthVec;

/// `cut` as a geometry: every array as [`CutCells`] gives it, in the grid's order, each piece of
/// surface a wall carrying the label its triangles were given.
///
/// A wall's point is the cut's `surface`, the point on the surface along its cell's normal, and
/// not the centroid of its pieces, which on a curve is inside the solid: see
/// `pantometry_thermal::cut`. A cell holding nothing has no solid centre, and is given the
/// origin, which [`CutGeometry::new`] does not read there.
///
/// Refuses what [`CutGeometry::new`] refuses. A cut [`CutCells`] made has already been held to
/// the same bounds, so a refusal here is two crates disagreeing about one, and is reported
/// rather than unwrapped.
pub fn geometry(cut: &CutCells) -> Result<CutGeometry, String> {
    geometry_relabelled(cut, |_, label| label)
}

/// [`geometry`], each piece of surface labelled by `relabel` from its cell and the label its
/// triangles were given.
///
/// **A label belongs to a piece, not to a triangle**, and this is where a piece can have one of
/// its own. A cut keeps each triangle's label, and STL triangles are as large as the faces they
/// tile: scene 29's bracket has its whole underside in five, and the pad it is bolted down by,
/// 12 by 8 mm, lies across two of them and fills neither. Its pieces are clipped to their cells, so a patch stated in cells,
/// as a scene states one, is exact on them and cannot be on the triangle.
pub fn geometry_relabelled(
    cut: &CutCells,
    relabel: impl Fn((usize, usize, usize), usize) -> usize,
) -> Result<CutGeometry, String> {
    let (nx, ny, nz) = cut.counts();
    let n = [nx, ny, nz];
    let mut fraction = Vec::with_capacity(nx * ny * nz);
    let mut solid = Vec::with_capacity(nx * ny * nz);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                fraction.push(cut.fraction(i, j, k));
                solid.push(
                    cut.solid_centroid(i, j, k)
                        .unwrap_or(LengthVec::m(0.0, 0.0, 0.0)),
                );
            }
        }
    }
    let aperture = [Axis::X, Axis::Y, Axis::Z].map(|axis| {
        let mut m = n;
        m[axis as usize] += 1;
        let mut faces = Vec::with_capacity(m[0] * m[1] * m[2]);
        for k in 0..m[2] {
            for j in 0..m[1] {
                for i in 0..m[0] {
                    faces.push(cut.aperture(axis, i, j, k));
                }
            }
        }
        faces
    });
    let walls = cut
        .walls()
        .map(|(cell, label, w)| WallPiece {
            cell,
            label: relabel(cell, label),
            area: w.area,
            normal: w.normal,
            point: w.surface,
        })
        .collect();
    CutGeometry::new(
        cut.counts(),
        cut.cell(),
        cut.origin(),
        fraction,
        aperture,
        solid,
        walls,
    )
}
