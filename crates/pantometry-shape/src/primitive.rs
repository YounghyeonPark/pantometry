//! A box, a cylinder or a sphere, placed and turned: a shape stated by its dimensions rather than
//! read from a file.

use crate::mesh::{Mesh, Triangle};
use crate::turn::Turn;
use glam::DVec3;
use pantometry_core::math::sin_cos_turns;
use pantometry_units::{Area, Length, LengthVec, Volume};
use std::f64::consts::PI;

/// Which shape, and its dimensions in its own frame.
///
/// Each is centred on its own origin. A cylinder's axis is its own `z`; [`Primitive::turned`] points
/// it anywhere.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Form {
    /// A rectangular box with these edge lengths along its own `x`, `y` and `z`.
    Cuboid {
        /// Edge lengths.
        size: LengthVec,
    },
    /// A solid circular cylinder along its own `z`, with flat ends.
    Cylinder {
        /// The radius.
        radius: Length,
        /// End to end.
        length: Length,
    },
    /// A solid ball.
    Sphere {
        /// The radius.
        radius: Length,
    },
}

/// A [`Form`] placed: its centre somewhere and its axes turned.
///
/// # Same cells on every platform, and a right angle is exact
///
/// Whether a point is inside is decided by `+ − ×` alone, and the turn's sine and cosine come from
/// [`sin_cos_turns`](pantometry_core::math::sin_cos_turns), the kernel's own, so the cells a
/// primitive fills are the same bits on every platform and in WebAssembly. That is why this crate
/// depends on `pantometry-core`: with the platform's `sin` the same shape could fill a different
/// cell on another machine, and a caller handed a matrix to build would reach for exactly that.
///
/// The angle goes in as `degrees / 360` turns, and the kernel reduces turns without rounding, so a
/// quarter turn has a sine of exactly one and a cosine of exactly zero: a cuboid turned 90° fills
/// precisely the cells of the cuboid with two edges swapped. Radians would leave the cosine at
/// `6e-17` and a face lying on a row of cell centres free to fall either way.
///
/// # Inside is strict
///
/// A point exactly on the surface is outside, as it is for a mesh in [`Voxels`](crate::Voxels): a
/// cell centre on a face belongs to neither side's count until the shape covers it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Primitive {
    form: Form,
    centre: DVec3,
    /// The shape's own `x`, `y` and `z` axes, in the world. Orthonormal, as a turn leaves them.
    axes: [DVec3; 3],
}

fn positive(what: &str, value: f64) -> Result<f64, String> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(format!("{what} must be finite and positive, is {value} m"))
    }
}

impl Primitive {
    /// Unturned at the origin, once its volume and area are numbers a double holds. Each dimension
    /// being finite and positive is not enough: a ball of radius `1e-120` m has a volume that
    /// underflows to zero, and a voxel count divided by it is `NaN` in
    /// [`Loss::volume_error`](crate::Loss::volume_error) with nothing to say so; a cylinder of radius
    /// `1e200` m overflows the other way.
    fn unturned(what: &str, form: Form) -> Result<Primitive, String> {
        let shape = Primitive {
            form,
            centre: DVec3::ZERO,
            axes: [DVec3::X, DVec3::Y, DVec3::Z],
        };
        let (volume, area) = (shape.volume().to_si(), shape.area().to_si());
        if !(volume.is_finite() && volume > 0.0 && area.is_finite() && area > 0.0) {
            return Err(format!(
                "{what} of these dimensions has a volume of {volume:e} m³ and an area of \
                 {area:e} m² in a double, which no measure of it can be divided by"
            ));
        }
        Ok(shape)
    }

    /// A box of these edge lengths, centred on the origin, unturned. Refuses an edge that is not
    /// finite and positive, naming it, and a box whose volume a double cannot hold.
    pub fn cuboid(size: LengthVec) -> Result<Primitive, String> {
        let s = size.to_si();
        positive("a cuboid's edge along x", s.x)?;
        positive("a cuboid's edge along y", s.y)?;
        positive("a cuboid's edge along z", s.z)?;
        Primitive::unturned("a cuboid", Form::Cuboid { size })
    }

    /// A cylinder along `z`, centred on the origin. Refuses a radius or a length that is not finite
    /// and positive, naming it, and a cylinder whose volume a double cannot hold.
    pub fn cylinder(radius: Length, length: Length) -> Result<Primitive, String> {
        positive("a cylinder's radius", radius.to_si())?;
        positive("a cylinder's length", length.to_si())?;
        Primitive::unturned("a cylinder", Form::Cylinder { radius, length })
    }

    /// A ball centred on the origin. Refuses a radius that is not finite and positive, and a ball
    /// whose volume a double cannot hold.
    pub fn sphere(radius: Length) -> Result<Primitive, String> {
        positive("a sphere's radius", radius.to_si())?;
        Primitive::unturned("a sphere", Form::Sphere { radius })
    }

    /// The same shape with its centre at `centre`. Refuses a centre that is not a number.
    pub fn at(self, centre: LengthVec) -> Result<Primitive, String> {
        let c = centre.to_si();
        if !c.is_finite() {
            return Err(format!("a shape's centre must be finite, is {c:?} m"));
        }
        Ok(Primitive { centre: c, ..self })
    }

    /// The same shape turned `degrees` about `axis` through its centre, right-handed, after any
    /// turn it already had.
    ///
    /// Refuses an axis of zero length or one that is not a number, and an angle that is not a
    /// number. See the [type](Primitive) for why a right angle comes out exact.
    pub fn turned(self, axis: DVec3, degrees: f64) -> Result<Primitive, String> {
        // The same turn a mesh takes, so a box from a file and a box stated here turn alike.
        let turn = Turn::new(axis, degrees)?;
        Ok(Primitive {
            axes: [
                turn.apply(self.axes[0]),
                turn.apply(self.axes[1]),
                turn.apply(self.axes[2]),
            ],
            ..self
        })
    }

    /// Which shape and its dimensions.
    pub fn form(&self) -> Form {
        self.form
    }

    /// Where its centre is.
    pub fn centre(&self) -> LengthVec {
        LengthVec::from_si(self.centre)
    }

    /// Its own `x`, `y` and `z` axes in the world, unit length. A cylinder's axis is the third.
    pub fn axes(&self) -> [DVec3; 3] {
        self.axes
    }

    /// Whether `point` is strictly inside.
    pub fn contains(&self, point: LengthVec) -> bool {
        self.contains_si(point.to_si())
    }

    pub(crate) fn contains_si(&self, p: DVec3) -> bool {
        let d = p - self.centre;
        let x = self.axes[0].dot(d);
        let y = self.axes[1].dot(d);
        let z = self.axes[2].dot(d);
        match self.form {
            Form::Cuboid { size } => {
                let s = size.to_si();
                x.abs() < 0.5 * s.x && y.abs() < 0.5 * s.y && z.abs() < 0.5 * s.z
            }
            Form::Cylinder { radius, length } => {
                let r = radius.to_si();
                x * x + y * y < r * r && z.abs() < 0.5 * length.to_si()
            }
            Form::Sphere { radius } => {
                let r = radius.to_si();
                x * x + y * y + z * z < r * r
            }
        }
    }

    /// The exact volume: `abc`, `πr²L`, `4πr³/3`.
    pub fn volume(&self) -> Volume {
        Volume::from_si(match self.form {
            Form::Cuboid { size } => {
                let s = size.to_si();
                s.x * s.y * s.z
            }
            Form::Cylinder { radius, length } => {
                let r = radius.to_si();
                PI * r * r * length.to_si()
            }
            Form::Sphere { radius } => {
                let r = radius.to_si();
                4.0 / 3.0 * PI * r * r * r
            }
        })
    }

    /// The exact surface area: `2(ab + bc + ca)`, `2πr² + 2πrL`, `4πr²`.
    pub fn area(&self) -> Area {
        Area::from_si(match self.form {
            Form::Cuboid { size } => {
                let s = size.to_si();
                2.0 * (s.x * s.y + s.y * s.z + s.z * s.x)
            }
            Form::Cylinder { radius, length } => {
                let r = radius.to_si();
                2.0 * PI * r * r + 2.0 * PI * r * length.to_si()
            }
            Form::Sphere { radius } => {
                let r = radius.to_si();
                4.0 * PI * r * r
            }
        })
    }

    /// Its surface as a closed [`Mesh`], wound outward: a cylinder as a prism on a regular polygon of
    /// `around` sides, a ball as `around / 2` bands of `around` segments closed by a fan at each pole,
    /// and a cuboid as its twelve triangles whatever `around` says.
    ///
    /// **Every vertex is on the true surface, to rounding, so the mesh is inside it** and short of
    /// it by a closed form. A cylinder's polygon holds `P = N sin(2π/N) / 2π` of the circle, `N`
    /// the sides around: a loss of `(2π/N)²/6` to leading order, `1.0e-4` at 256. A ball's mesh
    /// holds `P · (1 + cos(π/R)) / 2` of the ball, `R = ⌊N/2⌋` its bands — the tetrahedra from
    /// its centre summed band by band. A cuboid loses nothing.
    ///
    /// **The same bits on every platform**: each vertex's sine and cosine are the kernel's
    /// [`sin_cos_turns`](pantometry_core::math::sin_cos_turns) of a whole fraction of a turn, so
    /// [`CutCells`](crate::CutCells) of a primitive are the same everywhere. Each ring is indexed and
    /// wrapped rather than computed again at a full turn, so the seam closes on one vertex, and each
    /// pole is one vertex, so [`Mesh::is_closed`] holds.
    ///
    /// Refuses fewer than three sides, or for a ball fewer than four, and a mesh of more than 2²⁴
    /// triangles: a ball's count grows as the square of its sides, and `2²⁰` around would ask for
    /// a trillion.
    pub fn mesh(&self, around: usize) -> Result<Mesh, String> {
        let (what, least, count) = match self.form {
            Form::Cuboid { .. } => ("cuboid", 3, Some(12)),
            Form::Cylinder { .. } => ("cylinder", 3, around.checked_mul(4)),
            Form::Sphere { .. } => (
                "sphere",
                4,
                (around / 2)
                    .checked_sub(1)
                    .and_then(|r| r.checked_mul(around))
                    .and_then(|t| t.checked_mul(2)),
            ),
        };
        if around < least {
            return Err(format!(
                "a {what} needs at least {least} sides around, was given {around}"
            ));
        }
        match count {
            Some(c) if c <= 1 << 24 => {}
            _ => {
                return Err(format!(
                    "a {what} of {around} sides around is more than 16777216 triangles"
                ))
            }
        }
        let [ex, ey, ez] = self.axes;
        let c = self.centre;
        // A point in the shape's own frame, in the world's — one expression, so a vertex two
        // triangles share comes out as one set of bits.
        let at = |u: f64, v: f64, w: f64| c + ex * u + ey * v + ez * w;
        let mut out: Vec<Triangle> = Vec::new();
        let tri = |out: &mut Vec<Triangle>, a: DVec3, b: DVec3, c: DVec3| {
            out.push(Triangle { a, b, c });
        };
        let quad = |out: &mut Vec<Triangle>, a: DVec3, b: DVec3, c: DVec3, d: DVec3| {
            out.push(Triangle { a, b, c });
            out.push(Triangle { a, b: c, c: d });
        };
        let ring = |k: usize| {
            let (s, c) = sin_cos_turns((k % around) as f64 / around as f64);
            (c, s)
        };
        match self.form {
            Form::Cuboid { size } => {
                let h = size.to_si() * 0.5;
                let p = |sx: f64, sy: f64, sz: f64| at(sx * h.x, sy * h.y, sz * h.z);
                // Each face counter-clockwise seen from outside.
                let faces = [
                    [(1., -1., -1.), (1., 1., -1.), (1., 1., 1.), (1., -1., 1.)],
                    [
                        (-1., -1., -1.),
                        (-1., -1., 1.),
                        (-1., 1., 1.),
                        (-1., 1., -1.),
                    ],
                    [(-1., 1., -1.), (-1., 1., 1.), (1., 1., 1.), (1., 1., -1.)],
                    [
                        (-1., -1., -1.),
                        (1., -1., -1.),
                        (1., -1., 1.),
                        (-1., -1., 1.),
                    ],
                    [(-1., -1., 1.), (1., -1., 1.), (1., 1., 1.), (-1., 1., 1.)],
                    [
                        (-1., -1., -1.),
                        (-1., 1., -1.),
                        (1., 1., -1.),
                        (1., -1., -1.),
                    ],
                ];
                for f in faces {
                    let [a, b, cc, d] = f.map(|(x, y, z)| p(x, y, z));
                    quad(&mut out, a, b, cc, d);
                }
            }
            Form::Cylinder { radius, length } => {
                let (r, h) = (radius.to_si(), length.to_si() * 0.5);
                let (top, bottom) = (at(0.0, 0.0, h), at(0.0, 0.0, -h));
                for k in 0..around {
                    let ((c0, s0), (c1, s1)) = (ring(k), ring(k + 1));
                    let (a0, a1) = (at(r * c0, r * s0, -h), at(r * c1, r * s1, -h));
                    let (b0, b1) = (at(r * c0, r * s0, h), at(r * c1, r * s1, h));
                    quad(&mut out, a0, a1, b1, b0);
                    tri(&mut out, top, b0, b1);
                    tri(&mut out, bottom, a1, a0);
                }
            }
            Form::Sphere { radius } => {
                let r = radius.to_si();
                let rows = around / 2;
                // Half a turn from pole to pole; the kernel's turn of exactly a half is (0, −1),
                // so the bands meet the poles on the axis.
                let band = |m: usize| {
                    let (s, c) = sin_cos_turns(m as f64 / (2 * rows) as f64);
                    (c, s)
                };
                let (north, south) = (at(0.0, 0.0, r), at(0.0, 0.0, -r));
                let point = |m: usize, k: usize| {
                    let ((z, q), (c, s)) = (band(m), ring(k));
                    at(r * q * c, r * q * s, r * z)
                };
                for k in 0..around {
                    tri(&mut out, north, point(1, k), point(1, k + 1));
                    tri(&mut out, south, point(rows - 1, k + 1), point(rows - 1, k));
                    for m in 1..rows - 1 {
                        quad(
                            &mut out,
                            point(m, k),
                            point(m + 1, k),
                            point(m + 1, k + 1),
                            point(m, k + 1),
                        );
                    }
                }
            }
        }
        Ok(Mesh::new(out))
    }

    /// The smallest box along the world's axes that holds it: low corner, high corner.
    ///
    /// Exact for a shape turned only by right angles. Turned otherwise, each half-width carries a
    /// few roundings of a product with a cosine; [`Voxels::onto_primitive`](crate::Voxels::onto_primitive)
    /// allows for that when it asks whether a shape fits.
    pub fn bounds(&self) -> (LengthVec, LengthVec) {
        let half = match self.form {
            Form::Cuboid { size } => {
                let s = size.to_si() * 0.5;
                self.axes[0].abs() * s.x + self.axes[1].abs() * s.y + self.axes[2].abs() * s.z
            }
            Form::Cylinder { radius, length } => {
                // Along each world axis: the ends' reach `|aᵢ| L/2`, and the rim's `r √(1 − aᵢ²)`.
                let (r, h) = (radius.to_si(), 0.5 * length.to_si());
                let a = self.axes[2];
                let rim = |c: f64| r * (1.0 - c * c).max(0.0).sqrt();
                DVec3::new(
                    a.x.abs() * h + rim(a.x),
                    a.y.abs() * h + rim(a.y),
                    a.z.abs() * h + rim(a.z),
                )
            }
            Form::Sphere { radius } => DVec3::splat(radius.to_si()),
        };
        (
            LengthVec::from_si(self.centre - half),
            LengthVec::from_si(self.centre + half),
        )
    }
}
