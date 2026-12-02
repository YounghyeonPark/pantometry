//! A box, a cylinder or a sphere, placed and turned: a shape stated by its dimensions rather than
//! read from a file.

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
        let length = axis.length();
        if !(axis.is_finite() && length > 0.0 && length.is_finite()) {
            return Err(format!(
                "a turn's axis must be finite and not zero, is {axis:?}"
            ));
        }
        if !degrees.is_finite() {
            return Err(format!(
                "a turn's angle must be finite, is {degrees} degrees"
            ));
        }
        let k = axis / length;
        let (sin, cos) = sin_cos_turns(degrees / 360.0);
        // Rodrigues: v cos θ + (k × v) sin θ + k (k·v)(1 − cos θ). With k a coordinate axis and θ a
        // right angle every term is a product with 0 or ±1, so a turned axis is exactly another.
        let turn = |v: DVec3| v * cos + k.cross(v) * sin + k * (k.dot(v) * (1.0 - cos));
        Ok(Primitive {
            axes: [turn(self.axes[0]), turn(self.axes[1]), turn(self.axes[2])],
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
