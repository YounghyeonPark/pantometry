//! One turn about an axis, as both a [`Primitive`](crate::Primitive) and a [`Mesh`](crate::Mesh) apply
//! it.
//!
//! In one place so that the two cannot differ by a bit: a box read from an STL and turned, and the
//! same box stated as a primitive and turned, are the same shape, and they lay onto the same cells
//! only if each corner and each axis went through the same arithmetic.

use glam::DVec3;
use pantometry_core::math::sin_cos_turns;

/// A turn of some degrees about a unit axis, right-handed, ready to apply.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Turn {
    k: DVec3,
    sin: f64,
    cos: f64,
}

impl Turn {
    /// `degrees` about `axis`, or why that is no turn: an axis of zero length or one that is not a
    /// number, or an angle that is not a number.
    pub(crate) fn new(axis: DVec3, degrees: f64) -> Result<Turn, String> {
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
        // In turns, through the kernel, so a right angle is exactly (1, 0) on every platform: the
        // platform's `sin` of π/2 in radians leaves a cosine of 6.1e-17.
        let (sin, cos) = sin_cos_turns(degrees / 360.0);
        Ok(Turn {
            k: axis / length,
            sin,
            cos,
        })
    }

    /// `v` turned. Rodrigues: `v cos θ + (k × v) sin θ + k (k·v)(1 − cos θ)`. With `k` a coordinate
    /// axis and θ a right angle every term is a product with 0 or ±1, so a turned axis is exactly
    /// another, and a vertex on whole millimetres stays on them.
    pub(crate) fn apply(&self, v: DVec3) -> DVec3 {
        v * self.cos + self.k.cross(v) * self.sin + self.k * (self.k.dot(v) * (1.0 - self.cos))
    }
}
