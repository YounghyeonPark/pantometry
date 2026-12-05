//! What an element carries: the Cauchy stress, and the one scalar of it that says when a metal yields.

use pantometry_units::Pressure;

/// A symmetric stress tensor, six components, **tension positive**.
///
/// The convention every closed form in this crate is written in, and the one a strain gauge reads:
/// a bar pulled along `x` has `xx > 0`, and a body under hydrostatic pressure `p` has
/// `xx = yy = zz = −p`. The off-diagonal three are the tensor's components, not the engineering
/// shear strains' doubled ones — `xy` is `τxy`, the force per area along `y` on a face whose normal
/// is `x`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stress {
    /// Normal stress along `x`.
    pub xx: Pressure,
    /// Normal stress along `y`.
    pub yy: Pressure,
    /// Normal stress along `z`.
    pub zz: Pressure,
    /// Shear on the `y`–`z` pair of faces.
    pub yz: Pressure,
    /// Shear on the `z`–`x` pair of faces.
    pub zx: Pressure,
    /// Shear on the `x`–`y` pair of faces.
    pub xy: Pressure,
}

impl Stress {
    /// The mean normal stress, `(σxx + σyy + σzz) / 3` — **minus** the pressure.
    ///
    /// The part of a stress that changes a body's size and not its shape, and the part a metal does
    /// not yield under: pressed equally from every side it compresses and comes back.
    pub fn mean(&self) -> Pressure {
        Pressure::from_si((self.xx.to_si() + self.yy.to_si() + self.zz.to_si()) / 3.0)
    }

    /// The **von Mises** stress, `√(½[(σxx−σyy)² + (σyy−σzz)² + (σzz−σxx)²] + 3(τyz² + τzx² + τxy²))`.
    ///
    /// The uniaxial stress that would store the same energy of distortion, which is what makes it
    /// comparable with a yield strength measured in a tensile test: a ductile metal yields when this
    /// reaches it, whatever the combination of components that got it there (the J2 criterion). Three
    /// cases fix it, and each is a test:
    ///
    /// ```text
    ///   uniaxial σ          →  |σ|
    ///   pure shear τ        →  √3·|τ|        so a metal yields in shear at σy/√3
    ///   hydrostatic −p      →  0             at any p
    /// ```
    ///
    /// Written from the **differences** of the normal components rather than from the deviator,
    /// because the differences are what it is about: under hydrostatic stress each one is exactly zero,
    /// where subtracting a mean computed with a division by three would leave a rounding residue that
    /// reads as distortion.
    pub fn von_mises(&self) -> Pressure {
        let (xx, yy, zz) = (self.xx.to_si(), self.yy.to_si(), self.zz.to_si());
        let (yz, zx, xy) = (self.yz.to_si(), self.zx.to_si(), self.xy.to_si());
        let normal = (xx - yy) * (xx - yy) + (yy - zz) * (yy - zz) + (zz - xx) * (zz - xx);
        let shear = yz * yz + zx * zx + xy * xy;
        Pressure::from_si((0.5 * normal + 3.0 * shear).sqrt())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stress(c: [f64; 6]) -> Stress {
        let p = Pressure::from_si;
        Stress {
            xx: p(c[0]),
            yy: p(c[1]),
            zz: p(c[2]),
            yz: p(c[3]),
            zx: p(c[4]),
            xy: p(c[5]),
        }
    }

    /// **The three states that define the von Mises stress**, each along every axis or plane it can
    /// lie in, so a component read into the wrong term fails at least one of them.
    #[test]
    fn von_mises_is_the_uniaxial_stress_the_shear_times_root_three_and_nothing_under_pressure() {
        let s = 7.0e7;
        for axis in 0..3 {
            let mut c = [0.0; 6];
            c[axis] = s;
            assert_eq!(stress(c).von_mises().to_si(), s, "uniaxial along {axis}");
            c[axis] = -s;
            assert_eq!(
                stress(c).von_mises().to_si(),
                s,
                "uniaxial compression along {axis}"
            );
        }
        for plane in 3..6 {
            let mut c = [0.0; 6];
            c[plane] = s;
            let v = stress(c).von_mises().to_si();
            assert!(
                (v / (3.0f64.sqrt() * s) - 1.0).abs() <= 2.0 * f64::EPSILON,
                "shear in plane {plane}: {v:.17e}"
            );
        }
        // Pure shear written as principal stresses, `(τ, −τ, 0)`, is the same state as a shear `τ`
        // rotated by 45°, and must give the same answer: that is the invariance the formula claims.
        let rotated = stress([s, -s, 0.0, 0.0, 0.0, 0.0]).von_mises().to_si();
        assert!(
            (rotated / (3.0f64.sqrt() * s) - 1.0).abs() <= 2.0 * f64::EPSILON,
            "principal pure shear: {rotated:.17e}"
        );
        for p in [1.0, 3.3e8, 1.0e15] {
            let h = stress([-p, -p, -p, 0.0, 0.0, 0.0]);
            assert_eq!(h.von_mises().to_si(), 0.0, "hydrostatic {p}");
            assert_eq!(h.mean().to_si(), -p, "the mean of hydrostatic {p}");
        }
        // And adding a hydrostatic part to anything leaves it unchanged, exactly where the shift is
        // representable: the differences cancel it before it is squared.
        let any = stress([3.0e7, -1.0e7, 5.0e7, 2.0e7, -4.0e7, 1.0e7]);
        let shifted = stress([
            3.0e7 - 6.0e7,
            -1.0e7 - 6.0e7,
            5.0e7 - 6.0e7,
            2.0e7,
            -4.0e7,
            1.0e7,
        ]);
        assert_eq!(any.von_mises(), shifted.von_mises());
    }

    /// A NaN component is a NaN stress, not a smaller one.
    #[test]
    fn a_nan_component_is_not_read_as_nothing() {
        for i in 0..6 {
            let mut c = [1.0e6; 6];
            c[i] = f64::NAN;
            assert!(stress(c).von_mises().to_si().is_nan(), "component {i}");
        }
    }
}
