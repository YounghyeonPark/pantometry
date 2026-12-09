//! Large deformation at one material point: the compressible neo-Hookean solid.
//!
//! # Why small strain stops being enough
//!
//! The rest of this crate reads strain as `ε = ½(∇u + ∇uᵀ)`, which is the first-order part of the
//! stretch and nothing more. For a body that **turns** that is not a small error but a wrong one: a
//! rigid rotation by 90° about `z` has `∇u` with `−1` on the `x` and `y` diagonal, so the linear
//! strain reads a 100% compression in two directions of a body that has not been strained at all.
//! The measure that is right at any rotation is the deformation gradient `F = I + ∇u` and what
//! survives of it once the rotation is taken out — `C = FᵀF`, the right Cauchy–Green tensor, and
//! `J = det F`, the ratio of volumes.
//!
//! # The material
//!
//! The compressible neo-Hookean solid in the form Bonet & Wood give it (*Nonlinear Continuum
//! Mechanics for Finite Element Analysis*, 2nd ed., §6.4.3), from the same two Lamé constants a
//! linear [`Elastic`] has:
//!
//! ```text
//!   W  =  ½μ (tr C − 3)  −  μ ln J  +  ½λ (ln J)²        stored energy per reference volume
//!   P  =  μ (F − F⁻ᵀ)  +  λ ln J F⁻ᵀ                       first Piola–Kirchhoff, P = ∂W/∂F
//!   σ  =  (μ (B − I)  +  λ ln J I) / J                     Cauchy, B = F Fᵀ
//! ```
//!
//! Chosen over Saint-Venant–Kirchhoff, the other material written from `λ` and `μ`, because that one
//! **gives way in compression**: its nominal stress is `c·a(a² − 1)/2`, so pressed past `1/√3` —
//! about 58% of its length, for a free bar, a held one or an equal squeeze alike — a Saint-Venant
//! bar needs *less* force to press further. A free bar pressed harder than its peak, `E/(3√3)` or
//! about a fifth of its modulus, has no equilibrium at all, and since its energy stays finite as
//! `J → 0` it can be pressed flat and through. The neo-Hookean energy goes to infinity as `J → 0`,
//! so no load can turn a body inside out.
//!
//! # What is exact, and what it is checked against
//!
//! Every case where `F` is uniform has a closed form, and each is a test:
//!
//! ```text
//!   rigid rotation   F = R             σ = 0, W = 0                  at any angle
//!   uniaxial strain  F = diag(a,1,1)   σxx = (μ(a²−1) + λ ln a)/a    σyy = σzz = λ ln a / a
//!   equal stretch    F = a I           σ = (μ(a²−1) + 3λ ln a)/a³ I
//!   simple shear     F = I + γ x⊗y     σxy = μγ,  σxx = μγ²,  σyy = σzz = 0
//! ```
//!
//! The last one's `σxx` is the **Poynting effect** — a block sheared sideways pushes on its own
//! faces — which no linear material has. Beyond the closed forms: as `F → I` the stress is the
//! linear [`Elastic`] one with an error of second order in the strain, and `σ(RF) = R σ(F) Rᵀ`
//! for any rotation `R`, which is what makes it a material and not a description of one frame.

use glam::DMat3;
use pantometry_core::math;
use pantometry_units::Pressure;

use crate::{Elastic, Stress};

/// The compressible **neo-Hookean** solid: an elastic material that stays right at any rotation
/// and any stretch a body can survive.
///
/// Built from a linear [`Elastic`] and reduces to it: at small strain the stress is the one
/// `λ tr(ε) I + 2μ ε` gives, with the same Young's modulus and Poisson ratio. Every method takes
/// the deformation gradient `F = ∂x/∂X` — where a material point went, differentiated by where it
/// started — and refuses an `F` with `det F ≤ 0` or anything not finite: such an `F` turns a piece
/// of material inside out or is not a deformation, and the energy has no value there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NeoHookean {
    lambda: f64,
    mu: f64,
}

impl NeoHookean {
    /// The neo-Hookean solid with this material's Lamé constants.
    pub fn new(material: Elastic) -> NeoHookean {
        let (lambda, mu) = material.lame();
        NeoHookean { lambda, mu }
    }

    /// The stored energy per **reference** volume, `W = ½μ(tr C − 3) − μ ln J + ½λ(ln J)²`, in
    /// joules per cubic metre. `None` where `F` is not a deformation.
    pub fn energy(&self, f: DMat3) -> Option<Pressure> {
        let j = volume_ratio(f)?;
        let ln_j = math::ln(j);
        let trace_c =
            f.x_axis.length_squared() + f.y_axis.length_squared() + f.z_axis.length_squared();
        let w = 0.5 * self.mu * (trace_c - 3.0) - self.mu * ln_j + 0.5 * self.lambda * ln_j * ln_j;
        Some(Pressure::from_si(w))
    }

    /// The **first Piola–Kirchhoff** stress `P = μ(F − F⁻ᵀ) + λ ln J F⁻ᵀ`, in pascals: force in
    /// the deformed body per unit of **reference** area. Not symmetric, which is why it is a matrix
    /// rather than a [`Stress`]; `P N dA` is the force on a face whose normal was `N` before it
    /// moved. `None` where `F` is not a deformation.
    pub fn first_piola(&self, f: DMat3) -> Option<DMat3> {
        let j = volume_ratio(f)?;
        let f_inv_t = f.inverse().transpose();
        Some((f - f_inv_t) * self.mu + f_inv_t * (self.lambda * math::ln(j)))
    }

    /// The **Cauchy** stress `σ = (μ(B − I) + λ ln J I) / J`, `B = F Fᵀ`: force per unit of
    /// **deformed** area, tension positive — the stress a gauge on the deformed body would read, and
    /// what [`Stress::von_mises`] is meant to be asked of. `None` where `F` is not a deformation.
    ///
    /// Computed from `B` directly rather than as `P Fᵀ / J`, so that a rigid rotation, where `B = I`
    /// to rounding, reads a stress of rounding and not of a product's cancellation.
    pub fn cauchy(&self, f: DMat3) -> Option<Stress> {
        let j = volume_ratio(f)?;
        let b = f * f.transpose();
        let volumetric = self.lambda * math::ln(j);
        let over_j = 1.0 / j;
        let p = |v: f64| Pressure::from_si(v * over_j);
        Some(Stress {
            xx: p(self.mu * (b.x_axis.x - 1.0) + volumetric),
            yy: p(self.mu * (b.y_axis.y - 1.0) + volumetric),
            zz: p(self.mu * (b.z_axis.z - 1.0) + volumetric),
            yz: p(self.mu * b.z_axis.y),
            zx: p(self.mu * b.x_axis.z),
            xy: p(self.mu * b.y_axis.x),
        })
    }
}

/// `J = det F` where `F` is a deformation: every entry finite, `J > 0`, and `J` itself finite —
/// entries of `10¹¹⁰` are finite and their determinant is not. Written so a NaN anywhere fails it —
/// `J > 0` is false for NaN.
fn volume_ratio(f: DMat3) -> Option<f64> {
    let j = f.determinant();
    if f.is_finite() && j > 0.0 && j.is_finite() {
        Some(j)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use glam::DVec3;
    use pantometry_units::Density;

    /// A material with `λ ≠ μ` by a factor that is not small, so a `λ` read where `μ` belongs
    /// changes every answer below by more than its tolerance.
    fn material() -> Elastic {
        Elastic::new(Pressure::from_si(2.0e8), 0.3, Density::from_si(1100.0)).unwrap()
    }

    fn components(s: Stress) -> [f64; 6] {
        [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy].map(|p| p.to_si())
    }

    fn close(got: f64, want: f64, scale: f64, eps_count: f64, what: &str) {
        let gap = (got - want).abs();
        assert!(
            gap <= eps_count * f64::EPSILON * scale,
            "{what}: got {got:.17e}, want {want:.17e}, gap {gap:.3e} against {:.3e}",
            eps_count * f64::EPSILON * scale
        );
    }

    /// **A rigid rotation stores nothing and stresses nothing, at any angle** — the property small
    /// strain does not have, and the reason this type exists. The same `F` read as a linear strain
    /// is asserted to give a large stress, so the test can tell the two apart.
    #[test]
    fn a_rigid_rotation_is_not_a_strain() {
        let nh = NeoHookean::new(material());
        let (lambda, mu) = material().lame();
        for (axis, angle) in [
            (DVec3::Z, 0.5 * std::f64::consts::PI),
            (DVec3::X, 1.0),
            (DVec3::new(1.0, -2.0, 0.5).normalize(), 2.9),
            (DVec3::new(0.3, 0.4, -1.0).normalize(), std::f64::consts::PI),
        ] {
            let r = DMat3::from_axis_angle(axis, angle);
            // `R Rᵀ − I` and `det R − 1` are rounding: a few ulps each. The stress is `μ` times the
            // first and `λ` times the second, over `J ≈ 1`.
            let scale = 2.0 * mu + 3.0 * lambda;
            for c in components(nh.cauchy(r).unwrap()) {
                close(c, 0.0, scale, 8.0, "rotated stress");
            }
            close(
                nh.energy(r).unwrap().to_si(),
                0.0,
                scale,
                8.0,
                "rotated energy",
            );
            // The linear strain of the same `F`: `sym(R − I)`. At these angles it is O(1), and so
            // is the stress it implies — 10⁷ times the bound above.
            let e = 0.5 * ((r - DMat3::IDENTITY) + (r - DMat3::IDENTITY).transpose());
            let tr = e.x_axis.x + e.y_axis.y + e.z_axis.z;
            let linear = (lambda * tr + 2.0 * mu * e.x_axis.x).abs();
            assert!(
                linear > 1.0e-2 * mu,
                "the linear stress must notice the rotation: {linear:e}"
            );
        }
    }

    /// **Uniaxial strain, `F = diag(a, 1, 1)`**, a bar held at its sides: the closed form for the
    /// pulled and the held directions, stretched and pressed, and the energy beside them.
    #[test]
    fn uniaxial_strain_is_its_closed_form() {
        let nh = NeoHookean::new(material());
        let (lambda, mu) = material().lame();
        for a in [0.4, 0.8, 1.0, 1.25, 2.0, 3.5] {
            let f = DMat3::from_diagonal(DVec3::new(a, 1.0, 1.0));
            let ln_a: f64 = a.ln();
            let s = components(nh.cauchy(f).unwrap());
            // A handful of operations each side, each rounding by half an ulp of a value no
            // larger than the scale.
            let scale = (mu * (a * a + 1.0) + lambda * ln_a.abs()) / a;
            close(
                s[0],
                (mu * (a * a - 1.0) + lambda * ln_a) / a,
                scale,
                8.0,
                "σxx",
            );
            close(s[1], lambda * ln_a / a, scale, 8.0, "σyy");
            close(s[2], lambda * ln_a / a, scale, 8.0, "σzz");
            for (i, c) in s[3..].iter().enumerate() {
                assert_eq!(*c, 0.0, "shear {i} at a = {a}");
            }
            let w = 0.5 * mu * (a * a - 1.0) - mu * ln_a + 0.5 * lambda * ln_a * ln_a;
            close(
                nh.energy(f).unwrap().to_si(),
                w,
                mu * (a * a + 1.0) + lambda * ln_a * ln_a + mu * ln_a.abs(),
                8.0,
                "W",
            );
        }
    }

    /// **Equal stretch, `F = a I`**: a pure change of size, so the stress is a pressure and its
    /// magnitude is the closed form — positive tension stretched, negative pressed.
    #[test]
    fn an_equal_stretch_is_a_pressure_of_the_closed_form() {
        let nh = NeoHookean::new(material());
        let (lambda, mu) = material().lame();
        for a in [0.5, 0.9, 1.1, 1.7] {
            let s = components(nh.cauchy(DMat3::from_diagonal(DVec3::splat(a))).unwrap());
            let ln_a: f64 = a.ln();
            let want = (mu * (a * a - 1.0) + 3.0 * lambda * ln_a) / (a * a * a);
            let scale = (mu * (a * a + 1.0) + 3.0 * lambda * ln_a.abs()) / (a * a * a);
            for (i, c) in s[..3].iter().enumerate() {
                close(*c, want, scale, 8.0, &format!("normal {i} at a = {a}"));
            }
            assert!(
                if a > 1.0 { want > 0.0 } else { want < 0.0 },
                "sign at a = {a}"
            );
            for c in &s[3..] {
                assert_eq!(*c, 0.0);
            }
        }
    }

    /// **Simple shear, `F = I + γ x⊗y`**: `J = 1`, so the shear is `μγ` exactly as in the linear
    /// material, and the block also pushes on its `x` faces with `μγ²` — the Poynting effect. A
    /// linear material has `σxx = 0` here at any `γ`.
    #[test]
    fn simple_shear_has_the_poynting_stress() {
        let nh = NeoHookean::new(material());
        let (_, mu) = material().lame();
        for gamma in [0.01, 0.3, 1.0, -2.0] {
            // `F` maps `y` onto `y + γx`: the `y` column holds `(γ, 1, 0)`.
            let f = DMat3::from_cols(DVec3::X, DVec3::new(gamma, 1.0, 0.0), DVec3::Z);
            let s = components(nh.cauchy(f).unwrap());
            let scale = mu * (1.0 + gamma * gamma);
            close(s[5], mu * gamma, scale, 8.0, "σxy");
            close(
                s[0],
                mu * gamma * gamma,
                scale,
                8.0,
                "σxx, the Poynting stress",
            );
            close(s[1], 0.0, scale, 8.0, "σyy");
            close(s[2], 0.0, scale, 8.0, "σzz");
            assert_eq!(s[3], 0.0);
            assert_eq!(s[4], 0.0);
        }
    }

    /// **Small strain is the linear material, to second order.** For `F = I + hG` the gap to
    /// `λ tr(ε) I + 2μ ε` is `O(h²)`: halving `h` quarters it, measured over four halvings with a
    /// general `G` — stretch, shear and rotation together.
    #[test]
    fn small_strain_is_the_linear_material_to_second_order() {
        let nh = NeoHookean::new(material());
        let (lambda, mu) = material().lame();
        let g = DMat3::from_cols(
            DVec3::new(0.7, -0.2, 0.4),
            DVec3::new(0.5, -0.3, 0.1),
            DVec3::new(-0.6, 0.2, 0.9),
        );
        let gap = |h: f64| {
            let f = DMat3::IDENTITY + g * h;
            let e = (g + g.transpose()) * (0.5 * h);
            let tr = e.x_axis.x + e.y_axis.y + e.z_axis.z;
            let linear = [
                lambda * tr + 2.0 * mu * e.x_axis.x,
                lambda * tr + 2.0 * mu * e.y_axis.y,
                lambda * tr + 2.0 * mu * e.z_axis.z,
                2.0 * mu * e.z_axis.y,
                2.0 * mu * e.x_axis.z,
                2.0 * mu * e.y_axis.x,
            ];
            let s = components(nh.cauchy(f).unwrap());
            s.iter()
                .zip(linear)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max)
        };
        let mut previous = gap(1.0e-2);
        // Relative to the stress itself, `(2μ + 3λ)h`, the gap must be small: it is `O(h)` of it.
        assert!(
            previous < 0.05 * (2.0 * mu + 3.0 * lambda) * 1.0e-2,
            "gap at h = 1e-2: {previous:e}"
        );
        for k in 1..=4 {
            let h = 1.0e-2 / f64::from(1u32 << k);
            let now = gap(h);
            let ratio = previous / now;
            assert!(
                (ratio - 4.0).abs() < 0.1,
                "halving h to {h:e} divided the gap by {ratio}"
            );
            previous = now;
        }
    }

    /// **`σ(RF) = R σ(F) Rᵀ`**: a turned body carries the turned stress. Checked at an `F` with
    /// stretch, shear and a change of volume, under a rotation about a general axis.
    #[test]
    fn the_stress_turns_with_the_body() {
        let nh = NeoHookean::new(material());
        let f = DMat3::from_cols(
            DVec3::new(1.3, 0.2, -0.1),
            DVec3::new(0.4, 0.8, 0.3),
            DVec3::new(-0.2, 0.1, 1.1),
        );
        let r = DMat3::from_axis_angle(DVec3::new(2.0, -1.0, 3.0).normalize(), 0.8);
        let matrix = |s: Stress| {
            let c = components(s);
            DMat3::from_cols(
                DVec3::new(c[0], c[5], c[4]),
                DVec3::new(c[5], c[1], c[3]),
                DVec3::new(c[4], c[3], c[2]),
            )
        };
        let turned = matrix(nh.cauchy(r * f).unwrap());
        let want = r * matrix(nh.cauchy(f).unwrap()) * r.transpose();
        let scale = want
            .to_cols_array()
            .iter()
            .fold(0.0f64, |m, v| m.max(v.abs()));
        for (a, b) in turned.to_cols_array().iter().zip(want.to_cols_array()) {
            close(*a, b, scale, 64.0, "turned stress");
        }
        // The energy does not turn at all.
        let (w, wr) = (
            nh.energy(f).unwrap().to_si(),
            nh.energy(r * f).unwrap().to_si(),
        );
        // Rounding lives on the terms `W` is a sum of, not on `W`: `½μ tr C` is four times it here.
        let (lambda, mu) = material().lame();
        let ln_j = f.determinant().ln();
        let trace_c =
            f.x_axis.length_squared() + f.y_axis.length_squared() + f.z_axis.length_squared();
        let terms = 0.5 * mu * trace_c + mu * ln_j.abs() + 0.5 * lambda * ln_j * ln_j;
        close(wr, w, terms, 16.0, "turned energy");
    }

    /// **`P` is the derivative of `W`**, which is what makes a body built from it conserve energy.
    /// Checked entry by entry: a central difference of `W` in each of the nine entries of `F`, at
    /// `δ` and `δ/2`, extrapolated as `(4 D(δ/2) − D(δ)) / 3` so the `δ²` term cancels and what
    /// is left is `δ⁴` and rounding. Per entry, because the plain difference's worst gap is
    /// dominated by one entry's truncation, and an error in any other entry hid under it: `P` off
    /// by 0.1 Pa in its `xx` entry passed a version of this test that took the worst gap.
    #[test]
    fn the_first_piola_stress_is_the_derivative_of_the_energy() {
        let nh = NeoHookean::new(material());
        let f = DMat3::from_cols(
            DVec3::new(1.2, -0.3, 0.1),
            DVec3::new(0.2, 0.9, -0.2),
            DVec3::new(0.1, 0.4, 1.3),
        );
        let p = nh.first_piola(f).unwrap().to_cols_array();
        let w = |c: [f64; 9]| nh.energy(DMat3::from_cols_array(&c)).unwrap().to_si();
        let central = |i: usize, delta: f64| {
            let mut up = f.to_cols_array();
            let mut down = up;
            up[i] += delta;
            down[i] -= delta;
            (w(up) - w(down)) / (2.0 * delta)
        };
        // What is left is rounding: each `W` carries a few ulps of the terms it is a sum of, and
        // the difference divides that by `δ`. The `δ⁴` term is about `δ²` times the plain gap,
        // 6e-5 of 61.6 Pa, below that.
        let (lambda, mu) = material().lame();
        let ln_j = f.determinant().ln();
        let trace_c =
            f.x_axis.length_squared() + f.y_axis.length_squared() + f.z_axis.length_squared();
        let terms = 0.5 * mu * trace_c + mu * ln_j.abs() + 0.5 * lambda * ln_j * ln_j;
        let delta = 1.0e-3;
        let bound = 8.0 * f64::EPSILON * terms / delta;
        let (mut plain, mut extrapolated) = (0.0f64, 0.0f64);
        for (i, p_i) in p.iter().enumerate() {
            let (coarse, fine) = (central(i, delta), central(i, 0.5 * delta));
            plain = plain.max((coarse - p_i).abs());
            let gap = ((4.0 * fine - coarse) / 3.0 - p_i).abs();
            extrapolated = extrapolated.max(gap);
            assert!(
                gap <= bound,
                "entry {i}: {gap:.3e} Pa against {bound:.3e} Pa"
            );
        }
        println!(
            "worst over nine entries: plain {plain:.4e} Pa, extrapolated {extrapolated:.4e} Pa, \
             bound {bound:.4e} Pa"
        );
        // The plain difference's own error must be far above the bound, or the extrapolation
        // was not needed and is not what passed.
        assert!(
            plain > 1.0e3 * bound,
            "plain gap {plain:e} against {bound:e}"
        );
    }

    /// **`P` and `σ` are the same stress**: `σ = P Fᵀ / J`, at a general `F`.
    #[test]
    fn the_two_stresses_agree() {
        let nh = NeoHookean::new(material());
        let f = DMat3::from_cols(
            DVec3::new(0.7, 0.3, 0.2),
            DVec3::new(-0.1, 1.4, 0.2),
            DVec3::new(0.3, -0.2, 0.9),
        );
        let p = nh.first_piola(f).unwrap();
        let from_p = p * f.transpose() * (1.0 / f.determinant());
        let s = components(nh.cauchy(f).unwrap());
        let want = [
            from_p.x_axis.x,
            from_p.y_axis.y,
            from_p.z_axis.z,
            from_p.z_axis.y,
            from_p.x_axis.z,
            from_p.y_axis.x,
        ];
        let scale = want.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        for (a, b) in s.iter().zip(want) {
            close(*a, b, scale, 16.0, "σ against P Fᵀ / J");
        }
    }

    /// **An `F` that is not a deformation is refused by every method**: turned inside out,
    /// flattened to nothing, or carrying a NaN or an infinity.
    #[test]
    fn an_impossible_deformation_is_refused() {
        let nh = NeoHookean::new(material());
        let mut bad = vec![
            DMat3::from_diagonal(DVec3::new(-1.0, 1.0, 1.0)),
            DMat3::from_diagonal(DVec3::new(1.0, 0.0, 1.0)),
            DMat3::ZERO,
            // Every entry finite and `J` positive — but `J = 10³³⁰` is not a number `f64` holds,
            // and `ln J` of an infinity made every stress a NaN rather than a refusal.
            DMat3::from_diagonal(DVec3::splat(1.0e110)),
        ];
        for i in 0..9 {
            for v in [f64::NAN, f64::INFINITY] {
                let mut c = DMat3::IDENTITY.to_cols_array();
                c[i] = v;
                bad.push(DMat3::from_cols_array(&c));
            }
        }
        for f in bad {
            assert!(nh.energy(f).is_none(), "energy of {f}");
            assert!(nh.first_piola(f).is_none(), "P of {f}");
            assert!(nh.cauchy(f).is_none(), "σ of {f}");
        }
    }
}
