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

use glam::{DMat3, DVec3};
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
        self.at(f).map(|point| Pressure::from_si(point.w))
    }

    /// The **first Piola–Kirchhoff** stress `P = μ(F − F⁻ᵀ) + λ ln J F⁻ᵀ`, in pascals: force in
    /// the deformed body per unit of **reference** area. Not symmetric, which is why it is a matrix
    /// rather than a [`Stress`]; `P N dA` is the force on a face whose normal was `N` before it
    /// moved. `None` where `F` is not a deformation.
    pub fn first_piola(&self, f: DMat3) -> Option<DMat3> {
        self.at(f).map(|point| point.p)
    }

    fn at(&self, f: DMat3) -> Option<Point> {
        let h = f - DMat3::IDENTITY;
        self.at_gradient(h, norm(abs(h)))
    }

    /// `W`, `P` and the **size of the terms** each is a sum of, from the displacement gradient
    /// `H = F − I` and the size of the terms `H` was summed from: what an element asks of each of
    /// its points, and what the two methods above are.
    ///
    /// **From `H`, not from `F`.** Near `F = I`, `F − F⁻ᵀ` is a difference of two numbers of size
    /// one that leaves a number of size `|H|`, and `ln J` the logarithm of a number one plus a
    /// little: written that way, `P` at `|H| = 1e-9` was off by `8.1e-8` of itself, a cantilever
    /// under a tip load of `1e-13 E` bent `5%` away from small strain, and one under `1e-14 E`
    /// settled at its start with no displacement at all, measured. Here
    /// `F − F⁻ᵀ = H + F⁻ᵀHᵀ`, `J − 1 = tr H + I₂(H) + det H` and `ln J = ln(1 + (J − 1))` taken
    /// so the small argument survives, so every term is as small as the strain it carries.
    ///
    /// The sizes are what rounding in each is a few ulps of — the terms of each sum, and also what
    /// `H`'s own rounding moves `P` by: `h_size` is the size of the terms an element sums `H`
    /// from, `Σ|uₙ||∇Nₙ|`, which for a body turned far from where it was built is much larger than
    /// `|H|`, and which `λ` reads through `J − 1` with nothing to shrink it as `ν → ½`.
    pub(crate) fn at_gradient(&self, h: DMat3, h_size: f64) -> Option<Point> {
        let m = measure(h)?;
        let f = DMat3::IDENTITY + h;
        let f_inv_t = f.inverse().transpose();
        let (mu, lambda) = (self.mu, self.lambda);
        let trace = h.x_axis.x + h.y_axis.y + h.z_axis.z;
        let hh = h.x_axis.length_squared() + h.y_axis.length_squared() + h.z_axis.length_squared();
        // `½μ(tr C − 3)` with `tr C = 3 + 2 tr H + |H|²`.
        let w = mu * trace + 0.5 * mu * hh - mu * m.ln_j + 0.5 * lambda * m.ln_j * m.ln_j;
        let p = (h + f_inv_t * h.transpose()) * mu + f_inv_t * (lambda * m.ln_j);
        let ln_j = m.ln_j.abs();
        let inv = norm(f_inv_t);
        // `|∂P/∂H|`, bounded by its two parts, times the size of `H`'s terms. The `λ` part is how
        // the rounding of `J − 1` reaches `P`: `δ ln J = tr(F⁻¹ δH)`.
        let moved = (mu * (1.0 + inv * inv) + lambda * inv * inv * (1.0 + ln_j)) * h_size;
        let ones = DMat3::from_cols(DVec3::ONE, DVec3::ONE, DVec3::ONE);
        Some(Point {
            w,
            w_size: mu * trace.abs()
                + 0.5 * mu * hh
                + mu * ln_j
                + 0.5 * lambda * ln_j * ln_j
                + norm(p) * h_size,
            p,
            p_size: (abs(h) + abs(f_inv_t) * abs(h).transpose()) * mu
                + abs(f_inv_t) * (lambda * ln_j)
                + ones * moved,
        })
    }
}

/// Every entry made positive.
fn abs(m: DMat3) -> DMat3 {
    DMat3::from_cols(m.x_axis.abs(), m.y_axis.abs(), m.z_axis.abs())
}

/// The Frobenius norm.
fn norm(m: DMat3) -> f64 {
    (m.x_axis.length_squared() + m.y_axis.length_squared() + m.z_axis.length_squared()).sqrt()
}

/// `J − 1`, `J` and `ln J` of `F = I + H`, each without the `1` it is close to.
struct Measure {
    j: f64,
    j_less_one: f64,
    ln_j: f64,
}

/// `J − 1 = tr H + I₂(H) + det H` — the expansion of `det(I + H)` — and `ln J` from it. `None`
/// where `I + H` is not a deformation: an entry not finite, `J ≤ 0`, or `J` itself not finite —
/// entries of `10¹¹⁰` are finite and their determinant is not. Written so a NaN anywhere fails it.
fn measure(h: DMat3) -> Option<Measure> {
    let (a, b, c) = (h.x_axis, h.y_axis, h.z_axis);
    // `hᵢⱼ` is column `j`, row `i`: `a` is column 0.
    let trace = a.x + b.y + c.z;
    let minors = [
        a.x * b.y,
        -b.x * a.y,
        a.x * c.z,
        -c.x * a.z,
        b.y * c.z,
        -c.y * b.z,
    ];
    let det = h.determinant();
    let j_less_one = trace + minors.iter().sum::<f64>() + det;
    let j = 1.0 + j_less_one;
    // `J > 0` is false for NaN.
    let deforms = h.is_finite() && j > 0.0 && j.is_finite();
    deforms.then(|| Measure {
        j,
        j_less_one,
        ln_j: ln_one_plus(j_less_one),
    })
}

/// `ln(1 + x)` for `x > −1`, to a few ulps of itself however small `x` is: `y = 1 + x` rounds,
/// and `ln y · x / (y − 1)` divides the rounding back out (Goldberg 1991, Theorem 4). `y − 1` is
/// exact where it matters, by Sterbenz.
pub(crate) fn ln_one_plus(x: f64) -> f64 {
    let y = 1.0 + x;
    if y == 1.0 {
        x
    } else {
        math::ln(y) * (x / (y - 1.0))
    }
}

/// `eˣ − 1`, to a few ulps of itself however small `x` is: `u = eˣ` rounds, and
/// `(u − 1) · x / ln u` divides the rounding back out (Kahan; Goldberg 1991, §4). The kernel's
/// `exp` and `ln`, so it is the same number on every platform.
pub(crate) fn exp_less_one(x: f64) -> f64 {
    let u = math::exp(x);
    if u == 1.0 {
        x
    } else if u - 1.0 == -1.0 {
        -1.0
    } else {
        (u - 1.0) * (x / math::ln(u))
    }
}

/// `J − 1` of `F = I + H`, without the `1`; `None` where `I + H` is not a deformation.
pub(crate) fn volume_change(h: DMat3) -> Option<f64> {
    measure(h).map(|m| m.j_less_one)
}

/// What a material point answers to a deformation gradient, with what its rounding is relative to.
///
/// `W` and `P` are each a sum of terms that cancel: a body that has only turned has `W` at
/// rounding while `½μ tr C = 3μ/2`, and near `F = I` the stress `μ(F − F⁻ᵀ)` is a difference of
/// two terms of size `μ`. A comparison of two energies, or a residual of forces, is honest only
/// against a few ulps of the terms, not of the sum: against `|W|`, a turned body's energies
/// differed by "more than rounding" at every step and a relaxation read that as instability,
/// measured.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Point {
    /// The stored energy per reference volume, J/m³.
    pub(crate) w: f64,
    /// The terms of `w`, each taken positive, and what `H`'s rounding moves `w` by.
    pub(crate) w_size: f64,
    /// The first Piola–Kirchhoff stress, Pa.
    pub(crate) p: DMat3,
    /// Entry by entry, the terms of `p` each taken positive, and what `H`'s rounding moves `p` by.
    pub(crate) p_size: DMat3,
}

impl NeoHookean {
    /// The **Cauchy** stress `σ = (μ(B − I) + λ ln J I) / J`, `B = F Fᵀ`: force per unit of
    /// **deformed** area, tension positive — the stress a gauge on the deformed body would read, and
    /// what [`Stress::von_mises`] is meant to be asked of. `None` where `F` is not a deformation.
    ///
    /// Computed from `B` directly rather than as `P Fᵀ / J`, so that a rigid rotation, where `B = I`
    /// to rounding, reads a stress of rounding and not of a product's cancellation.
    pub fn cauchy(&self, f: DMat3) -> Option<Stress> {
        self.cauchy_gradient(f - DMat3::IDENTITY)
    }

    /// [`cauchy`](NeoHookean::cauchy) from `H = F − I`, with `B − I = H + Hᵀ + HHᵀ` and `ln J`
    /// as [`at_gradient`](NeoHookean::at_gradient) takes them, so a small strain is not read
    /// through numbers of size one.
    pub(crate) fn cauchy_gradient(&self, h: DMat3) -> Option<Stress> {
        let m = measure(h)?;
        let b = h + h.transpose() + h * h.transpose();
        let volumetric = self.lambda * m.ln_j;
        let over_j = 1.0 / m.j;
        let p = |v: f64| Pressure::from_si(v * over_j);
        Some(Stress {
            xx: p(self.mu * b.x_axis.x + volumetric),
            yy: p(self.mu * b.y_axis.y + volumetric),
            zz: p(self.mu * b.z_axis.z + volumetric),
            yz: p(self.mu * b.z_axis.y),
            zx: p(self.mu * b.x_axis.z),
            xy: p(self.mu * b.y_axis.x),
        })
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

    /// **A strain of `1e-12` is read as one**: from `H`, `P`, `σ` and `W` at `H = hG` are the
    /// linear material's to `O(h)` of themselves, down to `h = 1e-12`. Read through `F = I + H`,
    /// `P` was off by `8.1e-8` of itself already at `h = 1e-9`, twenty times the bound below —
    /// `μ(F − F⁻ᵀ)` loses `|H|` to rounding of numbers of size one — and a cantilever under a load
    /// of `1e-14 E` settled at its start with no displacement, measured.
    #[test]
    fn a_tiny_strain_is_read_to_its_own_precision() {
        let nh = NeoHookean::new(material());
        let (lambda, mu) = material().lame();
        let g = DMat3::from_cols(
            DVec3::new(0.7, -0.2, 0.4),
            DVec3::new(0.5, -0.3, 0.1),
            DVec3::new(-0.6, 0.2, 0.9),
        );
        for h in [1.0e-6, 1.0e-9, 1.0e-12] {
            let hg = g * h;
            let e = (hg + hg.transpose()) * 0.5;
            let tr = e.x_axis.x + e.y_axis.y + e.z_axis.z;
            let linear = e * (2.0 * mu) + DMat3::IDENTITY * (lambda * tr);
            let size = norm(abs(linear));
            let point = nh.at_gradient(hg, norm(abs(hg))).unwrap();
            // The next order is `|H|` of the first, `|G| < 2` here; rounding is ulps.
            let bound = 4.0 * h * size;
            let gap = norm(point.p - linear);
            assert!(gap <= bound, "P at h = {h:e}: {gap:e} against {bound:e}");
            let s = nh.cauchy_gradient(hg).unwrap();
            let s = DMat3::from_cols(
                DVec3::new(s.xx.to_si(), s.xy.to_si(), s.zx.to_si()),
                DVec3::new(s.xy.to_si(), s.yy.to_si(), s.yz.to_si()),
                DVec3::new(s.zx.to_si(), s.yz.to_si(), s.zz.to_si()),
            );
            let gap = norm(s - linear);
            assert!(gap <= bound, "σ at h = {h:e}: {gap:e} against {bound:e}");
            let ee =
                e.x_axis.length_squared() + e.y_axis.length_squared() + e.z_axis.length_squared();
            let w = 0.5 * lambda * tr * tr + mu * ee;
            // `W` still sums `μ tr H − μ ln J`, terms of size `μ|H|` that cancel to `O(|H|²)`; it is
            // read only against its own size, which says so.
            let gap = (point.w - w).abs();
            let bound = 4.0 * h * w + 16.0 * f64::EPSILON * point.w_size;
            assert!(gap <= bound, "W at h = {h:e}: {gap:e} against {bound:e}");
            let j = volume_change(hg).unwrap();
            let trace = hg.x_axis.x + hg.y_axis.y + hg.z_axis.z;
            assert!(
                (j - trace).abs() <= 4.0 * h * trace.abs(),
                "J − 1 at h = {h:e}"
            );
        }
    }

    /// **A size is at least what it is the size of**: `w_size ≥ |W|` and every entry of `p_size`
    /// at least that of `|P|`, pressed, stretched, sheared and turned, down to `J = 0.001` — the
    /// terms of a sum bound the sum. A size read with its sign went negative where `ln J < 0`,
    /// and a relaxation then read every stop of a squeezed body as unstable, measured.
    #[test]
    fn a_size_bounds_what_it_sizes() {
        for nu in [0.3, 0.499] {
            let m = Elastic::new(Pressure::from_si(2.0e8), nu, Density::from_si(1100.0)).unwrap();
            let nh = NeoHookean::new(m);
            let turn = DMat3::from_axis_angle(DVec3::new(1.0, -2.0, 0.5).normalize(), 2.9);
            for f in [
                DMat3::from_diagonal(DVec3::new(0.1, 0.1, 0.1)),
                DMat3::from_diagonal(DVec3::new(0.01, 1.0, 0.1)),
                DMat3::from_diagonal(DVec3::new(3.0, 0.5, 1.2)),
                DMat3::from_cols(DVec3::X, DVec3::new(2.0, 1.0, 0.0), DVec3::Z),
                turn,
                turn * DMat3::from_diagonal(DVec3::new(0.05, 0.4, 1.0)),
            ] {
                let h = f - DMat3::IDENTITY;
                let point = nh.at_gradient(h, norm(abs(h))).unwrap();
                assert!(point.w_size >= point.w.abs(), "W at {f}: {point:?}");
                for (p, s) in [
                    (point.p.x_axis, point.p_size.x_axis),
                    (point.p.y_axis, point.p_size.y_axis),
                    (point.p.z_axis, point.p_size.z_axis),
                ] {
                    assert!(s.cmpge(p.abs()).all(), "P at {f}: {point:?}");
                }
            }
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
