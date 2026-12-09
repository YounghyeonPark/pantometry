//! The trilinear hexahedron, and why the stiffness is assembled from an energy.
//!
//! # Why not finite differences on the Navier–Cauchy equation
//!
//! `(λ+μ)∇(∇·u) + μ∇²u = 0` differenced directly is the obvious thing and it is a trap. The
//! operator that comes out is not symmetric at a boundary unless every one-sided difference is
//! chosen to make it so, and conjugate gradients needs symmetry — not as an optimisation but for
//! the method to mean anything. Worse, the `∇(∇·u)` term on a collocated grid admits a
//! checkerboard displacement with zero energy, so the solve is free to add one and nothing in the
//! residual objects.
//!
//! Assembling from the strain energy avoids both by construction. The operator is the Hessian of
//!
//! ```text
//!   U = ∫ ½ ( λ (tr ε)² + 2μ ε:ε ) dV
//! ```
//!
//! which is symmetric because a Hessian is, and positive semi-definite because `U ≥ 0` with
//! equality only on rigid motions. Those six rigid modes are the *only* null space, which is a
//! statement the tests check rather than assume.
//!
//! # What this element is good at, and what it is not
//!
//! Trilinear shape functions reproduce any **linear** displacement field exactly, so uniform
//! strain — tension, compression, hydrostatic pressure, simple shear — comes out to machine
//! precision at any mesh size. That is what makes four separate moduli checkable as equalities
//! rather than as convergences.
//!
//! It is poor at **bending**. Fully integrated, it develops spurious shear strain when it should
//! be flexing, and a slender beam comes out too stiff — shear locking. That is not a defect being
//! hidden: it is why the cantilever test here is a convergence toward `PL³/3EI` from below rather
//! than an equality, and why anything asking about bending wants more elements through the
//! thickness than it would need for tension.
//!
//! Full 2×2×2 integration rather than reduced, deliberately. Reduced integration cures the locking
//! and buys hourglass modes — zero-energy patterns that are not rigid motions — which is trading a
//! stiffness error for a *singularity*, and a singular operator with a spurious null space is the
//! failure this file's first paragraph is about.
//!
//! The volumetric half of the locking has a cure that integrates nothing less, and it is here as
//! [`Formulation::MeanDilatation`]: the shape change at all eight points, the volume change as the
//! element's mean. One element's zero eigenvalues are counted under both, and both have six.

/// Degrees of freedom in one element: eight nodes, three each.
pub(crate) const DOF: usize = 24;

/// The local node order: `a + 2b + 4c` for the corner at `(a, b, c)`.
///
/// Stated rather than implied, because every index in the assembly depends on it and a
/// transposition here produces a stiffness that is still symmetric, still positive definite, and
/// wrong in a way no invariant catches.
pub(crate) const CORNERS: [[usize; 3]; 8] = [
    [0, 0, 0],
    [1, 0, 0],
    [0, 1, 0],
    [1, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [0, 1, 1],
    [1, 1, 1],
];

/// How an element integrates its **change of volume**.
///
/// # Why a second one exists
///
/// A fully integrated trilinear element asks each of its eight Gauss points for the volume change
/// there, and a trilinear field cannot keep all eight at zero while it bends: the divergence of a
/// flexing element varies across it in a way the field has no freedom to cancel. Near
/// incompressibility each of those eight costs `λ` — which diverges as `ν → ½` — so the element
/// refuses to bend at all. That is **volumetric locking**, and it is not a small error: measured on
/// Saint-Venant's pure bending (`tests/a_bent_block_that_cannot_change_volume.rs`), a fully
/// integrated prism two elements thick at `ν = 0.499` stores 11.5× the exact energy, and at eight
/// still 1.66×: it converges at `h²` like any trilinear element, from a constant that is `λ`’s.
///
/// Plastic flow conserves volume, so a body that yields is exactly this case whatever its elastic
/// `ν`, and a locking element would put a limit load far above the one the material has.
///
/// # What the cure is, and what it is not
///
/// [`MeanDilatation`](Formulation::MeanDilatation) — the B-bar element of Hughes (1980) — keeps the
/// eight Gauss points for the **shape** change and replaces each point's volume change with the
/// element's mean. One constraint per element instead of eight, so the field keeps the freedom to
/// bend. Nothing is under-integrated: the deviatoric part is still 2×2×2, so there is no hourglass
/// mode, and a test counts the zero eigenvalues of one element to say so.
///
/// Uniform strain comes out exactly as before — the mean of a constant is the constant — so the
/// four moduli, the eigenstrain load and every element's mean stress are unchanged. Shear locking
/// in thin bending is a different defect with a different cure and this does not touch it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Formulation {
    /// 2×2×2 Gauss on everything. The default, and what every result before this option was.
    #[default]
    Full,
    /// The volume change of each element taken as its mean, the shape change at 2×2×2. See the
    /// type's docs.
    MeanDilatation,
}

/// The 24×24 stiffness of one cubic element of side `h`, for Lamé constants `lambda` and `mu`.
///
/// Row-major, `DOF*DOF`. Computed once per body: every element is the same cube of the same
/// material, so assembling it per element would be the same arithmetic `n³` times.
pub(crate) fn stiffness(h: f64, lambda: f64, mu: f64, formulation: Formulation) -> Vec<f64> {
    let mut k = vec![0.0; DOF * DOF];
    let det_j = point_weight(h);
    for b in strain_rows(h, formulation).iter() {
        // D·B, then Bᵀ(D·B). `D` is block diagonal: a 3×3 of `λ` with `2μ` on its diagonal, and
        // `μ` on each shear row. Written out rather than as a matrix, because the shear rows carry
        // `μ` and not `2μ` and that factor is the classic place to lose a two.
        let mut db = [[0.0f64; DOF]; 6];
        for j in 0..DOF {
            let tr = b[0][j] + b[1][j] + b[2][j];
            db[0][j] = lambda * tr + 2.0 * mu * b[0][j];
            db[1][j] = lambda * tr + 2.0 * mu * b[1][j];
            db[2][j] = lambda * tr + 2.0 * mu * b[2][j];
            db[3][j] = mu * b[3][j];
            db[4][j] = mu * b[4][j];
            db[5][j] = mu * b[5][j];
        }
        for i in 0..DOF {
            for j in 0..DOF {
                let mut acc = 0.0;
                for r in 0..6 {
                    acc += b[r][i] * db[r][j];
                }
                k[i * DOF + j] += acc * det_j;
            }
        }
    }
    k
}

/// The volume each of an element's eight Gauss points stands for: an eighth of the cube.
pub(crate) fn point_weight(h: f64) -> f64 {
    (h / 2.0).powi(3)
}

/// The strain rows at each of an element's eight Gauss points: six rows by 24 columns, Voigt order
/// `[εxx, εyy, εzz, γyz, γzx, γxy]`, so a point's strain is its rows times the element's 24
/// displacements.
///
/// The points in the order `x` fastest, then `y`, then `z` — `ix + 2·iy + 4·iz`, with index 0 at
/// the low side of each axis, the order [`CORNERS`] uses. The stiffness is built from these and a
/// plastic element reads its strains from them, so the two can never disagree about where a point
/// is or what its rows are.
pub(crate) fn strain_rows(h: f64, formulation: Formulation) -> Box<[[[f64; DOF]; 6]; 8]> {
    let mut out = Box::new([[[0.0f64; DOF]; 6]; 8]);
    // The element's mean volume change, as a row over the 24 degrees of freedom: `∫∂N/∂x dV / V`,
    // which is `±1/(4h)` by which side the node is on — `eigen_load` divided by the volume.
    let mut mean_div = [0.0f64; DOF];
    for (n, c) in CORNERS.iter().enumerate() {
        for axis in 0..3 {
            mean_div[3 * n + axis] = if c[axis] == 0 { -0.25 / h } else { 0.25 / h };
        }
    }
    for (point, grad) in shape_gradients(h).iter().enumerate() {
        let b = &mut out[point];
        for (n, g) in grad.iter().enumerate() {
            let (dx, dy, dz) = (g[0], g[1], g[2]);
            let (cx, cy, cz) = (3 * n, 3 * n + 1, 3 * n + 2);
            b[0][cx] = dx;
            b[1][cy] = dy;
            b[2][cz] = dz;
            b[3][cy] = dz;
            b[3][cz] = dy;
            b[4][cx] = dz;
            b[4][cz] = dx;
            b[5][cx] = dy;
            b[5][cy] = dx;
        }
        if formulation == Formulation::MeanDilatation {
            // `B̄ = B + ⅓·m·(div̄ − div)`: each normal row gives up a third of this point's
            // divergence and takes a third of the element's mean. The trace becomes the
            // mean; the deviator is untouched, because `m` has none.
            for j in 0..DOF {
                let shift = (mean_div[j] - (b[0][j] + b[1][j] + b[2][j])) / 3.0;
                b[0][j] += shift;
                b[1][j] += shift;
                b[2][j] += shift;
            }
        }
    }
    out
}

/// The gradient in space of each node's shape function at each of an element's eight Gauss
/// points: `[point][node] = ∂N/∂X`, the points in the order [`strain_rows`] gives them.
///
/// The one place an element's geometry is written. The strain rows are these rearranged, and the
/// large-deformation force reads them directly, so the two cannot disagree about where a point is.
pub(crate) fn shape_gradients(h: f64) -> [[[f64; 3]; 8]; 8] {
    let mut out = [[[0.0f64; 3]; 8]; 8];
    // 2×2×2 Gauss. The points are at ±1/√3 in the reference cube and each carries unit weight.
    let g = 1.0 / 3.0f64.sqrt();
    // The reference cube spans ±1, so a derivative in it is `2/h` of one in space.
    let scale = 2.0 / h;

    let mut point = 0;
    for gz in [-g, g] {
        for gy in [-g, g] {
            for gx in [-g, g] {
                for (n, c) in CORNERS.iter().enumerate() {
                    let s = [
                        if c[0] == 0 { -1.0 } else { 1.0 },
                        if c[1] == 0 { -1.0 } else { 1.0 },
                        if c[2] == 0 { -1.0 } else { 1.0 },
                    ];
                    let (fx, fy, fz) = (
                        0.5 * (1.0 + s[0] * gx),
                        0.5 * (1.0 + s[1] * gy),
                        0.5 * (1.0 + s[2] * gz),
                    );
                    out[point][n] = [
                        0.5 * s[0] * fy * fz * scale,
                        fx * 0.5 * s[1] * fz * scale,
                        fx * fy * 0.5 * s[2] * scale,
                    ];
                }
                point += 1;
            }
        }
    }
    out
}

/// One element's **large-deformation** internal force and stored energy, for the 24
/// displacements `ue` in [`stiffness`]'s order: at each Gauss point `F = I + Σ uₙ ⊗ ∇Nₙ`, and
///
/// ```text
///   fₙ = Σ_points  P(F) ∇Nₙ · w        W = Σ_points  W(F) · w        w = (h/2)³
/// ```
///
/// — the total-Lagrangian element: everything is integrated over the element as it was built, and
/// `P` carries the force to where the material went. `None` if any point's `F` is not a
/// deformation, which is a piece of the element turned inside out.
///
/// `f` is the derivative of `W` by construction, and `W` is unchanged by turning the element as a
/// whole, so the forces of any deformation sum to zero and their moment about any point of the
/// deformed element is zero. Those hold for every material and are what the tests lead with.
///
/// Beside each, the size of the terms it sums — what its rounding is a few ulps of; see
/// `finite::Point`.
pub(crate) fn finite_force(
    gradients: &[[[f64; 3]; 8]; 8],
    weight: f64,
    material: &crate::NeoHookean,
    ue: &[f64; DOF],
) -> Option<FiniteForce> {
    let mut out = FiniteForce {
        force: [0.0; DOF],
        force_size: [0.0; DOF],
        energy: 0.0,
        energy_size: 0.0,
    };
    for grad in gradients {
        let (h, h_size) = displacement_gradient(grad, ue);
        let point = material.at_gradient(h, h_size)?;
        out.energy += point.w * weight;
        out.energy_size += point.w_size * weight;
        for (n, g) in grad.iter().enumerate() {
            let g = glam::DVec3::from_array(*g);
            let t = point.p * g * weight;
            let s = point.p_size * g.abs() * weight;
            for (a, (v, z)) in [(t.x, s.x), (t.y, s.y), (t.z, s.z)].into_iter().enumerate() {
                out.force[3 * n + a] += v;
                out.force_size[3 * n + a] += z;
            }
        }
    }
    Some(out)
}

/// One element's large-deformation force and energy, each beside the size of the terms it sums.
pub(crate) struct FiniteForce {
    /// The internal force on each of the 24 degrees of freedom.
    pub(crate) force: [f64; DOF],
    /// `Σ |P| |∇N| w` on each, with `|P|` the size of `P`'s terms: what the force's rounding is a
    /// few ulps of.
    pub(crate) force_size: [f64; DOF],
    /// The stored energy, J.
    pub(crate) energy: f64,
    /// The terms of the energy, each taken positive.
    pub(crate) energy_size: f64,
}

/// `H = F − I = Σ uₙ ⊗ ∇Nₙ` at one Gauss point, from that point's shape-function gradients and
/// the element's 24 displacements — without the `I`, which a small strain would be read through
/// — and the size of the terms it sums, `|Σ |uₙ| ⊗ |∇Nₙ||`: a body turned far from where it was
/// built has displacements much larger than the cell, and `H` carries their rounding.
pub(crate) fn displacement_gradient(grad: &[[f64; 3]; 8], ue: &[f64; DOF]) -> (glam::DMat3, f64) {
    use glam::DVec3;
    let mut cols = [DVec3::ZERO; 3];
    let mut sizes = [DVec3::ZERO; 3];
    for (n, g) in grad.iter().enumerate() {
        let u = DVec3::new(ue[3 * n], ue[3 * n + 1], ue[3 * n + 2]);
        for (j, (col, size)) in cols.iter_mut().zip(&mut sizes).enumerate() {
            *col += u * g[j];
            *size += u.abs() * g[j].abs();
        }
    }
    let size = sizes.iter().map(|s| s.length_squared()).sum::<f64>().sqrt();
    (glam::DMat3::from_cols(cols[0], cols[1], cols[2]), size)
}

/// `D·ε` for an isotropic material: a strain in Voigt order with engineering shear, to the stress
/// in the same order with tensor shear. `μ` on the shear rows, not `2μ` — the factor the
/// engineering shear already carries.
pub(crate) fn hooke(lambda: f64, mu: f64, e: &[f64; 6]) -> [f64; 6] {
    let tr = e[0] + e[1] + e[2];
    [
        lambda * tr + 2.0 * mu * e[0],
        lambda * tr + 2.0 * mu * e[1],
        lambda * tr + 2.0 * mu * e[2],
        mu * e[3],
        mu * e[4],
        mu * e[5],
    ]
}

/// `∫ ∇N dV` over one element, twenty-four numbers in the same node-then-component order as
/// [`stiffness`].
///
/// The geometric half of an **eigenstrain** load. A body with a stress-free strain `ε₀` carries a
/// nodal load `∫ Bᵀ D ε₀ dV`, and for an isotropic `ε₀ = e·I` the product `D ε₀` is
/// `(3λ+2μ)·e` on each of the three normal rows and nothing on the shear rows — so the whole
/// element load is `(3λ+2μ)·e` times this vector, and this vector depends on the geometry alone.
///
/// It is exact and needs no quadrature. `∫ ∂N_n/∂x dV = s_x·h²/4`, where `s_x` is `−1` or `+1`
/// depending on which side of the element node `n` sits: a trilinear shape function's derivative
/// integrates to the flux it carries through the face it faces. The eight entries of each
/// component sum to zero, which is the statement that a stress-free strain applies **no net
/// force** — a body expanding into nothing does not push itself across the room.
pub(crate) fn eigen_load(h: f64) -> [f64; DOF] {
    let mut f = [0.0; DOF];
    let quarter = h * h / 4.0;
    for (n, c) in CORNERS.iter().enumerate() {
        for axis in 0..3 {
            let sign = if c[axis] == 0 { -1.0 } else { 1.0 };
            f[3 * n + axis] = sign * quarter;
        }
    }
    f
}

/// Lamé constants from the engineering pair.
///
/// `ν → 0.5` is incompressibility and `λ` diverges; the caller is expected to have refused that
/// already, and [`crate::Elastic::new`] does.
pub(crate) fn lame(youngs: f64, poisson: f64) -> (f64, f64) {
    let mu = youngs / (2.0 * (1.0 + poisson));
    let lambda = youngs * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    (lambda, mu)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every eigenvalue of a symmetric matrix, by cyclic Jacobi rotations, sorted ascending.
    ///
    /// Written here rather than taken from a crate: the library depends on nothing that has one,
    /// and a 24×24 is small enough that sweeping until the off-diagonal is gone costs nothing.
    fn eigenvalues(mut a: Vec<f64>, n: usize) -> Vec<f64> {
        for _ in 0..100 {
            let off: f64 = (0..n)
                .flat_map(|i| (0..n).filter(move |j| *j != i).map(move |j| (i, j)))
                .map(|(i, j)| a[i * n + j] * a[i * n + j])
                .sum();
            let diag: f64 = (0..n).map(|i| a[i * n + i] * a[i * n + i]).sum();
            if off <= 1e-30 * diag {
                break;
            }
            for p in 0..n {
                for q in p + 1..n {
                    let apq = a[p * n + q];
                    if apq == 0.0 {
                        continue;
                    }
                    let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                    let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                    let t = if theta == 0.0 { 1.0 } else { t };
                    let c = 1.0 / (t * t + 1.0).sqrt();
                    let s = t * c;
                    for k in 0..n {
                        let (akp, akq) = (a[k * n + p], a[k * n + q]);
                        a[k * n + p] = c * akp - s * akq;
                        a[k * n + q] = s * akp + c * akq;
                    }
                    for k in 0..n {
                        let (apk, aqk) = (a[p * n + k], a[q * n + k]);
                        a[p * n + k] = c * apk - s * aqk;
                        a[q * n + k] = s * apk + c * aqk;
                    }
                }
            }
        }
        let mut out: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
        out.sort_by(|x, y| x.total_cmp(y));
        out
    }

    /// **One element's null space is the six rigid motions under either formulation**, counted
    /// from its eigenvalues rather than probed with chosen fields.
    ///
    /// The probe in `tests/against_closed_forms.rs` shows six fields cost nothing; only a count
    /// says nothing *else* does. A formulation that cured locking by integrating less would show
    /// its hourglass modes here — a one-point element has eighteen zeros, not six.
    #[test]
    fn one_element_has_six_zero_energy_modes_under_either_formulation() {
        let (lambda, mu) = lame(70e9, 0.33);
        for formulation in [Formulation::Full, Formulation::MeanDilatation] {
            let k = stiffness(1e-3, lambda, mu, formulation);
            // Symmetric to rounding, not bit for bit: `Bᵢᵀ(DB)ⱼ` and `Bⱼᵀ(DB)ᵢ` sum the same six
            // products in different orders, and the full element differs by one ulp at (0, 12).
            let scale = k.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for i in 0..DOF {
                for j in 0..DOF {
                    let gap = (k[i * DOF + j] - k[j * DOF + i]).abs();
                    assert!(gap <= 1e-15 * scale, "symmetric at ({i}, {j}): {gap:.3e}");
                }
            }
            let ev = eigenvalues(k, DOF);
            let top = ev[DOF - 1];
            // The rigid modes come out at 4e-17 of the largest, rounding in 24-term sums; the first
            // deforming one at 4e-2. The line sits between them, closer to the rounding.
            let zeros = ev.iter().filter(|v| v.abs() <= 1e-13 * top).count();
            println!(
                "  {formulation:?}: {zeros} zero of 24, smallest {:.3e}, then {:.3e}, largest {top:.3e}",
                ev[0], ev[6]
            );
            assert_eq!(
                zeros, 6,
                "{formulation:?}: the rigid motions and nothing else"
            );
            assert!(
                ev[6] > 1e-3 * top,
                "{formulation:?}: the first deforming mode is not nearly free: {:.3e}",
                ev[6]
            );
        }
    }

    mod finite {
        use super::super::*;
        use crate::{Elastic, NeoHookean};
        use glam::{DMat3, DVec3};
        use pantometry_units::{Density, Pressure};

        const H: f64 = 2.0e-3;

        fn material() -> Elastic {
            Elastic::new(Pressure::from_si(2.0e8), 0.3, Density::from_si(1100.0)).unwrap()
        }

        /// The displacements that carry each corner `X` to `to(X)`.
        fn moved(to: impl Fn(DVec3) -> DVec3) -> [f64; DOF] {
            let mut ue = [0.0; DOF];
            for (n, c) in CORNERS.iter().enumerate() {
                let x = DVec3::new(c[0] as f64, c[1] as f64, c[2] as f64) * H;
                let u = to(x) - x;
                ue[3 * n..3 * n + 3].copy_from_slice(&u.to_array());
            }
            ue
        }

        fn force(ue: &[f64; DOF]) -> ([f64; DOF], f64) {
            let nh = NeoHookean::new(material());
            let out = finite_force(&shape_gradients(H), point_weight(H), &nh, ue).unwrap();
            (out.force, out.energy)
        }

        /// The size a force on a node is measured against: the stiffer modulus over a face's
        /// quarter.
        fn force_scale() -> f64 {
            let (lambda, mu) = material().lame();
            (2.0 * mu + 3.0 * lambda) * H * H / 4.0
        }

        /// A general deformation that is not affine: stretch, shear, a turn, and a bulge that a
        /// trilinear element can only partly follow.
        fn bent(x: DVec3) -> DVec3 {
            let r = DMat3::from_axis_angle(DVec3::new(1.0, 2.0, -0.5).normalize(), 0.7);
            let s = DVec3::new(
                1.3 * x.x + 0.2 * x.y,
                0.9 * x.y - 0.1 * x.z,
                1.1 * x.z + 0.3 * x.x,
            );
            r * s
                + DVec3::new(
                    0.2 * x.y * x.z / H,
                    -0.15 * x.x * x.z / H,
                    0.1 * x.x * x.y / H,
                )
                + DVec3::new(1.0e-3, -2.0e-3, 5.0e-4)
        }

        /// **A rigid motion costs nothing and pushes on nothing**, at any angle — the property the
        /// small-strain stiffness does not have: `K u` of the same displacements is asserted large.
        #[test]
        fn a_turned_element_has_no_force() {
            let k = stiffness(
                H,
                material().lame().0,
                material().lame().1,
                Formulation::Full,
            );
            for (axis, angle) in [
                (DVec3::Z, 0.5 * std::f64::consts::PI),
                (DVec3::new(1.0, -2.0, 0.5).normalize(), 2.9),
            ] {
                let r = DMat3::from_axis_angle(axis, angle);
                let ue = moved(|x| r * x + DVec3::new(3.0e-3, -1.0e-3, 2.0e-3));
                let (f, w) = force(&ue);
                let worst = f.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                println!(
                    "turned by {angle}: worst force {:.3e} of the scale",
                    worst / force_scale()
                );
                // Measured at 0.4 and 1.0 eps of the scale.
                assert!(
                    worst <= 8.0 * f64::EPSILON * force_scale(),
                    "force {worst:e}"
                );
                assert!(
                    w.abs() <= 8.0 * f64::EPSILON * force_scale() * H,
                    "energy {w:e}"
                );
                let linear = (0..DOF)
                    .map(|i| (0..DOF).map(|j| k[i * DOF + j] * ue[j]).sum::<f64>().abs())
                    .fold(0.0f64, f64::max);
                assert!(
                    linear > 1.0e-2 * force_scale(),
                    "K u must notice the turn: {linear:e}"
                );
            }
        }

        /// **An affine deformation is its closed form**: every point has the same `F`, so each
        /// node carries `P` times the area vector `∫∇N dV = (±1, ±1, ±1) h²/4` it faces — the
        /// eigenstrain load's geometry — and the element stores `W(F) h³`.
        #[test]
        fn an_affine_element_carries_its_stress_to_its_corners() {
            let f0 = DMat3::from_cols(
                DVec3::new(1.4, 0.1, -0.2),
                DVec3::new(0.3, 0.8, 0.1),
                DVec3::new(-0.1, 0.2, 1.2),
            );
            let nh = NeoHookean::new(material());
            let p = nh.first_piola(f0).unwrap();
            let (f, w) = force(&moved(|x| f0 * x));
            let area = eigen_load(H);
            let scale = force_scale() * 4.0;
            for n in 0..8 {
                let a = DVec3::new(area[3 * n], area[3 * n + 1], area[3 * n + 2]);
                let want = p * a;
                for i in 0..3 {
                    let gap = (f[3 * n + i] - want[i]).abs();
                    assert!(gap <= 64.0 * f64::EPSILON * scale, "node {n}, {i}: {gap:e}");
                }
            }
            let want = nh.energy(f0).unwrap().to_si() * H * H * H;
            assert!(
                (w - want).abs() <= 64.0 * f64::EPSILON * scale * H,
                "{w:e} against {want:e}"
            );
        }

        /// **The forces of any deformation balance, and so do their moments about the element as
        /// it now stands** — Newton's third law and its turning half, from the energy's indifference
        /// to where the element is and which way it faces. Not true of `K u` past small rotation.
        #[test]
        fn an_element_cannot_push_or_turn_itself() {
            let ue = moved(bent);
            let (f, _) = force(&ue);
            let (mut total, mut moment) = (DVec3::ZERO, DVec3::ZERO);
            let mut size = 0.0f64;
            for (n, c) in CORNERS.iter().enumerate() {
                let x = DVec3::new(c[0] as f64, c[1] as f64, c[2] as f64) * H
                    + DVec3::new(ue[3 * n], ue[3 * n + 1], ue[3 * n + 2]);
                let fn_ = DVec3::new(f[3 * n], f[3 * n + 1], f[3 * n + 2]);
                total += fn_;
                moment += x.cross(fn_);
                size = size.max(fn_.length());
            }
            println!(
                "net force {:.3e}, net moment {:.3e} of the largest force {size:.3e}",
                total.length() / size,
                moment.length() / (size * H)
            );
            // Sums of eight forces of about `size` each: measured at 1.9 and 2.7 eps.
            assert!(
                total.length() <= 16.0 * f64::EPSILON * size,
                "net force {total}"
            );
            assert!(
                moment.length() <= 16.0 * f64::EPSILON * size * H,
                "net moment {moment}"
            );
        }

        /// **The force is the derivative of the stored energy**, every one of the 24, by central
        /// differences extrapolated past their `δ²` term and held to their rounding.
        #[test]
        fn the_element_force_is_the_derivative_of_its_energy() {
            let ue = moved(bent);
            let (f, w) = force(&ue);
            let energy = |v: [f64; DOF]| force(&v).1;
            let delta = 1.0e-3 * H;
            let central = |i: usize, d: f64| {
                let (mut up, mut down) = (ue, ue);
                up[i] += d;
                down[i] -= d;
                (energy(up) - energy(down)) / (2.0 * d)
            };
            // What is left is rounding: each energy carries a few ulps of the terms it sums —
            // `½μ tr C + μ|ln J| + ½λ(ln J)²` at every point, times its weight — and the
            // difference divides that by `δ`.
            let (lambda, mu) = material().lame();
            let mut terms = 0.0;
            for grad in shape_gradients(H) {
                let mut cols = [DVec3::X, DVec3::Y, DVec3::Z];
                for (n, g) in grad.iter().enumerate() {
                    let u = DVec3::new(ue[3 * n], ue[3 * n + 1], ue[3 * n + 2]);
                    for (j, col) in cols.iter_mut().enumerate() {
                        *col += u * g[j];
                    }
                }
                let fm = DMat3::from_cols(cols[0], cols[1], cols[2]);
                let ln_j = fm.determinant().ln();
                let trace_c = cols.iter().map(|c| c.length_squared()).sum::<f64>();
                terms += (0.5 * mu * trace_c + mu * ln_j.abs() + 0.5 * lambda * ln_j * ln_j)
                    * point_weight(H);
            }
            let bound = 8.0 * f64::EPSILON * terms / delta;
            let (mut plain, mut extrapolated) = (0.0f64, 0.0f64);
            for (i, f_i) in f.iter().enumerate() {
                let (coarse, fine) = (central(i, delta), central(i, 0.5 * delta));
                plain = plain.max((coarse - f_i).abs());
                let gap = ((4.0 * fine - coarse) / 3.0 - f_i).abs();
                extrapolated = extrapolated.max(gap);
                assert!(gap <= bound, "dof {i}: {gap:.3e} N against {bound:.3e} N");
            }
            println!(
                "plain {plain:.3e} N, extrapolated {extrapolated:.3e} N, bound {bound:.3e} N, \
                 energy {w:.3e} J"
            );
            assert!(
                plain > 1.0e3 * bound,
                "plain gap {plain:e} against {bound:e}"
            );
        }

        /// **Small displacement is the linear element**: `f(εu) − K εu` is `O(ε²)`, so halving
        /// `ε` quarters it.
        #[test]
        fn a_small_displacement_is_the_linear_element() {
            let (lambda, mu) = material().lame();
            let k = stiffness(H, lambda, mu, Formulation::Full);
            let shape = moved(bent);
            let gap = |eps: f64| {
                let ue = shape.map(|v| v * eps);
                let (f, _) = force(&ue);
                (0..DOF)
                    .map(|i| {
                        let ku: f64 = (0..DOF).map(|j| k[i * DOF + j] * ue[j]).sum();
                        (f[i] - ku).abs()
                    })
                    .fold(0.0f64, f64::max)
            };
            let mut previous = gap(1.0e-3);
            for step in 1..=4 {
                let now = gap(1.0e-3 / f64::from(1u32 << step));
                let ratio = previous / now;
                println!("halving {step}: ratio {ratio:.5}");
                // The third-order term moves it by about 1e-3 at the first halving and half that
                // at each after.
                assert!((ratio - 4.0).abs() < 0.01, "ratio {ratio}");
                previous = now;
            }
        }
    }

    /// **How many constraints incompressibility puts on one element**: eight under full
    /// integration less what the field can satisfy, one under the mean dilatation.
    ///
    /// The eigenvalues that grow with `λ` are the volume-changing modes, and their number is the
    /// number of independent volume constraints the element imposes. Counted by setting `μ` to
    /// unity and `λ` to a million: a mode that costs `λ` stands six orders above every mode that
    /// does not. One is the element's mean, which is the single statement *this element keeps its
    /// volume*; the full element's extra ones are locking, measured as a count.
    #[test]
    fn the_mean_dilatation_puts_one_volume_constraint_on_an_element() {
        for (formulation, want) in [(Formulation::Full, 7), (Formulation::MeanDilatation, 1)] {
            let shear_only = eigenvalues(stiffness(1.0, 0.0, 1.0, formulation), DOF);
            let ceiling = shear_only[DOF - 1];
            let stiff = eigenvalues(stiffness(1.0, 1e6, 1.0, formulation), DOF);
            let growing = stiff.iter().filter(|v| **v > 1e3 * ceiling).count();
            println!(
                "  {formulation:?}: {growing} modes cost lambda; the shear-only ceiling is {ceiling:.3}"
            );
            assert_eq!(growing, want, "{formulation:?}");
        }
    }
}
