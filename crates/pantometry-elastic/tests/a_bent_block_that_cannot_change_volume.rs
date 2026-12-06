//! Saint-Venant's pure bending, prescribed on the boundary, as the material approaches
//! incompressibility — the case a fully integrated trilinear element locks on, and the reason
//! [`Formulation::MeanDilatation`] exists.
//!
//! # The closed form
//!
//! A prism bent about `z` by a uniform curvature `κ` has, exactly in three-dimensional linear
//! elasticity,
//!
//! ```text
//!   u = κ x y,   v = −κ/2 · (x² + ν(y² − z²)),   w = −κ ν y z
//!   σxx = E κ y,   every other stress component zero
//! ```
//!
//! with `y` and `z` measured from the section's centroid, and strain energy `½ E κ² I L`,
//! `I = W H³ / 12`. Prescribing that displacement on every boundary node and solving for the
//! interior leaves the element nothing to do but approximate a quadratic field, so the energy
//! converges on the closed form — and *how* it converges is the measurement.
//!
//! The volume change is `(1 − 2ν) κ y`, which goes to zero as `ν → ½`. A trilinear element cannot
//! represent the quadratic field and keep its volume at all eight Gauss points, and near
//! incompressibility each point it misses costs `λ ∝ 1/(1 − 2ν)`.

use pantometry_elastic::{Block, Elastic, Face, Formulation};
use pantometry_units::{Density, Length, LengthVec, Pressure};

/// Curvature, per metre. The surface strain is `5e-5`.
const KAPPA: f64 = 0.1;
/// The prism's height and width; it is twice as long.
const SIDE: f64 = 1e-3;
const YOUNGS: f64 = 70e9;

fn material(nu: f64) -> Elastic {
    Elastic::new(Pressure::from_si(YOUNGS), nu, Density::from_si(2700.0))
        .expect("a stable Poisson ratio")
}

/// The energy of a bent prism of `(2n, n, n)` elements, relative to the closed form, less one.
fn bend(nu: f64, n: usize, formulation: Formulation) -> f64 {
    let h = SIDE / n as f64;
    let mut b = Block::new("bent", (2 * n, n, n), Length::from_si(h), material(nu));
    b.set_formulation(formulation);
    let (cy, cz) = (SIDE / 2.0, SIDE / 2.0);
    b.prescribe_boundary(|p| {
        let p = p.to_si();
        let (x, y, z) = (p.x, p.y - cy, p.z - cz);
        LengthVec::from_si(glam::DVec3::new(
            KAPPA * x * y,
            -0.5 * KAPPA * (x * x + nu * (y * y - z * z)),
            -KAPPA * nu * y * z,
        ))
    });
    assert!(b.solve(1e-12), "residual {:.3e}", b.residual());
    let inertia = SIDE * SIDE * SIDE * SIDE / 12.0;
    let closed = 0.5 * YOUNGS * KAPPA * KAPPA * inertia * (2.0 * SIDE);
    b.strain_energy().to_si() / closed - 1.0
}

/// **Both formulations converge at `h²`; only the full one's constant follows `1/(1 − 2ν)`.**
///
/// Energy error is the square of an energy-norm error that is first order in `h` for a trilinear
/// element, so the rate is two for either formulation and is measured, at three meshes, for each.
/// What locking changes is the **constant**: it is `λ`'s, so from `ν = 0.49` to `0.499` — where
/// `1/(1 − 2ν)` grows tenfold — a locking element's error grows nearly tenfold at every mesh and a
/// free one's barely moves.
///
/// Measured at `n = 8`: full integration `7.07e-2` then `6.57e-1`, 9.29×; the mean dilatation
/// `2.972e-3` then `3.032e-3`, 1.020×. The lines are drawn between those and the two predictions,
/// 10 and 1, not at the measurements.
///
/// The rate is two to `8e-9`, not to the few percent a convergence study usually allows: the field
/// is a quadratic on a uniform mesh, so the error has no higher-order term, and what is left is
/// the solve's `1e-12` residual through the `λ/μ = 500` conditioning at `ν = 0.499`. The line at
/// `1e-6` is that residual's reach with room, and a rate of `1.99` — a first-order term creeping
/// in — fails it.
#[test]
fn full_integration_locks_as_the_volume_is_held_and_the_mean_dilatation_does_not() {
    let meshes = [2usize, 4, 8];
    let at = |nu: f64, formulation: Formulation| -> Vec<f64> {
        meshes.iter().map(|n| bend(nu, *n, formulation)).collect()
    };
    for formulation in [Formulation::Full, Formulation::MeanDilatation] {
        let near = at(0.49, formulation);
        let nearer = at(0.499, formulation);
        for (nu, errors) in [(0.49, &near), (0.499, &nearer)] {
            for pair in errors.windows(2) {
                let rate = (pair[0] / pair[1]).log2();
                println!(
                    "  {formulation:?} nu {nu}: {:+.6e} then {:+.6e}, rate {rate:.9}",
                    pair[0], pair[1]
                );
                assert!(
                    (rate - 2.0).abs() < 1e-6,
                    "{formulation:?} at nu {nu} converges at h^2: rate {rate:.6}"
                );
            }
        }
        let growth = nearer[2] / near[2];
        println!("  {formulation:?}: from nu 0.49 to 0.499 the error grows {growth:.4}x");
        match formulation {
            Formulation::Full => assert!(
                growth > 8.0,
                "a fully integrated element locks: its error follows lambda, {growth:.3}x"
            ),
            Formulation::MeanDilatation => assert!(
                growth < 1.1,
                "the mean dilatation does not lock: {growth:.4}x"
            ),
        }
    }
    // And at the finest mesh, nearly incompressible, the free element is within a third of a
    // percent of Saint-Venant, where the full one is two-thirds too stiff.
    let bar = bend(0.499, 8, Formulation::MeanDilatation);
    assert!(
        bar.abs() < 4e-3,
        "the mean dilatation bends at nu 0.499: {bar:+.3e}"
    );
}

/// **Uniform strain is unchanged by the mean dilatation**, so the four moduli stay exact.
///
/// The mean of a constant is the constant, so a body whose strain is uniform cannot tell the two
/// formulations apart. Checked through the moduli `against_closed_forms.rs` checks for the full
/// element — Young's, constrained and bulk — at `ν = 0.499`, where a formulation that changed
/// anything volumetric would show it most.
#[test]
fn uniform_strain_comes_out_exactly_under_the_mean_dilatation() {
    let m = material(0.499);
    let load = 1e6;
    let block = || {
        let mut b = Block::new("b", (4, 3, 5), Length::mm(1.0), m);
        b.set_formulation(Formulation::MeanDilatation);
        b.roller(Face::XLow);
        b.roller(Face::YLow);
        b.roller(Face::ZLow);
        b
    };

    let mut pulled = block();
    pulled.pull(Face::XHigh, Pressure::from_si(load));
    assert!(pulled.solve(1e-13), "residual {:.3e}", pulled.residual());
    let youngs = load / pulled.mean_strain(0);
    let nu = -pulled.mean_strain(1) / pulled.mean_strain(0);

    let mut confined = block();
    for face in [Face::YHigh, Face::ZHigh] {
        confined.roller(face);
    }
    confined.pull(Face::XHigh, Pressure::from_si(load));
    assert!(
        confined.solve(1e-13),
        "residual {:.3e}",
        confined.residual()
    );
    let constrained = load / confined.mean_strain(0);

    let mut pressed = block();
    for face in [Face::XHigh, Face::YHigh, Face::ZHigh] {
        pressed.press(face, Pressure::from_si(load));
    }
    assert!(pressed.solve(1e-13), "residual {:.3e}", pressed.residual());
    let bulk = -load / pressed.volumetric_strain();

    for (label, got, want) in [
        ("E", youngs, YOUNGS),
        ("M", constrained, m.constrained_modulus().to_si()),
        ("K", bulk, m.bulk_modulus().to_si()),
    ] {
        println!("  {label} {got:.9e} against {want:.9e}");
        assert!(
            (got / want - 1.0).abs() < 1e-8,
            "{label}: {got:.9e} against {want:.9e}"
        );
    }
    assert!((nu - 0.499).abs() < 1e-8, "Poisson's ratio: {nu:.9}");
}

/// **A stress-free strain loads the mean-dilatation element exactly as it loads the full one**,
/// so a clamped block heated uniformly carries `−3Kε₀` in every element and a free one carries
/// nothing.
///
/// The eigenstrain load is `∫ B̄ᵀ D ε₀`, and an isotropic `ε₀` sees only `B̄`'s trace, which is the
/// mean of `B`'s — the same vector. Measured rather than argued, because the argument is the one a
/// wrong `B̄` would break.
#[test]
fn a_stress_free_strain_loads_the_mean_dilatation_element_the_same() {
    let m = material(0.45);
    let e0 = 1e-4;
    for clamped in [false, true] {
        let mut b = Block::new("b", (3, 3, 3), Length::mm(1.0), m);
        b.set_formulation(Formulation::MeanDilatation);
        if clamped {
            for face in [
                Face::XLow,
                Face::XHigh,
                Face::YLow,
                Face::YHigh,
                Face::ZLow,
                Face::ZHigh,
            ] {
                b.roller(face);
            }
        } else {
            b.roller(Face::XLow);
            b.roller(Face::YLow);
            b.roller(Face::ZLow);
        }
        b.stress_free_strain(|_, _, _| e0);
        assert!(b.solve(1e-13), "residual {:.3e}", b.residual());
        let want = if clamped {
            -3.0 * m.bulk_modulus().to_si() * e0
        } else {
            0.0
        };
        let scale = 3.0 * m.bulk_modulus().to_si() * e0;
        let mut worst = 0.0f64;
        for k in 0..3 {
            for j in 0..3 {
                for i in 0..3 {
                    let s = b.stress_at(i, j, k).expect("inside");
                    for v in [s.xx, s.yy, s.zz] {
                        worst = worst.max((v.to_si() - want).abs());
                    }
                    for v in [s.yz, s.zx, s.xy] {
                        worst = worst.max(v.to_si().abs());
                    }
                }
            }
        }
        println!("  clamped {clamped}: worst {worst:.3e} Pa of {scale:.3e}");
        // Measured 1.4e-13 free and 2e-16 clamped. The free body's is larger because its stress is
        // a difference of two strains of `1e-4` that cancel, and the solve's residual sits in that
        // difference.
        assert!(
            worst < 1e-11 * scale,
            "clamped {clamped}: every element carries {want:.6e} Pa, worst off {worst:.3e}"
        );
        // A free body expanding into nothing stores nothing.
        if !clamped {
            let u = b.strain_energy().to_si();
            assert!(u.abs() < 1e-15, "free expansion stores {u:.3e} J");
        }
    }
}

/// **The formulation covers every material, whenever it was added**, and going back is going back.
///
/// A laminate filled before and after the switch must solve to the same bits, or a material added
/// by `fill` was assembled under whichever formulation happened to be current. And switching to the
/// mean dilatation and back must reproduce a block that was never switched, to the bit.
#[test]
fn the_formulation_reaches_every_material_and_switching_back_is_exact() {
    let soft = material(0.49);
    let hard = Elastic::steel();
    let mount = |b: &mut Block| {
        b.clamp(Face::XLow);
        b.traction(Face::XHigh, glam::DVec3::new(0.0, -1e5, 0.0));
    };
    let solved = |b: &mut Block| -> Vec<[f64; 3]> {
        mount(b);
        assert!(b.solve(1e-12), "residual {:.3e}", b.residual());
        let (nx, ny, nz) = b.node_counts();
        let mut out = Vec::new();
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    out.push(b.displacement_at(i, j, k).to_si().to_array());
                }
            }
        }
        out
    };
    let laminate = |b: &mut Block| {
        b.fill(hard, |_, j, _| j == 1);
    };

    let mut before = Block::new("b", (6, 3, 2), Length::mm(1.0), soft);
    laminate(&mut before);
    before.set_formulation(Formulation::MeanDilatation);
    let mut after = Block::new("b", (6, 3, 2), Length::mm(1.0), soft);
    after.set_formulation(Formulation::MeanDilatation);
    laminate(&mut after);
    assert_eq!(after.formulation(), Formulation::MeanDilatation);
    let (a, b) = (solved(&mut before), solved(&mut after));
    assert_eq!(
        a, b,
        "a material filled after the switch is assembled under it"
    );

    let mut never = Block::new("b", (6, 3, 2), Length::mm(1.0), soft);
    laminate(&mut never);
    let mut back = Block::new("b", (6, 3, 2), Length::mm(1.0), soft);
    laminate(&mut back);
    back.set_formulation(Formulation::MeanDilatation);
    back.set_formulation(Formulation::Full);
    let (n, k) = (solved(&mut never), solved(&mut back));
    assert_eq!(n, k, "switching back is the full element, to the bit");
    // And the two formulations differ on a bending laminate, or the checks above compared a thing
    // with itself.
    assert_ne!(n, a, "the mean dilatation changes a bent body");
    // A solve is for the stiffness it was made with: switching leaves it unconverged, as `fill` does.
    assert!(back.converged());
    back.set_formulation(Formulation::MeanDilatation);
    assert!(!back.converged(), "a switched block is not solved");
}

/// **One element's energy under each formulation, by hand.**
///
/// The field `u = (c·x·y, 0, 0)` on one cube of side `h` has `εxx = c·y`, `γxy = c·x` and nothing
/// else, so its divergence `c·y` varies across the element and its mean is `c·h/2`. Every node is
/// on the boundary, so prescribing the field is the whole solve, and the energy is the element's
/// quadratic form. Its integrands are polynomials of degree two in each axis, which 2×2×2 Gauss
/// integrates exactly, so these are equalities:
///
/// ```text
///   full               U = c²h⁵ (λ/6 + μ/2)       ½λ∫(cy)² + μ∫(cy)² + ½μ∫(cx)²
///   mean dilatation    U = c²h⁵ (λ/8 + 17μ/36)    the trace replaced by its mean, cy/3 moved
///                                                 from εxx to (εxx, εyy, εzz)'s mean
/// ```
///
/// Two Poisson ratios, so `λ` and `μ` are both pinned rather than one combination of them. This is
/// the check that sees a shift reaching the **shear** rows: the bending study cannot, because it
/// converges at `h²` whatever the constant is.
#[test]
fn one_element_stores_what_the_hand_calculation_says_under_each_formulation() {
    let (h, c) = (1e-3, 0.1);
    for nu in [0.3, 0.49] {
        let m = material(nu);
        let mu = YOUNGS / (2.0 * (1.0 + nu));
        let lambda = YOUNGS * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        let h5 = h * h * h * h * h;
        for (formulation, closed) in [
            (Formulation::Full, c * c * h5 * (lambda / 6.0 + mu / 2.0)),
            (
                Formulation::MeanDilatation,
                c * c * h5 * (lambda / 8.0 + 17.0 * mu / 36.0),
            ),
        ] {
            let mut b = Block::new("one", (1, 1, 1), Length::from_si(h), m);
            b.set_formulation(formulation);
            b.prescribe_boundary(|p| {
                let p = p.to_si();
                LengthVec::from_si(glam::DVec3::new(c * p.x * p.y, 0.0, 0.0))
            });
            assert_eq!(b.free_dofs(), 0, "one element is all boundary");
            assert!(b.solve(1e-12), "residual {:.3e}", b.residual());
            let got = b.strain_energy().to_si();
            println!("  nu {nu} {formulation:?}: {got:.12e} J against {closed:.12e} J");
            assert!(
                (got / closed - 1.0).abs() < 1e-13,
                "nu {nu} {formulation:?}: {got:.12e} against {closed:.12e}"
            );
        }
    }
}
