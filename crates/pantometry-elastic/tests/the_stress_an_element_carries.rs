//! The stress a block's elements carry, against fields and loads whose stress is known exactly.
//!
//! Two kinds of check, and each sees what the other cannot:
//!
//! - **Kinematics, with the solver taken out.** A block one element thick has every node on its
//!   surface, so [`Block::prescribe_boundary`] fixes the whole displacement and nothing is solved. A
//!   trilinear field — `xy`, `yz`, `zx` and `xyz` terms — varies across every element, so its mean
//!   strain differs from element to element and from its value at any corner or Gauss point. The
//!   expected stress is `D(∇u(centre) − ε₀)`, the gradient of a trilinear field being bilinear, whose
//!   mean over a box is its value at the centre. That is a statement about the field, not about this
//!   code, and two materials and an eigenstrain that varies per element make it also a statement
//!   about which element's material and eigenstrain each stress is read with.
//! - **Equilibrium, with the kinematics taken out.** A traction on a face is a stress, so a uniaxial
//!   pull carries exactly that stress in every element whatever the strains are; a confined column,
//!   hydrostatic pressure, simple shear and a stress-free expansion each have their own.
//!
//! The uniform-strain cases' tolerance is the solve's: `CG` stops at a relative residual of `1e-12`
//! in force, and on these meshes a stress comes back within a few times that of the load.

use pantometry_core::Domain;
use pantometry_elastic::{Block, Elastic, Face, Stress};
use pantometry_units::{Length, LengthVec, Pressure};

const DX: f64 = 1e-3;
const LOAD: f64 = 1.0e6;

fn block(counts: (usize, usize, usize)) -> Block {
    Block::new(
        "block",
        counts,
        Length::from_si(DX),
        Elastic::aluminium_6061(),
    )
}

fn components(s: Stress) -> [f64; 6] {
    [
        s.xx.to_si(),
        s.yy.to_si(),
        s.zz.to_si(),
        s.yz.to_si(),
        s.zx.to_si(),
        s.xy.to_si(),
    ]
}

fn lame(m: Elastic) -> (f64, f64) {
    let (e, nu) = (m.youngs_modulus.to_si(), m.poisson_ratio);
    (
        e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)),
        e / (2.0 * (1.0 + nu)),
    )
}

/// Every element of a block, as `(i, j, k)`.
fn elements(b: &Block) -> Vec<[usize; 3]> {
    let (ex, ey, ez) = b.elements();
    let mut out = Vec::new();
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                out.push([i, j, k]);
            }
        }
    }
    out
}

/// The worst difference between a block's element stresses and `expected`, over `scale`.
fn worst(b: &Block, expected: impl Fn([usize; 3]) -> [f64; 6], scale: f64) -> (f64, [usize; 3]) {
    let mut out = (0.0f64, [0; 3]);
    for at in elements(b) {
        let got = components(b.stress_at(at[0], at[1], at[2]).expect("in the block"));
        let want = expected(at);
        for c in 0..6 {
            let d = (got[c] - want[c]).abs() / scale;
            if d.is_nan() || d > out.0 {
                out = (if d.is_nan() { f64::INFINITY } else { d }, at);
            }
        }
    }
    out
}

/// **The stress of a trilinear field is its gradient at each element's centre, through each element's
/// own material and less its own stress-free strain.**
///
/// The field's gradient varies across each element and between elements, along all three axes and
/// in all six components, so reading the strain at a corner, at one Gauss point, from the wrong
/// element, or with a component in the wrong slot each moves at least one number. The middle column
/// of elements is steel and the rest aluminium, and the stress-free strain differs in every element.
#[test]
fn a_trilinear_field_carries_the_stress_of_its_gradient_at_each_centre() {
    // In units of the cell, so the coefficients are strains: `u = DX·F(x/DX)`.
    let f = |p: [f64; 3]| -> [f64; 3] {
        let (x, y, z) = (p[0], p[1], p[2]);
        [
            1.0e-4 * x + 2.0e-5 * x * y - 3.0e-5 * y * z + 0.7e-5 * x * y * z,
            -0.6e-4 * y + 1.1e-5 * z * x + 0.9e-5 * x * y,
            0.4e-4 * z - 1.3e-5 * x * y + 0.5e-5 * y * z * x + 0.8e-5 * z * y,
        ]
    };
    // Its gradient, `g[a][d] = ∂F_a/∂ξ_d`, written out by hand rather than differenced.
    let grad = |p: [f64; 3]| -> [[f64; 3]; 3] {
        let (x, y, z) = (p[0], p[1], p[2]);
        [
            [
                1.0e-4 + 2.0e-5 * y + 0.7e-5 * y * z,
                2.0e-5 * x - 3.0e-5 * z + 0.7e-5 * x * z,
                -3.0e-5 * y + 0.7e-5 * x * y,
            ],
            [1.1e-5 * z + 0.9e-5 * y, -0.6e-4 + 0.9e-5 * x, 1.1e-5 * x],
            [
                -1.3e-5 * y + 0.5e-5 * y * z,
                -1.3e-5 * x + 0.5e-5 * z * x + 0.8e-5 * z,
                0.4e-4 + 0.5e-5 * y * x + 0.8e-5 * y,
            ],
        ]
    };
    let free = |at: [usize; 3]| 1.0e-5 * (1.0 + at[0] as f64 + 2.0 * at[1] as f64);

    for counts in [(3, 2, 1), (1, 3, 2), (2, 1, 3)] {
        let mut b = block(counts);
        let middle = |i: usize, j: usize, k: usize| {
            [i, j, k][[counts.0, counts.1, counts.2]
                .iter()
                .position(|n| *n == 3)
                .unwrap()]
                == 1
        };
        assert!(b.fill(Elastic::steel(), middle) > 0);
        b.prescribe_boundary(|p| {
            let q = p.to_si() / DX;
            let u = f([q.x, q.y, q.z]);
            LengthVec::from_si(glam::DVec3::new(u[0], u[1], u[2]) * DX)
        });
        assert_eq!(
            b.free_dofs(),
            0,
            "a block one element thick has no interior"
        );
        b.stress_free_strain(|i, j, k| free([i, j, k]));
        assert!(b.solve(1e-12), "nothing is free, so nothing is solved");

        let expected = |at: [usize; 3]| {
            let g = grad([at[0] as f64 + 0.5, at[1] as f64 + 0.5, at[2] as f64 + 0.5]);
            let e0 = free(at);
            // From the predicate the block was filled with, not from the block.
            let (lambda, mu) = lame(if middle(at[0], at[1], at[2]) {
                Elastic::steel()
            } else {
                Elastic::aluminium_6061()
            });
            let (exx, eyy, ezz) = (g[0][0] - e0, g[1][1] - e0, g[2][2] - e0);
            let tr = exx + eyy + ezz;
            [
                lambda * tr + 2.0 * mu * exx,
                lambda * tr + 2.0 * mu * eyy,
                lambda * tr + 2.0 * mu * ezz,
                mu * (g[1][2] + g[2][1]),
                mu * (g[2][0] + g[0][2]),
                mu * (g[0][1] + g[1][0]),
            ]
        };
        // Scaled by a stress the field actually reaches, so the bound is relative to something.
        let scale = 2.0e11 * 1.0e-4;
        let (d, at) = worst(&b, expected, scale);
        println!("  {counts:?}: worst {d:.3e} of {scale:.1e} Pa, at {at:?}");
        // Eight nodal terms of either sign, a subtraction and a modulus product, each rounded once:
        // measured 7.5e-16, three ulps, so 1e-14 is arithmetic's room and not a solver's; a misread
        // element, material or component is 1e-2 or more.
        assert!(d <= 1e-14, "{counts:?}: {d:.3e} at {at:?}");
    }
}

/// **A uniaxial pull carries the traction in every element, and its von Mises stress is the
/// traction.** Equilibrium alone fixes it, so it holds whatever the element's strains are.
#[test]
fn a_pulled_block_carries_the_traction_in_every_element() {
    for counts in [(2, 2, 2), (4, 3, 5)] {
        let mut b = block(counts);
        b.roller(Face::XLow);
        b.roller(Face::YLow);
        b.roller(Face::ZLow);
        b.pull(Face::XHigh, Pressure::from_si(LOAD));
        assert!(b.solve(1e-12), "residual {:.3e}", b.residual());
        let (d, at) = worst(&b, |_| [LOAD, 0.0, 0.0, 0.0, 0.0, 0.0], LOAD);
        println!("  {counts:?}: worst {d:.3e} of the load, at {at:?}");
        assert!(d <= 1e-10, "{counts:?}: {d:.3e} at {at:?}");
        let (peak, _) = b.peak_von_mises();
        assert!(
            (peak.to_si() / LOAD - 1.0).abs() <= 1e-10,
            "peak {:.12e}",
            peak.to_si()
        );
    }
}

/// **A confined column carries `ν/(1−ν)` of its axial stress sideways**, and its von Mises stress is
/// `(1−2ν)/(1−ν)` of it — a number no uniaxial case can give.
#[test]
fn a_confined_column_pushes_on_its_walls() {
    let m = Elastic::aluminium_6061();
    let nu = m.poisson_ratio;
    let mut b = block((3, 3, 4));
    for face in [Face::XLow, Face::XHigh, Face::YLow, Face::YHigh, Face::ZLow] {
        b.roller(face);
    }
    b.press(Face::ZHigh, Pressure::from_si(LOAD));
    assert!(b.solve(1e-12), "residual {:.3e}", b.residual());
    let side = -LOAD * nu / (1.0 - nu);
    let (d, at) = worst(&b, |_| [side, side, -LOAD, 0.0, 0.0, 0.0], LOAD);
    println!("  confined: worst {d:.3e} of the load, at {at:?}");
    assert!(d <= 1e-10, "{d:.3e} at {at:?}");
    let vm = b.stress_at(1, 1, 2).unwrap().von_mises().to_si();
    let want = LOAD * (1.0 - 2.0 * nu) / (1.0 - nu);
    assert!(
        (vm / want - 1.0).abs() <= 1e-9,
        "{vm:.9e} against {want:.9e}"
    );
}

/// **Pressed equally from every side, a body carries the pressure and no distortion at all.**
#[test]
fn hydrostatic_pressure_is_no_distortion() {
    let mut b = block((3, 4, 2));
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    for face in [Face::XHigh, Face::YHigh, Face::ZHigh] {
        b.press(face, Pressure::from_si(LOAD));
    }
    assert!(b.solve(1e-12), "residual {:.3e}", b.residual());
    let (d, at) = worst(&b, |_| [-LOAD, -LOAD, -LOAD, 0.0, 0.0, 0.0], LOAD);
    assert!(d <= 1e-10, "{d:.3e} at {at:?}");
    let (peak, at) = b.peak_von_mises();
    println!(
        "  hydrostatic: peak von Mises {:.3e} of the pressure, at {at:?}",
        peak.to_si() / LOAD
    );
    assert!(
        peak.to_si() <= 1e-10 * LOAD,
        "{:.3e} Pa at {at:?}",
        peak.to_si()
    );
    let mean = b.stress_at(1, 2, 1).unwrap().mean().to_si();
    assert!((mean / -LOAD - 1.0).abs() <= 1e-10, "mean {mean:.9e}");
}

/// **Simple shear carries `Gγ` on one pair of faces and nothing else**, so its von Mises stress is
/// `√3·Gγ`: the factor that makes a metal yield in shear at `σy/√3`.
#[test]
fn simple_shear_carries_g_gamma() {
    let m = Elastic::aluminium_6061();
    let gamma = 1.0e-4;
    let mut b = block((3, 3, 3));
    b.prescribe_boundary(|p| LengthVec::from_si(glam::DVec3::new(0.0, 0.0, gamma * p.to_si().x)));
    assert!(b.solve(1e-14), "residual {:.3e}", b.residual());
    let tau = m.shear_modulus().to_si() * gamma;
    let (d, at) = worst(&b, |_| [0.0, 0.0, 0.0, 0.0, tau, 0.0], tau);
    println!("  shear: worst {d:.3e} of tau, at {at:?}");
    assert!(d <= 1e-10, "{d:.3e} at {at:?}");
    let (peak, _) = b.peak_von_mises();
    assert!((peak.to_si() / (3.0f64.sqrt() * tau) - 1.0).abs() <= 1e-10);
}

/// **A body free to expand carries nothing, and one that cannot carries `−3Kε₀` on every axis**, with
/// no distortion either way. The second is why a uniformly heated, fully held body never yields under
/// J2 however hot it gets: its stress is all pressure.
#[test]
fn a_stress_free_strain_is_stress_only_where_something_resists() {
    let e0 = 2.0e-3;
    let mut free = block((3, 2, 4));
    free.roller(Face::XLow);
    free.roller(Face::YLow);
    free.roller(Face::ZLow);
    free.stress_free_strain(|_, _, _| e0);
    assert!(free.solve(1e-13), "residual {:.3e}", free.residual());
    let k = Elastic::aluminium_6061().bulk_modulus().to_si();
    let scale = 3.0 * k * e0;
    let (d, at) = worst(&free, |_| [0.0; 6], scale);
    println!("  free: worst {d:.3e} of 3K e0, at {at:?}");
    assert!(d <= 1e-10, "{d:.3e} at {at:?}");

    let mut held = block((3, 2, 4));
    for face in [
        Face::XLow,
        Face::XHigh,
        Face::YLow,
        Face::YHigh,
        Face::ZLow,
        Face::ZHigh,
    ] {
        held.clamp(face);
    }
    held.stress_free_strain(|_, _, _| e0);
    assert!(held.solve(1e-13), "residual {:.3e}", held.residual());
    let (d, at) = worst(&held, |_| [-scale, -scale, -scale, 0.0, 0.0, 0.0], scale);
    assert!(d <= 1e-12, "held: {d:.3e} at {at:?}");
    let (peak, at) = held.peak_von_mises();
    assert!(
        peak.to_si() <= 1e-12 * scale,
        "held: {:.3e} Pa at {at:?}",
        peak.to_si()
    );
}

/// **Through a laminate the axial stress is continuous and the sideways stress is each layer's own**,
/// and the peak von Mises stress is found in the layer that carries it.
///
/// Confined sideways and pressed along the stacking axis, each layer is in uniaxial strain: the
/// axial stress is the pressure in every layer — equilibrium — and the lateral stress is
/// `λᵢ/(λᵢ+2μᵢ)` of it, which differs between aluminium and steel. The von Mises stress is
/// `2μᵢ/(λᵢ+2μᵢ)` of the pressure, larger in steel (ν 0.30) than in aluminium (ν 0.33).
#[test]
fn a_laminate_carries_one_axial_stress_and_two_lateral_ones() {
    let mut b = block((2, 2, 8));
    assert_eq!(b.fill(Elastic::steel(), |_, _, k| k % 2 == 1), 16);
    for face in [Face::XLow, Face::XHigh, Face::YLow, Face::YHigh, Face::ZLow] {
        b.roller(face);
    }
    b.press(Face::ZHigh, Pressure::from_si(LOAD));
    assert!(b.solve(1e-13), "residual {:.3e}", b.residual());
    let lateral = |at: [usize; 3]| {
        let (lambda, mu) = lame(if at[2] % 2 == 1 {
            Elastic::steel()
        } else {
            Elastic::aluminium_6061()
        });
        -LOAD * lambda / (lambda + 2.0 * mu)
    };
    let (d, at) = worst(
        &b,
        |at| [lateral(at), lateral(at), -LOAD, 0.0, 0.0, 0.0],
        LOAD,
    );
    println!("  laminate: worst {d:.3e} of the load, at {at:?}");
    assert!(d <= 1e-10, "{d:.3e} at {at:?}");

    let (peak, at) = b.peak_von_mises();
    let (lambda, mu) = lame(Elastic::steel());
    let want = LOAD * 2.0 * mu / (lambda + 2.0 * mu);
    assert!(at[2] % 2 == 1, "the peak is in the steel: {at:?}");
    assert!(
        (peak.to_si() / want - 1.0).abs() <= 1e-9,
        "{:.9e} against {want:.9e}",
        peak.to_si()
    );
    // And the reading is the same number.
    let reading = b
        .readings()
        .into_iter()
        .find(|r| r.label == "peak von Mises")
        .expect("a block reports its peak stress");
    assert_eq!(reading.value, peak.to_si());
    assert_eq!(reading.unit, "Pa");
}

/// **One element gone wrong is the peak**, not skipped by the comparison that finds it: a NaN
/// stress-free strain in one element leaves the others finite, and the peak names that element.
#[test]
fn a_nan_in_one_element_is_the_peak() {
    let mut b = block((3, 2, 4));
    b.clamp(Face::ZLow);
    b.stress_free_strain(|i, j, k| {
        if (i, j, k) == (1, 0, 2) {
            f64::NAN
        } else {
            1.0e-3
        }
    });
    // The solve does not converge on a NaN load, and is not asked to; the stress is read anyway.
    b.solve(1e-12);
    assert!(
        b.stress_at(0, 0, 0)
            .unwrap()
            .von_mises()
            .to_si()
            .is_finite(),
        "the others are finite, or this tests nothing"
    );
    let (peak, at) = b.peak_von_mises();
    assert!(peak.to_si().is_nan(), "peak {:.3e} at {at:?}", peak.to_si());
    assert_eq!(at, [1, 0, 2]);
}

/// An element the block does not have has no stress, rather than a neighbour's.
#[test]
fn an_element_outside_the_block_has_no_stress() {
    let b = block((2, 3, 4));
    assert!(b.stress_at(1, 2, 3).is_some());
    assert!(b.stress_at(2, 0, 0).is_none());
    assert!(b.stress_at(0, 3, 0).is_none());
    assert!(b.stress_at(0, 0, 4).is_none());
}
