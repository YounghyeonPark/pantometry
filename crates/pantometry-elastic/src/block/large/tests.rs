//! What a finite body reads against what it carries, from inside the block.

use super::Kinematics;
use crate::element::CORNERS;
use crate::{Block, Elastic, Formulation};
use glam::{DMat3, DVec3};
use pantometry_units::{Density, Length, Pressure};

const H: f64 = 2.0e-3;

/// A deformation that is not affine — stretch, shear, a turn and a bulge — so `J` differs from
/// point to point and `F̄` from `F`.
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
}

/// **The stress a finite element reports is the stress its forces carry**, under each
/// formulation: `Σₙ fₙ ⊗ xₙ = Σ_q τ_q w`, the Kirchhoff stress `τ = Jσ` summed over the points,
/// which is [`Block::stress_at`] times the element's deformed volume.
///
/// Exact, not an approximation, under either: the shape functions interpolate position, so
/// `Σₙ xₙ ⊗ ∇Nₙ = F` at every point and `Σₙ P∇Nₙ ⊗ xₙ = P Fᵀ = τ`; and under the mean dilatation
/// a homogeneous variation `δu = εx` has `δF = εF` at every point, so `δJ/J = δJ̄/J̄ = tr ε`,
/// `δF̄ = εF̄`, and the forces' virial is `Σ P̄F̄ᵀ w = Σ τ̄ w`. The forces are held to their
/// energy's derivative in `element.rs`, so this ties what `stress_at` reads to the body's
/// energy: a stress read from `F` on an F-bar body misses by `9.3e-4` of the stress here,
/// measured, `10¹²` times what the identity is held to, and is asserted to miss by `1e-4`.
#[test]
fn the_stress_read_is_the_stress_the_forces_carry() {
    let material = Elastic::new(Pressure::from_si(2.0e8), 0.3, Density::from_si(1100.0)).unwrap();
    let mut read = Vec::new();
    for formulation in [Formulation::Full, Formulation::MeanDilatation] {
        let mut b = Block::new("one", (1, 1, 1), Length::from_si(H), material);
        b.set_formulation(formulation);
        assert!(b.set_kinematics(Kinematics::Finite));
        let mut places = [DVec3::ZERO; 8];
        for (c, corner) in CORNERS.iter().enumerate() {
            let x = DVec3::new(corner[0] as f64, corner[1] as f64, corner[2] as f64) * H;
            places[c] = bent(x);
            let n = b.node(corner[0], corner[1], corner[2]);
            b.u[3 * n..3 * n + 3].copy_from_slice(&(places[c] - x).to_array());
        }
        let internal = b.finite_internal(&b.u).expect("a deformation");
        let mut virial = DMat3::ZERO;
        let mut size = 0.0f64;
        for (c, corner) in CORNERS.iter().enumerate() {
            let n = b.node(corner[0], corner[1], corner[2]);
            let f = DVec3::new(
                internal.force[3 * n],
                internal.force[3 * n + 1],
                internal.force[3 * n + 2],
            );
            // Column `j` is `f xⱼ`, so entry `(i, j)` is `fᵢ xⱼ`.
            virial += DMat3::from_cols(f * places[c].x, f * places[c].y, f * places[c].z);
            size = size.max(f.length() * places[c].length());
        }
        let s = b.stress_at(0, 0, 0).expect("an element");
        let volume = (1.0 + b.finite_volume_change()) * H * H * H;
        let sigma = DMat3::from_cols(
            DVec3::new(s.xx.to_si(), s.xy.to_si(), s.zx.to_si()),
            DVec3::new(s.xy.to_si(), s.yy.to_si(), s.yz.to_si()),
            DVec3::new(s.zx.to_si(), s.yz.to_si(), s.zz.to_si()),
        ) * volume;
        let off = (0..3)
            .flat_map(|j| (0..3).map(move |i| (i, j)))
            .map(|(i, j)| (virial.col(j)[i] - sigma.col(j)[i]).abs())
            .fold(0.0f64, f64::max);
        println!(
            "{formulation:?}: virial off the stress read by {:.3e} of the largest term",
            off / size
        );
        // Sums of eight terms of up to `size`, and the stress's own sums of eight points.
        assert!(
            off <= 64.0 * f64::EPSILON * size,
            "{formulation:?}: {off:e} against terms of {size:e}"
        );
        read.push(sigma);
    }
    let gap = (0..3)
        .flat_map(|j| (0..3).map(move |i| (i, j)))
        .map(|(i, j)| (read[0].col(j)[i] - read[1].col(j)[i]).abs())
        .fold(0.0f64, f64::max);
    let scale = (0..3)
        .flat_map(|j| (0..3).map(move |i| (i, j)))
        .map(|(i, j)| read[1].col(j)[i].abs())
        .fold(0.0f64, f64::max);
    println!(
        "the two formulations read stresses {:.3e} apart",
        gap / scale
    );
    assert!(
        gap > 1e-4 * scale,
        "F and F̄ must read apart: {gap:e} of {scale:e}"
    );
}
