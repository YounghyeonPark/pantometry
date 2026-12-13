//! The fields a [`Block`] holds besides the one [`Domain::as_field`](pantometry_core::Domain::as_field)
//! nominates.
//!
//! `as_field` can name one scalar, and a block's is `|u|`: the shape it took. What an engineer opens
//! a stress analysis to read is somewhere else — the von Mises stress, where it flowed, which way it
//! moved — and until this existed none of it could be drawn or exported, only read element by
//! element through [`Block::stress_at`] and the peaks among the readings. [`Block::field`] hands any
//! of them over as a [`ScalarField`], the way `Puck::field` does for a porous bed, and
//! `pantometry_scene::sample_field` turns one into a panel.

use pantometry_core::{Lattice, ScalarField};
use pantometry_units::{LengthVec, Time};

use super::Block;
use crate::{Axis, PlasticStrain};

/// Which of a [`Block`]'s fields to sample. See [`Block::field`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Observable {
    /// One component of the displacement, in metres, at the **nodes** and trilinear between them —
    /// the field the solve produces, not a derived one. Signed, which `|u|` is not: a bar in tension
    /// and one in compression draw differently here.
    Displacement(Axis),
    /// The [von Mises stress](crate::Stress::von_mises) of each **element**'s
    /// [mean stress](Block::stress_at), in pascals.
    VonMises,
    /// The equivalent plastic strain of each element, the mean of its eight Gauss points'.
    PlasticStrain,
    /// The equivalent creep strain of each element, the mean of its eight Gauss points'.
    CreepStrain,
}

impl Observable {
    /// Every observable, in a fixed order: the three displacements, then the element fields.
    pub const ALL: [Observable; 6] = [
        Observable::Displacement(Axis::X),
        Observable::Displacement(Axis::Y),
        Observable::Displacement(Axis::Z),
        Observable::VonMises,
        Observable::PlasticStrain,
        Observable::CreepStrain,
    ];

    /// A short name for a legend or a file: `displacement x`, `von Mises`, `plastic strain`,
    /// `creep strain`.
    pub fn label(self) -> &'static str {
        match self {
            Observable::Displacement(Axis::X) => "displacement x",
            Observable::Displacement(Axis::Y) => "displacement y",
            Observable::Displacement(Axis::Z) => "displacement z",
            Observable::VonMises => "von Mises",
            Observable::PlasticStrain => "plastic strain",
            Observable::CreepStrain => "creep strain",
        }
    }

    /// Whether the values sit at the nodes or are one per element. See [`Lattice`].
    pub fn lattice(self) -> Lattice {
        match self {
            Observable::Displacement(_) => Lattice::Nodal,
            _ => Lattice::Centred,
        }
    }
}

/// One of a [`Block`]'s fields, borrowed for sampling. See [`Block::field`].
#[derive(Clone, Copy, Debug)]
pub struct BlockField<'a> {
    block: &'a Block,
    what: Observable,
}

impl Block {
    /// One of this block's fields, to sample with a [`ScalarField`]'s `at`.
    ///
    /// The element fields are **one value per element**: a position reads the element it is in,
    /// and the nearest one outside the block. Sampled at the element centres — an extent of the
    /// block's [size](Block::size) with [`elements`](Block::elements) samples, and
    /// [`Lattice::Centred`], which is what this field's `lattice` says — every sample is one
    /// element's value, exactly. The displacements are nodal and trilinear, as `|u|` is, and
    /// sampled at the nodes with [`node_counts`](Block::node_counts) samples they are the solve's
    /// own numbers.
    ///
    /// Per element rather than interpolated: a stress interpolated across the boundary between two
    /// materials draws a smooth ramp through a jump the body has, and an element's
    /// [`stress_at`](Block::stress_at) is already the mean over its volume rather than a sample.
    ///
    /// A plastic or creep strain is zero in an element whose material cannot flow or creep, and in
    /// every element of a block none of whose materials can. A von Mises stress is NaN in an element
    /// [`stress_at`](Block::stress_at) has no stress for — one turned inside out — and an
    /// equivalent strain is NaN in an element one of whose points failed its step, so a picture of a
    /// broken solve shows where rather than a smooth field around it.
    pub fn field(&self, what: Observable) -> BlockField<'_> {
        BlockField { block: self, what }
    }

    /// `value(node)` trilinearly interpolated between the nodes at a position in the block's own
    /// coordinates, clamped at the faces. `None` for a position that is not a number.
    ///
    /// Clamped rather than extrapolated: outside the body no displacement is defined, and continuing
    /// the gradient would draw material moving where there is none.
    pub(super) fn trilinear(&self, p: LengthVec, value: impl Fn(usize) -> f64) -> Option<f64> {
        let (nx, ny, nz) = self.nodes;
        let q = p.to_si() / self.dx;
        // NaN spelled out rather than folded into a comparison: a visualiser can hand one over and it
        // must not reach the cast below.
        if q.is_nan() {
            return None;
        }
        let axis = |v: f64, n: usize| -> (usize, f64) {
            let last = n.saturating_sub(1);
            if v <= 0.0 {
                return (0, 0.0);
            }
            if v >= last as f64 {
                return (last, 0.0);
            }
            let i = v.floor();
            (i as usize, v - i)
        };
        let (i, fx) = axis(q.x, nx);
        let (j, fy) = axis(q.y, ny);
        let (k, fz) = axis(q.z, nz);
        let (i1, j1, k1) = (
            (i + 1).min(nx - 1),
            (j + 1).min(ny - 1),
            (k + 1).min(nz - 1),
        );
        let at = |a: usize, b: usize, c: usize| value(self.node(a, b, c));
        let lerp = |lo: f64, hi: f64, t: f64| lo * (1.0 - t) + hi * t;
        let z0 = lerp(
            lerp(at(i, j, k), at(i1, j, k), fx),
            lerp(at(i, j1, k), at(i1, j1, k), fx),
            fy,
        );
        let z1 = lerp(
            lerp(at(i, j, k1), at(i1, j, k1), fx),
            lerp(at(i, j1, k1), at(i1, j1, k1), fx),
            fy,
        );
        Some(lerp(z0, z1, fz))
    }

    /// The element a position in the block's own coordinates is in, the nearest one for a position
    /// outside. `None` for a position that is not a number.
    fn element_of(&self, p: LengthVec) -> Option<[usize; 3]> {
        let q = p.to_si() / self.dx;
        if q.is_nan() {
            return None;
        }
        let (ex, ey, ez) = self.counts;
        // `as usize` saturates a negative to zero, and the `min` takes a far face's position — and
        // anything past it — to the last element.
        let index = |v: f64, n: usize| (v.floor() as usize).min(n - 1);
        Some([index(q.x, ex), index(q.y, ey), index(q.z, ez)])
    }
}

/// The mean of eight Gauss points' equivalent strains, NaN if any is.
fn mean_equivalent(points: &[PlasticStrain; 8]) -> f64 {
    points.iter().map(|p| p.equivalent).sum::<f64>() / 8.0
}

impl ScalarField for BlockField<'_> {
    fn lattice(&self) -> Lattice {
        self.what.lattice()
    }

    fn unit(&self) -> &'static str {
        match self.what {
            Observable::Displacement(_) => "m",
            Observable::VonMises => "Pa",
            Observable::PlasticStrain | Observable::CreepStrain => "",
        }
    }

    /// NaN for a position that is not a number: there is no element there and no value to give.
    fn at(&self, p: LengthVec, _t: Time) -> f64 {
        let b = self.block;
        if let Observable::Displacement(axis) = self.what {
            let a = axis.index();
            return b.trilinear(p, |n| b.u[3 * n + a]).unwrap_or(f64::NAN);
        }
        let Some([i, j, k]) = b.element_of(p) else {
            return f64::NAN;
        };
        match self.what {
            Observable::VonMises => b
                .stress_at(i, j, k)
                .map_or(f64::NAN, |s| s.von_mises().to_si()),
            // Both read zero for an element that cannot flow or creep: its state is held at zero,
            // and a block none of whose materials can has none, which they read as zero too.
            Observable::PlasticStrain => b
                .plastic_at(i, j, k)
                .map_or(f64::NAN, |points| mean_equivalent(&points)),
            Observable::CreepStrain => b
                .creep_at(i, j, k)
                .map_or(f64::NAN, |points| mean_equivalent(&points)),
            Observable::Displacement(_) => unreachable!("answered above"),
        }
    }
}
