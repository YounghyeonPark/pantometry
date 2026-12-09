//! A block that turns and stretches as far as it likes: the total-Lagrangian body, solved by
//! dynamic relaxation.
//!
//! # Why dynamic relaxation
//!
//! The small-strain block is linear and conjugate gradients solves it. A neo-Hookean body is not,
//! and the standard answer — Newton's method on a tangent stiffness — is an implicit solver, which
//! this workspace does not have and decided not to start having here. Dynamic relaxation (Day
//! 1965; Otter 1966) finds the same equilibrium with nothing but the internal force: give every
//! node a mass, let the out-of-balance force accelerate it, and take the motion's energy away
//! until it stops. Where it stops, the force on every free node is zero, which is the equilibrium
//! and nothing else — the masses and the damping set how fast it gets there, not where.
//!
//! # The three choices, each made for a reason
//!
//! - **The masses** are what keep a unit time step stable: central differences are stable while
//!   `Δt² λmax(M⁻¹K) ≤ 4`, and Gershgorin bounds `λmax` by the largest row sum of `|K|` over the
//!   mass. So each node's mass is half its row sum of the small-strain `|K|` — a factor of two of
//!   margin. A body pressed hard stiffens past that, and the run says so (next point).
//! - **The damping is kinetic** (Cundall 1976): no damping coefficient, the motion is let run and
//!   every time its kinetic energy passes a peak the body is put back where the peak was and
//!   stopped. Along the way the potential `Π = W − f·u` can only fall, so between two stops it
//!   **must** have fallen; when it has not, the integration has gone unstable, the masses double,
//!   and the run goes back to the last stop. That is the stiffening a pressed body does, found by
//!   measurement rather than bounded in advance.
//! - **The loads arrive in steps**. A prescribed motion moves the held nodes and not, at first,
//!   their neighbours; moved too far at once, the layer of elements between them turns inside out
//!   and has no energy at all. Each solve goes from the state it finds — whose loads are the
//!   internal force it is in balance with — toward the loads and holds it is given, the whole way
//!   if it can, and in halves wherever an element turns inside out or a step does not settle.
//!   A held motion is followed along the straight line in **displacement**, so a hold that turns
//!   the body is reached through `½(I + R)X` halfway, which a turn by `θ` shrinks across its axis
//!   by `cos(θ/2)`: a cube turned 179° by its boundary arrives at the rigid turn, and one turned
//!   180° is flat halfway and is refused.
//!
//! Every one of those is deterministic: the masses from the stiffness, the stops from a
//! comparison, the steps from halving.

use super::Block;
use crate::element::{
    displacement_gradient, finite_force, finite_points, point_weight, shape_gradients, CORNERS, DOF,
};
use crate::finite::volume_change;
use crate::{NeoHookean, Stress};
use pantometry_units::Pressure;

/// What a [`Block`] reads its strain as.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Kinematics {
    /// `ε = ½(∇u + ∇uᵀ)` and Hooke's law: the linear body, solved by conjugate gradients. The
    /// default, and what every result before this option was.
    #[default]
    Small,
    /// `F = I + ∇u` and the [`NeoHookean`] solid of each element's material, integrated over the
    /// body as it was built: right at any rotation and any stretch an element survives, and solved
    /// by dynamic relaxation. See [`Block::set_kinematics`].
    Finite,
}

/// The shortest step toward the loads a solve takes before it is refused: a step of `2⁻²⁰` of the
/// way that still turns an element inside out is a load the body cannot take.
const SMALLEST_STEP: f64 = 1.0 / (1u32 << 20) as f64;

/// How many ulps of the terms it sums the out-of-balance force may keep and be in balance: one.
/// The terms are bounded generously — every entry of `P` by the size of all its terms, and what
/// `H`'s own rounding moves `P` by through `|∂P/∂H|` — so that one constant serves every body.
///
/// Measured where it is the floor, by relaxing with none at a tolerance nothing reaches and
/// reading where the out-of-balance force stops falling: 0.004 to 0.036 ulps of those terms, over
/// the last steps of a 2×2×2 cube turned 179° at `ν` of 0.3 and of 0.499, bars of 8 and 32 cells
/// turned 90°, and a cantilever under tip loads of `1e-4`, `1e-9` and `1e-13` of `E`. One is a
/// factor of 27 above the highest. A bound of `F`'s terms in place of `H`'s, with nothing for what
/// `H`'s rounding moves `P` by, had the same cube between 8.2 and 9.6 and the cantilever between
/// 0.35 and 1.4: no one constant would have served both, and a cube at `ν = 0.499` turned 179° was
/// refused.
const ROUNDING: f64 = 1.0;

/// How many times the masses may double before an increment is given up: `2³⁰` is far past any
/// stiffening a body that still has an energy can do.
const DOUBLINGS: u32 = 30;

impl Block {
    /// What the block reads its strain as. [`Kinematics::Small`] unless
    /// [`set_kinematics`](Block::set_kinematics) said otherwise.
    pub fn kinematics(&self) -> Kinematics {
        self.kinematics
    }

    /// Read every element's strain as `kinematics` says.
    ///
    /// [`Kinematics::Finite`] makes each element the compressible [`NeoHookean`] solid of its
    /// material, with `F = I + ∇u` at each Gauss point, and [`solve`](Block::solve) a dynamic
    /// relaxation — see the module notes in the source for how and why. Everything a small-strain
    /// body reports still means what it says, now for the body as it moved:
    /// [`stress_at`](Block::stress_at) is the Cauchy stress averaged over the element as it now
    /// stands, [`strain_energy`](Block::strain_energy) is `∫W dV`, a
    /// [`reaction`](Block::reaction) is the internal force the holds balance, and
    /// [`moment`](Block::moment) is of those forces where the nodes went, about the face's centre
    /// where it was built.
    ///
    /// **Not** [`energy_balance`](Block::energy_balance), which is Clapeyron's theorem — a linear
    /// body's — and is NaN for this one.
    ///
    /// [`Formulation::MeanDilatation`](crate::Formulation::MeanDilatation) means at finite strain
    /// what it means at small: every point's shape change its own and its volume change the
    /// element's, as `F̄ = (J̄/J)^⅓ F` (F-bar), which is the small-strain element at small
    /// displacement. A finite body locks as the small one does — pure bending at `ν = 0.499`
    /// stored 3.6 times the closed form's energy on four elements a side under
    /// [`Formulation::Full`](crate::Formulation::Full) at either kinematics, measured — and this is
    /// what is for it.
    ///
    /// `false`, and nothing changed, for `Finite` on a block that cannot be one yet: a material
    /// that [yields](Block::set_yield) or [creeps](Block::set_creep), or a
    /// [stress-free strain](Block::stress_free_strain). Each of those is an additive split of the
    /// strain, a small-strain statement, and a large-deformation body needs its own. After this,
    /// [`set_yield`](Block::set_yield) and [`set_creep`](Block::set_creep) are refused; the
    /// one that cannot be — a stress-free strain set later — makes the next solve refused rather
    /// than answered with a mix.
    ///
    /// Why it was refused is [`small_strain_only`](Block::small_strain_only), by name, and a solve
    /// refused for one is [`refusal`](Block::refusal)'s first case.
    pub fn set_kinematics(&mut self, kinematics: Kinematics) -> bool {
        if kinematics == Kinematics::Finite && !self.small_strain_only().is_empty() {
            return false;
        }
        if kinematics != self.kinematics {
            self.kinematics = kinematics;
            self.invalidate();
        }
        true
    }

    /// What this block carries that only a small-strain body can, each by name — "a yield
    /// strength", "creep", "a stress-free strain" — in that order, and empty
    /// for none. What [`set_kinematics`](Block::set_kinematics) refuses
    /// [`Kinematics::Finite`] for, asked of any block.
    pub fn small_strain_only(&self) -> Vec<&'static str> {
        let mut out = Vec::new();
        if self.can_flow() {
            out.push("a yield strength");
        }
        if self.can_creep() {
            out.push("creep");
        }
        if self.eigen.iter().any(|e| *e != 0.0) {
            out.push("a stress-free strain");
        }
        out
    }

    pub(super) fn is_finite(&self) -> bool {
        self.kinematics == Kinematics::Finite
    }

    /// The internal force of every degree of freedom at displacement `x` and the body's stored
    /// energy there, each beside the size of the terms it sums: each element's [`finite_force`]
    /// gathered and summed. `None` if any point of any element is turned inside out.
    pub(super) fn finite_internal(&self, x: &[f64]) -> Option<Internal> {
        let gradients = shape_gradients(self.dx);
        let weight = point_weight(self.dx);
        let solids: Vec<NeoHookean> = self.materials.iter().map(|m| NeoHookean::new(*m)).collect();
        let mut out = Internal {
            force: vec![0.0; x.len()],
            force_size: vec![0.0; x.len()],
            energy: 0.0,
            energy_size: 0.0,
        };
        let (ex, ey, _) = self.counts;
        for e in 0..self.which.len() {
            let ue = self.gather(x, e);
            let which = self.which[e] as usize;
            let formulation = self.formulation_of(which);
            let element = finite_force(&gradients, weight, &solids[which], formulation, &ue)?;
            out.energy += element.energy;
            out.energy_size += element.energy_size;
            let (i, j, k) = (e % ex, (e / ex) % ey, e / (ex * ey));
            for (c, corner) in CORNERS.iter().enumerate() {
                let n = self.node(i + corner[0], j + corner[1], k + corner[2]);
                for a in 0..3 {
                    out.force[3 * n + a] += element.force[3 * c + a];
                    out.force_size[3 * n + a] += element.force_size[3 * c + a];
                }
            }
        }
        Some(out)
    }

    /// `∫J dV / V − 1`: how much bigger the body is than it was built, at the Gauss points the
    /// energy is integrated at. NaN if an element is turned inside out.
    pub(super) fn finite_volume_change(&self) -> f64 {
        let gradients = shape_gradients(self.dx);
        let mut sum = 0.0;
        for e in 0..self.which.len() {
            let ue = self.gather(&self.u, e);
            for grad in &gradients {
                // `J − 1` summed, not `J`: a small change is not read through the ones.
                match volume_change(displacement_gradient(grad, &ue).0) {
                    Some(change) => sum += change,
                    None => return f64::NAN,
                }
            }
        }
        sum / (8 * self.which.len()) as f64
    }

    /// The Cauchy stress of element `e`, averaged over the element **as it now stands**:
    /// `Σ σJ / Σ J` over its eight points, each point's share of the deformed volume, and each
    /// point's `F̄` under the mean dilatation. `None` for an element turned inside out.
    pub(super) fn finite_stress(&self, e: usize) -> Option<Stress> {
        let ue = self.gather(&self.u, e);
        let which = self.which[e] as usize;
        let solid = NeoHookean::new(self.materials[which]);
        let (mut sum, mut volume) = ([0.0f64; 6], 0.0);
        let points = finite_points(&shape_gradients(self.dx), &ue, self.formulation_of(which))?;
        for point in points {
            let h = point.h;
            let j = 1.0 + volume_change(h)?;
            let s = solid.cauchy_gradient(h)?;
            for (acc, c) in sum.iter_mut().zip([s.xx, s.yy, s.zz, s.yz, s.zx, s.xy]) {
                *acc += c.to_si() * j;
            }
            volume += j;
        }
        let p = |v: f64| Pressure::from_si(v / volume);
        Some(Stress {
            xx: p(sum[0]),
            yy: p(sum[1]),
            zz: p(sum[2]),
            yz: p(sum[3]),
            zx: p(sum[4]),
            xy: p(sum[5]),
        })
    }

    /// Half each degree of freedom's row sum of the small-strain `|K|`: the mass a unit time step
    /// is stable with, by Gershgorin, with a factor of two to spare.
    fn relaxation_masses(&self) -> Vec<f64> {
        let mut m = vec![0.0; self.u.len()];
        let (ex, ey, _) = self.counts;
        for e in 0..self.which.len() {
            let ke = &self.kes[self.which[e] as usize];
            let (i, j, k) = (e % ex, (e / ex) % ey, e / (ex * ey));
            for a in 0..DOF {
                let c = CORNERS[a / 3];
                let n = self.node(i + c[0], j + c[1], k + c[2]);
                let row: f64 = ke[a * DOF..(a + 1) * DOF].iter().map(|v| v.abs()).sum();
                m[3 * n + a % 3] += 0.5 * row;
            }
        }
        m
    }

    /// The large-deformation solve: from the state the body is in toward the loads and holds it
    /// has, in steps that halve where they must. See the module notes.
    pub(super) fn solve_finite(&mut self, tolerance: f64, max_iterations: usize) -> bool {
        self.iterations = 0;
        if !self.small_strain_only().is_empty() {
            self.converged = false;
            self.residual = f64::NAN;
            return false;
        }
        let Some(Internal {
            force: start_force, ..
        }) = self.finite_internal(&self.u)
        else {
            self.converged = false;
            self.residual = f64::NAN;
            return false;
        };
        // Where the body is, as a load: on a free degree of freedom the internal force is what it
        // is in balance with if the last solve converged, and a consistent start if it did not.
        let from_load: Vec<f64> = (0..self.u.len())
            .map(|i| {
                if self.held[i] {
                    self.load[i]
                } else {
                    start_force[i]
                }
            })
            .collect();
        let from_x = self.u.clone();
        let masses = self.relaxation_masses();
        let mut x = from_x.clone();
        let (mut done, mut step) = (0.0f64, 1.0f64);
        let mut budget = max_iterations;
        while done < 1.0 {
            let to = (done + step).min(1.0);
            let mut trial = x.clone();
            let mut load = vec![0.0; x.len()];
            for i in 0..x.len() {
                if self.held[i] {
                    trial[i] = from_x[i] + to * (self.value[i] - from_x[i]);
                }
                load[i] = from_load[i] + to * (self.load[i] - from_load[i]);
            }
            match self.relax(trial, &load, &masses, tolerance, &mut budget) {
                Relaxed::Settled(settled) => {
                    x = settled;
                    done = to;
                    step *= 2.0;
                }
                // What is refused is a step of `2⁻²⁰` of the way, not twenty halvings: counted,
                // they add up along a long path whose every step settled, and a bar of 32
                // elements held and pressed to 0.6 was refused that way, and one of 24 was not.
                Relaxed::Stopped(_) if step > SMALLEST_STEP => {
                    step *= 0.5;
                }
                outcome => {
                    // The last state that settled is kept: shaped like an answer, and
                    // `converged` false says it is not one.
                    if let Relaxed::Stopped(why) = outcome {
                        self.stopped = Some((done, why));
                    }
                    self.u = x;
                    self.converged = false;
                    return false;
                }
            }
        }
        self.u = x;
        self.converged = true;
        true
    }

    /// Relax from `x`, with its held degrees of freedom where they are, under `load`, until the
    /// out-of-balance force is within `tolerance` of the larger of the loads and the internal
    /// force — or within what rounding the internal force leaves, whichever is larger.
    ///
    /// The second because a body moved by its holds alone has no loads, and once it has settled
    /// its internal force is rounding too: a block turned as a whole settled to forces of `1e-17`
    /// and read a relative residual of 0.97 against them, measured. What rounding leaves is
    /// [`ROUNDING`] ulps of the terms each force sums — `|P||∇N|w` over every point that touches
    /// it — and those terms are the stress inside the elements, not the net force that is left of
    /// them.
    ///
    /// Not the out-of-balance force the relaxation started from, which this read before: that is
    /// how far the start was from balance, and relative to it a step that began far away settled
    /// early — a block pressed to `0.66668` stopped with its stress `1.5e-5` from the closed form at
    /// a tolerance of `1e-10`, measured.
    ///
    /// [`Block::residual`] reads the out-of-balance force over the larger of the loads, the internal
    /// force and the rounding floor over `tolerance`, so that it is at most `tolerance` exactly
    /// when this settles.
    fn relax(
        &mut self,
        start: Vec<f64>,
        load: &[f64],
        masses: &[f64],
        tolerance: f64,
        budget: &mut usize,
    ) -> Relaxed {
        let potential = |at: &Internal, x: &[f64]| -> (f64, f64) {
            // `Π = W − f·u` and the size of its terms, for the slack a comparison of two of them
            // must allow: each carries a few ulps of what it sums — `W` of its own terms, which a
            // body that has only turned has at `3μ/2` per unit volume while `W` itself is zero.
            let mut work = 0.0;
            let mut size = at.energy_size;
            for i in 0..x.len() {
                if !self.held[i] {
                    work += load[i] * x[i];
                    size += (load[i] * x[i]).abs();
                }
            }
            (at.energy - work, 16.0 * f64::EPSILON * size)
        };
        // The out-of-balance force on the free degrees of freedom, and the scale it is read
        // against.
        let out_of_balance = |at: &Internal| -> (f64, f64) {
            let (mut out, mut loads, mut inside, mut rounding) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for i in 0..at.force.len() {
                loads += load[i] * load[i];
                inside += at.force[i] * at.force[i];
                if !self.held[i] {
                    let gap = load[i] - at.force[i];
                    out += gap * gap;
                    rounding += at.force_size[i] * at.force_size[i];
                }
            }
            let floor = ROUNDING * f64::EPSILON * rounding.sqrt();
            let scale = loads.sqrt().max(inside.sqrt()).max(floor / tolerance);
            (out.sqrt(), scale.max(f64::MIN_POSITIVE))
        };
        let mut scale_of_mass = 1.0;
        let mut doublings = 0;
        let Some(first) = self.finite_internal(&start) else {
            return Relaxed::Stopped(Stop::InsideOut);
        };
        // The last stop: where the run goes back to if it turns out unstable.
        let mut stop_potential = potential(&first, &start).0;
        let mut stop = (start.clone(), first.clone());
        let (mut x, mut at) = (start, first);
        let mut v = vec![0.0; x.len()];
        let mut kinetic = 0.0;
        loop {
            let (out, scale) = out_of_balance(&at);
            self.residual = out / scale;
            if self.residual <= tolerance {
                return Relaxed::Settled(x);
            }
            if self.residual.is_nan() || *budget == 0 {
                return Relaxed::OutOfBudget;
            }
            *budget -= 1;
            self.iterations += 1;
            let mut next = x.clone();
            let mut kinetic_next = 0.0;
            for i in 0..x.len() {
                if self.held[i] {
                    continue;
                }
                let m = masses[i] * scale_of_mass;
                v[i] += (load[i] - at.force[i]) / m;
                next[i] += v[i];
                kinetic_next += 0.5 * m * v[i] * v[i];
            }
            let moved = self.finite_internal(&next);
            let unstable = match &moved {
                None => true,
                Some(_) if kinetic_next < kinetic => {
                    // Past a peak: stop where the peak was, which is `x`. The potential there must
                    // be below the last stop's, or the run was not a descent.
                    let (here, slack) = potential(&at, &x);
                    if here > stop_potential + slack {
                        true
                    } else {
                        stop = (x.clone(), at.clone());
                        stop_potential = here;
                        v.fill(0.0);
                        kinetic = 0.0;
                        continue;
                    }
                }
                Some(_) => false,
            };
            if unstable {
                doublings += 1;
                if doublings > DOUBLINGS {
                    // An element turned inside out however slowly the body is moved, or the run
                    // never stopped climbing: the step toward the loads is too long, and the
                    // caller halves it. Which of the two is not told apart: only the last
                    // doubling's would be known, and a run that did both would be named for one.
                    return Relaxed::Stopped(Stop::Unsettled);
                }
                scale_of_mass *= 2.0;
                (x, at) = stop.clone();
                v.fill(0.0);
                kinetic = 0.0;
                continue;
            }
            (x, at) = (next, moved.expect("checked above"));
            kinetic = kinetic_next;
        }
    }
}

/// The whole body's internal force and stored energy, each beside the size of the terms it sums:
/// what the rounding in it is a few ulps of.
#[derive(Clone)]
pub(super) struct Internal {
    /// The internal force on each degree of freedom, N.
    pub(super) force: Vec<f64>,
    /// `Σ |P| |∇N| w` on each degree of freedom, over every element that touches it.
    pub(super) force_size: Vec<f64>,
    /// `∫W dV`, J.
    pub(super) energy: f64,
    /// The terms of the energy, each taken positive.
    pub(super) energy_size: f64,
}

/// How one relaxation ended.
enum Relaxed {
    /// In balance, at this displacement.
    Settled(Vec<f64>),
    /// The step toward the loads was too long, for this reason.
    Stopped(Stop),
    /// The iteration budget ran out, or the residual is not a number.
    OutOfBudget,
}

/// Why a step toward the loads was too long.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Stop {
    /// The holds alone, moved along the step with every free node where it was, turned an element
    /// inside out: nothing the free nodes do can undo that.
    InsideOut,
    /// The run from the step's start would not settle however heavy the masses were made: an
    /// element turned inside out on the way, or the potential rose between two stops.
    Unsettled,
}

impl Stop {
    /// What [`Block::refusal`] says of a solve that stopped for this reason.
    pub(super) fn words(self) -> &'static str {
        match self {
            Stop::InsideOut => {
                "the holds turned an element inside out however short the step toward the \
                 loads; how far toward them this solve got"
            }
            Stop::Unsettled => {
                "a step toward the loads would not settle however short or slowly taken; \
                 how far toward them this solve got"
            }
        }
    }
}

#[cfg(test)]
mod tests;
