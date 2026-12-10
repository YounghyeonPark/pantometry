//! A crack along a plane of the grid, and the energy its growth releases.
//!
//! # A crack is a symmetry plane let go of
//!
//! A body that is symmetric about a plane, and loaded symmetrically, opens a crack on that plane
//! in mode I: its two faces move apart by equal amounts and slide over each other not at all. Half
//! the body is then the whole problem, with a [`roller`](Block::roller) on the plane — material on
//! the other side stops the normal motion — everywhere the plane is still bonded, and nothing at
//! all where it is cracked. That is all [`crack`](Block::crack) does: the roller over the bonded
//! part, none over the cracked part, and a record of where the one becomes the other.
//!
//! So the crack runs only along a plane of the grid and its front only along a line of nodes,
//! straight across the body. A crack that chooses its own path would need a mesh that follows it,
//! and this workspace generates none.
//!
//! # The energy release rate
//!
//! What the body gives up per unit of new crack area, `G = −dΠ/dA` — the quantity Griffith's
//! criterion compares with a toughness. It is read by **crack closure** (Irwin 1957; Rybicki and
//! Kanninen 1977): the work it would take to close the crack again over one row of cells is half
//! the force that holds the front shut times the opening that row would have, and on a uniform grid
//! the opening the next row *will* have is the one the row behind the front has now. One solve, no
//! second crack length. See [`energy_release_rate`](Block::energy_release_rate) for what the
//! approximation costs and where it is exact.

use super::Block;
use crate::{Axis, EnergyReleaseRate, Face};
use pantometry_units::Length;

/// Where a crack is: the face it opens on, the axis it runs along, and how many cells of that
/// face, from its low end, are cracked.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Crack {
    pub(super) face: Face,
    pub(super) toward: Axis,
    pub(super) length: usize,
}

impl Block {
    /// Open a crack on `face`, running along `toward` from the face's low end for `length` cells,
    /// and hold the rest of the face as a [`roller`](Block::roller): half of a body symmetric about
    /// that face, cracked across its whole width. See the module's docs.
    ///
    /// The nodes of the face whose index along `toward` is below `length` are let go along the
    /// face's normal; the rest, from the **front** at index `length` on, are held there at zero. It
    /// replaces whatever held that component on the face before, and any crack set before. The two
    /// other components are left as they were — a crack in mode I does not slide.
    ///
    /// `false`, and nothing changed, when `toward` is the face's own normal, when `length` is zero
    /// — no crack, which is [`roller`](Block::roller) — or when it would put the front at the
    /// last node or past it: at the face's far edge the front is the edge of the body, a crack
    /// through it, and whatever holds the face there would close it with its own force.
    pub fn crack(&mut self, face: Face, toward: Axis, length: usize) -> bool {
        let axis = face.axis();
        let along = toward.index();
        let nodes = [self.nodes.0, self.nodes.1, self.nodes.2];
        if along == axis || length == 0 || length + 1 >= nodes[along] {
            return false;
        }
        for (i, j, k) in self.face_nodes(face) {
            let n = self.node(i, j, k);
            self.held[3 * n + axis] = [i, j, k][along] >= length;
            self.value[3 * n + axis] = 0.0;
        }
        self.crack = Some(Crack {
            face,
            toward,
            length,
        });
        self.invalidate();
        true
    }

    /// How long the crack [`crack`](Block::crack) opened is, or `None` for a body with none.
    pub fn crack_length(&self) -> Option<Length> {
        self.crack
            .map(|c| Length::from_si(c.length as f64 * self.dx))
    }

    /// The energy release rate at the crack's front, in joules per square metre of crack: what the
    /// **whole** body — both halves of the symmetric one this block is half of — would give up per
    /// unit area if the crack grew, averaged across the front.
    ///
    /// Read by crack closure in one solve: `G = Σ F·v / (Δa·b)`, over the nodes of the front, of
    /// the force `F` that holds each one shut and the opening `v` of the node behind it, with `Δa`
    /// one cell and `b` the front's width. Half the force times the full opening `2v` the two
    /// halves would have, which is where the `½` of crack closure went.
    ///
    /// It takes the opening the front will have once it moves to be the one the row behind it has
    /// now. Where the field around the front only moves with it — a crack long against the body's
    /// depth, in a strip loaded the same all along — that is exact; elsewhere it is the error of the
    /// grid, and goes as the cell does: in a double cantilever beam, 4.6% short of the energy one
    /// cell of growth releases at two cells through an arm, 2.3% at four, 1.2% at eight.
    ///
    /// The force read at a node of the front is everything that holds it, so a support on another
    /// face that also holds the front along the normal — a clamp on a side the front ends at — adds
    /// its force to the closing one. A roller on a side holds only that side's own normal, and the
    /// tangential components of the cracked face are the caller's: a crack face held in its own
    /// plane is not free of traction, and nothing here says so.
    ///
    /// `None` for a body with no crack; for one whose last solve did not
    /// [converge](Block::converged), because a closing force read from a displacement that is not
    /// an equilibrium is not one; for one whose face is no longer held as the crack holds it —
    /// every node behind the front free along the normal, every node from the front on held
    /// there — because something held or let go of a node of it since: a crack whose
    /// mouth a clamp has shut again is not this crack; and for a body this is not the energy
    /// release rate of — one of finite [kinematics](Block::set_kinematics), or one that can
    /// [yield](Block::set_yield) or [creep](Block::set_creep), where the energy a crack releases
    /// is not the elastic energy alone and `G` is not the quantity a toughness is compared with.
    pub fn energy_release_rate(&self) -> Option<EnergyReleaseRate> {
        let c = self.crack?;
        if !self.converged || self.is_finite() || self.can_flow() || self.can_creep() {
            return None;
        }
        let axis = c.face.axis();
        let along = c.toward.index();
        let normal = c.face.normal();
        let nodes = self.face_nodes(c.face);
        for &(i, j, k) in &nodes {
            let n = 3 * self.node(i, j, k) + axis;
            let bonded = [i, j, k][along] >= c.length;
            if self.held[n] != bonded {
                return None;
            }
        }
        let forces = self.support_forces(c.face);
        let mut released = 0.0;
        for (&(i, j, k), (_, force)) in nodes.iter().zip(forces) {
            let mut behind = [i, j, k];
            if behind[along] != c.length {
                continue;
            }
            behind[along] -= 1;
            let back = self.node(behind[0], behind[1], behind[2]);
            // The force that holds the front shut pulls the body toward the plane, along the
            // outward normal; the opening is away from it, against the normal.
            let closing = force.dot(normal);
            let opening = -self.u[3 * back + axis] * normal[axis];
            released += closing * opening;
        }
        let counts = [self.counts.0, self.counts.1, self.counts.2];
        let width = counts[3 - axis - along] as f64 * self.dx;
        Some(EnergyReleaseRate::from_si(released / (self.dx * width)))
    }
}
