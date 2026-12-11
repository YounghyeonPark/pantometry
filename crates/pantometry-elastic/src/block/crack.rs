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
use crate::{Axis, EnergyReleaseRate, Face, Paris};
use pantometry_units::{Energy, Length};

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

    /// How far the crack's faces have moved **through** the plane they open on, at the node behind
    /// the front where that is most, or `None` for a body with no crack or whose cracked nodes all
    /// lie on the plane or open away from it.
    ///
    /// The half body's cracked face is let go along its normal, and nothing stops it moving into
    /// the other half: a layer heated between clamps, or a face pressed toward the plane, goes
    /// through it. The two halves of the whole body would then overlap by twice this. A crack
    /// that is shut presses its faces together, which this crack does not model, so
    /// [`energy_release_rate`](Block::energy_release_rate) reads nothing for it. Read from the
    /// last solve's displacement, converged or not; a displacement that is not a number is not
    /// read as open, and is `Some` of a length that is not one either.
    pub fn crack_overlap(&self) -> Option<Length> {
        let c = self.crack?;
        let axis = c.face.axis();
        let along = c.toward.index();
        let normal = c.face.normal();
        let mut most = 0.0_f64;
        for (i, j, k) in self.face_nodes(c.face) {
            if [i, j, k][along] >= c.length {
                continue;
            }
            // Opening is away from the plane, against the outward normal, as in
            // `energy_release_rate`.
            let opening = -self.u[3 * self.node(i, j, k) + axis] * normal[axis];
            // `max` drops a NaN, which would read a field that is not a number as open.
            if opening.is_nan() {
                return Some(Length::from_si(f64::NAN));
            }
            most = most.max(-opening);
        }
        (most > 0.0).then(|| Length::from_si(most))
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
    ///
    /// And `None` for a crack that is **shut**, whose faces the solve has moved through the plane:
    /// see [`crack_overlap`](Block::crack_overlap). The closing force and the opening are each
    /// linear in the load, so their product is not: a crack pushed shut reads the same `G` as one
    /// pulled open by the same load reversed, where a shut crack in mode I releases nothing.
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
        if self.crack_overlap().is_some() {
            return None;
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

    /// Grow the crack by Griffith's criterion: while the [energy release
    /// rate](Block::energy_release_rate) at its front is at least `toughness`, the critical
    /// energy release rate `G_c` of the material it runs through, move the front one cell and
    /// [solve](Block::solve) again to `tolerance`, at the loads and holds the body has.
    ///
    /// Whether it stops is the loading's as much as the crack's. Held at a fixed opening, `G`
    /// rises with the crack more slowly than under a dead load — always — and in a specimen like
    /// the double cantilever beam it falls, so the front **arrests** where `G` drops below `G_c`:
    /// growth that is stable, and that goes on only as the opening is increased. Under a dead load
    /// `G` usually rises with the crack, and once it reaches `G_c` the front runs until the body is
    /// **severed**. A strip pulled open ahead of a long crack is the case between, where `G` does
    /// not depend on the crack's length at all.
    ///
    /// The front moves a whole cell at a time, so it stops at the first node where `G < G_c`, which
    /// is up to a cell past where a front free to stop anywhere would: the grid's length is known
    /// to a cell, and to crack closure's own first-order error in `G` besides, where that is not
    /// exact. What each cell of growth releases — the work the applied loads did through it
    /// less the strain energy gained, which at a fixed opening is all strain energy lost — is
    /// booked as [`fracture_work`](Block::fracture_work), so that [`work_in`](Block::work_in)
    /// stays what the loads put in. Only growth here is booked so: a crack made longer by
    /// [`crack`](Block::crack) and solved is a change of holds like any other, whose solve books
    /// the strain energy it changed as work taken in.
    ///
    /// `None`, and nothing changed, for a `toughness` that is not positive and finite, and for a
    /// body whose [`energy_release_rate`](Block::energy_release_rate) is `None` — it must be
    /// solved, cracked and elastic, at small strain, to start. A solve that does not converge after
    /// a cell of growth is [`Growth::Unsolved`]: the front has moved, the body is not
    /// [converged](Block::converged), and what that cell released is not booked — its solve's
    /// change of strain energy is in `work_in`, as any solve's is. A crack that shuts as it grows
    /// — its faces moved through the plane, see [`crack_overlap`](Block::crack_overlap) — releases
    /// nothing, and is [`Growth::Arrested`] there; one shut before it moves is `None`.
    pub fn grow_crack(&mut self, toughness: EnergyReleaseRate, tolerance: f64) -> Option<Growth> {
        let toughness = toughness.to_si();
        if !(toughness > 0.0 && toughness.is_finite()) {
            return None;
        }
        let mut cells = 0;
        loop {
            let Some(g) = self.energy_release_rate() else {
                // After a cell of growth the body is solved, cracked and elastic, with the holds
                // this loop set, so a crack that has shut as it grew is the one that reads no `G`:
                // it releases nothing, and the front stops. Before any, nothing has changed.
                return (cells > 0).then_some(Growth::Arrested { cells });
            };
            let g = g.to_si();
            // A `G` that is not a number says neither, and is not read as below the toughness. A
            // converged body cannot read one; this is the comparison failing on NaN, not a case.
            if g.is_nan() {
                return None;
            }
            if g < toughness {
                return Some(Growth::Arrested { cells });
            }
            match self.advance_crack(tolerance) {
                Advance::Severed => return Some(Growth::Severed { cells }),
                Advance::Unsolved => return Some(Growth::Unsolved { cells: cells + 1 }),
                Advance::Grown => cells += 1,
            }
        }
    }

    /// Move a cracked, solved body's front one cell, solve, and book what the cell released.
    fn advance_crack(&mut self, tolerance: f64) -> Advance {
        let c = self.crack.expect("a body with a G has a crack");
        let before = self.u.clone();
        let held = self.strain_energy().to_si();
        if !self.crack(c.face, c.toward, c.length + 1) {
            return Advance::Severed;
        }
        if !self.solve(tolerance) {
            return Advance::Unsolved;
        }
        // The loads are dead through the step, so what they did is themselves against the
        // displacement they moved through; a held component does not move. A stress-free
        // strain is not among them: it is no force anybody applied, and its energy is already
        // in `strain_energy`, which subtracts it — counting it here as well booked, in a strip
        // pulled open by its own shrinkage, energy nothing had put in.
        let done: f64 = (0..self.u.len())
            .map(|d| self.load[d] * (self.u[d] - before[d]))
            .sum();
        let released = done - (self.strain_energy().to_si() - held);
        // `solve` booked the strain energy gained as work taken in; the rest of the work is the
        // crack's.
        self.received += released;
        self.fractured += released;
        Advance::Grown
    }

    /// Grow the crack by fatigue, under `cycles` cycles that each take the body from no load to
    /// the loads and holds it has and back, by Paris's law: see [`Paris`]. Its front moves a cell
    /// at a time, each cell taking the cycles the law says it does, until the cycles run out, the
    /// front reaches a length where `G` is at least `toughness` — where the next peak runs it by
    /// Griffith's criterion rather than by fatigue — or the body is severed.
    ///
    /// A cycle takes on and off **every** load the body has — its tractions, its held
    /// displacements and turns, and a stress-free strain such as a temperature's — so the body at
    /// the peak is the body as given, and `G_max` is the `G` it reads. A part of the load that
    /// stays on through the cycle is a load ratio this law does not have.
    ///
    /// The cycles a cell takes are [`Paris::cycles_across`] it, on the `G` read at its two ends:
    /// the one the front stands at and the one it would stand at a cell on, which this solves
    /// for. Where `G` does not depend on the crack, as ahead of a long crack in a strip, that is
    /// exact; elsewhere it is second order in the cell, and its error is the smaller of what the
    /// grid costs: crack closure's `G` is first order in it.
    ///
    /// A cell the cycles left do not pay for is not grown, and the body is as it was before it:
    /// the front moves a whole cell or not at all, so up to a cell's cycles are left over, and
    /// [`Cycled`] says how many were spent. A caller that cycles a body in parts carries the rest
    /// into the next call, or none of them adds up to a cell. A cell that would take infinitely
    /// many — a crack whose `G` is zero, which this law never grows — is not grown either, however
    /// many cycles are given.
    ///
    /// What each cell releases is booked as [`fracture_work`](Block::fracture_work), as
    /// [`grow_crack`](Block::grow_crack) books it, so a cycle's own work — what the loads put in
    /// and take back each time — is not: the body is read at the peak of the last cycle.
    ///
    /// `None`, and nothing changed, for a `cycles` that is negative or not a number, a `toughness`
    /// that is not positive and finite, and for a body whose
    /// [`energy_release_rate`](Block::energy_release_rate) is `None` or below zero — no cycle's.
    /// A `G` below zero a cell on is a cell this law does not cross: [`Cycled::Spent`].
    pub fn grow_crack_by_cycles(
        &mut self,
        law: Paris,
        cycles: f64,
        toughness: EnergyReleaseRate,
        tolerance: f64,
    ) -> Option<Cycled> {
        let gc = toughness.to_si();
        if !(cycles >= 0.0 && gc > 0.0 && gc.is_finite()) {
            return None;
        }
        let mut g = self.energy_release_rate()?;
        if g.to_si().is_nan() {
            return None;
        }
        let (mut cells, mut spent) = (0, 0.0);
        loop {
            if g.to_si() >= gc {
                return Some(Cycled::Critical {
                    cells,
                    cycles: spent,
                });
            }
            // A cell whose start grows nothing takes endless cycles whatever its end reads, so it
            // is not solved for.
            if law.rate(g)? == 0.0 {
                return Some(Cycled::Spent {
                    cells,
                    cycles: spent,
                });
            }
            let kept = self.clone();
            match self.advance_crack(tolerance) {
                Advance::Grown => {}
                Advance::Severed => {
                    return Some(Cycled::Severed {
                        cells,
                        cycles: spent,
                    })
                }
                Advance::Unsolved => {
                    // What the cell would cost is not known, so it is not paid for: the body goes
                    // back to where the last paid cell left it.
                    *self = kept;
                    return Some(Cycled::Unsolved {
                        cells,
                        cycles: spent,
                    });
                }
            }
            let Some(next) = self.energy_release_rate() else {
                // Solved, cracked and elastic as before, so a front that reads no `G` a cell on
                // is a crack that shut there: fatigue does not grow it.
                *self = kept;
                return Some(Cycled::Shut {
                    cells,
                    cycles: spent,
                });
            };
            // A `G` a cell on that is no cycle's — below zero — grows nothing, as one of zero does:
            // a cell no number of cycles crosses.
            let cost = law
                .cycles_across(g, next, Length::from_si(self.dx))
                .unwrap_or(f64::INFINITY);
            // Neither side can be NaN: `cycles` was refused one, and `cost` is a positive sum of
            // positive finite rates' inverses, or infinite.
            if cost.is_infinite() || spent + cost > cycles {
                *self = kept;
                return Some(Cycled::Spent {
                    cells,
                    cycles: spent,
                });
            }
            spent += cost;
            cells += 1;
            g = next;
        }
    }

    /// The energy the crack's growth by [`grow_crack`](Block::grow_crack) has released, in joules:
    /// this block's, as [`strain_energy`](Block::strain_energy) is, so a whole symmetric body has
    /// released twice it. It is what a toughness turned into new crack, and with the strain energy
    /// the body holds it makes up [`work_in`](Block::work_in).
    pub fn fracture_work(&self) -> Energy {
        Energy::from_si(self.fractured)
    }
}

/// What [`grow_crack`](Block::grow_crack) did.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Growth {
    /// The front stopped where the energy release rate fell below the toughness, `cells` cells
    /// on from where it was — none, if it was below it already.
    Arrested {
        /// How many cells the front moved.
        cells: usize,
    },
    /// The front reached the last node it may stand at with the energy release rate still at
    /// least the toughness: the body comes apart. It is left there, the last cell bonded and
    /// carrying the load, because nothing here opens it: whatever reads the body after this is
    /// reading one that is no longer whole.
    Severed {
        /// How many cells the front moved.
        cells: usize,
    },
    /// The solve after the front's last move did not converge: it has moved `cells` cells, the
    /// last of them unsolved and unbooked.
    Unsolved {
        /// How many cells the front moved, the unsolved one among them.
        cells: usize,
    },
}

/// One cell of a crack's growth, taken.
enum Advance {
    Grown,
    Severed,
    Unsolved,
}

/// What [`grow_crack_by_cycles`](Block::grow_crack_by_cycles) did: in each, how many cells the
/// front moved and how many cycles those cells took, which is never more than were given.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cycled {
    /// The cycles left did not pay for the next cell, or no number of them would: the front is
    /// where the last paid cell left it.
    Spent {
        /// How many cells the front moved.
        cells: usize,
        /// How many cycles those cells took.
        cycles: f64,
    },
    /// The front reached a length where `G` is at least the toughness: the next cycle's peak
    /// runs it by Griffith's criterion, which is [`grow_crack`](Block::grow_crack)'s.
    Critical {
        /// How many cells the front moved.
        cells: usize,
        /// How many cycles those cells took.
        cycles: f64,
    },
    /// The front reached the last node it may stand at, as [`Growth::Severed`].
    Severed {
        /// How many cells the front moved.
        cells: usize,
        /// How many cycles those cells took.
        cycles: f64,
    },
    /// The solve a cell on did not converge, so what that cell takes is not known and it was not
    /// grown: the body is where the last paid cell left it.
    Unsolved {
        /// How many cells the front moved.
        cells: usize,
        /// How many cycles those cells took.
        cycles: f64,
    },
    /// A cell on, the crack's faces moved through the plane: a crack shut there, which fatigue
    /// does not grow. The body is where the last paid cell left it.
    Shut {
        /// How many cells the front moved.
        cells: usize,
        /// How many cycles those cells took.
        cycles: f64,
    },
}
