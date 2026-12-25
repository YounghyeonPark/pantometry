//! A block of elastic material, held and loaded, solved for its displacement.

use glam::DVec3;
use pantometry_core::conserved::quantity;
use pantometry_core::{Domain, Exchange, Kind, Ledger, Reading, ScalarField, Violation};
use pantometry_units::{Energy, Force, Length, LengthVec, Pressure, Temperature, Time};

use crate::element::{
    hooke, lame, point_weight, stiffness, strain_rows, Formulation, CORNERS, DOF,
};
use crate::{Creep, Elastic, PlasticStrain, PointResponse, Stress, Yield};

mod crack;
pub use crack::{Cycled, Growth};
mod field;
pub use field::{BlockField, Observable};
mod large;
pub use large::Kinematics;

/// Conjugate gradients gets this many iterations per degree of freedom before it gives up.
const ITERATION_BUDGET: usize = 3;

/// Dynamic relaxation gets this many steps per degree of freedom before a large-deformation solve
/// gives up. See [`Block::set_kinematics`].
const RELAXATION_BUDGET: usize = 200;

/// How many elastic solves a plastic one may take before it is refused. See
/// [`Block::set_yield`] for what sets the count and why it can be large.
const PLASTIC_BUDGET: usize = 4096;

/// Eight Gauss points' strain rows, six by twenty-four each. See `element::strain_rows`.
type Rows = [[[f64; DOF]; 6]; 8];

/// The largest equivalent strain any Gauss point of `state` holds, and its element; a NaN is the
/// answer at the first element that has one.
fn peak_equivalent(
    state: &[[PlasticStrain; 8]],
    counts: (usize, usize, usize),
) -> (f64, [usize; 3]) {
    let (ex, ey, _) = counts;
    let mut best = (0.0f64, [0usize; 3]);
    for (e, points) in state.iter().enumerate() {
        let at = [e % ex, (e / ex) % ey, e / (ex * ey)];
        for p in points {
            if p.equivalent.is_nan() {
                return (f64::NAN, at);
            }
            if p.equivalent > best.0 {
                best = (p.equivalent, at);
            }
        }
    }
    best
}

/// One of the six faces of the block.
///
/// Named by axis and end rather than by "top" or "left", because which way is up is a property of
/// how somebody drew it and not of the body.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Face {
    /// `x = 0`.
    XLow,
    /// `x = L`.
    XHigh,
    /// `y = 0`.
    YLow,
    /// `y = L`.
    YHigh,
    /// `z = 0`.
    ZLow,
    /// `z = L`.
    ZHigh,
}

impl Face {
    /// Which axis this face is normal to, as an [`Axis`](crate::Axis).
    ///
    /// The same thing [`axis`](Face::axis) returns, typed. `axis` predates `Axis` and returns an index
    /// because it is on a published type; having two spellings of one idea inside one crate is worse
    /// than having a second method, so this is the one to reach for and that one is kept for callers
    /// who already use it.
    pub fn on(self) -> crate::Axis {
        match self.axis() {
            0 => crate::Axis::X,
            1 => crate::Axis::Y,
            _ => crate::Axis::Z,
        }
    }

    /// Which axis the face's normal is along: 0, 1 or 2.
    pub fn axis(self) -> usize {
        match self {
            Face::XLow | Face::XHigh => 0,
            Face::YLow | Face::YHigh => 1,
            Face::ZLow | Face::ZHigh => 2,
        }
    }

    /// Whether it is the high end of that axis.
    pub fn is_high(self) -> bool {
        matches!(self, Face::XHigh | Face::YHigh | Face::ZHigh)
    }

    /// The outward normal.
    pub fn normal(self) -> DVec3 {
        let mut n = DVec3::ZERO;
        n[self.axis()] = if self.is_high() { 1.0 } else { -1.0 };
        n
    }
}

/// A rectangular block of one material, on a grid of cubic elements.
///
/// Displacements live at the **nodes** — the corners — so a grid of `(nx, ny, nz)` elements has
/// `(nx+1, ny+1, nz+1)` of them. That is where a trilinear element's unknowns are, and putting
/// them at cell centres instead is the first step toward the checkerboard the element module
/// describes.
///
/// # Nothing is solved until it is held
///
/// A free body has six rigid motions that cost no energy, so the system is singular by exactly six
/// dimensions and there is no unique answer. [`Block::solve`] refuses rather than returning one of
/// the infinitely many, and the refusal names the problem — which is more useful than a
/// displacement field that is correct up to a translation nobody asked for.
#[derive(Clone, Debug)]
pub struct Block {
    name: String,
    /// Elements along each axis.
    counts: (usize, usize, usize),
    /// Nodes along each axis, one more than the elements.
    nodes: (usize, usize, usize),
    dx: f64,
    /// What the block was built from, and element zero's material. See [`Block::material`].
    material: Elastic,
    /// The materials any element may be, in the order they were introduced. One entry for a block
    /// nobody filled. The same palette [`crate::Waves`] keeps, for the same reason: a 24×24 element
    /// stiffness is 4.6 kB and a laminate has two of them however many elements it has.
    materials: Vec<Elastic>,
    /// Which palette entry each element is.
    which: Vec<u16>,
    /// The 24×24 element stiffness of each palette entry.
    kes: Vec<Vec<f64>>,
    /// How each element integrates its volume change. See [`Formulation`].
    formulation: Formulation,
    /// What each element reads its strain as. See [`Kinematics`].
    kinematics: Kinematics,
    /// Displacement, three per node.
    u: Vec<f64>,
    /// Whether each degree of freedom is held.
    held: Vec<bool>,
    /// What it is held *at*. Zero unless something prescribed a motion.
    value: Vec<f64>,
    /// Applied nodal force, three per node.
    load: Vec<f64>,
    /// Work put into this body from outside the simulation, in joules.
    ///
    /// **An elliptic domain is driven, not evolved.** It holds strain energy, and every solve
    /// changes that energy by whatever the loads and the stress-free strain ask for — none of
    /// which crossed the bus. Without this counter a body simply *appearing* to hold 5.06 J on its
    /// first step is energy the audit sees created, and it stops the run: measured, that is exactly
    /// what a thermally driven structure did, `5.056732e0` becoming `2.313940e-1` between two
    /// frames as the temperature field moved under it.
    ///
    /// `Conductor` keeps the same pair for the same reason, with the sign the other way round —
    /// it gives energy away and this takes it in.
    received: f64,
    /// What stating a stress-free strain changed the held energy by, at the displacement the body
    /// had. Counted apart from `received`, which has what the solve after it let go of: a body free
    /// to grow has the two cancel, and a ledger given only their sum has no scale to judge the
    /// rounding by.
    stated: f64,
    /// Stress-free strain per element — an **eigenstrain**, dimensionless and isotropic.
    ///
    /// The size the element would take if nothing were holding it. Thermal expansion is `αΔT` and
    /// is what this exists for, but the domain is deliberately not told about temperature:
    /// swelling, moisture, curing shrinkage and a phase change are the same statement, and a
    /// domain that named one of them would have to depend on whatever computes it.
    eigen: Vec<f64>,
    /// Which palette entries flow past a yield strength, and how. One per entry of `materials`.
    yields: Vec<Option<Yield>>,
    /// The mean-dilatation strain rows at each Gauss point, built when the first entry is given a
    /// yield strength. Every plastic element is the same cube, so one set serves them all.
    rows: Option<Box<Rows>>,
    /// The accepted plastic state of every element, eight Gauss points each, in the order
    /// `element::strain_rows` gives them. Empty until an entry is given a yield strength, and
    /// zero for an element of an entry that has none.
    plastic: Vec<[PlasticStrain; 8]>,
    /// Plastic work done on the body by the accepted solves, `∫∫σ:dεp dV`, in joules.
    dissipated: f64,
    /// Which palette entries creep, and how. One per entry of `materials`.
    creeps: Vec<Option<Creep>>,
    /// The accepted creep strain of every element, eight Gauss points each, in the order of
    /// `plastic`. Kept apart from the plastic strain, because what the two flowed is read apart and
    /// the strain an element's stress subtracts is their sum. Empty until an entry creeps.
    crept: Vec<[PlasticStrain; 8]>,
    /// Creep work done on the body by the accepted steps, `∫∫σ:dεc dV`, in joules.
    creep_work: f64,
    /// The plastic and creep work of each element, in joules, that order: what `dissipated` and
    /// `creep_work` sum, kept apart because where a body dissipates is what a fatigue life reads.
    /// Empty until a solve has accepted any.
    work: Vec<[f64; 2]>,
    /// Absolute temperature per element, in kelvin, which is what a creep rate reads. Empty until
    /// something says what it is: a creeping body is refused a step rather than given a default.
    temperature: Vec<f64>,
    /// How many elastic solves the last solve took. One for a body that did not flow.
    iterations: usize,
    residual: f64,
    converged: bool,
    /// Why the last finite solve stopped short, and how far toward its loads it had got, when it
    /// was not the budget. See [`Block::refusal`].
    stopped: Option<(f64, large::Stop)>,
    /// Where the crack [`crack`](Block::crack) opened is, if one did.
    crack: Option<crack::Crack>,
    /// The energy the crack's growth by [`grow_crack`](Block::grow_crack) released, in joules:
    /// work the loads did and strain energy the body gave up, that it no longer holds.
    fractured: f64,
    saved: Option<Box<Saved>>,
}

/// The state a [`Domain::checkpoint`] puts aside: what the body is doing and what is being done
/// to it.
#[derive(Clone, Debug)]
struct Saved {
    u: Vec<f64>,
    held: Vec<bool>,
    value: Vec<f64>,
    load: Vec<f64>,
    /// Saved for the reason `Solid3D::lost` is: an iterative sweep that rewinds the displacement
    /// and not the counter credits itself a solve's worth of work per retry.
    received: f64,
    /// An input like `load`, and `stated` is what stating it was worth: put back one without the
    /// other and the books do not close.
    eigen: Vec<f64>,
    stated: f64,
    /// A plastic body's history *is* its state: a retried step that kept the flow of the step it
    /// rewound would start from a strain the body never reached.
    plastic: Vec<[PlasticStrain; 8]>,
    dissipated: f64,
    /// And a creeping one's, for the same reason.
    crept: Vec<[PlasticStrain; 8]>,
    creep_work: f64,
    /// And where each was done.
    work: Vec<[f64; 2]>,
    /// An input like `load`, and put back with it.
    temperature: Vec<f64>,
    /// A hold like `held`, and put back with it: the crack it describes is in `held`.
    crack: Option<crack::Crack>,
    /// And what its growth released, which is history as `dissipated` is.
    fractured: f64,
}

/// What one pass of the inelastic solve lands on: the plastic and creep states at every Gauss
/// point, the work each took, and whether any point flowed or crept.
struct Returned {
    plastic: Vec<[PlasticStrain; 8]>,
    crept: Vec<[PlasticStrain; 8]>,
    plastic_work: f64,
    creep_work: f64,
    /// The two works of this pass, element by element; empty for a body with nothing to flow.
    work: Vec<[f64; 2]>,
    flowed: bool,
}

impl Block {
    /// A block of `counts` cubic elements of side `cell`.
    ///
    /// Nothing is held and nothing is loaded, so it is not solved yet — see the type's docs.
    pub fn new(
        name: impl Into<String>,
        counts: (usize, usize, usize),
        cell: Length,
        material: Elastic,
    ) -> Block {
        let counts = (counts.0.max(1), counts.1.max(1), counts.2.max(1));
        let nodes = (counts.0 + 1, counts.1 + 1, counts.2 + 1);
        let n = nodes.0 * nodes.1 * nodes.2 * 3;
        let dx = cell.to_si();
        let (lambda, mu) = material.lame();
        Block {
            name: name.into(),
            counts,
            nodes,
            dx,
            material,
            materials: vec![material],
            which: vec![0; counts.0 * counts.1 * counts.2],
            kes: vec![stiffness(dx, lambda, mu, Formulation::Full)],
            formulation: Formulation::Full,
            kinematics: Kinematics::Small,
            u: vec![0.0; n],
            held: vec![false; n],
            value: vec![0.0; n],
            load: vec![0.0; n],
            received: 0.0,
            stated: 0.0,
            eigen: vec![0.0; counts.0 * counts.1 * counts.2],
            yields: vec![None],
            rows: None,
            plastic: Vec::new(),
            dissipated: 0.0,
            creeps: vec![None],
            crept: Vec::new(),
            creep_work: 0.0,
            work: Vec::new(),
            temperature: Vec::new(),
            iterations: 0,
            residual: f64::INFINITY,
            converged: false,
            stopped: None,
            crack: None,
            fractured: 0.0,
            saved: None,
        }
    }

    /// Elements along each axis.
    pub fn elements(&self) -> (usize, usize, usize) {
        self.counts
    }

    /// Nodes along each axis.
    pub fn node_counts(&self) -> (usize, usize, usize) {
        self.nodes
    }

    /// The element side.
    pub fn cell(&self) -> Length {
        Length::from_si(self.dx)
    }

    /// The block's outside dimensions.
    pub fn size(&self) -> LengthVec {
        LengthVec::from_si(
            DVec3::new(
                self.counts.0 as f64,
                self.counts.1 as f64,
                self.counts.2 as f64,
            ) * self.dx,
        )
    }

    /// What it is made of.
    pub fn material(&self) -> Elastic {
        self.material
    }

    /// Every material this block is made of, in the order they were introduced. Length one unless
    /// [`Block::fill`] has been called.
    pub fn materials(&self) -> &[Elastic] {
        &self.materials
    }

    /// What one **element** is made of. Elements, not nodes: a material is a property of the volume and
    /// a node sits between up to eight of them.
    pub fn material_at(&self, e_x: usize, e_y: usize, e_z: usize) -> Elastic {
        let (ex, ey, _) = self.counts;
        self.materials[self.which[e_x + ex * (e_y + ey * e_z)] as usize]
    }

    /// How every element integrates its volume change. [`Formulation::Full`] unless
    /// [`set_formulation`](Block::set_formulation) said otherwise.
    pub fn formulation(&self) -> Formulation {
        self.formulation
    }

    /// Integrate every element's volume change as `formulation` says, for every material the block
    /// has and every one [`fill`](Block::fill) adds after.
    ///
    /// [`Formulation::MeanDilatation`] for a material near incompressibility, which is any material
    /// once it flows plastically. It changes nothing a uniform strain measures — the four moduli,
    /// the stress-free strain's load, each element's mean stress — and changes bending, which is
    /// what it is for. The last solve is for the old stiffness, so it stops counting as converged.
    pub fn set_formulation(&mut self, formulation: Formulation) {
        if formulation == self.formulation {
            return;
        }
        self.formulation = formulation;
        self.kes = (0..self.materials.len())
            .map(|i| {
                let (lambda, mu) = self.materials[i].lame();
                stiffness(self.dx, lambda, mu, self.formulation_of(i))
            })
            .collect();
        self.invalidate();
    }

    /// How palette entry `i` integrates its volume change: the block's formulation, or the mean
    /// dilatation for an entry that can flow or creep — see [`set_yield`](Block::set_yield).
    fn formulation_of(&self, i: usize) -> Formulation {
        if self.yields[i].is_some() || self.creeps[i].is_some() {
            Formulation::MeanDilatation
        } else {
            self.formulation
        }
    }

    /// Let every element of `material` flow plastically past `yielding`'s strength. `false`, and
    /// nothing changed, for a material the block is not made of — see
    /// [`materials`](Block::materials) — or on a block whose
    /// [kinematics](Block::set_kinematics) are finite.
    ///
    /// After this, [`solve`](Block::solve) is nonlinear: a load past yield answers with a plastic
    /// strain at each of the element's eight Gauss points, the return of [`Yield::respond`]
    /// taken there, and the body keeps it. Each solve is an **increment** from the state the last
    /// accepted solve left, so a load applied in steps and the same load applied at once differ
    /// exactly where plasticity says they should — along a path whose direction turns — and
    /// unloading is elastic.
    ///
    /// # The elements of that material use the mean dilatation
    ///
    /// Plastic flow keeps volume, and a fully integrated element locks on that constraint: it is
    /// [`Formulation`]'s whole subject. So an entry that can flow takes
    /// [`Formulation::MeanDilatation`] whatever the block's own formulation is, and a body that
    /// never reaches yield is, bit for bit, the same body built with that formulation and no yield.
    ///
    /// # How it is solved: the initial-stress method
    ///
    /// The elastic stiffness never changes. A solve with the plastic strains held fixed is the
    /// linear solve this type always did, with each point's plastic strain as one more stress-free
    /// strain; the return at the new displacement gives new plastic strains; repeat until the
    /// out-of-balance force `f − ∫B̄ᵀσ dV` is gone. Every step of it is a solve this crate
    /// already checks, which is why it is the method here — and it is **slow** exactly where a
    /// tangent method would be fast. Each pass removes a fraction of the error that depends on how
    /// much of the body is flowing and how the loads hold it. Measured on a steel bar
    /// (`tests/a_block_that_yields.rs`): pulled by its grip, 12 passes to `1e-10`; hanging from a
    /// dead load past yield with `H = E/100`, 2627 — the error falling by `E/(E + H) = 0.990` a
    /// pass. With no hardening a load past the limit has no answer, and the solve runs out of
    /// passes and says so.
    ///
    /// The count is [`iterations`](Block::iterations) and a reading. Converged means the error
    /// *estimated* from the rate of contraction is within the tolerance, not that the last
    /// correction was: a fixed point approached at a rate `ρ` is `1/(1 − ρ)` of its last
    /// correction away, and at `ρ = 0.99` the difference is a hundredfold.
    ///
    /// A material that also [creeps](Block::set_creep) takes both flows in one step at each point:
    /// see [`Creep::respond_yielding`].
    pub fn set_yield(&mut self, material: Elastic, yielding: Yield) -> bool {
        let Some(index) = self.materials.iter().position(|m| *m == material) else {
            return false;
        };
        // Plastic flow here is a small-strain split of the strain; see `set_kinematics`.
        if self.is_finite() {
            return false;
        }
        self.yields[index] = Some(yielding);
        if self.plastic.is_empty() {
            self.plastic = vec![[PlasticStrain::default(); 8]; self.which.len()];
        }
        self.make_inelastic(index);
        true
    }

    /// Give palette entry `index` the strain rows and the stiffness an entry that flows needs.
    fn make_inelastic(&mut self, index: usize) {
        if self.rows.is_none() {
            self.rows = Some(strain_rows(self.dx, Formulation::MeanDilatation));
        }
        let (lambda, mu) = self.materials[index].lame();
        self.kes[index] = stiffness(self.dx, lambda, mu, Formulation::MeanDilatation);
        self.invalidate();
    }

    /// When `material` yields in this block, if it does.
    pub fn yield_of(&self, material: Elastic) -> Option<Yield> {
        let index = self.materials.iter().position(|m| *m == material)?;
        self.yields[index]
    }

    /// Let every element of `material` creep by `creep`'s law. `false`, and nothing changed, for a
    /// material the block is not made of. A material that also [yields](Block::set_yield) takes
    /// both flows in one step at each point: see [`Creep::respond_yielding`].
    ///
    /// Creep takes time, so it happens only in [`advance`](Block::advance), which solves for the
    /// body at the end of a time step, and in [`Domain::step`], which advances by the step it is
    /// given. [`solve`](Block::solve) is a step of no time and leaves the creep strain where it was.
    /// A creep rate reads the temperature, and a creeping body has none until
    /// [`set_temperature`](Block::set_temperature) gives it one: until then a step of any time is
    /// refused, not taken at a default.
    ///
    /// # How a step is solved
    ///
    /// The way [`set_yield`](Block::set_yield)'s flow is: the elastic stiffness never changes, each
    /// Gauss point's creep strain is a stress-free strain, and the step at each point is
    /// [`Creep::respond`]'s backward-Euler step from the creep strain the last accepted step left —
    /// [`Creep::respond_yielding`]'s, for a material that also yields —
    /// iterated until the out-of-balance force is gone. And with the same cost: under a load the
    /// creep must carry, each pass leaves about `(Δt/τ)/(1 + Δt/τ)` of the error, where
    /// `τ = 1/(3μ n A' qⁿ⁻¹)` is a point's relaxation time at its end-of-step stress — the one
    /// [`Creep`] describes — so the passes grow in proportion to the step. Measured on a bar under
    /// a dead load at `n = 5`: 14, 32, 100, 367 and 1433 passes at `Δt` of ¼, 1, 4, 16 and 64 `τ`,
    /// 3557 at `160τ`, and at `192τ` the budget of 4096 runs out and the step is refused, not
    /// taken. A hot solder's `τ` is microseconds. Where the body holds the creep back instead — a
    /// displacement held, a side that cannot move — the structure stiffens against it, the error
    /// left a pass is bounded whatever the step, and it converges in a handful: a bar held at its
    /// length took at most eleven passes, measured, at every `Δt` from `τ/4` to `10⁴τ`.
    ///
    /// The elements of a creeping material use [`Formulation::MeanDilatation`], for the reason
    /// `set_yield` gives: creep keeps volume.
    ///
    /// `false` too on a block whose [kinematics](Block::set_kinematics) are finite: creep here is a
    /// small-strain split of the strain.
    pub fn set_creep(&mut self, material: Elastic, creep: Creep) -> bool {
        let Some(index) = self.materials.iter().position(|m| *m == material) else {
            return false;
        };
        if self.is_finite() {
            return false;
        }
        self.creeps[index] = Some(creep);
        if self.crept.is_empty() {
            self.crept = vec![[PlasticStrain::default(); 8]; self.which.len()];
        }
        self.make_inelastic(index);
        true
    }

    /// How `material` creeps in this block, if it does.
    pub fn creep_of(&self, material: Elastic) -> Option<Creep> {
        let index = self.materials.iter().position(|m| *m == material)?;
        self.creeps[index]
    }

    /// Set every element's absolute temperature, which is what a creep rate reads. `false`, and
    /// nothing changed, if any element's is not a positive finite number of kelvin.
    ///
    /// Element indices, as [`fill`](Block::fill) takes. A temperature changes no stress — a
    /// thermal strain is [`stress_free_strain`](Block::stress_free_strain)'s, which this does not
    /// set — only how fast the next step creeps.
    pub fn set_temperature(&mut self, field: impl Fn(usize, usize, usize) -> Temperature) -> bool {
        let (ex, ey, ez) = self.counts;
        let mut out = Vec::with_capacity(ex * ey * ez);
        for e_z in 0..ez {
            for e_y in 0..ey {
                for e_x in 0..ex {
                    let t = field(e_x, e_y, e_z).to_si();
                    if !(t > 0.0 && t.is_finite()) {
                        return false;
                    }
                    out.push(t);
                }
            }
        }
        self.temperature = out;
        true
    }

    /// One element's temperature, or `None` if nothing has set one or the index is outside the
    /// block.
    pub fn temperature_at(&self, e_x: usize, e_y: usize, e_z: usize) -> Option<Temperature> {
        let (ex, ey, ez) = self.counts;
        if e_x >= ex || e_y >= ey || e_z >= ez {
            return None;
        }
        self.temperature
            .get(e_x + ex * (e_y + ey * e_z))
            .map(|t| Temperature::from_si(*t))
    }

    /// The accepted creep strain of one element's eight Gauss points, in
    /// [`plastic_at`](Block::plastic_at)'s order. All zero for an element that cannot creep or has
    /// not; `None` for an index the block does not have.
    pub fn creep_at(&self, e_x: usize, e_y: usize, e_z: usize) -> Option<[PlasticStrain; 8]> {
        let (ex, ey, ez) = self.counts;
        if e_x >= ex || e_y >= ey || e_z >= ez {
            return None;
        }
        Some(
            self.crept
                .get(e_x + ex * (e_y + ey * e_z))
                .copied()
                .unwrap_or_default(),
        )
    }

    /// The largest equivalent creep strain any Gauss point has accepted, and its element, as
    /// [`peak_plastic_strain`](Block::peak_plastic_strain) reads the plastic one.
    pub fn peak_creep_strain(&self) -> (f64, [usize; 3]) {
        peak_equivalent(&self.crept, self.counts)
    }

    /// The creep work the accepted steps have done on the body, `∫∫σ:dεc dV`: energy that went to
    /// heat, as [`plastic_work`](Block::plastic_work)'s did.
    ///
    /// Each step's is taken at the **mean** of the stress it starts from and the stress it ends at,
    /// `½(σₙ + σₙ₊₁):Δεc`, and not at the end-of-step stress [`Creep::respond`] reports. A
    /// linear body's stored energy changes by exactly `½(σₙ + σₙ₊₁):(Δε − Δεc)`, so with this
    /// the energy kept and the creep work add to `½(σₙ + σₙ₊₁):Δε`, the work the loads and grips
    /// did across the step, to rounding: a bar held at its length takes no work in however long its
    /// steps, and its creep work is exactly the energy it lost. Booked at the end-of-step stress
    /// instead, a held bar relaxing at `n = 1` booked `1/(1 + EA'Δt/2)` of the heat it released —
    /// a third at `EA'Δt = 4` — and its books called the rest work taken back out.
    ///
    /// `σₙ` is the stress at the displacement the step starts from with the stress-free strain it
    /// ends with, so a change of loads between steps is taken as applied at once, then crept under.
    pub fn creep_work(&self) -> Energy {
        Energy::from_si(self.creep_work)
    }

    /// How many elastic solves the last [`solve`](Block::solve) took: one for a body that did not
    /// flow, more for one that did. See [`set_yield`](Block::set_yield).
    pub fn iterations(&self) -> usize {
        self.iterations
    }

    /// The accepted plastic state of one element's eight Gauss points, `x` fastest, then `y`,
    /// then `z`, the low side of each first. All zero for an element that cannot flow or has not;
    /// `None` for an index the block does not have.
    pub fn plastic_at(&self, e_x: usize, e_y: usize, e_z: usize) -> Option<[PlasticStrain; 8]> {
        let (ex, ey, ez) = self.counts;
        if e_x >= ex || e_y >= ey || e_z >= ez {
            return None;
        }
        Some(
            self.plastic
                .get(e_x + ex * (e_y + ey * e_z))
                .copied()
                .unwrap_or_default(),
        )
    }

    /// The largest equivalent plastic strain any Gauss point has accepted, and its element. A NaN
    /// is the answer at the first element that has one, as in
    /// [`peak_von_mises`](Block::peak_von_mises). `(0, [0, 0, 0])` for a body that has not flowed.
    pub fn peak_plastic_strain(&self) -> (f64, [usize; 3]) {
        peak_equivalent(&self.plastic, self.counts)
    }

    /// The plastic work the accepted solves have done on the body, `∫∫σ:dεp dV`: energy the
    /// loads put in that the body does not hold, because flow turned it into heat.
    pub fn plastic_work(&self) -> Energy {
        Energy::from_si(self.dissipated)
    }

    /// The plastic work the accepted solves have done in one element, `∫∫σ:dεp dV` over its
    /// volume: [`plastic_work`](Block::plastic_work) is these summed, to rounding. Zero for an
    /// element that has not flowed; `None` for an index the block does not have.
    ///
    /// Divided by the element's volume, `cell³`, it is the plastic work density an energy-based
    /// fatigue law reads, and the difference of two readings a cycle apart is that cycle's.
    pub fn plastic_work_at(&self, e_x: usize, e_y: usize, e_z: usize) -> Option<Energy> {
        self.work_at(e_x, e_y, e_z, 0)
    }

    /// The creep work the accepted steps have done in one element, as
    /// [`plastic_work_at`](Block::plastic_work_at) reads the plastic: [`creep_work`](Block::creep_work)
    /// is these summed, to rounding.
    pub fn creep_work_at(&self, e_x: usize, e_y: usize, e_z: usize) -> Option<Energy> {
        self.work_at(e_x, e_y, e_z, 1)
    }

    fn work_at(&self, e_x: usize, e_y: usize, e_z: usize, which: usize) -> Option<Energy> {
        let (ex, ey, ez) = self.counts;
        if e_x >= ex || e_y >= ey || e_z >= ez {
            return None;
        }
        let kept = self.work.get(e_x + ex * (e_y + ey * e_z)).copied();
        Some(Energy::from_si(kept.map_or(0.0, |w| w[which])))
    }

    /// Make every element the predicate accepts out of `material`, and report how many changed.
    ///
    /// The predicate takes **element** indices, and a `Block` of `(n, n, n)` has `n³` elements against
    /// `(n+1)³` nodes — the off-by-one this signature is shaped to stop anybody making silently.
    ///
    /// ```
    /// # use pantometry_elastic::{Block, Elastic};
    /// # use pantometry_units::Length;
    /// let mut b = Block::new("laminate", (1, 1, 8), Length::mm(1.0), Elastic::aluminium_6061());
    /// let changed = b.fill(Elastic::steel(), |_, _, e_z| e_z % 2 == 1);
    /// assert_eq!(changed, 4);
    /// assert_eq!(b.materials().len(), 2);
    /// ```
    ///
    /// # It arrived after `Waves::fill`, and that order was the wrong way round
    ///
    /// The wave solver got per-element material first, because the closed form that checks a composite's
    /// stiffness — Backus averaging — is about wave speeds and there was somewhere to point it. Statics
    /// gives the **sharper** measurement of the same thing: a traction-driven column is an elliptic solve
    /// with no time in it, so a laminate's harmonic modulus comes out to solver tolerance rather than to
    /// the second-order accuracy of a marched wave. `a_layered_block.rs` measures `4.8e-13` against
    /// `a_layered_wave.rs`'s `3.5e-4` — nine orders — and costs 0.13 s in debug against 67.5.
    ///
    /// Nothing was wrong with doing the wave first; it is just that the cheap exact check was available
    /// all along and went unwritten because the interesting closed form was elsewhere.
    ///
    /// A fill that changes nothing is not an error — unlike a scene's region, which is refused when it
    /// selects no cells, because a region is a bound somebody typed into a file and `fill` is called from
    /// code with a predicate the caller can read. The **count is returned** so a caller who wants the
    /// stricter behaviour can have it.
    pub fn fill(
        &mut self,
        material: Elastic,
        which: impl Fn(usize, usize, usize) -> bool,
    ) -> usize {
        let index = match self.materials.iter().position(|m| *m == material) {
            Some(i) => i as u16,
            None => {
                let (lambda, mu) = lame(material.youngs_modulus.to_si(), material.poisson_ratio);
                self.materials.push(material);
                self.yields.push(None);
                self.creeps.push(None);
                self.kes
                    .push(stiffness(self.dx, lambda, mu, self.formulation));
                (self.materials.len() - 1) as u16
            }
        };
        let (ex, ey, ez) = self.counts;
        let mut changed = 0;
        for e_z in 0..ez {
            for e_y in 0..ey {
                for e_x in 0..ex {
                    if !which(e_x, e_y, e_z) {
                        continue;
                    }
                    let e = e_x + ex * (e_y + ey * e_z);
                    if self.which[e] != index {
                        self.which[e] = index;
                        // What the old material had flowed is not the new one's history.
                        if let Some(points) = self.plastic.get_mut(e) {
                            *points = Default::default();
                        }
                        if let Some(points) = self.crept.get_mut(e) {
                            *points = Default::default();
                        }
                        changed += 1;
                    }
                }
            }
        }
        if changed > 0 {
            // The solution is for the old assembly and is not the solution for this one. Marking it
            // unconverged rather than leaving a stale displacement field is the difference between a
            // caller getting an error and a caller getting the previous answer.
            self.invalidate();
        }
        changed
    }

    fn node(&self, i: usize, j: usize, k: usize) -> usize {
        i + self.nodes.0 * (j + self.nodes.1 * k)
    }

    /// The nodes on a face, as `(i, j, k)`.
    fn face_nodes(&self, face: Face) -> Vec<(usize, usize, usize)> {
        let (nx, ny, nz) = self.nodes;
        let fixed = if face.is_high() {
            [nx - 1, ny - 1, nz - 1][face.axis()]
        } else {
            0
        };
        let mut out = Vec::new();
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let along = [i, j, k][face.axis()];
                    if along == fixed {
                        out.push((i, j, k));
                    }
                }
            }
        }
        out
    }

    /// Hold every component of every node on a face. A bond, not a bearing.
    pub fn clamp(&mut self, face: Face) {
        for (i, j, k) in self.face_nodes(face) {
            let n = self.node(i, j, k);
            for a in 0..3 {
                self.held[3 * n + a] = true;
                self.value[3 * n + a] = 0.0;
            }
        }
        self.invalidate();
    }

    /// Hold only the component normal to a face, leaving it free to slide in the other two.
    ///
    /// A roller, and the boundary condition every closed-form case in this crate is stated
    /// against. A symmetry plane is the same thing: material on the other side would stop the
    /// normal motion and permit the rest.
    pub fn roller(&mut self, face: Face) {
        let axis = face.axis();
        for (i, j, k) in self.face_nodes(face) {
            let n = self.node(i, j, k);
            self.held[3 * n + axis] = true;
            self.value[3 * n + axis] = 0.0;
        }
        self.invalidate();
    }

    /// Move a face along its own normal by `by` and hold it there, free to slide in the other two
    /// directions: a [`roller`](Block::roller) that has been pushed. Positive is outward.
    ///
    /// The grip of a displacement-controlled test machine. It is the load a body past its limit
    /// can still answer — a force past the limit of a perfectly plastic bar has no equilibrium at
    /// all, while a stretch past it has one — and it is the one the plastic solve converges fastest
    /// under, because the held face cannot run away with the error.
    pub fn displace(&mut self, face: Face, by: Length) {
        let axis = face.axis();
        let by = if face.is_high() {
            by.to_si()
        } else {
            -by.to_si()
        };
        for (i, j, k) in self.face_nodes(face) {
            let n = self.node(i, j, k);
            self.held[3 * n + axis] = true;
            self.value[3 * n + axis] = by;
        }
        self.invalidate();
    }

    /// Turn a face by `angle` radians about the line through its centre along `about`, and hold
    /// it there — only the component along the face's normal, so it stays free to slide in its own
    /// plane and to narrow or widen as the material does. The grip of a bending rig, as
    /// [`displace`](Block::displace) is the grip of a tensile one. `false`, and nothing changed,
    /// when `about` is the face's own normal: that is a twist, and a hold of the normal component
    /// cannot make it.
    ///
    /// Each node on the face moves along the normal by `n · (angle · about × (r − c))`, `c` the
    /// face's centre: the small rotation, linear across the face, so a face turned this way is a
    /// plane section that stays plane. Positive is right-handed about `about`. It replaces whatever
    /// held that component before — a roller, a displacement or another turn.
    ///
    /// A prism on a roller at one end and turned at the other is **Saint-Venant's pure bending**:
    /// a uniform moment, no shear, every plane section plane, and with nothing at the sides to stop
    /// the section changing shape, exactly — elastic or flowing. [`moment`](Block::moment) reads
    /// what it takes.
    pub fn turn(&mut self, face: Face, about: crate::Axis, angle: f64) -> bool {
        let axis = face.axis();
        if about.index() == axis {
            return false;
        }
        let (nx, ny, nz) = self.nodes;
        let centre = DVec3::new((nx - 1) as f64, (ny - 1) as f64, (nz - 1) as f64) * self.dx / 2.0;
        let mut spin = DVec3::ZERO;
        spin[about.index()] = angle;
        for (i, j, k) in self.face_nodes(face) {
            let n = self.node(i, j, k);
            let at = DVec3::new(i as f64, j as f64, k as f64) * self.dx;
            self.held[3 * n + axis] = true;
            self.value[3 * n + axis] = spin.cross(at - centre)[axis];
        }
        self.invalidate();
        true
    }

    /// The moment about a face's centre of what its supports apply to the body, in newton metres:
    /// what [`reaction`](Block::reaction) sums as a force, taken about the centre instead. For a
    /// face held by a [`turn`](Block::turn), the couple the turn takes, along its axis.
    ///
    /// The same held components as `reaction` and the same caution: a node on an edge belongs to
    /// both faces, and a support there is counted by each.
    pub fn moment(&self, face: Face) -> DVec3 {
        let (nx, ny, nz) = self.nodes;
        let centre = DVec3::new((nx - 1) as f64, (ny - 1) as f64, (nz - 1) as f64) * self.dx / 2.0;
        let mut centre_on_face = centre;
        centre_on_face[face.axis()] = if face.is_high() {
            2.0 * centre[face.axis()]
        } else {
            0.0
        };
        self.support_forces(face)
            .into_iter()
            .map(|(at, force)| (at - centre_on_face).cross(force))
            .fold(DVec3::ZERO, |sum, m| sum + m)
    }

    /// Each node on a face, where it is and what its supports apply to it: `Ku` less every load
    /// along a held component, zero along a free one.
    fn support_forces(&self, face: Face) -> Vec<(DVec3, DVec3)> {
        // **Every load, not only the applied ones.** A reaction is what a support must supply to
        // close `Ku = f`, and once a body carries a stress-free strain, `f` has a term the caller
        // never applied. Reading `self.load` alone made an unresisted expansion — which pushes on
        // nothing — report 1.1e5 N of reaction, and gave a uniaxially held bar the right magnitude
        // with the wrong sign.
        //
        // A finite body's internal force is its own — no eigenstrain, no flow, both refused — and
        // its nodes are where they went, which is what a moment is taken about. An element turned
        // inside out has no force at all, and every reaction is NaN rather than a smaller one.
        let finite = self.is_finite().then(|| self.finite_internal(&self.u));
        let ku = match &finite {
            Some(Some(internal)) => internal.force.clone(),
            Some(None) => vec![f64::NAN; self.u.len()],
            None => self.apply(&self.u),
        };
        let eigen = self.eigen_load();
        // And a plastic strain is a stress-free strain like any other: the internal force is
        // `Ku` less both loads. Only for a body that has flowed, so one that has not keeps its bits.
        // A creep strain is one too.
        let plastic = self.plastic_load(&self.plastic, &self.crept);
        self.face_nodes(face)
            .into_iter()
            .map(|(i, j, k)| {
                let n = self.node(i, j, k);
                let mut r = DVec3::ZERO;
                for a in 0..3 {
                    if self.held[3 * n + a] {
                        r[a] = ku[3 * n + a] - self.load[3 * n + a] - eigen[3 * n + a];
                        if let Some(fp) = &plastic {
                            r[a] -= fp[3 * n + a];
                        }
                    }
                }
                let at = DVec3::new(i as f64, j as f64, k as f64) * self.dx;
                let at = if finite.is_some() {
                    at + DVec3::new(self.u[3 * n], self.u[3 * n + 1], self.u[3 * n + 2])
                } else {
                    at
                };
                (at, r)
            })
            .collect()
    }

    /// Hold one node completely, to remove a rigid motion a roller set does not.
    pub fn pin(&mut self, i: usize, j: usize, k: usize) {
        let (nx, ny, nz) = self.nodes;
        let n = self.node(i.min(nx - 1), j.min(ny - 1), k.min(nz - 1));
        for a in 0..3 {
            self.held[3 * n + a] = true;
            self.value[3 * n + a] = 0.0;
        }
        self.invalidate();
    }

    /// Hold every node on the outer surface at a displacement of your choosing.
    ///
    /// # This is the patch test
    ///
    /// Prescribe a linear field on the whole boundary and the interior has exactly one answer:
    /// the same linear field. An element that cannot reproduce it is not consistent and will not
    /// converge to the right thing no matter how fine the mesh — which is why this is the test a
    /// finite element is expected to pass before anything else is believed about it.
    ///
    /// It is also the only way to isolate a single modulus. A shear *rig* — clamp the bottom, drag
    /// the top — is not simple shear: the sides are free, the block bends, and what comes out for a
    /// cube is 0.40 of `G` rather than `G`. Prescribing the field removes the rig from the answer.
    ///
    /// The field is given the node's position and returns its displacement.
    pub fn prescribe_boundary(&mut self, field: impl Fn(LengthVec) -> LengthVec) {
        let (nx, ny, nz) = self.nodes;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let surface =
                        i == 0 || j == 0 || k == 0 || i + 1 == nx || j + 1 == ny || k + 1 == nz;
                    if !surface {
                        continue;
                    }
                    let at = LengthVec::from_si(DVec3::new(i as f64, j as f64, k as f64) * self.dx);
                    let u = field(at).to_si();
                    let n = self.node(i, j, k);
                    for a in 0..3 {
                        self.held[3 * n + a] = true;
                        self.value[3 * n + a] = u[a];
                    }
                }
            }
        }
        self.invalidate();
    }

    /// Give each element a **stress-free strain** — the size it would take if nothing held it.
    ///
    /// `field` is called per element and returns a dimensionless isotropic strain. For thermal
    /// expansion that is `α·ΔT`; the domain is not told which, because swelling, curing shrinkage
    /// and a phase change are the same statement and a domain that named temperature would have to
    /// depend on whatever computes it.
    ///
    /// **A body free to expand develops no stress**, however large the eigenstrain — it changes
    /// size and nothing more. Stress appears only where something resists: a clamp, a neighbour
    /// with a different coefficient, or a gradient across the body. That is the whole content of
    /// thermal stress, and it is why the load this assembles sums to **zero net force**.
    ///
    /// Replaces whatever was set before, and takes effect at the next [`solve`](Block::solve).
    ///
    /// The energy this puts into the body as it stands — what resists the new size is strained by
    /// it at once — is on the books here, in [`work_in`](Block::work_in). The solve that follows
    /// takes back what the body lets go of as it moves, so what is left is what it holds, in
    /// however many steps it was warmed.
    pub fn stress_free_strain(&mut self, field: impl Fn(usize, usize, usize) -> f64) {
        let before = self.strain_energy().to_si();
        let (nx, ny, nz) = self.counts;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    self.eigen[i + nx * (j + ny * k)] = field(i, j, k);
                }
            }
        }
        self.stated += self.strain_energy().to_si() - before;
    }

    /// One element's stress-free strain, as [`stress_free_strain`](Block::stress_free_strain) set
    /// it. Zero for an element that has none, and for an index the block does not have.
    pub fn stress_free_at(&self, e_x: usize, e_y: usize, e_z: usize) -> f64 {
        let (nx, ny, _) = self.counts;
        self.eigen
            .get(e_x + nx * (e_y + ny * e_z))
            .copied()
            .unwrap_or(0.0)
    }

    /// The nodal load a stress-free strain applies: `∫ Bᵀ D ε₀ dV`, element by element.
    ///
    /// Assembled at solve time rather than when the strain is set, because a strain and a traction
    /// are set in either order and a load that depended on which came first would be a trap.
    fn eigen_load(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.load.len()];
        if !self.eigen.iter().any(|e| *e != 0.0) {
            return out;
        }
        let (nx, ny, nz) = self.counts;
        let (mx, my, _) = self.nodes;
        let shape = crate::element::eigen_load(self.dx);
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let e = i + nx * (j + ny * k);
                    let strain = self.eigen[e];
                    if strain == 0.0 {
                        continue;
                    }
                    let m = self.materials[self.which[e] as usize];
                    let (lambda, mu) = m.lame();
                    let coefficient = (3.0 * lambda + 2.0 * mu) * strain;
                    for (n, c) in crate::element::CORNERS.iter().enumerate() {
                        let node = (i + c[0]) + mx * ((j + c[1]) + my * (k + c[2]));
                        for axis in 0..3 {
                            out[3 * node + axis] += coefficient * shape[3 * n + axis];
                        }
                    }
                }
            }
        }
        out
    }

    /// Apply a uniform traction over a face, as a vector in world axes.
    ///
    /// # Consistent nodal loads, not equal shares
    ///
    /// A uniform pressure on a face of `n×m` elements does **not** put the same force on every
    /// node. A trilinear element's shape functions integrate to a quarter of the face area each,
    /// so a node shared by four elements gets four quarters and a corner node gets one — the
    /// interior nodes carry four times what the corners do.
    ///
    /// Splitting the total equally is the obvious mistake and it is nearly invisible: the
    /// resultant is right, equilibrium holds, and the answer is wrong only near the edges, where
    /// it looks like a boundary effect somebody would expect anyway. It also breaks the exact
    /// moduli, which is how this crate would notice.
    pub fn traction(&mut self, face: Face, traction: DVec3) {
        let axis = face.axis();
        let (ea, eb) = match axis {
            0 => (self.counts.1, self.counts.2),
            1 => (self.counts.0, self.counts.2),
            _ => (self.counts.0, self.counts.1),
        };
        let quarter = self.dx * self.dx / 4.0;
        // Walk the face's elements and hand each of its four corner nodes a quarter of its area.
        for b in 0..eb {
            for a in 0..ea {
                for (da, db) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
                    let (i, j, k) = match axis {
                        0 => (
                            if face.is_high() { self.counts.0 } else { 0 },
                            a + da,
                            b + db,
                        ),
                        1 => (
                            a + da,
                            if face.is_high() { self.counts.1 } else { 0 },
                            b + db,
                        ),
                        _ => (
                            a + da,
                            b + db,
                            if face.is_high() { self.counts.2 } else { 0 },
                        ),
                    };
                    let n = self.node(i, j, k);
                    for c in 0..3 {
                        self.load[3 * n + c] += traction[c] * quarter;
                    }
                }
            }
        }
        self.invalidate();
    }

    /// Press a face inward with a uniform pressure. Positive presses.
    pub fn press(&mut self, face: Face, pressure: Pressure) {
        self.traction(face, -face.normal() * pressure.to_si());
    }

    /// Pull a face outward along its own normal. Positive pulls.
    pub fn pull(&mut self, face: Face, stress: Pressure) {
        self.traction(face, face.normal() * stress.to_si());
    }

    /// Clear every load, leaving the holds.
    pub fn unload(&mut self) {
        self.load.fill(0.0);
        self.invalidate();
    }

    /// The last solve is for loads, holds or a body that are no longer these: not converged, no
    /// residual, and no reason it stopped — [`refusal`](Block::refusal) says only "equilibrium
    /// residual", of nothing solved, rather than why a solve of something else was refused.
    fn invalidate(&mut self) {
        self.converged = false;
        self.residual = f64::INFINITY;
        self.stopped = None;
    }

    /// Displacement at one node.
    pub fn displacement_at(&self, i: usize, j: usize, k: usize) -> LengthVec {
        let (nx, ny, nz) = self.nodes;
        let n = self.node(i.min(nx - 1), j.min(ny - 1), k.min(nz - 1));
        LengthVec::from_si(DVec3::new(
            self.u[3 * n],
            self.u[3 * n + 1],
            self.u[3 * n + 2],
        ))
    }

    /// The mean normal strain along an axis, from the two end faces.
    ///
    /// Measured from the displacement of the faces rather than from a gradient inside, because
    /// that is what a strain gauge on the outside of a part would read and because it is the
    /// quantity every closed form below is written in.
    pub fn mean_strain(&self, axis: usize) -> f64 {
        let axis = axis.min(2);
        let (lo, hi) = match axis {
            0 => (Face::XLow, Face::XHigh),
            1 => (Face::YLow, Face::YHigh),
            _ => (Face::ZLow, Face::ZHigh),
        };
        let mean_of = |face: Face| {
            let nodes = self.face_nodes(face);
            let sum: f64 = nodes
                .iter()
                .map(|(i, j, k)| self.u[3 * self.node(*i, *j, *k) + axis])
                .sum();
            sum / nodes.len().max(1) as f64
        };
        let length = [self.counts.0, self.counts.1, self.counts.2][axis] as f64 * self.dx;
        (mean_of(hi) - mean_of(lo)) / length
    }

    /// The fractional change in volume, to first order: the sum of the three normal strains.
    ///
    /// For a block whose [kinematics](Block::set_kinematics) are finite, the change itself,
    /// `∫J dV / V − 1` over every Gauss point: a first-order sum reads a bar stretched to 1.6 that
    /// draws in to 0.86 as 0.32 bigger where it is 0.19, and a block turned a quarter turn as 2
    /// smaller. NaN if an element is turned inside out.
    pub fn volumetric_strain(&self) -> f64 {
        if self.is_finite() {
            return self.finite_volume_change();
        }
        (0..3).map(|a| self.mean_strain(a)).sum()
    }

    /// The stress one **element** carries, as its volume mean. `None` for an index the block does not
    /// have.
    ///
    /// `D(ε̄ − ε₀)`, where `ε̄` is the element's mean strain and `ε₀` its stress-free strain. The
    /// mean strain needs no quadrature: `∫∇N dV` is exact for a trilinear shape function — it is
    /// the same vector the eigenstrain load is built from — so `ε̄` is the element's nodal
    /// displacements through `∇N` averaged over its volume, and because `D` is linear this is the
    /// volume mean of the stress at every point of the element, not a sample of it.
    ///
    /// # A mean, so it is not a peak
    ///
    /// Inside one element the strain of a trilinear field varies, and in bending it varies across
    /// the element linearly: the mean is the stress at the element's centre and the surface sees
    /// more. Where a stress gradient matters, it takes elements through the gradient — the same
    /// statement [`Block`]'s docs make about bending stiffness, and for the same reason.
    ///
    /// For a block whose [kinematics](Block::set_kinematics) are finite, the Cauchy stress of its
    /// eight Gauss points averaged over the element as it now stands, `Σ σJ / Σ J`, each point's
    /// `F̄` under the [mean dilatation](crate::Formulation::MeanDilatation); `None` too for an
    /// element turned inside out.
    pub fn stress_at(&self, e_x: usize, e_y: usize, e_z: usize) -> Option<Stress> {
        let (ex, ey, ez) = self.counts;
        if e_x >= ex || e_y >= ey || e_z >= ez {
            return None;
        }
        let e = e_x + ex * (e_y + ey * e_z);
        if self.is_finite() {
            return self.finite_stress(e);
        }
        // `∫∂N/∂x dV / V` is `±1/(4h)` on each axis, the sign by which side of the element the node
        // is on — `element::eigen_load` divided by the volume, written out here so the division is
        // one number and not three.
        let g = 0.25 / self.dx;
        let mut grad = [[0.0f64; 3]; 3];
        for c in CORNERS.iter() {
            let n = 3 * self.node(e_x + c[0], e_y + c[1], e_z + c[2]);
            for (d, side) in c.iter().enumerate() {
                let s = if *side == 0 { -g } else { g };
                for (a, row) in grad.iter_mut().enumerate() {
                    // `grad[a][d]` is `∂u_a/∂x_d`.
                    row[d] += s * self.u[n + a];
                }
            }
        }
        let free = self.eigen[e];
        let (mut exx, mut eyy, mut ezz) = (grad[0][0] - free, grad[1][1] - free, grad[2][2] - free);
        // `τ = μγ` with `γ` the engineering shear strain, the sum of the two gradients.
        let (mut gyz, mut gzx, mut gxy) = (
            grad[1][2] + grad[2][1],
            grad[2][0] + grad[0][2],
            grad[0][1] + grad[1][0],
        );
        // A plastic element's stress is `D(ε − ε₀ − εp)` at each Gauss point, and the mean of a
        // linear function of the points is that function of their means: the element's mean strain
        // less the mean of its eight plastic strains. Skipped, not subtracted as zero, for an
        // element that cannot flow, so a body with no yield strength keeps the bits it had.
        if let Some(mean) = self.mean_plastic(e) {
            exx -= mean[0];
            eyy -= mean[1];
            ezz -= mean[2];
            gyz -= mean[3];
            gzx -= mean[4];
            gxy -= mean[5];
        }
        let (lambda, mu) = self.materials[self.which[e] as usize].lame();
        let tr = exx + eyy + ezz;
        let p = Pressure::from_si;
        Some(Stress {
            xx: p(lambda * tr + 2.0 * mu * exx),
            yy: p(lambda * tr + 2.0 * mu * eyy),
            zz: p(lambda * tr + 2.0 * mu * ezz),
            yz: p(mu * gyz),
            zx: p(mu * gzx),
            xy: p(mu * gxy),
        })
    }

    /// The mean of one element's eight accepted inelastic strains, or `None` for an element whose
    /// material can neither flow nor creep.
    fn mean_plastic(&self, e: usize) -> Option<[f64; 6]> {
        let points = self.inelastic(&self.plastic, &self.crept, e)?;
        let mut mean = [0.0f64; 6];
        for p in &points {
            for (m, s) in mean.iter_mut().zip(p) {
                *m += s;
            }
        }
        Some(mean.map(|m| m / 8.0))
    }

    /// Element `e`'s inelastic strain at each Gauss point in the states `plastic` and `crept`: the
    /// plastic strain of an entry that yields, the creep strain of one that creeps. `None` for an
    /// element whose material does neither, so a body that cannot flow solves the system it
    /// always did; and a state that is only one of the two is that one's own bits, not a sum.
    fn inelastic(
        &self,
        plastic: &[[PlasticStrain; 8]],
        crept: &[[PlasticStrain; 8]],
        e: usize,
    ) -> Option<[[f64; 6]; 8]> {
        let entry = self.which[e] as usize;
        let p = self.yields[entry].and_then(|_| plastic.get(e));
        let c = self.creeps[entry].and_then(|_| crept.get(e));
        match (p, c) {
            (None, None) => None,
            (Some(p), None) => Some(p.map(|x| x.strain)),
            (None, Some(c)) => Some(c.map(|x| x.strain)),
            // A material that both yields and creeps.
            (Some(p), Some(c)) => {
                let mut out = [[0.0f64; 6]; 8];
                for (o, (a, b)) in out.iter_mut().zip(p.iter().zip(c)) {
                    for (s, (x, y)) in o.iter_mut().zip(a.strain.iter().zip(&b.strain)) {
                        *s = x + y;
                    }
                }
                Some(out)
            }
        }
    }

    /// Whether any element is of a material that can flow.
    fn can_flow(&self) -> bool {
        self.yields.iter().any(Option::is_some)
    }

    /// Whether any element is of a material that creeps.
    fn can_creep(&self) -> bool {
        self.creeps.iter().any(Option::is_some)
    }

    /// One element's twenty-four nodal displacements, in [`CORNERS`] order.
    fn gather(&self, x: &[f64], e: usize) -> [f64; DOF] {
        let (ex, ey, _) = self.counts;
        let (i, j, k) = (e % ex, (e / ex) % ey, e / (ex * ey));
        let mut out = [0.0; DOF];
        for (c, corner) in CORNERS.iter().enumerate() {
            let n = self.node(i + corner[0], j + corner[1], k + corner[2]);
            out[3 * c..3 * c + 3].copy_from_slice(&x[3 * n..3 * n + 3]);
        }
        out
    }

    /// The nodal load that the inelastic strains of `state` and `crept` apply, `∫B̄ᵀDεp dV` at
    /// the Gauss points — the eigenstrain load of a strain that is not isotropic. `None` when no
    /// point has any, so a body that has not flowed solves exactly the system it always did.
    fn plastic_load(
        &self,
        state: &[[PlasticStrain; 8]],
        crept: &[[PlasticStrain; 8]],
    ) -> Option<Vec<f64>> {
        let rows = self.rows.as_deref()?;
        let w = point_weight(self.dx);
        let mut out: Option<Vec<f64>> = None;
        for e in 0..self.which.len() {
            let Some(points) = self.inelastic(state, crept, e) else {
                continue;
            };
            if points.iter().all(|p| *p == [0.0; 6]) {
                continue;
            }
            let entry = self.which[e] as usize;
            let (lambda, mu) = self.materials[entry].lame();
            let mut fe = [0.0f64; DOF];
            for (b, p) in rows.iter().zip(&points) {
                let s = hooke(lambda, mu, p);
                for (j, f) in fe.iter_mut().enumerate() {
                    let mut acc = 0.0;
                    for r in 0..6 {
                        acc += b[r][j] * s[r];
                    }
                    *f += acc * w;
                }
            }
            let out = out.get_or_insert_with(|| vec![0.0; self.load.len()]);
            let (ex, ey, _) = self.counts;
            let (i, j, k) = (e % ex, (e / ex) % ey, e / (ex * ey));
            for (c, corner) in CORNERS.iter().enumerate() {
                let n = self.node(i + corner[0], j + corner[1], k + corner[2]);
                for a in 0..3 {
                    out[3 * n + a] += fe[3 * c + a];
                }
            }
        }
        out
    }

    /// The return at every Gauss point of every element that can flow, and the creep step of `dt`
    /// at every one that creeps, for the displacement `u`, from the accepted state. See
    /// [`Returned`].
    ///
    /// `start` is the displacement the step starts from, the last accepted one, which a creeping
    /// point's work reads: see [`creep_work`](Block::creep_work).
    fn return_all(&self, u: &[f64], start: &[f64], dt: f64) -> Returned {
        let mut out = Returned {
            plastic: self.plastic.clone(),
            crept: self.crept.clone(),
            plastic_work: 0.0,
            creep_work: 0.0,
            work: Vec::new(),
            flowed: false,
        };
        let Some(rows) = self.rows.as_deref() else {
            return out;
        };
        out.work = vec![[0.0; 2]; self.which.len()];
        let w = point_weight(self.dx);
        for e in 0..self.which.len() {
            let entry = self.which[e] as usize;
            let (yielding, creep) = (self.yields[entry], self.creeps[entry]);
            // No time, no creep: the creep strain stays where the last step left it, and a body
            // that only creeps solves as an elastic one.
            let creep = creep.filter(|_| dt > 0.0);
            if yielding.is_none() && creep.is_none() {
                continue;
            }
            let material = self.materials[entry];
            let ue = self.gather(u, e);
            let us = creep.map(|_| self.gather(start, e));
            let free = self.eigen[e];
            let (lambda, mu) = material.lame();
            for (p, b) in rows.iter().enumerate() {
                let at = |ue: &[f64; DOF]| {
                    let mut strain = [0.0f64; 6];
                    for (r, s) in strain.iter_mut().enumerate() {
                        *s = b[r].iter().zip(ue).map(|(bj, uj)| bj * uj).sum();
                    }
                    for s in &mut strain[..3] {
                        *s -= free;
                    }
                    strain
                };
                let strain = at(&ue);
                // A material that creeps carries its creep strain into a step of no time as a
                // stress-free strain; one that does not has none.
                let held = self.creeps[entry]
                    .and_then(|_| self.crept.get(e))
                    .map(|c| c[p]);
                if let (Some(yielding), Some(creep)) = (yielding, creep) {
                    let t = self.temperature.get(e).copied().unwrap_or(f64::NAN);
                    let before = (out.plastic[e][p], out.crept[e][p]);
                    match creep.respond_yielding(
                        yielding,
                        material,
                        strain,
                        before,
                        Temperature::from_si(t),
                        Time::from_si(dt),
                    ) {
                        Some((flowed, answer)) => {
                            out.plastic[e][p] = flowed.plastic;
                            let plastic = flowed.plastic_work.to_si() * w;
                            let crept =
                                self.creep_at_mean(&us, &at, before, &answer, lambda, mu) * w;
                            out.plastic_work += plastic;
                            out.creep_work += crept;
                            out.work[e][0] += plastic;
                            out.work[e][1] += crept;
                            out.crept[e][p] = answer.plastic;
                            out.flowed |= flowed.yielded || answer.yielded;
                        }
                        None => {
                            out.crept[e][p].strain = [f64::NAN; 6];
                            out.flowed = true;
                        }
                    }
                    continue;
                }
                if let Some(yielding) = yielding {
                    let point = &mut out.plastic[e][p];
                    let mut elastic = strain;
                    if let Some(held) = held {
                        for (s, c) in elastic.iter_mut().zip(&held.strain) {
                            *s -= c;
                        }
                    }
                    let answer = yielding.respond(material, elastic, *point);
                    *point = answer.plastic;
                    let plastic = answer.plastic_work.to_si() * w;
                    out.plastic_work += plastic;
                    out.work[e][0] += plastic;
                    out.flowed |= answer.yielded;
                }
                if let Some(creep) = creep {
                    let point = &mut out.crept[e][p];
                    // A temperature that is not positive and finite, or a `dt` that is not, is
                    // refused before a step is solved; were one to arrive here anyway, the point
                    // is made NaN, which the out-of-balance force reads as a failed solve.
                    let t = self.temperature.get(e).copied().unwrap_or(f64::NAN);
                    match creep.respond(
                        material,
                        strain,
                        *point,
                        Temperature::from_si(t),
                        Time::from_si(dt),
                    ) {
                        Some(answer) => {
                            let before = (PlasticStrain::default(), *point);
                            let crept =
                                self.creep_at_mean(&us, &at, before, &answer, lambda, mu) * w;
                            out.creep_work += crept;
                            out.work[e][1] += crept;
                            *point = answer.plastic;
                            out.flowed |= answer.yielded;
                        }
                        // And flowed, so the solve reads the NaN rather than returning before it
                        // looks: a point nobody can step is not a point that did not move.
                        None => {
                            point.strain = [f64::NAN; 6];
                            out.flowed = true;
                        }
                    }
                }
            }
        }
        out
    }

    /// The creep work of one point's step per unit volume, at the mean of the stresses the step
    /// starts and ends at, `½(σₙ + σₙ₊₁):Δεc`, not the point's own `σₙ₊₁:Δεc`: see
    /// [`creep_work`](Block::creep_work). `before` is the point's plastic and creep strain at the
    /// start, both subtracted from the strain at `start` for `σₙ`; `answer` is the creep half.
    fn creep_at_mean(
        &self,
        start: &Option<[f64; DOF]>,
        at: &impl Fn(&[f64; DOF]) -> [f64; 6],
        before: (PlasticStrain, PlasticStrain),
        answer: &PointResponse,
        lambda: f64,
        mu: f64,
    ) -> f64 {
        let mut elastic = start.as_ref().map_or([f64::NAN; 6], at);
        for (s, (p, c)) in elastic
            .iter_mut()
            .zip(before.0.strain.iter().zip(&before.1.strain))
        {
            *s -= p + c;
        }
        let begun = hooke(lambda, mu, &elastic);
        let at_start: f64 = begun
            .iter()
            .zip(answer.plastic.strain.iter().zip(&before.1.strain))
            .map(|(s, (after, before))| s * (after - before))
            .sum();
        0.5 * (at_start + answer.plastic_work.to_si())
    }

    /// The largest [von Mises stress](Stress::von_mises) any element carries, and which element.
    ///
    /// **A NaN anywhere is the answer**, at the first element that has one: a comparison skips a NaN,
    /// and a body whose solve went wrong in one element would otherwise report the largest of the
    /// elements that did not. `(0, [0, 0, 0])` for a body with nothing in it.
    pub fn peak_von_mises(&self) -> (Pressure, [usize; 3]) {
        let (ex, ey, ez) = self.counts;
        let mut best = (0.0f64, [0usize; 3]);
        for k in 0..ez {
            for j in 0..ey {
                for i in 0..ex {
                    let v = self
                        .stress_at(i, j, k)
                        .map_or(f64::NAN, |s| s.von_mises().to_si());
                    if v.is_nan() {
                        return (Pressure::from_si(v), [i, j, k]);
                    }
                    if v > best.0 {
                        best = (v, [i, j, k]);
                    }
                }
            }
        }
        (Pressure::from_si(best.0), best.1)
    }

    /// The net force the holds are carrying on one face, as a vector.
    ///
    /// `K·u − f` summed over the held degrees of freedom of that face's nodes. It is what a load
    /// cell under the part would read, and it is an independent route to a stress: for a uniaxial
    /// test the reaction over the area must equal the applied traction, which is equilibrium
    /// rather than an assumption.
    ///
    /// # Read the component, not the magnitude
    ///
    /// A node on an edge belongs to **two** faces, so a hold placed by one face is summed by both.
    /// With rollers on `x`, `y` and `z` low and a pull along `x`, the `y`-low face reports 2.5 N
    /// out of the 30 N the `x`-low rollers are carrying — its share of the shared edge — even
    /// though it is carrying nothing itself.
    ///
    /// The component along the face's own normal is unambiguous, because only that face's roller
    /// holds it. The magnitude is not, and taking one is the mistake this paragraph exists to stop.
    pub fn reaction(&self, face: Face) -> DVec3 {
        self.support_forces(face)
            .into_iter()
            .fold(DVec3::ZERO, |sum, (_, force)| sum + force)
    }

    /// The reaction normal to a face — the unambiguous component. See [`Block::reaction`].
    pub fn normal_reaction(&self, face: Face) -> Force {
        Force::from_si(self.reaction(face)[face.axis()])
    }

    /// Strain energy, `½ uᵀKu`, less what the stress-free and plastic strains leave unresisted.
    ///
    /// The **elastic** energy: what the body would give back if every load came off. Plastic
    /// work is not in it — that went to heat, and [`plastic_work`](Block::plastic_work) has it.
    ///
    /// For a block whose [kinematics](Block::set_kinematics) are finite, `∫W dV` of its
    /// [`NeoHookean`](crate::NeoHookean) elements over the body as built; NaN if an element is
    /// turned inside out.
    pub fn strain_energy(&self) -> Energy {
        if self.is_finite() {
            return Energy::from_si(
                self.finite_internal(&self.u)
                    .map_or(f64::NAN, |internal| internal.energy),
            );
        }
        let without_flow = self.energy_without_flow();
        let Some(fp) = self.plastic_load(&self.plastic, &self.crept) else {
            return Energy::from_si(without_flow);
        };
        // With a plastic strain `εp` as well, `½(ε−ε₀−εp)ᵀD(ε−ε₀−εp)` gains `−uᵀfp` and the
        // constant `½εpᵀDεp + ε₀ᵀDεp`, per Gauss point. The second constant is `(3λ+2μ)ε₀·tr εp`
        // and the flow keeps `tr εp` at rounding, but it is summed rather than assumed. A creep
        // strain is the same kind of strain, and `εp` here is the sum of the two.
        let cross: f64 = self.u.iter().zip(&fp).map(|(u, f)| u * f).sum();
        let w = point_weight(self.dx);
        let mut constant = 0.0;
        for e in 0..self.which.len() {
            let Some(points) = self.inelastic(&self.plastic, &self.crept, e) else {
                continue;
            };
            let entry = self.which[e] as usize;
            let (lambda, mu) = self.materials[entry].lame();
            let free = self.eigen[e];
            for p in &points {
                let s = hooke(lambda, mu, p);
                let own: f64 = s.iter().zip(p).map(|(a, b)| a * b).sum();
                let tr = p[0] + p[1] + p[2];
                constant += (0.5 * own + (3.0 * lambda + 2.0 * mu) * free * tr) * w;
            }
        }
        Energy::from_si(without_flow - cross + constant)
    }

    /// [`strain_energy`](Block::strain_energy) with every plastic strain taken as zero.
    fn energy_without_flow(&self) -> f64 {
        // `½uᵀKu` is the energy of the *total* strain, and what a body stores is the energy of the
        // part of it that is resisted. With a stress-free strain `ε₀` the stress is `D(ε − ε₀)`,
        // and the stored energy is
        //
        // ```text
        //   U = ½(ε−ε₀)ᵀD(ε−ε₀) = ½uᵀKu − uᵀf₀ + ½∫ε₀ᵀDε₀
        // ```
        //
        // where `f₀` is the eigenstrain load. Without the correction an **unresisted expansion**
        // — which is stress-free by definition — reported 0.46 J, and that is the number a reader
        // would have believed, because a body that expanded by exactly the right amount looks
        // right in every other measure.
        let ku = self.apply(&self.u);
        let mechanical = 0.5 * self.u.iter().zip(&ku).map(|(a, b)| a * b).sum::<f64>();
        if !self.eigen.iter().any(|e| *e != 0.0) {
            return mechanical;
        }
        let f0 = self.eigen_load();
        let cross: f64 = self.u.iter().zip(&f0).map(|(u, f)| u * f).sum();
        // `½∫ε₀ᵀDε₀` per element: `ε₀ = e·I` gives `½·3e·(3λ+2μ)e·V`, element by element because
        // the eigenstrain and the material both vary.
        let (nx, ny, nz) = self.counts;
        let volume = self.dx.powi(3);
        let mut constant = 0.0;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let e = i + nx * (j + ny * k);
                    let strain = self.eigen[e];
                    if strain == 0.0 {
                        continue;
                    }
                    let (lambda, mu) = self.materials[self.which[e] as usize].lame();
                    constant += 1.5 * (3.0 * lambda + 2.0 * mu) * strain * strain * volume;
                }
            }
        }
        mechanical - cross + constant
    }

    /// Work done by the applied loads, `Σ f·u`.
    ///
    /// Independent of [`Block::strain_energy`]: one comes from the stiffness, the other from the
    /// loads. At equilibrium they are in the ratio Clapeyron's theorem gives, and that they are is
    /// a check rather than a restatement.
    pub fn work_done(&self) -> Energy {
        // The **applied** loads only, which is what the name says and what Clapeyron's theorem is
        // about. A stress-free strain does no work on the body: it is not a force somebody applied,
        // it is the body wanting to be a different size, and `energy_balance` says so by comparing
        // the two quantities rather than by folding one into the other.
        Energy::from_si(
            self.load
                .iter()
                .zip(&self.u)
                .map(|(f, u)| f * u)
                .sum::<f64>(),
        )
    }

    /// How far `2U = Σf·u` is from holding, relative to the work.
    ///
    /// Clapeyron's theorem is about a body loaded from outside, so it is **not** a statement about
    /// a body carrying a stress-free strain: an unresisted expansion stores nothing and no load did
    /// any work, and the identity is `0 = 0` rather than a check. Zero is returned there for the
    /// same reason it is returned for an unloaded body — there is nothing to be relative to.
    ///
    /// Nor about a body that has **flowed**. The theorem is that a linear body's loads do twice the
    /// work its energy stores, because the load rose with the displacement from nothing; past yield
    /// the load did not, and part of the work is not stored at all. What holds instead is
    /// [`work_in`](Block::work_in) `=` [`strain_energy`](Block::strain_energy) `+`
    /// [`plastic_work`](Block::plastic_work), which this does not read.
    ///
    /// Nor about a body whose [kinematics](Block::set_kinematics) are finite, which is not linear:
    /// NaN there, so a comparison that asks whether it is small fails rather than passes.
    pub fn energy_balance(&self) -> f64 {
        if self.is_finite() {
            return f64::NAN;
        }
        let (u, w) = (self.strain_energy().to_si(), self.work_done().to_si());
        if w.abs() <= 0.0 {
            0.0
        } else {
            (2.0 * u - w).abs() / w.abs()
        }
    }

    /// Whether the last solve met its tolerance.
    pub fn converged(&self) -> bool {
        self.converged
    }

    /// The relative residual the last solve reached.
    ///
    /// For a block whose [kinematics](Block::set_kinematics) are finite, the out-of-balance force
    /// over the larger of the loads, the internal force, and what rounding leaves of the stresses
    /// inside the elements over the tolerance asked for — so that it is within the tolerance
    /// exactly when the solve [converged](Block::converged), whether at the tolerance or at
    /// rounding. A body moved by its holds alone, turned and unstressed, has nothing else to be
    /// read against.
    pub fn residual(&self) -> f64 {
        self.residual
    }

    /// Why the last solve did not converge, by name, or `None` if it did; for a block never solved,
    /// or changed since, "equilibrium residual" at an infinite residual. A call refused before it
    /// solved — [`advance`](Block::advance) given a negative step — is not a solve and changes
    /// nothing here. [`Domain::step`] returns this, and it is here so that a caller who solves for
    /// itself says the same thing in the same words. The first that applies:
    ///
    /// - for a block whose [kinematics](Block::set_kinematics) are finite, what it carries that
    ///   only a small-strain body can — a [stress-free strain](Block::stress_free_strain) set
    ///   after — named by
    ///   [`small_strain_only`](Block::small_strain_only);
    /// - for a finite block, a step of `2⁻²⁰` of the way toward the loads that was still too long:
    ///   its holds alone turned an element inside out, or the run from there would not settle
    ///   however heavily the body was slowed — an element turned inside out on the way, or the
    ///   energy rose. The detail is how far along **this solve's** way the body got, `0` to `1`,
    ///   from where it started — which, after a solve that stopped short, is where that one left it;
    /// - "equilibrium residual", the [`residual`](Block::residual) the solve stopped at: the
    ///   steps ran out, or the residual stopped being a number.
    ///
    /// The second used to be the third, and read as a solve that had nearly converged: a cube
    /// turned 180° by its boundary was refused at a residual of `4.9e-9`, measured, where what had
    /// happened is that it would not settle `0.49994` of the way there — flat, which is what the
    /// straight line in displacement makes of a half turn at its middle.
    pub fn refusal(&self) -> Option<Violation> {
        (!self.converged).then(|| self.refused())
    }

    /// [`refusal`](Block::refusal)'s words, whether or not the last solve converged.
    fn refused(&self) -> Violation {
        let carried = self.small_strain_only();
        // On a finite body only a stress-free strain can be carried — a yield strength and creep
        // are refused it — so the join below names one today. It is a list so that a refusal
        // added to `small_strain_only` is named without a second edit here.
        if self.is_finite() && !carried.is_empty() {
            return Violation::at(
                self.name.clone(),
                format!("{} on a body of finite kinematics", carried.join(" and ")),
                f64::NAN,
            );
        }
        if let Some((reached, why)) = self.stopped {
            return Violation::at(self.name.clone(), why.words(), reached);
        }
        Violation::at(self.name.clone(), "equilibrium residual", self.residual)
    }

    /// How many degrees of freedom are free to move.
    pub fn free_dofs(&self) -> usize {
        self.held.iter().filter(|h| !**h).count()
    }

    /// Solve for the displacement.
    ///
    /// Conjugate gradients on the held-out system: a degree of freedom that is held is removed
    /// from the iteration entirely rather than penalised with a large diagonal, so the condition
    /// number is the physics' and not a number somebody picked.
    ///
    /// Returns whether it converged. `false` means the answer is shaped like an answer and is not
    /// one, which is why [`Domain::step`] refuses on it.
    ///
    /// A block whose [kinematics](Block::set_kinematics) are finite is solved by dynamic relaxation
    /// instead, with a budget of 200 steps per degree of freedom: each step is
    /// one evaluation of the internal force, and many more of them are needed than of `K·x`.
    pub fn solve(&mut self, tolerance: f64) -> bool {
        self.solve_within(tolerance, self.budget())
    }

    /// The iterations a solve gets: conjugate gradients' per degree of freedom, or dynamic
    /// relaxation's for a finite body. One place, so `solve` and `advance` cannot disagree.
    fn budget(&self) -> usize {
        let per = if self.is_finite() {
            RELAXATION_BUDGET
        } else {
            ITERATION_BUDGET
        };
        per * self.u.len() + 64
    }

    /// Solve, spending at most `max_iterations`.
    pub fn solve_within(&mut self, tolerance: f64, max_iterations: usize) -> bool {
        self.solve_over(tolerance, max_iterations, 0.0)
    }

    /// Solve for the body at the end of a time step of `dt`, through which every material
    /// [`set_creep`](Block::set_creep) made creep has crept, at the loads, holds and temperature
    /// it has now. Returns whether it converged, as [`solve`](Block::solve) does.
    ///
    /// For a body with nothing that creeps it **is** `solve`, bit for bit, and so is a `dt` of
    /// zero for any body. `false`, and nothing changed, for a `dt` that is negative or not finite,
    /// or for a creeping body that no [`set_temperature`](Block::set_temperature) has given a
    /// temperature.
    ///
    /// Loads and holds are taken as constant through the step, at their values now — the
    /// backward-Euler statement, first order in `dt` wherever the stress changes within it.
    pub fn advance(&mut self, dt: Time, tolerance: f64) -> bool {
        let dt = dt.to_si();
        if !(dt >= 0.0 && dt.is_finite()) {
            return false;
        }
        if dt > 0.0 && self.can_creep() && self.temperature.is_empty() {
            return false;
        }
        self.solve_over(tolerance, self.budget(), dt)
    }

    /// A solve at the end of a step of `dt`, which nothing but creep reads.
    fn solve_over(&mut self, tolerance: f64, max_iterations: usize, dt: f64) -> bool {
        // What a solve changes came from outside: the loads and the stress-free strain are both
        // stated by a caller and neither crossed the bus. What stating the strain itself changed is
        // counted where it is stated. Counted **here** rather than in `step`,
        // because an application that re-solves between steps — which is what a coupling to a
        // temperature field does — would otherwise move the energy without the books moving with
        // it, and the audit would stop a run that was right.
        //
        // **And what flow turned into heat came from outside too.** The work a solve took in is
        // what the body keeps plus what its plastic flow dissipated; counting only the first made
        // a bar stretched past yield and released report no work taken in at all, where its grip
        // had done `σy·εp + H·εp²/2` per unit volume.
        let before = self.strain_energy().to_si() + self.dissipated + self.creep_work;
        self.stopped = None;
        let outcome = if self.is_finite() {
            self.solve_finite(tolerance, max_iterations)
        } else if self.can_flow() || self.can_creep() {
            self.solve_plastic(tolerance, max_iterations, dt)
        } else {
            self.iterations = 1;
            self.solve_inner(tolerance, max_iterations, self.value.clone(), None)
        };
        self.received += self.strain_energy().to_si() + self.dissipated + self.creep_work - before;
        outcome
    }

    /// The work put into the body from outside by every solve so far: what it holds as
    /// [`strain_energy`](Block::strain_energy) plus what its flow dissipated as
    /// [`plastic_work`](Block::plastic_work) and its creep as [`creep_work`](Block::creep_work),
    /// and what its crack's growth by [`grow_crack`](Block::grow_crack) released as
    /// [`fracture_work`](Block::fracture_work), counted as each solve changed them.
    ///
    /// A path's work, not a state's: the loads and the stress-free strain are stated by the caller
    /// and none of them crossed a bus, so this is the books' only record of them. For a body loaded
    /// slowly enough to be in equilibrium all the way — what a static solve assumes — it is the
    /// integral of the load against the displacement it moved through.
    pub fn work_in(&self) -> Energy {
        Energy::from_si(self.received + self.stated)
    }

    /// The initial-stress iteration [`set_yield`](Block::set_yield) describes: elastic solves with
    /// the plastic strains as a load, until the out-of-balance force is gone.
    ///
    /// The accepted state changes only when it converges. A solve that runs out of passes leaves
    /// the body's history where the last accepted solve put it, with the last iterate as its
    /// displacement and `converged` false — the same contract as a linear solve that runs out.
    fn solve_plastic(&mut self, tolerance: f64, max_iterations: usize, dt: f64) -> bool {
        let mut extra = self.plastic_load(&self.plastic, &self.crept);
        // Where the step starts, for the creep's work. A yielding body does not read it.
        let accepted = if self.can_creep() {
            self.u.clone()
        } else {
            Vec::new()
        };
        let mut start = self.value.clone();
        let mut inner = tolerance;
        let mut previous = f64::NAN;
        for pass in 1..=PLASTIC_BUDGET {
            self.iterations = pass;
            if !self.solve_inner(inner, max_iterations, start, extra.as_deref()) {
                return false;
            }
            let returned = self.return_all(&self.u, &accepted, dt);
            if pass == 1 && !returned.flowed {
                // Nothing flowed from the accepted state, so the plastic load just solved with is
                // this displacement's own and the linear solve is the answer, bits and residual.
                return true;
            }
            let next = self.plastic_load(&returned.plastic, &returned.crept);
            // The out-of-balance force on the free degrees of freedom, `f − ∫B̄ᵀσ dV`, against
            // the larger of the loads and the internal force — the second because a body held at a
            // prescribed displacement has no loads at all.
            let ku = self.apply(&self.u);
            let eigen = self.eigen_load();
            let (mut out, mut loads, mut inside) = (0.0f64, 0.0f64, 0.0f64);
            for i in 0..ku.len() {
                let mut b = self.load[i] + eigen[i];
                if let Some(fp) = &next {
                    b += fp[i];
                }
                let internal = ku[i] - (b - self.load[i]);
                loads += b * b;
                inside += internal * internal;
                if !self.held[i] {
                    out += (b - ku[i]) * (b - ku[i]);
                }
            }
            let scale = loads.sqrt().max(inside.sqrt()).max(f64::MIN_POSITIVE);
            let relative = out.sqrt() / scale;
            self.residual = relative;
            if relative.is_nan() {
                self.converged = false;
                return false;
            }
            // A fixed point approached at rate `ρ` is `1/(1 − ρ)` of the last correction away, so
            // the error is estimated from the rate and not read off the correction. The rate needs
            // two passes; a NaN rate fails the comparison, so the first never stops here.
            //
            // **Except at the floor.** Below the tolerance each elastic solve is taken to, a
            // correction is that solve's own rounding, and the rate between two of them is noise:
            // measured, a confined column reached `2.7e-16`, read a rate above one and ran out of
            // passes at an answer it had found. What the floor concedes is `1/(1 − ρ)` of it, a
            // tenth of the tolerance until `ρ` passes `0.99`.
            let rate = relative / previous;
            let floor = 1e-3 * tolerance;
            if pass > 1
                && (relative <= floor || (rate < 1.0 && relative <= (1.0 - rate) * tolerance))
            {
                self.plastic = returned.plastic;
                self.crept = returned.crept;
                self.dissipated += returned.plastic_work;
                self.creep_work += returned.creep_work;
                if !returned.work.is_empty() {
                    self.work.resize(returned.work.len(), [0.0; 2]);
                    for (kept, this) in self.work.iter_mut().zip(&returned.work) {
                        kept[0] += this[0];
                        kept[1] += this[1];
                    }
                }
                self.converged = true;
                return true;
            }
            previous = relative;
            extra = next;
            start = self.u.clone();
            // The elastic solve's own residual is a floor under the out-of-balance force, so each
            // later one is taken a thousand times tighter than the answer is asked for.
            inner = 1e-3 * tolerance;
        }
        self.converged = false;
        false
    }

    /// Conjugate gradients from `start`, for the applied loads, the stress-free strain's load and
    /// `extra`.
    fn solve_inner(
        &mut self,
        tolerance: f64,
        max_iterations: usize,
        start: Vec<f64>,
        extra: Option<&[f64]>,
    ) -> bool {
        // **The iterate starts at the prescribed values, not at zero** — or at the last iterate,
        // which holds them too. Everything below keeps the search direction zero on a held degree
        // of freedom, so whatever `x` holds there at the start it holds at the end — which is how a
        // prescribed motion enters the system without a penalty stiffness or a row elimination.
        let mut x = start;
        // The applied loads plus whatever a stress-free strain contributes. Summed here rather
        // than accumulated into `load`, so `unload` still means *no applied load* and setting a
        // traction twice does not leave a thermal load behind it.
        let mut b = self.load.clone();
        for (i, e) in self.eigen_load().into_iter().enumerate() {
            b[i] += e;
        }
        if let Some(extra) = extra {
            for (bi, e) in b.iter_mut().zip(extra) {
                *bi += e;
            }
        }

        let ax = self.apply(&x);
        let mut r = vec![0.0; x.len()];
        for (i, ri) in r.iter_mut().enumerate() {
            *ri = if self.held[i] { 0.0 } else { b[i] - ax[i] };
        }
        let mut p = r.clone();
        let mut rr: f64 = r.iter().map(|v| v * v).sum();
        // Measured against whichever is bigger: the loads, or the first residual. Under pure
        // displacement control there are no loads at all, and dividing by their norm would report
        // a relative residual of `1e300` for a solve that is converging perfectly well.
        let scale: f64 = b
            .iter()
            .map(|v| v * v)
            .sum::<f64>()
            .sqrt()
            .max(rr.sqrt())
            .max(f64::MIN_POSITIVE);

        let mut iterations = 0;
        while rr.sqrt() / scale > tolerance && iterations < max_iterations {
            let mut ap = self.apply(&p);
            for (i, held) in self.held.iter().enumerate() {
                if *held {
                    ap[i] = 0.0;
                }
            }
            let pap: f64 = p.iter().zip(&ap).map(|(a, b)| a * b).sum();
            if pap <= 0.0 {
                // Not positive definite on the free set, which for this operator means the holds
                // left a rigid motion in. Stopping is right; returning one of the infinitely many
                // answers is not.
                break;
            }
            let alpha = rr / pap;
            for (xi, pi) in x.iter_mut().zip(&p) {
                *xi += alpha * pi;
            }
            for (ri, api) in r.iter_mut().zip(&ap) {
                *ri -= alpha * api;
            }
            let rr_next: f64 = r.iter().map(|v| v * v).sum();
            let beta = rr_next / rr;
            for (pi, ri) in p.iter_mut().zip(&r) {
                *pi = ri + beta * *pi;
            }
            rr = rr_next;
            iterations += 1;
        }

        self.u = x;
        self.residual = rr.sqrt() / scale;
        self.converged = self.residual <= tolerance;
        self.converged
    }

    /// `K·x`, assembled element by element.
    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; x.len()];
        let (ex, ey, ez) = self.counts;
        let mut map = [0usize; 8];
        for e_z in 0..ez {
            for e_y in 0..ey {
                for e_x in 0..ex {
                    for (c, corner) in CORNERS.iter().enumerate() {
                        map[c] = self.node(e_x + corner[0], e_y + corner[1], e_z + corner[2]);
                    }
                    let ke = &self.kes[self.which[e_x + ex * (e_y + ey * e_z)] as usize];
                    for a in 0..DOF {
                        let row = 3 * map[a / 3] + a % 3;
                        let mut acc = 0.0;
                        for b in 0..DOF {
                            acc += ke[a * DOF + b] * x[3 * map[b / 3] + b % 3];
                        }
                        y[row] += acc;
                    }
                }
            }
        }
        y
    }
}

impl Domain for Block {
    fn name(&self) -> &str {
        &self.name
    }

    /// [`Kind::QuasiStatic`]: each step is an equilibrium solve, the solution of an elliptic
    /// problem, not a march with a stability limit. A body that yields or creeps carries its
    /// inelastic strain from step to step, and a step's `dt` is the time it creeps for.
    fn kind(&self) -> Kind {
        Kind::QuasiStatic
    }

    /// [`advance`](Block::advance) by `dt`: a solve, and for a body that creeps, a solve at the end
    /// of `dt` of creep. A creeping body is refused by name a `dt` that is negative or not finite,
    /// and a step of any time with no temperature.
    fn step(&mut self, _t: Time, dt: Time, _bus: &mut Exchange) -> Result<(), Violation> {
        // A body that cannot creep reads no time, as it never did, so no time is refused for it.
        if !self.can_creep() {
            if self.solve(1e-10) {
                return Ok(());
            }
            return Err(self.refused());
        }
        let seconds = dt.to_si();
        if !(seconds >= 0.0 && seconds.is_finite()) {
            return Err(Violation::at(self.name.clone(), "time step", seconds));
        }
        if seconds > 0.0 && self.temperature.is_empty() {
            return Err(Violation::at(
                self.name.clone(),
                "creep temperature",
                f64::NAN,
            ));
        }
        if self.advance(dt, 1e-10) {
            return Ok(());
        }
        Err(self.refused())
    }

    /// The strain energy the body is holding, less what was put into it from outside.
    ///
    /// Two contributions rather than their difference, because `Ledger::add` raises an entry's
    /// *scale* to the largest thing added to it and the audit judges a change against that. A body
    /// at equilibrium has the two in balance and their sum near zero, so pre-summing would leave a
    /// scale of nothing and make the first joule of rounding a hundred-percent error.
    ///
    /// Three for a body that can flow: the plastic work is energy the loads put in that the body
    /// does not hold, and until something takes it as heat it is booked here, where it was made.
    fn ledger(&self) -> Ledger {
        let ledger = Ledger::new()
            .with(quantity::ENERGY, self.strain_energy().to_si())
            .with(quantity::ENERGY, -self.received)
            .with(quantity::ENERGY, -self.stated);
        let ledger = if self.can_flow() {
            ledger.with(quantity::ENERGY, self.dissipated)
        } else {
            ledger
        };
        // And a fourth for one that creeps, for the same reason.
        let ledger = if self.can_creep() {
            ledger.with(quantity::ENERGY, self.creep_work)
        } else {
            ledger
        };
        // And one for a cracked body, whose growth turned energy into crack.
        if self.crack.is_some() {
            ledger.with(quantity::ENERGY, self.fractured)
        } else {
            ledger
        }
    }

    fn readings(&self) -> Vec<Reading> {
        let mut out = vec![
            Reading::new(
                &self.name,
                "strain energy",
                self.strain_energy().to_si(),
                "J",
            ),
            Reading::new(&self.name, "strain x", self.mean_strain(0), ""),
            Reading::new(&self.name, "strain y", self.mean_strain(1), ""),
            Reading::new(&self.name, "strain z", self.mean_strain(2), ""),
            Reading::new(&self.name, "volume change", self.volumetric_strain(), ""),
            Reading::new(
                &self.name,
                "peak von Mises",
                self.peak_von_mises().0.to_si(),
                "Pa",
            ),
            Reading::new(&self.name, "residual", self.residual, ""),
        ];
        // **Only for a body that carries one**, the way a block reports `melted` only if it can
        // melt. The peak stress-free strain is what says the coupling is live: a structure driven
        // by a temperature field that reported nothing but zeros would read as *no thermal stress*
        // rather than as *not connected*, and the second is the one that actually happened.
        let peak = self
            .eigen
            .iter()
            .fold(0.0f64, |m, e| if e.abs() > m.abs() { *e } else { m });
        if peak != 0.0 {
            out.push(Reading::new(&self.name, "free strain", peak, ""));
        }
        if peak != 0.0 || self.can_flow() || self.can_creep() || self.crack.is_some() {
            out.push(Reading::new(
                &self.name,
                "work in",
                self.work_in().to_si(),
                "J",
            ));
        }
        // A cracked body says how far it has grown and what that released, and what its front
        // would release now — where that is the quantity a toughness is compared with, which
        // `energy_release_rate` says when it is not.
        if let Some(g) = self.energy_release_rate() {
            out.push(Reading::new(
                &self.name,
                "energy release rate",
                g.to_si(),
                "J/m²",
            ));
        }
        if let Some(length) = self.crack_length() {
            out.push(Reading::new(
                &self.name,
                "crack length",
                length.to_si(),
                "m",
            ));
            out.push(Reading::new(
                &self.name,
                "fracture work",
                self.fractured,
                "J",
            ));
        }
        // A body that creeps says how far and what it cost, the way one that flows does.
        if self.can_creep() {
            out.push(Reading::new(
                &self.name,
                "peak creep strain",
                self.peak_creep_strain().0,
                "",
            ));
            out.push(Reading::new(&self.name, "creep work", self.creep_work, "J"));
        }
        // And only for a body that can flow: a peak of zero there says *did not yield*, which a
        // body with no yield strength has no business saying.
        if self.can_flow() {
            out.push(Reading::new(
                &self.name,
                "peak plastic strain",
                self.peak_plastic_strain().0,
                "",
            ));
            out.push(Reading::new(
                &self.name,
                "plastic work",
                self.dissipated,
                "J",
            ));
        }
        // How many passes the inelastic solve took, which creep makes as many of as flow does.
        if self.can_flow() || self.can_creep() {
            out.push(Reading::new(
                &self.name,
                "plastic iterations",
                self.iterations as f64,
                "",
            ));
        }
        out
    }

    /// The residual says how well the solve converged, not what the body did, and so does how
    /// many passes the plastic solve took. See [`Domain::diagnostics`].
    fn diagnostics(&self) -> &'static [&'static str] {
        if self.can_flow() || self.can_creep() {
            &["residual", "plastic iterations"]
        } else {
            &["residual"]
        }
    }

    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }

    /// **And mutably**, because a domain that can be read and not written is one a coupling can
    /// only fail at silently. `Simulation::domain_as_mut` returns `None` when this is not
    /// implemented, and a caller that wrote through it would do nothing and report nothing —
    /// which is how a whole coupled body came back reporting zero strain that read as *no stress*
    /// rather than as *not connected*.
    fn as_any_mut(&mut self) -> Option<&mut dyn std::any::Any> {
        Some(self)
    }

    /// The **magnitude** of the displacement, the same scalar [`Waves`](crate::Waves) offers.
    ///
    /// Added later than it should have been. A static solve's displacement is exactly as drawable as a
    /// dynamic one's, and without this the whole analysis layer could see neither — a layer whose rule
    /// is to dispatch on the shape of the data gives no picture to a domain that offers no shape. Both
    /// halves of this crate were invisible for as long as the crate has existed.
    ///
    /// `|u|` costs the sign: a bar in tension and one in compression draw the same. That is the trade
    /// for the one scalar `as_field` nominates, and it is the right one — a component would be zero
    /// everywhere for a shear case viewed along the wrong axis.
    fn as_field(&self) -> Option<&dyn ScalarField> {
        Some(self)
    }

    fn checkpoint(&mut self) {
        self.saved = Some(Box::new(Saved {
            u: self.u.clone(),
            held: self.held.clone(),
            value: self.value.clone(),
            load: self.load.clone(),
            received: self.received,
            eigen: self.eigen.clone(),
            stated: self.stated,
            plastic: self.plastic.clone(),
            dissipated: self.dissipated,
            crept: self.crept.clone(),
            creep_work: self.creep_work,
            work: self.work.clone(),
            temperature: self.temperature.clone(),
            crack: self.crack,
            fractured: self.fractured,
        }));
    }

    fn restore(&mut self) {
        if let Some(s) = self.saved.take() {
            self.u = s.u;
            self.held = s.held;
            self.value = s.value;
            self.load = s.load;
            self.received = s.received;
            self.eigen = s.eigen;
            self.stated = s.stated;
            self.plastic = s.plastic;
            self.dissipated = s.dissipated;
            self.crept = s.crept;
            self.creep_work = s.creep_work;
            self.work = s.work;
            self.temperature = s.temperature;
            self.crack = s.crack;
            self.fractured = s.fractured;
            // A yield strength given after the checkpoint is a property of the body, not of its
            // state, and is kept; the history it needs starts at nothing.
            if self.can_flow() && self.plastic.is_empty() {
                self.plastic = vec![[PlasticStrain::default(); 8]; self.which.len()];
            }
            // And a creep law, the same.
            if self.can_creep() && self.crept.is_empty() {
                self.crept = vec![[PlasticStrain::default(); 8]; self.which.len()];
            }
        }
    }
}

impl ScalarField for Block {
    /// **Metres** — what a displacement is.
    fn unit(&self) -> &'static str {
        "m"
    }

    /// `|u|` trilinearly interpolated between nodes, clamped at the faces.
    ///
    /// Clamped rather than extrapolated: outside the body no displacement is defined, and continuing
    /// the gradient would draw material moving where there is none.
    ///
    /// Zero, not NaN, for a position that is not a number, which is what it always answered; the
    /// fields [`Block::field`] hands over answer NaN.
    fn at(&self, p: pantometry_core::units::LengthVec, _t: pantometry_core::units::Time) -> f64 {
        self.trilinear(p, |n| {
            let n = 3 * n;
            (self.u[n] * self.u[n] + self.u[n + 1] * self.u[n + 1] + self.u[n + 2] * self.u[n + 2])
                .sqrt()
        })
        .unwrap_or(0.0)
    }
}
