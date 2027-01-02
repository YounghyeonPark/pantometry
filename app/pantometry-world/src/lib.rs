//! A world described as data, run against the pantometry SDK, and drawn.
//!
//! This is the workspace's first consumer, and its first job is not to be a good application.
//! It is to be an *outside* user of the library — one that reaches for the API the way a
//! stranger would rather than the way its author remembers it — and to write down every place
//! that turns out to be awkward. A library with no consumers is a library whose ergonomics
//! nobody has measured.
//!
//! Findings are collected in `FRICTION.md` beside this crate. Forty-three of the fifty are
//! fixed — this crate is the record of what the API was like before, and the reason it changed.
//! Both counts are under test now — `counts_in_prose.rs` walks seven places this number is
//! written and this line is one of them. It had been stale for two releases before it was.
//!
//! The layers it once carried are libraries now. `pantometry-scene` owns capture, and this crate is
//! left with what an *application* actually is: a file format, the domain types that format names,
//! and one place saying how far each field extends. A consumer that wants to draw a run no longer
//! has to reach into a binary that is `publish = false` to do it.

#![deny(missing_docs)]

use pantometry::core::mixture::Mix;
// `Surface` is one of this format's own words already, for what a face radiates or a cut follows.
use pantometry::mechanics::{Clump, Clumps, Elasticity, Sphere, Surface as Bounciness, Wall};
use pantometry::prelude::*;
use pantometry::units::{DynamicViscosity, ThermalConductivity};
// `Reading` belongs below the layers, because it crosses one: a domain produces it and a view
// consumes it, and neither should have to depend on this application to name the type.
pub use pantometry::core::Reading;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

// `Room` is in the prelude now (it was not, though `Tube` was — FRICTION 5). Still aliased,
// because this crate has a `DomainSpec::Room` variant of its own and that name is the right
// one on both sides. That collision is the app's problem and not the library's.
use pantometry::molecular as pantometry_molecular;
use pantometry::prelude::Room as AcousticRoom;

pub mod beam;
pub mod fit;
pub mod heater;
pub mod library;
pub mod light;
pub mod presets;
pub mod references;
pub mod templates;
pub mod verify;

use beam::Beam;
use heater::Heater;
pub use library::{from_library, library_entry, LibraryEntry, LIBRARY};
use light::Light;
pub use references::Reference;

/// What to simulate, in a form that can be written down rather than compiled in.
///
/// `deny_unknown_fields`, on this and on every type below it, and the reason is worth stating.
/// `serde` discards unknown keys by default, which is right for a wire protocol that must
/// tolerate a newer peer and wrong for a document somebody saved. A key this format does not
/// know is a typo or a version skew, and either way discarding it makes the file say something
/// the code will not do — silently, with the field falling back to its `Default`.
///
/// That happened. `main.rs`'s own built-in scene kept the pre-`release` spelling for two
/// commits after the format changed, and nothing failed: `mode` and `amplitude_pa` were
/// dropped, `Release::default()` filled in the same (1,1) mode at 1 Pa, and the output was
/// byte-identical. Editing those keys was a no-op that reported success.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Scene {
    /// Which revision of this format the file is written in.
    ///
    /// **Absent means 1**, which is what every scene written before this field existed is. That
    /// default is the whole design: a reader can tell an old file from a new one, and does not
    /// have to guess from which keys happen to be present.
    ///
    /// A version this build does not know is [refused](Scene::check_version) rather than read
    /// hopefully. `serde`'s `deny_unknown_fields` already catches a key that was added; it cannot
    /// catch a key whose *meaning* changed, and that is what a version number is for.
    ///
    /// The promise attached to it is narrow and worth stating exactly: **within one version, a
    /// file that loads today loads tomorrow.** A change that would alter what an existing file
    /// means bumps this. A change that only adds an optional key does not.
    #[serde(default = "default_format")]
    pub format: u32,
    /// Shown in the output; has no effect on the physics.
    pub title: String,
    /// How the domains interact. See [`ScheduleSpec`].
    #[serde(default)]
    pub schedule: ScheduleSpec,
    /// The domains, in declaration order — which is execution order for the staggered
    /// schedules, so it is part of the physics and not a formatting choice.
    pub domains: Vec<DomainSpec>,
    /// How long to run, in seconds.
    pub duration_s: f64,
    /// How many frames to capture over that duration.
    ///
    /// **Pictures, and — until `window_s` existed — the step as well.** The run advanced by
    /// `duration_s / frames` and each domain subdivided that into whole substeps no longer than
    /// its own stability limit, so the step was `window / ceil(window / limit)` and the accuracy
    /// followed the frame count. Measured on `15-a-hot-spot-in-a-block`, whose peak reads 5.177,
    /// 7.027, 8.065 and 8.186 K at 2, 11, 101 and 1601 frames: **asking for more pictures changed
    /// the answer by 58%**, and nothing said so. State [`window_s`](Scene::window_s) and this
    /// becomes what its name says.
    pub frames: usize,
    /// The coupling window: how often the domains meet on the bus, in seconds.
    ///
    /// **The step is a physics decision and `frames` is not one.** This is what separates them.
    /// The run takes `ceil(duration_s / window_s)` steps of `duration_s / that`, and `frames`
    /// only chooses which of those steps are photographed — so raising it adds pictures and
    /// cannot move a number.
    ///
    /// Absent means the old behaviour, `steps = frames`, because a scene written before this key
    /// existed meant exactly that and changing it silently would move every answer in the
    /// repository at once. `verify` reports how much the window is hiding and refuses above half
    /// a percent, which is how a scene without this key learns it needs one.
    ///
    /// A stability limit is not an accuracy limit and this is the difference: `Solid3D`'s limit on
    /// `15-a-hot-spot-in-a-block` is 2.414e-3 s, and at a fifth of that the scene is still 14%
    /// from its own grid's converged answer. `max_stable_dt` says what will not diverge; this says
    /// what will be right.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub window_s: Option<f64>,
    /// The relative conservation drift the run may accumulate before it is refused.
    ///
    /// Exposed because it is a property of the scene and not of the engine: a scene with a
    /// dissipative boundary legitimately drifts where a closed one does not.
    #[serde(default = "default_tolerance")]
    pub conservation_tolerance: f64,
    /// Per-quantity overrides, by channel name — `"energy"`, `"momentum"`, `"mass"`, `"charge"`,
    /// `"photons"`.
    ///
    /// The default above applies to everything not named here. A scene mixing schemes of
    /// different achievable accuracy needs this: a Barnes-Hut tree gives up exact momentum by
    /// construction while energy in a rigid room is exact to `1e-15`, and under one number either
    /// the momentum check refuses a correct run or the energy check stops seeing anything.
    ///
    /// A name this format does not know is **refused**, not ignored. A typo here would silently
    /// leave a quantity at the default — which is the shape of failure that turns an audit off,
    /// and this format has been bitten by exactly that once already with `aluminum`.
    #[serde(default)]
    pub tolerance_for: std::collections::BTreeMap<String, f64>,
    /// Substances this scene defines, by the name its domains will use.
    ///
    /// The catalogue holds nine materials and the [library] a few more, and the world
    /// holds hundreds of thousands, so this is the door that matters: a `Substance` is data, so
    /// anything with a datasheet can be written here and used exactly as a catalogue entry is. A
    /// name either of those already answers to is refused here, so two files saying it mean one thing. Nothing downstream can tell the difference, and the
    /// [Stefan front of a declared gallium](https://docs.rs/pantometry) is checked against Neumann's exact
    /// solution to the same standard as ice.
    ///
    /// ```json
    /// "materials": {
    ///   "gallium": {
    ///     "name": "gallium (99.99%)",
    ///     "density": 5904.0,
    ///     "thermal": { "conductivity": 40.6, "specific_heat": 371.0,
    ///                  "expansion": 1.8e-5, "emissivity": 0.1 },
    ///     "fusion": { "melting_point": 302.91, "latent_heat": 80160.0 }
    ///   }
    /// }
    /// ```
    ///
    /// A `BTreeMap` and not a `HashMap`, because the names come back out in error messages and a
    /// message whose word order changes between runs of the same file is not a message anybody can
    /// diff. Determinism is a promise this workspace makes about every byte it emits.
    ///
    /// Three things are refused rather than accepted quietly, and [`Palette`] says why each: an
    /// impossible substance, a name that shadows the catalogue, and — the one worth reading —
    /// a declaration that nothing goes on to use.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub materials: BTreeMap<String, Substance>,
    /// Composites this scene defines, by the name its domains will use.
    ///
    /// The other half of [`Scene::materials`], and the one that needed `Mix` to exist. A motor is copper,
    /// steel, magnets and air; a board is FR-4, copper and solder; a buffer is wax in a metal matrix. Each
    /// wants to be **one** material a coarse grid can hold, and its properties are not the properties of
    /// its main constituent.
    ///
    /// ```json
    /// "composites": {
    ///   "buffer": {
    ///     "parts": [
    ///       { "material": "octadecane", "volume_fraction": 0.8 },
    ///       { "material": "aluminium",  "volume_fraction": 0.2 }
    ///     ],
    ///     "conductivity_w_per_m_k": 12.5,
    ///     "emissivity": 0.9
    ///   }
    /// }
    /// ```
    ///
    /// **`volume_fraction`, spelled out, because volume and mass are the trap.** Volumetric heat capacity
    /// is volume-additive and specific heat is mass-weighted, and confusing them is worth 46% on a copper
    /// and FR-4 board — see [`Mix::specific_heat`](pantometry::core::mixture::Mix::specific_heat). Wax filling
    /// 80% of a volume is 54.7% of the mass, so its latent heat dilutes to 133 kJ/kg and not 195.
    ///
    /// **The conductivity is the caller's and is checked.** No single value exists for a composite without
    /// knowing its microstructure, so this format cannot compute one — but it can refuse an impossible
    /// one, and it does: a value outside the Voigt and Reuss bounds is rejected with both bounds and the
    /// tighter Hashin–Shtrikman pair in the message, because those are the numbers somebody choosing needs
    /// and no scene file has anywhere else to get them.
    ///
    /// **The emissivity is the caller's and cannot be checked**, because it is a property of the surface
    /// and a mixture has no surface. A half-copper board is 0.05 bare and 0.9 under solder mask.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub composites: BTreeMap<String, CompositeSpec>,
    /// Where each domain sits, by the name it answers to. See [`PoseSpec`].
    ///
    /// A name-keyed map rather than a field on every [`DomainSpec`] variant, and the reason is
    /// not style: serde's `flatten` — the only way to add one optional field to fifteen
    /// variants without writing it fifteen times — **silently disables
    /// `deny_unknown_fields`**, which is this format's whole defence against a typo running
    /// something other than what the file says. A map beside `materials` and `composites`
    /// keeps every type strict and reads the way those do.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub poses: BTreeMap<String, PoseSpec>,
    /// What each drive does over time, by the name of the domain it drives. See [`StageSpec`].
    ///
    /// **Every scene in this repository runs at a constant drive**, and the questions a design
    /// actually asks are not constant ones: the junction temperature of a module under a duty
    /// cycle, a motor at start-up, an espresso pulled with a pre-infusion. Averaging the power
    /// answers a different question — a part that survives 50 W forever can fail at 100 W half
    /// the time, because the peak is set by the thermal mass close to the source and not by the
    /// average.
    ///
    /// ```json
    /// "stages": {
    ///   "pump": [ { "at_s": 0.0, "bar": 3.0 }, { "at_s": 5.0, "bar": 9.0 } ],
    ///   "die": [ { "at_s": 30.0, "watts": 0.0 }, { "at_s": 60.0, "watts": 45.0 } ]
    /// }
    /// ```
    ///
    /// A name-keyed map beside [`poses`](Scene::poses), for the reason stated there: serde's
    /// `flatten` is the only way to put an optional field on fifteen variants and it **silently
    /// disables `deny_unknown_fields`**, which is this format's whole defence against a typo.
    ///
    /// Absent means what every scene written before this key existed means — the drive each
    /// domain declares, for the whole run — so no existing file changes meaning and this needs
    /// no format bump.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub stages: BTreeMap<String, Vec<StageSpec>>,
    /// Points a field is reported at by name, in every frame. See [`ProbeSpec`].
    ///
    /// **A field could be asked for its `mean`, its `peak` and its `coldest`, and not for a
    /// place.** A design number is almost always at a place: the junction, the sensor, the point
    /// under the baseplate. `24-a-power-module-junction-to-ambient` reads its junction as the
    /// block's `peak` — the hottest cell *anywhere* — which is right for a single die by
    /// coincidence of that geometry and has no second answer for a module with two.
    ///
    /// ```json
    /// "probes": { "junction": { "in": "module", "at_mm": [3.0, 4.5, 5.0] } }
    /// ```
    ///
    /// **In millimetres, not in cells**, and that is the decision this key turns on. A point
    /// stated in cells moves when the grid is refined, so `verify`'s resolution sweep would
    /// compare two different places and call the difference discretisation — the same error a
    /// notch's blocked cells made until they learned to refine into their eight children. A point
    /// in millimetres is the same point at every grid, which is the only way a *design* number's
    /// convergence can be measured at all.
    ///
    /// Absent means what every scene written before this key existed means — no probes — so no
    /// existing file changes meaning and this needs no format bump.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub probes: BTreeMap<String, ProbeSpec>,
    /// The stage the experiment stands on. See [`EnvironmentSpec`].
    ///
    /// **Absent means what every scene written before this key existed means**: each domain's
    /// own assumption, unchanged — a bounce falls at standard gravity, an orbit falls only
    /// toward its own bodies. That default is what lets this key be added without a format
    /// bump: no existing file changes meaning.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub environment: Option<EnvironmentSpec>,
}

/// One place a field is reported at, by name.
///
/// ```json
/// { "in": "module", "at_mm": [3.0, 4.5, 5.0] }
/// ```
///
/// `in` names a domain that has a field; a `heater` or a `network` has readings and no places, and
/// naming one is refused with the list of what can be probed. `at_mm` is a point in that domain's
/// own coordinates — the same coordinates its extent is stated in — and a point outside that box
/// is refused with the box, because [`ScalarField::at`] answers
/// anywhere it is asked and a probe reading a place the domain does not have would look exactly
/// like a probe reading one it does.
///
/// The value is the field **interpolated** at that point, which is what "the temperature there"
/// means for a field held as cell averages. It is not a cell value and does not become one when
/// the point happens to sit at a cell centre: refining moves the centres, and a probe that snapped
/// to the nearest cell would move with them.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ProbeSpec {
    /// The domain to read, by the name it answers to.
    #[serde(rename = "in")]
    pub domain: String,
    /// Where, in the domain's own coordinates, in millimetres.
    pub at_mm: [f64; 3],
}

/// One change to one domain's drive, at one instant.
///
/// ```json
/// { "at_s": 5.0, "bar": 9.0 }
/// ```
///
/// Exactly **one** of the drive fields is set, and it has to be the one that domain's kind takes:
/// `watts` for a heater or a block, `volts` for a conductor, `bar` for a puck. A `volts` on a
/// heater is refused naming `watts` rather than ignored, because a stage that silently did nothing
/// is a load profile that reads as applied and is not — which is this format's oldest failure
/// shape.
///
/// The drive the domain declares runs until the first stage. A stage at `0.0` therefore overrides
/// it immediately, and one at `5.0` leaves the declared value in force for five seconds.
///
/// # A block's watts
///
/// A block's stage sets the watts of its [`dissipation`](DomainSpec::Block) entries together,
/// spread over each entry's box as the builder spreads them: a die under a duty cycle. Below zero
/// is a sink, as an entry's own watts may be; a heater's stage below zero is refused.
///
/// **A block with several entries shares the stage's watts between them in the proportion it
/// declares.** Three dice declared at 30 W each and staged to 45 W run at 15 W each, and declared
/// at 10, 20 and 30 W at 7.5, 15 and 22.5. So a stage names what the whole block makes, whether it
/// has one source or ten, and the dice of one module switch together. A stage of what the entries
/// already add up to leaves each at its declared watts, to the bit. Dice switched one at a time are
/// what this does not say.
///
/// A staged block is refused by name when it has no entry, when its entries are not all sources or
/// all sinks (a share of a total that cancels is no share), when it runs on the accelerator (which
/// copies the source once, when it is built), when it is cut (a cut block's source is fixed when
/// it is cut), and when an entry declares 0 W. With one entry that is because a block reports
/// `generated` from the first watts it is given, so one declared off and staged on would gain a
/// reading mid-run, and a table that takes its columns from the first frame would put every later
/// value a column early. Declare the watts it runs at and stage `0` at `0.0` to start it off. With
/// several, an entry at 0 W has no share, and would be a source no stage could ever switch on.
///
/// # Every `at_s` lands on a step
///
/// A run advances in whole steps of `duration_s / steps`, so a change asked for at 10 s on a
/// 0.3 s step would happen at 10.2 — the scene would heat for 0.2 s longer than it says, the
/// books would still close, and nothing would say. That is refused at build, with the step and a
/// [`window_s`](Scene::window_s) that divides every stage the scene asks for.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct StageSpec {
    /// When this drive takes effect, in seconds from the start of the run.
    pub at_s: f64,
    /// Element, beam or lamp power, for a `heater`; the watts of its `dissipation` boxes together,
    /// for a `block`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub watts: Option<f64>,
    /// Terminal voltage, for a `conductor`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub volts: Option<f64>,
    /// Brew pressure, for a `puck`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bar: Option<f64>,
}

impl StageSpec {
    /// The one drive this stage sets, and the field it was spelled with.
    ///
    /// `None` when no field is set or more than one is; the caller turns that into a refusal that
    /// can name the domain, because this type does not know which one it belongs to.
    pub fn drive(&self) -> Option<(&'static str, f64)> {
        let set: Vec<(&'static str, f64)> = [
            ("watts", self.watts),
            ("volts", self.volts),
            ("bar", self.bar),
        ]
        .into_iter()
        .filter_map(|(n, v)| v.map(|v| (n, v)))
        .collect();
        match set.as_slice() {
            [one] => Some(*one),
            _ => None,
        }
    }
}

/// Where one domain sits in the world: a translation, and optionally a turn.
///
/// # What placing a part does today, and what it does not
///
/// It moves where the domain is **captured and drawn** — its field's samples, its bodies, its
/// box in the viewport — and it is applied through [`Pose`], the kernel's rigid motion, so a
/// rotation preserves every distance and angle exactly. What it does **not** do is make two
/// placed parts interact: domains meet on the bus and over an [`Interface`], and an interface
/// is matched by face count rather than by geometry, so two blocks placed against each other
/// are two blocks that are drawn against each other. `ARCHITECTURE.md` names that gap — "two
/// parts have no way to touch" — as the one that arrives first in practice, and placing them
/// is the half of it that can be done without answering the other half.
///
/// Saying so here rather than letting somebody discover it: a scene that places two parts in
/// contact and runs happily, with no heat crossing between them, is the shape of failure this
/// format exists to make impossible.
///
/// ```json
/// "poses": {
///   "armature": { "at_m": [0.12, 0.0, 0.0] },
///   "housing":  { "at_m": [0.0, 0.0, 0.05],
///                 "turn": { "axis": [0.0, 0.0, 1.0], "degrees": 45.0 } }
/// }
/// ```
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PoseSpec {
    /// Where the domain's origin lands in the world, in metres.
    #[serde(default)]
    pub at_m: [f64; 3],
    /// A turn about an axis through that origin. Absent is no rotation.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turn: Option<TurnSpec>,
}

/// A rotation, as an axis and an angle.
///
/// Axis-and-angle rather than a quaternion or three Euler angles, because it is the form a
/// person can write down and check: a quaternion's four numbers have a constraint between them
/// that a file cannot express, and Euler angles need a convention that every writer remembers
/// differently. An axis is a direction and an angle is an angle.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TurnSpec {
    /// The axis, in the domain's own coordinates, or the body's own. Normalised on the way in; a zero vector is
    /// refused rather than normalised into a NaN.
    pub axis: [f64; 3],
    /// How far to turn about it, in degrees. Degrees because a file is written by a person.
    pub degrees: f64,
}

impl PoseSpec {
    /// The kernel's [`Pose`] this describes, or why it is not one.
    pub fn to_pose(&self, site: &str) -> Result<Pose, String> {
        if !self.at_m.iter().all(|v| v.is_finite()) {
            return Err(format!(
                "poses.{site}: at_m is {:?}, and a position has to be a number",
                self.at_m
            ));
        }
        let translation = LengthVec::m(self.at_m[0], self.at_m[1], self.at_m[2]);
        let Some(turn) = &self.turn else {
            return Ok(Pose::at(translation));
        };
        Ok(Pose::new(
            translation,
            turn.rotation(&format!("poses.{site}"))?,
        ))
    }
}

impl TurnSpec {
    /// The rotation this describes, or why it is not one, said of `whose`.
    fn rotation(&self, whose: &str) -> Result<glam::DQuat, String> {
        if !self.axis.iter().all(|v| v.is_finite()) || !self.degrees.is_finite() {
            return Err(format!(
                "{whose}: the turn is not a number — axis {:?}, {} degrees",
                self.axis, self.degrees
            ));
        }
        let axis = glam::DVec3::from(self.axis);
        if axis.length() < 1e-12 {
            return Err(format!(
                "{whose}: the turn's axis is {:?}, which has no direction — a rotation needs one, and normalising a zero vector gives a NaN rather than an error",
                self.axis
            ));
        }
        Ok(glam::DQuat::from_axis_angle(
            axis.normalize(),
            self.degrees.to_radians(),
        ))
    }
}

/// The stage an experiment stands on — the conditions that are the *scene's* and not any one
/// domain's.
///
/// This block exists because the stage used to be an assumption. Gravity was hardcoded into
/// the bounce's constructor, so a scene on the Moon could not be written, a scene in free
/// fall could not be written, and nothing in any file said `9.80665` anywhere a reader could
/// see it. A layer boundary turns assumptions into statements; this is that boundary for the
/// conditions an experiment is performed under.
///
/// # Every domain must answer a stated environment, and there are three answers
///
/// - **Consume it.** A bounce under stated gravity falls at that gravity — the Moon at 1.62,
///   a drop tower at 0.
/// - **Refuse it.** Bodies under their own mutual gravity cannot also stand in a stated
///   uniform field — the domain has no way to consume one, and quietly not consuming it
///   would run a different experiment than the file describes. The build refuses, naming the
///   domain.
/// - **Dismiss it, with the measurement that earns the dismissal.** A molecular fluid under
///   stated gravity ignores it *correctly*: for argon, `m·g·σ` — the gravitational energy
///   across one molecular diameter — is `2.2e-34 J` against a well depth of `1.65e-21 J`, a
///   ratio of `1.3e-13`. The dismissal is reported as a build note (printed by `--check` and
///   shown in the editor) rather than left silent, because a stated condition that is
///   ignored without a word is this format's oldest failure shape.
///
/// The fourth answer — silence — is not available.
///
/// # What is deliberately not here yet
///
/// No ground plane: the bounce owns its own floor today, and a stage-level ground earns its
/// place when a *second* domain needs to stand on the same one — the rule `World::advance`
/// was made public under. No ambient temperature: every thermal domain already states its own
/// `ambient_c` explicitly, which is more honest than a default it might not mean. Each moves
/// here when something needs them shared, not before.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EnvironmentSpec {
    /// Uniform gravity, in m/s², pulling along −z. Zero is free fall; standard Earth is
    /// 9.80665, which is also what an *absent* environment means for the domains that fall.
    ///
    /// A magnitude, not a vector: −z is the format's down, and a scene that wants sideways
    /// gravity wants a rotated scene. Negative is refused rather than read as "up".
    pub gravity_m_per_s2: f64,
}

impl EnvironmentSpec {
    /// Refuse a stage that does not describe one.
    fn check(&self) -> Result<(), String> {
        if !self.gravity_m_per_s2.is_finite() || self.gravity_m_per_s2 < 0.0 {
            return Err(format!(
                "environment: gravity_m_per_s2 is {}; it is a magnitude along -z, so it must \
                 be finite and non-negative — a scene wanting gravity in another direction \
                 wants a rotated scene",
                self.gravity_m_per_s2
            ));
        }
        Ok(())
    }
}

/// One ball in a `balls` domain.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BallSpec {
    /// Where its centre starts.
    pub at_m: [f64; 3],
    /// How fast its centre starts.
    #[serde(default, skip_serializing_if = "at_rest")]
    pub velocity_m_per_s: [f64; 3],
    /// How fast it starts turning, about each axis.
    #[serde(default, skip_serializing_if = "at_rest")]
    pub spin_rad_per_s: [f64; 3],
    /// Its own radius, in place of the domain's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius_mm: Option<f64>,
    /// Its own mass, in place of the domain's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_kg: Option<f64>,
    /// How its mass is spread, which is what a slope tells apart.
    #[serde(default)]
    pub filled: Filled,
}

/// How a ball's mass is spread through it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Filled {
    /// All the way through: a moment of inertia of `2/5 m r²`.
    #[default]
    Solid,
    /// A thin skin: `2/3 m r²`.
    Shell,
}

/// Whether a vector is the zero a file leaves out.
fn at_rest(v: &[f64; 3]) -> bool {
    *v == [0.0; 3]
}

impl BallSpec {
    /// The ball, or which size it was never given.
    fn build(
        &self,
        name: &str,
        index: usize,
        radius_mm: Option<f64>,
        mass_kg: Option<f64>,
    ) -> Result<Sphere, String> {
        let given = |own: Option<f64>, all: Option<f64>, key: &str| {
            own.or(all).ok_or_else(|| {
                format!("{name}: ball {index} has no `{key}`, and the domain states none for all")
            })
        };
        let radius = Length::from_si(given(self.radius_mm, radius_mm, "radius_mm")? * 1e-3);
        let mass = Mass::kg(given(self.mass_kg, mass_kg, "mass_kg")?);
        let at = LengthVec::from_si(self.at_m.into());
        let ball = match self.filled {
            Filled::Solid => Sphere::solid(mass, radius, at),
            Filled::Shell => Sphere::shell(mass, radius, at),
        };
        Ok(ball
            .with_velocity(VelocityVec::from_si(self.velocity_m_per_s.into()))
            .with_spin(self.spin_rad_per_s.into()))
    }
}

/// One body in a `clumps` domain: balls held rigidly together.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClumpSpec {
    /// Where the point its balls are measured from starts.
    pub at_m: [f64; 3],
    /// A turn about that point, made before anything moves: how a body that is written down
    /// upright stands on a slope.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turn: Option<TurnSpec>,
    /// How fast its centre of mass starts.
    #[serde(default, skip_serializing_if = "at_rest")]
    pub velocity_m_per_s: [f64; 3],
    /// How fast it starts turning, about each of the scene's axes.
    #[serde(default, skip_serializing_if = "at_rest")]
    pub spin_rad_per_s: [f64; 3],
    /// Young's modulus of what it is made of, as a table of materials has it, in place of the
    /// domain's. Said together with `poisson_ratio`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub youngs_modulus_gpa: Option<f64>,
    /// Poisson's ratio of what it is made of: 0.3 for most metals and near a half for rubber.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub poisson_ratio: Option<f64>,
    /// The stress it yields at when pulled. A hit hard enough to press at 1.6 times that leaves a
    /// dent and gives back less, on top of what the restitution loses. Said with the two above, since
    /// one that states those is not made of what the domain is.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub yield_strength_mpa: Option<f64>,
    /// The balls it is made of.
    pub balls: Vec<MemberSpec>,
}

/// One ball of a [`ClumpSpec`].
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MemberSpec {
    /// Where its centre is on the body, before the body's `turn`.
    pub at_mm: [f64; 3],
    /// Its own radius, in place of the domain's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius_mm: Option<f64>,
    /// Its own mass, in place of the domain's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_kg: Option<f64>,
    /// How its mass is spread.
    #[serde(default)]
    pub filled: Filled,
}

impl ClumpSpec {
    /// The turn the body is given before anything moves.
    fn turned(&self, name: &str, index: usize) -> Result<glam::DQuat, String> {
        match &self.turn {
            Some(turn) => turn.rotation(&format!("{name}: body {index}")),
            None => Ok(glam::DQuat::IDENTITY),
        }
    }

    /// Where `ball`'s centre starts, in metres, with the body turned by `turn`.
    fn centre(&self, turn: glam::DQuat, ball: &MemberSpec) -> glam::DVec3 {
        glam::DVec3::from(self.at_m) + turn * (glam::DVec3::from(ball.at_mm) * 1e-3)
    }

    /// The body, or which ball of it was never given a size.
    fn build(
        &self,
        name: &str,
        index: usize,
        radius_mm: Option<f64>,
        mass_kg: Option<f64>,
        all: Option<Elasticity>,
    ) -> Result<Clump, String> {
        let turn = self.turned(name, index)?;
        let whose = || format!("{name}: body {index}");
        let own = made_of(
            whose,
            self.youngs_modulus_gpa,
            self.poisson_ratio,
            self.yield_strength_mpa,
        )?;
        let mut balls = Vec::with_capacity(self.balls.len());
        for (j, ball) in self.balls.iter().enumerate() {
            let given = |own: Option<f64>, all: Option<f64>, key: &str| {
                own.or(all).ok_or_else(|| {
                    format!(
                        "{name}: ball {j} of body {index} has no `{key}`, and the domain states \
                         none for all"
                    )
                })
            };
            let radius = Length::from_si(given(ball.radius_mm, radius_mm, "radius_mm")? * 1e-3);
            let mass = Mass::kg(given(ball.mass_kg, mass_kg, "mass_kg")?);
            let at = LengthVec::from_si(self.centre(turn, ball));
            balls.push(match ball.filled {
                Filled::Solid => Sphere::solid(mass, radius, at),
                Filled::Shell => Sphere::shell(mass, radius, at),
            });
        }
        let body = Clump::new(&balls)
            .with_velocity(VelocityVec::from_si(self.velocity_m_per_s.into()))
            .with_spin(self.spin_rad_per_s.into());
        Ok(match own.or(all) {
            Some(elasticity) => body.with_elasticity(elasticity),
            None => body,
        })
    }
}

/// One ball of a `balls` or a `clumps` domain, where the scene says it starts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StartingBall {
    /// Which entry of the domain's list: the ball of a `balls`, the body of a `clumps`.
    pub entry: usize,
    /// Which ball of that body, and `None` in a `balls` domain, where the entry is the ball.
    pub ball: Option<usize>,
    /// Its centre in the domain's own frame, in metres.
    pub at_m: [f64; 3],
    /// Its radius, in metres.
    pub radius_m: f64,
}

/// One flat wall of a `balls` or a `clumps` domain: a whole plane, solid behind it.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WallSpec {
    /// Any point of the plane.
    #[serde(default, skip_serializing_if = "at_rest")]
    pub through_m: [f64; 3],
    /// Out of the solid, toward the balls. Its length does not matter, so a slope of 3 in 4 is
    /// `[3, 0, 4]`.
    pub normal: [f64; 3],
    /// 1 gives back all of the speed a ball arrives at and 0 none of it.
    pub restitution: f64,
    /// Coulomb's coefficient, which is what makes a ball roll.
    pub friction: f64,
    /// How far ahead of a rolling ball's middle the wall pushes back, which is what stops it: over
    /// the ball's radius, the coefficient of rolling resistance. Without it a ball rolls for ever.
    /// It needs the domain's `contact_step_ms`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rolling_resistance_mm: Option<f64>,
    /// How hard the wall resists a ball spinning on the spot: the moment, over the force that
    /// presses the ball on. Without it such a ball spins for ever. It needs the domain's
    /// `contact_step_ms`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spinning_resistance_mm: Option<f64>,
    /// Young's modulus of what it is made of, as a table of materials has it, in place of the
    /// domain's. Said together with `poisson_ratio`, and only in a `clumps` domain: a hit in a `balls`
    /// takes no time, and one whose wall says is refused.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub youngs_modulus_gpa: Option<f64>,
    /// Poisson's ratio of what it is made of: 0.3 for most metals and near a half for rubber.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub poisson_ratio: Option<f64>,
    /// The stress it yields at when pulled, which a hard enough hit dents it past. Said with the two
    /// above.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub yield_strength_mpa: Option<f64>,
}

/// What a body or a wall says it is made of, if it does. `whose` is who is asked, and one that states
/// half of it is told so and not given the other half from somewhere else.
fn made_of(
    whose: impl Fn() -> String,
    youngs_modulus_gpa: Option<f64>,
    poisson_ratio: Option<f64>,
    yield_strength_mpa: Option<f64>,
) -> Result<Option<Elasticity>, String> {
    let (has, not) = match (youngs_modulus_gpa, poisson_ratio) {
        (None, None) if yield_strength_mpa.is_some() => {
            return Err(format!(
            "{} has a `yield_strength_mpa` and no `youngs_modulus_gpa` and `poisson_ratio` beside \
                 it, and how hard a hit presses goes by those",
            whose()
        ))
        }
        (None, None) => return Ok(None),
        (Some(e), Some(v)) => {
            let made = Elasticity::new(Pressure::from_si(e * 1e9), v);
            return Ok(Some(match yield_strength_mpa {
                Some(mpa) => made.with_yield_strength(Pressure::from_si(mpa * 1e6)),
                None => made,
            }));
        }
        (Some(_), None) => ("youngs_modulus_gpa", "poisson_ratio"),
        (None, Some(_)) => ("poisson_ratio", "youngs_modulus_gpa"),
    };
    Err(format!(
        "{} has a `{has}` and no `{not}`, and a contact takes both",
        whose()
    ))
}

impl WallSpec {
    /// The wall, or that its normal points nowhere. `all` is what it is made of if it does not say.
    fn build(&self, name: &str, index: usize, all: Option<Elasticity>) -> Result<Wall, String> {
        let stated = glam::DVec3::from(self.normal);
        let length = stated.length();
        // Below the least normal number a division loses the direction it is for.
        if !(length.is_finite() && length >= f64::MIN_POSITIVE) {
            return Err(format!(
                "{name}: the `normal` of wall {index} is {:?}, which points nowhere",
                self.normal
            ));
        }
        let normal = stated / length;
        let wall = Wall::new(
            Ground {
                normal,
                offset: Length::from_si(normal.dot(self.through_m.into())),
            },
            Bounciness {
                restitution: self.restitution,
                friction: self.friction,
            },
        );
        let lever = |mm: Option<f64>| Length::mm(mm.unwrap_or(0.0));
        let mut wall = wall
            .with_rolling_resistance(lever(self.rolling_resistance_mm))
            .with_spinning_resistance(lever(self.spinning_resistance_mm));
        let whose = || format!("{name}: wall {index}");
        let own = made_of(
            whose,
            self.youngs_modulus_gpa,
            self.poisson_ratio,
            self.yield_strength_mpa,
        )?;
        wall.elasticity = own.or(all);
        Ok(wall)
    }
}

/// One composite in [`Scene::composites`].
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompositeSpec {
    /// What it is made of, and how much of the volume each part is.
    pub parts: Vec<CompositePart>,
    /// The conductivity to use, in W/m·K. Refused if no microstructure of these parts could have it.
    pub conductivity_w_per_m_k: f64,
    /// Emissivity of whatever surface it presents, 0 to 1.
    pub emissivity: f64,
}

/// One constituent of a [`CompositeSpec`].
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompositePart {
    /// A catalogue name or one of [`Scene::materials`].
    ///
    /// **Not another composite.** A composite of composites needs a declaration order, and a `BTreeMap`
    /// has none by design — but the real reason is that nesting changes what the bounds mean: the
    /// Hashin–Shtrikman pair is a *two-phase* result and a mixture of three things has none, which
    /// `a_mixture.rs` records rather than papers over. Flatten it: list all the parts with their fractions
    /// of the whole.
    pub material: String,
    /// This part's share of the **volume**, not of the mass. The fractions must sum to one.
    pub volume_fraction: f64,
}

fn default_tolerance() -> f64 {
    1e-6
}

/// Why a pump's pressure below zero is refused, by the build and by a stage alike.
///
/// A bed is pushed from its shower screen. Below zero the liquid runs back out through it, and the
/// solute it carries is taken from the cells it leaves and added to nothing: measured, a shot at
/// `-9` bar ran until the mass audit refused it with 7.3% of the bed's solute gone.
const PUMP_WHY: &str = "below zero the shot runs backward, out through the shower screen with \
                        solute the bed books nowhere";

/// The revision this build writes, and the highest it can read.
///
/// One, still. It goes to two the first time a change would make an existing file mean something
/// How many step counts [`Scene::check_stages`] tries before it says none of them lands.
///
/// A hundred thousand, which is a search only a refusal ever runs and is far past any step count
/// a scene in this repository takes. Bounded on purpose: a search that ran until it found one
/// would hang on times that are not commensurate with the run at all.
const STEP_SEARCH: usize = 100_000;

/// different — not when a key is added, which an old file simply does not have.
pub const FORMAT: u32 = 1;

fn default_format() -> u32 {
    1
}

impl Scene {
    /// Where each domain sits, by name — the domain's own extent, moved by its [`PoseSpec`].
    ///
    /// **The one place poses are applied.** `World` uses it to capture and the editors use it
    /// to draw; a shell that composed the pose itself would be a second implementation of the
    /// same composition, and the two would drift the first time one of them learned something.
    ///
    /// A malformed pose is skipped here rather than reported, because this runs on a scene that
    /// may not have been built yet — `World::build` is where a bad pose is refused, and it is
    /// called before anything is run.
    pub fn placements(&self) -> BTreeMap<String, Placement> {
        self.domains
            .iter()
            .map(|spec| {
                let mut placement = spec.placement();
                if let Some(pose) = self.poses.get(spec.name()) {
                    if let Ok(p) = pose.to_pose(spec.name()) {
                        placement.pose = p;
                    }
                }
                (spec.name().to_string(), placement)
            })
            .collect()
    }

    /// Refuse a file from a future this build does not know.
    ///
    /// Called by [`World::build`], so nothing can run a scene it half-understands. The failure
    /// being prevented is the one this format has already had once in a smaller form: a key that
    /// is not read leaves a field at its default and the run proceeds, quietly doing something
    /// other than what the file says.
    ///
    /// Refusing forward rather than attempting a downgrade is deliberate. A newer file may use a
    /// key this build does not have, or the same key differently; reading it on a best-effort
    /// basis produces a run that is plausible and not the one that was written down.
    pub fn check_version(&self) -> Result<(), String> {
        if self.format == 0 {
            return Err(format!(
                "format 0 is not a version this format ever had; scenes are {FORMAT} or, if the \
                 key is absent, 1"
            ));
        }
        if self.format > FORMAT {
            return Err(format!(
                "this scene is format {} and this build reads up to {FORMAT}. It was written by a \
                 newer pantometry; upgrade rather than run it, because a key this build does not know \
                 would be left at a default and the run would not be the one in the file.",
                self.format
            ));
        }
        Ok(())
    }

    /// What each kind's drive is called, for a [`stages`](Scene::stages) entry to match.
    ///
    /// `None` for a domain with no drive — a bar has a temperature and a room has a mode, and
    /// neither is something a load profile turns up or down.
    fn drive_of(spec: &DomainSpec) -> Option<&'static str> {
        match spec {
            DomainSpec::Heater { .. } | DomainSpec::Block { .. } => Some("watts"),
            DomainSpec::Conductor { .. } => Some("volts"),
            DomainSpec::Puck { .. } => Some("bar"),
            _ => None,
        }
    }

    /// Every [`stages`](Scene::stages) entry names a domain that has a drive, spells that drive
    /// the way its kind does, and changes on a step the run actually takes.
    ///
    /// # The last one is the only one that could be wrong quietly
    ///
    /// A run advances in whole steps of `duration_s / steps`. A stage asked for at 10.5 s on a
    /// 1 s step lands at 11: the scene heats for half a second longer than it says, the
    /// conservation audit still closes — the joules that were paid were taken — and every reading
    /// looks exactly like a correct run of a slightly different experiment. So it is refused,
    /// with the step it would have landed on and a [`window_s`](Scene::window_s) that lands every
    /// stage the scene asks for.
    ///
    /// **The suggested window is searched for, not derived**, and the first version of this
    /// message derived one: for a stage at 10.5 s in a 20 s run it said `window_s: 10`, which
    /// gives `ceil(20/10) = 2` steps — raised to `frames` = 20 by [`World::steps`], so the step
    /// stays 1 s and 10.5 still lands nowhere. A refusal that names a number which does not work
    /// is worse than one that names none, so this searches the step counts a run could actually
    /// take and reports the first that lands them all, or says plainly that none under the cap
    /// does.
    ///
    /// The tolerance is `1e-9` of the run, which is the float noise in `duration_s / steps`
    /// multiplied back up, and not a licence to be a little bit off: a stage half a step out
    /// fails by half a step.
    pub fn check_stages(&self) -> Result<(), String> {
        if self.stages.is_empty() {
            return Ok(());
        }
        let steps = self.steps();
        let dt = self.duration_s / steps as f64;

        for (who, profile) in &self.stages {
            let Some(spec) = self.domains.iter().find(|d| d.name() == who) else {
                let known: Vec<&str> = self.domains.iter().map(|d| d.name()).collect();
                return Err(format!(
                    "stages names {who:?}, which this scene does not define; it has {}",
                    known.join(", ")
                ));
            };
            let Some(field) = Scene::drive_of(spec) else {
                return Err(format!(
                    "stages names {who:?}, which has no drive to change. A load profile applies \
                     to a heater or a block (watts), a conductor (volts) or a puck (bar)"
                ));
            };
            // **A block a stage cannot drive**, refused before its stages are read: each of these
            // would otherwise be a stage that did nothing or did it somewhere else.
            if let DomainSpec::Block {
                device,
                surface,
                dissipation,
                ..
            } = spec
            {
                if dissipation.is_empty() {
                    return Err(format!(
                        "{who}: a stage sets a block's watts over the boxes of its `dissipation` \
                         entries, and it has none. State at least one"
                    ));
                }
                if *device != Device::Cpu {
                    return Err(format!(
                        "{who}: a staged block runs on the cpu — the accelerator copies a block's \
                         source once, when it is built, so a stage would change a copy it never \
                         reads"
                    ));
                }
                if *surface == Surface::Cut {
                    return Err(format!(
                        "{who}: a cut block's source is fixed when it is cut, so a stage cannot \
                         change it; leave `surface` at \"staircase\" to stage it"
                    ));
                }
                if let (true, Some(n)) = (
                    dissipation.len() > 1,
                    dissipation.iter().position(|e| e.watts == 0.0),
                ) {
                    return Err(format!(
                        "{who}: dissipation[{n}] declares 0 W, and a stage shares its watts \
                         between a block's sources in the proportion they declare, so that one \
                         would never be switched on. Declare the watts it runs at"
                    ));
                }
                if dissipation.iter().any(|e| e.watts == 0.0) {
                    return Err(format!(
                        "{who}: a staged block declares 0 W, and a block reports `generated` from \
                         the first watts it is given, so the reading would appear mid-run and a \
                         table that takes its columns from the first frame would put every later \
                         value a column early. Declare the watts it runs at and stage 0 at 0 s \
                         to start it off"
                    ));
                }
                // Written so that watts that are not a number, or that add up to none, fail too.
                let one_sign = dissipation.iter().all(|e| e.watts > 0.0)
                    || dissipation.iter().all(|e| e.watts < 0.0);
                let total = declared_watts(dissipation);
                if !(one_sign && total.is_finite()) {
                    return Err(format!(
                        "{who}: a stage shares its watts between a block's sources in the \
                         proportion they declare, and these declare {:?} W: that is a proportion \
                         only where all of them are sources or all of them are sinks",
                        dissipation.iter().map(|e| e.watts).collect::<Vec<_>>()
                    ));
                }
            }
            let is_heater = matches!(spec, DomainSpec::Heater { .. });
            if profile.is_empty() {
                return Err(format!(
                    "{who}: a stages entry with nothing in it is a profile that says nothing; \
                     remove it or give it a stage"
                ));
            }

            let mut last: Option<f64> = None;
            for stage in profile {
                let Some((spelled, value)) = stage.drive() else {
                    return Err(format!(
                        "{who}: a stage sets none of watts, volts or bar, or more than one of \
                         them. Each sets exactly one, and this kind takes {field:?}"
                    ));
                };
                if spelled != field {
                    return Err(format!(
                        "{who}: a stage sets {spelled:?}, and this kind's drive is {field:?}"
                    ));
                }
                if !value.is_finite() {
                    return Err(format!("{who}: a stage sets {field} to {value}"));
                }
                // A heater turned below zero was turned off, and its tank kept what it had left:
                // a source takes nothing out. Volts below zero are the other polarity, and a
                // block's watts below zero are a sink, as its `dissipation` entry's may be.
                if is_heater && value < 0.0 {
                    return Err(format!(
                        "{who}: a stage sets watts to {value}, and a heater's power must be zero \
                         or more — a source takes nothing out, which a block's dissipation below \
                         zero does"
                    ));
                }
                // A pump turned below zero ran the shot backward until the mass audit refused it
                // as mass destroyed, which named the books and not the stage.
                if field == "bar" && value < 0.0 {
                    return Err(format!(
                        "{who}: a stage sets bar to {value}, and a pump's pressure must be zero or \
                         more — {PUMP_WHY}"
                    ));
                }
                if !stage.at_s.is_finite() || stage.at_s < 0.0 {
                    return Err(format!("{who}: a stage is at {} s", stage.at_s));
                }
                // A stage at or past the end never fires. Refused rather than dropped, because a
                // profile whose last entry is silently unreachable reads as applied.
                if stage.at_s >= self.duration_s {
                    return Err(format!(
                        "{who}: a stage at {} s, and the run is {} s long — it would never happen",
                        stage.at_s, self.duration_s
                    ));
                }
                if let Some(previous) = last {
                    if stage.at_s <= previous {
                        return Err(format!(
                            "{who}: stages are at {previous} s and then {} s. They are applied in \
                             the order written, so an out-of-order or repeated time would make \
                             the profile depend on how two equal keys happen to sort",
                            stage.at_s
                        ));
                    }
                }
                last = Some(stage.at_s);
            }

            // **The one that could be wrong quietly**, measured over the whole profile so the
            // suggested window lands all of it rather than only the stage that failed first.
            if let Some(off) = profile.iter().find(|s| !self.lands(s.at_s, dt)) {
                let landed = (off.at_s / dt).ceil() * dt;
                let advice = match self.steps_that_land(profile) {
                    Some(n) => format!(
                        "a window_s of {} takes {n} steps and lands every stage here",
                        self.duration_s / n as f64
                    ),
                    None => format!(
                        "no step count up to {} lands every stage here; the times are not \
                         commensurate with the run",
                        self.frames.max(1) + STEP_SEARCH
                    ),
                };
                return Err(format!(
                    "{who}: a stage at {} s, and this run steps by {dt} s — it would happen at \
                     {landed} s instead, which is a different experiment that conserves just as \
                     well. Steps are {steps}; {advice}",
                    off.at_s
                ));
            }
        }
        Ok(())
    }

    /// Every [`probes`](Scene::probes) entry names a domain with a field and a point inside it.
    ///
    /// # Why the bounds matter more than they look
    ///
    /// [`ScalarField::at`] answers **anywhere** it is asked —
    /// it is a function of a position, not a lookup in an array — so a point a millimetre outside
    /// the part comes back as a number in the right units with nothing to say it is extrapolated.
    /// A probe named `junction` reading 2 mm past the die would appear in every frame, in the CSV,
    /// in the report and in the resolution sweep, and would converge nicely.
    ///
    /// The extent is read from the same [`Placement`] the panel is drawn at, so a probe is inside
    /// exactly the box the picture shows.
    pub fn check_probes(&self) -> Result<(), String> {
        if self.probes.is_empty() {
            return Ok(());
        }
        let placed = self.placements();
        for (name, probe) in &self.probes {
            let Some(placement) = placed.get(&probe.domain) else {
                let known: Vec<&str> = self.domains.iter().map(|d| d.name()).collect();
                return Err(format!(
                    "probe {name:?} reads {:?}, which this scene does not define; it has {}",
                    probe.domain,
                    known.join(", ")
                ));
            };
            let Some(extent) = placement.extent else {
                let fields: Vec<&str> = self
                    .domains
                    .iter()
                    .filter(|d| d.placement().extent.is_some())
                    .map(|d| d.name())
                    .collect();
                let can = if fields.is_empty() {
                    "no domain in this scene has one".to_string()
                } else {
                    format!("these do: {}", fields.join(", "))
                };
                return Err(format!(
                    "probe {name:?} reads {:?}, which has no field to read at a place — {can}",
                    probe.domain
                ));
            };
            let p = probe.at_mm;
            if p.iter().any(|v| !v.is_finite()) {
                return Err(format!("probe {name:?} is at {p:?} mm"));
            }
            let (lo, hi) = (extent.min, extent.max);
            let lo_mm = [
                lo.x().to_si() * 1e3,
                lo.y().to_si() * 1e3,
                lo.z().to_si() * 1e3,
            ];
            let hi_mm = [
                hi.x().to_si() * 1e3,
                hi.y().to_si() * 1e3,
                hi.z().to_si() * 1e3,
            ];
            // A tolerance of a nanometre, so a probe written at the face of a part is inside it
            // rather than a rounding away from being refused.
            let slack = 1e-6;
            for axis in 0..3 {
                if p[axis] < lo_mm[axis] - slack || p[axis] > hi_mm[axis] + slack {
                    return Err(format!(
                        "probe {name:?} is at {p:?} mm and {:?} spans {lo_mm:?} to {hi_mm:?} — \
                         a field answers anywhere it is asked, so a point outside would read as a \
                         measurement rather than as an extrapolation",
                        probe.domain
                    ));
                }
            }
        }
        Ok(())
    }

    /// Every structure's [`fatigue`](FatigueSpec) cycle is a positive time, begins a step of this
    /// run, and is completed at least twice.
    ///
    /// The step for the reason a stage's is: a cycle read at a time between steps would be read at
    /// the step after it, a different length every cycle, and each would still look like a cycle.
    /// Twice because the life is read from the last cycle and a first cycle does different work
    /// from the ones after it — with one, nothing would show whether it had settled.
    pub fn check_fatigue(&self) -> Result<(), String> {
        let dt = self.duration_s / self.steps() as f64;
        for spec in &self.domains {
            let DomainSpec::Structure {
                name,
                fatigue: Some(f),
                ..
            } = spec
            else {
                continue;
            };
            let site = format!("{name}/fatigue");
            if f.cycle_s.is_nan() || f.cycle_s <= 0.0 || f.cycle_s.is_infinite() {
                return Err(format!(
                    "{site}: cycle_s is {}, and a cycle is a positive number of seconds",
                    f.cycle_s
                ));
            }
            if !self.lands(f.cycle_s, dt) {
                return Err(format!(
                    "{site}: a cycle of {} s, and this run's step is {dt} s, so each cycle would \
                     be read at the step after it ends. State a window_s that divides it",
                    f.cycle_s
                ));
            }
            let completed = ((self.duration_s + 1e-9 * self.duration_s) / f.cycle_s).floor();
            // **And the last end, not only the first.** A cycle within the slack of a step is
            // off it by that much, and its `n`th end by `n` times as much: 0.33333334 s on a
            // 1/3 s step lands once and drifts off at the fifteenth end, after which every cycle
            // would go unread. The last end is the one furthest off, so it lands or none need to.
            if completed >= 1.0 && !self.lands(completed * f.cycle_s, dt) {
                return Err(format!(
                    "{site}: a cycle of {} s is within rounding of this run's {dt} s step, and \
                     {completed} of them are not: the cycles' ends drift off the steps as they \
                     add up. State the cycle as a whole number of steps",
                    f.cycle_s
                ));
            }
            if completed < 2.0 {
                return Err(format!(
                    "{site}: a cycle of {} s, and the run is {} s, so it completes {completed} \
                     of them. The life is read from the last, and a first cycle does different \
                     work from the ones after it: run at least two so whether it settled shows",
                    f.cycle_s, self.duration_s
                ));
            }
        }
        Ok(())
    }

    /// Does `at` begin a step of length `dt`?
    fn lands(&self, at: f64, dt: f64) -> bool {
        let k = at / dt;
        (k - k.round()).abs() * dt <= 1e-9 * self.duration_s
    }

    /// The smallest step count this run could take that begins a step at every stage in `profile`.
    ///
    /// Searched rather than solved, because the times are floats and the exact statement — that
    /// `at_s * n / duration_s` is an integer for every stage — is a rational-arithmetic question
    /// this format does not have the types for. Bounded, and the caller says so when nothing under
    /// the bound works, because a search that quietly gave up would be the third way this refusal
    /// could name a number that does not help.
    fn steps_that_land(&self, profile: &[StageSpec]) -> Option<usize> {
        let from = self.frames.max(1);
        (from..from + STEP_SEARCH).find(|&n| {
            let dt = self.duration_s / n as f64;
            profile.iter().all(|s| self.lands(s.at_s, dt))
        })
    }

    /// How many coupling windows a run of this scene takes.
    ///
    /// `ceil(duration_s / window_s)` when the scene states one, so the window it actually uses is
    /// no longer than what it asked for; `frames` when it does not, which is what a scene written
    /// before that key meant. Never zero.
    ///
    /// **On `Scene` rather than on `World`, and there is one of it.**
    /// [`check_stages`](Scene::check_stages) needs this before a world exists, and writing it
    /// twice was the obvious thing to do — which would have been a second copy of a number, and a
    /// drift between them would let a stage pass the check and land off a step at run time: the
    /// exact failure the check is for, reintroduced by the check itself.
    /// [`World::steps`](crate::World::steps) calls this.
    pub fn steps(&self) -> usize {
        match self.window_s {
            Some(w) if w > 0.0 => ((self.duration_s / w).ceil() as usize)
                .max(self.frames)
                .max(1),
            _ => self.frames.max(1),
        }
    }
}

/// Which coupling scheme to run the domains under.
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case", deny_unknown_fields)]
pub enum ScheduleSpec {
    /// One pass, no feedback expected.
    OneWay,
    /// One pass in declaration order, each domain seeing the earlier ones' output.
    Staggered,
    /// Staggered, but every domain substeps to its own stability limit.
    ///
    /// The default, and it should be: an application picks a frame interval for reasons of
    /// its own — thirty a second, say — and that has nothing to do with any domain's CFL
    /// limit. Under [`ScheduleSpec::Staggered`] a frame interval larger than the limit is
    /// silently unstable. Under this one it is subcycled.
    #[default]
    Multirate,
}

/// Where a domain runs.
///
/// # Why a scene says this and nothing guesses it
///
/// An accelerator here is not a faster version of the same arithmetic. WGSL has no `f64`, so a
/// device runs a **lower-precision** computation: `pantometry-gpu` measures the distance rather
/// than asserting there is none, and `Simulation`'s conservation audit defaults to a relative
/// `1e-9` that single precision cannot meet. Choosing the device is therefore choosing what the run
/// is allowed to lose, and that is a decision a scene makes in writing.
///
/// It is also not a decision a heuristic could make well. A device kernel is a stencil, and a
/// surface film, a gap exchange and a phase change are not — so picking by grid size would have
/// moved half the shipped scenes onto a different physics, or silently back off the device again.
/// Asking for a device a block cannot use is an **error** naming what it cannot use, the same way
/// the run file's reader refuses a panel kind it does not know rather than skipping it.
///
/// # The library cannot honour `Gpu`, and says so
///
/// `pantometry-world` is in the library's workspace, which resolves thirteen external crates, has
/// every one licence-gated by `deny.toml`, and compiles to `wasm32` and to Rust 1.78. A GPU stack
/// is eighty-six crates and none of those three things. So the scene *carries* the request and an
/// **application** honours it — see [`World::build_with_accelerator`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase", deny_unknown_fields)]
pub enum Device {
    /// The domain's own implementation, in `f64`. What every scene got before this key existed.
    #[default]
    Cpu,
    /// An accelerator, in `f32`, supplied by the application.
    Gpu,
}

/// Where a block's grid starts, among the coordinates its parts are drawn in.
///
/// An STL carries absolute positions, and `Voxels::onto` reads them as written — which is what lets
/// an assembly of several files keep its relative placement. The grid's corner was always the
/// origin of those coordinates, so a part modelled about its own centre reached outside its grid
/// and was **refused**: correctly, since cropping it would answer about a different shape, and
/// with no way to say anything else.
///
/// # Why a word and not a coordinate
///
/// A coordinate in millimetres goes through a decimal and back, and **12.65% of such round trips
/// land on a different `f64`** — measured over 200 000 STL-shaped values. The grid that
/// `pantometry fit` recommends usually fills its part exactly, so a corner moved up by one ulp
/// leaves the part a sliver outside and the build refuses it for no reason anybody could see.
/// `Parts` is resolved by the builder from the meshes themselves, with the same arithmetic `fit`
/// measured with, so there is nothing to round.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase", deny_unknown_fields)]
pub enum GridOrigin {
    /// The origin of the parts' own coordinates. What every block written before this key is.
    #[default]
    Zero,
    /// The lowest corner of the block's parts, taken together, so relative placement is kept.
    Parts,
}

impl GridOrigin {
    /// Where the grid's corner is, in metres, for these meshes.
    ///
    /// **One definition**, used by the builder to rasterise and by the editor to draw: the cells
    /// and the surface drawn over them have to agree to the bit, and two copies of this is how
    /// they come to disagree by one. The minimum is taken the way `fit::propose` takes it, so a
    /// grid it recommended is the grid built.
    pub fn resolve(self, meshes: &[pantometry::shape::Mesh]) -> [f64; 3] {
        match self {
            GridOrigin::Zero => [0.0; 3],
            GridOrigin::Parts => {
                let mut lo = [f64::INFINITY; 3];
                for mesh in meshes {
                    if let Some((a, _)) = mesh.bounds() {
                        let a = a.to_si();
                        for axis in 0..3 {
                            lo[axis] = lo[axis].min(a[axis]);
                        }
                    }
                }
                // No mesh had any triangles, and `Voxels::onto` will say so by name. Zero here
                // keeps that the error a person reads.
                if lo.iter().all(|v| v.is_finite()) {
                    lo
                } else {
                    [0.0; 3]
                }
            }
        }
    }
}

/// How a [`DomainSpec::Block`]'s parts meet its grid: filled into whole cells, or cut by them.
///
/// # What the staircase costs, measured
///
/// A part filled into whole cells has the surface of its cells, not its own: a ball's staircase
/// has 3/2 of the ball's area at any cell size, and refining does not close that. Cut, each cell
/// holds the share of the part inside it, each face the share of it open, and the surface is the
/// part's own, pieces of its triangles. On a held shell the cut solved 9 to 51 times nearer the
/// closed form than its staircase did, at second order where the staircase is at first or none.
///
/// # What it cannot say yet
///
/// A cut block is one material, every surface it names is a film on one of the grid's six faces,
/// and the rest of its surface is insulated. `regions`, `shapes`, `hot_spot`, `contact`, a film's
/// `contact_w_per_m2_k`, `air` and `device: "gpu"` are each **refused by name** rather than read
/// as the staircase would read them: each is a statement about whole cells, and a cut cell may be
/// part of its neighbour's node.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase", deny_unknown_fields)]
pub enum Surface {
    /// Whole cells, conducted by [`pantometry::thermal::Solid3D`]. What every block written
    /// before this key is.
    #[default]
    Staircase,
    /// Cut cells, conducted by [`pantometry::thermal::CutSolid`].
    Cut,
}

impl Surface {
    /// Whether this is the staircase, which a scene need not state.
    pub fn is_staircase(&self) -> bool {
        *self == Surface::Staircase
    }
}

/// Something that can run a domain somewhere other than the CPU.
///
/// Implemented by an application, because the library's workspace cannot carry a GPU stack — see
/// [`Device`]. `pantometry-gpu` provides one.
///
/// The contract is narrow on purpose: it is handed the spec and the domain the library built, and
/// returns a replacement or an error. It may **not** hand back the CPU domain when it cannot help —
/// a run that silently ran somewhere other than where the scene said is a run whose answer nobody
/// asked for.
pub trait Accelerator {
    /// Replace `cpu` with a version that runs on `device`, or say why not.
    ///
    /// `cpu` is fully configured: its materials, voids, coatings and sources are resolved, which is
    /// what an accelerator should take rather than rebuilding the operator from the spec.
    fn take(
        &self,
        spec: &DomainSpec,
        device: Device,
        cpu: Box<dyn Domain>,
    ) -> Result<Box<dyn Domain>, String>;
}

/// One domain in a scene.
///
/// Still an enum rather than an open registry — a third party cannot add a variant — but the
/// kernel no longer forces that: `Simulation::with_boxed` takes a domain chosen at run time,
/// so `DomainSpec::build` is the only place that knows the types, and it hands back a
/// `Box<dyn Domain>` like anything else would.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "kebab-case", deny_unknown_fields)]
pub enum DomainSpec {
    /// A two-dimensional box of air with rigid walls, released in a standing mode.
    ///
    /// The samples sit on the walls, so `cells_across` samples are `cells_across − 1`
    /// intervals, and the **height is quantised** to whole intervals of the spacing the width
    /// sets — exactly as [`DomainSpec::Hall`] documents for three dimensions. A 3.1 m height
    /// at 61 samples across 4.4 m is really 3.08 m, and `verify`'s resolution sweep measured
    /// the consequence before this sentence existed: the quantised height converges on the
    /// stated one at first order, and every mode frequency rides along with it.
    Room {
        /// Domain name, and the handle the renderer uses to find it again.
        name: String,
        /// Across.
        width_m: f64,
        /// Up.
        height_m: f64,
        /// Grid resolution across the width.
        cells_across: usize,
        /// How the field starts. Defaults to the (1,1) mode at 1 Pa.
        #[serde(default)]
        release: Release,
    },
    /// A protein shaking along its own normal modes, read out of a Protein Data Bank file.
    ///
    /// The alpha carbons become nodes, every pair within `cutoff_a` gets a spring, and the
    /// eigenvectors of the Hessian are the collective motions the fold has. See
    /// `pantometry_protein` for what that model does and does not claim; the short version is
    /// that it predicts **which way** a structure moves and says nothing about how tightly
    /// anything binds.
    ///
    /// # It has no resolution, and that is not an omission
    ///
    /// Every other spatial domain here states a grid, and [`Scene::refined`] halves it to ask
    /// whether the answer is the problem's or the grid's. A protein has no grid: the structure
    /// *is* the data, at whatever resolution the crystallographer resolved it, and there is
    /// nothing to subdivide. So a scene of nothing but this refuses to refine with the same
    /// message a scene of pure systems gets, and what stands in for that sweep is the **cutoff**
    /// — the one parameter that could quietly be doing the work. `a_protein_sweeps_its_cutoff`
    /// is that check: the softest mode has to point the same way at 10, 15 and 20 Å, because a
    /// motion that moved with the cutoff would be a statement about the cutoff.
    ///
    /// # Cost
    ///
    /// A `3N × 3N` eigenproblem for `N` residues, cubic in `N`. Crambin's 46 residues take
    /// 0.04 s in release and 0.76 s in debug; two hundred residues is minutes in debug, which is
    /// why the shipped scene is a small protein and the large ones stay in
    /// `pantometry-protein`'s own release-only tests.
    Protein {
        /// Domain name, and the handle the renderer uses to find it again.
        name: String,
        /// The structure, as a path beside the scene — the same rule `stl` follows.
        pdb: String,
        /// Which chain to take, when the file holds more than one copy of the protein.
        ///
        /// A deposited file is often a dimer because that is what crystallised, not because the
        /// molecule is one. Building a network across both joins two things that are not joined,
        /// and every mode after that is about the crystal. `None` takes the file as it stands.
        #[serde(default)]
        chain: Option<char>,
        /// How far apart two residues can be and still share a spring, in ångström.
        ///
        /// Fifteen is the value the anisotropic network model was published with. Too small and
        /// the network falls into pieces that drift apart for free, which `World::build` refuses
        /// rather than reporting as a soft mode.
        cutoff_a: f64,
        /// Every spring's stiffness, in N/m.
        ///
        /// It multiplies the whole Hessian, so it scales every amplitude and changes no shape.
        /// `0.695` is one kcal/mol/Å².
        stiffness_n_per_m: f64,
        /// The temperature the modes are excited to.
        temperature_c: f64,
        /// The mass on each node, in daltons. A residue averages about 110.
        ///
        /// It sets the *rate* of the motion and nothing else: every amplitude, fluctuation and
        /// energy here is independent of it.
        #[serde(default = "residue_mass")]
        mass_da: f64,
        /// The seed the mode phases are drawn from.
        #[serde(default)]
        seed: u64,
    },
    /// A small molecule, every atom of it, relaxing under the Universal Force Field.
    ///
    /// Read from one entry of the wwPDB Chemical Component Dictionary, typed for UFF and minimised
    /// — see `pantometry_forcefield` for the force field, the typing rules and the places it
    /// departs from the paper as printed. The atoms are drawn ball-and-stick with the bonds the
    /// dictionary states, and the readings are the energy term by term and the force.
    ///
    /// # A step is a minimiser iteration, not a time step
    ///
    /// There is no dynamics here: no velocity, no temperature, and the step's length means
    /// nothing. Each step is one L-BFGS iteration with an Armijo line search, so each frame is the
    /// molecule further downhill and the `energy` reading **never rises**. The clock still ticks,
    /// because a scene has one, and what it counts is iterations. A scene that wants to show the
    /// whole relaxation states as many steps as the minimum takes; once there, the minimiser does
    /// not move and the remaining frames are the minimum held.
    ///
    /// # It has no resolution, and that is not an omission
    ///
    /// The same reason a protein has none: the atoms are the data, and there is nothing between
    /// two of them to subdivide. [`Scene::refined`] refuses it.
    Molecule {
        /// Domain name, and the handle the renderer uses to find it again.
        name: String,
        /// The dictionary entry, as a path beside the scene — the same rule `pdb` and `stl`
        /// follow. One component per file, as RCSB serves it.
        ccd: String,
    },
    /// A drug moving between well-stirred compartments, and out of the body.
    ///
    /// The other domain with **no space at all**: a compartment is an apparent volume, not a
    /// place, so this draws no picture and its whole output is [`Domain::readings`] — a
    /// concentration per compartment and the mass balance. `network` is the same shape and three
    /// scenes state it, which is why "nothing to draw" was never the reason this kind did not
    /// exist. Nobody had written it.
    ///
    /// # What the numbers are
    ///
    /// Litres, litres per hour, milligrams and hours, because that is what a dose is written in
    /// and a scene is a document somebody reads. The field names carry the unit, as `cell_mm` and
    /// `initial_c` do elsewhere in this format.
    ///
    /// A compartment with no `clearance_l_per_h` does not eliminate; it only holds and exchanges.
    /// At least one has to, or the drug never leaves and the run has no terminal phase to measure.
    ///
    /// # Organs, and a dose by mouth
    ///
    /// `perfusions` make a compartment a **tissue** fed by blood flow from a blood pool, holding
    /// `partition` times the blood's concentration once the two have equilibrated, and clearing
    /// on the blood *leaving* it — so an eliminating liver that is perfused is the well-stirred
    /// liver. `depots` are absorption routes into a compartment, and `oral` doses go through
    /// them; a depot into the perfused liver is how hepatic first pass is written, because there
    /// is no portal vein. Each is optional and absent means none, so every scene written before
    /// them means what it meant.
    Compartments {
        /// Domain name.
        name: String,
        /// The compartments, in the order a reader thinks of them: central first.
        volumes: Vec<CompartmentSpec>,
        /// Intercompartmental clearance between two of them, by label.
        #[serde(default)]
        links: Vec<LinkSpec>,
        /// Blood flow from a blood pool through a tissue, by label.
        #[serde(default)]
        perfusions: Vec<PerfusionSpec>,
        /// Doses given all at once, at `t = 0`.
        #[serde(default)]
        boluses: Vec<DoseSpec>,
        /// Doses spread evenly over a window.
        #[serde(default)]
        infusions: Vec<InfusionSpec>,
        /// First-order absorption routes, each into one compartment.
        #[serde(default)]
        depots: Vec<DepotSpec>,
        /// Doses taken through a depot, each at its own time.
        #[serde(default)]
        oral: Vec<OralSpec>,
    },
    /// A heat source with a finite tank, defined in this crate rather than the library.
    ///
    /// The publisher half of a coupled scene. See [`heater::Heater`] for why it is written
    /// here: a domain the library already provides tests the constructors and nothing else.
    Heater {
        /// Domain name.
        name: String,
        /// Element power: finite and zero or more, or the scene is refused.
        watts: f64,
        /// Joules it has to spend before it goes quiet: finite and zero or more.
        reserve_j: f64,
    },
    /// A beam that heats *where it lands*, over a shared boundary.
    ///
    /// The spatial publisher. `faces` has to equal the bar's `cells`: both sides build their
    /// own [`Interface`] and the kernel refuses a flux whose face count disagrees, naming
    /// both numbers. Stated twice because nothing derives one from the other — see
    /// `FRICTION.md`, finding 9.
    Beam {
        /// Domain name.
        name: String,
        /// The boundary to publish onto. Must match the bar's `exposes`.
        onto: String,
        /// Faces the boundary is cut into. Must equal the bar's `cells`.
        faces: usize,
        /// Area of one face.
        face_area_mm2: f64,
        /// Beam power: finite and zero or more, or the scene is refused.
        watts: f64,
        /// Joules it has to spend: finite and zero or more.
        reserve_j: f64,
        /// Gaussian waist, as a fraction of the boundary's span: a number above zero, or the
        /// scene is refused.
        waist_fraction: f64,
    },
    /// Bodies under their own gravity: a central mass with satellites on circular orbits.
    ///
    /// `pantometry-mechanics`. Not a field — a countable number of things at places — so it is
    /// drawn as dots and `Domain::as_field` rightly declines to invent a continuum for it.
    Orbit {
        /// Domain name.
        name: String,
        /// The mass everything orbits, in kilograms.
        central_kg: f64,
        /// One satellite per radius, each started at the circular speed for that radius and
        /// spaced evenly in angle so they do not begin on top of each other.
        radii_m: Vec<f64>,
        /// Inclination of each orbit to the reference plane, in degrees. Repeats or pads
        /// with zero. Flat orbits make a flat picture and waste the third axis.
        #[serde(default)]
        inclinations_deg: Vec<f64>,
        /// Mass of each satellite. Small against the central one, or "circular" is a lie.
        satellite_kg: f64,
    },
    /// A ball bouncing on a floor through a penalty contact, losing energy to its dashpot.
    Bounce {
        /// Domain name.
        name: String,
        /// Drop height.
        drop_m: f64,
        /// Ball mass.
        mass_kg: f64,
        /// Contact stiffness, in N/m.
        stiffness: f64,
        /// Contact damping, in N·s/m. Zero bounces forever.
        damping: f64,
    },
    /// Balls of a stated size hitting each other and the flat walls around them.
    ///
    /// `pantometry-mechanics`. Marched from hit to hit, each found in closed form, so there is no
    /// contact stiffness to choose and none of `bounce`'s step. Gravity is the stage's, along −z:
    /// a slope is a wall whose `normal` leans.
    ///
    /// What the hits lose is heat on the bus, so balls that lose any need a domain that takes
    /// it, a `lump` for one.
    Balls {
        /// Domain name.
        name: String,
        /// Radius of every ball that does not state its own.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        radius_mm: Option<f64>,
        /// Mass of every ball that does not state its own.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        mass_kg: Option<f64>,
        /// The balls, in the order the run lists them.
        balls: Vec<BallSpec>,
        /// Between two balls: 1 gives back all of the speed they met at and 0 none of it.
        restitution: f64,
        /// Coulomb's coefficient between two balls.
        friction: f64,
        /// The resistance to one ball rolling on another, as a wall states its own.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rolling_resistance_mm: Option<f64>,
        /// The resistance to one ball spinning on another, about the line between them.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        spinning_resistance_mm: Option<f64>,
        /// Flat walls, each a whole plane: one is a floor and four more make it a tray.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        walls: Vec<WallSpec>,
        /// Lets a contact last, solved over stretches no longer than this. Without it a ball that
        /// comes to rest, or rolls, is refused by name when it does.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        contact_step_ms: Option<f64>,
    },
    /// Bodies that are not round: balls held rigidly together, hitting each other and the flat
    /// walls around them, standing, tipping and lying.
    ///
    /// `pantometry-mechanics`. Such a body is as flat as its balls: one that stands stands on as
    /// many points as it has balls that touch. Gravity is the stage's, along −z, and every ball is
    /// drawn. What the hits and the rubbing lose is heat on the bus, as `balls`' is.
    Clumps {
        /// Domain name.
        name: String,
        /// Radius of every ball that does not state its own.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        radius_mm: Option<f64>,
        /// Mass of every ball that does not state its own.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        mass_kg: Option<f64>,
        /// The bodies. The run lists every ball of the first, then every ball of the next.
        clumps: Vec<ClumpSpec>,
        /// Between two bodies: 1 gives back all of the speed they met at and 0 none of it.
        restitution: f64,
        /// Coulomb's coefficient between two bodies.
        friction: f64,
        /// The resistance to one body rolling on another, as a wall states its own.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rolling_resistance_mm: Option<f64>,
        /// The resistance to one body spinning on another, about the line their contact presses
        /// along.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        spinning_resistance_mm: Option<f64>,
        /// Flat walls, each a whole plane: one is a floor and four more make it a tray.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        walls: Vec<WallSpec>,
        /// The longest stretch flown and solved at once. A body that turns has no closed form to
        /// be marched from hit to hit by, so unlike `balls` this always has one.
        contact_step_ms: f64,
        /// How hard every contact pushes back for each metre it gives while a hit lasts. Without it
        /// a hit takes no time, and of two corners that come down a micron apart the first has
        /// turned the body before the second is there.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        contact_stiffness_n_per_m: Option<f64>,
        /// How hard the contacts are, if they stiffen as they sink, which round ones do: Hertz's
        /// modulus of the two that touch, `1/E = (1 - v1^2) / E1 + (1 - v2^2) / E2` of their own.
        /// Steel on steel it is about 110. In place of a stiffness, which is the same however hard
        /// they are pressed; a file with both is refused.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        contact_modulus_gpa: Option<f64>,
        /// Young's modulus of every body and wall that does not state its own. With what each is made
        /// of stated, a contact's modulus is the one above worked out for the two that touch, so this
        /// is in place of it and of a stiffness. All of them have one or none has.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        youngs_modulus_gpa: Option<f64>,
        /// Poisson's ratio of every body and wall that does not state its own.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        poisson_ratio: Option<f64>,
        /// The stress at which every body and wall that does not say what it is made of yields when
        /// pulled: 250 for mild steel, 2000 for a bearing's. The harder two meet the smaller the part
        /// of their speed they then part at, and the restitution is what is lost besides.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        yield_strength_mpa: Option<f64>,
    },
    /// A Lennard-Jones fluid in a periodic box.
    ///
    /// `pantometry-molecular`. Drawn as a slab: every atom projected onto the x-y plane, coloured
    /// by speed, which is what a molecular-dynamics snapshot conventionally shows.
    Atoms {
        /// Domain name.
        name: String,
        /// Unit cells per side; the count is `4·cells³`.
        cells: usize,
        /// Reduced number density, `ρ*`.
        density: f64,
        /// Reduced temperature to start at, `T*`.
        temperature: f64,
        /// If set, a Langevin bath holds it at this reduced temperature.
        #[serde(default)]
        thermostat_t: Option<f64>,
        /// Which gas this is, one of `pantometry_molecular::substance::NAMES`.
        ///
        /// **Absent leaves the run in reduced units, and the run then says so.** A
        /// Lennard-Jones fluid with no substance has `σ = ε = m = 1`, so every length it reports
        /// is a number of `σ` — and this format's positions are metres. The shipped scene
        /// declared a box `5.0388 m` across for 108 atoms spanning 1.7 nanometres, under a
        /// viewer's scale bar reading `2 M`.
        ///
        /// Naming a gas settles every unit at once: `σ` the length, `ε/k_B` the temperature,
        /// `σ√(m/ε)` the time. Leaving it out is still allowed, because reproducing a paper's
        /// reduced state point is what this domain is for — but then the panel's unit says
        /// `sigma` rather than `m`, which is the difference between a run that is dimensionless
        /// and a run that is wrong.
        #[serde(default)]
        substance: Option<String>,
        /// Seed. Nothing here consults a clock.
        seed: u64,
    },
    /// A lumped thermal mass: one temperature, losing heat to still air.
    ///
    /// The consumer a dissipating domain needs. A `bounce` publishes its dashpot's losses
    /// onto the heat channel, and without something to take them the kernel refuses the step
    /// — correctly, because joules that left one domain and arrived nowhere are joules that
    /// went missing. It has no field, so it shows up in the numbers and not in the picture.
    Lump {
        /// Domain name.
        name: String,
        /// Volume of the thing being warmed.
        volume_cm3: f64,
        /// Conduction path length, for the Biot number.
        thickness_mm: f64,
        /// Starting temperature.
        initial_c: f64,
        /// Air temperature it loses to.
        ambient_c: f64,
        /// Surface area exposed to that air.
        area_cm2: f64,
    },
    /// A lamp on a coated surface: real spectra deciding how much becomes heat.
    ///
    /// `pantometry-optics`. The absorbed fraction is the overlap of a blackbody at `colour_k`
    /// with the coating's absorptance across the visible range, so changing the colour
    /// temperature changes it — a cooler lamp puts more of its output where the coating is
    /// worse. It has no field, so it shows in the numbers and the bar shows in the picture.
    Light {
        /// Domain name.
        name: String,
        /// Lamp power over the visible range: finite and zero or more, or the scene is refused.
        watts: f64,
        /// Colour temperature of the blackbody, in kelvin. 3200 is tungsten. A colour at which the
        /// lamp's watts absorb as nothing — at or below zero, or below about 18.7 K — is refused
        /// unless it has none, and one that is not a number always.
        colour_k: f64,
        /// The surface. Only `aluminium` for now, whose reflectance falls off in the blue.
        finish: String,
        /// Joules it may spend before it goes dark: finite and zero or more.
        reserve_j: f64,
    },
    /// A one-dimensional conducting bar.
    Bar {
        /// Domain name, and the handle the renderer uses to find it again.
        name: String,
        /// Total length.
        length_mm: f64,
        /// How many cells to divide it into.
        cells: usize,
        /// Cross-sectional area.
        area_mm2: f64,
        /// Starting temperature, uniform, in celsius.
        initial_c: f64,
        /// If set, the bar exposes a boundary of this name that a beam can land on. One
        /// face per cell, which is the bar's own choice and the reason a beam has to be
        /// told the cell count separately.
        #[serde(default)]
        exposes: Option<Boundary>,
    },
    /// A block of conductor with two electrodes, **solved** for its potential.
    ///
    /// `pantometry-electrical`'s `Conductor`. Every other source in this format states its watts and
    /// `winding` computes them from `I²R`; this one computes them from a *shape*. Nobody states a
    /// resistance — it comes out of the solve, and for a uniform block it comes out as `ρL/A`
    /// exactly, which is what makes a notch or a via checkable at all.
    Conductor {
        /// Domain name.
        name: String,
        /// Cells along x, y and z. Current runs along x, between the two end faces.
        cells: [usize; 3],
        /// The side of one cubic cell.
        cell_mm: f64,
        /// Resistivity of the bulk material, in ohm-metres. Copper is 1.724e-8.
        resistivity_ohm_m: f64,
        /// The potential difference across the end faces.
        volts: f64,
        /// Cells to make insulating, as `[i, j, k]`. A notch, a via wall, a crack.
        ///
        /// This is the whole reason to solve rather than to state: a block with a notch has a
        /// resistance that is a property of its geometry and no formula gives it.
        #[serde(default)]
        blocked: Vec<[usize; 3]>,
    },
    /// A basket of packed grounds with liquid driven through it.
    ///
    /// `pantometry-porous`'s `Puck`. The flow is not stated anywhere: Darcy's law is solved on the
    /// permeability the grind and the packing give, and everything else — how long the shot takes,
    /// where the liquid goes, what comes out — follows from it.
    ///
    /// `channel_porosity` is how a fault is put into a scene. A basket is otherwise uniform,
    /// because an even tamp gives an even bed and channelling is a *defect* rather than something
    /// the physics produces on its own.
    Puck {
        /// Domain name.
        name: String,
        /// Cells along x, y and z. **`y` is the flow axis**, so the middle one is the bed's depth.
        cells: [usize; 3],
        /// The side of one cubic cell.
        cell_mm: f64,
        /// The basket's inside radius. Leave a few cells of box outside it for the metal.
        radius_mm: f64,
        /// Sieve diameter of the grind. 250 µm is a conventional espresso setting.
        grind_um: f64,
        /// Inter-particle void fraction after tamping. About 0.45.
        porosity: f64,
        /// The pressure held across the bed: finite and zero or more, or the scene is refused.
        /// Zero is a pump that is off.
        bar: f64,
        /// Brew temperature, and the basket's own starting temperature unless `wall_c` says
        /// otherwise.
        brew_c: f64,
        /// The basket's starting temperature, for the cold-portafilter case.
        #[serde(default)]
        wall_c: Option<f64>,
        /// Porosity of the ring against the basket wall — a puck that shrank away from it.
        ///
        /// `None` is an even bed. Give a number above `porosity` and the flow takes the ring.
        #[serde(default)]
        channel_porosity: Option<f64>,
    },
    /// A room with a **ceiling**: the wave equation in three dimensions.
    ///
    /// `pantometry-acoustic`'s `Hall`. `DomainSpec::Room` is a floor plan and does not have the
    /// vertical modes at all — not less accurately, at all — and a 2.4 m ceiling puts the first
    /// one at 71 Hz, well inside the range a room is judged on.
    ///
    /// Cells are cubes of the spacing the width sets, so height and depth are quantised. A zero
    /// depth is one node and reduces exactly to a `Room`.
    Hall {
        /// Domain name.
        name: String,
        /// Across.
        width_m: f64,
        /// Up.
        height_m: f64,
        /// And back. Quantised to whole cells like the height.
        depth_m: f64,
        /// Node count along the width, which sets the spacing for all three axes.
        nodes_across: usize,
        /// Which rigid-wall mode to release, as `[a, b, c]`.
        mode: [u32; 3],
        /// The amplitude to release it at.
        amplitude_pa: f64,
    },
    /// A three-dimensional conducting block.
    ///
    /// `pantometry-thermal`'s `Solid3D`. The first domain in this format with a field that is
    /// genuinely a volume, and the reason the capture layer grew a third axis: everything before
    /// it was a line or a plane, so nothing had ever noticed that `Extent` could not describe a
    /// solid.
    ///
    /// Cells are cubes of one spacing, so the block's *shape* is the three counts and its size
    /// is `counts × cell_mm`. That is the domain's own restriction and the format does not
    /// paper over it: an anisotropic cell would make the stability limit anisotropic.
    Block {
        /// Domain name.
        name: String,
        /// Where this block runs. `"cpu"` unless the scene says otherwise.
        ///
        /// **Stated, never inferred** — see [`Device`].
        #[serde(default)]
        device: Device,
        /// Cells along x, y and z.
        cells: [usize; 3],
        /// The side of one cubic cell.
        cell_mm: f64,
        /// Starting temperature, uniform, in celsius.
        initial_c: f64,
        /// What it is made of, one of [`MATERIALS`]. Absent is `aluminium`, which is what every
        /// block written before this key existed is.
        #[serde(default)]
        material: Option<String>,
        /// Boxes of cells made of something else — a layer, a coating, a joint, an inclusion.
        ///
        /// Applied in order, so a later region overwrites an earlier one where they overlap. That
        /// is worth stating because it is how a coating *on* a layer is written and there is no
        /// other way to mean it.
        #[serde(default)]
        regions: Vec<Region>,
        /// Boxes, cylinders and balls stated by their **dimensions**, placed and turned, each made
        /// of something or [`VOID`]. See [`ShapeSpec`].
        ///
        /// Applied after `parts` and before `regions`: geometry first, then the cells a box of the
        /// grid restates. In order, so a later shape overwrites an earlier one where they overlap,
        /// which is how a hole is cut through a shape filled before it.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        shapes: Vec<ShapeSpec>,
        /// A cell to warm at the start, and by how much, so there is a hot spot to watch spread.
        ///
        /// **A statement about the initial state, not a delivery of heat.** It moves what the
        /// block holds and not what it has absorbed, so the audit's opening balance includes it
        /// — which is the honest bookkeeping and is why it is separate from any source.
        #[serde(default)]
        hot_spot: Option<HotSpot>,
        /// Designed parts to fill this block from, each an STL and a material. See [`PartSpec`].
        ///
        /// **Stating any part makes every cell outside them void** — nothing, rather than the
        /// block's bulk material. That is what an assembly in air *is*, and the alternative is
        /// what this format did before there was a void at all: two parts conducting through
        /// the gap between them as though the gap were metal.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        parts: Vec<PartSpec>,
        /// Where the grid starts among the parts' coordinates. See [`GridOrigin`].
        ///
        /// `"parts"` puts its corner at the parts' lowest corner, which is what `pantometry fit`
        /// measured every candidate grid against and what a dropped file is given. Absent is the
        /// origin, which every block written before this key used. **Refused without parts**: it
        /// would be a key that changed nothing, and a key that is read and ignored is the silence
        /// this format keeps refusing.
        #[serde(default)]
        grid_origin: GridOrigin,
        /// Whether the parts are filled into whole cells or cut by them. See [`Surface`].
        ///
        /// Absent is `"staircase"`, which every block written before this key is. `"cut"` takes
        /// a film's area from the surface it names, and **refuses a stated `area_cm2` that
        /// disagrees** with it, both numbers named: on the staircase the stated area is shared
        /// among the cells of a face, and cut, the surface is the part's own and its area is a
        /// measurement, not a statement.
        #[serde(default, skip_serializing_if = "Surface::is_staircase")]
        surface: Surface,
        /// Faces that lose heat to something, and to what. See [`CoolingSpec`].
        ///
        /// **Absent is a block insulated on all six faces**, which is what every scene written
        /// before this key existed is — and, until the domain could shed heat at all, what every
        /// three-dimensional thermal scene in this repository was. Such a scene warms for as long
        /// as it runs and never settles anywhere, which answers a pulse and not the question a
        /// designer asks.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        cooling: Vec<CoolingSpec>,
        /// Faces with a liquid or a gas **flowing along** them, which warms as it goes. See
        /// [`CoolantSpec`].
        ///
        /// A `cooling` entry's ambient is one temperature whatever it is given, so three chips in a
        /// row on one cold plate come out alike. Here the last one is cooled by what the first two
        /// have warmed.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        coolant: Vec<CoolantSpec>,
        /// Boxes that **generate** heat, and how many watts. See [`DissipationSpec`].
        ///
        /// The key without which no real application can be written. Every other source in this
        /// format hands watts to the bus, and the bus carries an amount and no location by
        /// design — heat arriving there spreads to a uniform rise over everything that can hold
        /// it, which is the only choice that adds no information and the wrong answer for a die,
        /// a winding, a brake disc or a laser absorber. All of them dissipate *somewhere*, and
        /// the gradient between there and the heatsink is the question.
        ///
        /// A block whose entries are all sources or all sinks, none of them 0 W, on the cpu and
        /// not cut can have their watts changed together while it runs by a
        /// [`stages`](Scene::stages) profile — see [`StageSpec`].
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        dissipation: Vec<DissipationSpec>,
        /// Interior faces that carry a **contact resistance** — a bolted joint, a thermal
        /// interface material, a solder layer. See [`ContactSpec`].
        ///
        /// **The only way to state a layer thinner than a cell.** A `regions` entry is at
        /// least one cell thick, so the thinnest resistance a grid can state is `dx/k` — a
        /// floor, not a discretisation error, since refining the mesh only lowers it. The
        /// power module in this workspace had its 100 µm solder written as a 1.5 mm region
        /// because 1.5 mm was that floor, carrying fifteen times its own resistance; and the
        /// interface between its baseplate and the cold plate, the largest resistance in a
        /// real junction-to-ambient path, could not be written at all.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        contact: Vec<ContactSpec>,
        /// What fills this block's **void**: air at a stated temperature, with a film. See
        /// [`AirSpec`].
        ///
        /// **Absent is a vacuum**, which is what every void in this format was. A part rasterised
        /// inside a block, or a bar with a clearance beside it, has surfaces interior to the grid,
        /// and `cooling` reaches only the block's six outer faces — so such a part shed heat by
        /// radiating across the gap and by nothing else.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        air: Option<AirSpec>,
    },
    /// A solid body under load, solved for its displacement — `pantometry-elastic`'s `Block`.
    ///
    /// The first domain in this format whose unknown is a **vector**, and the first that answers
    /// what a shape *does* rather than what it holds. Elliptic: there is no time in it, so every
    /// frame is the answer for that frame's loads and the run is a sequence of static solves.
    ///
    /// # What makes it worth having beside a thermal block
    ///
    /// `follows` names a `block` whose temperature field becomes this body's **stress-free
    /// strain**, `α(T − T_ref)` element by element. That is the coupling a digital twin is for:
    /// the platform could already compute a power module's temperature field to four figures and
    /// could do nothing with it, and the failure mode of a real module is not its temperature but
    /// the solder fatigue that comes of silicon at 2.6e-6 per kelvin sitting on solder at 2.19e-5.
    ///
    /// The two grids must match, and a mismatch is refused rather than interpolated: an element
    /// and a cell are the same box or the coupling is a guess about which cell a corner belongs to.
    Structure {
        /// Domain name.
        name: String,
        /// Elements along x, y and z.
        cells: [usize; 3],
        /// The side of one cubic element.
        cell_mm: f64,
        /// What it is made of, one of [`MATERIALS`]. Absent is `aluminium`.
        #[serde(default)]
        material: Option<String>,
        /// Boxes of elements made of something else — a layer, a joint, an inclusion. Same rules
        /// as a block's [`Region`], and `initial_c` is refused because a structure has no
        /// temperature of its own.
        #[serde(default)]
        regions: Vec<Region>,
        /// Faces that are held, and how. See [`HeldSpec`].
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        held: Vec<HeldSpec>,
        /// Faces under pressure. See [`PressedSpec`].
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        pressed: Vec<PressedSpec>,
        /// The name of a `block` whose temperature drives this body's expansion.
        ///
        /// Absent is a body with no thermal strain at all, which is every structure loaded only
        /// by what `pressed` states.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        follows: Option<String>,
        /// The temperature at which the body is the size it was drawn — its stress-free state.
        ///
        /// **Not the same as the block's starting temperature**, and conflating them is the
        /// commonest way to get a thermal-stress answer that is confidently wrong: a power module
        /// is assembled at its solder's reflow temperature and *starts* at whatever the room is,
        /// so it is already stressed before it is switched on. Required when `follows` is stated,
        /// because there is no sensible default for it.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference_c: Option<f64>,
        /// The materials of this body that **flow** past their yield strength, and how they
        /// harden. See [`PlasticSpec`].
        ///
        /// Absent, every material is linear however far past yield it is asked to go, which is
        /// what [`World::past_yield`] then reports. Opt-in and by name, because a stated
        /// `yield_strength` is not always a plastic one: for a brittle material it is where it
        /// breaks, and a ceramic that flowed at it would be a different wrong answer.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        plastic: Vec<PlasticSpec>,
        /// The materials of this body that **creep**, and by what law. See [`CreepSpec`].
        ///
        /// Absent, nothing creeps and the body reads no time. A creep rate reads a temperature, so
        /// a body that names one has to `follow` a block.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        creep: Vec<CreepSpec>,
        /// A fatigue life for one material of this body, read from the creep work each cycle
        /// does in it. See [`FatigueSpec`] and [`World::fatigue`].
        ///
        /// Absent, no life is read.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fatigue: Option<FatigueSpec>,
        /// How this body reads its strain: `"small"`, which absent is, or `"finite"`. See
        /// [`KinematicsSpec`].
        #[serde(default, skip_serializing_if = "KinematicsSpec::is_small")]
        kinematics: KinematicsSpec,
        /// How each element integrates its volume change: `"full"`, which absent is, or
        /// `"mean-dilatation"`. See [`FormulationSpec`].
        #[serde(default, skip_serializing_if = "FormulationSpec::is_full")]
        formulation: FormulationSpec,
        /// A crack on one of the body's faces, and the toughness it grows against. See
        /// [`CrackSpec`].
        ///
        /// Absent, the body is whole.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        crack: Option<CrackSpec>,
    },
    /// Incompressible flow on a staggered grid — `pantometry-fluid`'s `Channel`.
    ///
    /// The domain this workspace's own documentation calls the hardest to trust, and it says why:
    /// "it looks like a fluid" is the easiest wrong answer in computational physics to accept,
    /// because a scheme with the wrong viscosity still makes plausible vortices and one that
    /// quietly loses momentum still makes a pretty picture. So a scene using it should be written
    /// around one of the three exact solutions that exist — Poiseuille, Couette or Taylor–Green —
    /// and scene `26` is.
    ///
    /// Nothing to draw: velocity is a vector on a staggered grid and this format's field panel is
    /// a scalar at cell centres, so a channel reports its scalars and exports no geometry. That is
    /// the same shape as the other twelve fieldless scenes and is stated rather than discovered.
    Channel {
        /// Domain name.
        name: String,
        /// Cells along x, y and z. `y` is across the channel, which is where the walls are.
        cells: [usize; 3],
        /// The side of one cubic cell.
        cell_mm: f64,
        /// What is flowing. See [`FluidSpec`].
        fluid: FluidSpec,
        /// The walls, or absent for a periodic box. See [`WallsSpec`].
        #[serde(default, skip_serializing_if = "Option::is_none")]
        walls: Option<WallsSpec>,
        /// A body force per unit mass, m/s² — a pressure gradient written as what it does.
        ///
        /// `[g, 0, 0]` down a walled channel is Poiseuille flow, whose steady profile is
        /// `u(y) = (g/2ν)·y(h−y)` and whose mean is `g·h²/(12ν)`. Absent is no drive, which for a
        /// channel started from rest is a fluid that stays at rest.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        drive_m_per_s2: Option<[f64; 3]>,
    },
    /// Maxwell's equations on a Yee grid — `pantometry-em`'s `Cavity`.
    ///
    /// The second hyperbolic domain here and the first to carry a **constraint the update
    /// preserves as an identity** rather than to a tolerance: `∇·B = 0` follows from `∇·(∇×F) = 0`,
    /// and the Yee staggering is what makes the discrete operators satisfy it too. So `div B` is a
    /// reading worth watching — it is not converging to zero, it *is* zero, and anything else means
    /// the scheme stopped being Yee's.
    ///
    /// A cavity's resonances are a closed form, `f = (c/2)√((l/a)² + (m/b)² + (n/d)²)`, which is
    /// what scene `27` is written around — the same shape the acoustic `room` scenes use, and for
    /// the same reason: a frequency is a property of the box and not of the solver.
    Cavity {
        /// Domain name.
        name: String,
        /// Cells along x, y and z.
        cells: [usize; 3],
        /// The side of one cubic cell.
        cell_mm: f64,
        /// What it is filled with. See [`MediumSpec`].
        medium: MediumSpec,
        /// The `(m, p)` standing mode to start it ringing in, and at what field strength.
        ///
        /// The family is `(m, 0, p)` because those are the modes a rectangular box supports with
        /// one field component — a general `(m, n, p)` needs two and is a different seeding
        /// problem. Absent is an empty cavity, which stays empty.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        mode: Option<[u32; 2]>,
        /// Field strength of the seeded mode, V/m. Ignored without a `mode`.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        amplitude_v_per_m: Option<f64>,
    },
    /// One particle in a hard-walled well — `pantometry-quantum`'s `Well`.
    ///
    /// Marched with Visscher's staggered real/imaginary scheme, which is the same family as the
    /// Yee grid a `cavity` uses and conserves the quantity that matters the same way — as an
    /// **identity of the update** rather than as an accuracy claim. What it conserves is the
    /// paired probability `Σ[R² + I(t+dt/2)·I(t−dt/2)]dx`, not `|ψ|²`, for exactly the reason a
    /// cavity's invariant is not `½εE² + ½μH²`.
    ///
    /// One dimension, and that is not a simplification waiting to be lifted: the well is where the
    /// closed forms are. `E_n = (2ℏ²/m dx²)sin²(nπ dx/2L)` is the discrete Hamiltonian's exact
    /// eigenvalue, and an eigenstate is stationary — so a solver that has drifted has nowhere to
    /// hide.
    Well {
        /// Domain name.
        name: String,
        /// Interior cells. The walls are the two points outside them, where `ψ` is zero.
        cells: usize,
        /// The well's width, wall to wall, in nanometres.
        width_nm: f64,
        /// The particle's mass, in electron masses. Absent is one.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        electron_masses: Option<f64>,
        /// How the wavefunction starts. See [`StartSpec`].
        start: StartSpec,
    },
    /// A copper winding dissipating `I²R`, which is where a motor's heat actually comes from.
    ///
    /// `pantometry-electrical`. Every other source in this format states its watts; this one
    /// *computes* them from a length of wire, a cross-section and a current, so getting the
    /// geometry wrong makes the number wrong in a way a closed form can catch. A stated number
    /// cannot be wrong, which is another way of saying it is not a model.
    ///
    /// Resistance rises with temperature — 0.393% per kelvin for copper — but the winding is not
    /// told what temperature it is by the simulation: a domain cannot read another's state
    /// inside the step loop. `at_c` is where you say it, and the feedback that causes thermal
    /// runaway is deliberately outside what this format expresses. See `pantometry-electrical`'s
    /// module documentation.
    Winding {
        /// Domain name.
        name: String,
        /// Length of wire.
        length_m: f64,
        /// Cross-section, in square millimetres. 0.35 is roughly AWG 22.
        cross_section_mm2: f64,
        /// Current through it.
        amps: f64,
        /// The temperature its resistance is evaluated at.
        at_c: f64,
        /// Joules it may dissipate before it goes quiet. Not optional: without it the winding
        /// supplies energy from nowhere and the audit cannot see that, so the domain refuses.
        /// Finite and zero or more, or the scene is refused.
        reserve_j: f64,
        /// If set, the winding's temperature is refreshed from a thermal network node between
        /// frames — `"network/node"`, e.g. `"motor/winding"`.
        ///
        /// This is the electro-thermal feedback, closed **here** because it cannot be closed
        /// inside the step loop: a domain has no way to read another's state, and that is the
        /// property the crate split exists to hold. The caller between frames can see both, so
        /// the loop lives at the application level or nowhere.
        ///
        /// It is not free. The temperature is refreshed once per *frame*, not once per substep,
        /// so the feedback lags by up to one frame interval. Scene 13 measures what that costs.
        #[serde(default)]
        tracks: Option<String>,
    },
    /// Several lumped bodies joined by conductances: junction, case, ambient.
    ///
    /// The one shape a `lump` cannot express. A `lump` reports the temperature of the whole
    /// thing, and the number a designer needs is the *winding*, which is hotter than the case by
    /// however much the joint between them resists. A network carries that drop explicitly.
    ///
    /// This is also the only spec whose parts refer to each other by name, so it is where the
    /// library's handle-based API meets a file. [`ThermalNetwork`] deliberately does not accept
    /// names for links — a link naming a node that does not exist balances the books perfectly
    /// while modelling something else — so the resolution happens here, once, where the error can
    /// quote the file's own vocabulary back.
    Network {
        /// Domain name.
        name: String,
        /// The bodies. Declared before the links, which refer to them by `name`.
        nodes: Vec<NetworkNode>,
        /// The conductances between them, in W/K.
        links: Vec<NetworkLink>,
        /// Which node heat arriving on the bus lands in — a winding, usually.
        absorbing: String,
    },
}

/// Where a scene's `parts` find their bytes.
///
/// A scene names a part with a string, and on a machine with a filesystem that string is a path.
/// In a browser it is not: there is no filesystem, the page already **has** the bytes because
/// somebody dropped a file on it, and the string is a label. Both are the same question — *give me
/// the bytes called this* — so the scene format does not have to know which world it is in, and
/// the same file runs in both.
///
/// The default is [`OnDisk`], which is what [`World::build`] uses and what the CLI has always
/// done. [`Uploaded`] is the other one, and it is not a browser-only convenience: it is how a test
/// builds an assembly without writing a fixture to a temporary directory, which is how the tests
/// for this trait are written.
pub trait Parts {
    /// The bytes for `name`, or why not — the message reaches the user with the scene's own site
    /// prefix in front of it, so it should say what was looked for and where.
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String>;
}

/// [`Parts`] backed by the filesystem: the name is a path.
#[derive(Debug, Clone, Copy, Default)]
pub struct OnDisk;

impl Parts for OnDisk {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        std::fs::read(name).map_err(|e| format!("{name}: {e}"))
    }
}

/// [`Parts`] resolved **beside a scene file**, which is where a reader expects them.
///
/// [`OnDisk`] reads the name as typed, so it resolves against the process's working directory.
/// That is invisible until a scene ships with a part in it, and then it is a trap: the first
/// scene here to state `parts` ran from `app/pantometry-world` and failed from the repository
/// root *and* from its own directory, with an error naming a path the user never typed.
///
/// A scene is a document that refers to a file beside it, like every other format that does
/// this. So the CLI and the editor build one of these from the scene's own directory, and a
/// relative `stl` is relative to the scene rather than to wherever somebody happened to be
/// standing.
///
/// An **absolute** name is used as written — joining a root onto an absolute path is either a
/// no-op or nonsense depending on the platform, and a scene that states an absolute path has
/// said what it means.
#[derive(Debug, Clone, Default)]
pub struct Beside(pub std::path::PathBuf);

impl Beside {
    /// The directory holding `scene`, or the working directory when it has no parent.
    ///
    /// A bare `scene.json` has an empty parent rather than none, and joining an empty path is
    /// already the right answer — but it is spelled out here because the two cases read the same
    /// and only one of them is obvious.
    pub fn of(scene: impl AsRef<std::path::Path>) -> Beside {
        Beside(
            scene
                .as_ref()
                .parent()
                .unwrap_or_else(|| std::path::Path::new(""))
                .to_path_buf(),
        )
    }
}

impl Parts for Beside {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        let named = std::path::Path::new(name);
        let full = if named.is_absolute() {
            named.to_path_buf()
        } else {
            self.0.join(named)
        };
        // The message names the path **as the scene wrote it** and then where that was looked
        // for. Reporting only the resolved path would answer a question the reader cannot map
        // back to their file; reporting only the written one is what made this hard to see.
        std::fs::read(&full).map_err(|e| format!("{name} (at {}): {e}", full.display()))
    }
}

/// [`Parts`] for a scene that carries some of its files with it: those first, then beside it.
///
/// **A preset opened as an unsaved project has no "beside".** It is a `scene.json` in whatever
/// directory the editor was started from, so the protein's `structures/1CRN.pdb` was looked for
/// there and not found. The preset has the bytes — [`presets::Preset::files`] — and this serves
/// them under the name the scene writes, and asks the directory for anything else.
#[derive(Debug, Clone, Default)]
pub struct WithFiles {
    /// Served first, by the name the scene writes.
    pub held: &'static [(&'static str, &'static [u8])],
    /// Everything the scene names that is not held.
    pub beside: Beside,
}

impl Parts for WithFiles {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        match self.held.iter().find(|(held, _)| *held == name) {
            Some((_, bytes)) => Ok(bytes.to_vec()),
            None => self.beside.bytes(name),
        }
    }
}

/// One compartment of a [`DomainSpec::Compartments`] model.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompartmentSpec {
    /// What it is called, and the label its concentration is reported under.
    pub label: String,
    /// Its apparent volume of distribution, in litres.
    pub volume_l: f64,
    /// Clearance out of the body, in litres per hour. Absent means it does not eliminate.
    #[serde(default)]
    pub clearance_l_per_h: f64,
}

/// An intercompartmental clearance between two compartments of a model.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LinkSpec {
    /// The two labels it joins. Order does not matter; the flow is symmetric in clearance.
    pub between: [String; 2],
    /// The clearance between them, in litres per hour.
    pub clearance_l_per_h: f64,
}

/// A dose given all at once.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DoseSpec {
    /// Which compartment it goes into, by label.
    pub into: String,
    /// How much, in milligrams.
    pub dose_mg: f64,
}

/// A dose spread evenly over a window.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InfusionSpec {
    /// Which compartment it goes into, by label.
    pub into: String,
    /// The whole dose, in milligrams, delivered evenly across the window.
    pub dose_mg: f64,
    /// When it starts, in hours.
    pub from_h: f64,
    /// When it stops, in hours.
    pub to_h: f64,
}

/// Blood flow from a blood pool through a tissue, in a [`DomainSpec::Compartments`] model.
///
/// Carries `Q·(C_b − C_t/K_p)`: blood arrives at the pool's concentration and leaves the tissue
/// at its venous one. **Not symmetric**, unlike a [`LinkSpec`] — which field is the blood and
/// which the tissue is the physics.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PerfusionSpec {
    /// The blood pool it is fed from, by label.
    pub blood: String,
    /// The tissue it perfuses, by label. A tissue is perfused once.
    pub tissue: String,
    /// The blood flow through the tissue, in litres per hour.
    pub flow_l_per_h: f64,
    /// `K_p`: the tissue's concentration over its venous blood's, once equilibrated.
    pub partition: f64,
}

/// A first-order absorption route into a compartment: the gut, for an oral dose.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DepotSpec {
    /// What it is called, and the name an [`OralSpec`] gives it by.
    pub label: String,
    /// Which compartment it empties into, by label.
    pub into: String,
    /// `kₐ`, the rate constant on the amount in the depot, per hour.
    pub absorption_per_h: f64,
    /// `F`, the fraction of each dose that is absorbed at all, in `(0, 1]`. Stated rather than
    /// defaulted: a silent 1 would be a claim about the drug.
    pub bioavailability: f64,
    /// Time from taking a dose to the start of its absorption, in hours. Absent means none.
    #[serde(default)]
    pub lag_h: f64,
}

/// A dose taken through a depot.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OralSpec {
    /// The depot it is taken through, by label.
    pub depot: String,
    /// How much, in milligrams. `F` of it is absorbed and the rest is lost before absorption.
    pub dose_mg: f64,
    /// When it is taken, in hours.
    pub at_h: f64,
}

/// The average mass of an amino-acid residue, in daltons.
fn residue_mass() -> f64 {
    110.0
}

/// The chain identifiers a structure holds, for an error that has to say what *is* there.
fn chains_of(structure: &pantometry::protein::Structure) -> String {
    let mut seen: Vec<char> = structure.residues().iter().map(|r| r.chain).collect();
    seen.sort_unstable();
    seen.dedup();
    seen.iter()
        .map(|c| format!("{c:?}"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// [`Parts`] held in memory: the name is a label somebody chose.
///
/// What a browser has after a drop, and what a test has instead of a temporary directory. The
/// refusal names what *is* here, because "no such part" with nothing else in it is the least
/// useful thing this can say to somebody who has just uploaded three files and misspelled one.
#[derive(Debug, Clone, Default)]
pub struct Uploaded {
    files: BTreeMap<String, Vec<u8>>,
}

impl Uploaded {
    /// An empty set.
    pub fn new() -> Self {
        Self::default()
    }

    /// Add or replace one file. Returns `self` so a caller can chain.
    pub fn with(mut self, name: impl Into<String>, bytes: impl Into<Vec<u8>>) -> Self {
        self.files.insert(name.into(), bytes.into());
        self
    }

    /// Add or replace one file in place.
    pub fn insert(&mut self, name: impl Into<String>, bytes: impl Into<Vec<u8>>) {
        self.files.insert(name.into(), bytes.into());
    }

    /// Forget one file, and say whether there was one.
    pub fn remove(&mut self, name: &str) -> bool {
        self.files.remove(name).is_some()
    }

    /// The names held, in order.
    pub fn names(&self) -> Vec<&str> {
        self.files.keys().map(String::as_str).collect()
    }

    /// How many bytes are held in total, which is the number a page showing an upload list wants.
    pub fn total_bytes(&self) -> usize {
        self.files.values().map(Vec::len).sum()
    }
}

impl Parts for Uploaded {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        self.files.get(name).cloned().ok_or_else(|| {
            if self.files.is_empty() {
                format!("{name}: no file by that name, and nothing has been uploaded")
            } else {
                format!(
                    "{name}: no file by that name; uploaded are {}",
                    self.names().join(", ")
                )
            }
        })
    }
}

/// The one material name this format reserves: a box or a part of **nothing**.
///
/// Not a substance with a very low conductivity, which is what a scene had to write before there
/// was a void at all — and which still conducts, still stores heat and still sets a stability
/// limit. Measured, on three identical bars differing only in one cell: the far end warms 50 K
/// through copper, still warms through the catalogue's poorest insulator, and moves only by what
/// radiation carries across nothing.
pub const VOID: &str = "void";

/// The surfaces a `light` may name as its `finish`. One so far.
pub const FINISHES: [&str; 1] = ["aluminium"];

/// The fluids a `channel` may name rather than state its density and viscosity outright.
pub const FLUIDS: [&str; 2] = ["water", "air"];

/// The media a `cavity` may name rather than state its permittivity, permeability and
/// conductivity outright.
pub const MEDIA: [&str; 1] = ["vacuum"];

/// The materials a scene may name without declaring them: [`Substance::CATALOGUE`] and then
/// [`LIBRARY`], verbatim and in that order.
///
/// Built from the two rather than written out. It used to be a hand-written copy — eight names beside
/// the catalogue's nine, which is why `water` could not be named in any of eleven releases. A format's
/// spelling of a material belongs beside the material.
pub const MATERIALS: [&str; Substance::CATALOGUE.len() + LIBRARY.len()] = {
    let mut out = [""; Substance::CATALOGUE.len() + LIBRARY.len()];
    let mut i = 0;
    while i < Substance::CATALOGUE.len() {
        out[i] = Substance::CATALOGUE[i];
        i += 1;
    }
    while i < out.len() {
        out[i] = LIBRARY[i - Substance::CATALOGUE.len()];
        i += 1;
    }
    out
};

/// The substances a scene can resolve a name to: the catalogue, plus whatever the scene declared.
///
/// # Why this is a type and not a function
///
/// It records what it was asked for. A declaration nothing asks for is [refused](Palette::unused),
/// and "asked for" has exactly one honest definition: it went through [`Palette::get`]. The
/// alternative is a second list of the places a material name can appear in this format, which would
/// be a list that agrees with the builder until somebody adds a field — the defect [`MATERIALS`] was
/// just cured of, reintroduced one level up.
pub struct Palette {
    declared: BTreeMap<String, Substance>,
    asked: std::collections::BTreeSet<String>,
}

impl Palette {
    /// Validate a scene's declarations and prepare to resolve names against them.
    ///
    /// Three refusals here, and each is a wrong answer this format would otherwise produce:
    ///
    /// - **An impossible substance.** [`Substance::check`], with the declared name as the site. A
    ///   negative conductivity or a zero density reaches a sweep as `NaN` and poisons a field with
    ///   nothing saying which number it came from.
    /// - **A name that shadows the catalogue.** Two files that both say `"copper"` have to mean the
    ///   same copper, or a run's material is a property of the file it was launched from and no
    ///   comparison between two runs means anything.
    /// - **A declaration nothing names.** See [`Palette::unused`] — this is the one that is not
    ///   obvious and it is the important one.
    pub fn new(declared: &BTreeMap<String, Substance>) -> Result<Palette, String> {
        Palette::with_composites(declared, &BTreeMap::new())
    }

    /// The same, plus the composites the scene declared.
    ///
    /// Two passes, and the order is the whole design: substances first, because a composite's parts are
    /// resolved against them, and composites second. A composite may not name another composite — see
    /// [`CompositePart::material`] — which is what keeps this two passes rather than a dependency graph.
    ///
    /// A part that resolves to a catalogue entry or a declared substance counts as **used**, so a
    /// substance declared only to be mixed is not reported as dead weight. That is the interaction between
    /// this and [`Palette::unused`] that a first draft got wrong: declaring a wax purely to put it in a
    /// composite was refused as unused, which is the opposite of the rule's purpose.
    pub fn with_composites(
        declared: &BTreeMap<String, Substance>,
        composites: &BTreeMap<String, CompositeSpec>,
    ) -> Result<Palette, String> {
        for (key, substance) in declared {
            if key.is_empty() {
                return Err("materials: a declared material needs a name".to_string());
            }
            if key == VOID {
                return Err(format!(
                    "materials.{key}: {VOID:?} is this format's word for **nothing** and a scene \
                     may not redefine it as a substance — a region or a part naming it would \
                     then be solid in one file and empty in another"
                ));
            }
            if Substance::from_name(key).is_some() {
                return Err(format!(
                    "materials.{key}: {key:?} is already a catalogue material and a scene may not \
                     redefine it — two files saying {key:?} have to mean the same substance, or no \
                     comparison between two runs means anything. Pick another name",
                ));
            }
            if from_library(key).is_some() {
                return Err(format!(
                    "materials.{key}: {key:?} is already a library material and a scene may not \
                     redefine it — two files saying {key:?} have to mean the same substance, so a \
                     scene names it and declares nothing, and one that means a different {key} picks \
                     another name",
                ));
            }
            substance
                .check()
                .map_err(|e| format!("materials.{key}: {e}"))?;
        }
        let mut palette = Palette {
            declared: declared.clone(),
            asked: std::collections::BTreeSet::new(),
        };

        for (key, spec) in composites {
            if key.is_empty() {
                return Err("composites: a declared composite needs a name".to_string());
            }
            if Substance::from_name(key).is_some() {
                return Err(format!(
                    "composites.{key}: {key:?} is already a catalogue material and a scene may not \
                     redefine it"
                ));
            }
            if from_library(key).is_some() {
                return Err(format!(
                    "composites.{key}: {key:?} is already a library material and a scene may not \
                     redefine it"
                ));
            }
            if declared.contains_key(key) {
                return Err(format!(
                    "composites.{key}: {key:?} is also declared as a material, and one name cannot mean \
                     two things"
                ));
            }
            if composites.contains_key(key)
                && spec
                    .parts
                    .iter()
                    .any(|p| composites.contains_key(&p.material))
            {
                return Err(format!(
                    "composites.{key}: a part names another composite, which this format does not \
                     support — flatten it and list every part's fraction of the whole. See the docs on \
                     `CompositePart::material` for why nesting is not just an ordering problem"
                ));
            }
            let mut parts = Vec::with_capacity(spec.parts.len());
            for (n, part) in spec.parts.iter().enumerate() {
                let site = format!("composites.{key}.parts[{n}]");
                let substance = palette.get(&site, &part.material)?;
                parts.push((substance, part.volume_fraction));
            }
            let mix = Mix::of(&parts).map_err(|e| format!("composites.{key}: {e}"))?;
            let conductivity = ThermalConductivity::w_per_m_k(spec.conductivity_w_per_m_k);
            let substance = mix
                .as_substance(key, conductivity, spec.emissivity)
                .map_err(|e| {
                    // The refusal `Mix` gives names the outer bounds. A scene has nowhere else to learn
                    // the tighter pair, and that is usually the number somebody wants, so it is added
                    // here rather than left for them to compute.
                    match mix.hashin_shtrikman() {
                        Some((lo, hi)) => format!(
                            "composites.{e}. For an isotropic microstructure the Hashin–Shtrikman pair \
                             is {} to {} W/m/K, which is the narrower range and usually the one to \
                             choose inside",
                            lo.to_si(),
                            hi.to_si()
                        ),
                        None => format!("composites.{e}"),
                    }
                })?;
            palette.declared.insert(key.clone(), substance);
        }
        // The parts asked for above stay recorded, which is what makes a substance mixed into a composite
        // count as used. The composites themselves are *inserted* rather than asked for, so each is still
        // subject to the unused check until a domain names it — the behaviour wanted, and it falls out of
        // the distinction between `get` and `declared` rather than needing a rule.
        //
        // A first draft cleared this set here, reasoning that naming a part is not using the composite.
        // True and irrelevant: it also erased the parts, so a wax declared purely to be mixed was refused
        // as dead weight — the rule firing on the case it exists to protect. Three tests failed on one line.
        Ok(palette)
    }

    /// Resolve the name a scene wrote, recording that it was asked for.
    ///
    /// The catalogue first, then the [library], then the declarations — an order that
    /// cannot matter, because [`Palette::new`] has already refused any declaration that could collide,
    /// and a test holds the library's names apart from the catalogue's.
    ///
    /// The error lists every name that would have worked, because a caller who guessed wrong has no
    /// other way to find out: this is a JSON file with no completion and no type checker behind it.
    pub fn get(&mut self, site: &str, material: &str) -> Result<Substance, String> {
        self.asked.insert(material.to_string());
        if let Some(s) = Substance::from_name(material) {
            return Ok(s);
        }
        if let Some(s) = from_library(material) {
            return Ok(s);
        }
        if let Some(s) = self.declared.get(material) {
            return Ok(s.clone());
        }
        let mut known: Vec<String> = MATERIALS.iter().map(|m| format!("{m:?}")).collect();
        known.extend(self.declared.keys().map(|k| format!("{k:?} (declared)")));
        Err(format!(
            "{site}: unknown material {material:?}; known materials are {}",
            known.join(", ")
        ))
    }

    /// Every declared name that no domain asked for.
    ///
    /// # Why this is an error and not a warning
    ///
    /// Because `material` on a block is **optional and defaults to aluminium**. A scene that declares
    /// a substance and then does not name it — a field left off, a name misspelled at the *use* site
    /// where the declaration is spelled right — runs as a block of aluminium. It runs, it audits, it
    /// renders, and it answers a question about the wrong material with nothing anywhere saying so.
    ///
    /// That is the same failure a region selecting no cells has, one level up, and it gets the same
    /// treatment for the same reason. The cost of being wrong about this is a line deleted from a
    /// file; the cost of the other way is a number somebody believes.
    pub fn unused(&self) -> Vec<&str> {
        self.declared
            .keys()
            .filter(|k| !self.asked.contains(*k))
            .map(|k| k.as_str())
            .collect()
    }
}

/// One body in a [`DomainSpec::Network`].
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkNode {
    /// What the links call it. Unique within the network.
    pub name: String,
    /// One of [`MATERIALS`]. Mixing them is the point: a motor is not a billet of its main metal.
    pub material: String,
    /// Volume of this body.
    pub volume_cm3: f64,
    /// Conduction path length within the body, for its Biot number.
    pub thickness_mm: f64,
    /// Starting temperature.
    pub initial_c: f64,
    /// If absent, the body is interior: it conducts to its neighbours and loses to nothing.
    #[serde(default)]
    pub loses_to: Option<NetworkAmbient>,
}

/// Still air a node loses heat to.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkAmbient {
    /// Air temperature.
    pub ambient_c: f64,
    /// Surface area exposed to it.
    pub area_cm2: f64,
}

/// A conductance between two nodes of a [`DomainSpec::Network`].
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkLink {
    /// Name of one node.
    pub from: String,
    /// Name of the other. Order does not matter; a conductance is symmetric.
    pub to: String,
    /// The conductance, in watts per kelvin. Repeats between the same pair add, as parallel
    /// paths do.
    pub w_per_k: f64,
}

/// How a room's field is set up before the clock starts.
///
/// A mode is the case with a closed form to check against, so it is what the tests use. A
/// pulse is the case worth looking at: it has no standing shape, so it travels, reflects off
/// the walls and interferes with itself, which is what a room actually does to a sound.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "as", rename_all = "kebab-case", deny_unknown_fields)]
pub enum Release {
    /// One standing mode, exactly. `cos(nx πx/Lx) cos(ny πy/Ly)`.
    Mode {
        /// Half-wavelengths across the width.
        nx: u32,
        /// Half-wavelengths up the height.
        ny: u32,
        /// Peak pressure, in pascals.
        amplitude_pa: f64,
    },
    /// A Gaussian bump, at rest.
    ///
    /// Released from rest it splits into outgoing waves in every direction, each carrying
    /// half the amplitude — worth knowing before reading a height off one of them.
    Pulse {
        /// Where, across.
        x_m: f64,
        /// Where, up.
        y_m: f64,
        /// Gaussian radius, in metres.
        radius_m: f64,
        /// Peak pressure, in pascals.
        amplitude_pa: f64,
    },
}

impl Default for Release {
    fn default() -> Release {
        Release::Mode {
            nx: 1,
            ny: 1,
            amplitude_pa: 1.0,
        }
    }
}

/// A boundary a bar offers for something else to publish onto.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Boundary {
    /// Both sides have to use the same name.
    pub name: String,
    /// Area of one face.
    pub face_area_mm2: f64,
}

impl DomainSpec {
    /// Where this domain asks to run. `Cpu` for every kind that has no device port.
    pub fn device(&self) -> Device {
        match self {
            DomainSpec::Block { device, .. } => *device,
            _ => Device::Cpu,
        }
    }

    /// The name this domain will answer to.
    pub fn name(&self) -> &str {
        match self {
            DomainSpec::Room { name, .. }
            | DomainSpec::Bar { name, .. }
            | DomainSpec::Block { name, .. }
            | DomainSpec::Structure { name, .. }
            | DomainSpec::Channel { name, .. }
            | DomainSpec::Cavity { name, .. }
            | DomainSpec::Well { name, .. }
            | DomainSpec::Hall { name, .. }
            | DomainSpec::Conductor { name, .. }
            | DomainSpec::Puck { name, .. }
            | DomainSpec::Heater { name, .. }
            | DomainSpec::Beam { name, .. }
            | DomainSpec::Orbit { name, .. }
            | DomainSpec::Bounce { name, .. }
            | DomainSpec::Balls { name, .. }
            | DomainSpec::Clumps { name, .. }
            | DomainSpec::Atoms { name, .. }
            | DomainSpec::Protein { name, .. }
            | DomainSpec::Molecule { name, .. }
            | DomainSpec::Compartments { name, .. }
            | DomainSpec::Lump { name, .. }
            | DomainSpec::Network { name, .. }
            | DomainSpec::Winding { name, .. }
            | DomainSpec::Light { name, .. } => name,
        }
    }

    /// Refuse a source's power or its budget where no element can have it: not a number, without
    /// limit, or below zero.
    ///
    /// A heater, a beam and a lamp each clamp both to zero, and a winding its reserve, so a
    /// scene's `-5` watts ran as an element of nothing with its tank untouched, and a stage
    /// turning a heater to `-3` turned it off for the rest of the run; nothing said so, and a full
    /// tank at the end was the only sign.
    /// A source takes nothing out — a sink is a block's `dissipation` below zero — and a budget
    /// without limit leaves the audit nothing to close.
    fn supply_fault(name: &str, field: &str, value: f64, what: &str) -> Result<(), String> {
        if value.is_finite() && value >= 0.0 {
            return Ok(());
        }
        let why = if field == "watts" {
            "a source takes nothing out, which a block's dissipation below zero does"
        } else {
            "a tank below zero spends nothing, and one without limit leaves the audit nothing \
             to close"
        };
        Err(format!(
            "{name}: {field} is {value}, and {what} must be finite and zero or more — {why}"
        ))
    }

    /// Construct the domain this describes.
    ///
    /// Returns a box, which is what a builder chosen at run time can produce, and
    /// `Simulation::with_boxed` takes one. The names go straight through: they are `String`s
    /// out of a file and the constructors take `impl Into<String>`, so nothing is leaked and
    /// nothing is pretending to be `'static`.
    ///
    /// Fallible, and it has to be. An unrecognised `finish` used to return a lamp of zero watts
    /// with the mistake written into its *name* — which nothing printed, because a lamp has no
    /// panel. Worse, the early return skipped `with_reserve`, so the reserve stayed infinite,
    /// so `Light::ledger` reported nothing, so the audit had nothing to compare: the scene ran
    /// green at `conservation_tolerance(0.0)`, the strictest setting expressible, with the lamp
    /// doing nothing at all. One character — `aluminium` against `aluminum` — turned off the
    /// check this library exists for.
    ///
    /// Takes the [`Palette`] by mutable reference because resolving a material name is what *records*
    /// that the name was used, and a declared substance nobody used is refused. See
    /// [`Palette::unused`].
    ///
    /// Takes the scene's [`EnvironmentSpec`] because the stage is stated once and consumed
    /// here, where the domains are constructed — `None` is a scene written before the stage
    /// could be stated, and means each domain's own assumption.
    pub fn build(
        &self,
        palette: &mut Palette,
        environment: Option<&EnvironmentSpec>,
        files: &dyn Parts,
        log: &mut BuildLog,
    ) -> Result<Box<dyn Domain>, String> {
        let domain: Box<dyn Domain> = match self {
            DomainSpec::Room {
                name,
                width_m,
                height_m,
                cells_across,
                release,
            } => {
                let room = AcousticRoom::of_air(
                    name.clone(),
                    Length::m(*width_m),
                    Length::m(*height_m),
                    *cells_across,
                );
                Box::new(match release {
                    Release::Mode {
                        nx,
                        ny,
                        amplitude_pa,
                    } => room.released_in_mode(*nx, *ny, Pressure::from_si(*amplitude_pa)),
                    Release::Pulse {
                        x_m,
                        y_m,
                        radius_m,
                        amplitude_pa,
                    } => {
                        let (cx, cy, r, a) = (*x_m, *y_m, radius_m.max(1e-9), *amplitude_pa);
                        room.released_from(move |x, y| {
                            let (dx, dy) = (x.to_si() - cx, y.to_si() - cy);
                            Pressure::from_si(a * (-(dx * dx + dy * dy) / (r * r)).exp())
                        })
                    }
                })
            }
            DomainSpec::Heater {
                name,
                watts,
                reserve_j,
            } => {
                DomainSpec::supply_fault(name, "watts", *watts, "a heater's power")?;
                DomainSpec::supply_fault(name, "reserve_j", *reserve_j, "the joules it spends")?;
                Box::new(Heater::new(name.clone(), *watts, *reserve_j))
            }
            DomainSpec::Compartments {
                name,
                volumes,
                links,
                perfusions,
                boluses,
                infusions,
                depots,
                oral,
            } => {
                if volumes.is_empty() {
                    return Err(format!(
                        "{name}: a model with no compartments holds nothing"
                    ));
                }
                // Litres and litres per hour in the file; SI in the library.
                let litre = 1e-3;
                let per_hour = litre / 3600.0;
                let mut model = CompartmentModel::new(name.clone());
                let mut handles: Vec<(String, Compartment)> = Vec::new();
                for c in volumes {
                    // Not `!(x > 0.0)`: clippy refuses a negated comparison on a partially
                    // ordered type, and NaN deserves to be written down rather than ride along
                    // inside a negation.
                    if c.volume_l.is_nan() || c.volume_l <= 0.0 {
                        return Err(format!(
                            "{name}: {} has a volume of {} L, which is not a volume",
                            c.label, c.volume_l
                        ));
                    }
                    if handles.iter().any(|(l, _)| *l == c.label) {
                        return Err(format!("{name}: two compartments are called {}", c.label));
                    }
                    let handle = model.eliminating(
                        c.label.clone(),
                        Volume::from_si(c.volume_l * litre),
                        Clearance::from_si(c.clearance_l_per_h * per_hour),
                    );
                    handles.push((c.label.clone(), handle));
                }
                // A model where nothing eliminates never empties, so its terminal phase is a
                // horizontal line and every half-life it reports is infinite.
                if volumes.iter().all(|c| c.clearance_l_per_h <= 0.0) {
                    return Err(format!(
                        "{name}: no compartment eliminates, so the dose never leaves and there is \
                         no terminal phase to measure"
                    ));
                }
                let find = |label: &str| -> Result<Compartment, String> {
                    handles
                        .iter()
                        .find(|(l, _)| l == label)
                        .map(|(_, h)| *h)
                        .ok_or_else(|| {
                            format!(
                                "{name}: no compartment called {label:?}; it has {}",
                                handles
                                    .iter()
                                    .map(|(l, _)| format!("{l:?}"))
                                    .collect::<Vec<_>>()
                                    .join(", ")
                            )
                        })
                };
                for l in links {
                    let (a, b) = (find(&l.between[0])?, find(&l.between[1])?);
                    model
                        .link(a, b, Clearance::from_si(l.clearance_l_per_h * per_hour))
                        .map_err(|e| format!("{name}: {e}"))?;
                }
                for d in boluses {
                    model
                        .bolus(find(&d.into)?, Mass::from_si(d.dose_mg * 1e-6))
                        .map_err(|e| format!("{name}: {e}"))?;
                }
                for i in infusions {
                    model
                        .infuse(
                            find(&i.into)?,
                            Mass::from_si(i.dose_mg * 1e-6),
                            Time::from_si(i.from_h * 3600.0),
                            Time::from_si(i.to_h * 3600.0),
                        )
                        .map_err(|e| format!("{name}: {e}"))?;
                }
                // Every refusal below names the field it came from and the file's own numbers,
                // because the library's message carries the value in SI — a blood flow of
                // 90 L/h arrives there as 2.5e-5 m³/s, which nobody wrote.
                for (k, p) in perfusions.iter().enumerate() {
                    let blood =
                        find(&p.blood).map_err(|e| format!("{e}, in perfusions[{k}].blood"))?;
                    let tissue =
                        find(&p.tissue).map_err(|e| format!("{e}, in perfusions[{k}].tissue"))?;
                    model
                        .perfuse(
                            blood,
                            tissue,
                            Clearance::from_si(p.flow_l_per_h * per_hour),
                            p.partition,
                        )
                        .map_err(|e| {
                            format!(
                                "{name}: perfusions[{k}], {:?} from {:?} at flow_l_per_h {} and \
                                 partition {}: {e}",
                                p.tissue, p.blood, p.flow_l_per_h, p.partition
                            )
                        })?;
                }
                let mut routes: Vec<(String, Depot)> = Vec::new();
                for (k, d) in depots.iter().enumerate() {
                    if routes.iter().any(|(l, _)| *l == d.label) {
                        return Err(format!(
                            "{name}: depots[{k}]: two depots are called {:?}",
                            d.label
                        ));
                    }
                    let handle = model
                        .depot(
                            d.label.clone(),
                            find(&d.into).map_err(|e| format!("{e}, in depots[{k}].into"))?,
                            Frequency::from_si(d.absorption_per_h / 3600.0),
                            d.bioavailability,
                            Time::from_si(d.lag_h * 3600.0),
                        )
                        .map_err(|e| {
                            format!(
                                "{name}: depots[{k}] {:?} at absorption_per_h {}, \
                                 bioavailability {} and lag_h {}: {e}",
                                d.label, d.absorption_per_h, d.bioavailability, d.lag_h
                            )
                        })?;
                    routes.push((d.label.clone(), handle));
                }
                for (k, o) in oral.iter().enumerate() {
                    let Some((_, depot)) = routes.iter().find(|(l, _)| *l == o.depot) else {
                        return Err(format!(
                            "{name}: oral[{k}]: no depot called {:?}; it has {}",
                            o.depot,
                            if routes.is_empty() {
                                "none, and an oral dose needs one in `depots`".to_string()
                            } else {
                                routes
                                    .iter()
                                    .map(|(l, _)| format!("{l:?}"))
                                    .collect::<Vec<_>>()
                                    .join(", ")
                            }
                        ));
                    };
                    model
                        .oral(
                            *depot,
                            Mass::from_si(o.dose_mg * 1e-6),
                            Time::from_si(o.at_h * 3600.0),
                        )
                        .map_err(|e| {
                            format!(
                                "{name}: oral[{k}] through {:?}, dose_mg {} at_h {}: {e}",
                                o.depot, o.dose_mg, o.at_h
                            )
                        })?;
                }
                // **A depot no dose goes through is refused**, for the reason an unused `materials`
                // entry is: it runs, audits and draws exactly as though it were not there, and the
                // file reads as though the drug were taken by mouth.
                if let Some((label, _)) = routes
                    .iter()
                    .find(|(l, _)| !oral.iter().any(|o| o.depot == *l))
                {
                    return Err(format!(
                        "{name}: the depot {label:?} has no dose in `oral`, so nothing is ever \
                         absorbed through it"
                    ));
                }
                // An oral dose is administered: a scene dosed only by mouth is not a scene that
                // says nothing, and its milligrams belong in the note's sum.
                if boluses.is_empty() && infusions.is_empty() && oral.is_empty() {
                    return Err(format!(
                        "{name}: nothing was administered, so every concentration stays zero and \
                         the run says nothing"
                    ));
                }
                // From `+0.0`: `sum` starts at `-0.0`, and a scene with perfusions and no tablet
                // would have printed `-0.0 mg of it by mouth`.
                let by_mouth = oral.iter().fold(0.0, |a, o| a + o.dose_mg);
                let given = boluses.iter().map(|d| d.dose_mg).sum::<f64>()
                    + infusions.iter().map(|i| i.dose_mg).sum::<f64>()
                    + by_mouth;
                // The note keeps its old words when there is nothing new to say, so a scene
                // written before perfusions and depots prints what it printed.
                if perfusions.is_empty() && depots.is_empty() {
                    log.notes.push(format!(
                        "{name}: {} compartments, {} link(s), {given:.1} mg administered",
                        volumes.len(),
                        links.len(),
                    ));
                } else {
                    log.notes.push(format!(
                        "{name}: {} compartments, {} link(s), {} perfusion(s), {} depot(s), \
                         {given:.1} mg administered, {:.1} mg of it by mouth",
                        volumes.len(),
                        links.len(),
                        perfusions.len(),
                        depots.len(),
                        by_mouth
                    ));
                }
                Box::new(model)
            }
            DomainSpec::Molecule { name, ccd } => {
                let bytes = files.bytes(ccd).map_err(|e| format!("{name}: {e}"))?;
                let text = String::from_utf8(bytes).map_err(|_| {
                    format!("{name}: {ccd} is not text, so it is not a dictionary entry")
                })?;
                let component = pantometry::forcefield::Component::from_ccd(&text)
                    .map_err(|e| format!("{name}: {ccd}: {e}"))?;
                let molecule = pantometry::forcefield::Molecule::new(name.clone(), component);
                // **Refused here rather than run.** `Molecule::new` never fails: a molecule the
                // force field cannot describe is still read and drawn, its energy readings are
                // NaN and it never moves. That is the right answer for a library caller who asked
                // for the molecule; for a scene that asked for a *relaxation* it is a run that
                // does nothing and says so only in a NaN, which is the failure this format
                // refuses everywhere else.
                if let Err(why) = molecule.force_field() {
                    return Err(format!("{name}: {ccd}: {why}"));
                }
                let c = molecule.component();
                log.notes.push(format!(
                    "{name}: {} ({} atoms, {} bonds), typed for UFF",
                    c.id(),
                    c.atoms().len(),
                    c.bonds().len()
                ));
                Box::new(molecule)
            }
            DomainSpec::Protein {
                name,
                pdb,
                chain,
                cutoff_a,
                stiffness_n_per_m,
                temperature_c,
                mass_da,
                seed,
            } => {
                let bytes = files.bytes(pdb).map_err(|e| format!("{name}: {e}"))?;
                let text = String::from_utf8(bytes)
                    .map_err(|_| format!("{name}: {pdb} is not text, so it is not a PDB file"))?;
                let whole = pantometry::protein::Structure::from_pdb(&text)
                    .map_err(|e| format!("{name}: {pdb}: {e}"))?;
                // A chain that is named and absent is a typo with a structure behind it: taking
                // the whole file instead would build the dimer the scene asked not to have.
                let structure = match chain {
                    Some(id) => whole.chain(*id).ok_or_else(|| {
                        format!(
                            "{name}: {pdb} has no chain {id:?}; it has {}",
                            chains_of(&whole)
                        )
                    })?,
                    None => whole,
                };
                for (what, value) in [
                    ("cutoff_a", *cutoff_a),
                    ("stiffness_n_per_m", *stiffness_n_per_m),
                    ("mass_da", *mass_da),
                ] {
                    // Not `!(value > 0.0)`: clippy refuses a negated comparison on a partially
                    // ordered type, and it is right that the NaN case should be written down
                    // rather than ride along inside a negation.
                    if value.is_nan() || value <= 0.0 {
                        return Err(format!(
                            "{name}: {what} is {value}, which is not a length, a \
                                            stiffness or a mass"
                        ));
                    }
                }
                let network = pantometry::protein::Network::new(
                    &structure,
                    Length::from_si(cutoff_a * 1e-10),
                    Stiffness::from_si(*stiffness_n_per_m),
                );
                // Below its percolation cutoff the network is several molecules, each free to
                // drift away from the others, and `Protein::new` panics rather than returning
                // that as a soft mode. A scene is data somebody wrote, so this has to be an
                // error the format reports and not a panic the CLI dies of.
                let pieces = network.components();
                if pieces != 1 {
                    return Err(format!(
                        "{name}: at a {cutoff_a} A cutoff this structure is {pieces} separate \
                         networks, each with six rigid-body modes of its own, so the softest \
                         motion would be one of them drifting away rather than the protein \
                         moving. Raise `cutoff_a`"
                    ));
                }
                log.notes.push(format!(
                    "{name}: {} residues, {} springs at {cutoff_a} A",
                    structure.len(),
                    network.springs()
                ));
                // **With the residues**, so the run says which body is which and where the
                // chain breaks. Without it a protein reaches a file as anonymous points and
                // nothing in it can be matched against the entry it was read from.
                Box::new(
                    pantometry::protein::Protein::new(
                        name.clone(),
                        &network,
                        Temperature::from_si(temperature_c + 273.15),
                        Mass::from_si(mass_da * 1.660_539_068_92e-27),
                        *seed,
                    )
                    .with_residues(&structure),
                )
            }
            DomainSpec::Beam {
                name,
                onto,
                faces,
                face_area_mm2,
                watts,
                reserve_j,
                waist_fraction,
            } => {
                DomainSpec::supply_fault(name, "watts", *watts, "a beam's power")?;
                DomainSpec::supply_fault(name, "reserve_j", *reserve_j, "the joules it spends")?;
                // `Beam` holds its waist to 1e-6 and above, `NaN` with it, so a waist no beam has
                // ran as a beam that narrow: on 61 faces all of it landed on the middle one, and on
                // 60, where no face's centre is the beam's, the profile was nothing at every centre
                // and the kernel spread it evenly over all of them. `-0.08`, `0.08`'s Gaussian
                // with a sign on it, ran as a beam 80,000 times narrower.
                if waist_fraction.is_nan() || *waist_fraction <= 0.0 {
                    return Err(format!(
                        "{name}: waist_fraction is {waist_fraction}, and a beam's waist must be a \
                         number above zero — the distance from its centre, as a fraction of the \
                         boundary, at which it falls to 1/e², which no beam has at zero or below"
                    ));
                }
                Box::new(Beam::new(
                    name.clone(),
                    Interface::uniform(onto.clone(), *faces, Area::from_si(face_area_mm2 * 1e-6)),
                    *watts,
                    *reserve_j,
                    *waist_fraction,
                ))
            }
            DomainSpec::Orbit {
                name,
                central_kg,
                radii_m,
                inclinations_deg,
                satellite_kg,
            } => {
                // Refused, not ignored: these bodies fall only toward each other, and the
                // domain has no way to consume a uniform field. Building it anyway would run
                // a different experiment than the file states — in free fall while the file
                // says Earth — which is the failure this format exists to make impossible.
                if let Some(env) = environment {
                    if env.gravity_m_per_s2 != 0.0 {
                        return Err(format!(
                            "{name}: an orbit cannot stand in the stated uniform gravity of \
                             {} m/s^2 — its bodies fall only toward each other. State \
                             \"gravity_m_per_s2\": 0.0 for a free-fall stage, or remove the \
                             environment and let each domain keep its own assumption",
                            env.gravity_m_per_s2
                        ));
                    }
                }
                let mut bodies = vec![Body::new(
                    Mass::kg(*central_kg),
                    LengthVec::m(0.0, 0.0, 0.0),
                    VelocityVec::ZERO,
                )];
                for (k, r) in radii_m.iter().enumerate() {
                    // Evenly spaced in angle, and each at the circular speed the library
                    // computes for its radius — so an ellipse in the picture is the
                    // integrator's opinion and not the initial condition's.
                    let a = k as f64 * std::f64::consts::TAU / radii_m.len().max(1) as f64;
                    let v = NBody::circular_speed(Mass::kg(*central_kg), Length::m(*r)).to_si();
                    // Tilt the orbit by rotating both position and velocity about the x axis,
                    // which keeps the speed exactly circular — inclining the position alone
                    // would put the body on an ellipse and call it an integrator error.
                    let inc = inclinations_deg.get(k).copied().unwrap_or(0.0).to_radians();
                    let (si, ci) = (inc.sin(), inc.cos());
                    let (px, py) = (r * a.cos(), r * a.sin());
                    let (vx, vy) = (-v * a.sin(), v * a.cos());
                    bodies.push(Body::new(
                        Mass::kg(*satellite_kg),
                        LengthVec::m(px, py * ci, py * si),
                        VelocityVec::from_si(glam::DVec3::new(vx, vy * ci, vy * si)),
                    ));
                }
                Box::new(NBody::new(name.clone(), &bodies))
            }
            DomainSpec::Bounce {
                name,
                drop_m,
                mass_kg,
                stiffness,
                damping,
            } => {
                // The stage's gravity when one is stated, the old hardcoded assumption when
                // not — which keeps every scene written before the stage existed meaning
                // exactly what it meant. Zero is a legitimate stage: a drop tower's ball
                // floats on its dashpot.
                let g = environment.map_or(G0.to_si(), |e| e.gravity_m_per_s2);
                Box::new(ContactSystem::new(
                    name.clone(),
                    &[Body::new(
                        Mass::kg(*mass_kg),
                        LengthVec::m(0.0, 0.0, *drop_m),
                        VelocityVec::ZERO,
                    )],
                    AccelerationVec::from_si(-glam::DVec3::Z * g),
                    Ground::floor(),
                    Stiffness::from_si(*stiffness),
                    Damping::from_si(*damping),
                ))
            }
            DomainSpec::Balls {
                name,
                radius_mm,
                mass_kg,
                balls,
                restitution,
                friction,
                rolling_resistance_mm,
                spinning_resistance_mm,
                walls,
                contact_step_ms,
            } => {
                if balls.is_empty() {
                    return Err(format!(
                        "{name}: `balls` is empty, so there is nothing to move"
                    ));
                }
                let g = environment.map_or(G0.to_si(), |e| e.gravity_m_per_s2);
                let set = balls
                    .iter()
                    .enumerate()
                    .map(|(i, b)| b.build(name, i, *radius_mm, *mass_kg))
                    .collect::<Result<Vec<_>, _>>()?;
                // The fields and not `Surface::new`, which clamps: 1.2 has to be refused by the
                // domain and not run as 1.
                let mut system = HardSpheres::new(
                    name.clone(),
                    &set,
                    AccelerationVec::from_si(-glam::DVec3::Z * g),
                    Bounciness {
                        restitution: *restitution,
                        friction: *friction,
                    },
                );
                for (w, wall) in walls.iter().enumerate() {
                    system = system.with_wall(wall.build(name, w, None)?);
                }
                if let Some(mm) = rolling_resistance_mm {
                    system = system.with_rolling_resistance(Length::mm(*mm));
                }
                if let Some(mm) = spinning_resistance_mm {
                    system = system.with_spinning_resistance(Length::mm(*mm));
                }
                if let Some(ms) = contact_step_ms {
                    system = system.with_contact_step(Time::from_si(ms * 1e-3));
                }
                // The domain would refuse its first step with these words. Here nothing has run.
                if let Some(why) = system.refusal() {
                    return Err(why.to_string());
                }
                Box::new(system)
            }
            DomainSpec::Clumps {
                name,
                radius_mm,
                mass_kg,
                clumps,
                restitution,
                friction,
                rolling_resistance_mm,
                spinning_resistance_mm,
                walls,
                contact_step_ms,
                contact_stiffness_n_per_m,
                contact_modulus_gpa,
                youngs_modulus_gpa,
                poisson_ratio,
                yield_strength_mpa,
            } => {
                if clumps.is_empty() {
                    return Err(format!(
                        "{name}: `clumps` is empty, so there is nothing to move"
                    ));
                }
                let all = made_of(
                    || name.clone(),
                    *youngs_modulus_gpa,
                    *poisson_ratio,
                    *yield_strength_mpa,
                )?;
                let g = environment.map_or(G0.to_si(), |e| e.gravity_m_per_s2);
                let set = clumps
                    .iter()
                    .enumerate()
                    .map(|(i, c)| c.build(name, i, *radius_mm, *mass_kg, all))
                    .collect::<Result<Vec<_>, _>>()?;
                // As `Balls`: the fields and not `Surface::new`, which clamps.
                let mut system = Clumps::new(
                    name.clone(),
                    &set,
                    AccelerationVec::from_si(-glam::DVec3::Z * g),
                    Bounciness {
                        restitution: *restitution,
                        friction: *friction,
                    },
                    Time::from_si(contact_step_ms * 1e-3),
                );
                for (w, wall) in walls.iter().enumerate() {
                    system = system.with_wall(wall.build(name, w, all)?);
                }
                if let Some(mm) = rolling_resistance_mm {
                    system = system.with_rolling_resistance(Length::mm(*mm));
                }
                if let Some(mm) = spinning_resistance_mm {
                    system = system.with_spinning_resistance(Length::mm(*mm));
                }
                if let Some(k) = contact_stiffness_n_per_m {
                    system = system.with_contact_stiffness(Stiffness::from_si(*k));
                }
                if let Some(modulus) = contact_modulus_gpa {
                    system = system.with_contact_modulus(Pressure::from_si(modulus * 1e9));
                }
                if let Some(why) = system.refusal() {
                    return Err(why.to_string());
                }
                Box::new(system)
            }
            DomainSpec::Atoms {
                name,
                cells,
                density,
                temperature,
                thermostat_t,
                substance,
                seed,
            } => {
                // **A named gas settles every unit; no name leaves them reduced.** `reduced()` is
                // `sigma = epsilon = m = 1`, which is right for a paper's state point and writes a
                // number of sigma into a field whose unit is the metre.
                let gas = match substance {
                    Some(want) => {
                        Some(pantometry_molecular::Substance::named(want).ok_or_else(|| {
                            format!(
                                "{name}: no substance called {want:?}; this potential describes \
                                 {}",
                                pantometry_molecular::substance::NAMES.join(", ")
                            )
                        })?)
                    }
                    None => None,
                };
                let (lj, mass) = match gas {
                    Some(g) => (
                        LennardJones {
                            epsilon: g.epsilon(),
                            sigma: g.sigma,
                            // The same 2.5 sigma the reduced one uses, in metres.
                            cutoff: 2.5 * g.sigma,
                        },
                        Mass::from_si(g.mass),
                    ),
                    None => (LennardJones::reduced(), pantometry_molecular::unit_mass()),
                };
                // **The density is reduced too, and converting the potential alone is not
                // enough.** `density` in a scene is rho-star, atoms per cubic sigma; the box
                // builder takes atoms per cubic metre. Giving it 0.8442 with a real sigma put 32
                // argon atoms in a box 3.36 *metres* across and asked the cell list for four
                // billion cells a side, which is where this was caught.
                let number_density = match gas {
                    Some(g) => *density / (g.sigma * g.sigma * g.sigma),
                    None => *density,
                };
                let fluid = Fluid::lattice(name.clone(), lj, mass, *cells, number_density)
                    .thermalised(
                        pantometry_molecular::temperature_from_reduced(*temperature, &lj),
                        *seed,
                    );
                Box::new(match thermostat_t {
                    Some(t) => fluid.with_thermostat(Thermostat::Langevin {
                        target: pantometry_molecular::temperature_from_reduced(*t, &lj),
                        damping: 2.0,
                    }),
                    None => fluid,
                })
            }
            DomainSpec::Light {
                name,
                watts,
                colour_k,
                finish,
                reserve_j,
            } => {
                DomainSpec::supply_fault(name, "watts", *watts, "a lamp's power")?;
                DomainSpec::supply_fault(name, "reserve_j", *reserve_j, "the joules it spends")?;
                let lamp = Light::new(
                    name.clone(),
                    *watts,
                    *colour_k,
                    // One surface so far, and the scene names it anyway: a field that can
                    // hold only one value today is a field that says what would change.
                    match finish.as_str() {
                        "aluminium" => light::aluminium_mirror(),
                        other => {
                            return Err(format!(
                                "{name}: unknown finish {other:?}; known finishes are \"aluminium\""
                            ))
                        }
                    },
                )
                .with_reserve(*reserve_j);
                // **A lamp of nothing by its colour**, asked of what it absorbs rather than of a
                // threshold: a blackbody at or below zero is nothing, and one below about 18.7 K
                // puts nothing in the visible range the lamp is integrated over, so `0`, `2.8`
                // (kilokelvin written as kelvin) and `-3200` heated nothing with the tank kept,
                // as a lamp of no watts does; `NaN` spent the whole tank in its first step. A lamp
                // of no watts absorbs nothing at any colour, and runs.
                let absorbed = lamp.absorbed_power().to_si();
                if !absorbed.is_finite() || (*watts > 0.0 && absorbed <= 0.0) {
                    return Err(format!(
                        "{name}: colour_k is {colour_k}, at which the lamp's {watts} W absorb as \
                         {absorbed} W — a blackbody that cold, or not a temperature, puts nothing \
                         in the visible range; colour_k is in kelvin, 3200 for tungsten"
                    ));
                }
                Box::new(lamp)
            }
            DomainSpec::Lump {
                name,
                volume_cm3,
                thickness_mm,
                initial_c,
                ambient_c,
                area_cm2,
            } => Box::new(LumpedMass::new(
                name.clone(),
                Substance::aluminium_6061(),
                Volume::from_si(volume_cm3 * 1e-6),
                Length::mm(*thickness_mm),
                Temperature::celsius(*initial_c),
                Environment::still_air(
                    Temperature::celsius(*ambient_c),
                    Area::from_si(area_cm2 * 1e-4),
                ),
            )),
            DomainSpec::Winding {
                name,
                length_m,
                cross_section_mm2,
                amps,
                at_c,
                reserve_j,
                tracks: _,
            } => {
                // `with_reserve` clamps as a heater's tank does: below zero, a winding reported
                // its I²R dissipating every frame beside nothing spent.
                DomainSpec::supply_fault(name, "reserve_j", *reserve_j, "the joules it spends")?;
                Box::new(
                    pantometry::electrical::Winding::of_copper(
                        name.clone(),
                        Length::m(*length_m),
                        cross_section_mm2 * 1e-6,
                        Temperature::celsius(*at_c),
                    )
                    .driven_at(Current::a(*amps))
                    .with_reserve(*reserve_j),
                )
            }
            DomainSpec::Network {
                name,
                nodes,
                links,
                absorbing,
            } => {
                let mut network = ThermalNetwork::new(name.clone());
                for n in nodes {
                    let substance =
                        palette.get(&format!("{name}/{}", n.name), n.material.as_str())?;
                    let volume = Volume::from_si(n.volume_cm3 * 1e-6);
                    let thickness = Length::mm(n.thickness_mm);
                    let initial = Temperature::celsius(n.initial_c);
                    match &n.loses_to {
                        Some(air) => network.node_losing_to(
                            n.name.clone(),
                            substance,
                            volume,
                            thickness,
                            initial,
                            Environment::still_air(
                                Temperature::celsius(air.ambient_c),
                                Area::from_si(air.area_cm2 * 1e-4),
                            ),
                        ),
                        None => network.node(n.name.clone(), substance, volume, thickness, initial),
                    };
                }

                // The resolver the library declines to provide, and the reason it declines: here
                // a name that is not a node is a *file* mistake, so the message can list what the
                // file did define. Inside the library the same lookup would have to fail silently
                // or invent an error vocabulary out of strings it did not choose.
                let find = |who: &str| -> Result<_, String> {
                    network.node_named(who).ok_or_else(|| {
                        let known: Vec<&str> = nodes.iter().map(|n| n.name.as_str()).collect();
                        format!(
                            "{name}: no node named {who:?}; this network defines {}",
                            known.join(", ")
                        )
                    })
                };
                let mut resolved = Vec::with_capacity(links.len());
                for l in links {
                    resolved.push((find(&l.from)?, find(&l.to)?, l.w_per_k));
                }
                let sink = find(absorbing)?;

                // Applied after resolution, so a bad name is reported before a half-built network
                // exists. `link` and `absorbing` both return `Violation`, which is not this
                // function's error type — a self-link, a negative conductance or a node from
                // another network. All three are file mistakes too, so they are worth the same
                // treatment rather than an `unwrap`.
                for (a, b, w) in resolved {
                    network
                        .link(a, b, Conductance::w_per_k(w))
                        .map_err(|e| format!("{name}: {e}"))?;
                }
                network
                    .absorbing(sink)
                    .map_err(|e| format!("{name}: {e}"))?;
                Box::new(network)
            }
            DomainSpec::Bar {
                name,
                length_mm,
                cells,
                area_mm2,
                initial_c,
                exposes,
            } => {
                let bar = Bar1D::new(
                    name.clone(),
                    Substance::aluminium_6061(),
                    *cells,
                    Length::mm(length_mm / *cells as f64),
                    Area::from_si(area_mm2 * 1e-6),
                    Temperature::celsius(*initial_c),
                );
                Box::new(match exposes {
                    Some(b) => bar.exposing(b.name.clone(), Area::from_si(b.face_area_mm2 * 1e-6)),
                    None => bar,
                })
            }
            DomainSpec::Conductor {
                name,
                cells,
                cell_mm,
                resistivity_ohm_m,
                volts,
                blocked,
            } => {
                let mut c = pantometry::electrical::Conductor::new(
                    name.clone(),
                    (cells[0], cells[1], cells[2]),
                    Length::mm(*cell_mm),
                    pantometry::units::Resistivity::ohm_m(*resistivity_ohm_m),
                    pantometry::units::Voltage::v(*volts),
                );
                // A practical insulator rather than a literal zero: a conductance of exactly zero
                // makes the system singular for any cell it isolates, and the solver would be
                // right to refuse. Twelve orders of magnitude is a crack, not a wire.
                let insulator = pantometry::units::Resistivity::ohm_m(resistivity_ohm_m * 1e12);
                for at in blocked {
                    c.set_resistivity(at[0], at[1], at[2], insulator);
                }
                // Re-solved here rather than left to the first step, because `blocked` changed
                // the problem after the constructor solved the unnotched one — and the first
                // frame is captured before anything steps.
                c.solve(1e-12);
                Box::new(c)
            }
            DomainSpec::Puck {
                name,
                cells,
                cell_mm,
                radius_mm,
                grind_um,
                porosity,
                bar,
                brew_c,
                wall_c,
                channel_porosity,
            } => {
                // Below zero the shot ran backward until the mass audit refused it as mass
                // destroyed; at `NaN` or either infinity the run panicked.
                if !(bar.is_finite() && *bar >= 0.0) {
                    return Err(format!(
                        "{name}: bar is {bar}, and a pump's pressure must be finite and zero or \
                         more — {PUMP_WHY}"
                    ));
                }
                let mut p = pantometry::porous::Puck::new(
                    name.clone(),
                    pantometry::porous::Basket {
                        counts: (cells[0], cells[1], cells[2]),
                        cell: Length::mm(*cell_mm),
                        radius: Length::mm(*radius_mm),
                        grind: pantometry::porous::Grind::sieved(Length::from_si(grind_um * 1e-6)),
                        porosity: *porosity,
                        pressure: pantometry::units::Pressure::from_si(bar * 1e5),
                        temperature: pantometry::units::Temperature::celsius(*brew_c),
                        ..pantometry::porous::Basket::espresso()
                    },
                );
                if let Some(loose) = channel_porosity {
                    // The ring of packed cells against the wall, computed before the repack so
                    // that widening one cell does not change what counts as the ring.
                    let (nx, ny, nz) = (cells[0], cells[1], cells[2]);
                    let mut ring = vec![false; nx * ny * nz];
                    for k in 0..nz {
                        for j in 0..ny {
                            for i in 0..nx {
                                if !p.is_packed(i, j, k) {
                                    continue;
                                }
                                ring[i + nx * (j + ny * k)] = i == 0
                                    || k == 0
                                    || i + 1 == nx
                                    || k + 1 == nz
                                    || !p.is_packed(i - 1, j, k)
                                    || !p.is_packed(i + 1, j, k)
                                    || !p.is_packed(i, j, k - 1)
                                    || !p.is_packed(i, j, k + 1);
                            }
                        }
                    }
                    p.repack(*loose, |i, j, k| ring[i + nx * (j + ny * k)]);
                }
                if let Some(c) = wall_c {
                    p.set_wall_temperature(pantometry::units::Temperature::celsius(*c));
                    p.set_inlet_temperature(pantometry::units::Temperature::celsius(*brew_c));
                }
                Box::new(p)
            }
            DomainSpec::Hall {
                name,
                width_m,
                height_m,
                depth_m,
                nodes_across,
                mode,
                amplitude_pa,
            } => Box::new(
                pantometry::acoustic::Hall::of_air(
                    name.clone(),
                    Length::m(*width_m),
                    Length::m(*height_m),
                    Length::m(*depth_m),
                    *nodes_across,
                )
                .released_in_mode(
                    (mode[0], mode[1], mode[2]),
                    pantometry::units::Pressure::from_si(*amplitude_pa),
                ),
            ),
            DomainSpec::Well {
                name,
                cells,
                width_nm,
                electron_masses,
                start,
            } => {
                if *cells < 3 {
                    return Err(format!(
                        "{name}: a well needs at least three interior cells, got {cells}"
                    ));
                }
                if width_nm.is_nan() || *width_nm <= 0.0 {
                    return Err(format!("{name}: width_nm must be positive, got {width_nm}"));
                }
                let masses = electron_masses.unwrap_or(1.0);
                if !(masses.is_finite() && masses > 0.0) {
                    return Err(format!(
                        "{name}: electron_masses must be positive, got {masses}"
                    ));
                }
                // The electron rest mass, spelled here rather than imported, because it is the
                // scene's unit and not the domain's — `Well` takes a mass in kilograms.
                const ELECTRON_KG: f64 = 9.109_383_701_5e-31;
                let well = pantometry::quantum::Well::new(
                    name.clone(),
                    pantometry::units::Mass::from_si(masses * ELECTRON_KG),
                    Length::from_si(width_nm * 1e-9),
                    *cells,
                );
                let well = match start {
                    StartSpec::Eigenstate(n) => {
                        if *n == 0 || *n > *cells {
                            return Err(format!(
                                "{name}: eigenstate {n} does not exist in a well of {cells} \
                                 cells — they are numbered 1 to {cells}, and the highest is the \
                                 one that alternates sign every cell"
                            ));
                        }
                        well.in_eigenstate(*n)
                    }
                    StartSpec::Gaussian {
                        centre_nm,
                        sigma_nm,
                        k0_per_nm,
                    } => {
                        for (what, v) in [("centre_nm", centre_nm), ("sigma_nm", sigma_nm)] {
                            if !v.is_finite() || *v <= 0.0 {
                                return Err(format!("{name}: {what} must be positive, got {v}"));
                            }
                        }
                        if !k0_per_nm.is_finite() {
                            return Err(format!("{name}: {k0_per_nm} is not a wavenumber"));
                        }
                        if *centre_nm >= *width_nm {
                            return Err(format!(
                                "{name}: a packet centred at {centre_nm} nm is outside a \
                                 {width_nm} nm well"
                            ));
                        }
                        well.with_gaussian(
                            Length::from_si(centre_nm * 1e-9),
                            Length::from_si(sigma_nm * 1e-9),
                            pantometry::quantum::Wavenumber::from_si(k0_per_nm * 1e9),
                        )
                    }
                };
                Box::new(well)
            }
            DomainSpec::Cavity {
                name,
                cells,
                cell_mm,
                medium,
                mode,
                amplitude_v_per_m,
            } => {
                if cells.contains(&0) {
                    return Err(format!("{name}: a cavity needs at least one cell"));
                }
                if cell_mm.is_nan() || *cell_mm <= 0.0 {
                    return Err(format!("{name}: cell_mm must be positive, got {cell_mm}"));
                }
                let stuff = match medium {
                    MediumSpec::Named(n) if n == "vacuum" => pantometry::em::Medium::vacuum(),
                    MediumSpec::Named(other) => {
                        return Err(format!(
                            "{name}: {other:?} is not a medium this format knows. It knows \
                             \"vacuum\", or state `relative_permittivity`, \
                             `relative_permeability` and `conductivity` outright"
                        ));
                    }
                    MediumSpec::Stated {
                        relative_permittivity,
                        relative_permeability,
                        conductivity,
                    } => {
                        for (what, v) in [
                            ("relative_permittivity", relative_permittivity),
                            ("relative_permeability", relative_permeability),
                        ] {
                            if !(v.is_finite() && *v > 0.0) {
                                return Err(format!(
                                    "{name}: {what} must be positive, got {v}. It is \
                                     **relative**, so vacuum is 1.0"
                                ));
                            }
                        }
                        if !(conductivity.is_finite() && *conductivity >= 0.0) {
                            return Err(format!(
                                "{name}: conductivity must not be negative, got {conductivity}"
                            ));
                        }
                        pantometry::em::Medium {
                            relative_permittivity: *relative_permittivity,
                            relative_permeability: *relative_permeability,
                            conductivity: *conductivity,
                        }
                    }
                };
                let cavity = pantometry::em::Cavity::new(
                    name.clone(),
                    (cells[0], cells[1], cells[2]),
                    Length::mm(*cell_mm),
                    stuff,
                );
                if let Some(m) = mode {
                    let amplitude = amplitude_v_per_m.unwrap_or(1.0);
                    if !amplitude.is_finite() {
                        return Err(format!("{name}: {amplitude} is not a field strength"));
                    }
                    let _ = m;
                    // **Not seeded here**, and that is not tidiness. A leapfrog starts `H` half a
                    // step behind `E`, so `release_mode` needs the step the run will actually take
                    // — and this function does not know it, because the substep comes from the
                    // scene's coupling window and not from the domain. Seeding at the Courant
                    // limit and running finer is a real inconsistency and it shows: the audit read
                    // it as 1.8e-3 of energy created at 200 frames and 3.2e-4 at 40, which is the
                    // mismatch scaling with itself. `World::build` does it, where the window is.
                } else if amplitude_v_per_m.is_some() {
                    return Err(format!(
                        "{name}: an amplitude says how hard to ring a mode, and no `mode` is stated"
                    ));
                }
                Box::new(cavity)
            }
            DomainSpec::Channel {
                name,
                cells,
                cell_mm,
                fluid,
                walls,
                drive_m_per_s2,
            } => {
                if cells.contains(&0) {
                    return Err(format!("{name}: a channel needs at least one cell"));
                }
                if cell_mm.is_nan() || *cell_mm <= 0.0 {
                    return Err(format!("{name}: cell_mm must be positive, got {cell_mm}"));
                }
                let stuff = match fluid {
                    FluidSpec::Named(n) => match n.as_str() {
                        "water" => pantometry::fluid::Fluid::water(),
                        "air" => pantometry::fluid::Fluid::air(),
                        other => {
                            return Err(format!(
                                "{name}: {other:?} is not a fluid this format knows. It knows \
                                 \"water\" and \"air\", or state `density` and \
                                 `kinematic_viscosity` outright"
                            ));
                        }
                    },
                    FluidSpec::Stated {
                        density,
                        kinematic_viscosity,
                    } => {
                        if !(density.is_finite() && *density > 0.0) {
                            return Err(format!("{name}: density must be positive, got {density}"));
                        }
                        if !(kinematic_viscosity.is_finite() && *kinematic_viscosity > 0.0) {
                            return Err(format!(
                                "{name}: kinematic_viscosity must be positive, got \
                                 {kinematic_viscosity}. It is `mu/rho` in m^2/s, which for water \
                                 is about 1e-6 — a thousand times smaller than the dynamic \
                                 viscosity tables quote beside it"
                            ));
                        }
                        pantometry::fluid::Fluid {
                            density: pantometry::units::Density::from_si(*density),
                            kinematic_viscosity: pantometry::units::Diffusivity::from_si(
                                *kinematic_viscosity,
                            ),
                        }
                    }
                };
                let boundary = match walls {
                    Some(w) => pantometry::fluid::Walls::Sliding {
                        low: w.lower_m_per_s,
                        high: w.upper_m_per_s,
                    },
                    None => pantometry::fluid::Walls::None,
                };
                let mut channel = pantometry::fluid::Channel::new(
                    name.clone(),
                    (cells[0], cells[1], cells[2]),
                    Length::mm(*cell_mm),
                    stuff,
                    boundary,
                );
                if let Some(g) = drive_m_per_s2 {
                    if g.iter().any(|c| !c.is_finite()) {
                        return Err(format!("{name}: {g:?} is not a body force"));
                    }
                    channel.drive(glam::DVec3::new(g[0], g[1], g[2]));
                }
                Box::new(channel)
            }
            DomainSpec::Structure {
                name,
                cells,
                cell_mm,
                material,
                regions,
                held,
                pressed,
                follows,
                reference_c,
                plastic,
                creep,
                fatigue,
                kinematics,
                formulation,
                crack,
            } => {
                if cells.contains(&0) {
                    return Err(format!("{name}: a structure needs at least one element"));
                }
                // NaN spelled out rather than folded into a negated comparison, which clippy is
                // right to object to and which this format has been caught by before.
                if cell_mm.is_nan() || *cell_mm <= 0.0 {
                    return Err(format!("{name}: cell_mm must be positive, got {cell_mm}"));
                }
                let base = palette.get(name, material.as_deref().unwrap_or("aluminium"))?;
                let elastic_of = |substance: &Substance, site: &str| {
                    substance
                        .mechanical
                        .map(|m| pantometry::elastic::Elastic {
                            youngs_modulus: m.youngs_modulus,
                            poisson_ratio: m.poisson_ratio,
                            density: substance.density,
                        })
                        .ok_or_else(|| {
                            format!(
                        "{site}: {} has no mechanical properties, so it cannot be a structure — \
                         state `youngs_modulus`, `poisson_ratio` and `yield_strength` in its \
                         `mechanical` block",
                        substance.name
                    )
                        })
                };

                let counts = (cells[0], cells[1], cells[2]);
                let mut body = pantometry::elastic::Block::new(
                    name.clone(),
                    counts,
                    Length::mm(*cell_mm),
                    elastic_of(&base, name)?,
                );
                // Before `fill`, which builds each new material's element under the block's
                // formulation as it then is; `set_formulation` rebuilds every one, so the order is
                // cost and not meaning.
                if *formulation == FormulationSpec::MeanDilatation {
                    body.set_formulation(pantometry::elastic::Formulation::MeanDilatation);
                }
                // Expansion coefficients per element, kept beside the body because `Elastic` has
                // no place for one — an elastic domain that carried a thermal coefficient would be
                // a domain that knew about temperature.
                let mut alpha = vec![
                    base.thermal.map_or(0.0, |t| t.expansion.to_si());
                    counts.0 * counts.1 * counts.2
                ];

                for (n, r) in regions.iter().enumerate() {
                    let site = format!("{name}/regions[{n}]");
                    if r.initial_c.is_some() {
                        return Err(format!(
                            "{site}: a structure has no temperature of its own, so a region \
                             cannot start at one — its expansion comes from the block it `follows`"
                        ));
                    }
                    if r.material == VOID {
                        return Err(format!(
                            "{site}: a structure has no void — an element with nothing in it has \
                             no stiffness, and an unsupported node is a rigid-body mode the solve \
                             cannot resolve"
                        ));
                    }
                    let empty = (0..3).any(|a| r.to[a] <= r.from[a]);
                    let outside = (0..3).any(|a| r.to[a] > cells[a]);
                    if empty || outside {
                        return Err(format!(
                            "{site}: {:?}..{:?} selects no elements of a {}x{}x{} body; `to` is \
                             one past the last, so a single element is `to = from + 1`",
                            r.from, r.to, cells[0], cells[1], cells[2]
                        ));
                    }
                    let substance = palette.get(&site, &r.material)?;
                    let inside = |i: usize, j: usize, k: usize| {
                        let p = [i, j, k];
                        (0..3).all(|a| p[a] >= r.from[a] && p[a] < r.to[a])
                    };
                    body.fill(elastic_of(&substance, &site)?, inside);
                    let expansion = substance.thermal.map_or(0.0, |t| t.expansion.to_si());
                    for k in 0..counts.2 {
                        for j in 0..counts.1 {
                            for i in 0..counts.0 {
                                if inside(i, j, k) {
                                    alpha[i + counts.0 * (j + counts.1 * k)] = expansion;
                                }
                            }
                        }
                    }
                }

                for h in held {
                    let face = match h.face {
                        FaceSpec::XMin => pantometry::elastic::Face::XLow,
                        FaceSpec::XMax => pantometry::elastic::Face::XHigh,
                        FaceSpec::YMin => pantometry::elastic::Face::YLow,
                        FaceSpec::YMax => pantometry::elastic::Face::YHigh,
                        FaceSpec::ZMin => pantometry::elastic::Face::ZLow,
                        FaceSpec::ZMax => pantometry::elastic::Face::ZHigh,
                    };
                    match h.how {
                        Hold::Clamp => body.clamp(face),
                        Hold::Roller => body.roller(face),
                    }
                }
                // After `held`, because a crack holds its own face, and before the check that
                // something is held, because that hold counts.
                if let Some(c) = crack {
                    let mut carried = Vec::new();
                    if !plastic.is_empty() {
                        carried.push("`plastic`");
                    }
                    if !creep.is_empty() {
                        carried.push("`creep`");
                    }
                    if *kinematics == KinematicsSpec::Finite {
                        carried.push("kinematics \"finite\"");
                    }
                    crack_body(&mut body, c, name, *cell_mm, held, &carried)?;
                }
                if body.free_dofs()
                    == body.node_counts().0 * body.node_counts().1 * body.node_counts().2 * 3
                {
                    return Err(format!(
                        "{name}: nothing is held, so this body has six rigid-body modes and no \
                         unique displacement. Hold at least three faces — rollers on three that \
                         meet at a corner leave it free to change size in every direction"
                    ));
                }

                for pr in pressed {
                    let face = match pr.face {
                        FaceSpec::XMin => pantometry::elastic::Face::XLow,
                        FaceSpec::XMax => pantometry::elastic::Face::XHigh,
                        FaceSpec::YMin => pantometry::elastic::Face::YLow,
                        FaceSpec::YMax => pantometry::elastic::Face::YHigh,
                        FaceSpec::ZMin => pantometry::elastic::Face::ZLow,
                        FaceSpec::ZMax => pantometry::elastic::Face::ZHigh,
                    };
                    if !pr.mpa.is_finite() {
                        return Err(format!("{name}: {} is not a pressure", pr.mpa));
                    }
                    body.press(face, Pressure::from_si(pr.mpa * 1e6));
                }

                for (n, spec) in plastic.iter().enumerate() {
                    let site = format!("{name}/plastic[{n}]");
                    let substance = palette.get(&site, &spec.material)?;
                    let strength = substance
                        .mechanical
                        .map(|m| m.yield_strength.to_si())
                        .filter(|s| s.is_finite() && *s > 0.0)
                        .ok_or_else(|| {
                            format!(
                                "{site}: {} states no yield strength, so there is nothing for it \
                                 to flow past",
                                substance.name
                            )
                        })?;
                    // Written so a NaN fails it rather than passing.
                    if !(spec.hardening_mpa >= 0.0 && spec.hardening_mpa.is_finite()) {
                        return Err(format!(
                            "{site}: hardening_mpa is {}, and a hardening is a modulus: zero for \
                             a material that flows at its yield strength and no further, positive \
                             for one that strengthens as it flows. A negative one softens, which \
                             this solve cannot follow",
                            spec.hardening_mpa
                        ));
                    }
                    let yielding = pantometry::elastic::Yield::new(
                        Pressure::from_si(strength),
                        Pressure::from_si(spec.hardening_mpa * 1e6),
                    )
                    .ok_or_else(|| format!("{site}: not a yield"))?;
                    if !body.set_yield(elastic_of(&substance, &site)?, yielding) {
                        return Err(format!(
                            "{site}: {:?} is not a material this body is made of, so nothing \
                             would flow. It is made of {}",
                            spec.material,
                            std::iter::once(material.as_deref().unwrap_or("aluminium"))
                                .chain(regions.iter().map(|r| r.material.as_str()))
                                .map(|m| format!("{m:?}"))
                                .collect::<Vec<_>>()
                                .join(", ")
                        ));
                    }
                }

                for (n, spec) in creep.iter().enumerate() {
                    let site = format!("{name}/creep[{n}]");
                    if follows.is_none() {
                        return Err(format!(
                            "{site}: a creep rate reads a temperature and this body follows no \
                             block, so it has none. Name the block whose temperature it creeps at \
                             in `follows`"
                        ));
                    }
                    // An element over a void cell creeps at `reference_c`, so it is a temperature.
                    if let Some(r) = reference_c {
                        if !(Temperature::celsius(*r).to_si() > 0.0 && r.is_finite()) {
                            return Err(format!(
                                "{site}: reference_c is {r} C, and an element over a void cell \
                                 creeps at it, so it has to be a temperature above absolute zero"
                            ));
                        }
                    }
                    // Each written so a NaN fails it rather than passing, and each by name: the
                    // library's own refusal says only that the three are not a creep law.
                    if !(spec.rate_at_1_mpa_per_s > 0.0 && spec.rate_at_1_mpa_per_s.is_finite()) {
                        return Err(format!(
                            "{site}: rate_at_1_mpa_per_s is {}, and a creep rate is a positive \
                             number: the strain rate per second at a von Mises stress of 1 MPa \
                             before the temperature's factor",
                            spec.rate_at_1_mpa_per_s
                        ));
                    }
                    if !(spec.exponent >= 1.0 && spec.exponent.is_finite()) {
                        return Err(format!(
                            "{site}: exponent is {}, and a stress exponent below one has a rate \
                             whose slope is infinite at no stress, which this solve does not \
                             follow",
                            spec.exponent
                        ));
                    }
                    if !(spec.activation_kj_per_mol >= 0.0
                        && spec.activation_kj_per_mol.is_finite())
                    {
                        return Err(format!(
                            "{site}: activation_kj_per_mol is {}, and a negative activation \
                             energy creeps faster cold",
                            spec.activation_kj_per_mol
                        ));
                    }
                    // `A` in Pa⁻ⁿ s⁻¹ is the rate at 1 MPa divided by `10⁶ⁿ`, taken as one `exp` of
                    // a difference of logarithms so `10⁶ⁿ` is never formed, through the kernel's
                    // `exp` and `ln` so it is the same bits on every platform.
                    use pantometry::core::math::{exp, ln};
                    let coefficient = exp(ln(spec.rate_at_1_mpa_per_s) - spec.exponent * ln(1e6));
                    let law = pantometry::elastic::Creep::new(
                        coefficient,
                        spec.exponent,
                        spec.activation_kj_per_mol * 1e3,
                    )
                    .ok_or_else(|| {
                        format!(
                            "{site}: {} per second at 1 MPa is {coefficient:e} per Pa^{} per \
                             second, which is not a positive number a double can hold",
                            spec.rate_at_1_mpa_per_s, spec.exponent
                        )
                    })?;
                    // A second law for one material would replace the first without a word.
                    if let Some(first) = creep[..n].iter().position(|s| s.material == spec.material)
                    {
                        return Err(format!(
                            "{site}: {:?} was given a creep law at creep[{first}] already, and \
                             a material creeps by one law",
                            spec.material
                        ));
                    }
                    let substance = palette.get(&site, &spec.material)?;
                    let elastic = elastic_of(&substance, &site)?;
                    // A material the body knows but no element is made of — a region a later one
                    // covered whole, or the default a region-filled body never shows — takes a
                    // law and creeps nothing, and the readings' zeros would say *too cold to
                    // creep*. So it is refused with the one the body is not made of.
                    let (ex, ey, ez) = body.elements();
                    let anywhere = (0..ez).any(|k| {
                        (0..ey).any(|j| (0..ex).any(|i| body.material_at(i, j, k) == elastic))
                    });
                    if !anywhere || !body.set_creep(elastic, law) {
                        return Err(format!(
                            "{site}: no element of this body is {:?}, so nothing would creep. \
                             Its materials as written are {}",
                            spec.material,
                            std::iter::once(material.as_deref().unwrap_or("aluminium"))
                                .chain(regions.iter().map(|r| r.material.as_str()))
                                .map(|m| format!("{m:?}"))
                                .collect::<Vec<_>>()
                                .join(", ")
                        ));
                    }
                }

                // A life read from creep work, of a material nothing makes creep, would read no
                // work every cycle and report an infinite life: the answer of a solder that
                // cannot creep, and not of this one. The cycle is checked against the run with
                // the stages, which know its step.
                if let Some(f) = fatigue {
                    let site = format!("{name}/fatigue");
                    if follows.is_none() {
                        return Err(format!(
                            "{site}: a life is read from the creep work a cycle does, creep reads \
                             a temperature, and this body follows no block"
                        ));
                    }
                    if !creep.iter().any(|c| c.material == f.material) {
                        return Err(format!(
                            "{site}: {:?} has no law in this body's `creep`, so every cycle would \
                             do no creep work in it and the life would read infinite. It names {}",
                            f.material,
                            if creep.is_empty() {
                                "nothing".to_string()
                            } else {
                                creep
                                    .iter()
                                    .map(|c| format!("{:?}", c.material))
                                    .collect::<Vec<_>>()
                                    .join(", ")
                            }
                        ));
                    }
                }

                match (follows, reference_c) {
                    (Some(_), None) => {
                        return Err(format!(
                            "{name}: a structure that follows a block needs `reference_c`, the \
                             temperature at which it is the size it was drawn. There is no \
                             default — a module assembled at its solder's reflow temperature is \
                             already stressed at room temperature, and guessing which is meant \
                             would change the answer without saying so"
                        ));
                    }
                    (None, Some(_)) => {
                        return Err(format!(
                            "{name}: `reference_c` says when this body is stress-free, which only \
                             means something if it `follows` a block whose temperature moves it"
                        ));
                    }
                    _ => {}
                }
                if *kinematics == KinematicsSpec::Finite {
                    // `follows` by this format's own words: its strain arrives after the build, at
                    // `close_expansion`, so the body cannot refuse it here, and would refuse only
                    // its first solve.
                    if let Some(block) = follows {
                        return Err(format!(
                            "{name}: kinematics \"finite\" and follows {block:?}: a temperature \
                             reaches a structure as a stress-free strain, an additive split of the \
                             strain, which a finite body cannot carry yet"
                        ));
                    }
                    if !body.set_kinematics(pantometry::elastic::Kinematics::Finite) {
                        // Each of the library's names beside the key that gave it, so a name the
                        // library adds later is still said, in its words.
                        let carried: Vec<String> = body
                            .small_strain_only()
                            .into_iter()
                            .map(|what| match what {
                                "a yield strength" => format!("{what} (`plastic`)"),
                                "creep" => format!("{what} (`creep`)"),
                                "a stress-free strain" => format!("{what} (`follows`)"),
                                other => other.to_string(),
                            })
                            .collect();
                        return Err(format!(
                            "{name}: kinematics \"finite\" cannot carry {}: each is an additive \
                             split of the strain, a small-strain statement",
                            carried.join(" or ")
                        ));
                    }
                }
                if follows.is_some() && alpha.iter().all(|a| *a == 0.0) {
                    log.notes.push(format!(
                        "{name}: follows a block, and nothing it is made of has an expansion \
                         coefficient — the temperature will move it by exactly nothing"
                    ));
                }

                Box::new(body)
            }
            DomainSpec::Block {
                name,
                cells,
                cell_mm,
                initial_c,
                material,
                regions,
                shapes,
                hot_spot,
                parts,
                grid_origin,
                cooling,
                coolant,
                dissipation,
                contact,
                air,
                // The device is the application's to honour, not the builder's: this workspace
                // cannot carry a GPU stack. `World::build` refuses `Gpu` below, by name.
                device: _,
                surface,
            } => {
                if *surface == Surface::Cut {
                    return cut_block(self, palette, files, log);
                }
                let bulk = palette.get(name, material.as_deref().unwrap_or("aluminium"))?;
                let mut block = pantometry::thermal::Solid3D::new(
                    name.clone(),
                    bulk,
                    (cells[0], cells[1], cells[2]),
                    Length::mm(*cell_mm),
                    Temperature::celsius(*initial_c),
                );
                // Designed parts first, and everything outside them is nothing. Before
                // `regions`, because a region is a box stated against the block's own grid and
                // is the way to say "this corner of that part is something else" — the same
                // last-writer-wins order the format already documents.
                if parts.is_empty() && *grid_origin != GridOrigin::Zero {
                    return Err(format!(
                        "{name}: grid_origin {grid_origin:?} places the grid among the block's \
                         parts, and it has none — the key would change nothing"
                    ));
                }
                // Where the grid's corner is in the coordinates its geometry is written in: the
                // origin, unless the parts say otherwise. Shapes are placed against the same corner,
                // so a ball written beside a designed part lands beside it.
                let mut origin = LengthVec::from_si(glam::DVec3::ZERO);
                let counts = (cells[0], cells[1], cells[2]);
                if !parts.is_empty() {
                    // **Every mesh read before any is rasterised**, because where the grid starts
                    // can depend on all of them.
                    let mut meshes = Vec::with_capacity(parts.len());
                    for (n, part) in parts.iter().enumerate() {
                        let site = format!("{name}/parts[{n}]");
                        let bytes = files.bytes(&part.stl).map_err(|e| format!("{site}: {e}"))?;
                        // Placed before the grid's corner is taken from them: with
                        // `grid_origin: "parts"` the corner is the assembly's, not the files'.
                        meshes.push(part.placed(&bytes).map_err(|e| format!("{site}: {e}"))?);
                    }
                    let [ox, oy, oz] = grid_origin.resolve(&meshes);
                    origin = LengthVec::from_si(glam::DVec3::new(ox, oy, oz));
                    let mut occupied = vec![false; cells[0] * cells[1] * cells[2]];
                    for (n, (part, mesh)) in parts.iter().zip(&meshes).enumerate() {
                        let site = format!("{name}/parts[{n}]");
                        let voxels = pantometry::shape::Voxels::onto(
                            mesh,
                            origin,
                            counts,
                            Length::mm(*cell_mm),
                        )
                        .map_err(|e| format!("{site}: {e}"))?;
                        let substance = palette.get(&site, &part.material)?;
                        // What voxelising cost, reported rather than left in the crate. The
                        // number with no symptom is the volume error: a rib finer than the grid
                        // does not fail, it disappears, and the run is perfectly well behaved
                        // about a different object.
                        let loss = voxels.loss();
                        // The note and the record are the same measurement rendered twice: one
                        // for a person reading `--check`, one for `verify` to judge. Pushed from
                        // the same values so the sentence and the finding cannot disagree.
                        log.notes.push(format!(
                            "{site}: {} filled {} cells at {cell_mm} mm — volume {:+.2}%, {:.0}% of it \
                             in boundary cells, {} thin run(s), {} triangle(s) under a cell{}",
                            part.stl,
                            voxels.filled(),
                            loss.volume_error * 100.0,
                            loss.boundary_fraction * 100.0,
                            loss.thin_runs,
                            loss.small_triangles,
                            if loss.ambiguous_rows > 0 {
                                format!(", {} ROW(S) THE RASTERISER COULD NOT DECIDE", loss.ambiguous_rows)
                            } else {
                                String::new()
                            }
                        ));
                        log.rasterised.push(Rasterised {
                            site: site.clone(),
                            source: part.stl.clone(),
                            cell_mm: *cell_mm,
                            filled: voxels.filled(),
                            loss,
                        });
                        block.fill(substance, |i, j, k| voxels.contains(i, j, k));
                        for k in 0..counts.2 {
                            for j in 0..counts.1 {
                                for i in 0..counts.0 {
                                    if voxels.contains(i, j, k) {
                                        occupied[i + counts.0 * (j + counts.1 * k)] = true;
                                    }
                                }
                            }
                        }
                    }
                    // A part that voxelised to nothing at all is refused. It would leave a
                    // block of pure void that runs, conserves and answers about an empty box —
                    // the same shape as a region that selects no cells, and refused for the
                    // same reason.
                    if !occupied.iter().any(|o| *o) {
                        return Err(format!(
                            "{name}: every part voxelised to no cells at {cell_mm} mm. The \
                             meshes may be smaller than one cell, or outside the block"
                        ));
                    }
                    block = block.empty(|i, j, k| !occupied[i + counts.0 * (j + counts.1 * k)]);
                }
                for (n, s) in shapes.iter().enumerate() {
                    let site = format!("{name}/shapes[{n}]");
                    let shape = s.primitive(&site)?;
                    let taken = if s.material == VOID {
                        if s.initial_c.is_some() {
                            return Err(format!(
                                "{site}: a {VOID:?} shape cannot start at a temperature, because \
                                 there is nothing there to have one"
                            ));
                        }
                        // **A hole may run past the block**, so it is not laid on through
                        // `Voxels::onto_primitive`, which refuses that and is right to for a part.
                        // The same cells by the same rule: each centre computed as that function
                        // computes it, `origin + (i + ½)·dx`, and asked whether it is strictly
                        // inside — so a hole and a ball of one size take the same cells.
                        let o = origin.to_si();
                        let dx = Length::mm(*cell_mm).to_si();
                        let mut inside = vec![false; counts.0 * counts.1 * counts.2];
                        for k in 0..counts.2 {
                            let z = o.z + (k as f64 + 0.5) * dx;
                            for j in 0..counts.1 {
                                let y = o.y + (j as f64 + 0.5) * dx;
                                for i in 0..counts.0 {
                                    let x = o.x + (i as f64 + 0.5) * dx;
                                    inside[i + counts.0 * (j + counts.1 * k)] = shape
                                        .contains(LengthVec::from_si(glam::DVec3::new(x, y, z)));
                                }
                            }
                        }
                        let cut = inside.iter().filter(|c| **c).count();
                        if cut > 0 {
                            log.notes.push(format!(
                                "{site}: a {} cut {cut} cells at {cell_mm} mm",
                                s.shape.as_str()
                            ));
                        }
                        block = block.empty(|i, j, k| inside[i + counts.0 * (j + counts.1 * k)]);
                        cut
                    } else {
                        let voxels = pantometry::shape::Voxels::onto_primitive(
                            &shape,
                            origin,
                            counts,
                            Length::mm(*cell_mm),
                        )
                        .map_err(|e| format!("{site}: {e}"))?;
                        let substance = palette.get(&site, &s.material)?;
                        let loss = voxels.loss();
                        // The same report a part gets, from the same measurement: a ball at three
                        // cells across is a fifth too big, and runs as though it were not.
                        log.notes.push(format!(
                            "{site}: a {} filled {} cells at {cell_mm} mm — volume {:+.2}%, {:.0}% \
                             of it in boundary cells, {} thin run(s)",
                            s.shape.as_str(),
                            voxels.filled(),
                            loss.volume_error * 100.0,
                            loss.boundary_fraction * 100.0,
                            loss.thin_runs,
                        ));
                        log.rasterised.push(Rasterised {
                            site: site.clone(),
                            source: s.shape.as_str().to_string(),
                            cell_mm: *cell_mm,
                            filled: voxels.filled(),
                            loss,
                        });
                        let inside = |i: usize, j: usize, k: usize| voxels.contains(i, j, k);
                        block.fill(substance, inside);
                        if let Some(celsius) = s.initial_c {
                            if !celsius.is_finite() {
                                return Err(format!("{site}: initial_c is {celsius}"));
                            }
                            for k in 0..counts.2 {
                                for j in 0..counts.1 {
                                    for i in 0..counts.0 {
                                        if inside(i, j, k) {
                                            block.set_temperature(
                                                i,
                                                j,
                                                k,
                                                Temperature::celsius(celsius),
                                            );
                                        }
                                    }
                                }
                            }
                        }
                        voxels.filled()
                    };
                    // A shape that takes no cell is the region that selects none: a block that
                    // runs, audits and answers without the thing the file put in it.
                    if taken == 0 {
                        return Err(format!(
                            "{site}: this {} takes no cell of the {}x{}x{} grid at {cell_mm} mm — \
                             it is smaller than a cell, or, a hole, outside the block",
                            s.shape.as_str(),
                            cells[0],
                            cells[1],
                            cells[2]
                        ));
                    }
                }
                for (n, r) in regions.iter().enumerate() {
                    let site = format!("{name}/regions[{n}]");
                    let empty = (0..3).any(|a| r.to[a] <= r.from[a]);
                    let outside = (0..3).any(|a| r.to[a] > cells[a]);
                    if empty || outside {
                        return Err(format!(
                            "{site}: {:?}..{:?} selects no cells of a {}x{}x{} block; `to` is one \
                             past the last cell, so a single cell is `to = from + 1`",
                            r.from, r.to, cells[0], cells[1], cells[2]
                        ));
                    }
                    let inside = |i: usize, j: usize, k: usize| {
                        let p = [i, j, k];
                        (0..3).all(|a| p[a] >= r.from[a] && p[a] < r.to[a])
                    };
                    // A box of nothing, which is how a scene states an air gap without carrying
                    // a mesh. Applied in the same order as any other region — later wins where
                    // they overlap — so a gap cut into a part reads the way a coating on a layer
                    // does.
                    if r.material == VOID {
                        if r.initial_c.is_some() {
                            return Err(format!(
                                "{site}: a {VOID:?} region cannot start at a temperature, because there is nothing there to have one"
                            ));
                        }
                        block = block.empty(inside);
                        continue;
                    }
                    let substance = palette.get(&site, &r.material)?;
                    block.fill(substance, inside);
                    if let Some(celsius) = r.initial_c {
                        if !celsius.is_finite() {
                            return Err(format!("{site}: initial_c is {celsius}"));
                        }
                        for k in 0..cells[2] {
                            for j in 0..cells[1] {
                                for i in 0..cells[0] {
                                    if inside(i, j, k) {
                                        block.set_temperature(
                                            i,
                                            j,
                                            k,
                                            Temperature::celsius(celsius),
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
                // Exposed faces, before the hot spot so a refusal names the file's own
                // mistake rather than arriving after the block has been half set up.
                let mut seen = std::collections::BTreeSet::new();
                for (n, cool) in cooling.iter().enumerate() {
                    let site = format!("{name}/cooling[{n}]");
                    cool.check(&site, *cells)?;
                    if !seen.insert(cool.face) {
                        return Err(format!(
                            "{site}: {:?} is already cooled by an earlier entry, and a face \
                             cannot lose heat to two different airs — add the areas, or state \
                             the one film that is really there",
                            cool.face
                        ));
                    }
                    let air = Environment {
                        ambient: Temperature::celsius(cool.ambient_c),
                        convection_w_per_m2_k: cool.convection_w_per_m2_k,
                        area: Area::from_si(cool.area_cm2 * 1e-4),
                    };
                    block = match cool.within() {
                        Some(within) => block.losing_from_within(cool.face.to_face(), within, air),
                        None => block.losing_from(cool.face.to_face(), air),
                    };
                    if let Some(h) = cool.contact_w_per_m2_k {
                        block = block.mounted_on(cool.face.to_face(), h);
                    }
                    // **A film that names only void loses nothing**, and an insulated block
                    // answering a different question in silence is what every other refusal in
                    // this key exists to stop. A part rasterised from an STL is mostly not there,
                    // so a pad placed by eye can miss it entirely.
                    //
                    // **And so can a whole face.** Scene 29's bracket filled ten layers of a
                    // twelve-layer grid, and the 16.5 cm² of still air on its top acted on no
                    // cell from the day it shipped: this refused a patch of void and not the face
                    // it is a patch of. A whole face is the patch that spans it, so it is counted
                    // the same way.
                    {
                        let axes = cool.face.axes();
                        let (lo, hi) = match (cool.from, cool.to) {
                            (Some(lo), Some(hi)) => (lo, hi),
                            _ => ([0, 0], [cells[axes[0]], cells[axes[1]]]),
                        };
                        let on_face = |p: [usize; 3]| match cool.face {
                            FaceSpec::XMin => p[0] == 0,
                            FaceSpec::XMax => p[0] + 1 == cells[0],
                            FaceSpec::YMin => p[1] == 0,
                            FaceSpec::YMax => p[1] + 1 == cells[1],
                            FaceSpec::ZMin => p[2] == 0,
                            FaceSpec::ZMax => p[2] + 1 == cells[2],
                        };
                        let mut live = 0usize;
                        for k in 0..cells[2] {
                            for j in 0..cells[1] {
                                for i in 0..cells[0] {
                                    let p = [i, j, k];
                                    if on_face(p)
                                        && p[axes[0]] >= lo[0]
                                        && p[axes[0]] < hi[0]
                                        && p[axes[1]] >= lo[1]
                                        && p[axes[1]] < hi[1]
                                        && !block.is_void(i, j, k)
                                    {
                                        live += 1;
                                    }
                                }
                            }
                        }
                        if live == 0 && cool.from.is_some() {
                            return Err(format!(
                                "{site}: {lo:?}..{hi:?} names no solid cell of {:?}, so the \
                                 film it states would cool nothing and the block would run \
                                 insulated",
                                cool.face
                            ));
                        }
                        if live == 0 {
                            return Err(format!(
                                "{site}: no solid cell of {name} is on {}, so the film it \
                                 states would cool nothing — the grid reaches past what fills \
                                 it there; state the grid to the part, or cool a face the part \
                                 reaches",
                                cool.face.spelled()
                            ));
                        }
                    }
                }
                // After the films and sharing their `seen`: a face has one thing beside it.
                for (n, cool) in coolant.iter().enumerate() {
                    let site = format!("{name}/coolant[{n}]");
                    cool.check(&site, *cells)?;
                    if !seen.insert(cool.face) {
                        return Err(format!(
                            "{site}: {} is already cooled by an earlier entry, and a face has one \
                             thing beside it",
                            cool.face.spelled()
                        ));
                    }
                    let fluid = palette.get(&site, &cool.material)?;
                    let (stream, note) = cool.stream(&site, &fluid, *cells, *cell_mm, |p| {
                        !block.is_void(p[0], p[1], p[2])
                    })?;
                    log.notes.push(note);
                    let face = cool.face.to_face();
                    block = match patch_of(cool.from, cool.to) {
                        Some(within) => block.losing_to_coolant_within(face, within, stream),
                        None => block.losing_to_coolant(face, stream),
                    };
                    if let Some(h) = cool.contact_w_per_m2_k {
                        block = block.mounted_on(face, h);
                    }
                }
                if let Some(spot) = hot_spot {
                    block.set_temperature(
                        spot.at[0],
                        spot.at[1],
                        spot.at[2],
                        Temperature::celsius(initial_c + spot.above_k),
                    );
                }
                // **How much of a clearance's answer is a boundary condition.** A gap is charged
                // as two infinite parallel plates, which is exact when the sides of the gap are
                // mirrors — and the block's own outer faces are, because an insulated boundary is
                // implemented as one. A user who meant the gap to be *open* — two parts floating
                // in vacuum rather than inside a housing — would get the plain view factor, and
                // the two agree only when the gap is narrow compared with the surfaces. Reported
                // rather than chosen: which reading is right is a statement about the geometry
                // that the grid cannot make, and a number is worth more than a caveat.
                for (n, d) in dissipation.iter().enumerate() {
                    let site = format!("{name}/dissipation[{n}]");
                    let empty = (0..3).any(|a| d.to[a] <= d.from[a]);
                    let outside = (0..3).any(|a| d.to[a] > cells[a]);
                    if empty || outside {
                        return Err(format!(
                            "{site}: {:?}..{:?} selects no cells of a {}x{}x{} block; `to` is one \
                             past the last cell, so a single cell is `to = from + 1`",
                            d.from, d.to, cells[0], cells[1], cells[2]
                        ));
                    }
                    if !d.watts.is_finite() {
                        return Err(format!("{site}: {} is not a number of watts", d.watts));
                    }
                    let inside = |i: usize, j: usize, k: usize| {
                        let p = [i, j, k];
                        (0..3).all(|a| p[a] >= d.from[a] && p[a] < d.to[a])
                    };
                    // Everything in the box is nothing, so the watts have nowhere to go. The
                    // library allows that state because a caller building an assembly cell by cell
                    // passes through it; a scene may not, because a file saying 45 W and meaning
                    // none is the quiet kind of wrong.
                    let solid = block.cells_on_where(&inside);
                    if solid == 0 {
                        return Err(format!(
                            "{site}: every cell in {:?}..{:?} is empty, so the {} W it states \
                             would be generated nowhere",
                            d.from, d.to, d.watts
                        ));
                    }
                    block = block.dissipating(d.watts, inside);
                }

                // **Joints last**, because a contact is a property of a face and every key
                // above decides what is on either side of one: a region changes the
                // materials the harmonic mean is taken between, and a part or a void can
                // make a face carry nothing at all.
                let mut joined: std::collections::BTreeSet<(AxisSpec, usize, usize, usize)> =
                    std::collections::BTreeSet::new();
                for (n, c) in contact.iter().enumerate() {
                    let site = format!("{name}/contact[{n}]");
                    c.check(&site, *cells)?;
                    let (axis, _) = c.axis.split();
                    // How many faces this entry actually reaches, and how many of those
                    // carry anything. A joint stated across a clearance is inert — the
                    // harmonic mean is already zero there — and inert is exactly the
                    // failure this format refuses everywhere else.
                    let (mut selected, mut live) = (0usize, 0usize);
                    for k in 0..cells[2] {
                        for j in 0..cells[1] {
                            for i in 0..cells[0] {
                                let cell = [i, j, k];
                                if cell[axis] != c.at || !c.covers(cell) {
                                    continue;
                                }
                                selected += 1;
                                let mut low = cell;
                                low[axis] -= 1;
                                if block
                                    .face_conductance((low[0], low[1], low[2]), (i, j, k))
                                    .is_some_and(|g| g.to_si() > 0.0)
                                {
                                    live += 1;
                                }
                                if !joined.insert((c.axis, i, j, k)) {
                                    return Err(format!(
                                        "{site}: the face at {cell:?} along {:?} already \
                                          carries a contact from an earlier entry, and a \
                                          face has one resistance — state the joint that \
                                          is really there",
                                        c.axis
                                    ));
                                }
                            }
                        }
                    }
                    if selected == 0 {
                        return Err(format!(
                            "{site}: {:?} at {} selects no faces of a {}x{}x{} block",
                            c.axis, c.at, cells[0], cells[1], cells[2]
                        ));
                    }
                    if live == 0 {
                        return Err(format!(
                            "{site}: every one of the {selected} faces it names has nothing \
                              on one side of it, so the {} W/m²K joint would resist a \
                              clearance that already carries no heat",
                            c.w_per_m2_k
                        ));
                    }
                    if live < selected {
                        log.notes.push(format!(
                            "{name}: contact[{n}] names {selected} faces and {live} of them \
                              conduct; the rest are clearances and a joint across one \
                              changes nothing"
                        ));
                    }
                    let axis_of = c.axis.to_axis();
                    let h = c.w_per_m2_k;
                    let spec = *c;
                    block = block.joined(move |a, i, j, k| {
                        (a == axis_of && [i, j, k][axis] == spec.at && spec.covers([i, j, k]))
                            .then_some(h)
                    });
                }

                // **Air last**, because every key above it decides which cells are void: a
                // region, a part, or nothing at all. It is also refused if there is no void for it
                // to be in, which is a scene stating a cooling path that reaches nothing — the
                // failure every other key here is refused for.
                if let Some(a) = air {
                    let site = format!("{name}/air");
                    if !a.ambient_c.is_finite() {
                        return Err(format!("{site}: ambient_c is {}", a.ambient_c));
                    }
                    if !a.convection_w_per_m2_k.is_finite() || a.convection_w_per_m2_k < 0.0 {
                        return Err(format!(
                            "{site}: convection_w_per_m2_k is {}, and a negative film would carry \
                             heat uphill",
                            a.convection_w_per_m2_k
                        ));
                    }
                    if block.faces_touching_void() == 0 {
                        return Err(format!(
                            "{site}: no face of this block touches void, so the air it states \
                             would cool nothing — a `void` region or a `parts` entry is what puts \
                             a cavity in a block"
                        ));
                    }
                    block =
                        block.air_in(Temperature::celsius(a.ambient_c), a.convection_w_per_m2_k);
                }

                for patch in block.gap_patches() {
                    let f = patch.view_factor();
                    if f >= 0.95 {
                        continue;
                    }
                    log.notes.push(format!(
                        "{name}: a clearance of {:.1} mm across {:.1} x {:.1} mm carries the infinite-plate \
                         exchange, exact for the mirrored sides this block has. Open to space the \
                         same pair would see {:.3} of each other, so that reading is worth {:.1}x here{}",
                        patch.distance * 1e3,
                        patch.span.0 * 1e3,
                        patch.span.1 * 1e3,
                        f,
                        1.0 / f.max(1e-12),
                        if patch.rectangular {
                            ""
                        } else {
                            ", and the sheet is not a rectangle so that factor is an upper bound"
                        }
                    ));
                }
                Box::new(block)
            }
        };
        Ok(domain)
    }
}

/// A [`DomainSpec::Block`] with `"surface": "cut"`: its parts cut by the grid and conducted by
/// [`pantometry::thermal::CutSolid`]. See [`Surface`] for what it refuses and why.
///
/// # Which surface a film is on
///
/// A cooling entry names a face of the grid and, optionally, a patch of it in cells, which is what
/// it names on the staircase too. Cut, it is the parts' surface **facing out of that face** — its
/// normal along it — in the cells of the grid's outer layer there, inside the patch. The rest of
/// the surface is insulated.
///
/// **By the piece and not by the triangle.** A cut keeps each triangle's label, and an STL's
/// triangles are as large as the faces they tile: scene 29's pad, 12 by 8 mm, lies across two of
/// the five triangles of the bracket's underside and fills neither, so no label given by triangle
/// can say it. A triangle is labelled by the face it
/// faces out of, and each piece of it, clipped to its cell, keeps that label only in a cell the
/// film acts on — see `pantometry::cut::geometry_relabelled`.
///
/// The film's area is the area its pieces measure, so a stated `area_cm2` that disagrees by more
/// than a billionth — what a sum of the pieces' areas carries in rounding — is refused with both
/// numbers.
fn cut_block(
    spec: &DomainSpec,
    palette: &mut Palette,
    files: &dyn Parts,
    log: &mut BuildLog,
) -> Result<Box<dyn Domain>, String> {
    let DomainSpec::Block {
        name,
        device,
        cells,
        cell_mm,
        initial_c,
        // Unread here as it is on the staircase once there are parts: everything is the parts.
        material: _,
        regions,
        shapes,
        hot_spot,
        parts,
        grid_origin,
        cooling,
        coolant,
        dissipation,
        contact,
        air,
        surface: _,
    } = spec
    else {
        return Err(format!("{}: only a block can be cut", spec.name()));
    };
    let refused = |key: &str, why: &str| -> Result<Box<dyn Domain>, String> {
        Err(format!(
            "{name}: `{key}` cannot be said of a cut block — {why}. Leave `surface` at \
             \"staircase\" to state it"
        ))
    };
    if parts.is_empty() {
        return refused(
            "surface",
            "a cut block is cut from its parts' surface, and it states no `parts`",
        );
    }
    if *device != Device::Cpu {
        return refused("device", "the accelerator runs whole cells, not cut ones");
    }
    if !regions.is_empty() {
        return refused(
            "regions",
            "a region restates whole cells, and a cut cell may be part of its neighbour's node; \
             draw it as a part",
        );
    }
    if !shapes.is_empty() {
        return refused(
            "shapes",
            "a shape is laid on as whole cells, and a hole would have to be cut from the part's \
             surface; draw it as a part",
        );
    }
    if hot_spot.is_some() {
        return refused(
            "hot_spot",
            "it warms one cell, and a cut cell may be part of its neighbour's node",
        );
    }
    if !contact.is_empty() {
        return refused(
            "contact",
            "a joint is a face between two materials, and a cut block is one material",
        );
    }
    if air.is_some() {
        return refused(
            "air",
            "air over the surface no film names is not modelled for cut cells yet; name the \
             surfaces that lose heat in `cooling`",
        );
    }
    if !coolant.is_empty() {
        return refused(
            "coolant",
            "a stream runs along lines of whole cells, and a cut surface has none",
        );
    }
    if let Some(n) = cooling.iter().position(|c| c.contact_w_per_m2_k.is_some()) {
        return Err(format!(
            "{name}/cooling[{n}]: `contact_w_per_m2_k` cannot be said of a cut block — a mount in \
             series with the film is a whole cell's. Leave `surface` at \"staircase\" to state it"
        ));
    }

    // One material: every part's, named so a mismatch says which.
    let substance = palette.get(&format!("{name}/parts[0]"), &parts[0].material)?;
    for (n, part) in parts.iter().enumerate().skip(1) {
        let site = format!("{name}/parts[{n}]");
        palette.get(&site, &part.material)?;
        if part.material != parts[0].material {
            return Err(format!(
                "{site}: {:?} where parts[0] is {:?} — a cut block conducts in one material",
                part.material, parts[0].material
            ));
        }
    }
    let emissivity = substance.thermal.as_ref().map_or(0.0, |t| t.emissivity);

    // Placed, and the grid's corner taken from them, exactly as the staircase does.
    let mut meshes = Vec::with_capacity(parts.len());
    for (n, part) in parts.iter().enumerate() {
        let site = format!("{name}/parts[{n}]");
        let bytes = files.bytes(&part.stl).map_err(|e| format!("{site}: {e}"))?;
        meshes.push(part.placed(&bytes).map_err(|e| format!("{site}: {e}"))?);
    }
    let [ox, oy, oz] = grid_origin.resolve(&meshes);
    let o = glam::DVec3::new(ox, oy, oz);
    let origin = LengthVec::from_si(o);
    let counts = (cells[0], cells[1], cells[2]);
    // One surface, every part's triangles: two parts that overlap leave a cell more than full,
    // which the cut refuses by name.
    let joined = pantometry::shape::Mesh::new(
        meshes
            .iter()
            .flat_map(|m| m.triangles().iter().copied())
            .collect(),
    );

    // Each film: its face's axis and side, and its patch in cells across the other two.
    struct Film {
        axis: usize,
        high: bool,
        across: [usize; 2],
        lo: [usize; 2],
        hi: [usize; 2],
    }
    let mut seen = std::collections::BTreeSet::new();
    let mut films = Vec::with_capacity(cooling.len());
    for (n, cool) in cooling.iter().enumerate() {
        let site = format!("{name}/cooling[{n}]");
        cool.check(&site, *cells)?;
        if !seen.insert(cool.face) {
            return Err(format!(
                "{site}: {:?} is already cooled by an earlier entry, and a face cannot lose heat \
                 to two different airs — add the areas, or state the one film that is really there",
                cool.face
            ));
        }
        let (axis, high) = cool.face.normal();
        let across = cool.face.axes();
        let (lo, hi) = match (cool.from, cool.to) {
            (Some(lo), Some(hi)) => (lo, hi),
            _ => ([0, 0], [cells[across[0]], cells[across[1]]]),
        };
        films.push(Film {
            axis,
            high,
            across,
            lo,
            hi,
        });
    }
    // A triangle's label is the face it faces out of: `n + 1` for `cooling[n]`, 0 for the rest.
    // Along the face's normal to rounding, so a triangle tilted off it is a different surface.
    let facing = |t: &pantometry::shape::Triangle| -> usize {
        let n = (t.b - t.a).cross(t.c - t.a);
        let length = n.length();
        if length.is_nan() || length <= 0.0 {
            return 0;
        }
        let n = n / length;
        films
            .iter()
            .position(|f| (if f.high { n[f.axis] } else { -n[f.axis] }) >= 1.0 - 1e-9)
            .map_or(0, |e| e + 1)
    };
    // A piece keeps it only in a cell of the grid's outer layer on that face, inside the patch:
    // the cells the staircase's film acts on. The pieces are clipped to their cells, so the patch
    // is exact on them; a surface facing that way further in — a step's top inside the part —
    // faces out of a cell that is not on the face.
    let on_film = |cell: (usize, usize, usize), label: usize| -> usize {
        if label == 0 {
            return 0;
        }
        let f = &films[label - 1];
        let c = [cell.0, cell.1, cell.2];
        let outer = if f.high {
            c[f.axis] + 1 == cells[f.axis]
        } else {
            c[f.axis] == 0
        };
        let inside = (0..2).all(|q| c[f.across[q]] >= f.lo[q] && c[f.across[q]] < f.hi[q]);
        if outer && inside {
            label
        } else {
            0
        }
    };
    let cut = pantometry::shape::CutCells::onto_labelled(
        &joined,
        origin,
        counts,
        Length::mm(*cell_mm),
        facing,
    )
    .map_err(|e| format!("{name}: {e}"))?;

    // Each film's area, measured from the surface it names, against what the scene states.
    let mut area = vec![0.0; cooling.len() + 1];
    for (cell, l, w) in cut.walls() {
        area[on_film(cell, l)] += w.area.to_si();
    }
    let mut walls = vec![pantometry::thermal::Wall::Insulated];
    for (n, cool) in cooling.iter().enumerate() {
        let site = format!("{name}/cooling[{n}]");
        let measured = area[n + 1];
        if measured <= 0.0 {
            return Err(format!(
                "{site}: no surface of {name}'s parts faces out of {} in the grid's outer layer of \
                 cells{}, so the film it states would cool nothing and the block would run \
                 insulated",
                cool.face.spelled(),
                if cool.from.is_some() {
                    format!(" under {:?}..{:?}", films[n].lo, films[n].hi)
                } else {
                    String::new()
                }
            ));
        }
        let stated = cool.area_cm2 * 1e-4;
        if (stated - measured).abs().is_nan() || (stated - measured).abs() > 1e-9 * measured {
            return Err(format!(
                "{site}: states {} cm², and the surface it names measures {} cm² — a cut block's \
                 film acts on the surface itself, so state the area it measures",
                cool.area_cm2,
                measured * 1e4
            ));
        }
        walls.push(pantometry::thermal::Wall::Film {
            ambient: Temperature::celsius(cool.ambient_c),
            w_per_m2_k: cool.convection_w_per_m2_k,
            emissivity,
        });
    }
    let geometry =
        pantometry::cut::geometry_relabelled(&cut, on_film).map_err(|e| format!("{name}: {e}"))?;
    let mut solid = pantometry::thermal::CutSolid::new(
        &geometry,
        &substance,
        &walls,
        Temperature::celsius(*initial_c),
    )
    .map_err(|e| format!("{name}: {e}"))?
    .named(name.clone());

    for (n, d) in dissipation.iter().enumerate() {
        let site = format!("{name}/dissipation[{n}]");
        let empty = (0..3).any(|a| d.to[a] <= d.from[a]);
        let outside = (0..3).any(|a| d.to[a] > cells[a]);
        if empty || outside {
            return Err(format!(
                "{site}: {:?}..{:?} selects no cells of a {}x{}x{} block; `to` is one past the \
                 last cell, so a single cell is `to = from + 1`",
                d.from, d.to, cells[0], cells[1], cells[2]
            ));
        }
        let inside = |i: usize, j: usize, k: usize| {
            let p = [i, j, k];
            (0..3).all(|a| p[a] >= d.from[a] && p[a] < d.to[a])
        };
        solid = solid
            .dissipating(Power::from_si(d.watts), inside)
            .map_err(|e| format!("{site}: {e}"))?;
    }

    // What the cut made of the parts, for a person reading `--check`.
    let films: String = cooling
        .iter()
        .enumerate()
        .map(|(n, c)| {
            format!(
                "; cooling[{n}] {} cm² on {}",
                area[n + 1] * 1e4,
                c.face.spelled()
            )
        })
        .collect();
    log.notes.push(format!(
        "{name}: cut from {} part(s) at {cell_mm} mm — {} nodes, {} cells merged into a \
         neighbour, {:.4} cm³ solid and {:.4} cm² of surface{films}",
        parts.len(),
        solid.nodes(),
        solid.merged(),
        cut.volume().to_si() * 1e6,
        cut.area().to_si() * 1e4,
    ));
    Ok(Box::new(solid))
}

/// One designed part filled into a [`DomainSpec::Block`] from a mesh.
///
/// # An STL is read as millimetres, and this is the way an assembly goes wrong
///
/// The format is unitless and every CAD tool writes millimetres, so that is what
/// `Mesh::from_stl` reads. A file exported in metres arrives a **thousand times too small** and
/// voxelises to no cells at all, which this format refuses — but the refusal says the meshes
/// may be smaller than a cell, and the reason it is usually right is this one.
///
/// # Where a part sits is what its own file says
///
/// An STL carries absolute coordinates, so two parts exported from one assembly land where the
/// assembly put them, in the block's own axes. There is no offset here to get wrong and no pose:
/// `poses` places a **domain**, and every part of an assembly is inside one domain.
///
/// A part whose mesh reaches outside the block's cells is **refused with both boxes named**,
/// rather than cropped. A part with its corner cut off runs, audits, renders and answers about a
/// different shape.
///
/// # What the cell size costs, and why the report is printed
///
/// Voxelising is where a designed shape meets a grid, and the thing with no symptom is *how much
/// of the shape survives*: a 0.5 mm rib at 2 mm cells is not a thin rib, it is gone, and the
/// simulation runs perfectly well without it. `--check` prints the [`pantometry::shape::Loss`]
/// for every part — volume error, the share of the volume in boundary cells, runs one or two
/// cells thick, and rows the rasteriser could not decide — because a number nobody sees is a
/// number nobody acts on.
///
/// # The file is read from disk, and a browser has no disk
///
/// `stl` is a path, resolved when the scene is built. That works for the CLI and the native
/// editor and **fails in the browser**, where there is no filesystem and the error says which
/// file it could not find. Stated here rather than discovered: a page that wants geometry has to
/// carry it, and that is a format decision this key does not make.
///
/// # Relative to the scene, not to the terminal
///
/// A relative `stl` is resolved **beside the scene file** — see [`Beside`], which is what the
/// CLI and the editor build. It was resolved against the working directory until the first
/// scene shipped with a part in it, and that scene then ran from exactly one directory: from
/// the repository root, and from its *own* directory, it failed with an error naming a path
/// nobody had typed. A document that refers to a file beside it should not care where the
/// reader is standing.
///
/// ```json
/// "parts": [
///   { "stl": "bracket.stl", "material": "aluminium" },
///   { "stl": "insert.stl",  "material": "copper" },
///   { "stl": "bracket.stl", "material": "aluminium",
///     "turns": [{ "axis": [0.0, 0.0, 1.0], "degrees": 180.0 }], "at_mm": [120.0, 40.0, 0.0] }
/// ]
/// ```
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PartSpec {
    /// Path to a binary or ASCII STL, relative to the scene file that names it.
    pub stl: String,
    /// What the part is made of: a catalogue name or one of [`Scene::materials`].
    pub material: String,
    /// Turns, applied in order, each about a world axis through the **file's origin** — the point
    /// a CAD tool draws a part about. Absent is none. The same turns a [`ShapeSpec`] takes, through
    /// the same function, so a right angle is exact.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub turns: Vec<Turn>,
    /// Where the file's origin goes, in millimetres, after the turns. Absent is where it is.
    ///
    /// **What lets one file be two parts**: the same bracket at two places is the same STL named
    /// twice with two `at_mm`, where before it was two files that had to be kept the same.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub at_mm: Option<[f64; 3]>,
}

impl PartSpec {
    /// The part as it sits in the assembly: the STL in `bytes` read, turned and moved.
    ///
    /// **The one place a part is placed**, and the builder and every picture of it call it: the
    /// cells and the surface drawn over them have to agree to the bit, and two copies of a
    /// placement is how they come to disagree by one.
    pub fn placed(&self, bytes: &[u8]) -> Result<pantometry::shape::Mesh, String> {
        let mut mesh =
            pantometry::shape::Mesh::from_stl(bytes).map_err(|e| format!("{}: {e}", self.stl))?;
        for (n, t) in self.turns.iter().enumerate() {
            let [x, y, z] = t.axis;
            mesh = mesh
                .turned(glam::DVec3::new(x, y, z), t.degrees)
                .map_err(|e| format!("turns[{n}]: {e}"))?;
        }
        if let Some([x, y, z]) = self.at_mm {
            mesh = mesh
                .moved(LengthVec::from_si(glam::DVec3::new(x, y, z) * 1e-3))
                .map_err(|e| format!("at_mm: {e}"))?;
        }
        Ok(mesh)
    }
}

/// One designed part after it met the grid: the measurement, not the sentence about it.
///
/// `--check` has printed a [`pantometry::shape::Loss`] per part since parts existed, and a
/// printed number is a number somebody has to read. This is the same measurement in a shape a
/// program can judge, which is what [`crate::verify`] turns into a finding — the difference
/// between reporting rasterisation loss and *failing* on it.
#[derive(Clone, Debug)]
pub struct Rasterised {
    /// Where in the scene this part was stated: `"block/parts[0]"`, or `"block/shapes[0]"`.
    pub site: String,
    /// What it was made from: the STL as the scene spelled it, or a [`ShapeSpec`]'s shape —
    /// `"sphere"`. A void shape fills nothing and has no entry.
    pub source: String,
    /// The cell it was rasterised onto, in millimetres — the number a caller would change.
    pub cell_mm: f64,
    /// Cells the part filled. **Zero is the failure with no symptom**: the part is not coarse,
    /// it is absent, and only [`World::build`]'s all-parts-empty refusal catches the case where
    /// *every* part vanished. One of several is silent.
    pub filled: usize,
    /// What the grid could not hold, as [`pantometry::shape::Voxels::loss`] measured it.
    pub loss: pantometry::shape::Loss,
}

/// What building a scene recorded on the way, for the two readers a build has.
///
/// [`BuildLog::notes`] is prose for a person; [`BuildLog::rasterised`] is measurement for a
/// check. Both come out of the same construction rather than one being re-derived from the
/// other, because a second rasterisation to verify the first would be a second implementation
/// of the thing under test.
#[derive(Debug, Default)]
pub struct BuildLog {
    /// Dismissals and reports, as `--check` prints them — see [`World::notes`].
    pub notes: Vec<String>,
    /// One entry per designed part, in the order the scene states them.
    pub rasterised: Vec<Rasterised>,
}

/// How a face of a structure is held.
///
/// The distinction is not decoration and it changes the answer by a factor: a **clamp** holds all
/// three components, a **roller** holds only the one normal to the face. A bar between two rollers
/// cannot lengthen and is free to fatten, which is what "held along one axis" means and gives
/// `σ = −Eε₀`; the same bar between two clamps also has its ends held sideways, and comes out
/// **1.82 times** stiffer — a three-dimensional answer to a different question.
#[derive(Debug, Clone, Copy, serde::Serialize, serde::Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Hold {
    /// All three components held: a built-in support.
    Clamp,
    /// Only the normal component held: a symmetry plane, or a surface it can slide along.
    Roller,
}

/// How a [`DomainSpec::Structure`] reads its strain.
///
/// ```json
/// "kinematics": "finite"
/// ```
///
/// `"small"` is `ε = ½(∇u + ∇uᵀ)` and Hooke's law, the linear body every structure was before
/// this key: right while every displacement gradient is small, and wrong past that in a way the
/// answer does not show — a rigid turn reads as a strain. `"finite"` is `pantometry-elastic`'s
/// [`Kinematics::Finite`](pantometry::elastic::Kinematics::Finite): `F = I + ∇u` and the
/// compressible neo-Hookean solid of each element's material, right at any turn and any stretch an
/// element survives, solved by dynamic relaxation rather than conjugate gradients, and so slower.
///
/// # What a finite body cannot carry yet
///
/// `plastic`, `creep`, and a temperature through `follows` are each an additive split of the
/// strain, a small-strain statement, and a finite body needs its own. Each is **refused by name**
/// rather than mixed in: `follows` by its own key, `plastic` by the library's words with the key
/// beside them. `creep` and `fatigue` each need `follows`, so the refusal a person sees for either
/// is `follows`'s.
///
/// # A pressure on a finite body is a dead load
///
/// `pressed` is a force per unit of the face's **drawn** area, along its **drawn** normal: the
/// nominal stress. It does not turn with the face, and its total does not grow or shrink with the
/// face's area. A face that stays square to it and does not change its area — a bar on rollers
/// pressed along its length — carries the same load either way. Any other face is carrying a
/// load that does not follow it.
///
/// And a dead load can be carried in a way a pressure cannot. Measured on a rubber bar on three
/// rollers (`tests/a_structure_stretched_far.rs`): pressed along its length at half its modulus,
/// it shortens to the closed form's 0.671 of its length; at two and a half times its modulus, it
/// is found turned half a turn through its own supports and stretched 7.27 times, the same load
/// now a pull. Both are equilibria of what was stated. The solve goes the whole way at once
/// rather than along the load, so nothing says which one it finds.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum KinematicsSpec {
    /// The linear body.
    #[default]
    Small,
    /// The neo-Hookean body, at any turn and stretch.
    Finite,
}

impl KinematicsSpec {
    /// Whether this is the small-strain body, which a scene need not state.
    pub fn is_small(&self) -> bool {
        *self == KinematicsSpec::Small
    }
}

/// How each element of a [`DomainSpec::Structure`] integrates its volume change.
///
/// ```json
/// "formulation": "mean-dilatation"
/// ```
///
/// `"full"` integrates it at every Gauss point, and near incompressibility, a Poisson's ratio
/// approaching ½, that **locks**: the element cannot bend without changing volume somewhere, so it
/// barely bends. `"mean-dilatation"` takes each element's volume change as its mean and its shape
/// change point by point. Small, that is the B-bar element, and finite it is F-bar.
/// `pantometry-elastic` measured pure bending at `ν = 0.499` on four elements a side: 3.627 times
/// the closed form's energy under `"full"`, 1.0121 times under `"mean-dilatation"`. A uniform
/// strain reads the same under either.
///
/// A material that `plastic` or `creep` names takes the mean dilatation whatever this says,
/// because flow keeps volume.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum FormulationSpec {
    /// Every Gauss point's own volume change.
    #[default]
    Full,
    /// Each element's mean volume change.
    MeanDilatation,
}

impl FormulationSpec {
    /// Whether this is the full integration, which a scene need not state.
    pub fn is_full(&self) -> bool {
        *self == FormulationSpec::Full
    }
}

/// A crack on a face of a [`DomainSpec::Structure`], and the toughness it grows against.
///
/// ```json
/// "crack": { "face": "z-min", "toward": "x", "length_mm": 1.0, "toughness_j_per_m2": 70.0 }
/// ```
///
/// `pantometry-elastic`'s [`Block::crack`](pantometry::elastic::Block::crack). The face is a
/// **symmetry plane** — the body is half of one symmetric about it — and the crack opens on it in
/// mode I: the face is held as a roller from the crack's front on and let go behind it. It runs
/// along `toward` from the face's low end, `length_mm` long and straight across the body's width.
/// Its front stands on a line of nodes, so the length is a whole number of cells. It is written in
/// millimetres so that the doubled grid `verify` builds has the same crack.
///
/// The body reads the **energy release rate** at the front by crack closure. It is among the
/// body's readings in joules per square metre of the whole symmetric body's crack: what that body
/// would give up per unit area if the crack grew. Given `toughness_j_per_m2`, the material's
/// critical rate `G_c`, the crack **grows by Griffith's criterion** after every solve, at the build
/// and after every window: while `G ≥ G_c` its front moves a cell and the body is solved again.
/// What the growth released is the `fracture work` reading, and the ledger keeps it beside the
/// work the loads put in. Absent, the crack stays as it is drawn and is only read. Given `paris`
/// beside it, the crack also grows below its toughness by fatigue, through the cycles the scene
/// says the build's loads are put through: see [`ParisSpec`].
///
/// The front moves a whole cell at a time, so it stops at the first node where `G < G_c`, up to a
/// cell past where a front free to stop anywhere would.
///
/// # What stops a run
///
/// A front that reaches the last node it may stand at with `G` still at least `G_c` has **run
/// through the body**. The run stops there, by name, with the length the crack reached. Whatever
/// came after it would be read on a body that the library still solves as whole, joined by its
/// last bonded cell. A solve that does not converge after a cell of growth stops the run as any
/// structure that cannot be solved does. And a crack whose faces the solve has moved **through**
/// the plane — a layer heated between clamps, a face pressed toward it — stops the run with how
/// far: a shut crack presses its faces together, which this crack does not model, and the closing
/// force and the opening, each reversed, would read the open crack's `G`.
///
/// # What is refused
///
/// - a `held` entry on the crack's own face: the crack holds that face itself, and a clamp there
///   would also hold the crack's faces in their own plane, which is not a free crack;
/// - a clamp on a face the crack's face meets, other than the far end along `toward`: at the
///   mouth it pins the crack shut, and on a side the front ends at it adds its own force to the
///   one that holds the front. A roller holds only its own face's normal, and is the plane-strain
///   support across the width;
/// - `plastic`, `creep` and kinematics `"finite"`: such a body releases energy that is not its
///   elastic energy alone, so its `G` is not the quantity a toughness is compared with;
/// - `toward` the face's own normal; a length that is not a positive whole number of cells, or that
///   puts the front at the body's far edge;
/// - a toughness that is not positive and finite.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CrackSpec {
    /// The face it opens on, a symmetry plane of the whole body.
    pub face: FaceSpec,
    /// The axis it runs along, from the face's low end.
    pub toward: AxisSpec,
    /// How long it is, in millimetres: a whole number of the structure's cells.
    pub length_mm: f64,
    /// The critical energy release rate it grows against, J/m². Absent, it does not grow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub toughness_j_per_m2: Option<f64>,
    /// A fatigue law it also grows by, and how many cycles of the build's loads it is put
    /// through. Absent, it grows only at its toughness. See [`ParisSpec`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paris: Option<ParisSpec>,
}

/// A crack's growth by fatigue, Paris's law in the energy release rate, and the cycles it is
/// grown through.
///
/// ```json
/// "paris": { "coefficient": 3.0e-15, "exponent": 4.0, "cycles": 100000.0 }
/// ```
///
/// [`Paris`](pantometry::elastic::Paris): `da/dN = C G_maxᵐ`, `coefficient` `C` in metres a cycle
/// per `(J/m²)ᵐ` and `exponent` `m`. **A cycle is the build's loads taken on and off**, every one
/// of them, the stress-free strain of a structure that follows a block included: a bond line
/// cooled from its cure and warmed back to it, the load ratio zero the law is for. At the build,
/// after the first solve, the crack is grown through `cycles` of them by
/// [`Block::grow_crack_by_cycles`](pantometry::elastic::Block::grow_crack_by_cycles), a whole cell
/// at a time for the cycles each takes. Where its `G` reaches the toughness the next peak runs it
/// by Griffith's criterion, and the cycles left go on from where that arrests. Only at the build:
/// a later window's solve grows the crack by Griffith alone, since what it holds is not a cycle
/// the scene has said it repeats.
///
/// The cycles the crack grew through are the `fatigue cycles` reading: all of them, or as many as
/// paid for whole cells, the remainder short of the next cell's cost. A crack run through the body
/// stops the run as one Griffith runs through does, with the cycles it took in the words.
///
/// # What is refused
///
/// - a law with no `toughness_j_per_m2` beside it: the law leaves out the rise toward the
///   toughness, and without one nothing would hand the crack to Griffith where it is reached;
/// - a `coefficient` or `exponent` that is not positive and finite, and `cycles` that are not.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ParisSpec {
    /// `C`, in metres a cycle per `(J/m²)ᵐ`.
    pub coefficient: f64,
    /// `m`.
    pub exponent: f64,
    /// How many cycles of the build's loads the crack is grown through.
    pub cycles: f64,
}

/// Put `c` on `body`, a structure `name` of `cell_mm` cells held by `held`, or say why it cannot
/// be. `carried` names the keys this body states that a crack's energy release rate cannot be
/// read beside.
fn crack_body(
    body: &mut pantometry::elastic::Block,
    c: &CrackSpec,
    name: &str,
    cell_mm: f64,
    held: &[HeldSpec],
    carried: &[&str],
) -> Result<(), String> {
    let site = format!("{name}/crack");
    if !carried.is_empty() {
        return Err(format!(
            "{site}: a crack grows by the elastic energy its body releases, and a body with {} \
             releases energy it does not hold elastically as well, so its energy release rate is \
             not the quantity a toughness is compared with",
            carried.join(" or ")
        ));
    }
    if let Some(h) = held.iter().find(|h| h.face == c.face) {
        return Err(format!(
            "{site}: {} is also held, as a {}, and the crack holds that face itself: a roller \
             from its front on and nothing behind it. Leave it out of `held`",
            c.face.spelled(),
            match h.how {
                Hold::Clamp => "clamp",
                Hold::Roller => "roller",
            }
        ));
    }
    // NaN spelled out rather than folded into a negated comparison.
    if c.length_mm.is_nan() || c.length_mm <= 0.0 || c.length_mm.is_infinite() {
        return Err(format!(
            "{site}: length_mm must be positive and finite, got {}",
            c.length_mm
        ));
    }
    if let Some(t) = c.toughness_j_per_m2 {
        if t.is_nan() || t <= 0.0 || t.is_infinite() {
            return Err(format!(
                "{site}: toughness_j_per_m2 must be positive and finite, got {t}"
            ));
        }
    }
    if let Some(p) = &c.paris {
        if c.toughness_j_per_m2.is_none() {
            return Err(format!(
                "{site}: paris grows a crack below its toughness and leaves out the rise toward \
                 it, so it needs toughness_j_per_m2 beside it, where Griffith takes the crack over"
            ));
        }
        if pantometry::elastic::Paris::new(p.coefficient, p.exponent).is_none() {
            return Err(format!(
                "{site}/paris: coefficient and exponent must be positive and finite, got {} and {}",
                p.coefficient, p.exponent
            ));
        }
        if p.cycles.is_nan() || p.cycles <= 0.0 || p.cycles.is_infinite() {
            return Err(format!(
                "{site}/paris: cycles must be positive and finite, got {}",
                p.cycles
            ));
        }
    }
    let (normal, _) = c.face.normal();
    let (along, _) = c.toward.split();
    // A clamp on a face the crack's face meets holds the edge they share along the crack's normal
    // too: at the mouth it pins the crack shut, and on a side the front ends at it adds its force
    // to the one that holds the front, which `energy_release_rate` reads. Only the far end along
    // the crack, which the front never reaches, may be clamped.
    if let Some(h) = held.iter().find(|h| {
        let (axis, high) = h.face.normal();
        h.how == Hold::Clamp && axis != normal && !(axis == along && high)
    }) {
        let (axis, _) = h.face.normal();
        let which = if axis == along {
            "its mouth, shutting it there"
        } else {
            "a side its front ends at, which adds its own force to the one that holds the front"
        };
        return Err(format!(
            "{site}: {} is clamped, and it meets the crack's face at {which}. A roller there \
             holds only that face's own normal",
            h.face.spelled()
        ));
    }
    // A length typed in millimetres over a cell typed in millimetres is a few ulps from the whole
    // number it means — 0.3 / 0.1 is 2.9999999999999996 — and a length a person means as another
    // is a visible fraction of a cell, so a part in a billion tells the two apart. A length under
    // half a cell rounds to none and fails here too, since nothing is within a part in a billion
    // of zero.
    let cells = c.length_mm / cell_mm;
    let whole = cells.round();
    if (cells - whole).abs() > 1e-9 * whole {
        return Err(format!(
            "{site}: a crack's front stands on a line of nodes, so its length is a whole number \
             of cells, and {} mm is {cells} cells of {cell_mm} mm",
            c.length_mm
        ));
    }
    let axis = ["x", "y", "z"];
    if along == normal {
        return Err(format!(
            "{site}: a crack on {} runs in that face, and {} is the face's normal",
            c.face.spelled(),
            axis[along]
        ));
    }
    let face = match c.face {
        FaceSpec::XMin => pantometry::elastic::Face::XLow,
        FaceSpec::XMax => pantometry::elastic::Face::XHigh,
        FaceSpec::YMin => pantometry::elastic::Face::YLow,
        FaceSpec::YMax => pantometry::elastic::Face::YHigh,
        FaceSpec::ZMin => pantometry::elastic::Face::ZLow,
        FaceSpec::ZMax => pantometry::elastic::Face::ZHigh,
    };
    let toward = match c.toward {
        AxisSpec::X => pantometry::elastic::Axis::X,
        AxisSpec::Y => pantometry::elastic::Axis::Y,
        AxisSpec::Z => pantometry::elastic::Axis::Z,
    };
    if !body.crack(face, toward, whole as usize) {
        let (nx, ny, nz) = body.elements();
        return Err(format!(
            "{site}: {} mm is {whole} cells, which puts the front at or past the body's far edge \
             along {}, {} cells away: a crack through it",
            c.length_mm,
            axis[along],
            [nx, ny, nz][along]
        ));
    }
    Ok(())
}

/// The run's refusal of a structure whose crack the last solve shut, its faces moved through the
/// plane they open on, by how far. See [`CrackSpec`].
fn shut(body: &pantometry::elastic::Block, name: &str) -> Result<(), Violation> {
    match body.crack_overlap() {
        Some(through) => Err(Violation::at(
            name,
            "crack shut: its faces moved through the plane it opens on, into the half of the \
             body across it, which a crack pressed together does not do and this one does not \
             model; the most a node went through, m",
            through.to_si(),
        )),
        None => Ok(()),
    }
}

/// The run's refusal of a structure whose crack ran through it, `cycles` into its fatigue if it
/// was being cycled, and by the cycles themselves if `by_fatigue`, rather than by Griffith's
/// criterion. See [`CrackSpec`] and [`ParisSpec`].
fn run_through(
    body: &pantometry::elastic::Block,
    name: &str,
    cycles: Option<f64>,
    by_fatigue: bool,
) -> Violation {
    let after = cycles.map_or(String::new(), |n| format!(" after {n} cycles of fatigue,"));
    // A crack the cycles carried to the last node got there below its toughness, a cell at a
    // time, and saying "still at the toughness" of it would be false.
    let how = if by_fatigue {
        "grown by them a cell at a time"
    } else {
        "with the energy release rate still at the toughness"
    };
    Violation::at(
        name,
        format!(
            "crack run through the body:{after} its front reached the last node it can stand at \
             {how}, and what follows would be read on a body solved as whole; the crack length \
             reached, m"
        ),
        body.crack_length().map_or(f64::NAN, |l| l.to_si()),
    )
}

/// The run's refusal of a structure that would not solve after its crack grew a cell.
///
/// The library's contract, kept, and not a measured path: the tolerance is the one the solve
/// before it just met, and no scene has been found whose next cell fails it.
fn unsolved_after_growth(body: &pantometry::elastic::Block, name: &str) -> Violation {
    Violation::at(
        name,
        "equilibrium not reached after the crack grew a cell; the residual it stopped at",
        body.residual(),
    )
}

/// The run's refusal of a solved, cracked structure whose `G` cannot be read. `CrackSpec` refused
/// every body whose `G` is not the elastic one, so this is a body the format did not expect.
fn unreadable(body: &pantometry::elastic::Block, name: &str) -> Violation {
    Violation::at(
        name,
        "energy release rate unreadable on a solved, cracked body, so its crack cannot be grown; \
         the crack length, m",
        body.crack_length().map_or(f64::NAN, |l| l.to_si()),
    )
}

/// Grow `body`'s crack by Griffith's criterion against `gc`, or say why the run stops. `cycles`
/// is how far into its fatigue it is, for the words, if it is being cycled.
fn griffith(
    body: &mut pantometry::elastic::Block,
    name: &str,
    gc: pantometry::elastic::EnergyReleaseRate,
    cycles: Option<f64>,
) -> Result<(), Violation> {
    use pantometry::elastic::Growth;
    match body.grow_crack(gc, 1e-10) {
        Some(Growth::Arrested { .. }) => Ok(()),
        Some(Growth::Severed { .. }) => Err(run_through(body, name, cycles, false)),
        Some(Growth::Unsolved { .. }) => Err(unsolved_after_growth(body, name)),
        None => Err(unreadable(body, name)),
    }
}

/// Grow `body`'s crack through `p`'s cycles against `gc`, handing it to Griffith wherever its `G`
/// reaches the toughness, and return the cycles it grew through. See [`ParisSpec`].
fn cycle(
    body: &mut pantometry::elastic::Block,
    name: &str,
    p: &ParisSpec,
    gc: pantometry::elastic::EnergyReleaseRate,
) -> Result<f64, Violation> {
    use pantometry::elastic::Cycled;
    // `crack_body` refused a law that is none.
    let law = pantometry::elastic::Paris::new(p.coefficient, p.exponent)
        .expect("CrackSpec refused a Paris law that is not one");
    let mut spent = 0.0;
    loop {
        // Never below zero: a cell is grown only where what it takes fits in what is left.
        match body.grow_crack_by_cycles(law, p.cycles - spent, gc, 1e-10) {
            Some(Cycled::Spent { cycles, .. }) => return Ok(spent + cycles),
            // Arrested, its `G` is below the toughness again, so the next call grows by cycles
            // or is spent: each turn of this loop moves the front or ends it.
            Some(Cycled::Critical { cycles, .. }) => {
                spent += cycles;
                griffith(body, name, gc, Some(spent))?;
            }
            Some(Cycled::Severed { cycles, .. }) => {
                return Err(run_through(body, name, Some(spent + cycles), true))
            }
            Some(Cycled::Unsolved { .. }) => return Err(unsolved_after_growth(body, name)),
            // The library restores the body as it was and says the next cell would shut, which
            // this crack does not model: the run stops, as it does on a crack the solve shut.
            // Not a measured path; the library's own tests name it unreached.
            Some(Cycled::Shut { cycles, .. }) => {
                return Err(Violation::at(
                    name,
                    format!(
                        "crack would shut a cell on, after {} cycles of fatigue: its faces would \
                         move through the plane it opens on, which this crack does not model; \
                         the crack length, m",
                        spent + cycles
                    ),
                    body.crack_length().map_or(f64::NAN, |l| l.to_si()),
                ))
            }
            None => return Err(unreadable(body, name)),
        }
    }
}

/// A face of a structure that is held, and how.
///
/// ```json
/// "held": [
///   { "face": "z-min", "as": "clamp" },
///   { "face": "x-min", "as": "roller" }
/// ]
/// ```
///
/// **A structure with nothing held cannot be solved**, and is refused rather than returning a
/// number: an elliptic system with no support has six rigid-body modes, the operator is singular
/// along them, and a solver asked for a displacement would answer with whatever the iteration
/// happened to drift into. Three rollers on three faces meeting at a corner is the minimum, and
/// leaves a body free to change size in every direction.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct HeldSpec {
    /// Which face. Same spelling as [`FaceSpec`].
    pub face: FaceSpec,
    /// Clamp or roller.
    #[serde(rename = "as")]
    pub how: Hold,
}

/// A material of a structure that flows past its yield strength.
///
/// ```json
/// "plastic": [ { "material": "sac305", "hardening_mpa": 0.0 } ]
/// ```
///
/// J2 plasticity with linear isotropic hardening, `pantometry-elastic`'s `Yield`: the material's
/// own `yield_strength`, and `hardening_mpa` the slope of its strength against its equivalent
/// plastic strain — zero is a material that flows at its yield strength and no further. No rate:
/// a solder above 0.6 of its melting point in kelvin — SAC305 at room temperature — also creeps,
/// which is [`CreepSpec`]'s, and a material may be named by both.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PlasticSpec {
    /// The material, by the name the scene's `materials` or the catalogue gives it. It has to be
    /// one this body is made of and one that states a yield strength.
    pub material: String,
    /// How its strength rises as it flows, in megapascals per unit equivalent plastic strain.
    pub hardening_mpa: f64,
}

/// A material of a structure that creeps.
///
/// ```json
/// "creep": [ { "material": "sac305", "rate_at_1_mpa_per_s": 1.304e-5, "exponent": 6.41,
///              "activation_kj_per_mol": 54.041 } ]
/// ```
///
/// Norton's power law with an Arrhenius factor, `pantometry-elastic`'s `Creep`:
///
/// ```text
///   dε̄c/dt = rate_at_1_mpa_per_s · (q / 1 MPa)^exponent · exp(−activation / RT)
/// ```
///
/// `q` the von Mises stress, `T` the temperature of the block cell the element sits on. The
/// coefficient is stated at 1 MPa rather than as Norton's `A` in `Pa⁻ⁿ s⁻¹`, which for a solder is
/// of order `10⁻⁴⁴` — the same law, written in numbers a person can check against a paper.
/// Steady-state creep only: no primary transient and no damage.
///
/// # When it creeps
///
/// The structure is quasi-static, and its step is a backward-Euler step of creep through the
/// coupling window at the load it **starts** the window with — the block's temperature, and the
/// strain it implies, from the window before. The re-solve that follows the window then takes the
/// new strain at no time. A first-order split, the order of the backward-Euler step itself: a
/// finer window converges on the coupled answer, and that is a test.
///
/// An element over a cell the block left void has no temperature, as it has no thermal strain;
/// it creeps at `reference_c`, the temperature that zero thermal strain means.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CreepSpec {
    /// The material, by the name the scene's `materials` or the catalogue gives it. It has to be
    /// one this body is made of.
    pub material: String,
    /// The equivalent creep strain rate per second at a von Mises stress of 1 MPa, before the
    /// temperature's factor: Norton's coefficient in `MPa⁻ⁿ s⁻¹`.
    pub rate_at_1_mpa_per_s: f64,
    /// The stress exponent `n`, one or more.
    pub exponent: f64,
    /// The activation energy `Q`, in kilojoules per mole.
    pub activation_kj_per_mol: f64,
}

/// A fatigue life for one material of a structure: the creep work each cycle does in it, averaged
/// over every element made of it, put through an energy-based law.
///
/// ```json
/// "fatigue": { "material": "sac305", "law": "syed-snagcu", "cycle_s": 60.0 }
/// ```
///
/// # What is read
///
/// At the start of the run and at every `cycle_s` after it, the creep work each element of
/// `material` has accepted, [`Block::creep_work_at`](pantometry::elastic::Block::creep_work_at).
/// A cycle's `ΔW` is the change across it, summed over those elements and divided by their volume:
/// the material's mean work density. An energy-based law is fitted to a mean over some volume of
/// the joint — Darveaux's and Syed's over a band along the interface where the crack runs — and
/// matching that volume is the reader's: a mean over **every** element of the material takes in
/// bulk that works less than that band, so its `ΔW` is the smaller and its life the longer, and a
/// layer one element thick has no band to take. The element that did the most is reported beside
/// it and is **not** what the life is read from — at a corner the stress is singular and one
/// element's work moves with the mesh.
///
/// The material is the one the body holds: the elements written as `material` give its elastic
/// constants, and every element with those is read, the way the `creep` key gives the body its
/// law.
///
/// # One life for each joint
///
/// ```json
/// "fatigue": { "material": "sac305", "law": "zhang-snagcu", "cycle_s": 60.0,
///              "joints": [ { "name": "chip 1", "from": [4, 2, 5], "to": [14, 12, 6] },
///                          { "name": "chip 2", "from": [19, 2, 5], "to": [29, 12, 6] } ] }
/// ```
///
/// **A mean over three joints is the life of none of them.** A module fails when its worst joint
/// does, and the work under a hot die averaged with the work under two cooler ones reads a life
/// longer than the hot one has. `joints` names boxes of elements, and each is read as a body of
/// its own: the material's elements inside its box, their mean, the worst of them and a life. A box
/// can also be the band along an interface a law was fitted over. Elements of the material in no
/// box are read by nothing, and the build says how many there are. Without `joints` every element
/// of the material is one joint.
///
/// **What work is counted is the law's.** Syed's, `syed-snagcu`, counts creep work only, because
/// it is a creep law: its `ΔW` is the creep energy density of a constitutive model in which creep
/// is the only inelastic strain. The plastic work the same elements did is reported beside it,
/// per cycle, so a body that also flows shows how much of its inelastic work the life does not
/// count. `zhang-snagcu` counts both, each a damage of its own, and is the law for a body whose
/// solder both yields and creeps — the model it was fitted with.
///
/// **From the last cycle the run completes.** The first cycle of a body that has never been
/// loaded does different work from the ones after it, so the life is read from the last, and every
/// cycle's work is reported so whether it had stopped changing can be seen. A run of fewer than
/// two cycles is refused: there would be no second cycle to compare the first with.
///
/// # Refused
///
/// - A structure that does not `follow` a block, or a `material` this body's `creep` key does not
///   name — every cycle would read no work and the life would be infinite, which is the answer of
///   a solder that cannot creep and not of this one.
/// - A `cycle_s` that is not a positive number, that does not begin a step of the scene's own
///   window, or that the run does not complete twice.
/// - A joint with no name, or with another's; one whose box holds no element or reaches past the
///   body; and one with no element of the material in it.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct FatigueSpec {
    /// The material whose life is read, by the name the scene's `materials` or the catalogue
    /// gives it. It has to be one this body's `creep` key names.
    pub material: String,
    /// The law that turns a cycle's work density into cycles to failure.
    pub law: FatigueLaw,
    /// The period of the load the body repeats, in seconds — a power cycle's on and off together.
    pub cycle_s: f64,
    /// The joints to read a life of, each by itself. Empty reads one over the whole material.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub joints: Vec<JointSpec>,
}

/// One joint a [`FatigueSpec`] reads a life of: a name, and the box of elements it is in.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct JointSpec {
    /// What its life is reported under.
    pub name: String,
    /// The first element of the box, inclusive.
    pub from: [usize; 3],
    /// One past the last element, so a single element is `to = from + 1`.
    pub to: [usize; 3],
}

impl JointSpec {
    /// Whether the box holds element `p`.
    fn holds(&self, p: [usize; 3]) -> bool {
        (0..3).all(|a| p[a] >= self.from[a] && p[a] < self.to[a])
    }
}

/// An energy-based fatigue law, by name.
#[derive(Debug, Clone, Copy, serde::Serialize, serde::Deserialize, PartialEq, Eq)]
pub enum FatigueLaw {
    /// Syed's for SnAgCu solder joints, `N_f = (0.0019 ΔW)^(−1)` with `ΔW` in MPa: see
    /// [`EnergyLife::syed_snagcu`](pantometry::elastic::EnergyLife::syed_snagcu).
    #[serde(rename = "syed-snagcu")]
    SyedSnagcu,
    /// Zhang, Dasgupta and Haswell's energy partitioning for SnAgCu, the plastic and the creep work
    /// each a damage and the damages added: see
    /// [`PartitionedLife::zhang_snagcu`](pantometry::elastic::PartitionedLife::zhang_snagcu). The
    /// law for a body that both yields and creeps, which is the model it was fitted with.
    #[serde(rename = "zhang-snagcu")]
    ZhangSnagcu,
}

impl FatigueLaw {
    /// The name a scene gives it.
    pub fn spelled(&self) -> &'static str {
        match self {
            FatigueLaw::SyedSnagcu => "syed-snagcu",
            FatigueLaw::ZhangSnagcu => "zhang-snagcu",
        }
    }

    /// Whether the life counts the plastic work a cycle does. Syed's is a creep law and counts
    /// only creep; the partitioned law counts both.
    pub fn counts_plastic(&self) -> bool {
        match self {
            FatigueLaw::SyedSnagcu => false,
            FatigueLaw::ZhangSnagcu => true,
        }
    }

    /// The cycles to failure of a cycle that did `creep` and `plastic` work a unit volume, in
    /// `J/m³`, by this law — which for Syed's reads the creep alone. `None` for a work the law
    /// refuses.
    pub fn cycles(&self, creep: f64, plastic: f64) -> Option<f64> {
        let (creep, plastic) = (
            pantometry::units::Pressure::from_si(creep),
            pantometry::units::Pressure::from_si(plastic),
        );
        match self {
            FatigueLaw::SyedSnagcu => pantometry::elastic::EnergyLife::syed_snagcu().cycles(creep),
            FatigueLaw::ZhangSnagcu => {
                pantometry::elastic::PartitionedLife::zhang_snagcu().cycles(plastic, creep)
            }
        }
    }

    /// The work of a cycle this law reads, in `J/m³`: the creep for Syed's, both for the
    /// partitioned law. What [`Fatigue::unsettled`] compares from one cycle to the next.
    pub fn work(&self, cycle: &FatigueCycle) -> f64 {
        if self.counts_plastic() {
            cycle.creep + cycle.plastic
        } else {
            cycle.creep
        }
    }
}

/// What one cycle did in the material a [`FatigueSpec`] names. Work densities in `J/m³`, which
/// is pascals.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FatigueCycle {
    /// The creep work the cycle did in the material, over its volume: a `ΔW` the life is read
    /// from.
    pub creep: f64,
    /// The plastic work the same elements did in the cycle, over the same volume. Counted in the
    /// life by a law that [counts it](FatigueLaw::counts_plastic), and only reported beside it by
    /// one that does not.
    pub plastic: f64,
    /// The work density the law reads — [`FatigueLaw::work`] — of the element of the material the
    /// law gives the shortest life in the cycle, each element read from its own creep and plastic
    /// work. For Syed's that is the most creep; for the partitioned law the element with the
    /// largest `1/N_p + 1/N_c`, which need not have done the most of either.
    pub worst: f64,
    /// That element.
    pub worst_at: [usize; 3],
}

/// A structure's fatigue reading, or one of its joints': every cycle the run completed, and the
/// life the last one gives.
#[derive(Debug, Clone, PartialEq)]
pub struct Fatigue {
    /// The structure.
    pub structure: String,
    /// The joint, where the scene names [`joints`](FatigueSpec::joints); `None` for a life read
    /// over the whole material.
    pub joint: Option<String>,
    /// What it was asked of.
    pub spec: FatigueSpec,
    /// How many elements of the material it reads, and so how much volume `creep` is a mean over.
    pub elements: usize,
    /// Each completed cycle, in order.
    pub cycles: Vec<FatigueCycle>,
}

impl Fatigue {
    /// The cycles to failure the law gives for the last completed cycle's work densities. `None`
    /// before any cycle has completed, or for a density the law refuses.
    pub fn life(&self) -> Option<f64> {
        let last = self.cycles.last()?;
        self.spec.law.cycles(last.creep, last.plastic)
    }

    /// How far the last cycle's work density is from the one before it, as a fraction of the
    /// larger of the two: how far the work a cycle does had still to settle. The work the law
    /// reads — the creep for Syed's, creep and plastic for the partitioned law. `None` before two
    /// cycles; zero for two cycles of no work.
    pub fn unsettled(&self) -> Option<f64> {
        let n = self.cycles.len();
        if n < 2 {
            return None;
        }
        let law = self.spec.law;
        let (before, last) = (law.work(&self.cycles[n - 2]), law.work(&self.cycles[n - 1]));
        // Over the larger of the two, so a last cycle of no work is a whole cycle's change rather
        // than an infinity, and two of none have not moved.
        let scale = last.abs().max(before.abs());
        if scale == 0.0 {
            return Some(0.0);
        }
        Some((last - before).abs() / scale)
    }
}

/// Every cycle on a line of its own, then the life, in the units a reader of a solder law
/// writes: `ΔW` in MJ/m³, which is MPa. What the `verify` report and a CLI run print.
impl std::fmt::Display for Fatigue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "  {}", self.structure)?;
        if let Some(joint) = &self.joint {
            write!(f, " / {joint}")?;
        }
        writeln!(
            f,
            " — {:?} over {} elements, a cycle of {} s, {}",
            self.spec.material,
            self.elements,
            self.spec.cycle_s,
            self.spec.law.spelled()
        )?;
        let counted = if self.spec.law.counts_plastic() {
            "counted"
        } else {
            "not counted"
        };
        for (n, c) in self.cycles.iter().enumerate() {
            writeln!(
                f,
                "    cycle {:>3}  creep {:.4e} MJ/m3   plastic {:.4e} MJ/m3 ({counted})   \
                 worst element {:.4e} MJ/m3 at {:?}",
                n + 1,
                c.creep * 1e-6,
                c.plastic * 1e-6,
                c.worst * 1e-6,
                c.worst_at
            )?;
        }
        match (self.life(), self.unsettled()) {
            (Some(life), Some(moved)) => write!(
                f,
                "    life {life:.4e} cycles from the last cycle's mean, which moved {:.3}% from \
                 the one before",
                moved * 100.0
            ),
            (Some(life), None) => write!(f, "    life {life:.4e} cycles from the one cycle read"),
            (None, _) => write!(
                f,
                "    no life: no cycle completed, a cycle's end fell between two steps and no \
                 cycle from it was read, or the last cycle's creep work is below zero or no \
                 number"
            ),
        }
    }
}

/// A face of a structure under pressure, in megapascals.
///
/// ```json
/// "pressed": [ { "face": "z-max", "mpa": 1.5 } ]
/// ```
///
/// Positive presses **into** the body and negative pulls on it, which is the sign convention of
/// pressure everywhere else and the opposite of the stress convention — stated because getting it
/// backwards produces a perfectly well-behaved answer to the other question.
///
/// On a body whose [`kinematics`](KinematicsSpec) are finite it is a dead load, per unit of the
/// face's drawn area and along its drawn normal: see [`KinematicsSpec`].
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PressedSpec {
    /// Which face.
    pub face: FaceSpec,
    /// Pressure in megapascals, positive inward.
    pub mpa: f64,
}

/// What is flowing: a name, or the two numbers that define one.
///
/// ```json
/// "fluid": "water"
/// "fluid": { "density": 998.0, "kinematic_viscosity": 1.004e-6 }
/// ```
///
/// **Kinematic** viscosity, `μ/ρ`, in m²/s — the one that appears in the equations and in every
/// closed form. Tables quote the dynamic viscosity as often, and for water the two differ by a
/// factor of a thousand: the sort of error dimensions cannot catch and a name can, which is why
/// the key spells it out rather than saying `viscosity`.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(untagged)]
pub enum FluidSpec {
    /// One of `water` or `air`, at twenty degrees.
    Named(String),
    /// Stated outright.
    Stated {
        /// Density, kg/m³.
        density: f64,
        /// Kinematic viscosity, m²/s.
        kinematic_viscosity: f64,
    },
}

/// How a wavefunction starts.
///
/// ```json
/// "start": { "eigenstate": 3 }
/// "start": { "gaussian": { "centre_nm": 3.0, "sigma_nm": 0.5, "k0_per_nm": 4.0 } }
/// ```
///
/// An **eigenstate** is stationary: its energy and its position expectation do not move, ever, and
/// that is what makes it the thing to check a solver against. A **gaussian** does move, which is
/// what makes it the thing to look at.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(rename_all = "lowercase", deny_unknown_fields)]
pub enum StartSpec {
    /// The `n`th eigenstate of the discrete Hamiltonian, `n` counting from one.
    Eigenstate(usize),
    /// A gaussian wave packet.
    Gaussian {
        /// Where its centre sits, nanometres from the left wall.
        centre_nm: f64,
        /// Its width, nanometres.
        sigma_nm: f64,
        /// Its mean wavenumber, per nanometre. Positive travels right.
        k0_per_nm: f64,
    },
}

/// What a cavity is filled with: a name, or the three numbers that define one.
///
/// ```json
/// "medium": "vacuum"
/// "medium": { "relative_permittivity": 2.1, "relative_permeability": 1.0, "conductivity": 0.0 }
/// ```
///
/// **Relative**, both of them, so vacuum is `1.0` and not `8.854e-12`. A conductivity above zero
/// makes the medium lossy, and the field energy then falls rather than merely moving between its
/// electric and magnetic halves — which is the difference between a resonator and a heater.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(untagged)]
pub enum MediumSpec {
    /// `vacuum`, which is also a good enough air.
    Named(String),
    /// Stated outright.
    Stated {
        /// `ε_r`, dimensionless.
        relative_permittivity: f64,
        /// `μ_r`, dimensionless.
        relative_permeability: f64,
        /// Conductivity, S/m. Zero is lossless.
        conductivity: f64,
    },
}

/// The walls of a channel, and how fast they are sliding.
///
/// ```json
/// "walls": { "lower_m_per_s": 0.0, "upper_m_per_s": 0.0 }
/// ```
///
/// No-slip at `y = 0` and `y = h`. Both zero is a **channel** and Poiseuille flow when it is
/// driven; one moving and no drive is **Couette**. Absent is a periodic box in every direction,
/// which is what Taylor–Green lives in and is a different problem rather than a simpler one.
#[derive(Debug, Clone, Copy, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct WallsSpec {
    /// Speed of the `y = 0` wall along x, m/s.
    #[serde(default)]
    pub lower_m_per_s: f64,
    /// Speed of the `y = h` wall along x, m/s.
    #[serde(default)]
    pub upper_m_per_s: f64,
}

/// A box of cells that generates heat, in watts.
///
/// ```json
/// "dissipation": [
///   { "watts": 45.0, "from": [3, 3, 6], "to": [6, 6, 7] }
/// ]
/// ```
///
/// The watts are the **total** for the box, not a figure per cell: a die dissipating 45 W
/// dissipates 45 W whether the grid gives it eight cells or eight thousand. That is what makes a
/// dissipating scene survive `verify`'s resolution sweep, and it is the opposite of the choice a
/// per-cell figure would force — the answer would then grow with the mesh and there would be no
/// convergence to measure.
///
/// Void cells inside the box generate nothing and take no share, so a box drawn around a part and
/// its clearance heats the part at the full rate. A box that selects only void, or no cell at all,
/// is **refused**: a scene that says 45 W and means none is a mistake worth naming.
///
/// Boxes may overlap. Later wins, the same last-writer rule `regions` and `parts` follow, because
/// two files saying the same thing have to mean the same thing.
///
/// The watts stated are the ones the block runs at until a [`stages`](Scene::stages) profile
/// changes them, and where a block has several entries they are also each one's share of what a
/// stage sets — see [`StageSpec`].
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct DissipationSpec {
    /// Total watts generated in this box.
    pub watts: f64,
    /// The first cell of the box, inclusive.
    pub from: [usize; 3],
    /// One past the last cell, so a single cell is `to = from + 1`.
    pub to: [usize; 3],
}

/// What a block's sources declare together, which is what a stage's watts are shared against.
fn declared_watts(dissipation: &[DissipationSpec]) -> f64 {
    dissipation.iter().map(|e| e.watts).sum()
}

/// Each entry of `dissipation` at its share of `watts`, the entries' own watts being the shares.
///
/// `watts · (w / Σw)`, and a stage of `Σw` itself is what the block declares, to the bit: a third
/// of three entries of 14.6 W comes back as 14.600000000000001.
fn shared_watts(dissipation: &[DissipationSpec], watts: f64) -> Vec<DissipationSpec> {
    let total = declared_watts(dissipation);
    dissipation
        .iter()
        .map(|e| DissipationSpec {
            watts: if watts == total {
                e.watts
            } else {
                watts * (e.watts / total)
            },
            ..e.clone()
        })
        .collect()
}

/// One face of a [`DomainSpec::Block`] losing heat to still or moving air.
///
/// # What the numbers mean
///
/// `area_cm2` is the **whole face's** area, not a cell's, and the domain charges each boundary
/// cell its share. That is what keeps the number a scene writes independent of the grid it
/// chose: refining `cells` does not change what the file says the part exposes, which is the
/// property `verify`'s resolution sweep needs to compare two grids of one problem rather than
/// two problems.
///
/// `convection_w_per_m2_k` has no default and there is no right one — still air is about 5 to
/// 10, forced air 25 to 100, water hundreds. The **radiative** half is not stated here at all:
/// it comes from the material's emissivity, because that is a property of the surface and not
/// of the air beside it. A black surface at room temperature radiates about 6 W·m⁻²·K⁻¹, the
/// same order as still air, so a scene that named only convection would be wrong by about a
/// factor of two and would look reasonable while it was.
///
/// ```json
/// "cooling": [
///   { "face": "z-max", "ambient_c": 20.0, "convection_w_per_m2_k": 25.0, "area_cm2": 4.0 }
/// ]
/// ```
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoolingSpec {
    /// Which face.
    pub face: FaceSpec,
    /// The temperature of whatever it loses to.
    pub ambient_c: f64,
    /// Convective coefficient, W·m⁻²·K⁻¹.
    pub convection_w_per_m2_k: f64,
    /// The whole face's area, in square centimetres.
    pub area_cm2: f64,
    /// A **contact resistance** between this face and whatever cools it, W·m⁻²·K⁻¹.
    ///
    /// Thermal grease is five to twenty thousand, a dry bolted joint a few hundred to a few
    /// thousand, a soldered baseplate hundreds of thousands. Absent is a face bolted to its film
    /// with nothing in between, which is what every scene written before this key is.
    ///
    /// **It is usually the largest resistance in a junction-to-ambient path and this format could
    /// not say it.** `contact` states a joint between two cells; a mounting is on the one face
    /// that has no cell on the other side of it. On the power module in this workspace an
    /// interface at 5000 W·m⁻²·K⁻¹ is 1.39 K/W against a stack of 3.14 K/W — a
    /// junction-to-ambient answer that was 44% too good, and nothing in the file said so.
    ///
    /// The film's radiative half stays in parallel with convection and in series with this, so a
    /// hot, black, heavily greased face is modelled as radiating from the outside of its own
    /// interface material. See `Solid3D::mounted_on` for what that costs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contact_w_per_m2_k: Option<f64>,
    /// The first cell of the **box on this face** that is exposed, in the face's two axes.
    /// Absent is the whole face.
    ///
    /// The two axes are the ones that lie *in* the face, in x-y-z order: for `z-min` and `z-max`
    /// they are `[i, j]`, for `y-*` they are `[i, k]`, for `x-*` they are `[j, k]` — the same
    /// reading [`ContactSpec`] gives its own `from`/`to`.
    ///
    /// **A part is bolted at pads.** A bracket carries heat from whatever is mounted on it, along
    /// its own shape, into two or three bolt bosses; that path is the thermal question its shape
    /// answers. Cooled over its whole footprint there is no path — every cell sheds where it
    /// stands, the part falls together, and the field is a constant. Measured on
    /// `29-a-designed-bracket-becomes-cells`, which rasterises 4 100 cells from an STL to hold a
    /// range of 0.067 K.
    ///
    /// Stating a smaller `area_cm2` is not the same thing: the area is divided among the cells on
    /// the face, so a tenth of the area is a tenth of the conductance **spread over the whole
    /// face** — the right total in the wrong place, which is exactly the difference a shape is
    /// for. Under a patch the area is the **patch's**, and the grid divides it among the patch's
    /// cells.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub from: Option<[usize; 2]>,
    /// One past the last cell of the box, in the face's two axes. Absent is the whole face.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub to: Option<[usize; 2]>,
}

/// Which outer face of a block a [`CoolingSpec`] is about.
///
/// The block's own axes, which a `poses` entry is what places in the world. Spelled out rather
/// than indexed because a file is read by a person and `faces[3]` is not.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case", deny_unknown_fields)]
pub enum FaceSpec {
    /// The `x = 0` face.
    XMin,
    /// The far face along `x`.
    XMax,
    /// The `y = 0` face.
    YMin,
    /// The far face along `y`.
    YMax,
    /// The `z = 0` face.
    ZMin,
    /// The far face along `z`.
    ZMax,
}

impl FaceSpec {
    /// All six, in the order the format's own variants are written.
    pub const ALL: [FaceSpec; 6] = [
        FaceSpec::XMin,
        FaceSpec::XMax,
        FaceSpec::YMin,
        FaceSpec::YMax,
        FaceSpec::ZMin,
        FaceSpec::ZMax,
    ];

    /// The face across `axis`, at its far end when `high`.
    pub fn across(axis: usize, high: bool) -> FaceSpec {
        match (axis, high) {
            (0, false) => FaceSpec::XMin,
            (0, true) => FaceSpec::XMax,
            (1, false) => FaceSpec::YMin,
            (1, true) => FaceSpec::YMax,
            (2, false) => FaceSpec::ZMin,
            _ => FaceSpec::ZMax,
        }
    }

    /// The axis this face is across, and whether it is the far end of it.
    pub fn normal(self) -> (usize, bool) {
        match self {
            FaceSpec::XMin => (0, false),
            FaceSpec::XMax => (0, true),
            FaceSpec::YMin => (1, false),
            FaceSpec::YMax => (1, true),
            FaceSpec::ZMin => (2, false),
            FaceSpec::ZMax => (2, true),
        }
    }

    /// The word a scene writes for it, `x-min` and on. Written out, and held to serde's own
    /// spelling by `every_list_that_says_where_is_one_a_click_can_set`.
    pub fn spelled(self) -> &'static str {
        match self {
            FaceSpec::XMin => "x-min",
            FaceSpec::XMax => "x-max",
            FaceSpec::YMin => "y-min",
            FaceSpec::YMax => "y-max",
            FaceSpec::ZMin => "z-min",
            FaceSpec::ZMax => "z-max",
        }
    }

    /// Which of a block's three counts lie *in* this face, in x-y-z order — the two axes a
    /// patch's `from` and `to` are read in.
    pub fn axes(self) -> [usize; 2] {
        match self {
            FaceSpec::XMin | FaceSpec::XMax => [1, 2],
            FaceSpec::YMin | FaceSpec::YMax => [0, 2],
            FaceSpec::ZMin | FaceSpec::ZMax => [0, 1],
        }
    }

    /// The domain's own face.
    fn to_face(self) -> pantometry::thermal::Face {
        use pantometry::thermal::Face;
        match self {
            FaceSpec::XMin => Face::XMin,
            FaceSpec::XMax => Face::XMax,
            FaceSpec::YMin => Face::YMin,
            FaceSpec::YMax => Face::YMax,
            FaceSpec::ZMin => Face::ZMin,
            FaceSpec::ZMax => Face::ZMax,
        }
    }
}

impl CoolingSpec {
    /// Refuse a face that does not describe a surface losing heat.
    fn check(&self, site: &str, cells: [usize; 3]) -> Result<(), String> {
        //  first, so the comparison that follows is between two numbers and the
        // NaN case is not being caught by a negated inequality — which is what clippy asks
        // for and is also the clearer reading.
        if !self.area_cm2.is_finite() || self.area_cm2 <= 0.0 {
            return Err(format!(
                "{site}: area_cm2 is {}, and a face with no area loses nothing — which would \
                 run as an insulated block and answer a different question in silence",
                self.area_cm2
            ));
        }
        if !self.convection_w_per_m2_k.is_finite() || self.convection_w_per_m2_k < 0.0 {
            return Err(format!(
                "{site}: convection_w_per_m2_k is {}, and a negative film would carry heat \
                 uphill",
                self.convection_w_per_m2_k
            ));
        }
        if !self.ambient_c.is_finite() {
            return Err(format!("{site}: ambient_c is {}", self.ambient_c));
        }
        if let Some(h) = self.contact_w_per_m2_k {
            if !h.is_finite() || h < 0.0 {
                return Err(format!(
                    "{site}: contact_w_per_m2_k is {h}, and a mounting carries a conductance per \
                     unit area that is zero or more — zero is a face bolted on through a perfect \
                     insulator, which loses nothing at all"
                ));
            }
        }
        check_patch(site, self.face, self.from, self.to, cells)
    }

    /// The patch as the domain wants it, `[lo0, lo1, hi0, hi1]`.
    fn within(&self) -> Option<[usize; 4]> {
        patch_of(self.from, self.to)
    }
}

/// Refuse a patch that is not a box inside its face. Refused rather than clamped: a patch silently
/// trimmed to nothing is an insulated block answering a different question in silence, which is the
/// same failure a cooled face with no area is refused for.
fn check_patch(
    site: &str,
    face: FaceSpec,
    from: Option<[usize; 2]>,
    to: Option<[usize; 2]>,
    cells: [usize; 3],
) -> Result<(), String> {
    let axes = face.axes();
    match (from, to) {
        (Some(lo), Some(hi)) => {
            for a in 0..2 {
                if hi[a] <= lo[a] || hi[a] > cells[axes[a]] {
                    return Err(format!(
                        "{site}: {lo:?}..{hi:?} selects no cells of a {}x{} face; `to` is one \
                         past the last cell, so a single cell is `to = from + 1`",
                        cells[axes[0]], cells[axes[1]]
                    ));
                }
            }
            Ok(())
        }
        (None, None) => Ok(()),
        _ => Err(format!(
            "{site}: a patch needs both from and to, or neither for the whole face"
        )),
    }
}

/// A stated patch as the domain wants it, `[lo0, lo1, hi0, hi1]`.
fn patch_of(from: Option<[usize; 2]>, to: Option<[usize; 2]>) -> Option<[usize; 4]> {
    match (from, to) {
        (Some(lo), Some(hi)) => Some([lo[0], lo[1], hi[0], hi[1]]),
        _ => None,
    }
}

/// A coolant flowing along one face of a [`DomainSpec::Block`], warming as it goes.
///
/// ```json
/// "coolant": [
///   { "face": "z-min", "towards": "x-max", "material": "water", "inlet_c": 20.0,
///     "flow_l_per_min": 1.0, "gap_mm": 1.0, "viscosity_mpa_s": 1.0 }
/// ]
/// ```
///
/// # How hard it cools
///
/// Said one of two ways, and not both:
///
/// - **`gap_mm` and `viscosity_mpa_s`**, a flat channel under the face. The film, how much stronger
///   it is near the inlet, the pressure and the pumping power are worked out from them by
///   [`pantometry::thermal::Passage`], for laminar flow; a channel under ten gaps wide or a flow
///   past a Reynolds number of 2300 is refused. What it found is a note, which `--check` prints.
/// - **`convection_w_per_m2_k`**, one coefficient from end to end: a cold plate's data sheet, a
///   correlation, a jet. Per area of the **face**, so fins go into the coefficient.
///
/// # The channel is where the block is
///
/// No area is stated. The channel is as long as the face, or the patch `from`..`to` of it, along
/// the flow, and as wide as the lines of cells along the flow that have anything solid on them. A
/// void beside it is passed without taking heat.
///
/// The reading `outlet <face>` is what leaves, in celsius.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoolantSpec {
    /// The face it cools.
    pub face: FaceSpec,
    /// The face it flows towards, one of the four beside the one it cools: `x-max` is along `+x`.
    pub towards: FaceSpec,
    /// What flows, one of [`MATERIALS`] or a substance the scene declares. Its density, specific
    /// heat and conductivity are read.
    pub material: String,
    /// The temperature it arrives at.
    pub inlet_c: f64,
    /// How much of it, litres a minute, over the whole channel.
    pub flow_l_per_min: f64,
    /// The channel's depth, from the face to the wall across from it. Stated with
    /// `viscosity_mpa_s`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_mm: Option<f64>,
    /// Its viscosity, mPa·s, which a material here does not carry. Water's is 1.0 at 20 °C and 0.5
    /// at 55, so give it at the temperature the coolant will be at.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity_mpa_s: Option<f64>,
    /// The coefficient itself, W·m⁻²·K⁻¹, instead of the channel.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub convection_w_per_m2_k: Option<f64>,
    /// A contact resistance between the face and the wall the coolant wets, W·m⁻²·K⁻¹: the grease
    /// under a module. As a `cooling` entry's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contact_w_per_m2_k: Option<f64>,
    /// The first cell of the box on this face the channel is under, in the face's two axes. As a
    /// `cooling` entry's. Absent is the whole face.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub from: Option<[usize; 2]>,
    /// One past the last cell of the box.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub to: Option<[usize; 2]>,
}

impl CoolantSpec {
    /// Refuse what no stream along this face can be. The channel's own limits are
    /// [`pantometry::thermal::Passage`]'s to refuse.
    fn check(&self, site: &str, cells: [usize; 3]) -> Result<(), String> {
        if !self.inlet_c.is_finite() || self.inlet_c < -273.15 {
            return Err(format!(
                "{site}: inlet_c is {}, which is not a temperature",
                self.inlet_c
            ));
        }
        for (key, value) in [
            ("flow_l_per_min", Some(self.flow_l_per_min)),
            ("gap_mm", self.gap_mm),
            ("viscosity_mpa_s", self.viscosity_mpa_s),
            ("convection_w_per_m2_k", self.convection_w_per_m2_k),
        ] {
            if let Some(v) = value {
                if !v.is_finite() || v <= 0.0 {
                    return Err(format!("{site}: {key} is {v}, and it must be above zero"));
                }
            }
        }
        if let Some(h) = self.contact_w_per_m2_k {
            if !h.is_finite() || h < 0.0 {
                return Err(format!(
                    "{site}: contact_w_per_m2_k is {h}, and a mounting carries zero or more"
                ));
            }
        }
        if self.towards.normal().0 == self.face.normal().0 {
            return Err(format!(
                "{site}: it cools {} and cannot flow towards {} — it flows along the face, towards \
                 one of the four beside it",
                self.face.spelled(),
                self.towards.spelled()
            ));
        }
        match (
            self.gap_mm,
            self.viscosity_mpa_s,
            self.convection_w_per_m2_k,
        ) {
            (Some(_), Some(_), None) | (None, None, Some(_)) => {}
            (None, None, None) => {
                return Err(format!(
                    "{site}: nothing says how hard it cools — state the channel, `gap_mm` and \
                     `viscosity_mpa_s`, or the coefficient, `convection_w_per_m2_k`"
                ))
            }
            (_, _, Some(_)) => {
                return Err(format!(
                    "{site}: it states a channel and `convection_w_per_m2_k`, and the channel \
                     already decides the coefficient — keep one"
                ))
            }
            _ => {
                return Err(format!(
                    "{site}: a channel needs both `gap_mm` and `viscosity_mpa_s`"
                ))
            }
        }
        check_patch(site, self.face, self.from, self.to, cells)
    }

    /// The stream this is to a block whose solid cells `solid` says, and the note about it.
    fn stream(
        &self,
        site: &str,
        fluid: &Substance,
        cells: [usize; 3],
        cell_mm: f64,
        solid: impl Fn([usize; 3]) -> bool,
    ) -> Result<(pantometry::thermal::Coolant, String), String> {
        let axes = self.face.axes();
        let (lo, hi) = match (self.from, self.to) {
            (Some(lo), Some(hi)) => (lo, hi),
            _ => ([0, 0], [cells[axes[0]], cells[axes[1]]]),
        };
        // Which of the face's two axes the flow is along, and which it is wide in.
        let along = usize::from(axes[1] == self.towards.normal().0);
        let wide = 1 - along;
        let (normal, high) = self.face.normal();
        let (mut lines, mut wetted) = (0usize, 0usize);
        for w in lo[wide]..hi[wide] {
            let on_line = (lo[along]..hi[along])
                .filter(|s| {
                    let mut p = [0; 3];
                    p[normal] = if high { cells[normal] - 1 } else { 0 };
                    p[axes[along]] = *s;
                    p[axes[wide]] = w;
                    solid(p)
                })
                .count();
            lines += usize::from(on_line > 0);
            wetted += on_line;
        }
        if wetted == 0 {
            return Err(format!(
                "{site}: no solid cell is on {} where it flows, so it would cool nothing",
                self.face.spelled()
            ));
        }
        let side = |cells: usize| Length::mm(cells as f64 * cell_mm);
        let (width, length) = (side(lines), side(hi[along] - lo[along]));
        let cell = Length::mm(cell_mm).to_si();
        let area = Area::from_si(wetted as f64 * cell * cell);
        let inlet = Temperature::celsius(self.inlet_c);
        let towards = self.towards.to_face();
        let mass_flow_kg_per_s = fluid.density.to_si() * self.flow_l_per_min * 1e-3 / 60.0;
        let said = format!(
            "{site}: {} l/min of {} along {} towards {}, {} mm wide and {} mm long",
            self.flow_l_per_min,
            self.material,
            self.face.spelled(),
            self.towards.spelled(),
            lines as f64 * cell_mm,
            (hi[along] - lo[along]) as f64 * cell_mm,
        );
        let (Some(gap), Some(viscosity)) = (self.gap_mm, self.viscosity_mpa_s) else {
            let thermal = fluid
                .thermal
                .as_ref()
                .ok_or_else(|| format!("{site}: {:?} has no thermal properties", self.material))?;
            let coolant = pantometry::thermal::Coolant {
                inlet,
                towards,
                mass_flow_kg_per_s,
                specific_heat_j_per_kg_k: thermal.specific_heat.to_si(),
                // `check` let one of the two through.
                convection_w_per_m2_k: self.convection_w_per_m2_k.unwrap_or(0.0),
                entrance: Length::ZERO,
                area,
            };
            let warms = coolant.capacity_rate_w_per_k();
            return Ok((coolant, format!("{said} — {warms:.4} W warm it by 1 K")));
        };
        let passage = pantometry::thermal::Passage {
            gap: Length::mm(gap),
            width,
            length,
            fluid: fluid.clone(),
            viscosity: DynamicViscosity::from_si(viscosity * 1e-3),
            mass_flow_kg_per_s,
        };
        let named = |e: String| format!("{site}: {e}");
        let coolant = pantometry::thermal::Coolant {
            // The cells it touches, where a void on a line is passed and not cooled.
            area,
            ..passage.coolant(inlet, towards).map_err(named)?
        };
        let note = format!(
            "{said} — Reynolds {:.0}, a film of {:.0} W/m²K settling to {:.0}, {:.1} Pa and {:.4} mW \
             to pump, {:.4} W warm it by 1 K",
            passage.reynolds(),
            coolant.mean_convection(length),
            coolant.convection_w_per_m2_k,
            passage.pressure_drop().map_err(named)?.to_si(),
            passage.pumping_power().map_err(named)?.to_si() * 1e3,
            coolant.capacity_rate_w_per_k(),
        );
        Ok((coolant, note))
    }
}

/// The air filling a [`DomainSpec::Block`]'s void.
///
/// ```json
/// "air": { "ambient_c": 40.0, "convection_w_per_m2_k": 8.0 }
/// ```
///
/// Every solid face touching a void cell sheds `h · dx² · (T − T∞)` to it. The area is the
/// **grid's**: a `cooling` entry states what an outer face exposes because a rasterised part covers
/// less of it than the grid does, and the faces touching an internal void are exactly the ones the
/// grid has — so there is nothing to state and nothing to state wrongly.
///
/// # Convection only
///
/// A transparent gas does not radiate. What a surface facing a clearance exchanges with the surface
/// across it is the parallel-plate pairing this format already computes for a `"void"` region, and
/// the two run beside each other because both paths are real and they are in parallel.
///
/// # What it models and what it does not
///
/// **Well-mixed air at a fixed temperature.** The gas has no state: it does not warm, it does not
/// move, and two cavities in one block share it. That is the same model `cooling` uses for the air
/// outside, and it is exact for a housing whose air is vented or whose walls are the heat sink; it
/// is wrong for a sealed cavity small enough that the part heats its own air, which is a fluid
/// problem.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AirSpec {
    /// The temperature the air sits at, in celsius.
    pub ambient_c: f64,
    /// Convective coefficient, W·m⁻²·K⁻¹. Still air in a housing is about 5 to 10; a fan
    /// moving through it, tens. There is no right default, so there is none.
    pub convection_w_per_m2_k: f64,
}

/// One sheet of interior faces in a [`DomainSpec::Block`] carrying a contact resistance.
///
/// ```json
/// "contact": [
///   { "axis": "z", "at": 6, "w_per_m2_k": 20000.0 }
/// ]
/// ```
///
/// `axis` and `at` name a **plane of faces**: `"z"` with `at: 6` is every face between the cells
/// at `k = 5` and the cells at `k = 6`. `at` is the index of the cell on the face's high side, so
/// it runs from `1` to `cells[axis] - 1`; `at: 0` is the block's outer boundary, which is
/// `cooling`'s to describe and not this key's.
///
/// # What the number means
///
/// `w_per_m2_k` is a conductance **per unit area**, in series with the two half cells the face
/// already carries. A dry bolted aluminium joint is a few hundred to a few thousand; the same
/// joint with a thermal grease is five to twenty thousand; a soldered one is hundreds of
/// thousands. `0` is a clearance that carries nothing. There is no default and no right one.
///
/// It has **no thickness**, which is the whole point. A `regions` entry is a box of cells and so
/// is at least one cell thick; a joint that is thinner than the grid cannot be written as one at
/// any bound, and choosing a grid that could resolve it means cells a hundred times finer in every
/// direction to carry a layer with no interesting field inside it.
///
/// # A patch rather than a whole plane
///
/// `from` and `to` restrict it to a box on that plane, and they are the **other two axes in
/// x-y-z order**: for `axis: "z"` they are `[i, j]`, for `axis: "y"` they are `[i, k]`, and for
/// `axis: "x"` they are `[j, k]`. Half-open like every other index in this format, so a single
/// face is `to = from + 1`. That is how a bolted bracket says its pads touch and the rest of the
/// flange does not.
///
/// ```json
/// { "axis": "z", "at": 6, "w_per_m2_k": 3000.0, "from": [2, 2], "to": [6, 6] }
/// ```
///
/// A patch that selects **no live face** is refused rather than ignored — the same silent failure
/// a `regions` entry with mistyped bounds would be, and the same answer.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ContactSpec {
    /// Which direction the faces are normal to.
    pub axis: AxisSpec,
    /// The index of the cell on the face's high side, from `1` to `cells[axis] - 1`.
    pub at: usize,
    /// The contact conductance, W·m⁻²·K⁻¹. `0` is a clearance.
    pub w_per_m2_k: f64,
    /// The first face of the patch, in the two axes other than `axis`. Absent is the whole plane.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub from: Option<[usize; 2]>,
    /// One past the last face of the patch. Absent is the whole plane.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub to: Option<[usize; 2]>,
}

/// An axis of the grid: the direction a [`ContactSpec`]'s faces are normal to, or the one a
/// [`CrackSpec`] runs along.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase", deny_unknown_fields)]
pub enum AxisSpec {
    /// Faces normal to `x`.
    X,
    /// Faces normal to `y`.
    Y,
    /// Faces normal to `z`.
    Z,
}

impl AxisSpec {
    /// The domain's own axis.
    fn to_axis(self) -> pantometry::thermal::Axis {
        use pantometry::thermal::Axis;
        match self {
            AxisSpec::X => Axis::X,
            AxisSpec::Y => Axis::Y,
            AxisSpec::Z => Axis::Z,
        }
    }

    /// Which of `cells` this axis indexes, and the two it does not, in x-y-z order.
    fn split(self) -> (usize, [usize; 2]) {
        match self {
            AxisSpec::X => (0, [1, 2]),
            AxisSpec::Y => (1, [0, 2]),
            AxisSpec::Z => (2, [0, 1]),
        }
    }
}

impl ContactSpec {
    /// Whether the face on the high side of cell `(i, j, k)` is in this patch.
    ///
    /// The axis and the plane are the caller's to check; this is the box on the plane. A spec with
    /// no `from`/`to` covers all of it.
    fn covers(&self, cell: [usize; 3]) -> bool {
        let (_, other) = self.axis.split();
        match (self.from, self.to) {
            (Some(lo), Some(hi)) => {
                (0..2).all(|a| cell[other[a]] >= lo[a] && cell[other[a]] < hi[a])
            }
            _ => true,
        }
    }

    /// Refuse what cannot be meant, naming the file's own words.
    fn check(&self, site: &str, cells: [usize; 3]) -> Result<(), String> {
        let (axis, other) = self.axis.split();
        if self.at == 0 {
            return Err(format!(
                "{site}: at is 0, which is the block's outer face along {:?} and not a face \
                 between two cells — a boundary loses heat through `cooling`, not through a \
                 contact",
                self.axis
            ));
        }
        if self.at >= cells[axis] {
            return Err(format!(
                "{site}: at is {} and the block is {} cells along {:?}, so the last interior \
                 face is at {}",
                self.at,
                cells[axis],
                self.axis,
                cells[axis] - 1
            ));
        }
        if !self.w_per_m2_k.is_finite() || self.w_per_m2_k < 0.0 {
            return Err(format!(
                "{site}: w_per_m2_k is {}, and a joint carries a conductance per unit area that \
                 is zero or more — zero is a clearance",
                self.w_per_m2_k
            ));
        }
        // A box has to be a box, and it has to be inside the plane. Refused rather than clamped:
        // a patch silently trimmed to nothing is the failure this whole check exists for.
        match (self.from, self.to) {
            (Some(lo), Some(hi)) => {
                for a in 0..2 {
                    if hi[a] <= lo[a] || hi[a] > cells[other[a]] {
                        return Err(format!(
                            "{site}: {lo:?}..{hi:?} selects no faces of a {}x{} plane; `to` is \
                             one past the last face, so a single face is `to = from + 1`",
                            cells[other[0]], cells[other[1]]
                        ));
                    }
                }
                Ok(())
            }
            (None, None) => Ok(()),
            _ => Err(format!(
                "{site}: a patch needs both from and to, or neither for the whole plane"
            )),
        }
    }
}

/// A box of cells in a [`DomainSpec::Block`] made of something other than the block.
///
/// # Half-open, and empty is an error
///
/// `to` is one past the last cell, so a single cell is `to = from + 1` and a twelve-cell layer along
/// z is `from: [0,0,12], to: [1,1,24]`. That is the convention every index in this workspace uses,
/// and mixing it with an inclusive one somewhere is worse than either.
///
/// A region that selects **no cells** is refused rather than ignored. It is the whole silent failure
/// this format can have: a mistyped bound gives a block of one material that runs, audits, renders
/// and answers the wrong question, with nothing anywhere saying the coating was not applied.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Region {
    /// What this box is made of, one of [`MATERIALS`] — or [`VOID`], for a box of nothing.
    ///
    /// `"void"` is the one reserved spelling in this format. It is how a scene says *air gap*
    /// without carrying a mesh: the cells hold no substance, conduct to nothing, take no share
    /// of the bus and have no temperature. Two parts either side of one exchange **radiation**
    /// and not conduction — see `Solid3D::empty` for what that models and what it leaves out.
    ///
    /// Reserved rather than resolved, so a scene cannot declare a material called `void` and
    /// quietly mean a solid: [`Palette`] refuses the name for the same reason it refuses a
    /// catalogue spelling, which is that two files saying the same word have to mean the same
    /// thing.
    pub material: String,
    /// The first cell, as `[i, j, k]`.
    pub from: [usize; 3],
    /// One past the last cell, as `[i, j, k]`.
    pub to: [usize; 3],
    /// What this box starts at, in celsius. Absent is the block's own `initial_c`.
    ///
    /// **A region could say what a box was made of and not what it held**, and that gap was
    /// found the way this crate is meant to find things: by trying to write a scene of a hot
    /// part beside a cool lid and discovering the format could say it in neither direction.
    /// Heat off the bus is spread over the whole block by design — the plain channel carries an
    /// amount and no location — so a source cannot warm one part of an assembly either.
    ///
    /// Like [`HotSpot`], this is **a statement about the initial state and not a delivery of
    /// heat**: it moves what the block holds, not what it has absorbed, so the audit's opening
    /// balance includes it.
    ///
    /// Refused on a `void` region, because nothing has no temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_c: Option<f64>,
}

/// A cuboid, a cylinder or a sphere in a [`DomainSpec::Block`], stated by its dimensions, placed
/// by its centre and turned — [`pantometry::shape::Primitive`] in a scene.
///
/// # What a region could not say
///
/// A [`Region`] is a box of whole cells along the grid's axes, so a bored hole, a ball bearing or
/// a slot at an angle could be written only as a staircase somebody counted by hand, and then only
/// at one grid: `verify`'s sweep doubles a region's bounds and so refines the staircase, not the
/// hole. A shape is a length. It is laid onto whatever grid the block has, by the rule a mesh is —
/// a cell is the shape's when its centre is strictly inside — and the finer grid of a sweep holds
/// a better ball rather than the same steps smaller.
///
/// # Where it is
///
/// `at_mm` is its centre in the **grid's coordinates**: from the block's corner, or with `parts`
/// stated in the coordinates the parts are written in, so a shape sits beside a designed part the
/// way the CAD that drew both placed them. A cylinder's axis is its own `z` and a cuboid's edges
/// are `size_mm` along its own axes; `turns` turns those axes, each about the **world's** axis it
/// names and in the order written — a turn about `x` then one about `z` is not the other order.
///
/// # Past the block
///
/// A shape **filled** with a material is refused when any of it would fall outside the grid,
/// because a part with a piece cropped off runs and audits and answers about a different part. A
/// [`VOID`] shape is not: a through-hole is drawn longer than what it goes through, which is how a
/// designer makes sure it goes through, and cutting nothing outside the block is cutting what the
/// hole meant. Either way a shape that takes **no cell at all** is refused, as a region that
/// selects none is.
///
/// ```json
/// "shapes": [
///   { "shape": "sphere", "radius_mm": 6.0, "at_mm": [12.0, 12.0, 12.0],
///     "material": "copper", "initial_c": 80.0 },
///   { "shape": "cylinder", "radius_mm": 2.0, "length_mm": 30.0, "at_mm": [30.0, 12.0, 12.0],
///     "turns": [{ "axis": [1.0, 0.0, 0.0], "degrees": 90.0 }], "material": "void" }
/// ]
/// ```
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ShapeSpec {
    /// Which shape: `"cuboid"`, `"cylinder"` or `"sphere"` — the library's own words for them.
    pub shape: ShapeForm,
    /// A cuboid's three edges, in millimetres along its own axes. Refused on any other shape.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size_mm: Option<[f64; 3]>,
    /// A cylinder's or a sphere's radius, in millimetres. Refused on a cuboid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius_mm: Option<f64>,
    /// A cylinder's length along its own `z`, in millimetres. Refused on any other shape.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length_mm: Option<f64>,
    /// Its centre, in millimetres in the grid's coordinates — see the type's documentation.
    pub at_mm: [f64; 3],
    /// Turns, applied in order, each about a world axis. Absent is none.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub turns: Vec<Turn>,
    /// What it is made of: a catalogue name, one of [`Scene::materials`], or [`VOID`].
    pub material: String,
    /// What it starts at, in celsius. Absent is whatever the cells it takes held before it.
    ///
    /// Refused on a [`VOID`] shape, for the reason a void region's is.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_c: Option<f64>,
}

/// Which of the three shapes a [`ShapeSpec`] is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ShapeForm {
    /// A box: `size_mm`.
    Cuboid,
    /// A round bar along its own `z`: `radius_mm` and `length_mm`.
    Cylinder,
    /// A ball: `radius_mm`.
    Sphere,
}

impl ShapeForm {
    /// The format's spelling of it.
    pub fn as_str(self) -> &'static str {
        match self {
            ShapeForm::Cuboid => "cuboid",
            ShapeForm::Cylinder => "cylinder",
            ShapeForm::Sphere => "sphere",
        }
    }
}

/// One turn of a [`ShapeSpec`]: about `axis`, a direction in the world, by `degrees`,
/// right-handed — a positive quarter turn about `z` takes `x` to `y`.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Turn {
    /// The direction turned about. Any length but zero.
    pub axis: [f64; 3],
    /// How far, in degrees.
    pub degrees: f64,
}

impl ShapeSpec {
    /// The shape this entry states, or why it states none — every refusal naming `site` and the
    /// key at fault.
    ///
    /// A key that belongs to another shape is **refused, not ignored**: a cylinder written with a
    /// `size_mm` is a cuboid somebody changed their mind about, and building the cylinder from
    /// the radius and length while a size sits beside them is reading half of what was written.
    pub fn primitive(&self, site: &str) -> Result<pantometry::shape::Primitive, String> {
        use pantometry::shape::Primitive;
        let named = self.shape.as_str();
        let stray = |key: &str| {
            Err(format!(
                "{site}: a {named} has no {key} — {}",
                match self.shape {
                    ShapeForm::Cuboid => "a cuboid is `size_mm`",
                    ShapeForm::Cylinder => "a cylinder is `radius_mm` and `length_mm`",
                    ShapeForm::Sphere => "a sphere is `radius_mm`",
                }
            ))
        };
        let missing = |key: &str| Err(format!("{site}: a {named} needs `{key}`"));
        let shape = match self.shape {
            ShapeForm::Cuboid => {
                if self.radius_mm.is_some() {
                    return stray("`radius_mm`");
                }
                if self.length_mm.is_some() {
                    return stray("`length_mm`");
                }
                let Some([x, y, z]) = self.size_mm else {
                    return missing("size_mm");
                };
                Primitive::cuboid(LengthVec::from_si(glam::DVec3::new(x, y, z) * 1e-3))
            }
            ShapeForm::Cylinder => {
                if self.size_mm.is_some() {
                    return stray("`size_mm`");
                }
                let Some(r) = self.radius_mm else {
                    return missing("radius_mm");
                };
                let Some(l) = self.length_mm else {
                    return missing("length_mm");
                };
                Primitive::cylinder(Length::mm(r), Length::mm(l))
            }
            ShapeForm::Sphere => {
                if self.size_mm.is_some() {
                    return stray("`size_mm`");
                }
                if self.length_mm.is_some() {
                    return stray("`length_mm`");
                }
                let Some(r) = self.radius_mm else {
                    return missing("radius_mm");
                };
                Primitive::sphere(Length::mm(r))
            }
        }
        .map_err(|e| format!("{site}: {e}"))?;
        let mut shape = shape;
        for (n, t) in self.turns.iter().enumerate() {
            let [x, y, z] = t.axis;
            shape = shape
                .turned(glam::DVec3::new(x, y, z), t.degrees)
                .map_err(|e| format!("{site}/turns[{n}]: {e}"))?;
        }
        let [x, y, z] = self.at_mm;
        shape
            .at(LengthVec::from_si(glam::DVec3::new(x, y, z) * 1e-3))
            .map_err(|e| format!("{site}: at_mm: {e}"))
    }
}

/// One cell of a [`DomainSpec::Block`], warmed at the start.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HotSpot {
    /// Which cell, as `[i, j, k]`. Out of range is ignored by the domain, which is what a caller
    /// writing a spot near a face means.
    pub at: [usize; 3],
    /// How much hotter than the block started, in kelvin.
    pub above_k: f64,
}

/// A scene that has been checked and turned into a runnable simulation.
pub struct World {
    scene: Scene,
    /// Where each domain is drawn, built once because a pose is a property of the scene and the
    /// scene does not change while a run does. See [`World::capture`].
    placed: BTreeMap<String, Placement>,
    /// How far the run has advanced, in seconds.
    ///
    /// Kept because [`Scene::stages`] names instants and [`World::advance`] takes only a `dt`. A
    /// world driven step by step — which is what the editor's streaming path and `verify`'s
    /// instrumented loop both do — has to arrive at the same drive as one driven by
    /// [`World::run`], or the two paths are two experiments. They have diverged before, which is
    /// why `a_streamed_run_reads_back` exists.
    elapsed: f64,
    /// How many stages of each domain's profile have been applied.
    ///
    /// An index rather than a re-scan, so a `Puck` — whose `set_drive` re-solves the bed — is
    /// asked once per stage and not once per step.
    staged: BTreeMap<String, usize>,
    // `pub(crate)` for the `verify` module, whose instrumented loop reads the ledger and the
    // stability limits between the advances `World::run` makes without measuring.
    pub(crate) sim: Simulation,
    /// What the build dismissed and why — see [`World::notes`].
    notes: Vec<String>,
    /// What each designed part cost the grid — see [`World::rasterised`].
    rasterised: Vec<Rasterised>,
    /// Linear expansion per kelvin, per element, for each structure that follows a block.
    ///
    /// Kept here rather than in the elastic domain because a domain carrying a thermal coefficient
    /// would be a domain that knew about temperature, and rule 4 says it may not. The coupling is
    /// the application's to make, and this is the application.
    expansion: BTreeMap<String, Vec<f64>>,
    /// The stress at which each element of each structure **stops coming back**, per element, in
    /// pascals. Infinite for a material that does not say.
    ///
    /// `Elastic::from_substance` drops the yield strength — an elastic type has none to keep, and
    /// a `Block` is linear until `Block::set_yield` gives one of its materials a `Yield`, which
    /// no scene does yet — so it lives here, beside the expansion coefficients, for the same
    /// reason those do.
    yield_strength: BTreeMap<String, Vec<f64>>,
    /// The worst `von Mises / yield strength` any element of each structure reached over the run,
    /// and where.
    ///
    /// **The linear model's own documentation is what makes this worth keeping.** `Elastic` says a
    /// solve past yield "returns a displacement that is arithmetically correct and physically
    /// meaningless, and nothing in the answer says which". This is what says which.
    past_yield: BTreeMap<String, (f64, [usize; 3])>,
    /// Each structure's fatigue readings so far, one a joint, and what each reads the next cycle
    /// against. See [`World::fatigue`].
    fatigue: BTreeMap<String, Vec<FatigueTrack>>,
    /// The cycles each structure's crack has been grown through by its [`ParisSpec`], kept once
    /// they are taken: at the build, and never again. Each frame reads it as `fatigue cycles`.
    cycled: BTreeMap<String, f64>,
}

/// What a [`FatigueSpec`] reads between cycles: the elements of its material, and the creep and
/// plastic work each had accepted when the cycle now running began.
#[derive(Debug, Clone)]
struct FatigueTrack {
    reading: Fatigue,
    /// The box it is read in, or the whole body.
    joint: Option<JointSpec>,
    elements: Vec<[usize; 3]>,
    volume: f64,
    began: Vec<[f64; 2]>,
    /// Whether a cycle's end has been stepped over, after which no cycle is read.
    lost: bool,
}

impl World {
    /// Build a simulation from a scene, reading any `parts` from the **filesystem**.
    ///
    /// Fails only on a scene that cannot describe a simulation at all — no domains, a
    /// non-positive duration, no frames. Physical nonsense inside a domain is the domain's
    /// business and is reported by the audit at run time, which is where it belongs.
    ///
    /// See [`World::build_with`] for a scene whose parts are not on a disk, which is every scene
    /// in a browser.
    pub fn build(scene: Scene) -> Result<World, String> {
        Self::build_with(scene, &OnDisk)
    }

    /// Build a simulation from a scene, taking `parts` from `files`.
    ///
    /// The same builder, the same audit, the same messages — the only thing that changes is where
    /// a part's bytes come from. That is deliberate: a scene that runs from a page and a scene that
    /// runs from a terminal have to be the *same scene*, or the browser is a demo rather than the
    /// product.
    pub fn build_with(scene: Scene, files: &dyn Parts) -> Result<World, String> {
        World::build_all(scene, files, None)
    }

    /// Build a scene, letting `accelerator` honour any domain that asked for a device.
    ///
    /// What an application calls. The library refuses [`Device::Gpu`] on its own — it has no device
    /// and cannot acquire one without a dependency tree its promises forbid — so a scene that asks
    /// for one is only runnable through here.
    pub fn build_with_accelerator(
        scene: Scene,
        files: &dyn Parts,
        accelerator: &dyn Accelerator,
    ) -> Result<World, String> {
        World::build_all(scene, files, Some(accelerator))
    }

    fn build_all(
        scene: Scene,
        files: &dyn Parts,
        accelerator: Option<&dyn Accelerator>,
    ) -> Result<World, String> {
        // Before anything else, and before any field is read: a file from a newer build must not
        // be half-run.
        scene.check_version()?;
        if scene.domains.is_empty() {
            return Err("a scene needs at least one domain".into());
        }
        // NaN spelled out rather than hidden in a negated comparison. A duration that is
        // not a number reaches `advance` as a step of NaN and poisons every field silently,
        // so it is worth refusing here where the message can say which field was wrong.
        if scene.duration_s <= 0.0 || scene.duration_s.is_nan() {
            return Err(format!(
                "duration must be positive, got {}",
                scene.duration_s
            ));
        }
        if scene.frames == 0 {
            return Err("a scene needs at least one frame".into());
        }

        // A `tracks` naming something that is not there would produce a winding whose
        // temperature never moves — which is indistinguishable from a correct run at a constant
        // temperature, and is therefore exactly the shape of failure this crate keeps finding:
        // not a wrong answer, an absent one that looks right. Refused here, where the message
        // can list what the scene does define.
        for spec in &scene.domains {
            let DomainSpec::Winding {
                name,
                tracks: Some(path),
                ..
            } = spec
            else {
                continue;
            };
            let Some((net_name, node_name)) = path.split_once('/') else {
                return Err(format!(
                    "{name}: tracks is {path:?}; it should be \"network/node\""
                ));
            };
            let target = scene.domains.iter().find_map(|d| match d {
                DomainSpec::Network { name, nodes, .. } if name == net_name => Some(nodes),
                _ => None,
            });
            let Some(nodes) = target else {
                return Err(format!(
                    "{name}: tracks names the network {net_name:?}, which this scene does not define"
                ));
            };
            if !nodes.iter().any(|n| n.name == node_name) {
                let known: Vec<&str> = nodes.iter().map(|n| n.name.as_str()).collect();
                return Err(format!(
                    "{name}: {net_name:?} has no node {node_name:?}; it has {}",
                    known.join(", ")
                ));
            }
        }

        // A beam landing on a boundary no bar exposes used to build, and its first step was
        // stopped by the audit as `nowhere/energy face 14 destroyed at bus` — right to stop, and
        // naming the beam's own word as if it were a place. Refused here, where the message can
        // say what the scene does expose.
        for spec in &scene.domains {
            let DomainSpec::Beam { name, onto, .. } = spec else {
                continue;
            };
            let exposed: Vec<&str> = scene
                .domains
                .iter()
                .filter_map(|d| match d {
                    DomainSpec::Bar {
                        exposes: Some(b), ..
                    } => Some(b.name.as_str()),
                    _ => None,
                })
                .collect();
            if !exposed.contains(&onto.as_str()) {
                let can = if exposed.is_empty() {
                    "no bar in this scene exposes one".to_string()
                } else {
                    format!(
                        "this scene exposes {}",
                        exposed
                            .iter()
                            .map(|e| format!("{e:?}"))
                            .collect::<Vec<_>>()
                            .join(", ")
                    )
                };
                return Err(format!(
                    "{name}: lands onto {onto:?}, which no bar exposes; {can}"
                ));
            }
        }

        // A load profile the run cannot follow is refused here rather than applied late; see
        // `Scene::check_stages`, whose last rule is the one that could be wrong quietly.
        scene.check_stages()?;
        scene.check_fatigue()?;
        // A probe outside the part it names would read a number in the right units from a place
        // that is not there; see `Scene::check_probes`.
        scene.check_probes()?;

        let mut sim = Simulation::new(match scene.schedule {
            ScheduleSpec::OneWay => Schedule::OneWay,
            ScheduleSpec::Staggered => Schedule::Staggered,
            ScheduleSpec::Multirate => Schedule::Multirate,
        })
        .conservation_tolerance(scene.conservation_tolerance);
        for (name, tol) in &scene.tolerance_for {
            // Matched against the kernel's constants rather than passed through, because
            // `Tolerances::with` takes `&'static str` on purpose: two spellings of one channel are
            // two channels, and a scene file is exactly where a second spelling comes from.
            let channel = match name.as_str() {
                "energy" => quantity::ENERGY,
                "momentum" => quantity::MOMENTUM,
                "mass" => quantity::MASS,
                "charge" => quantity::CHARGE,
                "photons" => quantity::PHOTONS,
                other => {
                    return Err(format!(
                        "tolerance_for names an unknown quantity {other:?}; known: energy, momentum, mass, charge, photons"
                    ))
                }
            };
            sim = sim.conservation_tolerance_for(channel, *tol);
        }

        // Two domains under one name is a scene that cannot describe a simulation, which is
        // what this function is for. `Simulation::domain` takes the *first* match, so without
        // this the second domain is never sampled and the first is drawn twice under the
        // second's geometry and label — a 500 C bar reported as 20 C, twice, with no warning.
        for (i, spec) in scene.domains.iter().enumerate() {
            if let Some(earlier) = scene.domains[..i].iter().find(|d| d.name() == spec.name()) {
                return Err(format!(
                    "two domains are both called {:?}; names are how they are looked up, so the second would be invisible",
                    earlier.name()
                ));
            }
        }

        // Validated before any domain is built, so an impossible substance is reported as the
        // declaration it is rather than as a `NaN` somewhere downstream.
        if let Some(env) = &scene.environment {
            env.check()?;
        }
        // A pose naming a domain the scene does not define would place nothing, silently — the
        // same shape as `tracks` pointing at a node that is not there, and refused the same way,
        // with the file's own vocabulary quoted back.
        for (name, pose) in &scene.poses {
            if !scene.domains.iter().any(|d| d.name() == name) {
                let known: Vec<&str> = scene.domains.iter().map(|d| d.name()).collect();
                return Err(format!(
                    "poses.{name}: this scene defines no domain called {name:?}; it defines {}",
                    known.join(", ")
                ));
            }
            pose.to_pose(name)?;
        }
        let mut palette = Palette::with_composites(&scene.materials, &scene.composites)?;
        let mut log = BuildLog::default();
        let mut expansion: BTreeMap<String, Vec<f64>> = BTreeMap::new();
        let mut yield_strength: BTreeMap<String, Vec<f64>> = BTreeMap::new();
        let mut fatigue: BTreeMap<String, Vec<FatigueTrack>> = BTreeMap::new();
        for spec in &scene.domains {
            let built = spec.build(&mut palette, scene.environment.as_ref(), files, &mut log)?;
            // **Where the scene said, or an error naming why not.** The library has no device and
            // cannot acquire one — its workspace is thirteen licence-gated crates that compile to
            // wasm32 and Rust 1.78 — so `Gpu` is only runnable through
            // `World::build_with_accelerator`. Falling back to the CPU here would run a different
            // arithmetic than the scene asked for and say nothing.
            let built = match (spec.device(), accelerator) {
                (Device::Cpu, _) => built,
                (device, Some(a)) => a.take(spec, device, built)?,
                (Device::Gpu, None) => {
                    return Err(format!(
                        "{}: this scene asks to run on the gpu, and this binary has no device. \
                         The scene format carries the request and an application honours it — \
                         `World::build_with_accelerator` with `pantometry-gpu`'s. Remove \
                         \"device\" to run on the cpu, which is the reference either way",
                        spec.name()
                    ));
                }
            };
            sim = sim.with_boxed(built);
            // The dismissals — a stated condition a domain ignores for a measured reason.
            // Collected here, in the composition root, because the reason is about the pair
            // (this stage, this domain) and neither owns it alone. Reported by `--check` and
            // the editor, because a dismissal nobody can see is indistinguishable from the
            // silence it exists to replace.
            if let (DomainSpec::Atoms { name, .. }, Some(env)) = (spec, &scene.environment) {
                if env.gravity_m_per_s2 != 0.0 {
                    log.notes.push(format!(
                        "{name}: the stated gravity is dismissed at this scale — the \
                         gravitational energy across one molecular diameter, m·g·σ, is about \
                         1.3e-13 of the Lennard-Jones well depth for argon, and the fluid's \
                         physics would not move by a pixel"
                    ));
                }
            }
        }
        // **The stress at which each element of every structure stops coming back**, resolved
        // the way the body's materials were. `f64::INFINITY` for a material that does not say
        // what its yield is, which is a material this can make no claim about rather than one
        // that never yields.
        //
        // Every structure, and not only one that follows a block, which is what this was: a body
        // loaded only by `pressed` was never read against its yield at all, and a finite body,
        // which cannot follow one, never could be. Measured on the rubber bar of
        // `a_structure_stretched_far`, stated to yield at 10 MPa and pressed at 5: it comes to
        // rest stretched 7.27 times, carrying 33.1 MPa, and nothing said so.
        for spec in &scene.domains {
            let DomainSpec::Structure {
                name,
                cells,
                material,
                regions,
                ..
            } = spec
            else {
                continue;
            };
            let yields = |s: &Substance| {
                s.mechanical
                    .map(|m| m.yield_strength.to_si())
                    .filter(|v| v.is_finite() && *v > 0.0)
                    .unwrap_or(f64::INFINITY)
            };
            let base = palette.get(name, material.as_deref().unwrap_or("aluminium"))?;
            let mut limit = vec![yields(&base); cells[0] * cells[1] * cells[2]];
            for (n, r) in regions.iter().enumerate() {
                let substance = palette.get(&format!("{name}/regions[{n}]"), &r.material)?;
                for k in 0..cells[2] {
                    for j in 0..cells[1] {
                        for i in 0..cells[0] {
                            let p = [i, j, k];
                            if (0..3).all(|a| p[a] >= r.from[a] && p[a] < r.to[a]) {
                                limit[i + cells[0] * (j + cells[1] * k)] = yields(&substance);
                            }
                        }
                    }
                }
            }
            yield_strength.insert(name.clone(), limit);
        }
        // **What a structure that follows a block needs, checked here rather than at the first
        // step.** A build-time refusal names the file; a step-time one names a number.
        for spec in &scene.domains {
            let DomainSpec::Structure {
                name,
                cells,
                cell_mm,
                material,
                regions,
                follows: Some(block),
                fatigue: asked,
                ..
            } = spec
            else {
                continue;
            };
            let source = scene
                .domains
                .iter()
                .find(|d| d.name() == block)
                .ok_or_else(|| {
                    format!(
                        "{name}: follows {block:?}, which is not a domain in this scene. The \
                         scene has {}",
                        scene
                            .domains
                            .iter()
                            .map(DomainSpec::name)
                            .collect::<Vec<_>>()
                            .join(", ")
                    )
                })?;
            let DomainSpec::Block {
                cells: bc,
                cell_mm: bmm,
                ..
            } = source
            else {
                return Err(format!(
                    "{name}: follows {block:?}, which is not a block — only a block has a \
                     temperature field for a structure to expand with"
                ));
            };
            // **The grids must be the same grid.** An element and a cell are the same box, or the
            // coupling is a guess about which cell a corner belongs to — and an interpolation
            // invented in a builder would be a physics decision nobody stated.
            if bc != cells || (bmm - cell_mm).abs() > 1e-12 {
                return Err(format!(
                    "{name}: follows {block:?} but their grids differ — {cells:?} at {cell_mm} mm \
                     against {bc:?} at {bmm} mm. An element and a cell have to be the same box"
                ));
            }
            // The expansion coefficients, resolved the way the body's materials were.
            let base = palette.get(name, material.as_deref().unwrap_or("aluminium"))?;
            let counts = (cells[0], cells[1], cells[2]);
            let mut alpha = vec![
                base.thermal.map_or(0.0, |t| t.expansion.to_si());
                counts.0 * counts.1 * counts.2
            ];
            for (n, r) in regions.iter().enumerate() {
                let site = format!("{name}/regions[{n}]");
                let substance = palette.get(&site, &r.material)?;
                let e = substance.thermal.map_or(0.0, |t| t.expansion.to_si());
                for k in 0..counts.2 {
                    for j in 0..counts.1 {
                        for i in 0..counts.0 {
                            let p = [i, j, k];
                            if (0..3).all(|a| p[a] >= r.from[a] && p[a] < r.to[a]) {
                                alpha[i + counts.0 * (j + counts.1 * k)] = e;
                            }
                        }
                    }
                }
            }
            expansion.insert(name.clone(), alpha);
            // The elements a fatigue life is read over, by the material each is written as:
            // the body's, then every region in order, a later one over an earlier.
            if let Some(f) = asked {
                let mut elements = Vec::new();
                for k in 0..counts.2 {
                    for j in 0..counts.1 {
                        for i in 0..counts.0 {
                            let p = [i, j, k];
                            let written = regions
                                .iter()
                                .rev()
                                .find(|r| (0..3).all(|a| p[a] >= r.from[a] && p[a] < r.to[a]))
                                .map_or(material.as_deref().unwrap_or("aluminium"), |r| {
                                    r.material.as_str()
                                });
                            if written == f.material {
                                elements.push(p);
                            }
                        }
                    }
                }
                if elements.is_empty() {
                    return Err(format!(
                        "{name}/fatigue: no element of this body is written as {:?}, so there is \
                         no volume to read a life over",
                        f.material
                    ));
                }
                let side = cell_mm * 1e-3;
                let track = |joint: Option<&JointSpec>, elements: Vec<[usize; 3]>| FatigueTrack {
                    reading: Fatigue {
                        structure: name.clone(),
                        joint: joint.map(|j| j.name.clone()),
                        spec: f.clone(),
                        elements: elements.len(),
                        cycles: Vec::new(),
                    },
                    joint: joint.cloned(),
                    elements,
                    volume: side * side * side,
                    began: Vec::new(),
                    lost: false,
                };
                let mut tracks = Vec::new();
                for (n, joint) in f.joints.iter().enumerate() {
                    let site = format!("{name}/fatigue/joints[{n}]");
                    if joint.name.trim().is_empty() {
                        return Err(format!(
                            "{site}: a joint with no name, and its life is reported under one"
                        ));
                    }
                    if let Some(first) = f.joints[..n].iter().position(|j| j.name == joint.name) {
                        return Err(format!(
                            "{site}: {:?} is the name of joints[{first}] too, and two lives under \
                             one name could not be told apart",
                            joint.name
                        ));
                    }
                    if (0..3).any(|a| joint.from[a] >= joint.to[a] || joint.to[a] > cells[a]) {
                        return Err(format!(
                            "{site}: {:?} is the box {:?} to {:?}, and a box holds at least one \
                             element along each axis and stays inside the body's {cells:?}",
                            joint.name, joint.from, joint.to
                        ));
                    }
                    let inside: Vec<_> = elements
                        .iter()
                        .copied()
                        .filter(|&p| joint.holds(p))
                        .collect();
                    if inside.is_empty() {
                        return Err(format!(
                            "{site}: no element of {:?} is written as {:?}, so there is no volume \
                             to read a life over",
                            joint.name, f.material
                        ));
                    }
                    tracks.push(track(Some(joint), inside));
                }
                if f.joints.is_empty() {
                    tracks.push(track(None, elements));
                } else {
                    let unread = elements
                        .iter()
                        .filter(|&&p| !f.joints.iter().any(|j| j.holds(p)))
                        .count();
                    if unread > 0 {
                        log.notes.push(format!(
                            "{name}/fatigue: {unread} of the {} elements written as {:?} are in \
                             none of its joints, and no life here is read from them",
                            elements.len(),
                            f.material
                        ));
                    }
                }
                fatigue.insert(name.clone(), tracks);
            }
        }

        // And after, because "used" means a domain asked for it, which is only known once they all
        // have. A block's `material` is optional and defaults to aluminium, so a declaration nothing
        // named is a run on the wrong substance that reports nothing.
        let unused = palette.unused();
        if !unused.is_empty() {
            return Err(format!(
                "materials: {} declared and used by nothing — a block with no `material` runs as aluminium, so this scene would answer about a material it did not mean. Name it or delete it",
                unused
                    .iter()
                    .map(|u| format!("{u:?}"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ));
        }

        // **The coupling must be reachable, and a silent failure here is invisible.** Every
        // structure that follows a block is written to between steps through
        // `Simulation::domain_as_mut`, which returns `None` for a domain that has not implemented
        // `as_any_mut` — an opt-in trait method that defaults to nothing. Measured before this
        // check existed: `pantometry-elastic::Block` implemented `as_any` and not `as_any_mut`, so the
        // whole coupling did nothing and the scene reported **zero strain, zero stress and zero
        // strain energy** — which reads as *no thermal stress* rather than as *not connected*, and
        // is the more believable of the two.
        for (structure, block) in scene.domains.iter().filter_map(|d| match d {
            DomainSpec::Structure {
                name,
                follows: Some(b),
                ..
            } => Some((name.clone(), b.clone())),
            _ => None,
        }) {
            if sim
                .domain_as::<pantometry::thermal::Solid3D>(&block)
                .is_none()
            {
                return Err(format!(
                    "{structure}: {block:?} cannot be read back as a thermal block, so its \
                     temperature cannot drive anything"
                ));
            }
            if sim
                .domain_as_mut::<pantometry::elastic::Block>(&structure)
                .is_none()
            {
                return Err(format!(
                    "{structure}: this body cannot be written to between steps, so the \
                     temperature would reach it and change nothing. A domain has to implement \
                     `Domain::as_any_mut` to be coupled into"
                ));
            }
        }

        let placed = scene.placements();
        let mut world = World {
            scene,
            placed,
            elapsed: 0.0,
            staged: BTreeMap::new(),
            sim,
            notes: log.notes,
            rasterised: log.rasterised,
            expansion,
            yield_strength,
            past_yield: BTreeMap::new(),
            fatigue,
            cycled: BTreeMap::new(),
        };
        // **Before the first capture**, so a stage at `0 s` is in the picture the run opens on
        // rather than one frame into it, which would read as a transient the scene never asked
        // for. Idempotent, so the first `advance` finding nothing left to do is the intent.
        world.apply_stages_due();
        // **Once before anything runs**, so the first captured frame already carries the strain the
        // starting temperature implies. Not a formality: a power module is assembled at its
        // solder's reflow temperature and sits at room temperature before it is switched on, so it
        // is **already stressed** at `t = 0` and a frame showing zero there would be the one
        // untrue frame in the run. It also fixes the reading set from the start, which is what
        // keeps a conditional column from appearing halfway through a table.
        // **The modes, seeded at the step the run will take.** The scheduler divides the coupling
        // window into whole substeps no longer than the domain's own limit, so the step is
        // `window / ceil(window / limit)` — smaller than the limit whenever the two are not
        // commensurate, which is almost always. `release_mode` staggers `H` by half of *that*, and
        // seeding at the limit instead leaves the two fields fractionally out of phase: measured
        // as 3.2e-4 of the invariant at 40 frames and 1.8e-3 at 200, an error that grows as the
        // window shrinks, which is the signature of a step mismatch rather than of a physics one.
        let window = world.scene.duration_s / world.scene.frames as f64;
        let modes: Vec<(String, [u32; 2], f64)> = world
            .scene
            .domains
            .iter()
            .filter_map(|d| match d {
                DomainSpec::Cavity {
                    name,
                    mode: Some(m),
                    amplitude_v_per_m,
                    ..
                } => Some((name.clone(), *m, amplitude_v_per_m.unwrap_or(1.0))),
                _ => None,
            })
            .collect();
        for (name, m, amplitude) in modes {
            if let Some(cavity) = world.sim.domain_as_mut::<pantometry::em::Cavity>(&name) {
                let limit = cavity.max_stable_dt(Time::ZERO).to_si();
                let steps = (window / limit).ceil().max(1.0);
                cavity.release_mode((m[0], m[1]), amplitude, Time::from_si(window / steps));
            }
        }

        world.close_expansion();
        world
            .resolve_structures()
            .map_err(|refused| refused.to_string())?;
        world.read_fatigue();
        world.refuse_an_impossible_schedule()?;
        Ok(world)
    }

    /// Refuse, at **build** time, a scene whose frame window no domain could survive.
    ///
    /// `FRICTION.md`'s finding 8. A scene picks its schedule by name, and `staggered` with a
    /// half-second frame is thirty-eight times a bar's explicit-diffusion limit. The run was
    /// refused — correctly, by name, with the limit and the value — but *when the step was taken*.
    /// `Domain::max_stable_dt` is public, so an application loading scenes from disk can ask
    /// every domain what it can survive and say so while somebody is still typing. The editor
    /// checks as you type through `World::build_with`, and this is what makes that check able to
    /// see it.
    ///
    /// # Necessary and not sufficient, which is the whole caveat
    ///
    /// `max_stable_dt` takes a `now` and its own doc says so: it is the largest step **from
    /// here**, and a domain whose conductance rises as it warms has a limit that tightens under
    /// it. At build time the state is the initial one, so this catches the scene that could never
    /// have worked and does **not** replace the refusal inside `step`. Both exist, and the one
    /// inside `step` is the one that is complete.
    ///
    /// # Everything that does not subcycle
    ///
    /// Under `multirate` an evolving domain subcycles the shared window as its own limit requires,
    /// so there is no step to refuse — a tight limit costs substeps rather than correctness, and a
    /// scene that wants the tighter physics and cannot afford the frames is a *cost* question this
    /// is not the place for. `staggered` and `one-way` both take the whole window in one step.
    ///
    /// # There was already one of these, in `verify`
    ///
    /// `verify::stability_hazard` asked the same question of the same built, unrun world at the
    /// same `t = 0`, and appended the answer to a failed run as "likely why". So finding 8 was
    /// half-answered and `FRICTION.md` did not say so. What it did not reach is the reader who is
    /// *typing*: `verify` is a command somebody runs on purpose, and `--check` and the editor are
    /// what run continuously.
    ///
    /// Moving it here rather than keeping both, because two implementations of one rule is what
    /// the last several commits have been removing. The wording is the battery's — a reader who
    /// knows "does not subcycle" and "silently unstable" keeps them.
    fn refuse_an_impossible_schedule(&self) -> Result<(), String> {
        if matches!(self.scene.schedule, ScheduleSpec::Multirate) {
            return Ok(());
        }
        if self.scene.frames == 0 {
            return Ok(());
        }
        let window = self.scene.duration_s / self.scene.frames as f64;
        for domain in self.sim.domains() {
            // **Correct, and unreachable today.** Sabotaging this line changes nothing: every
            // quasi-static domain in this tree returns an infinite limit and the next guard drops
            // it anyway. It stays because the trait permits a finite one and refusing on it would
            // be wrong — `Simulation::sweep` gives a quasi-static domain `n = 1` whatever the
            // window is, so its limit is never a reason a scene cannot run. Written down because a
            // guard nothing exercises is a guard somebody deletes, and the reason it is not dead is
            // not visible from the line itself.
            if domain.kind() != pantometry::prelude::Kind::Evolving {
                continue;
            }
            let limit = domain.max_stable_dt(Time::ZERO).to_si();
            if !limit.is_finite() || limit <= 0.0 {
                continue;
            }
            // The same slack the domains' own refusals carry, so a scene that sits exactly on the
            // limit and steps is not refused here for a rounding it survives there.
            if window / limit > 1.0 + 1e-9 {
                let needed = (self.scene.duration_s / limit).ceil() as u64;
                return Err(format!(
                    "{}: stability limit {limit:.3e} s is smaller than the {window:.3e} s window, \
                     and the {:?} schedule does not subcycle — this scene is silently unstable. \
                     It is {:.1}x too long: raise `frames` to at least {needed} for this \
                     `duration_s`, shorten `duration_s`, or use \"schedule\": \"multirate\", \
                     which subcycles each domain to its own limit. Checked from the **initial** \
                     state: a domain whose limit tightens as it runs is still refused when the \
                     step is taken",
                    domain.name(),
                    self.scene.schedule,
                    window / limit
                ));
            }
        }
        Ok(())
    }

    /// The scene this was built from.
    pub fn scene(&self) -> &Scene {
        &self.scene
    }

    /// What the build wants a reader to know and the run will not say.
    ///
    /// Two kinds so far, and both are things that otherwise happen in silence. A **dismissal**:
    /// a stated condition a domain correctly ignored, with the measurement that earns it — a
    /// molecular fluid under stated gravity. And a **rasterisation report**: what a designed
    /// part cost when it met the grid, because a rib finer than a cell does not fail, it
    /// disappears, and the run is perfectly well behaved about a different object.
    pub fn notes(&self) -> &[String] {
        &self.notes
    }

    /// What every designed part cost the grid it was rasterised onto, in scene order.
    ///
    /// Empty for a scene with no `parts`, which is most of them. The prose half of this is in
    /// [`World::notes`]; this is the half [`crate::verify`] can judge, and the reason it exists
    /// is that the build refuses only the case where **every** part vanished — one part of
    /// several coming out at zero cells builds, runs, conserves and answers about an assembly
    /// with a piece missing.
    pub fn rasterised(&self) -> &[Rasterised] {
        &self.rasterised
    }

    /// The simulation underneath, for a caller that wants the kernel's own accessors —
    /// `bus`, `ledger`, `domain_as`, `field`.
    pub fn simulation(&self) -> &Simulation {
        &self.sim
    }

    /// The simulation underneath, mutably, for a caller that wants to write to a domain
    /// **between** steps.
    ///
    /// The same allowance `Domain::as_any_mut` documents and for the same reason: this is the
    /// owner of the simulation, outside the step loop, holding `&mut World` already — it could
    /// drop the world and rebuild it, so denying it a write was never protecting anything. What
    /// it does *not* do is let one domain read another inside `step`, which is the rule the
    /// crate split exists to hold.
    ///
    /// Setting an initial condition a scene file cannot state is the use that asked for it: a
    /// whole part warmed rather than one cell, which `hot_spot` cannot say.
    pub fn simulation_mut(&mut self) -> &mut Simulation {
        &mut self.sim
    }

    /// Where the clock is.
    pub fn time(&self) -> Time {
        self.sim.time()
    }

    /// Photograph the run where it stands.
    ///
    /// **One place, because there were six**, and the divergences that cost are this session's
    /// recurring finding. `World::run`, the editor's streaming loop and `verify`'s instrumented
    /// sweep each called [`pantometry::scene::capture`] themselves, so anything a frame should
    /// carry beyond the kernel's own panels and readings had to be added in three files or be
    /// quietly missing from two of them. A caller that cannot forget is better than three that
    /// have to remember.
    ///
    /// The placement each domain is drawn at is a property of the scene, which does not change
    /// while a run is running, so it is built once at [`World::build`] rather than per frame.
    pub fn capture(&self) -> Frame {
        let mut frame = pantometry::scene::capture(&self.sim, &self.placed);
        self.structure_fields_into(&mut frame);
        self.probe_into(&mut frame);
        // The cycles a crack grew through by fatigue, beside the length it reached: the world
        // took them, so the body's own readings cannot say them.
        for (name, cycles) in &self.cycled {
            frame.readings.push(pantometry::core::Reading::new(
                name.clone(),
                "fatigue cycles",
                *cycles,
                "",
            ));
        }
        frame
    }

    /// Add each structure's own fields to a frame, after every panel the kernel captured: its
    /// displacement along x, y and z, its von Mises stress, and its plastic and creep strain where a
    /// material of it can flow or creep.
    ///
    /// A structure's one panel is `|u|`, which is all [`Domain::as_field`] can nominate, and it is
    /// the shape the body took rather than what it carries: until these were here, the stress a
    /// structure was solved for reached a picture, a report or a file only as the peak among its
    /// readings. Each is named `"{structure} - {field}"`, posed where the structure is, and says it
    /// is [another field of](pantometry::scene::Panel::of) the structure's panel: it is the same
    /// solid in the same place, and a picture that drew it as a panel of its own drew it over the
    /// structure.
    ///
    /// The displacements are sampled at the nodes, on the structure's own extent; the element fields
    /// at the element centres, one sample per element, which is each element's own value exactly.
    /// After the kernel's panels rather than beside their structure's, so every panel a frame held
    /// before these existed keeps its place.
    ///
    /// [`Domain::as_field`]: pantometry::core::Domain::as_field
    fn structure_fields_into(&self, frame: &mut Frame) {
        use pantometry::elastic::{Axis, Block, Observable};
        use pantometry::scene::{sample_field, Extent};
        let t = self.sim.time();
        for spec in &self.scene.domains {
            let DomainSpec::Structure { name, .. } = spec else {
                continue;
            };
            let (Some(body), Some(placement)) = (
                self.sim.domain_as::<Block>(name),
                self.placed.get(name).filter(|p| p.extent.is_some()),
            ) else {
                continue;
            };
            let nodes = placement.extent.expect("filtered for an extent");
            // The elements on the nodes' own box, so the two images are the same points to the
            // bit and a `.vti` carries the stress on the cells of the shape it warps. The body's
            // own `size()` is `n · (cell · 1e-3)` where the box is `(n · cell) · 1e-3`, and the two
            // need not round alike.
            let elements = Extent {
                samples: body.elements(),
                ..nodes
            };
            let materials = body.materials();
            let flows = materials.iter().any(|m| body.yield_of(*m).is_some());
            let creeps = materials.iter().any(|m| body.creep_of(*m).is_some());
            let mut fields = vec![
                (Observable::Displacement(Axis::X), nodes),
                (Observable::Displacement(Axis::Y), nodes),
                (Observable::Displacement(Axis::Z), nodes),
                (Observable::VonMises, elements),
            ];
            if flows {
                fields.push((Observable::PlasticStrain, elements));
            }
            if creeps {
                fields.push((Observable::CreepStrain, elements));
            }
            for (what, extent) in fields {
                let mut panel = sample_field(
                    format!("{name} - {}", what.label()),
                    &body.field(what),
                    extent,
                    placement.pose,
                    t,
                );
                panel.of = Some(name.clone());
                frame.panels.push(panel);
            }
        }
    }

    /// Add one reading per [`probes`](Scene::probes) entry to a frame.
    ///
    /// **Inside [`World::capture`] and nowhere else**, which is the reason that function exists.
    /// Three loops photographed a run before it did, and a probe added to one of them would have
    /// been missing from the report, the CSV or the resolution sweep depending on which caller a
    /// reader went through — which is this session's recurring finding, one level down.
    ///
    /// The reading carries the *domain's* name and the probe's as its label, so it sorts and
    /// renders beside that domain's own scalars and `verify` compares it across a sweep exactly
    /// as it compares a `peak`. The unit is the field's.
    fn probe_into(&self, frame: &mut Frame) {
        if self.scene.probes.is_empty() {
            return;
        }
        let t = self.sim.time();
        for (name, probe) in &self.scene.probes {
            let Some(field) = self
                .sim
                .domains()
                .find(|d| d.name() == probe.domain)
                .and_then(|d| d.as_field())
            else {
                // Unreachable: `check_probes` refuses a probe whose domain has no extent, and a
                // domain with an extent is one with a field. Loud rather than a silent skip,
                // because a probe that quietly reported nothing is a column that vanishes.
                unreachable!("probe {name:?} has no field; check_probes should have refused it")
            };
            let at = pantometry::units::LengthVec::new(
                pantometry::units::Length::m(probe.at_mm[0] * 1e-3),
                pantometry::units::Length::m(probe.at_mm[1] * 1e-3),
                pantometry::units::Length::m(probe.at_mm[2] * 1e-3),
            );
            // **Celsius, because a reading is celsius.** `Reading::value` states the one
            // exception this workspace makes to SI — "temperatures are celsius, because that is
            // the unit a column of them is read in" — and `peak`, `mean` and `coldest` all
            // follow it. A field's `at` answers in the SI base unit, so a probe reporting what it
            // returns put **500.3026 K beside a peak of 227.1526 C** in one table: the same
            // number twice, in two units, in the column a reader compares down.
            //
            // The panel is a separate matter and stays in kelvin: it is a picture with its own
            // labelled scale rather than a row beside those three.
            let (value, unit) = match field.unit() {
                "K" => (field.at(at, t) - 273.15, "C"),
                other => (field.at(at, t), other),
            };
            frame.readings.push(pantometry::core::Reading::new(
                probe.domain.clone(),
                name.clone(),
                value,
                unit,
            ));
        }
    }

    /// Run to the end, capturing frames.
    ///
    /// Returns the frames, or the first [`Violation`] the audit raised — which stops the run,
    /// because a simulation that has stopped conserving is not producing frames worth
    /// drawing.
    pub fn run(&mut self) -> Result<Vec<Frame>, Violation> {
        // **Steps are physics, frames are pictures.** With a stated window the run takes whole
        // steps of it and photographs `frames` of them; without one, `steps == frames`, which is
        // what every scene written before the key meant. See [`Scene::window_s`].
        let steps = self.steps();
        let dt = Time::from_si(self.scene.duration_s / steps as f64);
        let mut frames = Vec::with_capacity(self.scene.frames + 1);
        frames.push(self.capture());
        // Which step each frame lands on, by integer arithmetic so two runs of one scene take the
        // same path: frame `i` is captured after step `round(i * steps / frames)`, and the last
        // one is the last step exactly.
        let mut taken = 0usize;
        for i in 1..=self.scene.frames {
            let want = (i * steps).div_ceil(self.scene.frames);
            for _ in taken..want {
                self.advance(dt)?;
            }
            taken = want;
            frames.push(self.capture());
        }
        pantometry::scene::settle_framing(&mut frames);
        Ok(frames)
    }

    /// How many coupling windows the run takes — see [`Scene::steps`], which is where the
    /// arithmetic lives and where the reason for that is written down.
    pub fn steps(&self) -> usize {
        self.scene.steps()
    }

    /// Advance the clock by `dt` and close the between-frames feedback — exactly one
    /// iteration of [`World::run`]'s loop, made public.
    ///
    /// This is how a caller runs a world **frame by frame**: capture between advances with
    /// [`pantometry::scene::capture`], stream a long run to a screen as it computes, or stop one
    /// early. The `verify` battery needed this loop first and reached it through crate
    /// privacy; the editor needed it second, from outside, and a loop two consumers need is
    /// an API rather than an implementation detail. The feedback is closed inside rather than
    /// left to the caller, because a caller who forgets it gets a winding whose resistance
    /// never moves — a run that is wrong in exactly the way nothing reports.
    pub fn advance(&mut self, dt: Time) -> Result<pantometry::core::Report, Violation> {
        // **The drive first, then the step it drives.** A stage names the instant its value takes
        // effect, so the step that begins there is the first one run at it;
        // [`Scene::check_stages`] has already refused any stage that does not begin a step of this
        // scene's own window.
        self.apply_stages_due();
        let report = self.sim.advance(dt)?;
        self.elapsed += dt.to_si();
        self.close_feedback();
        // **After the advance, and then solved again.** The capture that follows shows the block's
        // new temperature, so the body beside it has to answer *that* temperature and not the one
        // before. Setting the strain first instead left the structure one window stale — invisible
        // near a steady state and a 0.5% error on a 60 s run, which is exactly the size of lag that
        // gets read as a physics result.
        self.close_expansion();
        self.resolve_structures()?;
        self.read_fatigue();
        Ok(report)
    }

    /// Read each structure's fatigue cycle that has just ended, if one has, and begin the next.
    ///
    /// At the build it takes the work each element starts from. After that, at every instant that
    /// is a whole number of cycles from the start, the change since the last is that cycle's: its
    /// creep and plastic work summed over the material's elements and divided by their volume,
    /// and the element whose creep work was largest. [`Scene::check_fatigue`] has refused a cycle
    /// that does not begin a step, so every boundary is an instant this is called at, and a cycle
    /// is never read twice: the count of cycles read is the one it must exceed.
    fn read_fatigue(&mut self) {
        let slack = 1e-9 * self.scene.duration_s.max(1.0);
        for (name, track) in self
            .fatigue
            .iter_mut()
            .flat_map(|(name, tracks)| tracks.iter_mut().map(move |t| (name, t)))
        {
            let Some(body) = self.sim.domain_as::<pantometry::elastic::Block>(name) else {
                continue;
            };
            // **The material as the body holds it, at the first read.** The elements written as
            // the named material give its elastic constants, and every element made of those is
            // read — the way `creep` gives a law to the body, which matches by the constants and
            // not the name. Two names a scene declares with the same constants both creep under
            // the one law, and read by name only one of them would be counted.
            if track.began.is_empty() {
                if let Some(&[i, j, k]) = track.elements.first() {
                    let made_of = body.material_at(i, j, k);
                    let (nx, ny, nz) = body.elements();
                    track.elements = (0..nz)
                        .flat_map(|k| (0..ny).flat_map(move |j| (0..nx).map(move |i| [i, j, k])))
                        .filter(|&[i, j, k]| body.material_at(i, j, k) == made_of)
                        .filter(|&p| track.joint.as_ref().is_none_or(|j| j.holds(p)))
                        .collect();
                    track.reading.elements = track.elements.len();
                }
            }
            let now: Vec<[f64; 2]> = track
                .elements
                .iter()
                .map(|&[i, j, k]| {
                    let w = |e: Option<Energy>| e.map_or(f64::NAN, |e| e.to_si());
                    [
                        w(body.creep_work_at(i, j, k)),
                        w(body.plastic_work_at(i, j, k)),
                    ]
                })
                .collect();
            if track.began.is_empty() {
                track.began = now;
                continue;
            }
            let cycle = track.reading.spec.cycle_s;
            // Every cycle end the clock has reached, and whether it stands on the last of them.
            let reached = ((self.elapsed + slack) / cycle).floor() as usize;
            let read = track.reading.cycles.len();
            if reached <= read {
                continue;
            }
            let on_it = (self.elapsed - reached as f64 * cycle).abs() <= slack;
            // **A cycle end stepped over is a cycle not read**, and so is every one after it: the
            // work since the last read is two cycles' or a cycle and part of the next, and the
            // next would start from wherever this step stopped. `check_fatigue` lands every end on
            // a step of the scene's own window, and `World::advance` takes whatever `dt` it is
            // handed, so a caller stepping coarser or off the window gets cycles of no number and
            // no life, rather than two cycles' work read as one and a life half what it is.
            if track.lost || !on_it || reached != read + 1 {
                track.lost = true;
                let nothing = FatigueCycle {
                    creep: f64::NAN,
                    plastic: f64::NAN,
                    worst: f64::NAN,
                    worst_at: [0, 0, 0],
                };
                track.reading.cycles.resize(reached, nothing);
                continue;
            }
            let volume = track.volume * track.elements.len() as f64;
            let (mut creep, mut plastic) = (0.0, 0.0);
            let law = track.reading.spec.law;
            let (mut damage, mut worst, mut worst_at) = (f64::NEG_INFINITY, f64::NAN, [0, 0, 0]);
            for ((was, is), at) in track.began.iter().zip(&now).zip(&track.elements) {
                let (did, flowed) = (is[0] - was[0], is[1] - was[1]);
                creep += did;
                plastic += flowed;
                // **The worst element is the one the law gives the shortest life**, read from
                // its own two works: for Syed's the most creep, for the partitioned law the
                // largest `1/N_p + 1/N_c`, which the most creep alone need not be. A work the
                // law refuses is a NaN damage, and a NaN is kept, as the yield check keeps one:
                // an element whose work went wrong must not leave the largest of the ones that
                // did not.
                let (c, p) = (did / track.volume, flowed / track.volume);
                let hurt = law.cycles(c, p).map_or(f64::NAN, |n| 1.0 / n);
                if !damage.is_nan() && (hurt.is_nan() || hurt > damage) {
                    damage = hurt;
                    worst = law.work(&FatigueCycle {
                        creep: c,
                        plastic: p,
                        worst: f64::NAN,
                        worst_at: *at,
                    });
                    worst_at = *at;
                }
            }
            track.reading.cycles.push(FatigueCycle {
                creep: creep / volume,
                plastic: plastic / volume,
                worst,
                worst_at,
            });
            track.began = now;
        }
    }

    /// Each structure's [`fatigue`](FatigueSpec) readings: every cycle completed so far and the
    /// life the last gives, one for each [joint](FatigueSpec::joints) in the order the scene names
    /// them, or one for the whole material. Empty for a scene that asks for none.
    pub fn fatigue(&self) -> Vec<Fatigue> {
        self.fatigue
            .values()
            .flatten()
            .map(|t| t.reading.clone())
            .collect()
    }

    /// Hand each structure the stress-free strain its block's temperature implies.
    ///
    /// `α(T − T_ref)` element by element. This is the coupling a digital twin is for, and it lives
    /// here rather than in either domain because rule 4 forbids a domain knowing about another:
    /// `pantometry-elastic` takes an eigenstrain and never learns it came from a temperature, and
    /// `pantometry-thermal` never learns that anybody read it.
    ///
    /// A void cell has no temperature, and an element over one gets **no strain** rather than a
    /// `NaN` — which would otherwise reach the load vector and bring the whole solve back
    /// not-a-number, reported as a failure to converge rather than as what it was.
    /// Bring every structure back to equilibrium after its strain changed.
    ///
    /// Called once at build so the first captured frame is a solved body rather than one handed a
    /// strain and not yet asked — which reported the strain energy of a fully constrained body,
    /// strains of zero and an infinite residual: three readings disagreeing about one instant.
    /// And after every advance, so a frame's body is the answer to that frame's temperature.
    /// Set every drive to the last stage the clock has reached.
    ///
    /// **Called from [`World::advance`]**, which is the only place every path goes through:
    /// [`World::run`] advances, the editor's streaming loop advances, and `verify`'s instrumented
    /// sweep advances. Hanging the profile off `run` alone would have given the batch path one
    /// experiment and the streaming path another — the divergence `a_streamed_run_reads_back`
    /// already exists for, one level up.
    ///
    /// **Idempotent and index-kept.** Calling it twice at one instant changes nothing, and a
    /// stage is applied once rather than re-set every step: a `Puck`'s `set_drive` re-solves the
    /// bed, so a per-step re-set would be a solve per step for a pressure that did not move.
    ///
    /// A `dt` coarser than a stage still arrives at the right drive, because what is applied is
    /// every stage the clock has passed and not only the one it landed on. A caller stepping past
    /// three stages at once gets the third, which is the only defensible answer.
    fn apply_stages_due(&mut self) {
        if self.scene.stages.is_empty() {
            return;
        }
        // The same slack `Scene::check_stages` uses, and for the same reason: `elapsed` is
        // accumulated in floating point and a stage at exactly `10.0` must not miss by an ulp.
        let slack = 1e-9 * self.scene.duration_s.max(1.0);
        let now = self.elapsed + slack;
        // Collected because applying reaches `self.sim` mutably while `self.scene` is borrowed.
        // A block's stage carries its `dissipation` entries at their shares of it, the boxes read
        // off the scene the world was built from — the refined one, under `verify`'s sweep.
        let mut profile: Vec<(String, f64, &'static str, Vec<DissipationSpec>)> = Vec::new();
        for (who, stages) in &self.scene.stages {
            let done = self.staged.get(who).copied().unwrap_or(0);
            let mut next = done;
            while next < stages.len() && stages[next].at_s <= now {
                next += 1;
            }
            if next == done {
                continue;
            }
            // Only the last one reached: the drives here are levels, not increments, so passing
            // three stages in one step means the third, and setting all three in order would put
            // the same value there after two wasted solves.
            if let Some((field, value)) = stages[next - 1].drive() {
                let sources = self
                    .scene
                    .domains
                    .iter()
                    .find_map(|d| match d {
                        DomainSpec::Block {
                            name, dissipation, ..
                        } if name == who => Some(shared_watts(dissipation, value)),
                        _ => None,
                    })
                    .unwrap_or_default();
                profile.push((who.clone(), value, field, sources));
            }
            self.staged.insert(who.clone(), next);
        }
        for (who, value, field, sources) in profile {
            match field {
                "watts" => {
                    if let Some(h) = self.sim.domain_as_mut::<crate::heater::Heater>(&who) {
                        h.set_watts(value);
                    } else if let (Some(block), false) = (
                        self.sim.domain_as_mut::<pantometry::thermal::Solid3D>(&who),
                        sources.is_empty(),
                    ) {
                        // In the order written, so where two boxes overlap the later has the cell,
                        // as it does in the block the scene builds.
                        for DissipationSpec { watts, from, to } in sources {
                            block.set_dissipation(watts, |i, j, k| {
                                let p = [i, j, k];
                                (0..3).all(|a| p[a] >= from[a] && p[a] < to[a])
                            });
                        }
                    } else {
                        // Loud for the reason the `_` below is: a heater or a staircase block on
                        // the cpu is all `check_stages` lets through, and a stage that found
                        // neither would be a profile that reads as applied and is not.
                        unreachable!(
                            "a watts stage on {who:?}, which is neither a heater nor a block"
                        )
                    }
                }
                "volts" => {
                    if let Some(c) = self
                        .sim
                        .domain_as_mut::<pantometry::electrical::Conductor>(&who)
                    {
                        c.set_drive(pantometry::units::Voltage::v(value));
                    } else {
                        unreachable!("a volts stage on {who:?}, which is not a conductor")
                    }
                }
                "bar" => {
                    if let Some(p) = self.sim.domain_as_mut::<pantometry::porous::Puck>(&who) {
                        p.set_drive(pantometry::units::Pressure::from_si(value * 1e5));
                    } else {
                        unreachable!("a bar stage on {who:?}, which is not a puck")
                    }
                }
                // Unreachable: `check_stages` refuses any other spelling, and refuses a stage on
                // a kind that does not take the one it uses. A silent `_` here would be the way a
                // future drive arrives and does nothing, so it is loud instead.
                other => {
                    unreachable!("a stage set {other:?}, which check_stages should have refused")
                }
            }
        }
    }

    /// How far this world has advanced, in seconds.
    ///
    /// Public because a caller driving [`World::advance`] itself — the editor's streaming loop,
    /// `verify`'s sweep — has no other way to say where in a [`stages`](Scene::stages) profile it
    /// is, and "which stage am I in" is the first question a progress bar asks.
    pub fn elapsed(&self) -> Time {
        Time::from_si(self.elapsed)
    }

    /// Solve every structure at the stress-free strain [`close_expansion`](World::close_expansion)
    /// just set, and read how far past yield each element is.
    ///
    /// **A solve that does not converge is refused, by the structure's name.** It used to be
    /// ignored: a linear solve converges or the build is broken, so nothing was lost. A body that
    /// flows is different — its solve is a fixed-point iteration that can run out of passes, and
    /// with no hardening a body asked to carry more than its limit has no answer at all. Ignored,
    /// that left the last converged field on screen beside the new temperature, and the run's last
    /// frame had nothing after it to notice: the block's own step refuses an unconverged solve, but
    /// only at the *next* window.
    ///
    /// The build's call is tested by a dead load past a body's limit. The call after each window
    /// is held by the lint, `Result` being `must_use`, and not by a test: the block's own step
    /// solves first at the old strain and refuses there, so an input that only the new strain
    /// fails to solve has not been found.
    pub(crate) fn resolve_structures(&mut self) -> Result<(), Violation> {
        type Named = (String, Option<f64>, Option<ParisSpec>);
        let names: Vec<Named> = self
            .scene
            .domains
            .iter()
            .filter_map(|d| match d {
                DomainSpec::Structure { name, crack, .. } => Some((
                    name.clone(),
                    crack.as_ref().and_then(|c| c.toughness_j_per_m2),
                    crack.as_ref().and_then(|c| c.paris.clone()),
                )),
                _ => None,
            })
            .collect();
        for (name, toughness, paris) in names {
            let Some(body) = self.sim.domain_as_mut::<pantometry::elastic::Block>(&name) else {
                continue;
            };
            if !body.solve(1e-10) {
                // **The body's own reason, where it gives one.** A finite body refused because an
                // element turned inside out, or a step toward the loads would not settle, says
                // so, and how far toward them it got; the words below would have called that "a
                // load past what the body can carry". No scene has been found that reaches it: a
                // still hold turns nothing, and dead loads on one, four and eight elements, on
                // rollers or a clamp, pressed along and across from 1 to 10⁴ MPa at `ν` 0.3 and
                // 0.499, each converged or ran out of steps, measured. So this is the library's
                // contract, kept, and not a measured path.
                let why = body.refusal().unwrap_or_else(|| {
                    Violation::at(name.clone(), "equilibrium residual", body.residual())
                });
                if why.quantity != "equilibrium residual" {
                    return Err(why);
                }
                // **A finite body that runs out of steps has not met its limit.** A neo-Hookean
                // bar pulled carries any load, further stretched; measured, the rubber bar of
                // `a_structure_stretched_far` reaches 29 times its length at 20 MPa and, at
                // 50 MPa, runs out of its relaxation steps at a residual of 0.053.
                if body.kinematics() == pantometry::elastic::Kinematics::Finite {
                    return Err(Violation::at(
                        name.clone(),
                        format!(
                            "equilibrium not reached in {} steps of dynamic relaxation, the \
                             budget a finite body's solve has, which is not a limit of the \
                             body's, as a load past a flowing body's limit is: a neo-Hookean bar \
                             pulled carries any load, stretched further; the residual it \
                             stopped at",
                            body.iterations()
                        ),
                        body.residual(),
                    ));
                }
                return Err(Violation::at(
                    name.clone(),
                    format!(
                        "equilibrium not reached in {} passes, which is how a load past what \
                         the body can carry looks; the residual it stopped at",
                        body.iterations()
                    ),
                    body.residual(),
                ));
            }
            // **A crack grows on the field it is loaded by**, so after the solve and before the
            // stress is read: what is read past yield is the grown body's. `CrackSpec` refused
            // every body whose `G` is not the elastic one, so `None` is a body this format did
            // not expect, and is said rather than read as an arrest.
            //
            // **A shut crack stops the run, grown or not.** Its faces have gone through the plane
            // into the other half, which no body does, and it reads no `G` at all, so a crack
            // given no toughness would otherwise lose its reading without a word. Before growth,
            // and after it, where a crack that shut as it grew arrested there.
            shut(body, &name)?;
            if let Some(gc) = toughness {
                let gc = pantometry::elastic::EnergyReleaseRate::from_si(gc);
                // **The cycles once, at the build**, and Griffith after every solve. A crack the
                // cycles grew is arrested where they left it, so Griffith there grows nothing;
                // after a later window it reads the new field as a peak, as any crack does.
                match paris.filter(|_| !self.cycled.contains_key(&name)) {
                    Some(p) => {
                        let spent = cycle(body, &name, &p, gc)?;
                        self.cycled.insert(name.clone(), spent);
                    }
                    None => griffith(body, &name, gc, None)?,
                }
                shut(body, &name)?;
            }
            // **How far past its yield the linear model was asked to take each element**, read from
            // the stress the solve just produced. An element's von Mises stress against its own
            // yield strength is the J2 criterion itself, so over one is an element a ductile metal
            // would have yielded in — not, as the free strain was, a bound on what it might carry.
            //
            // **For a material that flows, against the strength it has reached.** Each Gauss point
            // carries at most `σy + H·εp` there, and von Mises is convex, so an element's mean
            // stress carries at most `σy + H·mean(εp)`: a ratio over one is then a return that
            // failed, not a load. Against the initial `σy` instead, a hardened element would be
            // reported past yield for doing what hardening is.
            let Some(limit) = self.yield_strength.get(&name) else {
                continue;
            };
            let body = self
                .sim
                .domain_as::<pantometry::elastic::Block>(&name)
                .expect("it was there a moment ago");
            let (nx, ny, nz) = body.elements();
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        let Some(strength) = limit.get(i + nx * (j + ny * k)) else {
                            continue;
                        };
                        if !strength.is_finite() {
                            continue;
                        }
                        let strength = match (
                            body.yield_of(body.material_at(i, j, k)),
                            body.plastic_at(i, j, k),
                        ) {
                            (Some(yielding), Some(points)) => {
                                let mean = points.iter().map(|p| p.equivalent).sum::<f64>()
                                    / points.len() as f64;
                                yielding.current_strength(mean).to_si()
                            }
                            _ => *strength,
                        };
                        let ratio = body
                            .stress_at(i, j, k)
                            .map_or(f64::NAN, |s| s.von_mises().to_si())
                            / strength;
                        let worst = self
                            .past_yield
                            .entry(name.clone())
                            .or_insert((0.0, [i, j, k]));
                        // A NaN is kept, not skipped: a solve that went wrong in one element must
                        // not report the largest of the ones that did not.
                        if !worst.0.is_nan() && (ratio.is_nan() || ratio > worst.0) {
                            *worst = (ratio, [i, j, k]);
                        }
                    }
                }
            }
        }
        Ok(())
    }

    pub(crate) fn close_expansion(&mut self) {
        let wanted: Vec<(String, String, f64)> = self
            .scene
            .domains
            .iter()
            .filter_map(|spec| match spec {
                DomainSpec::Structure {
                    name,
                    follows: Some(block),
                    reference_c: Some(reference),
                    ..
                } => Some((name.clone(), block.clone(), *reference)),
                _ => None,
            })
            .collect();

        for (structure, block, reference_c) in wanted {
            let Some(alpha) = self.expansion.get(&structure).cloned() else {
                continue;
            };
            let reference = Temperature::celsius(reference_c).to_si();
            let Some(source) = self.sim.domain_as::<pantometry::thermal::Solid3D>(&block) else {
                continue;
            };
            let (nx, ny, nz) = source.counts();
            let mut strain = vec![0.0; alpha.len()];
            // And the temperature a creep rate reads, element by element: the cell's, or for a
            // void cell — which has none, and so no thermal strain — the reference, which is the
            // temperature no thermal strain means. See [`CreepSpec`].
            let mut kelvin = vec![reference; alpha.len()];
            for k in 0..nz {
                for j in 0..ny {
                    for i in 0..nx {
                        let at = i + nx * (j + ny * k);
                        if at >= strain.len() {
                            continue;
                        }
                        let t = source.temperature_at(i, j, k).to_si();
                        if t.is_finite() {
                            strain[at] = alpha[at] * (t - reference);
                        }
                        if t.is_finite() && t > 0.0 {
                            kelvin[at] = t;
                        }
                    }
                }
            }
            if let Some(body) = self
                .sim
                .domain_as_mut::<pantometry::elastic::Block>(&structure)
            {
                body.stress_free_strain(|i, j, k| {
                    strain.get(i + nx * (j + ny * k)).copied().unwrap_or(0.0)
                });
                // Refused only for a temperature that is not above 0 K, and every one here is: a
                // cell's by the test above, the reference by the build, which refuses any other
                // for a body that creeps. A body that does not creep reads none, so a refusal there
                // is nothing lost. A refusal for one that creeps would keep the last window's
                // field, which nothing downstream could tell from this one — so it is asserted,
                // in every test build, rather than reasoned about.
                let set = body.set_temperature(|i, j, k| {
                    Temperature::from_si(
                        kelvin
                            .get(i + nx * (j + ny * k))
                            .copied()
                            .unwrap_or(reference),
                    )
                });
                // Every cell's is above 0 K by construction, so a refusal is the reference's — and
                // the build refuses that for any body that creeps.
                debug_assert!(
                    set || !(reference > 0.0 && reference.is_finite()),
                    "{structure}: a temperature field above 0 K was refused"
                );
            }
        }
    }

    /// How far past its own yield strength each structure was driven, and where.
    ///
    /// `(name, ratio, element)`, the ratio being the worst `von Mises / yield_strength` any element
    /// reached over the whole run, read after every solve. **One or less is a body the linear
    /// model describes; more is one it does not.** `pantometry-elastic` says so in its own words:
    /// a block of a material with no yield strength "is linear until `Block::set_yield` gives it
    /// one, and a linear solve past yield returns a displacement that is arithmetically correct
    /// and physically meaningless, and nothing in the answer says which."
    ///
    /// A material a structure's [`plastic`](DomainSpec::Structure) key names does flow, and is read
    /// against the strength it has reached, `σy + H·εp` with `εp` its element's mean: von Mises is
    /// convex, so a mean of stresses each on or inside its own yield surface is inside the mean
    /// surface, and over one there is a return that failed rather than a load. A scene whose every
    /// yielding material flows reads at most one, to rounding; scene 25's reads `0.99995`.
    ///
    /// A body of finite [`kinematics`](KinematicsSpec) is read the same way, its Cauchy stress
    /// against the strength stated, and over one is the same statement: a material the model has
    /// no flow for, carried past where it would have flowed, since a finite body takes no
    /// `plastic`.
    ///
    /// # It was the free strain, and that was a bound
    ///
    /// Until the block could say what stress it carried, this read `|free strain| / yield strain`:
    /// what an element would take if nothing held it, an upper bound on what it does carry. A
    /// bound in the safe direction, and a loose one — a fully held element takes all of its free
    /// strain as **pressure**, which a metal does not yield under. The von Mises stress is what the
    /// yield criterion is written in, so this is the model's own answer rather than a bound on it.
    ///
    /// It is an element's **mean**: where the stress varies across an element, its surface carries
    /// more, so a ratio just under one on a coarse mesh is not a margin.
    ///
    /// Measured at the build's first solve and after every one since, for every structure whose
    /// materials state a yield strength. Empty for a scene with none.
    pub fn past_yield(&self) -> Vec<(String, f64, [usize; 3])> {
        self.past_yield
            .iter()
            .map(|(name, (ratio, at))| (name.clone(), *ratio, *at))
            .collect()
    }

    /// Where each domain sits, keyed by the name the simulation knows it under.
    ///
    /// Built once per run rather than per frame: a placement is a property of the scene, and a
    /// scene does not move while it is being simulated. Rebuilding it 240 times would also have
    /// made a placement that *did* drift look like a working feature.
    pub fn placements(&self) -> BTreeMap<String, Placement> {
        self.scene.placements()
    }

    /// Refresh every tracking winding's temperature from the node it follows.
    ///
    /// **The one place in this application that couples two domains by hand**, and it is worth
    /// being precise about why that is allowed. Domains never read each other *inside* the step
    /// loop — they meet on the bus, which carries amounts and not state. This runs between
    /// frames, in the code that owns the simulation and could rebuild either domain from
    /// scratch, so nothing is being smuggled past the rule.
    ///
    /// It needed `Simulation::domain_as_mut`, which did not exist: a caller could read a domain
    /// and not write one, so this loop was unclosable from anywhere at all. `FRICTION.md` 18.
    ///
    /// Silent when a name does not resolve, and that is the wrong shape — a `tracks` pointing at
    /// a node that is not there produces a winding whose resistance never moves, which looks
    /// exactly like a correct run at a constant temperature. `World::build` validates the target
    /// up front so this cannot be reached with a bad name; the check there is the real one.
    pub(crate) fn close_feedback(&mut self) {
        let targets: Vec<(String, String, String)> = self
            .scene
            .domains
            .iter()
            .filter_map(|spec| match spec {
                DomainSpec::Winding {
                    name,
                    tracks: Some(path),
                    ..
                } => {
                    let (net, node) = path.split_once('/')?;
                    Some((name.clone(), net.to_string(), node.to_string()))
                }
                _ => None,
            })
            .collect();

        for (coil, net_name, node_name) in targets {
            let Some(net) = self.sim.domain_as::<ThermalNetwork>(&net_name) else {
                continue;
            };
            let Some(node) = net.node_named(&node_name) else {
                continue;
            };
            let t = net.temperature(node);
            if let Some(w) = self
                .sim
                .domain_as_mut::<pantometry::electrical::Winding>(&coil)
            {
                w.at_temperature(t);
            }
        }
    }
}

/// Re-exported from [`pantometry::scene`], which is where they live now.
///
/// They were defined here, because this crate was the only thing that had ever needed them and a
/// type nobody else can reach costs nothing to keep local. That stopped being true the moment
/// `publish = false` was the only reason a consumer could not draw a run: an application is not a
/// place to keep the shape of an answer.
pub use pantometry::scene::{Extent, Frame, Panel, PanelData, Placement};

impl DomainSpec {
    /// The balls of a `balls` or a `clumps` domain where they start, in the order a run lists them.
    /// Empty for every other kind.
    ///
    /// Read from the scene and not from a built world, so a scene the build refuses, for two bodies
    /// that start overlapping for one, can still be looked at. A ball with no size, and a body whose
    /// turn points nowhere, are left out: the build says why.
    pub fn starting_balls(&self) -> Vec<StartingBall> {
        let sized = |own: Option<f64>, all: Option<f64>| {
            own.or(all)
                .map(|mm| mm * 1e-3)
                .filter(|r| r.is_finite() && *r > 0.0)
        };
        let whole = |at: &[f64; 3]| at.iter().all(|v| v.is_finite());
        match self {
            DomainSpec::Balls {
                radius_mm, balls, ..
            } => balls
                .iter()
                .enumerate()
                .filter_map(|(entry, b)| {
                    Some(StartingBall {
                        entry,
                        ball: None,
                        at_m: Some(b.at_m).filter(whole)?,
                        radius_m: sized(b.radius_mm, *radius_mm)?,
                    })
                })
                .collect(),
            DomainSpec::Clumps {
                name,
                radius_mm,
                clumps,
                ..
            } => clumps
                .iter()
                .enumerate()
                .filter_map(|(entry, c)| Some((entry, c, c.turned(name, entry).ok()?)))
                .flat_map(|(entry, c, turn)| {
                    c.balls.iter().enumerate().filter_map(move |(k, b)| {
                        Some(StartingBall {
                            entry,
                            ball: Some(k),
                            at_m: Some(c.centre(turn, b).to_array()).filter(whole)?,
                            radius_m: sized(b.radius_mm, *radius_mm)?,
                        })
                    })
                })
                .collect(),
            _ => Vec::new(),
        }
    }

    /// Where this domain sits, and how much of it to sample.
    ///
    /// **The only place in this application that matches on a domain type to draw one**, and it
    /// is the right place: a scene format is a list of domain kinds already, so knowing them is
    /// its job rather than an admission. Every other such match is gone — the scalars a domain
    /// reports, the bodies it has, the unit its field is in, all of it is the domain's own.
    ///
    /// What is left here is the one thing a domain genuinely cannot answer: **how far a field
    /// extends**. `ScalarField` is a function of position and does not stop anywhere; a field
    /// that knew its own bounds would be a mesh. So the scene says, because the scene is what
    /// wrote the size down in the first place.
    ///
    /// Spelled out variant by variant rather than with a `_`, and that is deliberate. A wildcard
    /// here would give a newly added field domain no extent, and a domain with no extent is not
    /// drawn — the failure would be a missing panel in a report nobody was watching closely,
    /// which is exactly the shape of failure this crate keeps finding.
    pub fn placement(&self) -> Placement {
        match self {
            // A room is a rectangle, sampled at its own cell spacing so the picture has the
            // resolution the simulation does — no more, which would interpolate, and no less,
            // which would alias a mode into a smoother one.
            DomainSpec::Room {
                cells_across,
                width_m,
                height_m,
                ..
            } => {
                let nx = (*cells_across).max(3);
                let ny = (((height_m / width_m) * (nx - 1) as f64).round() as usize + 1).max(3);
                // **The grid's height, not the stated one.** `Room` takes `dx = width/(nx-1)`
                // and then quantises the height to a whole number of those, so a 4.4 x 3.1 m
                // room asked for 81 across is 3.080 m tall — 20 mm short, which is 0.36 of a
                // cell. The extent said 3.1, so every sample in y landed *between* nodes and
                // came back interpolated: measured on `03-room-pulse`, the panel's peak was
                // 0.1905 against the 0.1908 the nodes held, 0.149% low, and the last row was
                // clamped past the final node. A box that does not match the grid inside it is
                // the same defect `Lattice` fixes at the other end.
                let dx = width_m / (nx - 1) as f64;
                Placement::field(Extent::rectangle(
                    Length::m(*width_m),
                    Length::m((ny - 1) as f64 * dx),
                    nx,
                    ny,
                ))
            }
            // A bar is a line. One row, and the report picks a profile rather than a heatmap
            // from that shape alone.
            DomainSpec::Bar {
                cells, length_mm, ..
            } => Placement::field(Extent::line(Length::mm(*length_mm), (*cells).max(2))),
            // A conductor is a volume, sampled at its own cells: the potential is what the
            // solve produces, and a picture of it is where the current is going.
            DomainSpec::Conductor { cells, cell_mm, .. } => Placement::field(Extent::volume(
                LengthVec::from_si(
                    glam::DVec3::new(cells[0] as f64, cells[1] as f64, cells[2] as f64)
                        * cell_mm
                        * 1e-3,
                ),
                cells[0],
                cells[1],
                cells[2],
            )),
            // A basket is a volume, sampled at its own cells. `y` is the flow axis, so a slice
            // at fixed `k` is a vertical cut through the bed — which is the picture.
            DomainSpec::Puck { cells, cell_mm, .. } => Placement::field(Extent::volume(
                LengthVec::from_si(
                    glam::DVec3::new(cells[0] as f64, cells[1] as f64, cells[2] as f64)
                        * cell_mm
                        * 1e-3,
                ),
                cells[0],
                cells[1],
                cells[2],
            )),
            // A hall is a volume too, sampled at its own node count — which is the spacing the
            // width sets, applied to all three axes, so the picture has the resolution the
            // simulation does and no more.
            DomainSpec::Hall {
                width_m,
                height_m,
                depth_m,
                nodes_across,
                ..
            } => {
                let nx = (*nodes_across).max(2);
                let dx = width_m / (nx - 1) as f64;
                let nodes = |l: f64| ((l / dx).round().max(0.0) as usize) + 1;
                let (ny, nz) = (nodes(*height_m), nodes(*depth_m));
                Placement::field(Extent::volume(
                    LengthVec::m(
                        (nx - 1) as f64 * dx,
                        (ny - 1) as f64 * dx,
                        (nz - 1) as f64 * dx,
                    ),
                    nx,
                    ny,
                    nz,
                ))
            }
            // A block is a volume, and the extent says so. Sampled at the block's own cell
            // count, which is what `Extent::volume` is for — and which nothing in this format
            // could express until a domain with a 3D field arrived to need it.
            // A structure's field is its **nodes**, not its elements: the displacement lives at
            // the corners and there is one more of them along every axis. Getting that off by one
            // would draw a body one element short and nothing would say so.
            DomainSpec::Structure { cells, cell_mm, .. } => Placement::field(Extent::volume(
                LengthVec::from_si(
                    glam::DVec3::new(cells[0] as f64, cells[1] as f64, cells[2] as f64)
                        * cell_mm
                        * 1e-3,
                ),
                cells[0] + 1,
                cells[1] + 1,
                cells[2] + 1,
            )),
            DomainSpec::Block { cells, cell_mm, .. } => Placement::field(Extent::volume(
                LengthVec::from_si(
                    glam::DVec3::new(cells[0] as f64, cells[1] as f64, cells[2] as f64)
                        * cell_mm
                        * 1e-3,
                ),
                cells[0],
                cells[1],
                cells[2],
            )),
            // Bodies, which carry their own positions and need no extent.
            DomainSpec::Orbit { .. }
            | DomainSpec::Bounce { .. }
            | DomainSpec::Balls { .. }
            | DomainSpec::Clumps { .. }
            | DomainSpec::Atoms { .. }
            | DomainSpec::Protein { .. }
            | DomainSpec::Molecule { .. } => Placement::default(),
            // No picture at all: sources, sinks, a lumped mass, a graph of nodes. Their result
            // is a reading, and `Domain::readings` collects it without anybody placing them.
            DomainSpec::Heater { .. }
            | DomainSpec::Beam { .. }
            | DomainSpec::Lump { .. }
            | DomainSpec::Light { .. }
            | DomainSpec::Winding { .. }
            | DomainSpec::Network { .. }
            // A compartment is an apparent volume and not a place, so there is nothing to put
            // anywhere. `network` is the same and for the same reason.
            | DomainSpec::Compartments { .. } => Placement::default(),
            // A channel's field is its **speed**, sampled at its own cell centres. The caveat is
            // in the unit and in `Channel::as_field`'s doc rather than in a refusal to draw: a
            // magnitude shows where the fluid is moving fast and not which way it is going. Drawn
            // at all because this crate's own docs say "it looks like a fluid" is the easiest
            // wrong answer to accept, and the answer to that is closed forms **and** a picture.
            // A cavity's field is the **electric field's magnitude**, at its own cell centres, and
            // the caveat is the channel's: `E` is a vector and this is how big it is. What a
            // resonance looks like is the standing pattern, which a magnitude shows perfectly well.
            // A well is one-dimensional: the field is a line of samples along the well's width,
            // which the report draws as a profile rather than as a heatmap.
            DomainSpec::Well {
                cells, width_nm, ..
            } => Placement::field(Extent::volume(
                LengthVec::from_si(glam::DVec3::new(width_nm * 1e-9, 0.0, 0.0)),
                *cells,
                1,
                1,
            )),
            DomainSpec::Cavity { cells, cell_mm, .. }
            | DomainSpec::Channel { cells, cell_mm, .. } => Placement::field(Extent::volume(
                LengthVec::from_si(
                    glam::DVec3::new(cells[0] as f64, cells[1] as f64, cells[2] as f64)
                        * cell_mm
                        * 1e-3,
                ),
                cells[0],
                cells[1],
                cells[2],
            )),
        }
    }
}
