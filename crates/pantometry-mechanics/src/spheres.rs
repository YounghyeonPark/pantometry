//! Many balls hitting each other and the walls around them.
//!
//! [`ContactSystem`](crate::ContactSystem) presses points against one plane with a spring, so its
//! answer depends on how finely the spring is resolved and its balls pass through each other.
//! [`HardSpheres`] has no spring. Between two hits every ball is in free flight, which has a
//! closed form, and **when the next hit comes has one too**: a uniform gravity accelerates both
//! balls of a pair alike, so their separation changes at a constant velocity and the instant they
//! touch is the root of a quadratic. The march goes from hit to hit and the step the caller chose
//! never enters the physics: it adds no error of its own, and nothing is fast enough to pass
//! through a wall between two steps.
//!
//! It does add rounding, and balls that hit each other multiply it — each hit turns a small
//! difference in where two balls are into a larger one in where they go. Two balls and a few hits
//! agree to `1e-11` m however the time is divided. Forty-eight in a box do for a while and then
//! do not, and no arithmetic short of exact would make them.
//!
//! The arithmetic is `+ − × ÷` and `sqrt`, so a run is the same to the bit on every platform.
//!
//! # What a hit is
//!
//! Instantaneous, and between two bodies: [`resolve`](crate::resolve) for a pair and
//! [`rebound`] for a wall. Balls that touch and are struck pass the blow along a
//! pair at a time, all at one instant. That is what gives a Newton's cradle its behaviour, as many
//! balls out as went in, and it is a model: a real cradle's balls press on each other for a finite
//! time and the ones in the middle keep a little of the motion.
//!
//! When two hits fall at the same instant and share a ball, the outcome depends on which is taken
//! first and rigid bodies do not say which. Here a pair goes before a wall, and the lower index
//! before the higher.
//!
//! # A contact that lasts
//!
//! A ball that bounces lower and lower comes to rest after infinitely many bounces in a finite
//! time, and one lying on a floor or rolling along it is in contact at every instant, so a march
//! from hit to hit never gets past either. Left as it is, [`HardSpheres`] refuses that by name
//! rather than returning a ball that has sunk through its floor.
//!
//! [`HardSpheres::with_contact_step`] gives it a length of time to solve such contacts over, and
//! then there **is** a step in the physics. Two surfaces that would meet within it and, as it
//! begins, close no faster than gravity makes them in that time, `g h`, are in contact: they press
//! as hard as keeps them apart takes, and rub up to their friction. Everything faster is still a
//! hit, found exactly. What it costs:
//!
//! - A bounce slower than `g h` is taken as landed, and one up to twice that may be, which at a
//!   tenth of a millisecond is 2 mm/s.
//! - Where nothing turns the direction of the contact there is no error: a ball rolls down a
//!   slope to rounding. Where something does, one ball over another or a path that curls across
//!   a slope, it is second order in the step. A contact that begins, ends or goes from sliding to rolling within a step puts the ball
//!   out by something like `g h^2`.
//! - Such a contact can also leave the balls with a little more energy than they had. It is never
//!   published as heat, being the wrong sign for it: the ledger carries it until a loss covers
//!   it, and until then the mechanical energy and the heat add to more than there was.
//! - Balls resting on each other keep a gap or an overlap of up to about `1e-5 g h^2`, which at a
//!   millisecond is a tenth of a nanometre.
//! - How hard the contacts of a heap press is solved for round and round. A few settle to
//!   rounding. A jammed heap is left when no correction is above `g h / 1000`, or up to a tenth
//!   of `g h` if that takes long, and what is left is carried into the next step. The momentum
//!   and the energy are accounted for whatever is left. Balls a hundred times heavier than others
//!   in the same heap make it slow, and one twenty thousand times heavier than what it lies on is
//!   refused.
//! - Inside a step two balls sliding round each other pass through by `(w h)^2 / 8R`, with `w`
//!   the sliding speed and `R` the radii together, and one brushing a ceiling goes `g h^2 / 8`
//!   into it. At its end they do not. So that they cannot come out the other side, `g h^2` may be
//!   no more than a tenth of the smallest radius: 3 ms for a millimetre.
//! - A ball given no rolling resistance rolls for ever. [`Wall::with_rolling_resistance`] and
//!   [`HardSpheres::with_rolling_resistance`] give one, and it acts while a contact lasts: a hit
//!   has none.
//! - A ball given no spinning resistance spins on the spot for ever, about the line it is pressed
//!   along. [`Wall::with_spinning_resistance`] and [`HardSpheres::with_spinning_resistance`] give
//!   one, under the same terms. Friction and that resistance are taken apart from each other: a
//!   real ball that spins fast slides more easily for it, and one here does not.

use glam::DVec3;
use pantometry_core::conserved::quantity;
use pantometry_core::{Bodies, Domain, Exchange, Kind, Ledger, Reading, Violation};
use pantometry_units::{AccelerationVec, Energy, Length, LengthVec, Time, VelocityVec};

use crate::collision::{rebound, strike, turning, Elasticity, Sphere, Surface};
use crate::lasting::{press, Half, Hit, Touch};
use crate::{conserved, Ground, HEAT};

/// How many ulps of its own size a sum of a few terms can be out by. Used only to say that two
/// surfaces touch, or that a speed left after a hit is rounding rather than motion.
///
/// Rounding of the numbers held, which are speeds in the caller's frame: two balls travelling
/// together at `1e6` m/s and closing at `3e-9` are closing at less than their velocities can say,
/// and are left to. A frame the balls are slow in says more.
const ROUNDING: f64 = 8.0 * f64::EPSILON;

/// How many hits one step may hold, for each ball. A backstop: coming to rest is caught as itself,
/// and what is left is a step that really does hold this many, which a shorter one divides.
const HITS_PER_BALL: usize = 100_000;

/// The largest position, velocity or acceleration taken, in SI units. A miss distance is squared
/// twice over, and past the root of the largest double it is an infinity that compares as a miss.
const LARGEST: f64 = 1e70;

/// The most contact steps one step may be divided into, past which counting them is not exact.
const LONGEST: f64 = 9.0e15;

/// The least part of a contact step worth opening again after a hit. What a shorter one leaves
/// undone moves a surface by this part of `g h^2`.
const SLIVER: f64 = 1e-6;

/// The gap a contact may keep, either way, as a part of `g h^2`. Asked to close the last of one
/// while friction holds the ball where it is, the two never agree and the impulses run away.
const KEEP: f64 = 1e-5;

/// The part of a ball's radius `g h^2` may be. Two balls in contact are asked only where they
/// are at the end of a step, and twice the radii together is on the other side.
const PASSES: f64 = 0.1;

/// How many times round the overlaps in one contact step. A heavy ball on a light one is parted
/// from it a little at a time, and the next step goes on from where this one left off.
const SHIFTS: usize = 1_000;

/// The part of the radii together two surfaces may be left inside each other.
const SUNK: f64 = 1e-2;

/// How near two surfaces have to be as a contact step closes to be in contact, as a part of
/// `g h^2`. Wider than a solve that stops at [`ENOUGH`] leaves them: a ball missed here is one
/// lying on a floor at half of `g h`.
const NEAR: f64 = 1e-2;

/// How closely the impulses of lasting contacts are solved for, as a part of `g h`, and how
/// closely will do when they are slow to settle.
const FINE: f64 = 1e-10;
const ENOUGH: f64 = 1e-3;

/// A flat, immovable wall and how it bounces.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wall {
    /// Where it is, and which way out of the solid is.
    pub plane: Ground,
    /// How bouncy and how grippy it is.
    pub surface: Surface,
    /// How far ahead of a rolling ball's middle the wall pushes back; zero lets it roll for ever.
    pub rolling: Length,
    /// The lever of the wall's resistance to a ball spinning on the spot; zero lets it spin for
    /// ever.
    pub spinning: Length,
    /// What it is made of, which [`Clumps`](crate::Clumps) has its contacts give by.
    pub elasticity: Option<Elasticity>,
}

impl Wall {
    /// A wall on a plane, with a surface.
    pub fn new(plane: Ground, surface: Surface) -> Wall {
        Wall {
            plane,
            surface,
            rolling: Length::ZERO,
            spinning: Length::ZERO,
            elasticity: None,
        }
    }

    /// Resist rolling with a moment of up to `lever` times what presses the ball on.
    ///
    /// The surface gives under the ball and pushes back from a little ahead of its middle, and
    /// `lever` is that distance. Over the ball's radius it is the coefficient of rolling
    /// resistance, so a small ball stops sooner than a large one. A solid ball rolling at `v`
    /// along a level floor goes `7 v^2 r / (10 lever g)`, and one at rest stays on a slope up to
    /// `tan = lever / r`.
    ///
    /// It needs [`HardSpheres::with_contact_step`], since a hit is over at once and rolls nowhere.
    ///
    /// ```
    /// use glam::DVec3;
    /// use pantometry_core::{Domain, Exchange};
    /// use pantometry_mechanics::{Ground, HardSpheres, Sphere, Surface, Wall};
    /// use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Time, VelocityVec};
    ///
    /// let mut ball = Sphere::solid(Mass::kg(0.046), Length::mm(21.0), LengthVec::m(0.0, 0.0, 0.021))
    ///     .with_velocity(VelocityVec::m_per_s(1.8, 0.0, 0.0));
    /// ball.spin = DVec3::Y * (1.8 / 0.021);
    /// let green = Wall::new(Ground::floor(), Surface::new(0.3, 0.4))
    ///     .with_rolling_resistance(Length::mm(1.6));
    /// let gravity = AccelerationVec::from_si(DVec3::Z * -9.80665);
    /// let mut putt = HardSpheres::new("putt", &[ball], gravity, Surface::new(0.5, 0.2))
    ///     .with_wall(green)
    ///     .with_contact_step(Time::ms(1.0));
    /// putt.step(Time::ZERO, Time::s(10.0), &mut Exchange::new()).unwrap();
    ///
    /// let far = 7.0 * 1.8 * 1.8 * 0.021 / (10.0 * 0.0016 * 9.80665);
    /// assert!((putt.ball(0).position.to_si().x - far).abs() < 1e-5);
    /// assert!(putt.ball(0).velocity.to_si().length() < 1e-12);
    /// ```
    pub fn with_rolling_resistance(mut self, lever: Length) -> Wall {
        self.rolling = lever;
        self
    }

    /// Resist a ball spinning on the spot, about the wall's normal, with a moment of up to `lever`
    /// times what presses the ball on.
    ///
    /// The two touch over a patch and not at a point, and it rubs as it turns. Between hard round
    /// surfaces that press as Hertz has it, `lever` is `3 pi / 16` of the friction times the
    /// patch's radius. A solid ball turning at `w` on a level floor stops after
    /// `2 r^2 w / (5 lever g)`, having turned through `r^2 w^2 / (5 lever g)`.
    ///
    /// It needs [`HardSpheres::with_contact_step`], as rolling resistance does.
    ///
    /// ```
    /// use glam::DVec3;
    /// use pantometry_core::{Domain, Exchange};
    /// use pantometry_mechanics::{Ground, HardSpheres, Sphere, Surface, Wall};
    /// use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Time};
    ///
    /// let mut ball = Sphere::solid(Mass::kg(0.17), Length::mm(28.0), LengthVec::m(0.0, 0.0, 0.028));
    /// ball.spin = DVec3::Z * 30.0;
    /// let cloth = Wall::new(Ground::floor(), Surface::new(0.5, 0.2))
    ///     .with_spinning_resistance(Length::mm(0.5));
    /// let gravity = AccelerationVec::from_si(DVec3::Z * -9.80665);
    /// let mut table = HardSpheres::new("table", &[ball], gravity, Surface::new(0.9, 0.05))
    ///     .with_wall(cloth)
    ///     .with_contact_step(Time::ms(1.0));
    ///
    /// let stops = 2.0 * 0.028 * 0.028 * 30.0 / (5.0 * 0.0005 * 9.80665);
    /// table.step(Time::ZERO, Time::s(stops / 2.0), &mut Exchange::new()).unwrap();
    /// assert!((table.ball(0).spin.z - 15.0).abs() < 1e-9);
    /// table.step(Time::s(stops / 2.0), Time::s(stops), &mut Exchange::new()).unwrap();
    /// assert!(table.ball(0).spin.length() < 1e-9);
    /// ```
    pub fn with_spinning_resistance(mut self, lever: Length) -> Wall {
        self.spinning = lever;
        self
    }

    /// Say what it is made of, so that what hits it is there for a time.
    ///
    /// For a wall of [`Clumps`](crate::Clumps), as [`Clump::with_elasticity`](crate::Clump::with_elasticity)
    /// is for a body. In [`HardSpheres`] a hit takes no time whatever the wall is made of, and one
    /// with this is refused.
    pub fn with_elasticity(mut self, elasticity: Elasticity) -> Wall {
        self.elasticity = Some(elasticity);
        self
    }
}

/// When a ball next meets a wall.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Meeting {
    Never,
    After(f64),
    /// It is on the wall and gravity holds it there.
    Resting,
}

/// Everything a step changes.
#[derive(Clone, Debug)]
struct Motion {
    balls: Vec<Sphere>,
    /// How far each ball's velocity can be out, m/s: the rounding of the fastest hit it or
    /// whatever struck it has been in. A ball stopped dead by one at 2 m/s is left with a few
    /// `1e-16`, which beside its own speed is all there is and beside the 2 m/s is nothing.
    doubt: Vec<f64>,
    /// Velocity each ball was given and could not hold, being less than an ulp of what it has. A
    /// light ball squeezed between two heavy ones slows them only by such amounts at the end, and
    /// dropped they never add up.
    owed: Vec<DVec3>,
    dissipated: f64,
    hits: u64,
    /// Impulse each wall has taken, N·s.
    walls: Vec<DVec3>,
    /// The contacts of the last contact step, whose impulses are the first guess at the next.
    held: Vec<Touch>,
    /// How long that step was, s.
    over: f64,
    /// Joules a contact step has given the balls and not yet had back, never positive. Where a
    /// contact turns the solve is out by a little either way, and heat is only ever given off.
    unsettled: f64,
}

/// Balls in flight under uniform gravity, hitting each other and any number of flat walls.
///
/// See the [module](self) for how it marches and what it refuses.
///
/// ```
/// use glam::DVec3;
/// use pantometry_core::{Domain, Exchange};
/// use pantometry_mechanics::{HardSpheres, Sphere, Surface};
/// use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Time, VelocityVec};
///
/// // Three touching balls, and a fourth arriving at 2 m/s.
/// let ball = |x: f64| Sphere::solid(Mass::kg(0.1), Length::mm(10.0), LengthVec::m(x, 0.0, 0.0));
/// let mut row = HardSpheres::new(
///     "row",
///     &[
///         ball(-0.10).with_velocity(VelocityVec::m_per_s(2.0, 0.0, 0.0)),
///         ball(0.0),
///         ball(0.02),
///         ball(0.04),
///     ],
///     AccelerationVec::ZERO,
///     Surface::frictionless_elastic(),
/// );
/// row.step(Time::ZERO, Time::s(1.0), &mut Exchange::new()).unwrap();
///
/// // The last one leaves with all of it.
/// assert!(row.ball(0).velocity.to_si().length() < 1e-12);
/// assert!((row.ball(3).velocity.to_si().x - 2.0).abs() < 1e-12);
/// ```
pub struct HardSpheres {
    name: String,
    gravity: DVec3,
    surface: Surface,
    /// The lever of the resistance to one ball rolling on another, m.
    rolling: f64,
    /// And of the resistance to one spinning on another, m.
    spinning: f64,
    walls: Vec<Wall>,
    contact_step: Option<f64>,
    now: Motion,
    saved: Option<Motion>,
    refusal: Option<Violation>,
}

impl HardSpheres {
    /// Balls in the open, with one surface for every hit between two of them.
    pub fn new(
        name: impl Into<String>,
        balls: &[Sphere],
        gravity: AccelerationVec,
        surface: Surface,
    ) -> HardSpheres {
        let mut system = HardSpheres {
            name: name.into(),
            gravity: gravity.to_si(),
            surface,
            rolling: 0.0,
            spinning: 0.0,
            walls: Vec::new(),
            contact_step: None,
            now: Motion {
                balls: balls.to_vec(),
                doubt: vec![0.0; balls.len()],
                owed: vec![DVec3::ZERO; balls.len()],
                dissipated: 0.0,
                hits: 0,
                walls: Vec::new(),
                held: Vec::new(),
                over: 1.0,
                unsettled: 0.0,
            },
            saved: None,
            refusal: None,
        };
        system.refusal = system.why_not();
        system
    }

    /// Add a wall. It is a whole plane, so four of them and a floor make a tray.
    pub fn with_wall(mut self, wall: Wall) -> HardSpheres {
        self.walls.push(wall);
        self.now.walls.push(DVec3::ZERO);
        // The first thing wrong is the one to name, and it was there before this wall.
        if self.refusal.is_none() {
            self.refusal = self.why_not();
        }
        self
    }

    /// Let contacts last, solving for them over stretches no longer than `step`.
    ///
    /// Every step the caller takes is divided into equal stretches of at most this, so the answer
    /// depends on both. The [module](self) says what the length costs.
    ///
    /// ```
    /// use glam::DVec3;
    /// use pantometry_core::{Domain, Exchange};
    /// use pantometry_mechanics::{Ground, HardSpheres, Sphere, Surface, Wall};
    /// use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Time, VelocityVec};
    ///
    /// // Thrown along a floor without a spin, a ball slides until it rolls, at five sevenths of
    /// // the speed whatever the friction is.
    /// let grip = Surface::new(0.5, 0.2);
    /// let ball = Sphere::solid(Mass::kg(0.1), Length::mm(20.0), LengthVec::m(0.0, 0.0, 0.02))
    ///     .with_velocity(VelocityVec::m_per_s(1.4, 0.0, 0.0));
    /// let gravity = AccelerationVec::from_si(DVec3::Z * -9.80665);
    /// let mut floor = HardSpheres::new("floor", &[ball], gravity, grip)
    ///     .with_wall(Wall::new(Ground::floor(), grip))
    ///     .with_contact_step(Time::ms(1.0));
    /// floor.step(Time::ZERO, Time::s(1.0), &mut Exchange::new()).unwrap();
    /// assert!((floor.ball(0).velocity.to_si().x - 1.0).abs() < 1e-12);
    /// ```
    pub fn with_contact_step(mut self, step: Time) -> HardSpheres {
        self.contact_step = Some(step.to_si());
        // Asked again whatever was wrong: a resistance to rolling or spinning waits for this.
        self.refusal = self.why_not();
        self
    }

    /// Resist one ball rolling on another, as [`Wall::with_rolling_resistance`] does on a wall.
    ///
    /// It needs [`HardSpheres::with_contact_step`] too.
    pub fn with_rolling_resistance(mut self, lever: Length) -> HardSpheres {
        self.rolling = lever.to_si();
        if self.refusal.is_none() {
            self.refusal = self.why_not();
        }
        self
    }

    /// Resist one ball spinning on another about the line between them, as
    /// [`Wall::with_spinning_resistance`] does on a wall.
    ///
    /// It needs [`HardSpheres::with_contact_step`] too.
    pub fn with_spinning_resistance(mut self, lever: Length) -> HardSpheres {
        self.spinning = lever.to_si();
        if self.refusal.is_none() {
            self.refusal = self.why_not();
        }
        self
    }

    /// What is wrong with the balls and walls as they were given, if anything is. A system that
    /// answers here refuses every step with the same words.
    pub fn refusal(&self) -> Option<&Violation> {
        self.refusal.as_ref()
    }

    /// How many balls.
    pub fn count(&self) -> usize {
        self.now.balls.len()
    }

    /// One ball as it is now.
    pub fn ball(&self, index: usize) -> Sphere {
        self.now.balls[index]
    }

    /// How many hits there have been, each pair and each wall counted once.
    pub fn hits(&self) -> u64 {
        self.now.hits
    }

    /// The impulse a wall has taken since the start, N·s: over a time, the mean force on it.
    pub fn impulse_on_wall(&self, index: usize) -> DVec3 {
        self.now.walls[index]
    }

    /// Kinetic energy, the spins' included, plus gravitational potential about the origin.
    pub fn mechanical_energy(&self) -> Energy {
        Energy::from_si(
            self.now
                .balls
                .iter()
                .map(|b| energy_of(b, self.gravity))
                .sum(),
        )
    }

    /// Joules the hits and the rubbing have turned into heat over the run.
    pub fn dissipated_energy(&self) -> Energy {
        Energy::from_si(self.now.dissipated)
    }

    fn refuse(&self, what: impl Into<String>, detail: f64) -> Violation {
        Violation::at(self.name.clone(), what, detail)
    }

    fn why_not(&self) -> Option<Violation> {
        // Each comparison is the condition that has to hold, negated, so that a NaN fails it.
        let whole = |v: DVec3| v.length() <= LARGEST;
        if !whole(self.gravity) {
            return Some(self.refuse("gravity is not finite, or past 1e70", self.gravity.length()));
        }
        if let Some((what, value)) = bad_surface(&self.surface) {
            return Some(self.refuse(format!("{what} between the balls"), value));
        }
        for (kind, lever) in [("rolling", self.rolling), ("spinning", self.spinning)] {
            if !(lever >= 0.0 && lever.is_finite()) {
                return Some(
                    self.refuse(format!("the {kind} resistance between the balls, m"), lever),
                );
            }
        }
        if let Some(h) = self.contact_step {
            if !(h > 0.0 && h.is_finite()) {
                return Some(self.refuse("the contact step", h));
            }
            let fall = self.gravity.length() * h * h;
            for (i, b) in self.now.balls.iter().enumerate() {
                if fall > PASSES * b.radius.to_si() {
                    return Some(self.refuse(
                        format!(
                            "gravity over a contact step moves a ball further than a tenth of the \
                             radius of ball {i}, and could take one through it; a shorter step"
                        ),
                        h,
                    ));
                }
            }
        }
        for (i, b) in self.now.balls.iter().enumerate() {
            let (m, r) = (b.mass.to_si(), b.radius.to_si());
            for (what, value) in [("mass", m), ("radius", r), ("moment of inertia", b.inertia)] {
                if !(value > 0.0 && value.is_finite()) {
                    return Some(self.refuse(format!("the {what} of ball {i}"), value));
                }
            }
            for (what, value) in [
                ("position", b.position.to_si()),
                ("velocity", b.velocity.to_si()),
                ("spin", b.spin),
            ] {
                if !whole(value) {
                    return Some(self.refuse(
                        format!("the {what} of ball {i} is not finite, or past 1e70"),
                        value.length(),
                    ));
                }
            }
        }
        for (w, wall) in self.walls.iter().enumerate() {
            let (n, o) = (wall.plane.normal, wall.plane.offset.to_si());
            // Not glam's `is_normalized`, which allows two parts in ten thousand: a rebound turns
            // `v` into `v (1 - 2 n^2)`, so an elastic wall that far out makes energy at each hit.
            let square = n.length_squared();
            if (square - 1.0).abs() > ROUNDING || square.is_nan() {
                return Some(self.refuse(
                    format!("the normal of wall {w} is not of length one; normalize it"),
                    n.length(),
                ));
            }
            if !o.is_finite() {
                return Some(self.refuse(format!("the offset of wall {w}"), o));
            }
            if let Some((what, value)) = bad_surface(&wall.surface) {
                return Some(self.refuse(format!("{what} of wall {w}"), value));
            }
            if let Some(elasticity) = wall.elasticity {
                return Some(self.refuse(
                    format!(
                        "wall {w} says what it is made of, and a hit takes no time here, so nothing \
                         would go by it; `Clumps` has hits that do. Its Young's modulus, Pa"
                    ),
                    elasticity.youngs_modulus.to_si(),
                ));
            }
            for (kind, lever) in [("rolling", wall.rolling), ("spinning", wall.spinning)] {
                let lever = lever.to_si();
                if !(lever >= 0.0 && lever.is_finite()) {
                    return Some(
                        self.refuse(format!("the {kind} resistance of wall {w}, m"), lever),
                    );
                }
            }
        }
        for (i, a) in self.now.balls.iter().enumerate() {
            for (w, wall) in self.walls.iter().enumerate() {
                let (gap, slack) = gap_to(a, &wall.plane);
                if gap < -slack || gap.is_nan() {
                    return Some(self.refuse(format!("ball {i} starts inside wall {w}, m"), -gap));
                }
            }
            for (j, b) in self.now.balls.iter().enumerate().skip(i + 1) {
                let (gap, slack) = gap_between(a, b);
                if gap < -slack || gap.is_nan() {
                    return Some(
                        self.refuse(format!("balls {i} and {j} start overlapping, m"), -gap),
                    );
                }
            }
        }
        // Last, because a contact step given later answers it and nothing else.
        if self.contact_step.is_none() {
            let between = ("between the balls".to_string(), self.rolling, self.spinning);
            let walls = self.walls.iter().enumerate().map(|(w, wall)| {
                let (rolling, spinning) = (wall.rolling.to_si(), wall.spinning.to_si());
                (format!("of wall {w}"), rolling, spinning)
            });
            let idle = std::iter::once(between)
                .chain(walls)
                .flat_map(|(whose, rolling, spinning)| {
                    [
                        ("rolling", whose.clone(), rolling),
                        ("spinning", whose, spinning),
                    ]
                })
                .find(|(_, _, lever)| *lever > 0.0);
            if let Some((kind, whose, lever)) = idle {
                return Some(self.refuse(
                    format!(
                        "the {kind} resistance {whose} acts only while a contact lasts, and that \
                         needs a contact step; m"
                    ),
                    lever,
                ));
            }
        }
        None
    }

    /// The next hit within `window` seconds, and when, but for the contacts that are held.
    fn next(&self, motion: &Motion, window: f64) -> Result<Option<(f64, Hit)>, Violation> {
        let (balls, doubt) = (&motion.balls, &motion.doubt);
        // Held in the order the loops below go in, so one look at the next of them is enough.
        let mut held = motion.held.iter().map(|t| t.hit).peekable();
        let mut soonest: Option<(f64, Hit)> = None;
        let mut offer = |t: f64, hit: Hit| {
            let first = match soonest {
                Some((best, _)) => t < best,
                None => true,
            };
            if t <= window && first {
                soonest = Some((t, hit));
            }
        };
        for (i, a) in balls.iter().enumerate() {
            for (j, b) in balls.iter().enumerate().skip(i + 1) {
                if held.next_if_eq(&Hit::Pair(i, j)).is_some() {
                    continue;
                }
                if let Some(t) = time_to_touch(a, b, doubt[i] + doubt[j]) {
                    offer(t, Hit::Pair(i, j));
                }
            }
        }
        for (i, ball) in balls.iter().enumerate() {
            for (w, wall) in self.walls.iter().enumerate() {
                if held.next_if_eq(&Hit::Wall(i, w)).is_some() {
                    continue;
                }
                match time_to_wall(ball, &wall.plane, self.gravity, doubt[i]) {
                    Meeting::Never => {}
                    Meeting::After(t) => offer(t, Hit::Wall(i, w)),
                    Meeting::Resting => {
                        return Err(self.refuse(
                            format!(
                                "ball {i} is at rest on wall {w}, and a contact that lasts \
                                 needs a contact step; seconds of the step left"
                            ),
                            window,
                        ))
                    }
                }
            }
        }
        Ok(soonest)
    }

    /// Carry a motion `h` seconds on, returning the heat it made.
    fn march(&self, motion: &mut Motion, h: f64) -> Result<f64, Violation> {
        let mut taken = 0;
        let mut heat = 0.0;
        match self.contact_step {
            None => self.fly_and_hit(motion, h, &mut heat, &mut taken)?,
            // Nothing holds two balls together without gravity, so nothing lasts.
            Some(_) if self.gravity == DVec3::ZERO => {
                self.fly_and_hit(motion, h, &mut heat, &mut taken)?
            }
            Some(most) => {
                // A step that is a whole number of them to rounding is that many.
                let parts = (h / most * (1.0 - ROUNDING)).ceil().max(1.0);
                if parts > LONGEST {
                    return Err(self.refuse("contact steps in one step", parts));
                }
                for _ in 0..parts as u64 {
                    taken = 0;
                    self.stretch(motion, h / parts, &mut heat, &mut taken)?;
                }
                heat += motion.unsettled;
                motion.unsettled = heat.min(0.0);
                heat = heat.max(0.0);
            }
        }
        motion.dissipated += heat;
        for (i, b) in motion.balls.iter().enumerate() {
            let state = b.position.to_si() + b.velocity.to_si() + b.spin;
            if !(state.is_finite() && heat.is_finite()) {
                return Err(self.refuse(format!("ball {i} overflowed"), state.length()));
            }
        }
        Ok(heat)
    }

    /// Fly from hit to hit until `left` is used up.
    fn fly_and_hit(
        &self,
        motion: &mut Motion,
        mut left: f64,
        heat: &mut f64,
        taken: &mut usize,
    ) -> Result<(), Violation> {
        while let Some((t, hit)) = self.next(motion, left)? {
            self.tally(motion, taken)?;
            fly(&mut motion.balls, self.gravity, t);
            left -= t;
            *heat += self.blow(motion, hit);
        }
        fly(&mut motion.balls, self.gravity, left);
        Ok(())
    }

    /// One contact step: open the contacts, fly from hit to hit, close them.
    fn stretch(
        &self,
        motion: &mut Motion,
        h: f64,
        heat: &mut f64,
        taken: &mut usize,
    ) -> Result<(), Violation> {
        let slow = self.gravity.length() * h;
        let mut left = h;
        let mut opened = false;
        let mut struck = vec![false; motion.balls.len()];
        loop {
            // A hit has changed what every contact it can be felt through carries, and those start
            // again from here. The others are where they were going already, and solving for them
            // again changes nothing. Half of each in one heap is a floor that asks a ball to stay
            // and a wall whose friction asks it to come back down, and no load does both.
            let mut touches = self.touches(motion, left, slow, slow * h);
            let mut more = true;
            while more {
                more = false;
                for t in &touches {
                    if let Hit::Pair(i, j) = t.hit {
                        if struck[i] != struck[j] {
                            (struck[i], struck[j]) = (true, true);
                            more = true;
                        }
                    }
                }
            }
            for t in &mut touches {
                if let Some(old) = motion.held.iter().find(|o| o.hit == t.hit) {
                    let given = old.total().across(t.normal);
                    if opened {
                        (t.before, t.before_grip) = (given.load, given.grip);
                        (t.before_brake, t.before_drag) = (given.brake, given.drag);
                        if !struck[t.hit.ball()] {
                            t.since = old.since;
                            t.keep = old.keep;
                        }
                    } else {
                        // Over a shorter time a contact is given less.
                        let less = h / motion.over;
                        (t.load, t.grip) = (given.load * less, given.grip * less);
                        (t.brake, t.drag) = (given.brake * less, given.drag * less);
                    }
                }
            }
            if left > SLIVER * h {
                let half = Half::Opening { left };
                *heat += self.press(motion, &mut touches, half, slow, left)?;
            }
            motion.held = touches;
            opened = true;
            let Some((t, hit)) = self.next(motion, left)? else {
                break;
            };
            self.tally(motion, taken)?;
            fly(&mut motion.balls, self.gravity, t);
            left -= t;
            *heat += self.blow(motion, hit);
            struck.fill(false);
            struck[hit.ball()] = true;
            if let Hit::Pair(_, j) = hit {
                struck[j] = true;
            }
        }
        fly(&mut motion.balls, self.gravity, left);

        *heat += self.part(motion, KEEP * slow * h)?;

        // What the opening brought together is held there; what it did not reach is in flight.
        let near = NEAR * slow * h;
        let mut closing = Vec::new();
        for old in &motion.held {
            let mut t = self.touch(motion, old.hit);
            if t.gap <= near + 2.0 * self.slack(motion, old.hit) {
                let given = old.total().across(t.normal);
                (t.load, t.grip) = (given.load, given.grip);
                (t.brake, t.drag) = (given.brake, given.drag);
                t.since = old.since;
                closing.push(t);
            }
        }
        *heat += self.press(motion, &mut closing, Half::Closing, slow, h)?;
        motion.held = closing;
        motion.over = h;
        Ok(())
    }

    /// Move the balls of contacts that have sunk further than `most` into each other apart, and
    /// return the heat of it, which is the height they lost.
    ///
    /// Moved and not pushed: an impulse that has to part two surfaces friction is holding can be
    /// one no finite load gives.
    fn part(&self, motion: &mut Motion, most: f64) -> Result<f64, Violation> {
        let mut heat = 0.0;
        for _ in 0..SHIFTS {
            let mut deepest = 0.0f64;
            for k in 0..motion.held.len() {
                let hit = motion.held[k].hit;
                let t = self.touch(motion, hit);
                if t.gap >= -(most + self.slack(motion, hit)) {
                    continue;
                }
                deepest = deepest.min(t.gap);
                let share = t.normal * (-t.gap / t.gives);
                let mut shift = |i: usize, by: DVec3| {
                    let ball = &mut motion.balls[i];
                    ball.position += LengthVec::from_si(by / ball.mass.to_si());
                    heat += self.gravity.dot(by);
                };
                match hit {
                    Hit::Pair(i, j) => {
                        shift(i, -share);
                        shift(j, share);
                    }
                    Hit::Wall(i, _) => shift(i, share),
                }
            }
            if deepest == 0.0 {
                return Ok(heat);
            }
        }
        for t in &motion.held {
            let now = self.touch(motion, t.hit);
            if now.gap < -SUNK * now.reach {
                return Err(self.refuse(
                    "balls pressed into each other faster than they can be parted, m",
                    -now.gap,
                ));
            }
        }
        Ok(heat)
    }

    /// One hit more, or too many.
    fn tally(&self, motion: &Motion, taken: &mut usize) -> Result<(), Violation> {
        if *taken == HITS_PER_BALL.saturating_mul(motion.balls.len()) {
            return Err(self.refuse(
                "hits in one step and more to come; a shorter step divides them, unless they are \
                 all at one instant",
                *taken as f64,
            ));
        }
        *taken += 1;
        Ok(())
    }

    /// Resolve one hit where the balls are, returning the heat of it.
    fn blow(&self, motion: &mut Motion, hit: Hit) -> f64 {
        // Rounding can put the flight an ulp short, and then the two are not closing yet or not
        // touching yet. The hit is found again, from nearer.
        let (closing, lost) = match hit {
            Hit::Pair(i, j) => {
                let (head, tail) = motion.balls.split_at_mut(j);
                let (a, b) = (&mut head[i], &mut tail[0]);
                let (va, vb) = (a.velocity.to_si(), b.velocity.to_si());
                let doubt = (ROUNDING * speeds(a, b))
                    .max(motion.doubt[i])
                    .max(motion.doubt[j]);
                motion.doubt[i] = doubt;
                motion.doubt[j] = doubt;
                let (impulse, lost) = strike(a, b, self.surface);
                give(a, va, -impulse, &mut motion.owed[i]);
                give(b, vb, impulse, &mut motion.owed[j]);
                (impulse != DVec3::ZERO, lost)
            }
            Hit::Wall(i, w) => {
                let ball = &mut motion.balls[i];
                let was = ball.momentum();
                let speed = ball.velocity.to_si().length();
                motion.doubt[i] = motion.doubt[i].max(ROUNDING * speed);
                let wall = &self.walls[w];
                let lost = rebound(ball, wall.plane.normal, wall.surface).to_si();
                let given = (was - ball.momentum()).to_si();
                motion.walls[w] += given;
                (given != DVec3::ZERO, lost)
            }
        };
        motion.hits += u64::from(closing);
        lost
    }

    /// Solve one half of the contacts and book it: the heat, and what the walls took.
    fn press(
        &self,
        motion: &mut Motion,
        touches: &mut [Touch],
        half: Half,
        slow: f64,
        over: f64,
    ) -> Result<f64, Violation> {
        // The gap is only known to its rounding, and so the speed that closes it.
        let rounding = touches
            .iter()
            .map(|t| self.slack(motion, t.hit) / over + ROUNDING * self.speed(motion, t.hit))
            .fold(0.0, f64::max);
        let (fine, enough) = (FINE * slow + rounding, ENOUGH * slow + rounding);
        let heat = press(&mut motion.balls, touches, half, fine, enough).map_err(|worst| {
            self.refuse(
                "the contacts did not settle on how hard they press; m/s still being corrected",
                worst,
            )
        })?;
        for t in touches.iter() {
            if let Hit::Wall(_, w) = t.hit {
                motion.walls[w] -= t.normal * t.load + t.grip;
            }
        }
        Ok(heat)
    }

    /// Surfaces that would meet within `left`, closing no faster than `slow`: in the order
    /// [`HardSpheres::next`] looks for hits.
    fn touches(&self, motion: &Motion, left: f64, slow: f64, fall: f64) -> Vec<Touch> {
        let mut found = Vec::new();
        let n = motion.balls.len();
        let mut consider = |hit: Hit| {
            let mut t = self.touch(motion, hit);
            t.keep = t.gap.min(KEEP * fall + self.slack(motion, hit));
            t.since = left;
            let closing = -t.normal.dot(self.parting(motion, hit));
            // Far from the origin, or over a short time, one can lie on a wall by the rounding of
            // where it is and be too fast by gravity's measure.
            let resting = match hit {
                Hit::Pair(..) => false,
                Hit::Wall(i, w) => {
                    let (b, wall) = (&motion.balls[i], &self.walls[w].plane);
                    time_to_wall(b, wall, self.gravity, motion.doubt[i]) == Meeting::Resting
                }
            };
            let reached = t.gap <= (closing + slow) * left + self.slack(motion, hit);
            if resting || (closing <= slow && reached) {
                found.push(t);
            }
        };
        for i in 0..n {
            for j in i + 1..n {
                consider(Hit::Pair(i, j));
            }
        }
        for i in 0..n {
            for w in 0..self.walls.len() {
                consider(Hit::Wall(i, w));
            }
        }
        found
    }

    /// The velocity of the second centre from the first, or of a ball from a wall.
    fn parting(&self, motion: &Motion, hit: Hit) -> DVec3 {
        let v = |i: usize| motion.balls[i].velocity.to_si();
        match hit {
            Hit::Pair(i, j) => v(j) - v(i),
            Hit::Wall(i, _) => v(i),
        }
    }

    fn speed(&self, motion: &Motion, hit: Hit) -> f64 {
        match hit {
            Hit::Pair(i, j) => speeds(&motion.balls[i], &motion.balls[j]),
            Hit::Wall(i, _) => motion.balls[i].velocity.to_si().length(),
        }
    }

    fn slack(&self, motion: &Motion, hit: Hit) -> f64 {
        match hit {
            Hit::Pair(i, j) => gap_between(&motion.balls[i], &motion.balls[j]).1,
            Hit::Wall(i, w) => gap_to(&motion.balls[i], &self.walls[w].plane).1,
        }
    }

    /// A contact as it is now, with nothing given yet.
    fn touch(&self, motion: &Motion, hit: Hit) -> Touch {
        let balls = &motion.balls;
        let light = |b: &Sphere| 1.0 / b.mass.to_si();
        let blank = Touch {
            hit,
            normal: DVec3::ZERO,
            apart: DVec3::ZERO,
            gap: 0.0,
            keep: 0.0,
            reach: 0.0,
            gives: 0.0,
            slides: 0.0,
            friction: 0.0,
            turns: 0.0,
            rolling: 0.0,
            spinning: 0.0,
            pull: DVec3::ZERO,
            before: 0.0,
            before_grip: DVec3::ZERO,
            before_brake: DVec3::ZERO,
            before_drag: 0.0,
            since: 0.0,
            load: 0.0,
            grip: DVec3::ZERO,
            brake: DVec3::ZERO,
            drag: 0.0,
        };
        match hit {
            Hit::Pair(i, j) => {
                let (a, b) = (&balls[i], &balls[j]);
                let apart = (b.position - a.position).to_si();
                let gives = light(a) + light(b);
                Touch {
                    normal: apart / apart.length(),
                    apart,
                    gap: gap_between(a, b).0,
                    reach: a.radius.to_si() + b.radius.to_si(),
                    gives,
                    slides: gives + turning(a) + turning(b),
                    friction: self.surface.friction,
                    turns: 1.0 / a.inertia + 1.0 / b.inertia,
                    rolling: self.rolling,
                    spinning: self.spinning,
                    ..blank
                }
            }
            Hit::Wall(i, w) => {
                let (b, wall) = (&balls[i], &self.walls[w]);
                Touch {
                    normal: wall.plane.normal,
                    gap: gap_to(b, &wall.plane).0,
                    reach: b.radius.to_si(),
                    gives: light(b),
                    slides: light(b) + turning(b),
                    friction: wall.surface.friction,
                    turns: 1.0 / b.inertia,
                    rolling: wall.rolling.to_si(),
                    spinning: wall.spinning.to_si(),
                    pull: self.gravity,
                    ..blank
                }
            }
        }
    }
}

/// What is wrong with a surface, and the number that is.
pub(crate) fn bad_surface(surface: &Surface) -> Option<(&'static str, f64)> {
    let (e, mu) = (surface.restitution, surface.friction);
    if !(0.0..=1.0).contains(&e) {
        return Some(("the restitution", e));
    }
    if !(mu >= 0.0 && mu.is_finite()) {
        return Some(("the friction", mu));
    }
    None
}

/// Kinetic energy plus potential about the origin.
fn energy_of(ball: &Sphere, gravity: DVec3) -> f64 {
    ball.kinetic_energy().to_si() - ball.mass.to_si() * gravity.dot(ball.position.to_si())
}

/// Free flight for `t` seconds, which is exact: `x + v t + g t²/2`.
fn fly(balls: &mut [Sphere], gravity: DVec3, t: f64) {
    for b in balls {
        let v = b.velocity.to_si();
        b.position += LengthVec::from_si(v * t + gravity * (0.5 * t * t));
        b.velocity = VelocityVec::from_si(v + gravity * t);
    }
}

/// Give a ball that had velocity `was` an impulse, with what it was owed, and keep what is lost.
fn give(ball: &mut Sphere, was: DVec3, impulse: DVec3, owed: &mut DVec3) {
    let change = impulse / ball.mass.to_si() + *owed;
    let now = was + change;
    *owed = change - (now - was);
    ball.velocity = VelocityVec::from_si(now);
}

/// The two speeds together, which is what the rounding of a hit between them scales with.
fn speeds(a: &Sphere, b: &Sphere) -> f64 {
    a.velocity.to_si().length() + b.velocity.to_si().length()
}

/// The gap between two balls' surfaces, and the rounding it carries.
fn gap_between(a: &Sphere, b: &Sphere) -> (f64, f64) {
    let (pa, pb) = (a.position.to_si(), b.position.to_si());
    let reach = a.radius.to_si() + b.radius.to_si();
    (
        (pb - pa).length() - reach,
        ROUNDING * (pa.length() + pb.length() + reach),
    )
}

/// The gap between a ball's surface and a plane, and the rounding it carries.
fn gap_to(ball: &Sphere, plane: &Ground) -> (f64, f64) {
    let p = ball.position.to_si();
    let (o, r) = (plane.offset.to_si(), ball.radius.to_si());
    (
        p.dot(plane.normal) - o - r,
        ROUNDING * (p.length() + o.abs() + r),
    )
}

/// Seconds until two balls touch, or `None` if they never do.
///
/// Both fall alike, so the separation is `d + w t` and touching is `|d + w t| = R`.
///
/// `doubt` is how far their relative velocity can be out before anything is said of the speeds
/// they have now.
fn time_to_touch(a: &Sphere, b: &Sphere, doubt: f64) -> Option<f64> {
    let d = (b.position - a.position).to_si();
    let w = (b.velocity - a.velocity).to_si();
    let closing = -d.dot(w);
    // A NaN is no meeting rather than one at NaN.
    if closing <= 0.0 || closing.is_nan() {
        return None;
    }
    let (gap, slack) = gap_between(a, b);
    if gap <= slack {
        // Touching. What a hit leaves along the line of centres when it should leave nothing is
        // rounding; anything above that is a blow.
        let noise = doubt + ROUNDING * speeds(a, b);
        return (closing > noise * d.length()).then_some(0.0);
    }
    let reach = a.radius.to_si() + b.radius.to_si();
    // `(d·w)² − w²(d² − R²)`, written so that a near miss is not the difference of two large
    // numbers: `d × w` is the miss distance times the speed.
    let within = w.length_squared() * reach * reach - d.cross(w).length_squared();
    if within < 0.0 || within.is_nan() {
        return None;
    }
    // The nearer root, in the form that does not subtract.
    Some(gap * (gap + 2.0 * reach) / (closing + within.sqrt()))
}

/// When a ball next meets a plane: the first root of `s + v t + a t²/2` in the future.
fn time_to_wall(ball: &Sphere, plane: &Ground, gravity: DVec3, doubt: f64) -> Meeting {
    let v = ball.velocity.to_si().dot(plane.normal);
    // Along the wall is along it, when all there is into it is the rounding of the normal.
    let a = match gravity.dot(plane.normal) {
        into if into.abs() <= ROUNDING * gravity.length() => 0.0,
        into => into,
    };
    let (gap, slack) = gap_to(ball, plane);
    if gap <= slack {
        // Held down, and with too little speed to rise further than the gap can be told from
        // nothing: the bounces that are left are not motion any more.
        if a < 0.0 && v * v <= -2.0 * a * slack.max(-gap) {
            return Meeting::Resting;
        }
        // On the wall and moving into it. With nothing holding it there, a speed that is only
        // the rounding of the last hit is no blow; held down, it would come back, so it is.
        let noise = if a < 0.0 {
            0.0
        } else {
            doubt + ROUNDING * ball.velocity.to_si().length()
        };
        if v < -noise {
            return Meeting::After(0.0);
        }
    }
    if a < 0.0 {
        // It comes back whatever it is doing now.
        let root = (v * v - 2.0 * a * gap).sqrt();
        return Meeting::After(if v < 0.0 {
            2.0 * gap / (root - v)
        } else {
            (v + root) / -a
        });
    }
    if v >= 0.0 || gap <= slack || v.is_nan() {
        return Meeting::Never;
    }
    // Approaching, and gravity along the wall or away from it: it may turn back first.
    let within = v * v - 2.0 * a * gap;
    if within < 0.0 || within.is_nan() {
        return Meeting::Never;
    }
    Meeting::After(2.0 * gap / (within.sqrt() - v))
}

/// The balls at their centres, coloured by speed. A tray's walls are real but they are planes,
/// not a box, so there is no `cell` to report.
impl Bodies for HardSpheres {
    fn count(&self) -> usize {
        HardSpheres::count(self)
    }
    fn position(&self, i: usize) -> LengthVec {
        self.now.balls[i].position
    }
    fn value(&self, i: usize) -> f64 {
        self.now.balls[i].velocity.to_si().length()
    }
    fn value_unit(&self) -> &'static str {
        "m/s"
    }
    fn radius(&self, i: usize) -> Option<Length> {
        Some(self.now.balls[i].radius)
    }
}

impl Domain for HardSpheres {
    fn name(&self) -> &str {
        &self.name
    }

    fn kind(&self) -> Kind {
        Kind::Evolving
    }

    /// None: a step of any length is marched from hit to hit, and lasting contacts divide it
    /// themselves, so the length is only how often the caller looks.
    fn max_stable_dt(&self, _now: Time) -> Time {
        Time::from_si(f64::INFINITY)
    }

    /// Fly to the next hit, resolve it, and again until the step is used up.
    ///
    /// A step that is refused changes nothing. The work is every pair at every hit.
    fn step(&mut self, _t: Time, dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
        if let Some(why) = &self.refusal {
            return Err(why.clone());
        }
        let h = dt.to_si();
        if !(h >= 0.0 && h.is_finite()) {
            return Err(self.refuse("time step", h));
        }
        if h == 0.0 {
            return Ok(());
        }
        let mut motion = self.now.clone();
        let heat = self.march(&mut motion, h)?;
        self.now = motion;
        bus.publish(HEAT, heat);
        Ok(())
    }

    /// The mechanical energy the balls hold, and their momentum where nothing outside takes any.
    ///
    /// Gravity and a wall each change the balls' momentum and neither is on the bus, so with
    /// either the entry would be a claim the system does not make.
    /// [`HardSpheres::impulse_on_wall`] is the other side of that account.
    fn ledger(&self) -> Ledger {
        let mut ledger = Ledger::new().with(quantity::ENERGY, self.now.unsettled);
        let alone = self.gravity == DVec3::ZERO && self.walls.is_empty();
        // One entry a ball, so the scale is a ball's own and not the total, which can be zero.
        for b in &self.now.balls {
            ledger.add(quantity::ENERGY, energy_of(b, self.gravity));
            if alone {
                let p = b.momentum().to_si();
                ledger.add(conserved::MOMENTUM_X, p.x);
                ledger.add(conserved::MOMENTUM_Y, p.y);
                ledger.add(conserved::MOMENTUM_Z, p.z);
            }
        }
        ledger
    }

    /// The energy it loses is the heat it publishes, so its books are its own.
    fn books_balance(&self) -> bool {
        true
    }

    fn checkpoint(&mut self) {
        self.saved = Some(self.now.clone());
    }

    fn restore(&mut self) {
        if let Some(saved) = &self.saved {
            self.now = saved.clone();
        }
    }

    fn supports_restore(&self) -> bool {
        true
    }

    /// How many hits there have been, the mechanical energy the balls have, and the heat their
    /// hits and rubbing have made of the rest. With a contact step a meeting too slow to be a hit
    /// is not counted, so `hits` depends on that step and the energies hardly do.
    fn readings(&self) -> Vec<Reading> {
        vec![
            Reading::new(&self.name, "hits", self.now.hits as f64, ""),
            Reading::new(
                &self.name,
                "mechanical energy",
                self.mechanical_energy().to_si(),
                "J",
            ),
            Reading::new(&self.name, "dissipated", self.now.dissipated, "J"),
        ]
    }

    fn as_bodies(&self) -> Option<&dyn Bodies> {
        Some(self)
    }

    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }

    fn as_any_mut(&mut self) -> Option<&mut dyn std::any::Any> {
        Some(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pantometry_core::{Schedule, Simulation};
    use pantometry_units::Mass;

    const G: f64 = 9.80665;

    fn down() -> AccelerationVec {
        AccelerationVec::from_si(DVec3::new(0.0, 0.0, -G))
    }

    fn ball(m: f64, r: f64, at: DVec3) -> Sphere {
        Sphere::solid(Mass::kg(m), Length::m(r), LengthVec::from_si(at))
    }

    fn moving(m: f64, r: f64, at: DVec3, v: DVec3) -> Sphere {
        ball(m, r, at).with_velocity(VelocityVec::from_si(v))
    }

    fn floor(e: f64, mu: f64) -> Wall {
        Wall::new(Ground::floor(), Surface::new(e, mu))
    }

    fn plane(normal: DVec3, offset: f64, surface: Surface) -> Wall {
        Wall::new(
            Ground {
                normal,
                offset: Length::m(offset),
            },
            surface,
        )
    }

    fn run(system: &mut HardSpheres, seconds: f64, steps: usize) -> f64 {
        let mut bus = Exchange::new();
        let mut heat = 0.0;
        for _ in 0..steps {
            system
                .step(Time::ZERO, Time::s(seconds / steps as f64), &mut bus)
                .unwrap_or_else(|e| panic!("{e}"));
            heat += bus.take(HEAT);
        }
        heat
    }

    fn velocity(system: &HardSpheres, i: usize) -> DVec3 {
        system.ball(i).velocity.to_si()
    }

    fn position(system: &HardSpheres, i: usize) -> DVec3 {
        system.ball(i).position.to_si()
    }

    /// Dropped from `h`, a ball comes back to `e^2n h` after `n` bounces, and is at the top of the
    /// `n`th at `T (1 + 2 e + 2 e^2 + ... + 2 e^(n-1) + e^n)` with `T` the fall. One step covers
    /// all of it.
    #[test]
    fn a_bounce_returns_to_e_squared_of_its_height() {
        let (h, e, r) = (1.3, 0.8, 0.02);
        let fall = (2.0 * h / G).sqrt();
        let (mut when, mut rise) = (fall, 1.0);
        for bounces in 1..=12u64 {
            rise *= e;
            let top = when + fall * rise;
            let mut system = HardSpheres::new(
                "drop",
                &[ball(0.1, r, DVec3::new(0.0, 0.0, h + r))],
                down(),
                Surface::frictionless_elastic(),
            )
            .with_wall(floor(e, 0.0));
            run(&mut system, top, 1);
            assert_eq!(system.hits(), bounces);
            let height = position(&system, 0).z - r;
            assert!(
                (height / (rise * rise * h) - 1.0).abs() < 1e-12,
                "bounce {bounces}: {height} against {}",
                rise * rise * h
            );
            assert!(velocity(&system, 0).z.abs() < 1e-13);
            when += 2.0 * fall * rise;
        }
    }

    /// The step is only how often the caller looks: one of a second is a thousand of a
    /// millisecond, to the rounding of a thousand additions to a position of a metre, `2e-13`,
    /// and what the few hits multiply it by.
    #[test]
    fn the_step_does_not_enter_the_answer() {
        let make = || {
            HardSpheres::new(
                "tray",
                &[
                    moving(
                        0.2,
                        0.05,
                        DVec3::new(0.2, 0.1, 0.5),
                        DVec3::new(1.0, 0.4, 0.0),
                    ),
                    moving(
                        0.1,
                        0.03,
                        DVec3::new(0.7, 0.3, 0.9),
                        DVec3::new(-1.5, 0.0, 0.3),
                    ),
                ],
                down(),
                Surface::new(0.9, 0.2),
            )
            .with_wall(floor(0.9, 0.3))
            .with_wall(plane(DVec3::X, 0.0, Surface::new(0.9, 0.3)))
            .with_wall(plane(-DVec3::X, -1.0, Surface::new(0.9, 0.3)))
        };
        let (mut once, mut often) = (make(), make());
        let (a, b) = (run(&mut once, 1.0, 1), run(&mut often, 1.0, 1000));
        assert!(once.hits() >= 4, "only {} hits", once.hits());
        assert_eq!(once.hits(), often.hits());
        for i in 0..2 {
            let apart = (position(&once, i) - position(&often, i)).length();
            assert!(apart < 1e-11, "ball {i}: {apart:e} m apart");
        }
        assert!((a - b).abs() < 1e-11 * a, "{a} J against {b} J");
    }

    /// As many out as went in, at the speed they went in with, however many hang there.
    #[test]
    fn a_cradle_lets_out_as_many_as_went_in() {
        let (r, v) = (0.01, 1.7);
        for thrown in 1..=4usize {
            let balls: Vec<Sphere> = (0..5)
                .map(|i| {
                    let x = 2.0 * r * i as f64;
                    if i < thrown {
                        moving(0.05, r, DVec3::new(x - 0.03, 0.0, 0.0), DVec3::X * v)
                    } else {
                        ball(0.05, r, DVec3::new(x, 0.0, 0.0))
                    }
                })
                .collect();
            let mut cradle = HardSpheres::new(
                "cradle",
                &balls,
                AccelerationVec::ZERO,
                Surface::frictionless_elastic(),
            );
            let heat = run(&mut cradle, 0.1, 1);
            assert_eq!(heat, 0.0, "an elastic cradle heats nothing");
            // Every ball that arrives crosses every ball that waits.
            assert_eq!(cradle.hits() as usize, thrown * (5 - thrown));
            for i in 0..5 {
                let expected = if i >= 5 - thrown { v } else { 0.0 };
                let got = velocity(&cradle, i);
                assert!(
                    (got - DVec3::X * expected).length() < 1e-14,
                    "{thrown} in: ball {i} has {got}"
                );
            }
        }
    }

    /// **Counting `pi`.** A heavy ball drives a light one against a wall, everything elastic. In
    /// the velocities scaled by the roots of the masses the state is a point on a circle and two
    /// hits turn it by `2 atan(sqrt(m/M))`, so the hits are as many as there are multiples of
    /// `atan(sqrt(m/M))` short of `pi`: with `M = 100^k m`, the first digits of `pi`. A hit missed, or one
    /// invented, is a wrong digit.
    #[test]
    fn a_heavy_ball_and_a_wall_count_the_digits_of_pi() {
        let r = 0.01;
        for (ratio, expected) in [(1.0, 3), (1e2, 31), (1e4, 314), (1e6, 3141), (1e8, 31415)] {
            let mut system = HardSpheres::new(
                "pi",
                &[
                    ball(1.0, r, DVec3::new(1.0, 0.0, 0.0)),
                    moving(ratio, r, DVec3::new(2.0, 0.0, 0.0), -DVec3::X),
                ],
                AccelerationVec::ZERO,
                Surface::frictionless_elastic(),
            )
            .with_wall(plane(DVec3::X, 0.0, Surface::frictionless_elastic()));
            run(&mut system, 100.0, 1);
            assert_eq!(system.hits(), expected, "mass ratio {ratio}");
            // They have parted for good: both leave the wall and the light one is not faster.
            let (light, heavy) = (velocity(&system, 0).x, velocity(&system, 1).x);
            assert!(light >= 0.0 && heavy >= light, "{light} and {heavy}");
        }
    }

    /// A glancing blow between equal balls, one of them still: contact comes at
    /// `(L - sqrt(4r^2 - b^2)) / v`, the struck ball leaves along the line of centres with
    /// `v cos(phi)`, `sin(phi) = b / 2r`, and the other leaves at right angles to it.
    #[test]
    fn a_glancing_blow_parts_equal_balls_at_a_right_angle() {
        let (r, v, reach) = (0.03f64, 2.5, 0.4);
        for part in [0.0, 0.3, 0.8, 0.999] {
            let b = 2.0 * r * part;
            let across = (4.0 * r * r - b * b).sqrt();
            let touch = (reach - across) / v;
            let make = || {
                HardSpheres::new(
                    "cue",
                    &[
                        moving(0.17, r, DVec3::ZERO, DVec3::X * v),
                        ball(0.17, r, DVec3::new(reach, b, 0.0)),
                    ],
                    AccelerationVec::ZERO,
                    Surface::frictionless_elastic(),
                )
            };
            // Not a moment before, and by a moment after.
            let mut early = make();
            run(&mut early, touch * (1.0 - 1e-9), 1);
            assert_eq!(early.hits(), 0, "b = {b}");
            let mut late = make();
            run(&mut late, touch * (1.0 + 1e-9), 1);
            assert_eq!(late.hits(), 1, "b = {b}");

            let line = DVec3::new(across, b, 0.0) / (2.0 * r);
            let struck = line * (v * line.x);
            assert!((velocity(&late, 1) - struck).length() < 1e-12);
            assert!((velocity(&late, 0) - (DVec3::X * v - struck)).length() < 1e-12);
            assert!(velocity(&late, 0).dot(velocity(&late, 1)).abs() < 1e-12);
        }
        // Past the edge, a miss.
        let mut miss = HardSpheres::new(
            "miss",
            &[
                moving(0.17, r, DVec3::ZERO, DVec3::X * v),
                ball(0.17, r, DVec3::new(reach, 2.0 * r * (1.0 + 1e-12), 0.0)),
            ],
            AccelerationVec::ZERO,
            Surface::frictionless_elastic(),
        );
        run(&mut miss, 1.0, 1);
        assert_eq!(miss.hits(), 0);
    }

    /// A light ball on a heavy one, dropped together: the heavy one turns at the floor and the
    /// light one goes up at `v (3M - m) / (M + m)`.
    #[test]
    fn a_light_ball_leaves_a_heavy_one_faster_than_it_came() {
        let (big, small, h) = (0.6, 0.06, 1.0);
        let (rb, rs) = (0.12, 0.03);
        let mut system = HardSpheres::new(
            "stack",
            &[
                ball(big, rb, DVec3::new(0.0, 0.0, h + rb)),
                ball(small, rs, DVec3::new(0.0, 0.0, h + 2.0 * rb + rs)),
            ],
            down(),
            Surface::frictionless_elastic(),
        )
        .with_wall(floor(1.0, 0.0));
        let fall = (2.0 * h / G).sqrt();
        let after = 1e-6;
        run(&mut system, fall + after, 1);
        assert_eq!(system.hits(), 2);
        let v = G * fall;
        let up = v * (3.0 * big - small) / (big + small) - G * after;
        let got = velocity(&system, 1).z;
        assert!((got / up - 1.0).abs() < 1e-12, "{got} against {up}");
    }

    /// Sixteen balls of three sizes, one of them fast, rubbing and losing energy: the momentum and
    /// the angular momentum are what they were, and what energy is gone is the heat.
    #[test]
    fn a_break_keeps_both_momenta_and_accounts_for_the_energy() {
        let mut system = rack(Surface::new(0.9, 0.2));
        let totals = |s: &HardSpheres| {
            let mut p = DVec3::ZERO;
            let mut l = DVec3::ZERO;
            for b in &s.now.balls {
                p += b.momentum().to_si();
                l += b.angular_momentum_about(LengthVec::ZERO);
            }
            (p, l, s.mechanical_energy().to_si())
        };
        let (p0, l0, e0) = totals(&system);
        let heat = run(&mut system, 0.5, 1);
        let (p1, l1, e1) = totals(&system);
        assert!(system.hits() > 15, "only {} hits", system.hits());
        assert!((p1 - p0).length() < 1e-14 * p0.length());
        // Against the largest a ball could hold rather than the total: positions reach metres.
        assert!((l1 - l0).length() < 1e-13 * p0.length(), "{l0} to {l1}");
        assert!(heat > 0.05 * e0, "{heat} J of {e0} J");
        assert!((e0 - e1 - heat).abs() < 1e-13 * e0);
        assert_eq!(heat, system.dissipated_energy().to_si());
        assert!(
            system.now.balls.iter().any(|b| b.spin.length() > 1.0),
            "nothing was turned"
        );
        for (i, a) in system.now.balls.iter().enumerate() {
            for b in &system.now.balls[i + 1..] {
                assert!(gap_between(a, b).0 > -1e-14, "two balls overlap");
            }
        }
    }

    fn rack(surface: Surface) -> HardSpheres {
        let r = 0.0285;
        let mut balls = vec![moving(
            0.17,
            r,
            DVec3::new(-0.5, 0.004, 0.0),
            DVec3::new(6.0, 0.0, 0.1),
        )
        .with_spin(DVec3::new(0.0, 40.0, 9.0))];
        for row in 0..5 {
            for place in 0..=row {
                let size = r * [1.0, 0.97, 0.94][(row + place) % 3];
                balls.push(ball(
                    0.17,
                    size,
                    DVec3::new(
                        2.001 * r * row as f64 * 0.75f64.sqrt(),
                        2.001 * r * (place as f64 - 0.5 * row as f64),
                        0.0,
                    ),
                ));
            }
        }
        HardSpheres::new("rack", &balls, AccelerationVec::ZERO, surface)
    }

    /// `+ - * /` and `sqrt` are the same on every platform, so a run is, and this is the run.
    #[test]
    fn a_break_is_the_same_bits_everywhere() {
        let mut system = rack(Surface::new(0.9, 0.2));
        run(&mut system, 0.5, 1);
        let mut digest = 0xcbf2_9ce4_8422_2325u64;
        for b in &system.now.balls {
            for part in [b.position.to_si(), b.velocity.to_si(), b.spin] {
                for x in part.to_array() {
                    digest = (digest ^ x.to_bits()).wrapping_mul(0x0000_0100_0000_01b3);
                }
            }
        }
        assert_eq!(system.hits(), 25);
        assert_eq!(digest, 0x1ac9_562b_5207_5975, "{digest:#018x}");
    }

    /// A ball bouncing for ever holds the floor down with its weight: over whole bounces the
    /// impulse the floor takes is `m g t`, downwards. And one between two walls, with no gravity,
    /// pushes each with `m v^2 / L`.
    #[test]
    fn a_wall_is_pushed_by_the_weight_it_carries() {
        let (m, r, h) = (0.3, 0.04, 0.7);
        let period = 2.0 * (2.0 * h / G).sqrt();
        let mut system = HardSpheres::new(
            "juggled",
            &[ball(m, r, DVec3::new(0.0, 0.0, h + r))],
            down(),
            Surface::frictionless_elastic(),
        )
        .with_wall(floor(1.0, 0.0));
        run(&mut system, 50.0 * period, 7);
        assert_eq!(system.hits(), 50);
        let force = system.impulse_on_wall(0) / (50.0 * period);
        assert!((force + DVec3::Z * m * G).length() < 1e-12, "{force}");

        let (v, room) = (3.0, 0.5);
        let mut gas = HardSpheres::new(
            "gas",
            &[moving(m, r, DVec3::X * (0.5 * room + r), DVec3::X * v)],
            AccelerationVec::ZERO,
            Surface::frictionless_elastic(),
        )
        .with_wall(plane(DVec3::X, 0.0, Surface::frictionless_elastic()))
        .with_wall(plane(
            -DVec3::X,
            -(room + 2.0 * r),
            Surface::frictionless_elastic(),
        ));
        let time = 40.0 * 2.0 * room / v;
        run(&mut gas, time, 3);
        let expected = m * v * v / room;
        for (w, sign) in [(0, -1.0), (1, 1.0)] {
            let force = gas.impulse_on_wall(w) / time;
            assert!(
                (force - DVec3::X * sign * expected).length() < 1e-11,
                "{force}"
            );
        }
    }

    /// Two hits at one instant that share a ball: the lower index goes first, and a pair before a
    /// wall. Rigid bodies do not say which, so the rule is the module's and these are the outcomes
    /// it gives, each worked by hand and each different the other way round.
    #[test]
    fn hits_at_one_instant_are_taken_in_the_order_stated() {
        // A cue ball between two, a mirror image about its path. The first struck takes all of
        // `v cos(phi)` along its own line; what is left strikes the second.
        let (r, v, b) = (0.03f64, 2.0, 0.04);
        let across = (4.0 * r * r - b * b).sqrt();
        let mut split = HardSpheres::new(
            "split",
            &[
                moving(0.17, r, DVec3::ZERO, DVec3::X * v),
                ball(0.17, r, DVec3::new(0.3, b, 0.0)),
                ball(0.17, r, DVec3::new(0.3, -b, 0.0)),
            ],
            AccelerationVec::ZERO,
            Surface::frictionless_elastic(),
        );
        run(&mut split, 0.2, 1);
        let lines = [b, -b].map(|y| DVec3::new(across, y, 0.0) / (2.0 * r));
        let first = lines[0] * (v * lines[0].x);
        let second = lines[1] * (DVec3::X * v - first).dot(lines[1]);
        assert!((velocity(&split, 1) - first).length() < 1e-12);
        assert!((velocity(&split, 2) - second).length() < 1e-12);
        assert!((first.length() / second.length() - 9.0 / 8.0).abs() < 1e-12);

        // A ball of twice the mass catches another at the instant that one reaches the floor;
        // every number is a power of two, so the instant is one second exactly for both. The pair
        // first sends the heavy one up at 56/27 m/s, and the floor first at 2.
        let mut caught = HardSpheres::new(
            "caught",
            &[
                moving(1.0, 0.25, DVec3::Z * 1.25, -DVec3::Z),
                moving(2.0, 0.25, DVec3::Z * 2.75, DVec3::Z * -2.0),
            ],
            AccelerationVec::ZERO,
            Surface::frictionless_elastic(),
        )
        .with_wall(floor(1.0, 0.0));
        run(&mut caught, 2.0, 1);
        assert_eq!(caught.hits(), 5);
        assert!((velocity(&caught, 1).z - 56.0 / 27.0).abs() < 1e-14);
        assert!((velocity(&caught, 0).z - 17.0 / 27.0).abs() < 1e-14);
    }

    /// Forty-eight balls in a closed box, falling and hitting everything, all elastic: looked at a
    /// hundred times a second for two seconds, none has left the box or entered another, and the
    /// energy is the energy. A hit found late, or for the wrong pair, is an overlap.
    #[test]
    fn a_box_of_balls_keeps_them_apart_and_inside() {
        let (r, side) = (0.05, 1.0);
        let elastic = Surface::frictionless_elastic();
        let mut balls = Vec::new();
        for i in 0..48usize {
            let at = |k: usize| 0.125 + 0.25 * k as f64;
            let speed = |k: usize| ((k * 29) % 17) as f64 / 4.0 - 2.0;
            balls.push(moving(
                0.1 + 0.01 * (i % 7) as f64,
                r * (0.7 + 0.1 * (i % 4) as f64),
                DVec3::new(at(i % 4), at(i / 4 % 4), at(i / 16)),
                DVec3::new(speed(i), speed(i + 5), speed(i + 11)),
            ));
        }
        let mut system = HardSpheres::new("box", &balls, down(), elastic);
        for axis in [DVec3::X, DVec3::Y, DVec3::Z] {
            system = system
                .with_wall(plane(axis, 0.0, elastic))
                .with_wall(plane(-axis, -side, elastic));
        }
        let before = system.mechanical_energy().to_si();
        for _ in 0..200 {
            run(&mut system, 0.01, 1);
            for (i, a) in system.now.balls.iter().enumerate() {
                for wall in &system.walls {
                    let gap = gap_to(a, &wall.plane).0;
                    assert!(gap > -1e-13, "ball {i} is {gap:e} m through a wall");
                }
                for b in &system.now.balls[i + 1..] {
                    let gap = gap_between(a, b).0;
                    assert!(gap > -1e-13, "ball {i} is {gap:e} m into another");
                }
            }
        }
        assert!(system.hits() > 500, "only {} hits", system.hits());
        let after = system.mechanical_energy().to_si();
        assert!((after / before - 1.0).abs() < 1e-12, "{before} to {after}");
        assert_eq!(system.dissipated_energy().to_si(), 0.0);
    }

    /// Thrown away from a ceiling it can and cannot reach: gravity takes the second back first.
    #[test]
    fn a_ceiling_is_hit_only_by_a_ball_that_gets_there() {
        let (r, up) = (0.02, 1.0);
        let reach = (2.0 * G * up).sqrt();
        for (speed, hits) in [(reach * 1.001, 1), (reach * 0.999, 0)] {
            let mut system = HardSpheres::new(
                "ceiling",
                &[moving(0.1, r, DVec3::ZERO, DVec3::Z * speed)],
                down(),
                Surface::frictionless_elastic(),
            )
            .with_wall(plane(-DVec3::Z, -(up + r), Surface::frictionless_elastic()));
            run(&mut system, 1.5 * reach / G, 1);
            assert_eq!(system.hits(), hits);
            assert!(position(&system, 0).z < up);
        }
    }

    /// A kilometre a second in one step of a second, at a wall and at a ball.
    #[test]
    fn nothing_is_too_fast_to_be_stopped() {
        let r = 0.001;
        let mut system = HardSpheres::new(
            "shot",
            &[
                moving(0.01, r, DVec3::ZERO, DVec3::X * 1000.0),
                ball(0.01, r, DVec3::X * 300.0),
            ],
            AccelerationVec::ZERO,
            Surface::frictionless_elastic(),
        )
        .with_wall(plane(-DVec3::X, -500.0, Surface::frictionless_elastic()));
        run(&mut system, 1.0, 1);
        // Out to the ball, which goes on to the wall and back, and hands it over again.
        assert_eq!(system.hits(), 3);
        assert!((velocity(&system, 0).x + 1000.0).abs() < 1e-9);
        assert!((position(&system, 1).x - (300.0)).abs() < 1.0);
    }

    /// Hits that lose energy among balls that touch are many and still finite: the row ends with
    /// nothing closing, its momentum kept, and marches on.
    #[test]
    fn a_dead_row_settles_instead_of_hitting_for_ever() {
        for e in [0.0, 0.5, 0.9] {
            let mut balls = vec![moving(0.1, 0.01, DVec3::X * -0.05, DVec3::X * 2.0)];
            balls.extend((0..5).map(|i| ball(0.1, 0.01, DVec3::X * (0.02 * i as f64))));
            let mut row =
                HardSpheres::new("row", &balls, AccelerationVec::ZERO, Surface::new(e, 0.0));
            run(&mut row, 1.0, 10);
            let total: f64 = (0..6).map(|i| velocity(&row, i).x).sum();
            assert!((total - 2.0).abs() < 1e-13, "e = {e}: {total}");
            for i in 0..5 {
                let closing = velocity(&row, i).x - velocity(&row, i + 1).x;
                assert!(closing < 1e-13, "e = {e}: {i} still closing at {closing:e}");
            }
            if e == 0.0 {
                // All six go on together at a sixth of the speed.
                for i in 0..6 {
                    assert!((velocity(&row, i).x - 1.0 / 3.0).abs() < 1e-12);
                }
            }
        }
    }

    /// A light ball caught between two heavy ones closes the gap between their speeds a little at
    /// a time: a hit at a closing speed `u` moves a ball five hundred times heavier by `u / 500`,
    /// and near the end that is less than an ulp of what the heavy one is doing. Dropped, the
    /// three go on hitting for ever at one instant and change nothing.
    #[test]
    fn a_light_ball_squeezed_between_heavy_ones_settles() {
        for (ratio, e) in [
            (200.0, 0.0),
            (300.0, 0.0),
            (500.0, 0.0),
            (1000.0, 0.0),
            (500.0, 0.5),
            (1000.0, 0.5),
        ] {
            for gap in [0.0, 0.05] {
                let mut system = HardSpheres::new(
                    "vice",
                    &[
                        moving(ratio, 0.1, DVec3::ZERO, DVec3::X),
                        ball(1.0, 0.1, DVec3::X * (0.2 + gap)),
                        ball(ratio, 0.1, DVec3::X * (0.4 + 2.0 * gap)),
                    ],
                    AccelerationVec::ZERO,
                    Surface::new(e, 0.0),
                );
                let mut bus = Exchange::new();
                if let Err(why) = system.step(Time::ZERO, Time::s(1.0), &mut bus) {
                    panic!("ratio {ratio}, e = {e}, gap {gap}: {why}");
                }
                let p: f64 = (0..3).map(|i| system.ball(i).momentum().to_si().x).sum();
                assert!((p / ratio - 1.0).abs() < 1e-13, "momentum {p}");
                if e == 0.0 {
                    let together = ratio / (2.0 * ratio + 1.0);
                    for i in 0..3 {
                        let v = velocity(&system, i).x;
                        assert!((v - together).abs() < 1e-12, "ball {i} has {v}");
                    }
                }
            }
        }
    }

    /// Gravity along a tilted wall has a component into it of a few `1e-16`, which is the
    /// rounding of the wall's own normal. A ball touching such a wall falls past it.
    #[test]
    fn a_wall_gravity_runs_along_holds_nothing_up() {
        for degrees in 0..360 {
            let (sin, cos) = f64::from(degrees).to_radians().sin_cos();
            let normal = DVec3::new(cos, sin, 0.0);
            let g = DVec3::new(sin, -cos, 0.0) * G;
            let mut system = HardSpheres::new(
                "past",
                &[
                    ball(0.1, 0.1, normal * 0.1),
                    moving(0.1, 0.1, normal * 0.6 + DVec3::Z, normal * -1.0),
                ],
                AccelerationVec::from_si(g),
                Surface::frictionless_elastic(),
            )
            .with_wall(plane(normal, 0.0, Surface::new(0.0, 0.0)));
            let mut bus = Exchange::new();
            if let Err(why) = system.step(Time::ZERO, Time::s(1.0), &mut bus) {
                panic!("at {degrees} degrees: {why}");
            }
            // Both fall freely; the second lost what it had into the wall and nothing else.
            for i in 0..2 {
                assert!((velocity(&system, i) - g).length() < 1e-12, "{degrees}");
            }
            assert_eq!(system.hits(), 1, "at {degrees} degrees");
        }
    }

    /// A ball that comes to rest needs a contact that lasts. It is refused by name, whichever way
    /// it got there, and the refused step leaves everything where it was.
    #[test]
    fn coming_to_rest_is_refused_and_changes_nothing() {
        let onto_floor = |e: f64, z: f64| {
            HardSpheres::new(
                "settling",
                &[
                    // The first is far above and never arrives, so the one named is the second.
                    ball(0.1, 0.02, DVec3::new(1.0, 0.0, 900.0)),
                    ball(0.1, 0.02, DVec3::new(0.0, 0.0, z)),
                ],
                down(),
                Surface::frictionless_elastic(),
            )
            .with_wall(floor(e, 0.0))
        };
        for (mut system, how) in [
            (onto_floor(0.5, 0.52), "bounced out"),
            (onto_floor(0.9, 0.52), "bounced out slowly"),
            (onto_floor(0.0, 0.52), "dropped dead"),
            (onto_floor(0.5, 0.02), "laid there"),
        ] {
            assert!(system.refusal().is_none(), "{how}: nothing given is wrong");
            let was = system.now.balls.clone();
            let mut bus = Exchange::new();
            let why = system
                .step(Time::ZERO, Time::s(10.0), &mut bus)
                .expect_err(how)
                .to_string();
            assert!(why.contains("ball 1 is at rest on wall 0"), "{how}: {why}");
            assert_eq!(system.now.balls, was, "{how}");
            assert_eq!(system.hits(), 0, "{how}");
            assert_eq!(bus.total_published(HEAT), 0.0, "{how}");
        }
        // Up to the instant it stops it is still bouncing: T (1 + 2 e / (1 - e)).
        let stops = (2.0 * 0.5 / G).sqrt() * 3.0;
        let mut nearly = onto_floor(0.5, 0.52);
        run(&mut nearly, stops * 0.999, 1);
        assert!(nearly.hits() > 8, "{}", nearly.hits());
    }

    /// Every input that means nothing is refused, by name and with the number, before anything
    /// moves. The bad one is never the first of its kind.
    #[test]
    fn impossible_inputs_are_refused_by_name() {
        let good = || {
            vec![
                ball(0.1, 0.02, DVec3::ZERO),
                ball(0.1, 0.02, DVec3::X),
                ball(0.1, 0.02, DVec3::X * 2.0),
            ]
        };
        let elastic = Surface::frictionless_elastic();
        let build = |balls: Vec<Sphere>, g: DVec3, s: Surface, wall: Wall| {
            HardSpheres::new("bad", &balls, AccelerationVec::from_si(g), s)
                .with_wall(plane(DVec3::Z, -1.0, elastic))
                .with_wall(wall)
        };
        let fine = plane(-DVec3::Z, -1.0, elastic);
        assert!(build(good(), DVec3::ZERO, elastic, fine)
            .refusal()
            .is_none());

        let bent = |f: &dyn Fn(&mut Sphere)| {
            let mut balls = good();
            f(&mut balls[1]);
            build(balls, DVec3::ZERO, elastic, fine)
        };
        let walled = |w: Wall| build(good(), DVec3::ZERO, elastic, w);
        let nan = f64::NAN;
        let raw = |restitution: f64, friction: f64| Surface {
            restitution,
            friction,
        };
        let cases = [
            (bent(&|b| b.mass = Mass::ZERO), "the mass of ball 1"),
            (bent(&|b| b.mass = Mass::kg(nan)), "the mass of ball 1"),
            (
                bent(&|b| b.mass = Mass::kg(f64::INFINITY)),
                "the mass of ball 1",
            ),
            (
                bent(&|b| b.radius = Length::m(-0.1)),
                "the radius of ball 1",
            ),
            (
                bent(&|b| b.inertia = 0.0),
                "the moment of inertia of ball 1",
            ),
            (
                bent(&|b| b.position = LengthVec::m(0.0, nan, 0.0)),
                "the position of ball 1",
            ),
            (
                bent(&|b| b.velocity = VelocityVec::m_per_s(0.0, 0.0, nan)),
                "the velocity of ball 1",
            ),
            (bent(&|b| b.spin.x = f64::INFINITY), "the spin of ball 1"),
            (
                bent(&|b| b.position = LengthVec::m(1.961, 0.0, 0.0)),
                "balls 1 and 2 start overlapping",
            ),
            (
                bent(&|b| b.position = LengthVec::m(1.0, 0.0, 0.99)),
                "ball 1 starts inside wall 1",
            ),
            (
                build(good(), DVec3::Z * nan, elastic, fine),
                "gravity is not finite",
            ),
            (
                build(good(), DVec3::ZERO, raw(1.1, 0.0), fine),
                "the restitution between the balls",
            ),
            (
                build(good(), DVec3::ZERO, raw(1.0, nan), fine),
                "the friction between the balls",
            ),
            (
                walled(plane(DVec3::Z * 2.0, -9.0, elastic)),
                "the normal of wall 1",
            ),
            // Near enough to one to look right, and an elastic wall would still make energy.
            (
                walled(plane(DVec3::Z * 1.00009, -9.0, elastic)),
                "the normal of wall 1",
            ),
            (
                walled(plane(DVec3::new(0.6, 0.8001, 0.0), -9.0, elastic)),
                "the normal of wall 1",
            ),
            (
                bent(&|b| b.velocity = VelocityVec::m_per_s(1e80, 0.0, 0.0)),
                "the velocity of ball 1",
            ),
            (
                walled(plane(DVec3::Z, nan, elastic)),
                "the offset of wall 1",
            ),
            (
                walled(plane(-DVec3::Z, -1.0, raw(nan, 0.0))),
                "the restitution of wall 1",
            ),
            (
                walled(plane(-DVec3::Z, -1.0, raw(0.5, -0.1))),
                "the friction of wall 1",
            ),
        ];
        for (mut system, expected) in cases {
            let named = system.refusal().map(|v| v.to_string()).unwrap_or_default();
            assert!(
                named.contains(expected),
                "wanted {expected:?}, got {named:?}"
            );
            let stepped = system
                .step(Time::ZERO, Time::ms(1.0), &mut Exchange::new())
                .expect_err(expected);
            assert_eq!(stepped.to_string(), named);
        }

        for dt in [nan, -1.0, f64::INFINITY] {
            let mut system = build(good(), DVec3::ZERO, elastic, fine);
            let why = system
                .step(Time::ZERO, Time::s(dt), &mut Exchange::new())
                .expect_err("a step of no length");
            assert!(why.to_string().contains("time step"), "{why}");
        }
    }

    /// Under the scheduler, held to its own books, with the heat going to whatever takes it; and
    /// alone in space it answers for its momentum too, against one ball's and not the total.
    #[test]
    fn the_scheduler_holds_it_to_its_books() {
        struct Sink(f64);
        impl Domain for Sink {
            fn name(&self) -> &str {
                "sink"
            }
            fn step(&mut self, _t: Time, _dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
                self.0 += bus.take(HEAT);
                Ok(())
            }
            fn ledger(&self) -> Ledger {
                Ledger::new().with(quantity::ENERGY, self.0)
            }
            fn as_any(&self) -> Option<&dyn std::any::Any> {
                Some(self)
            }
        }
        let mut sim = Simulation::new(Schedule::Staggered)
            .conservation_tolerance(1e-12)
            .with(rack(Surface::new(0.8, 0.3)))
            .with(Sink(0.0));
        let ledger = sim.ledger();
        for axis in [conserved::MOMENTUM_X, conserved::MOMENTUM_Z] {
            assert!(ledger.scale_of(axis).unwrap() > 0.01, "{axis}");
        }
        for _ in 0..50 {
            sim.advance(Time::ms(10.0))
                .unwrap_or_else(|e| panic!("{e}"));
        }
        let rack = sim.domain_as::<HardSpheres>("rack").unwrap();
        let lost = rack.dissipated_energy().to_si();
        assert!(lost > 0.1);
        assert_eq!(sim.domain_as::<Sink>("sink").unwrap().0, lost);

        let walled = HardSpheres::new(
            "walled",
            &[ball(0.1, 0.1, DVec3::Z)],
            AccelerationVec::ZERO,
            Surface::frictionless_elastic(),
        )
        .with_wall(floor(1.0, 0.0));
        assert_eq!(walled.ledger().get(conserved::MOMENTUM_X), None);
    }
}
