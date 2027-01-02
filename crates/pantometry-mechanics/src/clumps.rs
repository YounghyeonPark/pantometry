//! Bodies that are not round: balls held rigidly together, hitting, leaning, tipping and rolling.
//!
//! [`HardSpheres`](crate::HardSpheres) knows when its next hit comes because a ball's centre flies
//! along a parabola. A ball fixed to a body that turns does not, so [`Clumps`] is a domain of its
//! own and **the step enters its physics**: the answer is second order in it, but for a contact
//! that begins, ends or starts to slide within one, which puts a body out by something like
//! `g h^2` each time.
//!
//! A [`Clump`] is any number of balls, overlapping or not. Its mass, its middle and its inertia are
//! theirs added up, and it touches things where they do. One ball alone is a clump too, so round
//! bodies and others can share a run.
//!
//! # In flight
//!
//! A free body keeps its angular momentum, which is what is stored, so it does so to the bit. Over
//! a step it turns about one axis at one rate: the rate its angular momentum gives, averaged
//! between the two ends in the body's own frame. That average is what makes the energy exact as
//! well. What is left to be second order is which way up the body is.
//!
//! # A hit
//!
//! Found inside the step. How fast a gap can close is bounded by how fast it closes now, gravity
//! and the turning, so the search goes only as far as it cannot have closed, and nothing passes
//! through a wall between two looks.
//!
//! Off the middle, friction and the bounce are not separate. Newton's rule, that the two part at
//! the restitution times the speed they met at, can then hand back more energy than there was. The
//! impulse here is Newton's where that loses at least what the same hit loses without friction,
//! and is otherwise moved, as little as that takes, towards one that always does: `1 + e` times
//! the impulse that only stops them. Both part the two at `e` times the speed. For a ball the
//! first is never moved, and the hit is [`resolve`](crate::resolve)'s.
//!
//! A body that lands flat meets the floor in several places at once, and those are one hit: the
//! impulses are found together, by the same rule taken over all of them, so a block dropped flat comes
//! up flat. That is for the places where the same two touch. A row of balls each against the next
//! passes a blow along it one pair at a time, unless their contacts give.
//!
//! # A hit that takes time
//!
//! Real surfaces give a little, so a hit lasts, and an end that comes down a little after the first
//! still shares it. [`Clumps::with_contact_stiffness`] says how much they push back for that, and a
//! hit is then followed from its first touch until nothing presses: a spring going in, and a
//! stiffer one coming out, which gives back the square of the restitution of the work it took. For
//! a ball, or for one place without friction, that is parting at the restitution times the speed it
//! met at. Off the middle and rubbing it is not, and there the two ways to take a hit differ: this
//! one keeps to the work and the other to the speed. How much a second place shares goes by its
//! height over `v sqrt(m / k)`, the depth the first sinks to, with `m` what the body weighs to a
//! push there. Only hits are followed. What lies, leans, slides or rolls does so as it did.
//!
//! A hit goes on through whatever it comes to press on. A ball that lands on two at once pushes both
//! and comes straight up, and one that lands on a ball on the floor has the floor under it. Without
//! a stiffness those are hits one after another, and which body was written first says which way the
//! ball goes. Three alike in a row and touching do not send off only the last, as they do then: at
//! 1 m/s, with nothing lost, they go at -0.13, 0.15 and 0.98. Hits that share no body are apart.
//!
//! Round ones stiffen as they sink, since they touch over more. [`Clumps::with_contact_modulus`] has
//! them push back as Hertz has it, with `4/3 E sqrt(R) d^(3/2)` at a depth `d`, so a harder hit is a
//! shorter one, by the fifth root of the speed. Coming out they push with `1/e^3` of that times
//! what is left of the depth, which is again `e^2` of the work. One so slow that it goes less than a
//! millionth of a radius in a contact step would last too long, and is taken on a stiff spring. The
//! three in a row go at -0.071, 0.076 and 0.995 then, whatever they are all made of and however fast
//! they met, if not so slow as that.
//!
//! [`Clump::with_elasticity`] and [`Wall::with_elasticity`] say what each is made of instead, and a
//! contact's modulus is then of the two that touch. In such a row it does matter: with a last one far
//! softer than the others the blow is through the first two before it feels the third, and only that
//! one goes, and with a first one far softer it strikes the other two as one body, and goes back at a
//! third of its speed. So slow that they creep, they go as on springs whatever they are made of. A
//! hit is followed in parts as short as the hardest contact in it needs, so one of steel on steel and
//! on rubber takes tens of times the parts.
//!
//! Metal that is hit hard dents. [`Elasticity::with_yield_strength`] says what it yields at, and a round
//! contact that presses at 1.6 times that in its middle presses no harder anywhere: past there the force
//! grows by as much for each metre as for the last, and coming out it is a flatter one that gives back
//! less. So the faster two meet the smaller the part of it they part at, by the fourth root of the
//! speed far past where it begins. The restitution is then what is lost besides, and the two are multiplied.
//!
//! A hit is followed in four hundred parts of a swing or more. Without friction that is within a
//! ten-thousandth of the speed they met at, or two where it dents; with it, or with nothing given
//! back, a thousandth.
//!
//! # What it does not do
//!
//! - A flat face is as flat as the balls it is made of, and an edge as sharp.
//! - Two ends of a rod land together only if they are both there: within a hundredth of `g h^2`,
//!   which at a millisecond is a tenth of a micron, and less in what a hit leaves of a step. Further
//!   apart one lands first and spins the rod onto the other, unless the contacts give.
//! - Contacts that give have one stiffness or one modulus for all of them, or go by what each body
//!   and wall is made of, which is one thing all through. What is lost goes by the restitution and
//!   not by how fast they met or what they are made of, but for a dent.
//! - A dent is there for the one hit, and the next finds the metal round and new. It does not harden,
//!   nor is it stronger for being struck fast, and a deep dent is held by more than 1.6 times what it
//!   yields at, so less is lost there than this has it. The 1.6 is for a Poisson's ratio of 0.3: at 0.4 a
//!   dent begins at 1.2 times the speed it does here, and at 0.22 at 0.9. What creeps does not dent. With a
//!   restitution of 1 what is too slow to dent anything loses nothing, and bounces for ever unless it is
//!   so slow that it has landed.
//! - While a hit lasts the bodies stay where they are, gravity does
//!   nothing in it, and a restitution under a hundredth is none. One that is still pressing harder
//!   than a landing when the contact step is out, or that sinks, turns a body or takes two round
//!   each other too far for that, is refused. The more bodies pass a hit on, the longer it lasts, so
//!   a heap needs stiffer contacts than a ball does.
//! - How fast a body, or anything in a hit with it, was going before the fastest of its hits is kept,
//!   and from then on it hits nothing slower than a `1e-13` of that: it is taken as touching, since as
//!   much can be left of a stop by rounding. That is the speed it has, and not the one it closes at.
//! - Where friction jams a heap, one hit in fifty in several places does not settle as one, and is
//!   taken a place at a time.
//! - Two bodies that meet a third at one instant are taken one after the other, and which is first
//!   changes where they go, unless the contacts give.
//! - A body standing on four feet or more presses on the floor with its weight, but how that is
//!   shared among the feet is not decided by rigid bodies, and one of the many answers is taken.
//! - A meeting slower than gravity makes in a step, and a thousandth of what the turning does, is
//!   taken as landed, as
//!   [`HardSpheres::with_contact_step`](crate::HardSpheres::with_contact_step) has it, and the
//!   energy such a contact lends is carried in the ledger the same way.
//! - Bodies that have sunk into each other, by a hundred-thousandth of `g h^2` or more, are moved
//!   apart. That turns nothing and pushes nothing, and where the two slide past each other it
//!   changes their angular momentum about their middle by its own small part.
//! - Friction and the resistances to rolling and to spinning are taken apart from each other.

use glam::{DMat3, DQuat, DVec3};
use pantometry_core::conserved::quantity;
use pantometry_core::math::{exp, ln, sin_cos_turns};
use pantometry_core::{Bodies, Domain, Exchange, Kind, Ledger, Reading, Violation};
use pantometry_units::{
    AccelerationVec, Energy, Length, LengthVec, Mass, Pressure, Stiffness, Time, VelocityVec,
};

use crate::collision::{Elasticity, Sphere, Surface};
use crate::lasting::against;
use crate::spheres::{bad_surface, Wall};
use crate::{conserved, HEAT};

/// How many ulps of its own size a sum of a few terms can be out by.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// The part of a speed that is only the rounding of it, and no motion.
const NOISE: f64 = 1e-13;

/// The largest position, velocity or acceleration taken, in SI units.
const LARGEST: f64 = 1e70;

/// How far a body may turn in one stretch, rad, before what it carries out at its rim counts too.
const TURN: f64 = 0.1;

/// The part of the smallest radius gravity may move a body by in a step.
const PASSES: f64 = 0.1;

/// The gap a contact may keep, and the one a closing half still takes as closed, as parts of how
/// far a body falls in the stretch.
const KEEP: f64 = 1e-5;
const NEAR: f64 = 1e-2;

/// The corrections to the speeds at which a solve is done, and at which it will do once it has
/// gone on for long, as parts of the speed gravity gives in the stretch.
const FINE: f64 = 1e-10;
const ENOUGH: f64 = 1e-3;

/// The corrections at which a hit in several places will do once it has gone on for long, as a part
/// of the speed they met at. Places close together, or wedged by friction, creep to their answer.
const STRUCK: f64 = 1e-6;

/// Parts of the period of a contact that gives which a hit is followed in, going in and coming out,
/// the most parts one hit may take, and the restitution below which nothing is given back. A hit
/// takes a few hundred parts to a few thousand, or a few tens of thousands at the least restitution or
/// where one contact in it is ten thousand times softer than another.
const FOLLOWED: f64 = 400.0;
const RETURNS: f64 = 40.0;
const FOLLOWS: usize = 1_000_000;
const DEAD: f64 = 1e-2;

/// Times round the places in one part of a hit. What a sliding still has after them the next part
/// goes on with: a thousand times round moves a hit on four feet by some hundred-thousandths. Not so
/// where nothing is given back, since how hard each presses is found the same way.
const RUBS: usize = 8;

/// How much sooner than it could be there a place is looked at, for what following in parts is out by.
const SURELY: f64 = 1.001;

/// The part of a radius a contact may sink by, past which where the bodies are is no longer where
/// they were when they met.
const DEEP: f64 = 0.1;

/// The most of itself a hit that loses nothing is made larger or smaller by, to lose nothing.
const MENDS: f64 = 0.5;

/// How hard the middle of a round contact presses when the metal under it begins to yield, over the
/// stress it yields at when pulled. By von Mises it is 1.61 for a Poisson's ratio of 0.3, and it is
/// taken as this for all, though it is 1.52 at 0.22 and 1.74 at 0.4.
const YIELDS: f64 = 1.6;

/// The part of a radius that bodies which meet on round contacts go in a contact step, below which
/// they creep, and how many times over such a hit would fit into the step. The slower the longer on
/// those, and what a stop leaves of a speed would be there for longer than anything.
const CREEPS: f64 = 1e-6;
const SHORT: f64 = 100.0;

/// The part of what turning does to the speed of a contact in a stretch that is no hit.
const SPUN: f64 = 1e-3;

/// Times round the contacts in all, and before less than the finest answer will do.
const SWEEPS: usize = 20_000;
const PATIENCE: usize = 200;

/// Times the end of a stretch is looked at again once the impulses that lead to it have changed.
const LOOKS: usize = 40;

/// The least part of a stretch worth flying before a hit.
const SLIVER: f64 = 1e-6;

/// Hits one step may hold, for each body.
const HITS_PER_BODY: usize = 100_000;

/// Times sunken contacts are moved apart, and the part of a radius that may be left.
const SHIFTS: usize = 1_000;
const SUNK: f64 = 1e-2;

/// Balls held rigidly together, and how the whole is moving.
///
/// ```
/// use pantometry_mechanics::{Clump, Sphere};
/// use pantometry_units::{Length, LengthVec, Mass};
///
/// // A dumb-bell of two 1 kg balls, 100 mm from middle to middle.
/// let ball = |x: f64| Sphere::solid(Mass::kg(1.0), Length::mm(20.0), LengthVec::m(x, 0.0, 0.0));
/// let bell = Clump::new(&[ball(0.0), ball(0.1)]);
/// assert_eq!(bell.mass().to_si(), 2.0);
/// assert_eq!(bell.position().to_si().x, 0.05);
/// // Along the bar it is the two balls' own; across it each is 50 mm from the middle too.
/// let own = 2.0 * 0.4 * 0.02 * 0.02;
/// assert!((bell.inertia().x_axis.x - own).abs() < 1e-15);
/// assert!((bell.inertia().y_axis.y - (own + 2.0 * 0.05 * 0.05)).abs() < 1e-15);
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Clump {
    /// As they were given.
    given: Vec<Sphere>,
    /// Each ball's middle from the clump's, in the body's own frame, and its radius, m.
    balls: Vec<(DVec3, f64)>,
    mass: f64,
    /// About the middle, in the body's own frame, kg m^2, and its inverse.
    inertia: DMat3,
    gives: DMat3,
    /// No axis turns more easily than this, 1/(kg m^2).
    eases: f64,
    /// Furthest a ball's middle is from the clump's, and furthest any of it is, m.
    arm: f64,
    reach: f64,
    elasticity: Option<Elasticity>,
    now: Pace,
}

/// Where a body is and how it moves.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Pace {
    at: DVec3,
    velocity: DVec3,
    /// About its middle, in the world's frame, kg m^2/s.
    whirl: DVec3,
    /// From the body's frame to the world's.
    facing: DQuat,
}

impl Clump {
    /// Hold these balls together where they are, at rest.
    ///
    /// The mass of each counts in full where two overlap, so what the whole weighs is what they
    /// were said to. They have to be at rest: how the clump moves is said of the clump, by
    /// [`Clump::with_velocity`] and [`Clump::with_spin`], and one that is not is refused by name
    /// when the clump is used.
    pub fn new(balls: &[Sphere]) -> Clump {
        let mass: f64 = balls.iter().map(|b| b.mass.to_si()).sum();
        let at = balls
            .iter()
            .map(|b| b.position.to_si() * b.mass.to_si())
            .sum::<DVec3>()
            / mass;
        let mut inertia = DMat3::ZERO;
        let mut held = Vec::with_capacity(balls.len());
        for b in balls {
            let d = b.position.to_si() - at;
            let m = b.mass.to_si();
            let across = DMat3::from_cols(d * d.x, d * d.y, d * d.z);
            inertia += DMat3::IDENTITY * (b.inertia + m * d.length_squared()) - across * m;
            held.push((d, b.radius.to_si()));
        }
        let gives = inertia.inverse();
        let size = |c: DVec3| c.length_squared();
        let eases = (size(gives.x_axis) + size(gives.y_axis) + size(gives.z_axis)).sqrt();
        Clump {
            given: balls.to_vec(),
            arm: held.iter().map(|(d, _)| d.length()).fold(0.0, f64::max),
            reach: held.iter().map(|(d, r)| d.length() + r).fold(0.0, f64::max),
            balls: held,
            mass,
            inertia,
            gives,
            eases,
            elasticity: None,
            now: Pace {
                at,
                velocity: DVec3::ZERO,
                whirl: DVec3::ZERO,
                facing: DQuat::IDENTITY,
            },
        }
    }

    /// Set the velocity of its middle.
    pub fn with_velocity(mut self, velocity: VelocityVec) -> Clump {
        self.now.velocity = velocity.to_si();
        self
    }

    /// Set how fast it turns, rad/s about the world's axes.
    pub fn with_spin(mut self, spin: DVec3) -> Clump {
        let own = self.now.facing.conjugate() * spin;
        self.now.whirl = self.now.facing * (self.inertia * own);
        self
    }

    /// Say what it is made of, all through, so that its hits take time and go by it.
    ///
    /// Two that touch then push back as [`Clumps::with_contact_modulus`] has it, by the modulus
    /// [`Elasticity::against`] makes of the two. Every body and every wall has to say, or none of
    /// them; and a [`Clumps`] whose bodies do has no one stiffness or modulus besides. What states a
    /// yield strength too is dented by a hard hit, whether or not the other does.
    ///
    /// ```
    /// use glam::DVec3;
    /// use pantometry_core::{Domain, Exchange};
    /// use pantometry_mechanics::{Clump, Clumps, Elasticity, Sphere, Surface};
    /// use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Pressure, Time};
    /// use pantometry_units::VelocityVec;
    ///
    /// // Three balls alike but for what they are made of, in a row and touching.
    /// let steel = Elasticity::new(Pressure::from_si(206e9), 0.3);
    /// let nylon = Elasticity::new(Pressure::from_si(3e9), 0.4);
    /// let last = |made_of: [Elasticity; 3]| {
    ///     let ball = |i: usize| {
    ///         let at = LengthVec::m(0.02 * i as f64, 0.0, 0.0);
    ///         let v = if i == 0 { 0.1 } else { 0.0 };
    ///         Clump::new(&[Sphere::solid(Mass::kg(0.03), Length::mm(10.0), at)])
    ///             .with_velocity(VelocityVec::m_per_s(v, 0.0, 0.0))
    ///             .with_elasticity(made_of[i])
    ///     };
    ///     let row = [ball(0), ball(1), ball(2)];
    ///     let bouncy = Surface::new(1.0, 0.0);
    ///     let mut row = Clumps::new("row", &row, AccelerationVec::ZERO, bouncy, Time::ms(2.0));
    ///     row.step(Time::ZERO, Time::ms(2.0), &mut Exchange::new()).unwrap();
    ///     row.clump(2).velocity().to_si().x / 0.1
    /// };
    /// assert!(last([steel, steel, nylon]) > 0.99);
    /// assert!(last([nylon, steel, steel]) < 0.9);
    /// ```
    pub fn with_elasticity(mut self, elasticity: Elasticity) -> Clump {
        self.elasticity = Some(elasticity);
        self
    }

    /// What it was said to be made of.
    pub fn elasticity(&self) -> Option<Elasticity> {
        self.elasticity
    }

    /// How much of it there is.
    pub fn mass(&self) -> Mass {
        Mass::from_si(self.mass)
    }

    /// Its middle, which is where its weight acts.
    pub fn position(&self) -> LengthVec {
        LengthVec::from_si(self.now.at)
    }

    /// The velocity of its middle.
    pub fn velocity(&self) -> VelocityVec {
        VelocityVec::from_si(self.now.velocity)
    }

    /// How fast it turns, rad/s about the world's axes.
    pub fn spin(&self) -> DVec3 {
        self.spin_at(&self.now)
    }

    /// Its angular momentum about its own middle, kg m^2/s about the world's axes.
    pub fn angular_momentum(&self) -> DVec3 {
        self.now.whirl
    }

    /// Which way it has turned from how it was given.
    pub fn orientation(&self) -> DQuat {
        self.now.facing
    }

    /// Its inertia about its middle, kg m^2, in the frame it was given in.
    pub fn inertia(&self) -> DMat3 {
        self.inertia
    }

    /// How many balls it is made of.
    pub fn count(&self) -> usize {
        self.balls.len()
    }

    /// One of its balls as it is now: where it is, how its middle moves and how it turns.
    pub fn ball(&self, index: usize) -> Sphere {
        let arm = self.now.facing * self.balls[index].0;
        let spin = self.spin();
        let mut ball = self.given[index];
        ball.position = LengthVec::from_si(self.now.at + arm);
        ball.velocity = VelocityVec::from_si(self.now.velocity + spin.cross(arm));
        ball.spin = spin;
        ball
    }

    /// Kinetic energy, of its going and its turning.
    pub fn kinetic_energy(&self) -> Energy {
        let p = &self.now;
        Energy::from_si(
            0.5 * self.mass * p.velocity.length_squared() + 0.5 * p.whirl.dot(self.spin()),
        )
    }

    fn spin_at(&self, p: &Pace) -> DVec3 {
        p.facing * (self.gives * (p.facing.conjugate() * p.whirl))
    }

    /// No faster than this does it turn while nothing touches it, rad/s: its energy of turning,
    /// which it keeps, all about the axis that turns most easily. For a slim rod that is still
    /// far over what it does, and the bound its angular momentum gives is further by as much
    /// again.
    fn fastest(&self, p: &Pace) -> f64 {
        (p.whirl.dot(self.spin_at(p)).max(0.0) * self.eases).sqrt()
    }

    /// The most any of its surface could be moving at, m/s.
    fn rim(&self, p: &Pace) -> f64 {
        p.velocity.length() + self.fastest(p) * self.reach
    }

    /// Free flight for `t` seconds.
    fn fly(&self, p: &Pace, gravity: DVec3, t: f64) -> Pace {
        let before = p.facing.conjugate() * p.whirl;
        let mut rate = self.gives * before;
        let mut turn = turned(rate * t);
        // `march` holds the time to one over `fastest`, and each time round is then nearer by 0.58
        // at the worst, for a flat plate turning in its plane: sixty is rounding.
        for _ in 0..60 {
            let after = turn.conjugate() * before;
            let next = self.gives * ((before + after) * 0.5);
            let still = (next - rate).length() <= f64::EPSILON * rate.length();
            rate = next;
            turn = turned(rate * t);
            if still {
                break;
            }
        }
        Pace {
            at: p.at + p.velocity * t + gravity * (0.5 * t * t),
            velocity: p.velocity + gravity * t,
            whirl: p.whirl,
            facing: (p.facing * turn).normalize(),
        }
    }
}

/// The size of the terms of `at . n`, whose rounding it carries.
fn size_along(at: DVec3, n: DVec3) -> f64 {
    at.abs().dot(n.abs())
}

/// The rotation by a vector of radians.
fn turned(by: DVec3) -> DQuat {
    let angle = by.length();
    if angle == 0.0 {
        return DQuat::IDENTITY;
    }
    let (sin, cos) = sin_cos_turns(angle / (2.0 * std::f64::consts::TAU));
    let v = by * (sin / angle);
    DQuat::from_xyzw(v.x, v.y, v.z, cos)
}

/// What two things touch: a body and which of its balls.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Hit {
    Pair((usize, usize), (usize, usize)),
    Wall((usize, usize), usize),
}

/// The geometry of one contact, with everything counted towards the second body: the later of a
/// pair, or the one on the wall.
#[derive(Clone, Copy, Debug)]
struct Spot {
    /// Unit vector towards the second.
    normal: DVec3,
    gap: f64,
    /// The rounding the gap carries.
    slack: f64,
    /// The radii together, or the one.
    reach: f64,
    /// From each body's middle to the point of the contact. The first is unused at a wall.
    arms: [DVec3; 2],
}

/// How a body answers an impulse as it is turned now.
#[derive(Clone, Copy, Debug)]
struct Answer {
    light: f64,
    gives: DMat3,
}

/// One contact that lasts, and what it has been given in the half in hand.
#[derive(Clone, Copy, Debug)]
struct Touch {
    hit: Hit,
    spot: Spot,
    /// How far a unit impulse along the normal parts them, 1/kg.
    parts: f64,
    /// The most a unit impulse across it slides them, 1/kg.
    slides: f64,
    /// The most a unit moment turns them against each other, across the normal and about it.
    rolls: f64,
    spins: f64,
    friction: f64,
    rolling: f64,
    spinning: f64,
    /// The gap the stretch is to leave, m.
    keep: f64,
    /// The speed along the normal there has to be, and the sliding and turning there should be.
    aim: f64,
    aim_across: DVec3,
    aim_turn: DVec3,
    /// The sliding and the turning a resistance works against besides what it leaves.
    came: DVec3,
    came_turn: DVec3,
    load: f64,
    grip: DVec3,
    brake: DVec3,
    drag: f64,
}

/// What the contacts of these bodies give by: N/m, or Pa, or what the two that touch are made of, or
/// N/m for as long as all that meet creep and would go by one of the last two if they did not.
#[derive(Clone, Copy, Debug)]
enum Give {
    Stiffness(f64),
    Modulus(f64),
    Each,
    Creep(f64),
}

/// How a contact that gives pushes back: with this much for each metre, or for each metre to the
/// three halves, or so until it is `from` deep and then, as it dents, with `hard` for each metre more.
#[derive(Clone, Copy, Debug)]
enum Law {
    Spring(f64),
    Round(f64),
    Dents { k: f64, from: f64, hard: f64 },
}

impl Law {
    /// The force at a depth, N.
    fn at(self, depth: f64) -> f64 {
        match self {
            Law::Spring(k) => k * depth,
            Law::Dents { from, hard, .. } if depth > from => hard * (depth - from / 3.0),
            Law::Round(k) | Law::Dents { k, .. } => k * depth * depth.sqrt(),
        }
    }

    /// The mean force over depths from `either` less than `middle` to as much more.
    fn over(self, middle: f64, either: f64) -> f64 {
        match self {
            Law::Spring(k) => k * pressed(middle, either),
            // Past `from` it is a spring that has been pressed since a third of that.
            Law::Dents { from, hard, .. } if middle + either > from => {
                hard * pressed(middle - from / 3.0, either)
            }
            Law::Round(k) | Law::Dents { k, .. } => k * pressed_round(middle, either),
        }
    }

    /// Whether going `deep` has left a dent.
    fn dented(self, deep: f64) -> bool {
        matches!(self, Law::Dents { from, .. } if deep > from)
    }

    /// How much of the depth is given back, if nothing but the dent is lost. What is left touching is
    /// as wide as it was and flatter, so it comes out as one of a larger radius does.
    fn left(self, deep: f64) -> f64 {
        match self {
            Law::Dents { k, .. } if self.dented(deep) => self.at(deep) / (k * deep.sqrt()),
            _ => deep,
        }
    }

    /// Coming out from `deep`, where `e^2` of what would be is left of the depth and it starts from
    /// the same force, so that `e^2` of the work is given back.
    fn back(self, e: f64, deep: f64) -> Law {
        match self {
            Law::Spring(k) => Law::Spring(k / (e * e)),
            Law::Dents { .. } if self.dented(deep) => {
                let left = self.left(deep);
                Law::Round(self.at(deep) / (left * left.sqrt()) / (e * e * e))
            }
            Law::Round(k) | Law::Dents { k, .. } => Law::Round(k / (e * e * e)),
        }
    }

    /// The work of going `deep` into it where it dents, J.
    fn work(from: f64, hard: f64, deep: f64) -> f64 {
        let past = deep - from / 3.0;
        hard * (0.5 * past * past + 2.0 / 45.0 * from * from)
    }

    /// The most it pushes for each metre more, on the way to where a place `depth` deep and closing
    /// at `speed` comes to if nothing else is pressed, and back out if only a dent is lost. `parts` is
    /// how far a unit impulse parts the two, 1/kg.
    fn stiffest(self, depth: f64, speed: f64, parts: f64) -> f64 {
        match self {
            Law::Spring(k) => k,
            Law::Round(k) => {
                let far = depth * depth * depth.sqrt() + 1.25 * speed * speed / (k * parts);
                1.5 * k * exp(0.2 * ln(far))
            }
            Law::Dents { k, from, hard } => {
                let round = Law::Round(k);
                let most = round.stiffest(depth, speed, parts);
                // No stiffer than where it yields, so it has not.
                if depth <= from && most <= 1.5 * k * from.sqrt() {
                    return most;
                }
                let had = if depth > from {
                    Law::work(from, hard, depth)
                } else {
                    0.4 * depth * round.at(depth)
                };
                let all = had + 0.5 * speed * speed / parts;
                let past = (2.0 * all / hard - 4.0 / 45.0 * from * from).sqrt();
                1.5 * k * (from / 3.0 + past).sqrt()
            }
        }
    }

    /// The speed of a landing that presses as hard as `force` at its deepest.
    fn lands_at(self, force: f64, parts: f64) -> f64 {
        match self {
            Law::Spring(k) => force * (parts / k).sqrt(),
            Law::Dents { from, hard, .. } if force > self.at(from) => {
                let deep = force / hard + from / 3.0;
                (2.0 * parts * Law::work(from, hard, deep)).sqrt()
            }
            Law::Round(k) | Law::Dents { k, .. } => {
                (0.8 * parts * force * exp(2.0 / 3.0 * ln(force / k))).sqrt()
            }
        }
    }
}

/// How a hit leaves every body, and its contacts with what they gave.
type Landed = (Vec<Pace>, Vec<Touch>);

/// Everything a step changes.
#[derive(Clone, Debug)]
struct Motion {
    paces: Vec<Pace>,
    dissipated: f64,
    hits: u64,
    walls: Vec<DVec3>,
    /// The contacts as the last stretch closed, whose impulses are the next one's first guess.
    held: Vec<Touch>,
    over: f64,
    /// Joules contacts have lent the bodies, never positive.
    unsettled: f64,
    /// How fast each body may be going from rounding alone, m/s: that of the fastest it, or anything
    /// in a hit with it, was going before one. One stopped dead at 1 m/s is left with some `1e-16`, which
    /// beside its own speed is all there is and beside the 1 m/s is nothing.
    doubt: Vec<f64>,
}

/// Bodies made of balls, under uniform gravity, touching each other and any number of flat walls.
///
/// See the [module](self) for what it does and does not do.
///
/// ```
/// use glam::DVec3;
/// use pantometry_core::{Domain, Exchange};
/// use pantometry_mechanics::{Clump, Clumps, Ground, Sphere, Surface, Wall};
/// use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Time};
///
/// // Two balls one above the other, standing on a floor and leaning. It falls over.
/// let ball = |x: f64, z: f64| {
///     Sphere::solid(Mass::kg(0.1), Length::mm(10.0), LengthVec::m(x, 0.0, z))
/// };
/// let post = Clump::new(&[ball(0.0, 0.01), ball(0.001, 0.03)]);
/// let grip = Surface::new(0.0, 0.5);
/// let mut floor = Clumps::new(
///     "floor",
///     &[post],
///     AccelerationVec::from_si(DVec3::Z * -9.80665),
///     grip,
///     Time::ms(1.0),
/// )
/// .with_wall(Wall::new(Ground::floor(), grip));
/// floor.step(Time::ZERO, Time::s(1.0), &mut Exchange::new()).unwrap();
/// assert!((floor.clump(0).position().to_si().z - 0.01).abs() < 1e-6);
/// ```
pub struct Clumps {
    name: String,
    gravity: DVec3,
    surface: Surface,
    rolling: f64,
    spinning: f64,
    walls: Vec<Wall>,
    /// How hard a contact pushes back for each metre it gives, N/m, if it does give.
    stiffness: Option<f64>,
    modulus: Option<f64>,
    step: f64,
    bodies: Vec<Clump>,
    now: Motion,
    saved: Option<Motion>,
    refusal: Option<Violation>,
}

impl Clumps {
    /// Bodies in the open, with one surface for every contact between two of them, solved over
    /// stretches no longer than `step`.
    ///
    /// Every step the caller takes is divided into stretches of at most this, and into shorter
    /// ones for a body that would turn too far in one.
    pub fn new(
        name: impl Into<String>,
        clumps: &[Clump],
        gravity: AccelerationVec,
        surface: Surface,
        step: Time,
    ) -> Clumps {
        let mut system = Clumps {
            name: name.into(),
            gravity: gravity.to_si(),
            surface,
            rolling: 0.0,
            spinning: 0.0,
            walls: Vec::new(),
            stiffness: None,
            modulus: None,
            step: step.to_si(),
            bodies: clumps.to_vec(),
            now: Motion {
                paces: clumps.iter().map(|c| c.now).collect(),
                dissipated: 0.0,
                hits: 0,
                walls: Vec::new(),
                held: Vec::new(),
                over: 1.0,
                unsettled: 0.0,
                doubt: vec![0.0; clumps.len()],
            },
            saved: None,
            refusal: None,
        };
        system.refusal = system.why_not();
        system
    }

    /// Add a wall. It is a whole plane, so four of them and a floor make a tray.
    pub fn with_wall(mut self, wall: Wall) -> Clumps {
        self.walls.push(wall);
        self.now.walls.push(DVec3::ZERO);
        self.ask()
    }

    /// Resist one body rolling on another where they touch, as [`Wall::with_rolling_resistance`]
    /// does on a wall.
    pub fn with_rolling_resistance(mut self, lever: Length) -> Clumps {
        self.rolling = lever.to_si();
        self.ask()
    }

    /// Resist one body spinning on another about the line their contact presses along, as
    /// [`Wall::with_spinning_resistance`] does on a wall.
    pub fn with_spinning_resistance(mut self, lever: Length) -> Clumps {
        self.spinning = lever.to_si();
        self.ask()
    }

    /// Let every contact give while a hit lasts, pushing back by this much for each metre.
    ///
    /// Without it a hit takes no time, and of two ends that come down a micron apart the first has
    /// spun the body before the second is there. With it a hit lasts from half of `pi sqrt(m / k)`,
    /// with nothing given back, to all of it, and whatever comes to touch either of the two in that
    /// time shares it, and so on from body to body. They are taken to stay where they were for as
    /// long, so a hit that outlasts the contact step is refused, and so is one that sinks by a tenth
    /// of the radius there, or turns a body, or takes two round each other, by a tenth of a radian.
    ///
    /// ```
    /// use glam::DVec3;
    /// use pantometry_core::{Domain, Exchange};
    /// use pantometry_mechanics::{Clump, Clumps, Ground, Sphere, Surface, Wall};
    /// use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Stiffness, Time};
    /// use pantometry_units::VelocityVec;
    ///
    /// // A dumb-bell coming down at 1 m/s, one end a micron lower than the other.
    /// let ball = |x: f64, z: f64| {
    ///     Sphere::solid(Mass::kg(0.05), Length::mm(10.0), LengthVec::m(x, 0.0, z))
    /// };
    /// let bell = Clump::new(&[ball(-0.05, 0.01), ball(0.0, 0.03), ball(0.05, 0.010001)])
    ///     .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -1.0));
    /// let bouncy = Surface::new(1.0, 0.0);
    /// let floor = || {
    ///     Clumps::new("floor", &[bell.clone()], AccelerationVec::ZERO, bouncy, Time::ms(1.0))
    ///         .with_wall(Wall::new(Ground::floor(), bouncy))
    /// };
    /// let spin = |mut floor: Clumps| {
    ///     floor.step(Time::ZERO, Time::us(10.0), &mut Exchange::new()).unwrap();
    ///     floor.clump(0).spin().length()
    /// };
    /// assert!(spin(floor()) > 5.0);
    /// assert!(spin(floor().with_contact_stiffness(Stiffness::from_si(1e6))) < 0.1);
    /// ```
    pub fn with_contact_stiffness(mut self, stiffness: Stiffness) -> Clumps {
        self.stiffness = Some(stiffness.to_si());
        self.ask()
    }

    /// Let every contact give while a hit lasts as round surfaces do, which stiffen as they sink.
    ///
    /// As [`Clumps::with_contact_stiffness`], but what pushes back at a depth `d` is Hertz's
    /// `4/3 E sqrt(R) d^(3/2)`. `R` is `r1 r2 / (r1 + r2)` between two balls and the ball's own radius
    /// at a wall, and `E` is this modulus, which is of the two that touch:
    /// `1/E = (1 - v1^2) / E1 + (1 - v2^2) / E2` of their Young's moduli and Poisson ratios. Steel on
    /// steel it is about 110 GPa. Every contact has the same one, and where they are not all alike
    /// [`Clump::with_elasticity`] says of each what it is made of.
    ///
    /// A ball of mass `m` that meets a wall at `v` sinks by `d = (15 m v^2 / (16 E sqrt(R)))^(2/5)`,
    /// and with nothing lost is there for `2.943 d / v`, so ten times the speed is 0.63 of the time.
    /// A clump has one or the other, and one given both is refused.
    ///
    /// ```
    /// use glam::DVec3;
    /// use pantometry_core::{Domain, Exchange};
    /// use pantometry_mechanics::{Clump, Clumps, Sphere, Surface};
    /// use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Pressure, Time};
    /// use pantometry_units::VelocityVec;
    ///
    /// // Three steel balls in a row and touching, and the first comes at 1 m/s.
    /// let ball = |x: f64, v: f64| {
    ///     let at = LengthVec::m(x, 0.0, 0.0);
    ///     Clump::new(&[Sphere::solid(Mass::kg(0.0327), Length::mm(10.0), at)])
    ///         .with_velocity(VelocityVec::m_per_s(v, 0.0, 0.0))
    /// };
    /// let row = [ball(-0.02, 1.0), ball(0.0, 0.0), ball(0.02, 0.0)];
    /// let bouncy = Surface::new(1.0, 0.0);
    /// let mut row = Clumps::new("row", &row, AccelerationVec::ZERO, bouncy, Time::ms(1.0))
    ///     .with_contact_modulus(Pressure::from_si(110e9));
    /// row.step(Time::ZERO, Time::ms(1.0), &mut Exchange::new()).unwrap();
    /// let last = row.clump(2).velocity().to_si().x;
    /// assert!((last - 0.9945).abs() < 1e-3, "{last}");
    /// ```
    pub fn with_contact_modulus(mut self, modulus: Pressure) -> Clumps {
        self.modulus = Some(modulus.to_si());
        self.ask()
    }

    fn ask(mut self) -> Clumps {
        // The first thing wrong is the one to name.
        if self.refusal.is_none() {
            self.refusal = self.why_not();
        }
        self
    }

    /// What is wrong with the bodies and walls as they were given, if anything is. A system that
    /// answers here refuses every step with the same words.
    pub fn refusal(&self) -> Option<&Violation> {
        self.refusal.as_ref()
    }

    /// How many bodies.
    pub fn count(&self) -> usize {
        self.bodies.len()
    }

    /// One body as it is now.
    pub fn clump(&self, index: usize) -> Clump {
        let mut c = self.bodies[index].clone();
        c.now = self.now.paces[index];
        c
    }

    /// How many hits there have been. A meeting too slow to be one is not counted.
    pub fn hits(&self) -> u64 {
        self.now.hits
    }

    /// The impulse a wall has taken since the start, N·s: over a time, the mean force on it.
    pub fn impulse_on_wall(&self, index: usize) -> DVec3 {
        self.now.walls[index]
    }

    /// Kinetic energy, the turning included, plus gravitational potential about the origin.
    pub fn mechanical_energy(&self) -> Energy {
        Energy::from_si((0..self.count()).map(|i| self.energy_of(i)).sum())
    }

    /// Joules the hits and the rubbing have turned into heat over the run.
    pub fn dissipated_energy(&self) -> Energy {
        Energy::from_si(self.now.dissipated)
    }

    fn energy_of(&self, i: usize) -> f64 {
        let c = self.clump(i);
        c.kinetic_energy().to_si() - c.mass * self.gravity.dot(c.now.at)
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
            return Some(self.refuse(format!("{what} between the bodies"), value));
        }
        for (kind, lever) in [("rolling", self.rolling), ("spinning", self.spinning)] {
            if !(lever >= 0.0 && lever.is_finite()) {
                return Some(self.refuse(
                    format!("the {kind} resistance between the bodies, m"),
                    lever,
                ));
            }
        }
        if let Some(k) = self.stiffness {
            if !(k > 0.0 && k.is_finite()) {
                return Some(self.refuse("the stiffness of a contact, N/m", k));
            }
        }
        if let Some(modulus) = self.modulus {
            if !(modulus > 0.0 && modulus.is_finite()) {
                return Some(self.refuse("the modulus of a contact, Pa", modulus));
            }
            if self.stiffness.is_some() {
                return Some(self.refuse(
                    "a contact has a stiffness or a modulus and not both; the modulus, Pa",
                    modulus,
                ));
            }
        }
        if let Some(why) = self.made_of_nothing() {
            return Some(why);
        }
        if !(self.step > 0.0 && self.step.is_finite()) {
            return Some(self.refuse("the contact step", self.step));
        }
        let fall = self.gravity.length() * self.step * self.step;
        for (i, c) in self.bodies.iter().enumerate() {
            if c.given.is_empty() {
                return Some(self.refuse(format!("body {i} has no balls"), 0.0));
            }
            for (k, b) in c.given.iter().enumerate() {
                let (m, r) = (b.mass.to_si(), b.radius.to_si());
                for (what, value) in [("mass", m), ("radius", r), ("moment of inertia", b.inertia)]
                {
                    if !(value > 0.0 && value.is_finite()) {
                        return Some(
                            self.refuse(format!("the {what} of ball {k} of body {i}"), value),
                        );
                    }
                }
                if !whole(b.position.to_si()) {
                    return Some(self.refuse(
                        format!("the position of ball {k} of body {i} is not finite, or past 1e70"),
                        b.position.to_si().length(),
                    ));
                }
                let moving = b.velocity.to_si().length() + b.spin.length();
                if moving != 0.0 {
                    return Some(self.refuse(
                        format!(
                            "ball {k} of body {i} moves by itself, and it is the body that has a \
                             velocity and a spin; m/s and rad/s together"
                        ),
                        moving,
                    ));
                }
                if fall > PASSES * r {
                    return Some(self.refuse(
                        format!(
                            "gravity over a contact step moves a body further than a tenth of the \
                             radius of ball {k} of body {i}, and could take one through it; a \
                             shorter step"
                        ),
                        self.step,
                    ));
                }
            }
            if !(c.eases > 0.0 && c.eases.is_finite()) {
                return Some(self.refuse(
                    format!("the inertia of body {i} cannot be turned round"),
                    c.eases,
                ));
            }
            let spin = c.spin();
            for (what, value) in [("velocity", c.now.velocity), ("spin", spin)] {
                if !whole(value) {
                    return Some(self.refuse(
                        format!("the {what} of body {i} is not finite, or past 1e70"),
                        value.length(),
                    ));
                }
            }
        }
        for (w, wall) in self.walls.iter().enumerate() {
            let (n, o) = (wall.plane.normal, wall.plane.offset.to_si());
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
            for (kind, lever) in [("rolling", wall.rolling), ("spinning", wall.spinning)] {
                let lever = lever.to_si();
                if !(lever >= 0.0 && lever.is_finite()) {
                    return Some(
                        self.refuse(format!("the {kind} resistance of wall {w}, m"), lever),
                    );
                }
            }
        }
        for hit in self.meetings(&self.now.paces, f64::INFINITY) {
            let spot = self.spot(&self.now.paces, hit);
            if spot.gap < -spot.slack || spot.gap.is_nan() {
                let what = match hit {
                    Hit::Pair((i, k), (j, l)) => {
                        format!(
                            "ball {k} of body {i} and ball {l} of body {j} start overlapping, m"
                        )
                    }
                    Hit::Wall((i, k), w) => {
                        format!("ball {k} of body {i} starts inside wall {w}, m")
                    }
                };
                return Some(self.refuse(what, -spot.gap));
            }
        }
        None
    }

    /// Every contact there could be within `t` seconds, in one order always.
    fn meetings(&self, paces: &[Pace], t: f64) -> Vec<Hit> {
        let g = self.gravity.length();
        let mut found = Vec::new();
        for (i, a) in self.bodies.iter().enumerate() {
            for (j, b) in self.bodies.iter().enumerate().skip(i + 1) {
                let (p, q) = (&paces[i], &paces[j]);
                let far = (q.at - p.at).length() - a.reach - b.reach;
                let speed = (q.velocity - p.velocity).length()
                    + a.fastest(p) * a.arm
                    + b.fastest(q) * b.arm;
                // Twice as far as they can go, which leaves room for a gap that counts as closed.
                if far > 2.0 * (speed + g * t) * t + ROUNDING * (p.at.length() + q.at.length()) {
                    continue;
                }
                for k in 0..a.count() {
                    for l in 0..b.count() {
                        found.push(Hit::Pair((i, k), (j, l)));
                    }
                }
            }
        }
        for (i, a) in self.bodies.iter().enumerate() {
            for k in 0..a.count() {
                for w in 0..self.walls.len() {
                    found.push(Hit::Wall((i, k), w));
                }
            }
        }
        found
    }

    /// Where a contact is with the bodies at `paces`.
    fn spot(&self, paces: &[Pace], hit: Hit) -> Spot {
        let place = |(i, k): (usize, usize)| {
            let (d, r) = self.bodies[i].balls[k];
            let arm = paces[i].facing * d;
            (
                arm,
                paces[i].at + arm,
                r,
                paces[i].at.length() + arm.length(),
            )
        };
        match hit {
            Hit::Pair(a, b) => {
                let (arm_a, at_a, ra, size_a) = place(a);
                let (arm_b, at_b, rb, size_b) = place(b);
                let apart = at_b - at_a;
                let long = apart.length();
                let normal = apart / long;
                let gap = long - (ra + rb);
                // One point for both, half way over the gap, so that a push on one and the push
                // back on the other turn the two by equal amounts.
                Spot {
                    normal,
                    gap,
                    slack: ROUNDING * (size_a + size_b + ra + rb),
                    reach: ra + rb,
                    arms: [
                        arm_a + normal * (ra + 0.5 * gap),
                        arm_b - normal * (rb + 0.5 * gap),
                    ],
                }
            }
            Hit::Wall(a, w) => {
                let (arm, at, r, _) = place(a);
                let plane = &self.walls[w].plane;
                let o = plane.offset.to_si();
                Spot {
                    normal: plane.normal,
                    gap: at.dot(plane.normal) - o - r,
                    slack: ROUNDING * (size_along(at, plane.normal) + arm.length() + o.abs() + r),
                    reach: r,
                    arms: [DVec3::ZERO, arm - plane.normal * r],
                }
            }
        }
    }

    /// The bodies of a contact, the first being nothing at a wall.
    fn sides(hit: Hit) -> (Option<usize>, usize) {
        match hit {
            Hit::Pair((i, _), (j, _)) => (Some(i), j),
            Hit::Wall((i, _), _) => (None, i),
        }
    }

    fn surface_at(&self, hit: Hit) -> Surface {
        match hit {
            Hit::Pair(..) => self.surface,
            Hit::Wall(_, w) => self.walls[w].surface,
        }
    }

    /// What is wrong with what the bodies and walls are made of, if they say.
    fn made_of_nothing(&self) -> Option<Violation> {
        let bodies = (self.bodies.iter().enumerate()).map(|(i, c)| ("body", i, c.elasticity));
        let walls = (self.walls.iter().enumerate()).map(|(w, wall)| ("wall", w, wall.elasticity));
        let (mut says, mut silent) = (None, None);
        for (what, n, elasticity) in bodies.chain(walls) {
            let Some(elasticity) = elasticity else {
                silent = silent.or(Some((what, n)));
                continue;
            };
            if let Some((which, value)) = elasticity.wrong() {
                return Some(self.refuse(format!("{which} of {what} {n}"), value));
            }
            says = says.or(Some((what, n, elasticity.youngs_modulus.to_si())));
        }
        let (what, n, modulus) = says?;
        if let Some((other, m)) = silent {
            return Some(self.refuse(
                format!(
                    "{what} {n} says what it is made of and {other} {m} does not, and a contact goes \
                     by both; the Young's modulus of the first, Pa"
                ),
                modulus,
            ));
        }
        let one = (self.stiffness.map(|k| ("stiffness, N/m", k)))
            .or(self.modulus.map(|e| ("modulus, Pa", e)));
        one.map(|(which, value)| {
            self.refuse(
                format!(
                    "the contacts have one {which}, and the bodies say what they are made of; one or \
                     the other"
                ),
                value,
            )
        })
    }

    /// What the contacts give by, if they do.
    fn give(&self) -> Option<Give> {
        let each = self.bodies.iter().any(|c| c.elasticity.is_some());
        (self.stiffness.map(Give::Stiffness))
            .or(self.modulus.map(Give::Modulus))
            .or(each.then_some(Give::Each))
    }

    /// What the two that touch are made of.
    fn made_at(&self, hit: Hit) -> [Option<Elasticity>; 2] {
        match hit {
            Hit::Pair((i, _), (j, _)) => [self.bodies[i].elasticity, self.bodies[j].elasticity],
            Hit::Wall((i, _), w) => [self.bodies[i].elasticity, self.walls[w].elasticity],
        }
    }

    /// The modulus of a contact from that, Pa.
    fn modulus_at(&self, hit: Hit) -> f64 {
        let [one, other] = self.made_at(hit);
        // Refused before any step where one does not say, and nothing that is not a number is taken.
        let modulus = one.zip(other).map(|(a, b)| a.against(b).to_si());
        modulus.unwrap_or(f64::NAN)
    }

    /// The stress at which the one that yields first does, Pa, if either does.
    fn strength_at(&self, hit: Hit) -> Option<f64> {
        let each = self.made_at(hit).into_iter().flatten();
        each.filter_map(|e| e.yield_strength.map(Pressure::to_si))
            .reduce(f64::min)
    }

    /// How a contact pushes back while a hit lasts.
    fn law(&self, hit: Hit, give: Give) -> Law {
        let radius = |(i, k): (usize, usize)| self.bodies[i].balls[k].1;
        let modulus = match give {
            Give::Stiffness(k) | Give::Creep(k) => return Law::Spring(k),
            Give::Modulus(modulus) => modulus,
            Give::Each => self.modulus_at(hit),
        };
        let r = match hit {
            Hit::Pair(a, b) => radius(a) / (1.0 + radius(a) / radius(b)),
            Hit::Wall(a, _) => radius(a),
        };
        let k = 4.0 / 3.0 * modulus * r.sqrt();
        match give {
            Give::Each => self.strength_at(hit).map_or(Law::Round(k), |strength| {
                let most = YIELDS * strength;
                let wide = std::f64::consts::FRAC_PI_2 * most / modulus;
                Law::Dents {
                    k,
                    from: r * wide * wide,
                    hard: std::f64::consts::PI * most * r,
                }
            }),
            _ => Law::Round(k),
        }
    }

    /// The speed below which bodies creep onto a round contact and do not hit it.
    fn creep(&self, hit: Hit) -> f64 {
        CREEPS * self.smallest(hit) / self.step
    }

    /// The radius of the smaller of what touches.
    fn smallest(&self, hit: Hit) -> f64 {
        let radius = |(i, k): (usize, usize)| self.bodies[i].balls[k].1;
        match hit {
            Hit::Pair(a, b) => radius(a).min(radius(b)),
            Hit::Wall(a, _) => radius(a),
        }
    }

    /// The velocity of the second surface past the first, and how fast the second turns against
    /// the first.
    fn rate(&self, paces: &[Pace], hit: Hit, spot: &Spot) -> (DVec3, DVec3) {
        Clumps::between(hit, spot, |i| {
            (paces[i].velocity, self.bodies[i].spin_at(&paces[i]))
        })
    }

    /// [`Clumps::rate`], from how the bodies go and turn.
    fn between(hit: Hit, spot: &Spot, pace: impl Fn(usize) -> (DVec3, DVec3)) -> (DVec3, DVec3) {
        let of = |i: usize, arm: DVec3| {
            let (velocity, spin) = pace(i);
            (velocity + spin.cross(arm), spin)
        };
        let (first, second) = Clumps::sides(hit);
        let (mut slide, mut turn) = of(second, spot.arms[1]);
        if let Some(i) = first {
            let (v, w) = of(i, spot.arms[0]);
            slide -= v;
            turn -= w;
        }
        (slide, turn)
    }

    /// The fastest the closing of a contact can quicken in flight, m/s^2. Two bodies fall alike.
    fn quickens(&self, paces: &[Pace], hit: Hit) -> f64 {
        let whirls = |(i, k): (usize, usize)| {
            let w = self.bodies[i].fastest(&paces[i]);
            // Towards the axis, and as much again for the axis itself moving.
            2.0 * w * w * self.bodies[i].balls[k].0.length()
        };
        match hit {
            Hit::Pair(a, b) => whirls(a) + whirls(b),
            Hit::Wall(a, w) => whirls(a) + (-self.gravity.dot(self.walls[w].plane.normal)).max(0.0),
        }
    }

    fn answers(&self, paces: &[Pace]) -> Vec<Answer> {
        self.bodies
            .iter()
            .zip(paces)
            .map(|(c, p)| {
                let r = DMat3::from_quat(p.facing);
                Answer {
                    light: 1.0 / c.mass,
                    gives: r * c.gives * r.transpose(),
                }
            })
            .collect()
    }

    /// How the surfaces of a contact move apart for an impulse `j` on the second.
    fn yields(answers: &[Answer], hit: Hit, spot: &Spot, j: DVec3) -> DVec3 {
        let one = |i: usize, arm: DVec3| {
            j * answers[i].light + (answers[i].gives * arm.cross(j)).cross(arm)
        };
        let (first, second) = Clumps::sides(hit);
        one(second, spot.arms[1]) + first.map_or(DVec3::ZERO, |i| one(i, spot.arms[0]))
    }

    /// Give a contact an impulse, and a moment besides.
    fn push(&self, paces: &mut [Pace], hit: Hit, spot: &Spot, impulse: DVec3, moment: DVec3) {
        let mut one = |i: usize, arm: DVec3, j: DVec3, m: DVec3| {
            paces[i].velocity += j / self.bodies[i].mass;
            paces[i].whirl += arm.cross(j) + m;
        };
        let (first, second) = Clumps::sides(hit);
        one(second, spot.arms[1], impulse, moment);
        if let Some(i) = first {
            one(i, spot.arms[0], -impulse, -moment);
        }
    }

    /// The first hit within `window` seconds of flight that is not one of `touches`, and when.
    fn next(
        &self,
        paces: &[Pace],
        touches: &[Touch],
        window: f64,
        noise: f64,
    ) -> Option<(f64, Hit)> {
        let mut soonest: Option<(f64, Hit)> = None;
        for hit in self.meetings(paces, window) {
            if touches.iter().any(|t| t.hit == hit) {
                continue;
            }
            let most = soonest.map_or(window, |(t, _)| t);
            if let Some(t) = self.meets(paces, hit, most, noise) {
                if soonest.is_none() || t < most {
                    soonest = Some((t, hit));
                }
            }
        }
        soonest
    }

    /// When a contact closes in flight, if it does within `window`.
    ///
    /// The gap is at least `gap + rate t - quickens t^2 / 2` from anywhere, so it is safe to go on
    /// to where that is nothing. Near a hit that is Newton's method, and from the safe side.
    fn meets(&self, paces: &[Pace], hit: Hit, window: f64, noise: f64) -> Option<f64> {
        let quick = self.quickens(paces, hit);
        let (first, second) = Clumps::sides(hit);
        let mut then = [paces[second], paces[second]];
        let mut t = 0.0;
        for _ in 0..200 {
            let mut look = |i: usize, slot: usize| {
                then[slot] = if t == 0.0 {
                    paces[i]
                } else {
                    self.bodies[i].fly(&paces[i], self.gravity, t)
                };
            };
            look(second, 1);
            if let Some(i) = first {
                look(i, 0);
            }
            let (gap, slack, rate) = self.closing(&then, hit);
            if gap <= slack {
                if rate < -noise {
                    return Some(t);
                }
                let rate = rate.max(0.0);
                if quick * window <= 2.0 * rate {
                    return None;
                }
                // Back where it was no sooner than this, and if that is now it is lying there.
                let on = 2.0 * rate / quick;
                if on <= SLIVER * window {
                    return Some(t);
                }
                t += on;
            } else {
                let on = 2.0 * gap / ((rate * rate + 2.0 * quick * gap).sqrt() - rate);
                // Neither closing nor quickening, or a NaN: no meeting.
                if !(on.is_finite() && on >= 0.0) {
                    return None;
                }
                // Too little to change the time by is there already.
                if t + on == t {
                    return Some(t);
                }
                t += on;
            }
            if t > window {
                return None;
            }
        }
        Some(t)
    }

    /// The gap of a contact, its rounding and how fast it opens, from the two bodies alone.
    fn closing(&self, then: &[Pace; 2], hit: Hit) -> (f64, f64, f64) {
        let place = |slot: usize, (i, k): (usize, usize)| {
            let p = &then[slot];
            let (d, r) = self.bodies[i].balls[k];
            let arm = p.facing * d;
            let v = p.velocity + self.bodies[i].spin_at(p).cross(arm);
            (p.at + arm, v, r, p.at.length() + arm.length())
        };
        match hit {
            Hit::Pair(a, b) => {
                let (at_a, va, ra, size_a) = place(0, a);
                let (at_b, vb, rb, size_b) = place(1, b);
                let apart = at_b - at_a;
                let long = apart.length();
                (
                    long - (ra + rb),
                    ROUNDING * (size_a + size_b + ra + rb),
                    (vb - va).dot(apart) / long,
                )
            }
            Hit::Wall(a, w) => {
                let (at, v, r, size) = place(1, a);
                let size = size - then[1].at.length();
                let plane = &self.walls[w].plane;
                let o = plane.offset.to_si();
                (
                    at.dot(plane.normal) - o - r,
                    ROUNDING * (size_along(at, plane.normal) + size + o.abs() + r),
                    v.dot(plane.normal),
                )
            }
        }
    }

    /// Carry a motion `h` seconds on, returning the heat it made.
    fn march(&self, motion: &mut Motion, h: f64) -> Result<f64, Violation> {
        let mut left = h;
        let mut heat = 0.0;
        let mut taken = 0;
        let small = self
            .bodies
            .iter()
            .flat_map(|c| c.balls.iter().map(|(_, r)| *r))
            .fold(f64::INFINITY, f64::min);
        while left > 0.0 {
            // A body turns no more than a tenth of a radian in a stretch, and less if that would
            // take the end of a long one round by more than a hundredth of the smallest radius.
            // Nor longer than its flight can be worked out over.
            let mut most = self.step;
            for (c, p) in self.bodies.iter().zip(&motion.paces) {
                let far = (c.arm / small).max(1.0);
                most = most.min(TURN / (c.spin_at(p).length() * far.sqrt()));
                most = most.min(1.0 / c.fastest(p));
            }
            let parts = (left / most * (1.0 - ROUNDING)).ceil().max(1.0);
            if parts > 9.0e15 || parts.is_nan() {
                return Err(self.refuse("contact steps in one step", parts));
            }
            let part = left / parts;
            let used = self.stretch(motion, part, &mut heat)?;
            if used < part {
                if taken == HITS_PER_BODY.saturating_mul(self.count()) {
                    return Err(self.refuse(
                        "hits in one step and more to come; a shorter step divides them, unless \
                         they are all at one instant",
                        taken as f64,
                    ));
                }
                taken += 1;
            }
            // The last part is the whole of what is left, and leaves nothing.
            left = if parts == 1.0 && used == part {
                0.0
            } else {
                left - used
            };
        }
        heat += motion.unsettled;
        motion.unsettled = heat.min(0.0);
        let heat = heat.max(0.0);
        motion.dissipated += heat;
        for (i, p) in motion.paces.iter().enumerate() {
            let state = p.at + p.velocity + p.whirl;
            if !(state.is_finite() && p.facing.is_finite() && heat.is_finite()) {
                return Err(self.refuse(format!("body {i} overflowed"), state.length()));
            }
        }
        Ok(heat)
    }

    /// Up to `h` seconds: open the contacts that last, fly, close them. A hit on the way ends it
    /// there. Returns the time it took, which is nothing for a hit at once.
    fn stretch(&self, motion: &mut Motion, h: f64, heat: &mut f64) -> Result<f64, Violation> {
        let speed = (self.bodies.iter().zip(&motion.paces))
            .map(|(c, p)| c.rim(p))
            .fold(0.0, f64::max);
        // A speed that is only the rounding of the ones there are is no motion.
        let noise = NOISE * speed;
        let started = (motion.paces.clone(), motion.walls.clone());
        let again = |motion: &mut Motion| {
            motion.paces.copy_from_slice(&started.0);
            motion.walls.copy_from_slice(&started.1);
        };
        let mut touches = self.touches(motion, h);
        // Each time round either ends or has one contact more.
        loop {
            again(motion);
            let mut given = touches.clone();
            let mut warmth = self.open(motion, &mut given, h, noise)?;
            let Some((t, hit)) = self.next(&motion.paces, &given, h, noise) else {
                self.close(motion, given, h, noise, &mut warmth)?;
                *heat += warmth;
                return Ok(h);
            };
            let ahead: Vec<Pace> = self.flown(&motion.paces, t);
            let spot = self.spot(&ahead, hit);
            // No hit, but not nothing either: left to itself it would go on through.
            let least = motion.noise(hit, noise);
            let slow = self.slow(&ahead, hit, h) + least;
            let (rate, _) = self.rate(&ahead, hit, &spot);
            let gentle = -rate.dot(spot.normal) <= slow;
            again(motion);
            if gentle {
                touches.push(self.touch(&motion.paces, hit, h));
                continue;
            }
            if t <= SLIVER * h {
                let spot = self.spot(&motion.paces, hit);
                let (rate, _) = self.rate(&motion.paces, hit, &spot);
                if -rate.dot(spot.normal) <= least {
                    // It is the opening that drives them together, so it is theirs to answer.
                    touches.push(self.touch(&motion.paces, hit, h));
                    continue;
                }
                *heat += self.blow(motion, hit, h, noise)?;
                return Ok(0.0);
            }
            // Again as far as the hit and no further.
            let mut given = self.touches(motion, t);
            given.retain(|g| g.hit != hit);
            let mut warmth = self.open(motion, &mut given, t, noise)?;
            self.close(motion, given, t, noise, &mut warmth)?;
            let spot = self.spot(&motion.paces, hit);
            let near = NEAR * self.slow(&motion.paces, hit, h) * h + 2.0 * spot.slack;
            if spot.gap <= near {
                warmth += self.blow(motion, hit, h, noise)?;
            }
            *heat += warmth;
            return Ok(t);
        }
    }

    fn flown(&self, paces: &[Pace], t: f64) -> Vec<Pace> {
        self.bodies
            .iter()
            .zip(paces)
            .map(|(c, p)| c.fly(p, self.gravity, t))
            .collect()
    }

    /// The speed below which a meeting is taken as landed, m/s: what gravity makes in `h`, and a
    /// thousandth of what the turning does. With all of that a rod spun up by a hit would lay its
    /// other end down at a fifth of the speed of its rim, and with none a body that turns on
    /// another where nothing weighs anything would hit it for ever. The turning there is and not
    /// the most there could be, which for a slim rod is so much more that it landed what it
    /// should have bounced.
    fn slow(&self, paces: &[Pace], hit: Hit, h: f64) -> f64 {
        let turning = |(i, k): (usize, usize)| {
            let c = &self.bodies[i];
            2.0 * c.spin_at(&paces[i]).length_squared() * c.balls[k].0.length()
        };
        let turning = match hit {
            Hit::Pair(a, b) => turning(a) + turning(b),
            Hit::Wall(a, _) => turning(a),
        };
        (self.gravity.length() + SPUN * turning) * h
    }

    /// Contacts that would close within `h`, no faster than a landing.
    fn touches(&self, motion: &Motion, h: f64) -> Vec<Touch> {
        let mut found = Vec::new();
        for hit in self.meetings(&motion.paces, h) {
            let spot = self.spot(&motion.paces, hit);
            let slow = self.slow(&motion.paces, hit, h);
            if spot.gap > 2.0 * slow * h + spot.slack {
                continue;
            }
            let (rate, _) = self.rate(&motion.paces, hit, &spot);
            let closing = -rate.dot(spot.normal);
            if closing <= slow && spot.gap <= (closing + slow) * h + spot.slack && slow > 0.0 {
                let mut t = self.touch(&motion.paces, hit, h);
                if let Some(old) = motion.held.iter().find(|o| o.hit == hit) {
                    // Over a shorter time a contact is given less.
                    let less = h / motion.over;
                    let flat = |v: DVec3| v - spot.normal * v.dot(spot.normal);
                    t.load = old.load * less;
                    t.grip = flat(old.grip) * less;
                    t.brake = flat(old.brake) * less;
                    t.drag = old.drag * less;
                }
                found.push(t);
            }
        }
        found
    }

    /// A contact as it is now, with nothing given yet.
    fn touch(&self, paces: &[Pace], hit: Hit, h: f64) -> Touch {
        let spot = self.spot(paces, hit);
        let (friction, rolling, spinning) = match hit {
            Hit::Pair(..) => (self.surface.friction, self.rolling, self.spinning),
            Hit::Wall(_, w) => {
                let wall = &self.walls[w];
                (
                    wall.surface.friction,
                    wall.rolling.to_si(),
                    wall.spinning.to_si(),
                )
            }
        };
        let keep = KEEP * self.slow(paces, hit, h) * h + spot.slack;
        Touch {
            hit,
            spot,
            parts: 0.0,
            slides: 0.0,
            rolls: 0.0,
            spins: 0.0,
            friction,
            rolling,
            spinning,
            keep: spot.gap.min(keep),
            aim: 0.0,
            aim_across: DVec3::ZERO,
            aim_turn: DVec3::ZERO,
            came: DVec3::ZERO,
            came_turn: DVec3::ZERO,
            load: 0.0,
            grip: DVec3::ZERO,
            brake: DVec3::ZERO,
            drag: 0.0,
        }
    }

    /// Work out how the contacts answer impulses, and give the bodies the ones they start from.
    fn ready(&self, paces: &mut [Pace], touches: &mut [Touch]) {
        let answers = self.answers(paces);
        for t in touches.iter_mut() {
            let n = t.spot.normal;
            t.parts = n.dot(Clumps::yields(&answers, t.hit, &t.spot, n));
            let (p, q) = n.any_orthonormal_pair();
            let largest = |one: DVec3, other: DVec3| {
                let (a, b, c) = (one.dot(p), other.dot(q), one.dot(q));
                0.5 * (a + b + ((a - b) * (a - b) + 4.0 * c * c).sqrt())
            };
            t.slides = largest(
                Clumps::yields(&answers, t.hit, &t.spot, p),
                Clumps::yields(&answers, t.hit, &t.spot, q),
            );
            let (first, second) = Clumps::sides(t.hit);
            let gives = answers[second].gives + first.map_or(DMat3::ZERO, |i| answers[i].gives);
            t.rolls = largest(gives * p, gives * q);
            t.spins = n.dot(gives * n);
        }
        for t in touches.iter() {
            self.push(
                paces,
                t.hit,
                &t.spot,
                t.spot.normal * t.load + t.grip,
                t.moment(),
            );
        }
    }

    /// The opening half: what brings every gap to nothing `h` seconds on.
    fn open(
        &self,
        motion: &mut Motion,
        touches: &mut [Touch],
        h: f64,
        noise: f64,
    ) -> Result<f64, Violation> {
        if touches.is_empty() {
            return Ok(0.0);
        }
        let was = motion.paces.clone();
        for t in touches.iter_mut() {
            (t.came, t.came_turn) = self.rate(&was, t.hit, &t.spot);
        }
        self.ready(&mut motion.paces, touches);
        let (fine, enough) = self.done(&was, touches, h, noise);
        let mut out = f64::INFINITY;
        let mut settled = false;
        for look in 0..LOOKS {
            // Where the bodies end is not linear in what they are given, for the turning. It is
            // very nearly, over a tenth of a radian, so it is asked again and not worked out.
            let ends = self.flown(&motion.paces, h);
            out = 0.0;
            // Bodies jammed by friction can answer a small change in where they should end by a
            // large one in how they press, and go between two such answers for ever. Going part of
            // the way settles most of those, and what is left is let grow as `settle` lets it.
            let ease = match look / 8 {
                0 => 1.0,
                1 => 0.5,
                _ => 0.25,
            };
            for t in touches.iter_mut() {
                let n = t.spot.normal;
                let flat = |v: DVec3| v - n * v.dot(n);
                let end = self.spot(&ends, t.hit);
                let (slide, turn) = self.rate(&motion.paces, t.hit, &t.spot);
                let (slide_then, turn_then) = self.rate(&ends, t.hit, &end);
                let aim = slide.dot(n) + (t.keep - end.gap) / h;
                // Half of what the flight changes, so that they slide as far back as forth.
                let across = flat(slide_then - slide) * -0.5;
                let turned = (turn_then - turn) * -0.5;
                if t.load > 0.0 || slide.dot(n) < aim {
                    out = f64::max(out, (aim - t.aim).abs());
                    out = f64::max(out, (across - t.aim_across).length());
                    out = f64::max(out, (turned - t.aim_turn).length() * t.spot.reach);
                }
                t.aim += (aim - t.aim) * ease;
                t.aim_across += (across - t.aim_across) * ease;
                t.aim_turn += (turned - t.aim_turn) * ease;
            }
            let tired = look as f64 / 8.0;
            if look > 0 && (out <= 10.0 * fine || (tired >= 1.0 && out <= enough * tired)) {
                settled = true;
                break;
            }
            self.settle(&mut motion.paces, touches, fine, enough)?;
        }
        if !settled {
            return Err(self.refuse(
                "the contacts did not settle on where the bodies end; m/s still being corrected",
                out,
            ));
        }
        self.book(motion, touches);
        Ok(self.lost(&was, &motion.paces))
    }

    /// Fly `h` seconds and give the closing half: what leaves no contact closing.
    fn close(
        &self,
        motion: &mut Motion,
        opened: Vec<Touch>,
        h: f64,
        noise: f64,
        heat: &mut f64,
    ) -> Result<(), Violation> {
        motion.paces = self.flown(&motion.paces, h);
        *heat += self.part(motion, &opened, h)?;
        let mut touches = Vec::with_capacity(opened.len());
        for old in &opened {
            let mut t = self.touch(&motion.paces, old.hit, h);
            let near = NEAR * self.slow(&motion.paces, old.hit, h) * h;
            if t.spot.gap > near + 2.0 * t.spot.slack {
                continue;
            }
            let n = t.spot.normal;
            let flat = |v: DVec3| v - n * v.dot(n);
            t.load = old.load;
            t.grip = flat(old.grip);
            t.brake = flat(old.brake);
            t.drag = old.drag;
            // What the flight changed, half of which the opening half has answered for.
            let (slide, turn) = self.rate(&motion.paces, t.hit, &t.spot);
            t.came = slide + old.aim_across;
            t.came_turn = turn + old.aim_turn;
            touches.push(t);
        }
        if !touches.is_empty() {
            let was = motion.paces.clone();
            self.ready(&mut motion.paces, &mut touches);
            let (fine, enough) = self.done(&was, &touches, h, noise);
            self.settle(&mut motion.paces, &mut touches, fine, enough)?;
            self.book(motion, &touches);
            *heat += self.lost(&was, &motion.paces);
        }
        motion.held = touches;
        motion.over = h;
        Ok(())
    }

    /// The corrections at which a solve is done, and at which it will do.
    fn done(&self, paces: &[Pace], touches: &[Touch], h: f64, noise: f64) -> (f64, f64) {
        let slow = touches
            .iter()
            .map(|t| self.slow(paces, t.hit, h))
            .fold(0.0, f64::max);
        let rounding = touches
            .iter()
            .map(|t| t.spot.slack / h)
            .fold(noise, f64::max);
        (FINE * slow + rounding, ENOUGH * slow + rounding)
    }

    /// What the walls took.
    fn book(&self, motion: &mut Motion, touches: &[Touch]) {
        for t in touches {
            if let Hit::Wall(_, w) = t.hit {
                motion.walls[w] -= t.spot.normal * t.load + t.grip;
            }
        }
    }

    /// The kinetic energy between two moments at one place, each body's by the mean of its speeds.
    fn lost(&self, was: &[Pace], now: &[Pace]) -> f64 {
        let mut work = 0.0;
        for ((c, a), b) in self.bodies.iter().zip(was).zip(now) {
            work += 0.5 * c.mass * (b.velocity - a.velocity).dot(b.velocity + a.velocity);
            work += 0.5 * (b.whirl - a.whirl).dot(c.spin_at(b) + c.spin_at(a));
        }
        -work
    }

    /// Find the impulses, one contact at a time and round again, as `lasting` does for balls. What
    /// differs is that a push along a contact also slides it, and that across it one way is
    /// harder than another: the harder is what a correction is measured by, and it is made again.
    fn settle(
        &self,
        paces: &mut [Pace],
        touches: &mut [Touch],
        fine: f64,
        enough: f64,
    ) -> Result<(), Violation> {
        let limits = |lever: fn(&Touch) -> f64, touches: &[Touch]| -> Vec<f64> {
            touches.iter().map(|t| lever(t) * t.load).collect()
        };
        let mut grips = limits(|t| t.friction, touches);
        let mut brakes = limits(|t| t.rolling, touches);
        let mut drags = limits(|t| t.spinning, touches);
        // Nothing turns here, so how each body answers a moment is one matrix throughout.
        let gives: Vec<DMat3> = self.answers(paces).iter().map(|a| a.gives).collect();
        let rate = |paces: &[Pace], t: &Touch| {
            Clumps::between(t.hit, &t.spot, |i| {
                (paces[i].velocity, gives[i] * paces[i].whirl)
            })
        };
        let mut worst = 0.0;
        for sweep in 0..SWEEPS {
            worst = 0.0;
            // Limits that jump with every load can chase the loads round for ever.
            let follow = match sweep / PATIENCE {
                0 => 1.0,
                1 => 0.1,
                _ => 0.0,
            };
            for (k, t) in touches.iter_mut().enumerate() {
                let n = t.spot.normal;
                let flat = |v: DVec3| v - n * v.dot(n);
                let (slide, _) = rate(paces, t);
                let load = (t.load + (t.aim - slide.dot(n)) / t.parts).max(0.0);
                let more = load - t.load;
                t.load = load;
                self.push(paces, t.hit, &t.spot, n * more, DVec3::ZERO);
                worst = f64::max(worst, more.abs() * t.parts);

                let follows = |limit: &mut f64, lever: f64| {
                    let behind = lever * load - *limit;
                    *limit += follow * behind;
                    follow * behind.abs()
                };
                if t.friction > 0.0 {
                    let (slide, _) = rate(paces, t);
                    let left = flat(slide) - t.aim_across - t.grip * t.slides;
                    let off = follows(&mut grips[k], t.friction);
                    let mut grip = left / -t.slides;
                    if grip.length() > grips[k] {
                        grip = against(left, flat(t.came) * follow, grips[k]);
                    }
                    let more = grip - t.grip;
                    t.grip = grip;
                    self.push(paces, t.hit, &t.spot, more, DVec3::ZERO);
                    let size = (more.length() + off) * t.slides / t.friction.max(1.0);
                    worst = f64::max(worst, size);
                }
                if t.rolling > 0.0 {
                    let (_, turn) = rate(paces, t);
                    let left = flat(turn - t.aim_turn) - t.brake * t.rolls;
                    let off = follows(&mut brakes[k], t.rolling);
                    let mut brake = left / -t.rolls;
                    if brake.length() > brakes[k] {
                        brake = against(left, flat(t.came_turn) * follow, brakes[k]);
                    }
                    let more = brake - t.brake;
                    t.brake = brake;
                    self.push(paces, t.hit, &t.spot, DVec3::ZERO, more);
                    let lever = (t.rolling / t.spot.reach).max(1.0);
                    let size = (more.length() + off) * t.rolls * t.spot.reach / lever;
                    worst = f64::max(worst, size);
                }
                if t.spinning > 0.0 {
                    let (_, turn) = rate(paces, t);
                    let left = (turn - t.aim_turn).dot(n) - t.drag * t.spins;
                    let off = follows(&mut drags[k], t.spinning);
                    let drag = (-left / t.spins).clamp(-drags[k], drags[k]);
                    let more = drag - t.drag;
                    t.drag = drag;
                    self.push(paces, t.hit, &t.spot, DVec3::ZERO, n * more);
                    let lever = (t.spinning / t.spot.reach).max(1.0);
                    let size = (more.abs() + off) * t.spins * t.spot.reach / lever;
                    worst = f64::max(worst, size);
                }
            }
            let tired = sweep as f64 / PATIENCE as f64;
            if worst <= fine || (tired >= 1.0 && worst <= enough * tired) {
                return Ok(());
            }
        }
        Err(self.refuse(
            "the contacts did not settle on how hard they press; m/s still being corrected",
            worst,
        ))
    }

    /// Move bodies whose contacts have sunk into each other apart, and return the heat of it,
    /// which is the height they lost.
    fn part(&self, motion: &mut Motion, touches: &[Touch], h: f64) -> Result<f64, Violation> {
        let mut heat = 0.0;
        for _ in 0..SHIFTS {
            let mut sunk = false;
            for t in touches {
                let spot = self.spot(&motion.paces, t.hit);
                let most = KEEP * self.gravity.length() * h * h + 2.0 * spot.slack;
                if spot.gap >= -most {
                    continue;
                }
                sunk = true;
                let (first, second) = Clumps::sides(t.hit);
                let light = |i: usize| 1.0 / self.bodies[i].mass;
                let gives = light(second) + first.map_or(0.0, light);
                let share = spot.normal * (-spot.gap / gives);
                motion.paces[second].at += share * light(second);
                heat += self.gravity.dot(share);
                if let Some(i) = first {
                    motion.paces[i].at -= share * light(i);
                    heat -= self.gravity.dot(share);
                }
            }
            if !sunk {
                return Ok(heat);
            }
        }
        for t in touches {
            let spot = self.spot(&motion.paces, t.hit);
            if spot.gap < -SUNK * spot.reach || spot.gap.is_nan() {
                return Err(self.refuse(
                    "bodies pressed into each other faster than they can be parted, m",
                    -spot.gap,
                ));
            }
        }
        Ok(heat)
    }

    /// Every place the two bodies of a hit touch now, or the body and the wall, as contacts that
    /// have been given nothing. `came` is how the surfaces move past each other there.
    fn along_with(&self, paces: &[Pace], hit: Hit, h: f64) -> Vec<Touch> {
        let every: Vec<Hit> = match hit {
            Hit::Pair((i, _), (j, _)) => (0..self.bodies[i].count())
                .flat_map(|k| (0..self.bodies[j].count()).map(move |l| Hit::Pair((i, k), (j, l))))
                .collect(),
            Hit::Wall((i, _), w) => (0..self.bodies[i].count())
                .map(|k| Hit::Wall((i, k), w))
                .collect(),
        };
        let mut found = Vec::new();
        for other in every {
            let mut t = self.touch(paces, other, h);
            let near = NEAR * self.slow(paces, other, h) * h + 2.0 * t.spot.slack;
            if other == hit || t.spot.gap <= near {
                (t.came, _) = self.rate(paces, other, &t.spot);
                found.push(t);
            }
        }
        found
    }

    /// The impulses at several places at once that leave each parting at no less than `part` times
    /// the speed it closed at, and where one is given, at that. As [`coulomb`] has it for one
    /// place, taken in turn and round again: a grip is never more than its load allows then, which
    /// [`Clumps::settle`] gives up on where contacts that last chase each other round.
    /// Nothing if they have not settled in all that time.
    fn solved(
        &self,
        was: &[Pace],
        group: &[Touch],
        part: f64,
        rubs: bool,
        noise: f64,
    ) -> Option<(Vec<Pace>, Vec<Touch>)> {
        let mut paces = was.to_vec();
        let mut touches = group.to_vec();
        self.ready(&mut paces, &mut touches);
        let mut met: f64 = 0.0;
        for t in &mut touches {
            t.aim = -part * t.came.dot(t.spot.normal);
            met = met.max(-t.came.dot(t.spot.normal));
        }
        for sweep in 0..SWEEPS {
            let mut worst = 0.0;
            let ease = if sweep < PATIENCE { 1.0 } else { 0.7 };
            for t in &mut touches {
                let n = t.spot.normal;
                let flat = |v: DVec3| v - n * v.dot(n);
                let (slide, _) = self.rate(&paces, t.hit, &t.spot);
                let load = (t.load + ease * (t.aim - slide.dot(n)) / t.parts).max(0.0);
                let mut more = n * (load - t.load);
                t.load = load;
                worst = f64::max(worst, more.length() * t.parts);
                if rubs && t.friction > 0.0 {
                    self.push(&mut paces, t.hit, &t.spot, more, DVec3::ZERO);
                    let (slide, _) = self.rate(&paces, t.hit, &t.spot);
                    let want = t.grip - flat(slide) / t.slides * ease;
                    let grip = want.clamp_length_max(t.friction * load);
                    more = grip - t.grip;
                    t.grip = grip;
                    worst = f64::max(worst, more.length() * t.slides);
                }
                self.push(&mut paces, t.hit, &t.spot, more, DVec3::ZERO);
            }
            let tired = sweep >= PATIENCE;
            if worst <= 0.1 * noise || (tired && worst <= STRUCK * met) {
                return Some((paces, touches));
            }
        }
        None
    }

    /// [`struck`], for a hit in several places at once. Nothing if it does not settle.
    fn struck_together(
        &self,
        was: &[Pace],
        group: &[Touch],
        e: f64,
        noise: f64,
    ) -> Option<(Vec<Pace>, Vec<Touch>)> {
        let newton = self.solved(was, group, e, true, noise)?;
        // Without friction it loses what it should, and with nothing given back it only loses.
        if e == 0.0 || group.iter().all(|t| t.friction == 0.0) {
            return Some(newton);
        }
        let (smooth, _) = self.solved(was, group, 0.0, false, noise)?;
        let scale = self.lost(was, &smooth);
        let least = (1.0 - e * e) * scale;
        if self.lost(was, &newton.0) >= least - 1e-13 * scale {
            return Some(newton);
        }
        let (mut paces, mut touches) = self.solved(was, group, 0.0, true, noise)?;
        for (p, w) in paces.iter_mut().zip(was) {
            p.velocity = w.velocity + (p.velocity - w.velocity) * (1.0 + e);
            p.whirl = w.whirl + (p.whirl - w.whirl) * (1.0 + e);
        }
        // Work is a parabola along the line from this one to Newton's, as it is for one place.
        let (mut a, mut b) = (0.0, 0.0);
        for ((c, p), q) in self.bodies.iter().zip(&paces).zip(&newton.0) {
            let way = Pace {
                velocity: q.velocity - p.velocity,
                whirl: q.whirl - p.whirl,
                ..*p
            };
            a += 0.5 * c.mass * way.velocity.length_squared();
            a += 0.5 * way.whirl.dot(c.spin_at(&way));
            b += c.mass * way.velocity.dot(p.velocity) + way.whirl.dot(c.spin_at(p));
        }
        let along = crossing(a, b, least - self.lost(was, &paces));
        for (p, q) in paces.iter_mut().zip(&newton.0) {
            p.velocity += (q.velocity - p.velocity) * along;
            p.whirl += (q.whirl - p.whirl) * along;
        }
        for (t, n) in touches.iter_mut().zip(&newton.1) {
            t.load = t.load * (1.0 + e) + (n.load - t.load * (1.0 + e)) * along;
            t.grip = t.grip * (1.0 + e) + (n.grip - t.grip * (1.0 + e)) * along;
        }
        Some((paces, touches))
    }

    /// Every place where body `i` could come to touch a body that is not `inside`, or a wall, in a
    /// hit that has `energy` in it and lasts no longer than the contact step. Where it began is one
    /// of them, `hit`, however slow it is, and so is wherever else the same two touch: how far off those
    /// are by rounding may be more than that.
    fn reached(
        &self,
        was: &[Pace],
        i: usize,
        inside: &[bool],
        energy: f64,
        hit: Hit,
    ) -> Vec<Touch> {
        // Two surfaces close no faster than with all of it in the one motion that closes them.
        let ease = |j: usize| {
            let c = &self.bodies[j];
            1.0 / c.mass + c.eases * c.reach * c.reach
        };
        let far = |ease: f64| (2.0 * energy * ease).sqrt() * self.step * SURELY;
        let mut hits = Vec::new();
        for (j, b) in self.bodies.iter().enumerate() {
            if inside[j] {
                continue;
            }
            let most = far(ease(i) + ease(j));
            let a = &self.bodies[i];
            let own = matches!(hit, Hit::Pair((p, _), (q, _)) if (p, q) == (i, j));
            if !own && (was[j].at - was[i].at).length() - a.reach - b.reach > most {
                continue;
            }
            for k in 0..a.count() {
                for l in 0..b.count() {
                    let hit = if i < j {
                        Hit::Pair((i, k), (j, l))
                    } else {
                        Hit::Pair((j, l), (i, k))
                    };
                    hits.push((hit, most));
                }
            }
        }
        for w in 0..self.walls.len() {
            hits.extend((0..self.bodies[i].count()).map(|k| (Hit::Wall((i, k), w), far(ease(i)))));
        }
        let mut found = Vec::new();
        for (other, most) in hits {
            let mut t = self.touch(was, other, self.step);
            if t.spot.gap > most {
                let same = match (other, hit) {
                    (Hit::Pair((a, _), (b, _)), Hit::Pair((c, _), (d, _))) => (a, b) == (c, d),
                    (Hit::Wall((a, _), v), Hit::Wall((c, _), w)) => (a, v) == (c, w),
                    _ => false,
                };
                if !same || t.spot.gap > 2.0 * t.spot.slack {
                    continue;
                }
                t.spot.gap = 0.0;
            }
            (t.came, _) = self.rate(was, other, &t.spot);
            found.push(t);
        }
        self.ready(&mut was.to_vec(), &mut found);
        found
    }

    /// How far apart the surfaces of a place are once its bodies have gone and turned by `gone`, and
    /// how fast they part going at `pace`. For two balls that is by where their middles are, since one
    /// that goes by the other keeps clear of it however far it goes along the first line between them.
    fn clear(
        &self,
        was: &[Pace],
        t: &Touch,
        gone: impl Fn(usize) -> (DVec3, DVec3),
        pace: impl Fn(usize) -> (DVec3, DVec3),
    ) -> (f64, f64) {
        match t.hit {
            Hit::Pair(a, b) => {
                let of = |(i, k): (usize, usize), by: (DVec3, DVec3)| {
                    by.0 + by.1.cross(was[i].facing * self.bodies[i].balls[k].0)
                };
                let start = t.spot.normal * (t.spot.reach + t.spot.gap);
                let apart = start + of(b, gone(b.0)) - of(a, gone(a.0));
                let long = apart.length();
                let rate = of(b, pace(b.0)) - of(a, pace(a.0));
                (long - t.spot.reach, rate.dot(apart) / long)
            }
            Hit::Wall(..) => {
                let (by, _) = Clumps::between(t.hit, &t.spot, gone);
                let (slide, _) = Clumps::between(t.hit, &t.spot, pace);
                (t.spot.gap + by.dot(t.spot.normal), slide.dot(t.spot.normal))
            }
        }
    }

    /// A hit between bodies that give, followed from when `hit` closes until nothing presses. Every
    /// body that something in it comes to press on is in it from then. The bodies stay where they
    /// are and only what the contacts give by is kept, since that is small.
    ///
    /// A place pushes back by its `law` for what it has given by, and coming out by the stiffer one
    /// for what is left of it, so that the work it gives back is `e^2` of what it took, or of what it
    /// took but for making a dent. At a restitution of nothing it holds with as much of the first as stops it, and gives none back.
    fn followed(&self, was: &[Pace], hit: Hit, give: Give) -> Result<Landed, Violation> {
        let answers = self.answers(was);
        let mut pace: Vec<(DVec3, DVec3)> = was
            .iter()
            .zip(&self.bodies)
            .map(|(p, c)| (p.velocity, c.spin_at(p)))
            .collect();
        // How far each has gone and turned. One that nothing has pressed goes on as it came.
        let came = pace.clone();
        let mut moved = vec![(DVec3::ZERO, DVec3::ZERO); was.len()];
        let mut inside = vec![false; was.len()];
        // A hit only lessens what all of them have, and no gap closes with more.
        let energy: f64 = (was.iter().zip(&self.bodies))
            .map(|(p, c)| {
                0.5 * c.mass * p.velocity.length_squared() + 0.5 * p.whirl.dot(c.spin_at(p))
            })
            .sum();

        /// How a place stands: when it could first be there, how far they were into each other when
        /// it came to be in the hit, whether they have met in it, how deep it has been and how deep
        /// its dent is, and how stiff it has been or was about to get.
        struct Press {
            law: Law,
            gives: f64,
            wakes: f64,
            fastest: f64,
            sunk: f64,
            deepest: f64,
            dent: f64,
            met: bool,
            depth: f64,
            stiff: f64,
            load: f64,
            grip: DVec3,
        }
        // Two that had closed before either was in this have a hit of their own to come. What they
        // sank by until now is not work that was done here.
        let press = |t: &Touch, now: f64, gap: f64| {
            let fastest = (2.0 * energy * t.parts).sqrt() * SURELY;
            Press {
                law: self.law(t.hit, give),
                gives: self.surface_at(t.hit).restitution,
                wakes: now + gap.max(0.0) / fastest,
                fastest,
                sunk: (-gap).max(0.0),
                deepest: 0.0,
                dent: 0.0,
                met: t.hit == hit,
                depth: 0.0,
                stiff: 0.0,
                load: 0.0,
                grip: DVec3::ZERO,
            }
        };
        let mut group: Vec<Touch> = Vec::new();
        let (first, second) = Clumps::sides(hit);
        for i in first.into_iter().chain([second]) {
            inside[i] = true;
            group.extend(self.reached(was, i, &inside, energy, hit));
        }
        let mut presses: Vec<Press> = Vec::with_capacity(group.len());
        for t in &mut group {
            presses.push(press(t, 0.0, t.spot.gap));
            if t.hit == hit {
                t.spot.gap = 0.0;
            }
        }

        // What each body adds to how readily the places it is pressed at part, and the most two
        // that touch have between them times how stiff they get. No swing of the whole is quicker
        // than that makes it.
        let mut eases = vec![0.0; was.len()];
        let ease = |eases: &mut [f64], t: &Touch| {
            let n = t.spot.normal;
            let mut one = |i: usize, arm: DVec3| {
                let turn = arm.cross(n);
                eases[i] += answers[i].light + turn.dot(answers[i].gives * turn);
            };
            let (first, second) = Clumps::sides(t.hit);
            one(second, t.spot.arms[1]);
            if let Some(i) = first {
                one(i, t.spot.arms[0]);
            }
        };
        let quickest = |eases: &[f64], group: &[Touch], presses: &[Press]| {
            let both = |t: &Touch| {
                let (first, second) = Clumps::sides(t.hit);
                eases[second] + first.map_or(0.0, |i| eases[i])
            };
            let met = group.iter().zip(presses).filter(|(_, p)| p.met);
            met.fold((0.0, 1.0), |(quick, share), (t, p)| {
                let back = if p.gives < DEAD { 1.0 } else { p.gives };
                (f64::max(quick, p.stiff * both(t)), f64::min(share, back))
            })
        };
        let mut still = 0.0;
        for t in &group {
            if t.hit == hit {
                still = STRUCK * -t.came.dot(t.spot.normal);
                ease(&mut eases, t);
            }
        }
        let mut time = 0.0;
        let mut on = Vec::with_capacity(group.len());
        let mut newly = Vec::new();
        for _ in 0..FOLLOWS {
            for (t, p) in group.iter().zip(&mut presses).filter(|(_, p)| p.met) {
                let (slide, _) = Clumps::between(t.hit, &t.spot, |i| pace[i]);
                let (by, _) = Clumps::between(t.hit, &t.spot, |i| moved[i]);
                let depth = (-t.spot.gap - by.dot(t.spot.normal)).max(0.0);
                let closing = (-slide.dot(t.spot.normal)).max(0.0);
                p.stiff = p.stiff.max(p.law.stiffest(depth, closing, t.parts));
            }
            let (quick, share) = quickest(&eases, &group, &presses);
            let period = std::f64::consts::TAU / quick.sqrt();
            let dt = period * (1.0 / FOLLOWED).min(share / RETURNS);
            // Where each is half way through the part.
            let half = |i: usize| {
                if inside[i] {
                    let (m, p) = (moved[i], pace[i]);
                    (m.0 + p.0 * (0.5 * dt), m.1 + p.1 * (0.5 * dt))
                } else {
                    let half = time + 0.5 * dt;
                    (came[i].0 * half, came[i].1 * half)
                }
            };
            newly.clear();
            for (n, (t, p)) in group.iter_mut().zip(&mut presses).enumerate() {
                if p.met || time + dt < p.wakes {
                    continue;
                }
                let (gap, rate) = self.clear(was, t, half, |i| pace[i]);
                // It goes this far either side of where it is half way through the part.
                let depth = -gap - p.sunk;
                if depth + 0.5 * dt * rate.abs() <= 0.0 {
                    p.wakes = time - depth / p.fastest;
                    continue;
                }
                if let (Give::Creep(_), Some(give)) = (give, self.give()) {
                    if -rate >= self.creep(t.hit) {
                        // This one does not creep, and what creeps is no reason to have it on a spring.
                        return self.followed(was, hit, give);
                    }
                }
                p.met = true;
                newly.push(n);
                // From here on by how far they go along the line they had.
                let (by, _) = Clumps::between(t.hit, &t.spot, half);
                t.spot.gap = -depth - by.dot(t.spot.normal);
            }
            for &n in &newly {
                let t = group[n];
                ease(&mut eases, &t);
                let (first, second) = Clumps::sides(t.hit);
                for i in first.into_iter().chain([second]) {
                    if inside[i] {
                        continue;
                    }
                    inside[i] = true;
                    moved[i] = (came[i].0 * time, came[i].1 * time);
                    for t in self.reached(was, i, &inside, energy, hit) {
                        let gone = |j: usize| {
                            if inside[j] {
                                moved[j]
                            } else {
                                (came[j].0 * time, came[j].1 * time)
                            }
                        };
                        let (gap, _) = self.clear(was, &t, gone, gone);
                        presses.push(press(&t, time, gap));
                        group.push(t);
                    }
                }
            }
            if !newly.is_empty() {
                // One so light may have come in that this part is too long for it.
                continue;
            }
            for (i, (m, p)) in moved.iter_mut().zip(&pace).enumerate() {
                if inside[i] {
                    m.0 += p.0 * (0.5 * dt);
                    m.1 += p.1 * (0.5 * dt);
                }
            }
            on.clear();
            for (n, (t, p)) in group.iter().zip(&mut presses).enumerate() {
                let before = std::mem::take(&mut p.load);
                let grip = std::mem::take(&mut p.grip);
                if !p.met {
                    continue;
                }
                let normal = t.spot.normal;
                let (by, _) = Clumps::between(t.hit, &t.spot, |i| moved[i]);
                let (slide, _) = Clumps::between(t.hit, &t.spot, |i| pace[i]);
                p.depth = -t.spot.gap - by.dot(normal);
                let either = 0.5 * dt * slide.dot(normal).abs();
                if p.depth > DEEP * self.smallest(t.hit) {
                    return Err(self.refuse(
                        "a hit sinks further into a contact than a tenth of the radius there, m; a \
                         stiffer one",
                        p.depth,
                    ));
                }
                let e = p.gives;
                if e < DEAD {
                    if p.depth > 0.0 && p.depth >= p.dent {
                        p.dent = p.dent.max(p.depth);
                        // From what it took to hold in the last part.
                        p.load = before.min(p.law.at(p.depth) * dt);
                        p.grip = grip.clamp_length_max(t.friction * p.load);
                        on.push(n);
                    }
                } else {
                    let into = p.law.over(p.depth, either);
                    let back = p.law.back(e, p.deepest).over(p.depth - p.dent, either);
                    if back >= into {
                        p.deepest = p.deepest.max(p.depth);
                        let left = p.law.left(p.depth);
                        p.dent = p.dent.max(p.depth - left + left * (1.0 - e * e));
                    }
                    let force = back.min(into);
                    if force > 0.0 {
                        p.load = force * dt;
                        if before > 0.0 {
                            p.grip = grip * (p.load / before);
                        }
                        on.push(n);
                    }
                }
                if let (true, Hit::Pair((a, k), (b, l))) = (p.load > 0.0, t.hit) {
                    let of = |i: usize, k: usize| {
                        moved[i].0 + moved[i].1.cross(was[i].facing * self.bodies[i].balls[k].0)
                    };
                    let by = of(b, l) - of(a, k);
                    let round = (by - normal * by.dot(normal)).length() / t.spot.reach;
                    if round > TURN {
                        return Err(self.refuse(
                            format!(
                                "bodies {a} and {b} go too far round each other while a hit lasts, \
                                 rad; stiffer contacts"
                            ),
                            round,
                        ));
                    }
                }
            }
            let kick = |pace: &mut [(DVec3, DVec3)], t: &Touch, j: DVec3| {
                let mut one = |i: usize, arm: DVec3, j: DVec3| {
                    pace[i].0 += j * answers[i].light;
                    pace[i].1 += answers[i].gives * arm.cross(j);
                };
                let (first, second) = Clumps::sides(t.hit);
                one(second, t.spot.arms[1], j);
                if let Some(i) = first {
                    one(i, t.spot.arms[0], -j);
                }
            };
            for &n in &on {
                let j = group[n].spot.normal * presses[n].load + presses[n].grip;
                kick(&mut pace, &group[n], j);
            }
            let holds = on.iter().any(|&n| presses[n].gives < DEAD);
            for _ in 0..if holds { PATIENCE } else { RUBS } {
                let mut worst: f64 = 0.0;
                for &n in &on {
                    let (t, p) = (&group[n], &mut presses[n]);
                    let normal = t.spot.normal;
                    if p.gives < DEAD {
                        let (slide, _) = Clumps::between(t.hit, &t.spot, |i| pace[i]);
                        let load = (p.load - slide.dot(normal) / t.parts)
                            .clamp(0.0, p.law.at(p.depth) * dt);
                        kick(&mut pace, t, normal * (load - p.load));
                        worst = worst.max((load - p.load).abs() * t.parts);
                        p.load = load;
                    }
                    if t.friction > 0.0 {
                        let (slide, _) = Clumps::between(t.hit, &t.spot, |i| pace[i]);
                        let flat = slide - normal * slide.dot(normal);
                        let want = p.grip - flat / t.slides;
                        let grip = want.clamp_length_max(t.friction * p.load);
                        kick(&mut pace, t, grip - p.grip);
                        worst = worst.max((grip - p.grip).length() * t.slides);
                        p.grip = grip;
                    }
                }
                // What is left is in how they go, and the next part answers it.
                if worst <= 0.1 * still {
                    break;
                }
            }
            for &n in &on {
                group[n].load += presses[n].load;
                group[n].grip += presses[n].grip;
            }
            time += dt;
            // Longer than this it is no hit, since gravity would do more in it than there is to a
            // landing. A heap may go on pressing here and there for long after, and where no
            // place does so harder than a landing would, they are lying on each other.
            let over = time > self.step;
            let hard = |n: &usize| {
                let (t, p) = (&group[*n], &presses[*n]);
                let least = match give {
                    Give::Stiffness(_) => 0.0,
                    _ => self.creep(t.hit),
                };
                let slow = self.slow(was, t.hit, self.step).max(least);
                p.law.lands_at(p.load / dt, t.parts) > slow
            };
            if time.is_nan() || over && on.iter().any(hard) {
                return Err(self.refuse(
                    "a hit lasts longer than the contact step, s so far; stiffer contacts or a \
                     longer step",
                    time,
                ));
            }
            for (i, m) in moved.iter_mut().enumerate().filter(|(i, _)| inside[*i]) {
                m.0 += pace[i].0 * (0.5 * dt);
                m.1 += pace[i].1 * (0.5 * dt);
                // A ball by itself is the same however it has turned.
                if self.bodies[i].arm > 0.0 && m.1.length() > TURN {
                    return Err(self.refuse(
                        format!("body {i} turns too far while a hit lasts, rad; stiffer contacts"),
                        m.1.length(),
                    ));
                }
            }

            // With nothing to give back, a place presses for as long as it is still going in.
            let holding = |t: &Touch, p: &Press| {
                let (slide, _) = Clumps::between(t.hit, &t.spot, |i| pace[i]);
                let (by, _) = Clumps::between(t.hit, &t.spot, |i| moved[i]);
                let depth = -t.spot.gap - by.dot(t.spot.normal);
                depth >= p.dent && -slide.dot(t.spot.normal) > still
            };
            let presses_on = on.iter().any(|&n| presses[n].gives >= DEAD)
                || (group.iter().zip(&presses))
                    .any(|(t, p)| p.met && p.gives < DEAD && holding(t, p));
            if over || !presses_on {
                // By what was given in all, so that what the one lost the other has.
                let given = |group: &[Touch]| {
                    let mut paces = was.to_vec();
                    for t in group {
                        let j = t.spot.normal * t.load + t.grip;
                        self.push(&mut paces, t.hit, &t.spot, j, DVec3::ZERO);
                    }
                    paces
                };
                let mut paces = given(&group);
                let lossless = |(t, p): (&Touch, &Press)| {
                    p.gives == 1.0 && t.friction == 0.0 && !p.law.dented(p.deepest)
                };
                if group
                    .iter()
                    .zip(&presses)
                    .filter(|(_, p)| p.met)
                    .all(lossless)
                {
                    // Nothing here makes heat, and following it in parts makes a little, or less
                    // than none. Along the impulse the work is a parabola with
                    // nothing done at the start of it, and this is the other place where none is.
                    let (mut a, mut b) = (0.0, 0.0);
                    for ((c, p), q) in self.bodies.iter().zip(was).zip(&paces) {
                        let (dv, dl) = (q.velocity - p.velocity, q.whirl - p.whirl);
                        let way = Pace { whirl: dl, ..*p };
                        a += 0.5 * c.mass * dv.length_squared() + 0.5 * dl.dot(c.spin_at(&way));
                        b += c.mass * dv.dot(p.velocity) + dl.dot(c.spin_at(p));
                    }
                    // It is next to the whole of it. Where it is not, what was exchanged is less than
                    // the rounding of what there was, and that says nothing of where to put it.
                    let mend = -b / a;
                    if (mend - 1.0).abs() < MENDS {
                        for t in &mut group {
                            t.load *= mend;
                        }
                        paces = given(&group);
                    }
                }
                return Ok((paces, group));
            }
        }
        Err(self.refuse("a hit that goes on for ever, s so far", time))
    }

    /// Resolve one hit where the bodies are, returning the heat of it, and keep how far what it
    /// leaves them with can be out.
    fn blow(&self, motion: &mut Motion, hit: Hit, h: f64, noise: f64) -> Result<f64, Violation> {
        let was = motion.paces.clone();
        let heat = self.strike(motion, hit, h, noise)?;
        let changed = |i: &usize| {
            let (a, b) = (&was[*i], &motion.paces[*i]);
            a.velocity != b.velocity || a.whirl != b.whirl
        };
        let struck: Vec<usize> = (0..was.len()).filter(changed).collect();
        let doubt = (struck.iter())
            .map(|&i| f64::max(NOISE * self.bodies[i].rim(&was[i]), motion.doubt[i]))
            .fold(0.0, f64::max);
        for i in struck {
            motion.doubt[i] = doubt;
        }
        Ok(heat)
    }

    /// What [`Clumps::blow`] does to the bodies. Wherever else the same two touch is part of it.
    fn strike(&self, motion: &mut Motion, hit: Hit, h: f64, noise: f64) -> Result<f64, Violation> {
        let spot = self.spot(&motion.paces, hit);
        let (rate, _) = self.rate(&motion.paces, hit, &spot);
        let opening = rate.dot(spot.normal);
        if opening >= 0.0 || opening.is_nan() {
            return Ok(0.0);
        }
        let surface = self.surface_at(hit);
        if let Some(give) = self.give() {
            // So slow, one spring does for every contact of it, whatever they are made of. That is not
            // how unlike ones share a blow, but this is ten microns a second, for
            // 10 mm and a millisecond.
            let give = match give {
                Give::Modulus(_) | Give::Each if -opening < self.creep(hit) => {
                    let (answers, n) = (self.answers(&motion.paces), spot.normal);
                    let light = Clumps::yields(&answers, hit, &spot, n).dot(n);
                    let quick = SHORT * std::f64::consts::PI / self.step;
                    Give::Creep(quick * quick / light)
                }
                give => give,
            };
            let (paces, given) = self.followed(&motion.paces, hit, give)?;
            let was = std::mem::replace(&mut motion.paces, paces);
            self.book(motion, &given);
            motion.hits += 1;
            return Ok(self.lost(&was, &motion.paces));
        }
        let group = self.along_with(&motion.paces, hit, h);
        if group.len() > 1 {
            let e = surface.restitution;
            let answer = self.struck_together(&motion.paces, &group, e, noise);
            // One landing in some thousands does not settle, or one hit in fifty in a heap jammed by
            // friction. It is taken as if it touched here alone, and the rest are hits of their own.
            if let Some((paces, given)) = answer {
                let was = std::mem::replace(&mut motion.paces, paces);
                self.book(motion, &given);
                motion.hits += 1;
                return Ok(self.lost(&was, &motion.paces));
            }
        }
        let answers = self.answers(&motion.paces);
        let gives = DMat3::from_cols(
            Clumps::yields(&answers, hit, &spot, DVec3::X),
            Clumps::yields(&answers, hit, &spot, DVec3::Y),
            Clumps::yields(&answers, hit, &spot, DVec3::Z),
        );
        let impulse = struck(rate, spot.normal, gives, surface).map_err(|worst| {
            self.refuse(
                "a hit did not settle on whether it slides; m/s still being corrected",
                worst,
            )
        })?;
        let was = motion.paces.clone();
        self.push(&mut motion.paces, hit, &spot, impulse, DVec3::ZERO);
        if let Hit::Wall(_, w) = hit {
            motion.walls[w] -= impulse;
        }
        motion.hits += 1;
        Ok(self.lost(&was, &motion.paces))
    }
}

impl Motion {
    /// The closing speed at `hit` that is no more than rounding, where `noise` is for all of them.
    fn noise(&self, hit: Hit, noise: f64) -> f64 {
        let (first, second) = Clumps::sides(hit);
        let other = first.map_or(0.0, |i| self.doubt[i]);
        noise.max(self.doubt[second]).max(other)
    }
}

impl Touch {
    /// The moment it has been given besides its impulse.
    fn moment(&self) -> DVec3 {
        self.brake + self.spot.normal * self.drag
    }
}

/// The mean of what is over nothing of a depth that goes from `either` less than `middle` to as much
/// more. With the depth half way instead, feet that leave together but for the rounding of where
/// they are would leave a whole part of the hit apart, and turn the body.
fn pressed(middle: f64, either: f64) -> f64 {
    if middle >= either {
        middle
    } else if middle <= -either {
        0.0
    } else {
        (middle + either) * (middle + either) / (4.0 * either)
    }
}

/// The mean of the three halves power of what [`pressed`] has the mean of. It is a quotient of
/// differences of fifth powers of the roots, divided out so that nothing is lost where the two ends
/// are close.
fn pressed_round(middle: f64, either: f64) -> f64 {
    if middle <= -either {
        return 0.0;
    }
    let most = (middle + either).sqrt();
    if middle >= either {
        let least = (middle - either).sqrt();
        let (p, q) = (most * most, least * least);
        0.4 * (p * p + p * most * least + p * q + most * least * q + q * q) / (most + least)
    } else {
        let p = most * most;
        0.2 * p * p * most / either
    }
}

/// The impulse of a hit: `rate` is how the second surface moves past the first, `gives` how it
/// answers an impulse. The [module](self) says what is chosen, and an error is the correction
/// still being made when it gave up.
fn struck(rate: DVec3, normal: DVec3, gives: DMat3, surface: Surface) -> Result<DVec3, f64> {
    let e = surface.restitution;
    let closing = -rate.dot(normal);
    let newton = coulomb(rate, normal, gives, e * closing, surface.friction)?;
    if surface.friction == 0.0 {
        return Ok(newton);
    }
    // Less than nothing is a loss. The least there may be is that of the hit without friction.
    let work = |j: DVec3| j.dot(rate) + 0.5 * j.dot(gives * j);
    let scale = closing * closing / normal.dot(gives * normal);
    let least = -0.5 * (1.0 - e * e) * scale;
    let over = work(newton) - least;
    if over <= 1e-13 * scale {
        return Ok(newton);
    }
    let safe = coulomb(rate, normal, gives, 0.0, surface.friction)? * (1.0 + e);
    // Work is a parabola along the line from the one to the other, below the least at `safe` and
    // above it at `newton`, so it crosses once.
    let way = newton - safe;
    let a = 0.5 * way.dot(gives * way);
    let b = way.dot(rate + gives * safe);
    Ok(safe + way * crossing(a, b, work(safe) - least))
}

/// Where between 0 and 1 `a s^2 + b s + c` comes up to nothing, with `a` above it and `c` below. At
/// 0 if `c` is not.
fn crossing(a: f64, b: f64, c: f64) -> f64 {
    if c >= 0.0 {
        return 0.0;
    }
    let root = (b * b - 4.0 * a * c).sqrt();
    let along = if b >= 0.0 {
        -2.0 * c / (b + root)
    } else {
        (root - b) / (2.0 * a)
    };
    along.clamp(0.0, 1.0)
}

/// The impulse that leaves the two parting at `after`, with as much friction as stops them sliding
/// or as there is, against the way they slide when it is over.
fn coulomb(
    rate: DVec3,
    normal: DVec3,
    gives: DMat3,
    after: f64,
    friction: f64,
) -> Result<DVec3, f64> {
    let flat = |v: DVec3| v - normal * v.dot(normal);
    let parts = normal.dot(gives * normal);
    let alone = normal * ((after - rate.dot(normal)) / parts);
    if friction == 0.0 {
        return Ok(alone);
    }
    let sticks = gives.inverse() * (normal * after - rate);
    let load = sticks.dot(normal);
    if load >= 0.0 && flat(sticks).length() <= friction * load {
        return Ok(sticks);
    }
    let (p, q) = normal.any_orthonormal_pair();
    let (gp, gq) = (gives * p, gives * q);
    let (a, b, c) = (gp.dot(p), gq.dot(q), gp.dot(q));
    let slides = 0.5 * (a + b + ((a - b) * (a - b) + 4.0 * c * c).sqrt());
    let speed = rate.length();
    let mut impulse = alone;
    let mut worst = f64::INFINITY;
    for round in 0..SWEEPS {
        // A push that turns the bodies so as to press harder can chase itself. Going part of the
        // way finds the same place.
        let ease = if round < PATIENCE { 1.0 } else { 0.1 };
        let now = rate + gives * impulse;
        let was = impulse;
        let load = (impulse.dot(normal) + ease * (after - now.dot(normal)) / parts).max(0.0);
        let mut grip = flat(impulse);
        let now = rate + gives * (normal * load + grip);
        let want = grip - flat(now) / slides;
        let most = friction * load;
        let held = if want.length() > most {
            want * (most / want.length())
        } else {
            want
        };
        grip += (held - grip) * ease;
        impulse = normal * load + grip;
        worst = (gives * (impulse - was)).length();
        if worst <= 1e-15 * speed {
            return Ok(impulse);
        }
    }
    if worst <= 1e-12 * speed {
        Ok(impulse)
    } else {
        Err(worst)
    }
}

/// Every ball of every body, in order, coloured by the speed of its middle.
impl Bodies for Clumps {
    fn count(&self) -> usize {
        self.bodies.iter().map(Clump::count).sum()
    }
    fn position(&self, i: usize) -> LengthVec {
        let (body, ball) = self.which(i);
        self.clump(body).ball(ball).position
    }
    fn value(&self, i: usize) -> f64 {
        let (body, ball) = self.which(i);
        self.clump(body).ball(ball).velocity.to_si().length()
    }
    fn value_unit(&self) -> &'static str {
        "m/s"
    }
    fn radius(&self, i: usize) -> Option<Length> {
        let (body, ball) = self.which(i);
        Some(Length::from_si(self.bodies[body].balls[ball].1))
    }
}

impl Clumps {
    /// Which body the `i`th ball of them all is in, and which of its balls it is.
    fn which(&self, i: usize) -> (usize, usize) {
        let mut left = i;
        for (body, c) in self.bodies.iter().enumerate() {
            if left < c.count() {
                return (body, left);
            }
            left -= c.count();
        }
        panic!("ball {i} of {}", Bodies::count(self));
    }
}

impl Domain for Clumps {
    fn name(&self) -> &str {
        &self.name
    }

    fn kind(&self) -> Kind {
        Kind::Evolving
    }

    /// None: a step of any length is divided into the stretches it was given and shorter ones.
    fn max_stable_dt(&self, _now: Time) -> Time {
        Time::from_si(f64::INFINITY)
    }

    /// March to the end of the step. One that is refused changes nothing.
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

    /// The mechanical energy the bodies hold, and their momentum where nothing outside takes any.
    fn ledger(&self) -> Ledger {
        let mut ledger = Ledger::new().with(quantity::ENERGY, self.now.unsettled);
        let alone = self.gravity == DVec3::ZERO && self.walls.is_empty();
        for (i, c) in self.bodies.iter().enumerate() {
            ledger.add(quantity::ENERGY, self.energy_of(i));
            if alone {
                let p = self.now.paces[i].velocity * c.mass;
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

    /// How many hits there have been, the mechanical energy the bodies have, and the heat their
    /// hits and rubbing have made of the rest.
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
mod tests;
