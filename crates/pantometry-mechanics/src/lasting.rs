//! Contacts that last, for [`HardSpheres`](crate::HardSpheres): how hard balls that stay
//! together press on each other.
//!
//! A contact is given its impulse in two halves, one as a stretch of time opens and one as it
//! closes, and between them every ball falls freely. That keeps the relative motion linear, so
//! the hits inside the stretch are still found exactly. The opening half is what brings the gap
//! to nothing at the end; the closing half is what stops the two there. For a ball on a flat
//! floor the halves are `m g h / 2` each and the answer is exact; where the direction of the
//! contact turns, the error is second order in the stretch.
//!
//! The impulses are found one contact at a time, over and over (projected Gauss-Seidel). None
//! may pull, none may rub harder than its friction times what presses it, and none may resist
//! rolling, or spinning on the spot, harder than its resistance to that times the same.

use glam::DVec3;
use pantometry_units::VelocityVec;

use crate::collision::Sphere;

/// How many times round the contacts before giving up.
const SWEEPS: usize = 20_000;

/// How many times round before less than the finest answer will do, and what will do is let grow
/// in proportion to the times round from there.
///
/// Some loads are not decided by anything: where friction holds a ball in a corner they can go
/// round, one wall against the other, with the ball as still as before. Others are and take for
/// ever: balls jammed in a line from wall to wall are a strut about to buckle, and it takes a
/// hundred times their weight to stop the last of a sideways drift. Either is a solve that has
/// finished with the balls and not with the loads.
const PATIENCE: usize = 200;

/// What two things touch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Hit {
    /// Two balls, the lower index first.
    Pair(usize, usize),
    /// A ball and a wall.
    Wall(usize, usize),
}

impl Hit {
    /// The ball, or the first of the two.
    pub(crate) fn ball(self) -> usize {
        match self {
            Hit::Pair(i, _) | Hit::Wall(i, _) => i,
        }
    }
}

/// One contact and what it has been given.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Touch {
    pub hit: Hit,
    /// Unit vector towards the ball that takes `+` the impulse: the second of a pair, or the one
    /// on the wall.
    pub normal: DVec3,
    /// Centre to centre for a pair, unused for a wall.
    pub apart: DVec3,
    /// Gap between the surfaces now, m.
    pub gap: f64,
    /// The gap the opening half is to leave, m.
    pub keep: f64,
    /// The two radii together, or the one.
    pub reach: f64,
    /// How far a unit impulse along the normal parts them, 1/kg.
    pub gives: f64,
    /// How far a unit impulse across it slides them, which counts the turning too, 1/kg.
    pub slides: f64,
    pub friction: f64,
    /// How far a unit moment, about any axis, turns the two against each other, 1/(kg m^2).
    pub turns: f64,
    /// The most moment against rolling, for each newton pressing them together, m.
    pub rolling: f64,
    /// And the most against spinning on the spot, for each newton, m.
    pub spinning: f64,
    /// Relative acceleration, which is gravity at a wall and nothing between two balls.
    pub pull: DVec3,
    /// Given earlier in this stretch and not to be taken back.
    pub before: f64,
    pub before_grip: DVec3,
    pub before_brake: DVec3,
    pub before_drag: f64,
    /// How much of the stretch was left when the two came together, s.
    pub since: f64,
    /// Given by the solve in hand, along the normal and across it, N·s.
    pub load: f64,
    pub grip: DVec3,
    /// And the moment against rolling, N·m·s.
    pub brake: DVec3,
    /// And the moment about the normal, against spinning on the spot, N·m·s.
    pub drag: f64,
}

/// What a contact has been given: along the normal, across it, against rolling, and about the
/// normal against spinning.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Given {
    pub load: f64,
    pub grip: DVec3,
    pub brake: DVec3,
    pub drag: f64,
}

impl Given {
    /// The same on a contact that has turned to face along `normal`.
    pub(crate) fn across(self, normal: DVec3) -> Given {
        let flat = |v: DVec3| v - normal * v.dot(normal);
        Given {
            load: self.load,
            grip: flat(self.grip),
            brake: flat(self.brake),
            drag: self.drag,
        }
    }
}

/// Which half is being found.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Half {
    /// `left` seconds of the stretch are still to be flown.
    Opening {
        left: f64,
    },
    Closing,
}

impl Touch {
    /// The velocity of the second surface past the first at the contact.
    fn rate(&self, balls: &[Sphere]) -> (DVec3, DVec3) {
        let (first, second) = match self.hit {
            Hit::Pair(i, j) => (Some(&balls[i]), &balls[j]),
            Hit::Wall(i, _) => (None, &balls[i]),
        };
        let mut centres = second.velocity.to_si();
        let mut rim = second.spin * second.radius.to_si();
        if let Some(a) = first {
            centres -= a.velocity.to_si();
            rim += a.spin * a.radius.to_si();
        }
        // `w x (-n r)` of the second less `w x (n r)` of the first.
        let u = centres - rim.cross(self.normal);
        (centres, u - self.normal * u.dot(self.normal))
    }

    fn push(&self, balls: &mut [Sphere], impulse: DVec3) {
        let mut one = |i: usize, impulse: DVec3, rim: DVec3| {
            let b = &mut balls[i];
            b.velocity += VelocityVec::from_si(impulse / b.mass.to_si());
            b.spin += rim.cross(impulse) * (b.radius.to_si() / b.inertia);
        };
        match self.hit {
            Hit::Pair(i, j) => {
                one(i, -impulse, self.normal);
                one(j, impulse, -self.normal);
            }
            Hit::Wall(i, _) => one(i, impulse, -self.normal),
        }
    }

    /// How fast the second turns against the first.
    fn turn(&self, balls: &[Sphere]) -> DVec3 {
        match self.hit {
            Hit::Pair(i, j) => balls[j].spin - balls[i].spin,
            Hit::Wall(i, _) => balls[i].spin,
        }
    }

    /// How fast the second rolls over the first: what they turn against each other, less the part
    /// about the normal, which is spinning on the spot.
    fn rolls(&self, balls: &[Sphere]) -> DVec3 {
        let turn = self.turn(balls);
        turn - self.normal * turn.dot(self.normal)
    }

    /// Turn the two against each other, moving neither.
    fn twist(&self, balls: &mut [Sphere], moment: DVec3) {
        match self.hit {
            Hit::Pair(i, j) => {
                balls[i].spin -= moment / balls[i].inertia;
                balls[j].spin += moment / balls[j].inertia;
            }
            Hit::Wall(i, _) => balls[i].spin += moment / balls[i].inertia,
        }
    }

    /// How much faster the two have to part, m/s: negative when they part too fast already.
    fn short(&self, centres: DVec3, half: Half) -> f64 {
        match half {
            Half::Closing => -centres.dot(self.normal),
            Half::Opening { left } => {
                let end = match self.hit {
                    Hit::Pair(..) => (self.apart + centres * left).length() - self.reach,
                    Hit::Wall(..) => {
                        self.gap + left * (centres + self.pull * (0.5 * left)).dot(self.normal)
                    }
                };
                (self.keep - end) / left
            }
        }
    }

    /// The sliding there should be once the half is given: none at the close, and at the opening
    /// what gravity will have taken away half way through the time they are together, so that
    /// they end where they began. That is the same whenever it is asked.
    fn aim(&self, half: Half) -> DVec3 {
        match half {
            Half::Closing => DVec3::ZERO,
            Half::Opening { left } => {
                (self.pull - self.normal * self.pull.dot(self.normal)) * (0.5 * self.since - left)
            }
        }
    }

    /// The sliding as the half begins, with gravity's part of it that of half way through the time
    /// they are together, as [`Touch::aim`] has it. By the close all of it has been given.
    fn came(&self, balls: &[Sphere], half: Half) -> DVec3 {
        let (_, sliding) = self.rate(balls);
        match half {
            Half::Opening { .. } => sliding,
            Half::Closing => {
                sliding
                    - (self.pull - self.normal * self.pull.dot(self.normal)) * (0.5 * self.since)
            }
        }
    }

    /// Everything the contact has been given in this stretch, with nothing left along the normal
    /// of what lies across it.
    pub(crate) fn total(&self) -> Given {
        Given {
            load: self.before + self.load,
            grip: self.before_grip + self.grip,
            brake: self.before_brake + self.brake,
            drag: self.before_drag + self.drag,
        }
    }
}

/// A resistance at its limit, `most`, where `left` is the motion there would be without it and
/// `came` what there was as the half began.
///
/// Against their mean, which is what it works against. The other impulses move the ball in the
/// same half, so the motion it leaves is a quarter of a stretch late, and against that a ball that
/// curls is out in the first order. One that turns back has no mean to speak of, and the cosine
/// drops what it came with. It never gives energy: the mean is at least as long as `left`.
pub(crate) fn against(left: DVec3, came: DVec3, most: f64) -> DVec3 {
    let sizes = came.length() * left.length();
    let alike = if sizes > 0.0 {
        (came.dot(left) / sizes).max(0.0)
    } else {
        0.0
    };
    let mean = left + came * alike;
    mean * (-most / mean.length())
}

/// Find the impulses, starting from the ones the touches hold, and give them to the balls.
///
/// It goes on until no correction is above `fine`, or, past [`PATIENCE`], above `enough`, which
/// grows with the times round. The answer is the heat, which is minus the work the impulses did, or the correction still being
/// made when it gave up.
pub(crate) fn press(
    balls: &mut [Sphere],
    touches: &mut [Touch],
    half: Half,
    fine: f64,
    enough: f64,
) -> Result<f64, f64> {
    if touches.is_empty() {
        return Ok(0.0);
    }
    let was: Vec<(DVec3, DVec3)> = balls.iter().map(|b| (b.velocity.to_si(), b.spin)).collect();
    let came: Vec<(DVec3, DVec3)> = touches
        .iter()
        .map(|t| (t.came(balls, half), t.rolls(balls)))
        .collect();
    for t in touches.iter() {
        t.push(balls, t.normal * t.load + t.grip);
        if t.rolling > 0.0 {
            t.twist(balls, t.brake);
        }
        if t.spinning > 0.0 {
            t.twist(balls, t.normal * t.drag);
        }
    }
    let mut worst = f64::INFINITY;
    let mut settled = false;
    // What friction may reach at each contact. It follows the load, and at once to begin with.
    let mut limits: Vec<f64> = touches
        .iter()
        .map(|t| t.friction * (t.before + t.load))
        .collect();
    let mut brakes: Vec<f64> = touches
        .iter()
        .map(|t| t.rolling * (t.before + t.load))
        .collect();
    let mut drags: Vec<f64> = touches
        .iter()
        .map(|t| t.spinning * (t.before + t.load))
        .collect();
    for sweep in 0..SWEEPS {
        worst = 0.0;
        // Limits that jump with every load can chase the loads round for ever, and did, in a tray
        // of forty-eight. Ones that stand still leave a convex problem, which settles, and they
        // are then the loads of a solve that had all but finished. What a contact came with goes
        // the same way, since only against the motion left is a resistance convex.
        let follow = match sweep / PATIENCE {
            0 => 1.0,
            1 => 0.1,
            _ => 0.0,
        };
        let bounds = limits.iter_mut().zip(&mut brakes).zip(&mut drags);
        for ((t, came), ((limit, most), slowest)) in touches.iter_mut().zip(&came).zip(bounds) {
            let (centres, _) = t.rate(balls);
            let load = (t.load + t.short(centres, half) / t.gives).max(0.0);
            let more = load - t.load;
            t.load = load;
            t.push(balls, t.normal * more);
            worst = worst.max(more.abs() * t.gives);

            if t.friction > 0.0 {
                let (_, sliding) = t.rate(balls);
                let held = t.before_grip + t.grip;
                let left = sliding - t.aim(half) - held * t.slides;
                let mut grip = -left / t.slides;
                let behind = t.friction * (t.before + t.load) - *limit;
                *limit += follow * behind;
                let off = follow * behind.abs();
                if grip.length() > *limit {
                    grip = against(left, came.0 * follow, *limit);
                }
                let more = grip - held;
                t.grip += more;
                t.push(balls, more);
                // Friction repeats the rounding of the load as many times over as it is large.
                worst = worst.max((more.length() + off) * t.slides / t.friction.max(1.0));
            }

            if t.rolling > 0.0 {
                let held = t.before_brake + t.brake;
                let left = t.rolls(balls) - held * t.turns;
                let mut brake = -left / t.turns;
                let behind = t.rolling * (t.before + t.load) - *most;
                *most += follow * behind;
                let off = follow * behind.abs();
                if brake.length() > *most {
                    brake = against(left, came.1 * follow, *most);
                }
                let more = brake - held;
                t.brake += more;
                t.twist(balls, more);
                // As a speed of the rim, and a lever longer than the ball repeats the rounding of
                // the load as friction does.
                let lever = (t.rolling / t.reach).max(1.0);
                worst = worst.max((more.length() + off) * t.turns * t.reach / lever);
            }

            if t.spinning > 0.0 {
                // About one axis, so there is no direction to be late in, as there is in `against`.
                let held = t.before_drag + t.drag;
                let left = t.turn(balls).dot(t.normal) - held * t.turns;
                let behind = t.spinning * (t.before + t.load) - *slowest;
                *slowest += follow * behind;
                let off = follow * behind.abs();
                let more = (-left / t.turns).clamp(-*slowest, *slowest) - held;
                t.drag += more;
                t.twist(balls, t.normal * more);
                let lever = (t.spinning / t.reach).max(1.0);
                worst = worst.max((more.abs() + off) * t.turns * t.reach / lever);
            }
        }
        let tired = sweep as f64 / PATIENCE as f64;
        if worst <= fine || (tired >= 1.0 && worst <= enough * tired) {
            settled = true;
            break;
        }
    }
    if !settled {
        return Err(worst);
    }
    // Force times the mean of the speeds before and after, ball by ball: a difference of two
    // kinetic energies would be good only to the rounding of the whole.
    let mut work = 0.0;
    for (b, (v, spin)) in balls.iter().zip(was) {
        let now = b.velocity.to_si();
        work += 0.5 * b.mass.to_si() * (now - v).dot(now + v);
        work += 0.5 * b.inertia * (b.spin - spin).dot(b.spin + spin);
    }
    Ok(-work)
}

#[cfg(test)]
mod tests {
    use glam::DVec3;
    use pantometry_core::{Domain, Exchange};
    use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Time, VelocityVec};

    use super::{press, Half, Hit, Touch};
    use crate::{Ground, HardSpheres, Sphere, Surface, Wall, HEAT};

    const G: f64 = 9.80665;

    fn down() -> AccelerationVec {
        AccelerationVec::from_si(DVec3::Z * -G)
    }

    fn ball(m: f64, r: f64, at: DVec3) -> Sphere {
        Sphere::solid(Mass::kg(m), Length::m(r), LengthVec::from_si(at))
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
            let made = bus.take(HEAT);
            assert!(made >= 0.0, "a contact took heat in: {made}");
            heat += made;
        }
        heat
    }

    fn velocity(system: &HardSpheres, i: usize) -> DVec3 {
        system.ball(i).velocity.to_si()
    }

    fn position(system: &HardSpheres, i: usize) -> DVec3 {
        system.ball(i).position.to_si()
    }

    /// The same bits, whichever they are.
    fn digest(system: &HardSpheres) -> u64 {
        let mut digest = 0xcbf2_9ce4_8422_2325u64;
        for i in 0..system.count() {
            let b = system.ball(i);
            for part in [b.position.to_si(), b.velocity.to_si(), b.spin] {
                for x in part.to_array() {
                    digest = (digest ^ x.to_bits()).wrapping_mul(0x0000_0100_0000_01b3);
                }
            }
        }
        digest
    }

    /// Released on a slope a body rolls at `g sin / (1 + k)`, `k = I / m r^2`, if the friction is
    /// over `tan k / (1 + k)`, and slides at `g (sin - mu cos)` if it is under, heating by the
    /// friction times how far it slips. A thousandth either side of the boundary is enough to
    /// tell, and the step does not enter: nothing here turns the contact.
    #[test]
    fn a_ball_on_a_slope_rolls_or_slides_at_the_closed_forms() {
        let (m, r, t) = (0.2, 0.05, 1.0);
        let slope = 25f64.to_radians();
        let (sin, cos) = slope.sin_cos();
        let normal = DVec3::new(sin, 0.0, cos);
        let along = DVec3::new(cos, 0.0, -sin);
        let shapes: [fn(Mass, Length, LengthVec) -> Sphere; 3] =
            [Sphere::solid, Sphere::shell, Sphere::hoop];
        for (shape, k) in shapes.into_iter().zip([0.4, 2.0 / 3.0, 1.0]) {
            let boundary = slope.tan() * k / (1.0 + k);
            for over in [0.0, 0.5, 0.999, 1.001, 10.0] {
                for (h, steps) in [(1e-2, 1), (1e-3, 7)] {
                    let mu = boundary * over;
                    let surface = Surface::new(0.5, mu);
                    let at = LengthVec::from_si(normal * r);
                    let mut system = HardSpheres::new(
                        "slope",
                        &[shape(Mass::kg(m), Length::m(r), at)],
                        down(),
                        Surface::frictionless_elastic(),
                    )
                    .with_wall(plane(normal, 0.0, surface))
                    .with_contact_step(Time::s(h));
                    let heat = run(&mut system, t, steps);

                    let (a, slip) = if over > 1.0 {
                        (G * sin / (1.0 + k), 0.0)
                    } else {
                        let a = G * (sin - mu * cos);
                        (a, a - mu * G * cos / k)
                    };
                    let what = format!("k = {k:.2}, {over} of the boundary, h = {h}");
                    let v = velocity(&system, 0);
                    assert!((v - along * a * t).length() < 1e-12, "{what}: {v}");
                    let gone = position(&system, 0) - normal * r - along * (0.5 * a * t * t);
                    assert!(gone.length() < 1e-12, "{what}: out by {gone}");
                    let expected = mu * m * G * cos * 0.5 * slip * t * t;
                    assert!((heat - expected).abs() < 1e-12, "{what}: {heat} J");
                    // The slope carries what gravity gives and the ball does not keep.
                    let push = DVec3::Z * (-m * G * t) - v * m;
                    let took = system.impulse_on_wall(0);
                    assert!((took - push).length() < 1e-12, "{what}: {took}");
                    assert_eq!(system.hits(), 0, "{what}");
                }
            }
        }
    }

    /// Thrown along a floor without a spin a solid ball ends rolling at five sevenths of its
    /// speed, having lost two sevenths of its energy, whatever the friction and the step: its
    /// angular momentum about the line it runs along is not the floor's to change.
    #[test]
    fn a_thrown_ball_ends_rolling_at_five_sevenths() {
        let (m, r, v) = (0.2, 0.05, DVec3::new(2.4, 1.8, 0.0));
        for mu in [0.15, 0.6, 5.0] {
            for h in [1e-2, 7e-4] {
                let thrown = ball(m, r, DVec3::Z * r).with_velocity(VelocityVec::from_si(v));
                let mut system =
                    HardSpheres::new("floor", &[thrown], down(), Surface::new(0.0, 0.0))
                        .with_wall(Wall::new(Ground::floor(), Surface::new(0.5, mu)))
                        .with_contact_step(Time::s(h));
                let heat = run(&mut system, 1.0, 3);
                let got = velocity(&system, 0);
                assert!((got - v * (5.0 / 7.0)).length() < 1e-11, "{mu}, {h}: {got}");
                assert!((heat - m * 9.0 / 7.0).abs() < 1e-11, "{mu}, {h}: {heat} J");
                let rolls = DVec3::Z.cross(got) / r;
                assert!((system.ball(0).spin - rolls).length() < 1e-9);
            }
        }
        // Where it is does depend on both: it slides for 2 v / 7 mu g, and the step it takes hold
        // in is one of them.
        let (v, mu, h) = (3.0, 0.2, 1e-3);
        let slides = 2.0 * v / (7.0 * mu * G);
        let x = v * slides - 0.5 * mu * G * slides * slides + 5.0 / 7.0 * v * (1.0 - slides);
        let thrown = ball(m, r, DVec3::Z * r).with_velocity(VelocityVec::from_si(DVec3::X * v));
        let mut system = HardSpheres::new("floor", &[thrown], down(), Surface::new(0.0, 0.0))
            .with_wall(Wall::new(Ground::floor(), Surface::new(0.5, mu)))
            .with_contact_step(Time::s(h));
        run(&mut system, 1.0, 1);
        assert!((position(&system, 0).x - x).abs() < mu * G * h * h);
    }

    /// A ball let go near the top of one that stays put, on it for `t` seconds.
    fn over_another(mu: f64, h: f64, t: f64) -> HardSpheres {
        let (big, small, from) = (0.3, 0.1, 0.2f64);
        let at = DVec3::new(from.sin(), 0.0, from.cos()) * (big + small) + DVec3::Z * big;
        let mut system = HardSpheres::new(
            "over",
            &[ball(1e9, big, DVec3::Z * big), ball(1.0, small, at)],
            down(),
            Surface::new(0.0, mu),
        )
        .with_wall(Wall::new(Ground::floor(), Surface::new(0.0, 0.0)))
        .with_contact_step(Time::s(h));
        run(&mut system, t, 1);
        system
    }

    /// Sliding off a ball `v^2 = 2 g L (cos0 - cos)`, rolling off it ten sevenths of `g L` times
    /// the same. The contact turns all the way down, and halving the step quarters the error. It
    /// lets go where `v^2 = g L cos`: at two thirds of the cosine it started from, or ten
    /// seventeenths, and what it goes on with sideways says where that was.
    #[test]
    fn a_ball_leaves_another_where_the_closed_form_says() {
        let reach = 0.4;
        let start = 0.2f64.cos();
        for (mu, fall, leaves) in [(0.0, 2.0, 2.0 / 3.0), (1e4, 10.0 / 7.0, 10.0 / 17.0)] {
            let mut errors = Vec::new();
            for h in [4e-3, 2e-3, 1e-3] {
                let system = over_another(mu, h, 0.4);
                let apart = position(&system, 1) - position(&system, 0);
                assert!((apart.length() - reach).abs() < 1e-14, "it is still on it");
                let speed = (fall * G * reach * (start - apart.z / reach)).sqrt();
                errors.push(velocity(&system, 1).length() - speed);
            }
            for pair in errors.windows(2) {
                let ratio = pair[0] / pair[1];
                assert!(
                    (ratio - 4.0).abs() < 0.01,
                    "mu = {mu}: {ratio} of {errors:?}"
                );
            }
            assert!(errors[2].abs() < 3e-6, "mu = {mu}: {errors:?}");

            let cos = start * leaves;
            let sideways = (G * reach * cos).sqrt() * cos;
            for h in [2e-3, 5e-4] {
                let system = over_another(mu, h, 0.7);
                let apart = position(&system, 1) - position(&system, 0);
                assert!(apart.length() > reach + 1e-3, "it has let go");
                let error = (velocity(&system, 1).x / sideways - 1.0).abs();
                // Where in a step it lets go is as it falls, so the size is held and not a ratio.
                // Friction gives out a little before the load does, which costs an order.
                let most = if mu == 0.0 { 2.0 * h * h } else { 0.2 * h };
                assert!(error < most, "mu = {mu}, h = {h}: {error:e}");
            }
        }
    }

    /// Which ball is written down first is not physics: the one on top may be either.
    #[test]
    fn a_contact_is_the_same_from_either_side() {
        let (r, at) = (0.1, DVec3::new(0.3, 0.0, 0.1f64.sqrt() * 3.0));
        let at = at.normalize() * 2.0 * r + DVec3::Z * r;
        let (low, high) = (ball(0.4, r, DVec3::Z * r), ball(0.1, r, at));
        let go = |balls: [Sphere; 2]| {
            let grip = Surface::new(0.0, 0.8);
            let mut system = HardSpheres::new("two", &balls, down(), grip)
                .with_wall(Wall::new(Ground::floor(), grip))
                .with_contact_step(Time::ms(1.0));
            run(&mut system, 0.1, 1);
            system
        };
        let (one, other) = (go([low, high]), go([high, low]));
        for i in 0..2 {
            let (a, b) = (one.ball(i), other.ball(1 - i));
            assert!(a.spin.length() > 0.1, "ball {i} did not turn");
            assert!((a.position - b.position).to_si().length() < 1e-12);
            assert!((a.velocity - b.velocity).to_si().length() < 1e-11);
            assert!((a.spin - b.spin).length() < 1e-9);
        }
    }

    /// Hits elsewhere cut a contact step where they fall, and a ball rolling or sliding down a
    /// slope the while goes on at the closed form: it is asked for nothing it has not given.
    #[test]
    fn a_hit_elsewhere_does_not_disturb_a_contact() {
        let (m, r, t) = (0.2, 0.05, 0.5);
        let (sin, cos) = 25f64.to_radians().sin_cos();
        let normal = DVec3::new(sin, 0.0, cos);
        let along = DVec3::new(cos, 0.0, -sin);
        for (mu, a) in [(0.5, G * sin * 5.0 / 7.0), (0.05, G * (sin - 0.05 * cos))] {
            // Three in a row far above, falling with it: the one between goes to and fro.
            let up = normal * 50.0;
            let between = ball(m, r, up).with_velocity(VelocityVec::from_si(DVec3::Y * 7.0));
            let mut system = HardSpheres::new(
                "slope",
                &[
                    ball(1e6, r, up - DVec3::Y * 0.21),
                    ball(m, r, normal * r),
                    between,
                    ball(1e6, r, up + DVec3::Y * 0.21),
                ],
                down(),
                Surface::frictionless_elastic(),
            )
            .with_wall(plane(normal, 0.0, Surface::new(0.5, mu)))
            .with_contact_step(Time::ms(10.0));
            run(&mut system, t, 1);
            assert!(system.hits() > 10, "{}", system.hits());
            let v = velocity(&system, 1);
            assert!((v - along * a * t).length() < 1e-12, "mu = {mu}: {v}");
            let gone = position(&system, 1) - normal * r - along * (0.5 * a * t * t);
            assert!(gone.length() < 1e-12, "mu = {mu}: out by {gone}");
        }
    }

    /// Where a contact turns the solve can give the balls a little energy. It is never published
    /// as heat taken in, and the ledger says where it is.
    #[test]
    fn what_a_turning_contact_lends_is_in_the_books() {
        let r = 0.1;
        let at = DVec3::new(0.3, 0.0, 0.9).normalize() * 2.0 * r + DVec3::Z * r;
        let mut system = HardSpheres::new(
            "two",
            &[ball(0.4, r, DVec3::Z * r), ball(0.1, r, at)],
            down(),
            Surface::new(0.0, 0.0),
        )
        .with_wall(Wall::new(Ground::floor(), Surface::new(0.0, 0.0)))
        .with_contact_step(Time::ms(4.0));
        let energy = |s: &HardSpheres| {
            s.ledger()
                .get(pantometry_core::conserved::quantity::ENERGY)
                .unwrap()
        };
        let started = energy(&system);
        assert_eq!(started, system.mechanical_energy().to_si());
        let heat = run(&mut system, 0.12, 3);
        assert_eq!(heat, 0.0, "nothing rubs and nothing lands");
        let lent = system.mechanical_energy().to_si() - started;
        assert!(lent > 1e-8 && lent < 1e-4, "{lent:e} J");
        assert!((energy(&system) - started).abs() < 1e-14);
    }

    /// Two balls side by side with a third on top hold it only if the friction between them is
    /// over `tan 15`: each lower ball is turned by the one above and by the floor alike, so the
    /// two frictions are equal, and that fixes their ratio to the load.
    #[test]
    fn three_balls_stand_up_to_the_tangent_of_fifteen_degrees() {
        let (m, r, h) = (0.2, 0.05, 1e-3);
        let limit = 2.0 - 3f64.sqrt();
        let top = r * (1.0 + 3f64.sqrt());
        let pyramid = |mu: f64| {
            HardSpheres::new(
                "pyramid",
                &[
                    ball(m, r, DVec3::new(-r, 0.0, r)),
                    ball(m, r, DVec3::new(r, 0.0, r)),
                    ball(m, r, DVec3::new(0.0, 0.0, top)),
                ],
                down(),
                Surface::new(0.0, mu),
            )
            .with_wall(Wall::new(Ground::floor(), Surface::new(0.0, 1.0)))
            .with_contact_step(Time::s(h))
        };
        let mut stands = pyramid(limit * 1.001);
        let heat = run(&mut stands, 1.0, 3);
        assert!((position(&stands, 2) - DVec3::Z * top).length() < 1e-13);
        for i in 0..3 {
            assert!(velocity(&stands, i).length() < 1e-13);
        }
        assert!(heat < 1e-13, "{heat}");
        let push = stands.impulse_on_wall(0);
        assert!((push + DVec3::Z * 3.0 * m * G).length() < 1e-12, "{push}");

        let mut falls = pyramid(limit * 0.999);
        run(&mut falls, 1.0, 3);
        let sunk = top - position(&falls, 2).z;
        assert!(sunk > 1e-4, "it only sank {sunk:e} m");
    }

    /// Dropped, a ball bounces, stops, and stays: all it fell is heat, it lies on the floor, and
    /// from then on the floor carries its weight. The bounces that stop are the slow
    /// ones, so up to there it is the ball that has no contact step.
    #[test]
    fn a_dropped_ball_comes_to_rest() {
        let (m, r, up, e) = (0.1, 0.02, 0.5, 0.5);
        let make = || {
            HardSpheres::new(
                "drop",
                &[ball(m, r, DVec3::Z * (r + up))],
                down(),
                Surface::frictionless_elastic(),
            )
            .with_wall(Wall::new(Ground::floor(), Surface::new(e, 0.3)))
        };
        // T (1 + 2 e / (1 - e)) is when the bounces run out.
        let stops = (2.0 * up / G).sqrt() * 3.0;
        let mut rests = make().with_contact_step(Time::ms(1.0));
        let mut heat = run(&mut rests, 0.9 * stops, 1);
        let mut bounces = make();
        run(&mut bounces, 0.9 * stops, 1);
        assert_eq!(rests.hits(), bounces.hits());
        assert!((position(&rests, 0) - position(&bounces, 0)).length() < 1e-12);

        heat += run(&mut rests, 1.0, 2);
        let lying = position(&rests, 0).z - r;
        assert!(lying.abs() < 1e-9, "{lying:e}");
        assert!((heat - m * G * up).abs() < 1e-9, "{heat} J");
        assert!((heat - rests.dissipated_energy().to_si()).abs() < 1e-14);
        let before = rests.impulse_on_wall(0);
        assert!(run(&mut rests, 1.0, 2) < 1e-13);
        let push = rests.impulse_on_wall(0) - before;
        assert!((push + DVec3::Z * m * G).length() < 1e-12, "{push}");
        // Each hit comes half as fast as the last, from sqrt(2 g h) down to something between
        // `g h` and twice that of the contact step.
        let slow = G * 1e-3;
        let last = (2.0 * G * up).sqrt() * 0.5f64.powi(rests.hits() as i32);
        assert!(0.5 * slow < last && last < 2.0 * slow, "{last}");
    }

    /// A cradle standing on a slippery floor lets out as many as went in: the hits come inside a
    /// contact step, between balls the floor is holding up all the while.
    #[test]
    fn a_row_on_a_floor_passes_a_blow_along() {
        let (r, v) = (0.01, 1.7);
        for thrown in 1..=3usize {
            let balls: Vec<Sphere> = (0..5)
                .map(|i| {
                    let x = 2.0 * r * i as f64;
                    if i < thrown {
                        ball(0.05, r, DVec3::new(x - 0.03, 0.0, r))
                            .with_velocity(VelocityVec::from_si(DVec3::X * v))
                    } else {
                        ball(0.05, r, DVec3::new(x, 0.0, r))
                    }
                })
                .collect();
            let mut row = HardSpheres::new("row", &balls, down(), Surface::frictionless_elastic())
                .with_wall(Wall::new(Ground::floor(), Surface::new(1.0, 0.0)))
                .with_contact_step(Time::ms(1.0));
            run(&mut row, 0.1, 1);
            assert_eq!(row.hits() as usize, thrown * (5 - thrown));
            for i in 0..5 {
                let expected = if i >= 5 - thrown { v } else { 0.0 };
                let got = velocity(&row, i);
                assert!((got - DVec3::X * expected).length() < 1e-12, "{i}: {got}");
                let up = position(&row, i).z - r;
                assert!(
                    up.abs() < 1e-9,
                    "{thrown} in: {i} is {up:e} m off the floor"
                );
            }
        }
    }

    /// Eighteen balls of three sizes and masses, over a square tray.
    fn tray(surface: Surface, lever: Length, h: f64) -> HardSpheres {
        tray_of(surface, lever, Length::ZERO, h)
    }

    /// And with a resistance to spinning, at the walls and between the balls alike.
    fn tray_of(surface: Surface, lever: Length, spin: Length, h: f64) -> HardSpheres {
        let mut balls = Vec::new();
        for i in 0..18usize {
            let nudge = ((i * 29) % 17) as f64 / 17.0 - 0.5;
            balls.push(ball(
                [0.1, 0.4, 0.2][i % 3],
                [0.05, 0.045, 0.04][(i / 2) % 3],
                DVec3::new(
                    0.06 + 0.11 * (i % 3) as f64 + 0.015 * nudge,
                    0.06 + 0.11 * (i / 3 % 3) as f64 - 0.015 * nudge,
                    0.1 + 0.12 * (i / 9) as f64,
                ),
            ));
        }
        let resists = |wall: Wall| {
            wall.with_rolling_resistance(lever)
                .with_spinning_resistance(spin)
        };
        let mut system = HardSpheres::new("tray", &balls, down(), surface)
            .with_wall(resists(Wall::new(Ground::floor(), surface)))
            .with_rolling_resistance(lever)
            .with_spinning_resistance(spin)
            .with_contact_step(Time::s(h));
        for axis in [DVec3::X, DVec3::Y] {
            system = system
                .with_wall(resists(plane(axis, 0.0, surface)))
                .with_wall(resists(plane(-axis, -0.34, surface)));
        }
        system
    }

    /// Poured into a tray they come to lie still, none inside another or a wall, what they lost is
    /// the heat, and floor and walls carry what they weigh between them.
    #[test]
    fn a_heap_settles_and_weighs_what_its_balls_do() {
        let kinds = [
            (0.0, 0.5, 0.0, 0.0),
            (0.6, 0.0, 0.0, 0.0),
            (0.4, 0.3, 0.0, 0.0),
            (0.2, 1.0, 0.0, 0.0),
            (0.4, 0.3, 2e-3, 0.0),
            (0.0, 0.0, 2e-3, 0.0),
            (0.4, 0.3, 2e-3, 1e-3),
            (0.4, 0.3, 0.0, 1e-3),
        ];
        for (e, mu, lever, spin) in kinds {
            let (rolls, spins) = (Length::m(lever), Length::m(spin));
            let mut heap = tray_of(Surface::new(e, mu), rolls, spins, 2e-3);
            let weight: f64 = (0..18).map(|i| heap.ball(i).mass.to_si() * G).sum();
            let energy = |s: &HardSpheres| {
                s.ledger()
                    .get(pantometry_core::conserved::quantity::ENERGY)
                    .unwrap()
            };
            let started = energy(&heap);
            let pushed = |s: &HardSpheres| (0..5).map(|w| s.impulse_on_wall(w).z).sum::<f64>();
            let mut heat = 0.0;
            for _ in 0..4 {
                heat += run(&mut heap, 0.5, 5);
                for i in 0..18 {
                    let (a, r) = (position(&heap, i), heap.ball(i).radius.to_si());
                    let inside = [a.x, a.y, a.z, 0.34 - a.x, 0.34 - a.y];
                    for room in inside {
                        assert!(room - r > -1e-9, "ball {i} is {:e} m out", r - room);
                    }
                    for j in 0..i {
                        let gap = (a - position(&heap, j)).length();
                        let gap = gap - r - heap.ball(j).radius.to_si();
                        assert!(gap > -1e-9, "{i} is {gap:e} m into {j}");
                    }
                }
            }
            let what = format!("e = {e}, mu = {mu}, levers = {lever} and {spin}");
            let lost = started - energy(&heap);
            assert!(
                (lost - heat).abs() < 1e-11 * started,
                "{what}: {lost}, {heat}"
            );
            assert!(heat > 0.3 * started, "{what}: {heat} of {started}");
            // By the momentum they still have, which is what they have not come to rest from.
            let momentum =
                |s: &HardSpheres| -> f64 { (0..18).map(|i| s.ball(i).momentum().to_si().z).sum() };
            let (p0, j0, f0) = (momentum(&heap), pushed(&heap), heap.impulse_on_wall(0).z);
            run(&mut heap, 0.5, 5);
            let force = -(pushed(&heap) - j0) / 0.5;
            let owed = (momentum(&heap) - p0) / 0.5;
            // Friction at the walls may hold some of it up or, wedged, pull a little down. Asked for
            // what it cannot do it winds the loads up, and in a heap of forty-eight the floor bore
            // four times the weight.
            let floor = -(heap.impulse_on_wall(0).z - f0) / 0.5;
            assert!(floor < 1.1 * weight, "{what}: the floor bears {floor}");
            if mu == 0.0 {
                assert!((floor / weight - 1.0).abs() < 1e-6, "{what}: {floor}");
            }
            // What the solve made up is not heat, so the books balance over it and do not show it.
            let made = heap.mechanical_energy().to_si() - energy(&heap);
            assert!(made < 1e-6 * started, "{what}: {made:e} J from nowhere");
            // A contact dropped as the step closes leaves a ball that lies there at `g h / 2`.
            let lying = |i: &usize| position(&heap, *i).z - heap.ball(*i).radius.to_si() < 1e-9;
            let on_floor: Vec<usize> = (0..18).filter(lying).collect();
            assert!(on_floor.len() >= 5, "{what}: {on_floor:?}");
            for i in on_floor {
                let v = velocity(&heap, i).z;
                assert!(v.abs() < 1e-9, "{what}: ball {i} lies there at {v:e} m/s");
            }
            assert!(
                (force - owed - weight).abs() < 1e-10 * weight,
                "{what}: {force}"
            );
            assert!(
                (force / weight - 1.0).abs() < 1e-3,
                "{what}: {force} of {weight}"
            );
        }
    }

    /// Without gravity nothing presses, so nothing lasts, and the contact step changes no bit.
    #[test]
    fn without_gravity_a_contact_step_is_nothing() {
        let make = || {
            let mut balls = vec![ball(0.1, 0.01, DVec3::new(-0.05, 0.003, 0.0))
                .with_velocity(VelocityVec::from_si(DVec3::X * 2.0))];
            balls.extend((0..5).map(|i| ball(0.1, 0.01, DVec3::X * (0.02 * f64::from(i)))));
            HardSpheres::new("row", &balls, AccelerationVec::ZERO, Surface::new(0.7, 0.3))
        };
        let (mut plain, mut stepped) = (make(), make().with_contact_step(Time::ms(1.0)));
        run(&mut plain, 0.5, 3);
        run(&mut stepped, 0.5, 3);
        assert!(plain.hits() > 4);
        assert_eq!(digest(&plain), digest(&stepped));
    }

    /// `+ - * /` and `sqrt`, whatever holds the balls apart, and a step taken again from a
    /// checkpoint is the same step: the contacts it starts from are part of what is kept.
    #[test]
    fn a_heap_is_the_same_bits_everywhere_and_again() {
        for (lever, pinned) in [(0.0, 0x2c24_cb82_98ba_aab5), (2e-3, 0x861b_2331_caaf_7808)] {
            let mut heap = tray(Surface::new(0.4, 0.3), Length::m(lever), 2e-3);
            run(&mut heap, 0.4, 2);
            heap.checkpoint();
            run(&mut heap, 0.1, 1);
            let once = digest(&heap);
            heap.restore();
            run(&mut heap, 0.1, 1);
            assert_eq!(digest(&heap), once);
            assert_eq!(once, pinned, "{lever}: {once:#018x}");
        }
    }

    /// A contact step long enough to carry one ball through another is refused: where two balls
    /// are at its end would not say that they had met.
    #[test]
    fn a_contact_step_long_enough_to_pass_through_a_ball_is_refused() {
        let make = |h: f64| {
            let r = 0.01;
            let fast = ball(1.0, r, DVec3::ZERO)
                .with_velocity(VelocityVec::from_si(DVec3::X * (0.9 * G * h)));
            HardSpheres::new(
                "through",
                &[
                    ball(1.0, 1.0, DVec3::Y * 9.0),
                    fast,
                    ball(1.0, r, DVec3::X * 2.0002 * r),
                ],
                down(),
                Surface::new(0.0, 0.0),
            )
            .with_contact_step(Time::s(h))
        };
        let why = make(0.08).refusal().expect("refused").to_string();
        assert!(why.contains("ball 1"), "{why}");
        // As long as is let through, the two go on together at half the speed.
        let h = 0.99 * (0.1 * 0.01 / G).sqrt();
        let mut met = make(h);
        run(&mut met, h, 1);
        for i in 1..3 {
            assert!((velocity(&met, i).x - 0.45 * G * h).abs() < 1e-12);
        }
        assert!(position(&met, 2).x - position(&met, 1).x >= 0.02 - 1e-9);
    }

    /// Loads that take for ever to pass down: a heavy ball on a light one, one on three, and a
    /// tall column. They stand, and the floor carries them.
    #[test]
    fn a_heavy_ball_on_light_ones_and_a_tall_column_stand() {
        let r = 0.01;
        let column = |masses: &[f64]| -> Vec<Sphere> {
            let at = |i: usize| DVec3::Z * (r * (2 * i + 1) as f64);
            masses
                .iter()
                .enumerate()
                .map(|(i, m)| ball(*m, r, at(i)))
                .collect()
        };
        for masses in [
            vec![0.001, 2.0],
            vec![0.001, 0.001, 0.001, 0.8],
            vec![0.001; 80],
        ] {
            let balls = column(&masses);
            let mut stack = HardSpheres::new("column", &balls, down(), Surface::new(0.0, 0.0))
                .with_wall(Wall::new(Ground::floor(), Surface::new(0.0, 0.0)))
                .with_contact_step(Time::ms(1.0));
            let mut bus = Exchange::new();
            let what = format!(
                "{} balls, the top {} kg",
                masses.len(),
                masses[masses.len() - 1]
            );
            for _ in 0..100 {
                if let Err(why) = stack.step(Time::ZERO, Time::ms(1.0), &mut bus) {
                    panic!("{what}: {why}");
                }
            }
            for (i, was) in balls.iter().enumerate() {
                let sunk = (position(&stack, i) - was.position.to_si()).length();
                assert!(sunk < 1e-3 * r, "{what}: ball {i} moved {sunk:e} m");
            }
            let weight = masses.iter().sum::<f64>() * G * 0.1;
            let bore = -stack.impulse_on_wall(0).z;
            assert!(
                (bore / weight - 1.0).abs() < 1e-2,
                "{what}: {bore} of {weight}"
            );
        }
    }

    /// The remainder a caller steps to land on a time can be of any length, none included. A
    /// heap at rest stays at rest through it, and the floor is pushed for that long and no longer.
    #[test]
    fn a_sliver_of_a_step_leaves_a_heap_at_rest() {
        let (m, r) = (0.2, 0.05);
        let make = || {
            let mut pyramid = HardSpheres::new(
                "pyramid",
                &[
                    ball(m, r, DVec3::new(-r, 0.0, r)),
                    ball(m, r, DVec3::new(r, 0.0, r)),
                    ball(m, r, DVec3::new(0.0, 0.0, r * (1.0 + 3f64.sqrt()))),
                ],
                down(),
                Surface::new(0.0, 0.3),
            )
            .with_wall(Wall::new(Ground::floor(), Surface::new(0.0, 1.0)))
            .with_contact_step(Time::ms(1.0));
            run(&mut pyramid, 0.05, 1);
            pyramid
        };
        for dt in [0.0, 1e-17, 1e-15, 1e-13, 1e-11, 1e-9, 1e-7, 3.3e-4] {
            let mut pyramid = make();
            let before = pyramid.impulse_on_wall(0);
            run(&mut pyramid, dt, 1);
            for i in 0..3 {
                let v = velocity(&pyramid, i).length();
                assert!(v < 1e-8, "after {dt:e} s ball {i} has {v:e} m/s");
            }
            let push = (pyramid.impulse_on_wall(0) - before).length();
            assert!(
                (push - 3.0 * m * G * dt).abs() < 1e-9,
                "after {dt:e} s: {push:e} N s"
            );
            // And an ordinary step after it is an ordinary step.
            run(&mut pyramid, 1e-3, 1);
            assert!(velocity(&pyramid, 2).length() < 1e-9);
        }
    }

    /// Far from the origin the rounding of a gap is wide, and over a short step gravity does
    /// little: a ball arriving slowly is resting by the one and not yet a contact by the other.
    #[test]
    fn a_ball_landing_slowly_far_away_is_not_refused() {
        let r = 0.02;
        for (x, dt) in [(1.0, 1e-8), (100.0, 1e-7), (1000.0, 1e-7)] {
            for k in 0..60 {
                let v = G * dt * (1.05 + 0.4 * f64::from(k));
                let slow = ball(0.1, r, DVec3::new(x, 0.0, r + 3.0 * v * dt))
                    .with_velocity(VelocityVec::from_si(DVec3::Z * -v));
                let mut system = HardSpheres::new("far", &[slow], down(), Surface::new(0.5, 0.2))
                    .with_wall(Wall::new(Ground::floor(), Surface::new(0.5, 0.2)))
                    .with_contact_step(Time::ms(1.0));
                run(&mut system, 40.0 * dt, 40);
                assert!((position(&system, 0).z - r).abs() < 1e-9);
            }
        }
    }

    /// A contact step that is no length of time is refused by name, and so is a step that holds
    /// more of them than can be counted.
    #[test]
    fn a_contact_step_that_means_nothing_is_refused() {
        let make = |h: f64| {
            HardSpheres::new(
                "bad",
                &[ball(0.1, 0.02, DVec3::Z * 0.02)],
                down(),
                Surface::new(0.0, 0.0),
            )
            .with_wall(Wall::new(Ground::floor(), Surface::new(0.0, 0.0)))
            .with_contact_step(Time::s(h))
        };
        for h in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let mut system = make(h);
            let named = system.refusal().expect("refused").to_string();
            assert!(named.contains("the contact step"), "{h}: {named}");
            let stepped = system.step(Time::ZERO, Time::ms(1.0), &mut Exchange::new());
            assert_eq!(stepped.unwrap_err().to_string(), named);
        }
        let mut system = make(1e-20);
        let why = system
            .step(Time::ZERO, Time::s(1.0), &mut Exchange::new())
            .unwrap_err()
            .to_string();
        assert!(why.contains("contact steps in one step"), "{why}");
    }

    /// A ball of any kind, `k = I / m r^2`, rolling without slipping at `v` on a plane.
    fn rolling(shape: fn(Mass, Length, LengthVec) -> Sphere, n: DVec3, v: DVec3) -> Sphere {
        let (m, r) = (0.2, 0.05);
        let mut b = shape(Mass::kg(m), Length::m(r), LengthVec::from_si(n * r))
            .with_velocity(VelocityVec::from_si(v));
        b.spin = n.cross(v) / r;
        b
    }

    fn on_a_plane(b: Sphere, n: DVec3, mu: f64, lever: f64, h: f64) -> HardSpheres {
        let wall = plane(n, 0.0, Surface::new(0.5, mu)).with_rolling_resistance(Length::m(lever));
        HardSpheres::new("plane", &[b], down(), Surface::new(0.5, 0.0))
            .with_wall(wall)
            .with_contact_step(Time::s(h))
    }

    /// [`on_a_plane`] with a resistance to spinning.
    fn spinner(b: Sphere, n: DVec3, mu: f64, lever: f64, spin: f64, h: f64) -> HardSpheres {
        let wall = plane(n, 0.0, Surface::new(0.5, mu))
            .with_rolling_resistance(Length::m(lever))
            .with_spinning_resistance(Length::m(spin));
        HardSpheres::new("plane", &[b], down(), Surface::new(0.5, 0.0))
            .with_wall(wall)
            .with_contact_step(Time::s(h))
    }

    /// On the level a rolling ball slows at `c g / (1 + k)`, `c` the lever over the radius: it
    /// stops after `v^2 (1 + k) / 2 c g`, all it had is heat, and it lies where it stopped. The
    /// slowing is exact, and only the step it stops in is out, by less than `c g h^2`.
    #[test]
    fn a_rolling_ball_stops_where_the_closed_form_says() {
        let (m, r) = (0.2, 0.05);
        let shapes: [fn(Mass, Length, LengthVec) -> Sphere; 3] =
            [Sphere::solid, Sphere::shell, Sphere::hoop];
        for (shape, k) in shapes.into_iter().zip([0.4, 2.0 / 3.0, 1.0]) {
            for c in [0.02, 0.1] {
                for h in [1e-2, 7e-4] {
                    let v = DVec3::new(0.6, -0.8, 0.0);
                    let a = c * G / (1.0 + k);
                    let ball = rolling(shape, DVec3::Z, v);
                    let mut system = on_a_plane(ball, DVec3::Z, 0.4, c * r, h);
                    let what = format!("k = {k:.2}, c = {c}, h = {h}");

                    let half = 0.5 / a;
                    run(&mut system, half, 2);
                    let slowed = velocity(&system, 0) - v * 0.5;
                    assert!(slowed.length() < 1e-11, "{what}: {slowed}");
                    let gone = position(&system, 0) - DVec3::Z * r - v * (0.75 * half);
                    assert!(gone.length() < 1e-11, "{what}: out by {gone}");

                    let mut heat = system.dissipated_energy().to_si();
                    heat += run(&mut system, half + 0.1, 2);
                    let far = position(&system, 0) - DVec3::Z * r - v * (0.5 / a);
                    assert!(far.length() < c * G * h * h + 1e-11, "{what}: {far}");
                    assert!(velocity(&system, 0).length() < 1e-11, "{what}");
                    assert!(system.ball(0).spin.length() < 1e-9, "{what}");
                    let had = 0.5 * m * (1.0 + k);
                    assert!((heat - had).abs() < 1e-11, "{what}: {heat} of {had}");
                    let lies = position(&system, 0);
                    run(&mut system, 5.0, 3);
                    let crept = position(&system, 0) - lies;
                    assert!(crept.length() < 1e-9, "{what}: it crept {crept}");
                }
            }
        }
    }

    /// On a slope a ball at rest stays if the lever over its radius, `c`, is over the tangent, and
    /// rolls at `g (sin - c cos) / (1 + k)` if it is under. It slips if the friction is under
    /// `(k tan + c) / (1 + k)`, and then it goes at `g (sin - mu cos)` and is turned by what the
    /// friction has over the resistance. A thousandth either side of each.
    #[test]
    fn a_ball_on_a_slope_stays_rolls_or_slides_by_its_rolling_resistance() {
        let (m, r, t, k) = (0.2, 0.05, 1.0, 0.4);
        let slope = 10f64.to_radians();
        let (sin, cos) = slope.sin_cos();
        let normal = DVec3::new(sin, 0.0, cos);
        let along = DVec3::new(cos, 0.0, -sin);
        for h in [1e-2, 1e-3] {
            for part in [0.0, 0.5, 0.999, 1.001, 3.0] {
                let c = part * slope.tan();
                let edge = (k * slope.tan() + c) / (1.0 + k);
                for over in [0.999, 1.001, 4.0] {
                    // Held, it slides only if the friction alone cannot hold it.
                    let mu = if part > 1.0 { slope.tan() } else { edge } * over;
                    let what = format!("c = {part} tan, {over} of the friction, h = {h}");
                    let ball = rolling(Sphere::solid, normal, DVec3::ZERO);
                    let mut system = on_a_plane(ball, normal, mu, c * r, h);
                    let heat = run(&mut system, t, 7);
                    let (a, turn) = if over < 1.0 {
                        (G * (sin - mu * cos), (mu - c).max(0.0) * G * cos / k)
                    } else if part > 1.0 {
                        (0.0, 0.0)
                    } else {
                        let a = G * (sin - c * cos) / (1.0 + k);
                        (a, a)
                    };
                    let v = velocity(&system, 0) - along * a * t;
                    assert!(v.length() < 1e-9, "{what}: out by {v}");
                    let gone = position(&system, 0) - normal * r - along * (0.5 * a * t * t);
                    assert!(gone.length() < 1e-9, "{what}: out by {gone}");
                    let spin = system.ball(0).spin * r - normal.cross(along) * turn * t;
                    assert!(spin.length() < 1e-9, "{what}: turns out by {spin}");
                    let made = m * G * cos * 0.5 * t * t * (mu * (a - turn) + c * turn);
                    let made = if over < 1.0 {
                        made
                    } else {
                        m * G * cos * c * 0.5 * a * t * t
                    };
                    assert!((heat - made).abs() < 1e-9, "{what}: {heat} J, not {made}");
                }
            }
        }
    }

    /// Rolled across a slope a ball curls down it, and where it comes to rest has a closed form.
    /// With `A = g sin / (1 + k)` down the slope, `B = c g cos / (1 + k)` against the motion and
    /// `p = B / A`, the speed at `f` from straight down is `v tan^p(f/2) / sin f`, and integrated
    /// over the turn the ball ends `v^2 / 4A (p^2 - 1)` down and `2 v^2 p / A (4p^2 - 1)` across,
    /// after `B v / (B^2 - A^2)`. The contact does turn here, and the error is second order.
    #[test]
    fn a_ball_rolled_across_a_slope_curls_to_the_closed_form() {
        let (r, k, v) = (0.05, 0.4, 1.5);
        let slope = 1f64.to_radians();
        let (sin, cos) = slope.sin_cos();
        let normal = DVec3::new(sin, 0.0, cos);
        let along = DVec3::new(cos, 0.0, -sin);
        let c = 0.08;
        let (a, b) = (G * sin / (1.0 + k), c * G * cos / (1.0 + k));
        let p = b / a;
        let (down, across) = (
            v * v / (4.0 * a * (p * p - 1.0)),
            2.0 * v * v * p / (a * (4.0 * p * p - 1.0)),
        );
        let stops = b * v / (b * b - a * a);
        // Half way there `A v_down + B v` has fallen by half, and that is linear the whole way.
        let mut errors = Vec::new();
        for h in [8e-3, 4e-3, 2e-3] {
            let ball = rolling(Sphere::solid, normal, DVec3::Y * v);
            let mut system = on_a_plane(ball, normal, 0.4, c * r, h);
            run(&mut system, stops / 2.0, 1);
            let now = velocity(&system, 0);
            let left = a * now.dot(along) + b * now.length();
            errors.push((left - b * v / 2.0).abs());
            run(&mut system, stops / 2.0 + 0.1, 1);
            let rests = position(&system, 0) - normal * r;
            let out = rests - along * down - DVec3::Y * across;
            assert!(out.length() < c * G * h * h, "{h}: {rests}, out by {out}");
            assert!(velocity(&system, 0).length() < 1e-9);
        }
        assert!(errors[0] < 1e-4, "{errors:?}");
        for pair in errors.windows(2) {
            let ratio = pair[0] / pair[1];
            assert!((3.5..4.5).contains(&ratio), "{errors:?}");
        }
    }

    /// Thrown across a slope without a spin a ball slides, and its slip curls down it as a rolled
    /// ball does: `A u_down + B |u|` falls at `B^2 - A^2` with `A = g sin` and
    /// `B = mu g cos (1 + 1/k)`. Friction read at the end of each half and not over it was out by
    /// 0.4 mm/s at a millisecond, and halved with the step.
    #[test]
    fn a_ball_thrown_across_a_slope_slides_to_the_closed_form() {
        let (r, k, v, mu) = (0.05, 0.4, 3.0, 0.15);
        let slope = 15f64.to_radians();
        let (sin, cos) = slope.sin_cos();
        let normal = DVec3::new(sin, 0.0, cos);
        let along = DVec3::new(cos, 0.0, -sin);
        let (a, b) = (G * sin, mu * G * cos * (1.0 + 1.0 / k));
        let t = 0.6 * b * v / (b * b - a * a);
        let mut errors = Vec::new();
        for h in [4e-3, 2e-3, 1e-3] {
            let ball = ball(0.2, r, normal * r).with_velocity(VelocityVec::from_si(DVec3::Y * v));
            let mut system = on_a_plane(ball, normal, mu, 0.0, h);
            run(&mut system, t, 1);
            let now = system.ball(0);
            let slip = now.velocity.to_si() - (now.spin * r).cross(normal);
            assert!(slip.length() > 0.9 && slip.dot(along) > 0.1, "{slip}");
            let left = a * slip.dot(along) + b * slip.length();
            errors.push((left - (b * v - (b * b - a * a) * t)).abs() / b);
        }
        assert!(errors[2] < 1e-6, "{errors:?}");
        for pair in errors.windows(2) {
            let ratio = pair[0] / pair[1];
            assert!((3.5..4.5).contains(&ratio), "{errors:?}");
        }
    }

    /// A ball near the top of a great one stays there up to a tangent of its own lever over its
    /// own radius: the lever is the contact's and the great one turns for nobody.
    #[test]
    fn a_ball_stays_on_another_up_to_its_lever_over_its_radius() {
        let (big, small, from) = (0.3, 0.1, 0.05f64);
        let at = DVec3::new(from.sin(), 0.0, from.cos()) * (big + small) + DVec3::Z * big;
        for (over, stays) in [(0.99, false), (1.01, true)] {
            let lever = over * small * from.tan();
            let balls = [ball(1e9, big, DVec3::Z * big), ball(1.0, small, at)];
            let mut system = HardSpheres::new("over", &balls, down(), Surface::new(0.0, 1.0))
                .with_wall(Wall::new(Ground::floor(), Surface::new(0.0, 0.0)))
                .with_rolling_resistance(Length::m(lever))
                .with_contact_step(Time::ms(1.0));
            run(&mut system, 2.0, 2);
            let moved = (position(&system, 1) - at).length();
            assert_eq!(moved < 1e-6, stays, "{over}: moved {moved:e} m");
        }
    }

    /// Between two balls the moment is one and its opposite. Pressed hard enough to stop their
    /// rolling on each other they turn as one, at the mean their inertias weigh, and each keeps
    /// what it spins about the line between them.
    #[test]
    fn two_balls_pressed_together_turn_as_one() {
        let mut balls = [
            ball(0.3, 0.05, DVec3::ZERO),
            ball(0.1, 0.02, DVec3::X * 0.07),
        ];
        balls[0].spin = DVec3::new(3.0, 10.0, -4.0);
        balls[1].spin = DVec3::new(-7.0, -20.0, 6.0);
        let (ia, ib) = (balls[0].inertia, balls[1].inertia);
        let was = balls[0].spin * ia + balls[1].spin * ib;
        let energy = |b: &[Sphere; 2]| {
            0.5 * (ia * b[0].spin.length_squared() + ib * b[1].spin.length_squared())
        };
        let had = energy(&balls);
        for (before, stops) in [(1.0, true), (1e-3, false)] {
            let mut balls = balls;
            let mut touch = [Touch {
                hit: Hit::Pair(0, 1),
                normal: DVec3::X,
                apart: DVec3::X * 0.07,
                gap: 0.0,
                keep: 0.0,
                reach: 0.07,
                gives: 1.0 / 0.3 + 1.0 / 0.1,
                slides: 1.0,
                friction: 0.0,
                turns: 1.0 / ia + 1.0 / ib,
                rolling: 0.01,
                spinning: 0.0,
                pull: DVec3::ZERO,
                before,
                before_grip: DVec3::ZERO,
                before_brake: DVec3::ZERO,
                before_drag: 0.0,
                since: 0.0,
                load: 0.0,
                grip: DVec3::ZERO,
                brake: DVec3::ZERO,
                drag: 0.0,
            }];
            let heat = press(&mut balls, &mut touch, Half::Closing, 1e-14, 1e-14).unwrap();
            let now = balls[0].spin * ia + balls[1].spin * ib;
            assert!((now - was).length() < 1e-15, "{now} of {was}");
            assert_eq!((balls[0].spin.x, balls[1].spin.x), (3.0, -7.0));
            assert!((heat - (had - energy(&balls))).abs() < 1e-14 && heat > 0.0);
            let apart = balls[1].spin - balls[0].spin;
            let flat = DVec3::new(0.0, apart.y, apart.z);
            assert_eq!(flat.length() < 1e-10, stops, "{before}: {flat}");
            if !stops {
                assert!((touch[0].brake.length() - 0.01 * before).abs() < 1e-18);
            }
        }
    }

    /// Spinning on the spot about a level floor's normal a ball slows at `s g / (k r^2)`, `s` the
    /// lever: it stops after `k r^2 w / (s g)`, stays stopped, and all it had is heat. Half way there
    /// the heat is `s m g` times the angle it has turned through. The slowing is exact, and it
    /// goes nowhere.
    #[test]
    fn a_spinning_ball_stops_when_the_closed_form_says() {
        let (m, r) = (0.2, 0.05);
        let shapes: [fn(Mass, Length, LengthVec) -> Sphere; 3] =
            [Sphere::solid, Sphere::shell, Sphere::hoop];
        for (shape, k) in shapes.into_iter().zip([0.4, 2.0 / 3.0, 1.0]) {
            for s in [2e-4, 3e-3] {
                for h in [1e-2, 7e-4] {
                    for w in [20.0, -20.0] {
                        let slowing = s * G / (k * r * r);
                        let stops = 20.0 / slowing;
                        let mut b = rolling(shape, DVec3::Z, DVec3::ZERO);
                        b.spin = DVec3::Z * w;
                        let mut system = spinner(b, DVec3::Z, 0.4, 0.0, s, h);
                        let what = format!("k = {k:.2}, s = {s}, h = {h}, w = {w}");

                        let mut heat = run(&mut system, 0.5 * stops, 2);
                        let left = system.ball(0).spin - DVec3::Z * (0.5 * w);
                        assert!(left.length() < 1e-10, "{what}: {left}");
                        let turned = 0.375 * 20.0 * stops;
                        let rubbed = s * m * G * turned;
                        assert!((heat - rubbed).abs() < 1e-11, "{what}: {heat} of {rubbed}");

                        heat += run(&mut system, 0.499 * stops, 2);
                        let left = system.ball(0).spin.z / w;
                        assert!((left - 1e-3).abs() < 1e-11, "{what}: {left}");
                        heat += run(&mut system, 0.001 * stops + 2.0 * h, 1);
                        assert!(system.ball(0).spin.length() < 1e-10, "{what}");
                        let had = 0.5 * k * m * r * r * w * w;
                        assert!((heat - had).abs() < 1e-11, "{what}: {heat} of {had}");
                        run(&mut system, 2.0, 3);
                        assert!(system.ball(0).spin.length() < 1e-10, "{what}: off again");
                        let gone = position(&system, 0) - DVec3::Z * r;
                        assert!(gone.length() < 1e-11, "{what}: it went {gone}");
                    }
                }
            }
        }
    }

    /// On a slope the ball presses at `g cos`, so it spins on for longer by that, and what it spins
    /// about the normal does not show in how it rolls: it goes where one with no spin goes, whether
    /// or not something resists the rolling too. Hits elsewhere that cut the steps change nothing.
    #[test]
    fn a_ball_spins_down_as_it_rolls_and_rolls_as_if_it_did_not_spin() {
        let (r, s, t, w) = (0.05, 1e-3, 0.5, 30.0);
        let (sin, cos) = 20f64.to_radians().sin_cos();
        let normal = DVec3::new(sin, 0.0, cos);
        let along = DVec3::new(cos, 0.0, -sin);
        for lever in [0.0, 1e-3] {
            for busy in [false, true] {
                let mut b = rolling(Sphere::solid, normal, DVec3::ZERO);
                b.spin = normal * w;
                let wall = plane(normal, 0.0, Surface::new(0.5, 1.0))
                    .with_rolling_resistance(Length::m(lever))
                    .with_spinning_resistance(Length::m(s));
                let mut balls = vec![b];
                if busy {
                    // Three in a row far above, falling with it: the one between goes to and fro,
                    // three times in a contact step.
                    let up = normal * 50.0;
                    balls.push(ball(1e6, r, up - DVec3::Y * 0.21));
                    let between =
                        ball(0.2, r, up).with_velocity(VelocityVec::from_si(DVec3::Y * 70.0));
                    balls.push(between);
                    balls.push(ball(1e6, r, up + DVec3::Y * 0.21));
                }
                let elastic = Surface::frictionless_elastic();
                let mut system = HardSpheres::new("slope", &balls, down(), elastic)
                    .with_wall(wall)
                    .with_contact_step(Time::ms(10.0));
                run(&mut system, t, 1);
                assert_eq!(system.hits() > 100, busy, "{}", system.hits());
                let what = format!("lever = {lever}, busy = {busy}");
                let slower = s * G * cos / (0.4 * r * r) * t;
                let left = system.ball(0).spin.dot(normal) - (w - slower);
                assert!(slower > 1.0 && left.abs() < 1e-10, "{what}: {left:e}");
                let a = G * (sin - lever / r * cos) * 5.0 / 7.0;
                let gone = position(&system, 0) - normal * r - along * (0.5 * a * t * t);
                assert!(gone.length() < 1e-11, "{what}: out by {gone}");
            }
        }
    }

    /// One ball spinning on top of another turns it the other way until they turn as one: the
    /// lower gains what the upper loses, and what is lost is heat. Weighing the same on a floor
    /// with no resistance of its own, they end at half the spin after half the time a floor takes.
    #[test]
    fn two_balls_one_on_the_other_end_turning_as_one() {
        let (m, r, s, w) = (0.2, 0.05, 1e-3, 40.0);
        let mut balls = [ball(m, r, DVec3::Z * r), ball(m, r, DVec3::Z * 3.0 * r)];
        balls[1].spin = DVec3::Z * w;
        let mut system = HardSpheres::new("two", &balls, down(), Surface::new(0.0, 0.3))
            .with_wall(Wall::new(Ground::floor(), Surface::new(0.0, 0.3)))
            .with_spinning_resistance(Length::m(s))
            .with_contact_step(Time::ms(1.0));
        let inertia = balls[0].inertia;
        let slowing = s * m * G / inertia;
        let meet = 0.5 * w / slowing;
        let mut heat = run(&mut system, 0.5 * meet, 1);
        let (lower, upper) = (system.ball(0).spin.z, system.ball(1).spin.z);
        assert!((lower - 0.25 * w).abs() < 1e-9, "{lower}");
        assert!((upper - 0.75 * w).abs() < 1e-9, "{upper}");
        heat += run(&mut system, meet, 1);
        for i in 0..2 {
            let left = system.ball(i).spin - DVec3::Z * (0.5 * w);
            assert!(left.length() < 1e-9, "ball {i}: {left}");
        }
        let lost = 0.25 * inertia * w * w;
        assert!((heat - lost).abs() < 1e-10, "{heat} of {lost}");
    }

    /// Between two balls the moment about the line between them is one and its opposite, and it
    /// leaves what they roll alone.
    #[test]
    fn two_balls_pressed_together_stop_spinning_on_each_other() {
        let balls = {
            let mut b = [
                ball(0.3, 0.05, DVec3::ZERO),
                ball(0.1, 0.02, DVec3::X * 0.07),
            ];
            b[0].spin = DVec3::new(3.0, 10.0, -4.0);
            b[1].spin = DVec3::new(-7.0, -20.0, 6.0);
            b
        };
        let (ia, ib) = (balls[0].inertia, balls[1].inertia);
        let was = balls[0].spin * ia + balls[1].spin * ib;
        for (before, stops) in [(1.0, true), (1e-3, false)] {
            let mut now = balls;
            let mut touch = [Touch {
                hit: Hit::Pair(0, 1),
                normal: DVec3::X,
                apart: DVec3::X * 0.07,
                gap: 0.0,
                keep: 0.0,
                reach: 0.07,
                gives: 1.0 / 0.3 + 1.0 / 0.1,
                slides: 1.0,
                friction: 0.0,
                turns: 1.0 / ia + 1.0 / ib,
                rolling: 0.0,
                spinning: 0.01,
                pull: DVec3::ZERO,
                before,
                before_grip: DVec3::ZERO,
                before_brake: DVec3::ZERO,
                before_drag: 0.0,
                since: 0.0,
                load: 0.0,
                grip: DVec3::ZERO,
                brake: DVec3::ZERO,
                drag: 0.0,
            }];
            let heat = press(&mut now, &mut touch, Half::Closing, 1e-14, 1e-14).unwrap();
            assert!((now[0].spin * ia + now[1].spin * ib - was).length() < 1e-15);
            assert!(heat > 0.0);
            for (a, b) in now.iter().zip(&balls) {
                assert_eq!((a.spin.y, a.spin.z), (b.spin.y, b.spin.z));
            }
            let apart = now[1].spin.x - now[0].spin.x;
            assert_eq!(apart.abs() < 1e-10, stops, "{before}: {apart}");
            if !stops {
                assert!((touch[0].drag - 0.01 * before).abs() < 1e-18);
            }
        }
    }

    /// Four in a row, pressed too hard to spin on each other, turn as one the moment one is turned:
    /// each contact changes what the next has to do, and it goes on until none has anything left.
    #[test]
    fn a_row_pressed_together_turns_as_one() {
        let mut balls: Vec<Sphere> = (0..4)
            .map(|i| ball(0.2, 0.05, DVec3::X * 0.1 * i as f64))
            .collect();
        balls[0].spin = DVec3::X * 8.0;
        let turns = 2.0 / balls[0].inertia;
        let mut touches: Vec<Touch> = (0..3)
            .map(|i| Touch {
                hit: Hit::Pair(i, i + 1),
                normal: DVec3::X,
                apart: DVec3::X * 0.1,
                gap: 0.0,
                keep: 0.0,
                reach: 0.1,
                gives: 10.0,
                slides: 1.0,
                friction: 0.0,
                turns,
                rolling: 0.0,
                spinning: 0.01,
                pull: DVec3::ZERO,
                before: 1.0,
                before_grip: DVec3::ZERO,
                before_brake: DVec3::ZERO,
                before_drag: 0.0,
                since: 0.0,
                load: 0.0,
                grip: DVec3::ZERO,
                brake: DVec3::ZERO,
                drag: 0.0,
            })
            .collect();
        press(&mut balls, &mut touches, Half::Closing, 1e-13, 1e-13).unwrap();
        for (i, b) in balls.iter().enumerate() {
            let off = b.spin - DVec3::X * 2.0;
            assert!(off.length() < 1e-10, "ball {i} turns at {}", b.spin);
        }
    }

    /// A lever that is no length is refused by name, and so is one nothing would use: without a
    /// contact step every contact is over at once. One given afterwards answers it.
    #[test]
    fn a_resistance_nothing_can_use_is_refused() {
        for kind in ["rolling", "spinning"] {
            refused_as(kind);
        }
    }

    fn refused_as(kind: &str) {
        let spins = kind == "spinning";
        let make = |wall: f64, balls: f64| {
            let still = Wall::new(Ground::floor(), Surface::new(0.0, 0.1));
            let other = plane(-DVec3::Z, -1.0, Surface::new(0.0, 0.1));
            let (wall, balls) = (Length::m(wall), Length::m(balls));
            let system = HardSpheres::new(
                "bad",
                &[ball(0.1, 0.02, DVec3::Z * 0.02)],
                down(),
                Surface::new(0.0, 0.0),
            )
            .with_wall(still);
            if spins {
                system
                    .with_wall(other.with_spinning_resistance(wall))
                    .with_spinning_resistance(balls)
            } else {
                system
                    .with_wall(other.with_rolling_resistance(wall))
                    .with_rolling_resistance(balls)
            }
        };
        for bad in [-1e-3, f64::NAN, f64::INFINITY] {
            for (system, whose) in [
                (
                    make(bad, 0.0),
                    format!("the {kind} resistance of wall 1, m"),
                ),
                (
                    make(0.0, bad),
                    format!("the {kind} resistance between the balls, m"),
                ),
            ] {
                for system in [system, make(bad, bad)] {
                    let named = system.refusal().expect("refused").to_string();
                    assert!(
                        named.contains(&format!("the {kind} resistance")),
                        "{bad}: {named}"
                    );
                }
                let mut system = make(
                    if whose.contains("wall") { bad } else { 0.0 },
                    if whose.contains("wall") { 0.0 } else { bad },
                )
                .with_contact_step(Time::ms(1.0));
                let named = system.refusal().expect("refused").to_string();
                assert!(named.contains(&whose), "{bad}: {named}");
                let stepped = system.step(Time::ZERO, Time::ms(1.0), &mut Exchange::new());
                assert_eq!(stepped.unwrap_err().to_string(), named);
            }
        }
        for (wall, balls, whose) in [
            (1e-3, 0.0, "of wall 1 acts"),
            (0.0, 1e-3, "between the balls acts"),
        ] {
            let named = make(wall, balls).refusal().expect("refused").to_string();
            let whose = format!("the {kind} resistance {whose}");
            assert!(
                named.contains(&whose) && named.contains("contact step"),
                "{named}"
            );
            let mut answered = make(wall, balls).with_contact_step(Time::ms(1.0));
            assert_eq!(answered.refusal().map(|v| v.to_string()), None);
            run(&mut answered, 0.01, 1);
        }
        assert!(make(0.0, 0.0).refusal().is_none());
    }
}
