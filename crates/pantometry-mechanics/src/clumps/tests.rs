use glam::{DMat3, DVec3};
use pantometry_core::conserved::quantity;
use pantometry_core::{Bodies, Domain, Exchange, Rng};
use pantometry_units::{
    AccelerationVec, Length, LengthVec, Mass, Pressure, Stiffness, Time, VelocityVec,
};

use super::{
    coulomb, pressed, pressed_round, struck, turned, Clump, Clumps, Give, Hit, Law, STRUCK,
};
use crate::{rebound, resolve, Elasticity, Ground, HardSpheres, Sphere, Surface, Wall, HEAT};

const G: f64 = 9.80665;

/// How far into each other bodies may be left, m, at a step of a millisecond.
const KEPT: f64 = 1e-5 * G * 1e-6 + 1e-15;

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

fn floor(surface: Surface) -> Wall {
    plane(DVec3::Z, 0.0, surface)
}

/// The balls turned about the origin and then moved.
fn placed(balls: &[Sphere], by: DVec3, to: DVec3) -> Clump {
    let q = turned(by);
    let set: Vec<Sphere> = balls
        .iter()
        .map(|b| {
            let mut b = *b;
            b.position = LengthVec::from_si(q * b.position.to_si() + to);
            b
        })
        .collect();
    Clump::new(&set)
}

/// Momentum, and the impulse the walls have had of it.
fn momenta(system: &Clumps) -> (DVec3, f64) {
    let mut p = DVec3::ZERO;
    let mut size = 0.0;
    for i in 0..system.count() {
        let c = system.clump(i);
        p += c.velocity().to_si() * c.mass().to_si();
        size += c.velocity().to_si().length() * c.mass().to_si();
    }
    for w in 0..system.walls.len() {
        p += system.impulse_on_wall(w);
    }
    (p, size)
}

/// Run and return the heat. Whatever happens in it, what the ledger holds and the heat published
/// add to what they did, and gravity gives the bodies and the walls between them `M g t`.
fn run(system: &mut Clumps, seconds: f64, steps: usize) -> f64 {
    let mut bus = Exchange::new();
    let mut heat = 0.0;
    let energy = |s: &Clumps| s.ledger().get(quantity::ENERGY).unwrap_or(0.0);
    let (held, (p, size)) = (energy(system), momenta(system));
    let scale = held.abs().max(books(system).abs());
    for _ in 0..steps {
        system
            .step(Time::ZERO, Time::s(seconds / steps as f64), &mut bus)
            .unwrap_or_else(|e| panic!("{e}"));
        heat += bus.take(HEAT);
    }
    let out = energy(system) + heat - held;
    assert!(
        out.abs() <= 1e-11 * scale + 1e-13,
        "energy out by {out:e} of {scale}"
    );
    let mass: f64 = (0..system.count())
        .map(|i| system.clump(i).mass().to_si())
        .sum();
    let fell = system.gravity * (mass * seconds);
    let (now, size_now) = momenta(system);
    let out = (now - p - fell).length();
    let scale = size + size_now + fell.length();
    assert!(
        out <= 1e-11 * scale + 1e-13,
        "momentum out by {out:e} of {scale}"
    );
    heat
}

/// The energy a system answers for: what it holds, what it made of it and what contacts lent.
fn books(system: &Clumps) -> f64 {
    system.mechanical_energy().to_si() + system.dissipated_energy().to_si() + system.now.unsettled
}

/// Three balls of no symmetry, so that all three moments differ.
fn lopsided() -> Vec<Sphere> {
    vec![
        ball(1.0, 0.02, DVec3::ZERO),
        ball(0.5, 0.02, DVec3::new(0.1, 0.0, 0.0)),
        ball(0.3, 0.02, DVec3::new(0.0, 0.06, 0.01)),
    ]
}

/// The inertia is that of the balls about the middle of them, whichever way it is added up: about
/// an axis `n` it is the sum of `I + m d^2` with `d` the distance from the line.
#[test]
fn a_clump_weighs_and_turns_as_its_balls_do() {
    let balls = lopsided();
    let c = Clump::new(&balls);
    assert!((c.mass().to_si() - 1.8).abs() < 1e-15);
    let middle = DVec3::new(0.05 / 1.8, 0.018 / 1.8, 0.003 / 1.8);
    assert!((c.position().to_si() - middle).length() < 1e-17);
    for n in [DVec3::X, DVec3::Y, DVec3::Z, DVec3::new(0.6, 0.0, 0.8)] {
        let about: f64 = balls
            .iter()
            .map(|b| {
                let off = (b.position.to_si() - middle).cross(n).length();
                b.inertia + b.mass.to_si() * off * off
            })
            .sum();
        let got = n.dot(c.inertia() * n);
        assert!(
            (got - about).abs() < 1e-15 * about.max(1.0),
            "{got} {about}"
        );
    }
}

/// A body with three unlike moments tumbles and keeps its angular momentum to the bit and its
/// energy to rounding, whatever the step.
#[test]
fn a_tumbling_body_keeps_what_it_has() {
    for h in [1e-3, 2e-2] {
        let c = Clump::new(&lopsided()).with_spin(DVec3::new(0.3, 2.0, 0.4));
        let (whirl, energy) = (c.angular_momentum(), c.kinetic_energy().to_si());
        let still = Surface::frictionless_elastic();
        let mut alone = Clumps::new("alone", &[c], AccelerationVec::ZERO, still, Time::s(h));
        assert_eq!(run(&mut alone, 20.0, 20), 0.0);
        let after = alone.clump(0);
        assert_eq!(after.angular_momentum(), whirl);
        let off = after.kinetic_energy().to_si() / energy - 1.0;
        assert!(off.abs() < 1e-12, "energy out by {off:e} at {h}");
        // And it did tumble: about the middle axis it turns over.
        let own = |c: &Clump| c.orientation().conjugate() * c.spin();
        let mut over = false;
        for _ in 0..80 {
            run(&mut alone, 0.25, 1);
            over |= own(&alone.clump(0)).y < -1.5;
        }
        assert!(over, "it never turned over");
    }
}

/// The axis of a body with two moments alike goes round its angular momentum at `L / I`, with `I`
/// the moment across the axis. The step puts it out by a part that falls fourfold as it halves.
#[test]
fn a_symmetric_top_goes_round_its_angular_momentum() {
    let bell = || {
        Clump::new(&[
            ball(1.0, 0.03, DVec3::X * -0.03),
            ball(1.0, 0.03, DVec3::X * 0.03),
        ])
        .with_spin(DVec3::new(3.0, 0.5, 1.0))
    };
    let t = 4.0;
    let across = bell().inertia().y_axis.y;
    let truth = turned(bell().angular_momentum() * (t / across)) * DVec3::X;
    let out = |h: f64| {
        let still = Surface::frictionless_elastic();
        let mut alone = Clumps::new("top", &[bell()], AccelerationVec::ZERO, still, Time::s(h));
        run(&mut alone, t, 1);
        (alone.clump(0).orientation() * DVec3::X - truth).length()
    };
    let (coarse, fine) = (out(0.01), out(0.005));
    println!("axis out by {coarse:e} and {fine:e}");
    assert!((coarse / fine - 4.0).abs() < 0.05, "{}", coarse / fine);
}

/// A rod that strikes a floor with one end: `J = (1 + e) m v / (1 + m a^2 / I)`, with `a` how far
/// to the side of the middle it lands, and it turns by `a J / I`.
#[test]
fn a_rod_that_lands_on_one_end_spins_up_as_it_should() {
    for e in [0.0, 0.6, 1.0] {
        let tilt = 0.7f64;
        let bar = [
            ball(0.4, 0.01, DVec3::X * -0.1),
            ball(0.4, 0.01, DVec3::X * 0.1),
        ];
        let c = placed(&bar, DVec3::Y * tilt, DVec3::Z * 0.2)
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -2.0));
        let (m, i) = (0.8, c.inertia());
        // Turned about y, so the moment about y is the one across the bar however it lies.
        let i = i.y_axis.y;
        let surface = Surface::new(e, 0.0);
        let none = AccelerationVec::ZERO;
        let mut sky =
            Clumps::new("rod", &[c], none, surface, Time::ms(1.0)).with_wall(floor(surface));
        let heat = run(&mut sky, 0.07, 1);
        assert_eq!(sky.hits(), 1);
        let a = 0.1 * tilt.cos();
        let j = (1.0 + e) * m * 2.0 / (1.0 + m * a * a / i);
        let after = sky.clump(0);
        let v = after.velocity().to_si();
        assert!((v - DVec3::Z * (j / m - 2.0)).length() < 1e-9, "{v}");
        assert!(
            (after.spin().y.abs() - a * j / i).abs() < 1e-8,
            "{}",
            after.spin()
        );
        let lost = 0.5 * (1.0 - e * e) * 4.0 / (1.0 / m + a * a / i);
        assert!((heat - lost).abs() < 1e-9, "{heat} {lost}");
    }
}

/// Whatever the shape, the way it comes and the surface, a hit parts the two at the restitution
/// times the speed they met at, rubs no harder than its friction and loses at least what it would
/// without any. Newton's rule by itself would not: some of these it hands energy.
#[test]
fn no_hit_gives_energy_back() {
    let (mut met, mut made) = (0, 0);
    for k in 0..20_000 {
        let mut rng = Rng::for_index(47, k);
        let mut any = |size: f64| {
            DVec3::new(rng.unit(), rng.unit(), rng.unit()) * (2.0 * size) - DVec3::splat(size)
        };
        let (arm, rate, a, b, c) = (any(3.0), any(1.0), any(1.0), any(1.0), any(1.0));
        let n = any(1.0).normalize();
        let surface = Surface::new(any(0.5).x + 0.5, any(1.0).x + 1.0);
        if rate.dot(n) >= 0.0 {
            continue;
        }
        met += 1;
        // Any inverse inertia: a sum of squares.
        let gives = DMat3::from_cols(a, b, c);
        let gives = gives * gives.transpose() + DMat3::IDENTITY * 0.1;
        let by = |j: DVec3| j + (gives * arm.cross(j)).cross(arm);
        let answer = DMat3::from_cols(by(DVec3::X), by(DVec3::Y), by(DVec3::Z));
        let j = struck(rate, n, answer, surface).unwrap_or_else(|w| panic!("hit {k}: {w:e}"));
        let after = rate + answer * j;
        let (e, mu) = (surface.restitution, surface.friction);
        let closing = -rate.dot(n);
        assert!((after.dot(n) - e * closing).abs() < 1e-9, "hit {k}");
        let load = j.dot(n);
        let grip = (j - n * load).length();
        assert!(
            grip <= mu * load * (1.0 + 1e-9) + 1e-12,
            "hit {k}: {grip} on {load}"
        );
        let scale = closing * closing / n.dot(answer * n);
        let work = 0.5 * j.dot(rate + after);
        let least = 0.5 * (1.0 - e * e) * scale;
        assert!(work <= -least + 1e-9 * scale, "hit {k} did {work}");
        // Newton's by itself, which is the same with no floor under what it loses.
        let newton = coulomb(rate, n, answer, e * closing, mu).unwrap();
        let alone = 0.5 * newton.dot(rate + rate + answer * newton);
        if alone > 1e-9 * scale {
            made += 1;
        }
        if alone < -least - 1e-9 * scale {
            assert_eq!(j, newton, "hit {k} was moved for nothing");
            // Friction is straight against the way it slides, if it does.
            let slide = after - n * after.dot(n);
            let along = (j - n * load).dot(slide) + grip * slide.length();
            assert!(along < 1e-8 * grip * rate.length(), "hit {k}: {along:e}");
        } else {
            // Moved no further than it had to be.
            assert!(
                (work + least).abs() < 1e-9 * scale,
                "hit {k} did {work}, not {least}"
            );
        }
    }
    println!("{made} of {met} would have been given energy");
    assert!(made > 100, "{made}");
}

/// A clump of one ball is a ball: hits on a wall and on another are `rebound`'s and `resolve`'s.
#[test]
fn one_ball_hits_as_a_ball() {
    for (e, mu) in [(0.7, 0.05), (0.7, 0.9), (1.0, 0.3), (0.0, 0.2)] {
        let surface = Surface::new(e, mu);
        let mut a = ball(0.2, 0.05, DVec3::Z * 0.05);
        (a.velocity, a.spin) = (
            VelocityVec::m_per_s(1.0, 0.3, -2.0),
            DVec3::new(3.0, -20.0, 7.0),
        );
        let mut still = a;
        (still.velocity, still.spin) = (VelocityVec::ZERO, DVec3::ZERO);
        let clump = |b: &Sphere, at: &Sphere| {
            Clump::new(&[*at])
                .with_velocity(b.velocity)
                .with_spin(b.spin)
        };
        let none = AccelerationVec::ZERO;
        let h = Time::ms(1.0);
        let mut hit =
            Clumps::new("wall", &[clump(&a, &still)], none, surface, h).with_wall(floor(surface));
        run(&mut hit, 1e-9, 1);
        let mut want = a;
        rebound(&mut want, DVec3::Z, surface);
        let got = hit.clump(0).ball(0);
        assert!((got.velocity - want.velocity).to_si().length() < 1e-12);
        assert!(
            (got.spin - want.spin).length() < 1e-11,
            "{} {}",
            got.spin,
            want.spin
        );

        let mut b = ball(0.5, 0.03, DVec3::new(0.0, 0.048, 0.05 - 0.064));
        let apart = Clump::new(&[b]);
        let mut hit = Clumps::new("pair", &[clump(&a, &still), apart], none, surface, h);
        run(&mut hit, 1e-9, 1);
        let mut want = a;
        resolve(&mut want, &mut b, surface);
        for (got, want) in [(hit.clump(0).ball(0), want), (hit.clump(1).ball(0), b)] {
            assert!((got.velocity - want.velocity).to_si().length() < 1e-12);
            assert!((got.spin - want.spin).length() < 1e-11);
        }
    }
}

/// Two tumbling bodies that meet in the open keep the momentum and the angular momentum they had
/// between them, about any point, and account for the energy.
#[test]
fn two_bodies_that_meet_keep_both_momenta() {
    let surface = Surface::new(0.5, 0.4);
    let a = placed(&lopsided(), DVec3::new(0.3, 1.0, 0.2), DVec3::X * -0.3)
        .with_velocity(VelocityVec::m_per_s(1.0, 0.1, 0.0))
        .with_spin(DVec3::new(2.0, 9.0, -4.0));
    let b = placed(&lopsided(), DVec3::new(1.3, -1.0, 0.2), DVec3::X * 0.3)
        .with_velocity(VelocityVec::m_per_s(-1.0, 0.0, 0.05))
        .with_spin(DVec3::new(-5.0, 2.0, 6.0));
    let mut open = Clumps::new(
        "open",
        &[a, b],
        AccelerationVec::ZERO,
        surface,
        Time::ms(1.0),
    );
    let sums = |s: &Clumps| {
        let mut p = DVec3::ZERO;
        let mut l = DVec3::ZERO;
        for i in 0..2 {
            let c = s.clump(i);
            let going = c.velocity().to_si() * c.mass().to_si();
            p += going;
            l += c.angular_momentum() + c.position().to_si().cross(going);
        }
        (p, l)
    };
    let ((p, l), energy) = (sums(&open), books(&open));
    let heat = run(&mut open, 0.6, 30);
    let (p2, l2) = sums(&open);
    println!(
        "{} hits, {heat} J, out by {:e} and {:e}",
        open.hits(),
        (p2 - p).length(),
        (l2 - l).length()
    );
    assert!(open.hits() > 0 && heat > 0.01);
    assert!((p2 - p).length() < 1e-14);
    assert!((l2 - l).length() < 1e-14);
    assert!((books(&open) - energy).abs() < 1e-13);
}

/// Four feet `2 b` apart and a weight above them.
fn stool(b: f64, high: f64) -> Vec<Sphere> {
    let mut balls: Vec<Sphere> = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)]
        .iter()
        .map(|(x, y)| ball(0.1, 0.005, DVec3::new(x * b, y * b, 0.005)))
        .collect();
    balls.push(ball(1.0, 0.01, DVec3::Z * high));
    balls
}

/// A body stands on a slope until its weight falls outside its feet, `tan = b / h`, `h` the
/// height of its middle: whatever the friction once it is enough. Half a percent either side.
#[test]
fn a_body_tips_when_its_weight_leaves_its_feet() {
    let (b, high) = (0.02f64, 0.08);
    let middle = (0.4 * 0.005 + high) / 1.4;
    let edge = (b / middle).atan();
    for (part, stands) in [(0.995, true), (1.005, false)] {
        let slope = edge * part;
        let n = DVec3::new(slope.sin(), 0.0, slope.cos());
        let surface = Surface::new(0.0, 1.0);
        let c = placed(&stool(b, high), DVec3::Y * slope, DVec3::ZERO);
        let start = c.position().to_si();
        let mut hill = Clumps::new("hill", &[c], down(), surface, Time::ms(1.0))
            .with_wall(plane(n, 0.0, surface));
        run(&mut hill, 2.0, 20);
        let moved = (hill.clump(0).position().to_si() - start).length();
        println!("{part}: {moved:e} m");
        if stands {
            assert!(moved < 1e-7, "it moved {moved:e}");
        } else {
            assert!(moved > 0.05, "it moved {moved:e}");
        }
    }
}

/// A body on four feet slides down a slope at `g (sin - mu cos)`, and heats by the friction.
#[test]
fn a_body_slides_as_a_block_does() {
    let (slope, mu, t) = (0.6f64, 0.2, 0.5);
    let n = DVec3::new(slope.sin(), 0.0, slope.cos());
    let along = DVec3::new(slope.cos(), 0.0, -slope.sin());
    let surface = Surface::new(0.0, mu);
    let c = placed(&stool(0.05, 0.02), DVec3::Y * slope, DVec3::ZERO);
    let start = c.position().to_si();
    let mut hill =
        Clumps::new("hill", &[c], down(), surface, Time::ms(1.0)).with_wall(plane(n, 0.0, surface));
    let heat = run(&mut hill, t, 5);
    let a = G * (slope.sin() - mu * slope.cos());
    let moved = hill.clump(0).position().to_si() - start;
    let far = 0.5 * a * t * t;
    println!("{moved} against {}", along * far);
    assert!((moved - along * far).length() < 1e-9);
    assert!((heat - mu * 1.4 * G * slope.cos() * far).abs() < 1e-8);
}

/// A rod that falls over on a floor without friction: its middle drops straight down, and
/// `m (a sin w)^2 + I w^2 = 2 m g a (cos_0 - cos)`. How long it takes to lean as far as it does is
/// the integral of `1 / w`, and the step puts that out by a part that falls fourfold as it halves.
#[test]
fn a_rod_falls_over_when_the_closed_form_says() {
    let (a, lean, t) = (0.1, 0.2f64, 0.25);
    let out = |h: f64| {
        let bar = [
            ball(0.4, 0.01, DVec3::Z * -a),
            ball(0.4, 0.01, DVec3::Z * a),
        ];
        let high = a * lean.cos() + 0.01;
        let c = placed(&bar, DVec3::Y * lean, DVec3::Z * high);
        let (m, i) = (0.8, c.inertia().y_axis.y);
        // How fast it turns `by` further over than it began.
        let speed = |by: f64| {
            let sin = (lean + by).sin();
            // `cos_0 - cos` without taking one from the other.
            let fell = 2.0 * (0.5 * by).sin() * (lean + 0.5 * by).sin();
            (2.0 * m * G * a * fell / (m * a * a * sin * sin + i)).sqrt()
        };
        let ice = Surface::new(0.0, 0.0);
        let mut rink = Clumps::new("rink", &[c], down(), ice, Time::s(h)).with_wall(floor(ice));
        run(&mut rink, t, 1);
        let now = rink.clump(0);
        assert!(now.position().to_si().x.abs() < 1e-12);
        let up = now.orientation() * turned(DVec3::Y * lean) * DVec3::Z;
        let leans = up.x.atan2(up.z);
        assert!(leans > 0.6 && leans < 1.3, "it leans {leans}");
        // Simpson over `s`, the lean being `lean + s^2`, which takes the root out of the start.
        let n = 2000;
        let end = (leans - lean).sqrt();
        let part = |k: usize| {
            // At the start `w` is `s` times this.
            let s = (end * k as f64 / n as f64).max(1e-9);
            2.0 * s / speed(s * s)
        };
        let sum: f64 = (0..=n)
            .map(|k| {
                let weight = if k == 0 || k == n {
                    1.0
                } else {
                    2.0 + 2.0 * (k % 2) as f64
                };
                weight * part(k)
            })
            .sum();
        (
            sum * end / n as f64 / 3.0 - t,
            now.spin().y - speed(leans - lean),
            rink.now.unsettled,
        )
    };
    let ((late, fast, lent), (later, faster, less)) = (out(2e-3), out(1e-3));
    println!("out by {late:e} and {later:e} s, {fast:e} and {faster:e} rad/s");
    assert!((late / later - 4.0).abs() < 0.01, "{}", late / later);
    assert!((fast / faster - 4.0).abs() < 0.01, "{}", fast / faster);
    assert!(later.abs() < 1e-6 && faster.abs() < 1e-4);
    // And what the floor has lent it for being out, which no balance of the books shows.
    assert!(
        (lent / less - 4.0).abs() < 0.01 && less > -1e-5,
        "{lent:e} {less:e}"
    );
}

/// A light ball with a weight low in it rocks at `w^2 = m g a / (I + m (r - a)^2)`, `a` how far
/// under the middle of the ball its weight is, if it rolls and does not slip.
#[test]
fn a_ball_weighted_low_rocks_at_the_closed_form() {
    let r = 0.05;
    let set = [
        Sphere::shell(Mass::kg(0.1), Length::m(r), LengthVec::ZERO),
        ball(0.4, 0.01, DVec3::Z * -0.03),
    ];
    // How far past upright it is, in swings, after ten and a quarter from rest.
    let out = |h: f64, lean: f64| {
        let c = placed(&set, DVec3::Y * lean, DVec3::Z * r);
        let a = 0.4 * 0.03 / 0.5;
        let i = c.inertia().y_axis.y;
        let w = (0.5 * G * a / (i + 0.5 * (r - a) * (r - a))).sqrt();
        let grip = Surface::new(0.0, 1.0);
        let mut table = Clumps::new("table", &[c], down(), grip, Time::s(h)).with_wall(floor(grip));
        run(&mut table, 10.25 * std::f64::consts::TAU / w, 1);
        let now = table.clump(0);
        let up = now.orientation() * turned(DVec3::Y * lean) * DVec3::Z;
        let (leans, speed) = (up.x, now.spin().y);
        println!(
            "{h}, {lean}: leaning {leans:e}, turning {speed:e} of {:e}",
            lean * w
        );
        assert!((speed.abs() / (lean * w) - 1.0).abs() < 1e-3);
        leans / (lean * std::f64::consts::TAU)
    };
    let (coarse, fine) = (out(2e-3, 1e-4), out(1e-3, 1e-4));
    println!("out by {coarse:e} and {fine:e} of a swing");
    assert!((coarse / fine - 4.0).abs() < 0.1, "{}", coarse / fine);
    assert!(fine.abs() < 1e-4);
}

/// One ball on a slope rolls at five sevenths of what it would slide at.
#[test]
fn one_ball_rolls_as_a_ball() {
    let slope = 0.4f64;
    let n = DVec3::new(slope.sin(), 0.0, slope.cos());
    let grip = Surface::new(0.0, 0.5);
    let c = Clump::new(&[ball(0.2, 0.05, n * 0.05)]);
    let mut hill =
        Clumps::new("hill", &[c], down(), grip, Time::ms(1.0)).with_wall(plane(n, 0.0, grip));
    let heat = run(&mut hill, 1.0, 10);
    let v = hill.clump(0).velocity().to_si().length();
    assert!((v - 5.0 / 7.0 * G * slope.sin()).abs() < 1e-9, "{v}");
    assert!(heat < 1e-12, "{heat:e}");
}

/// The resistances to rolling and to spinning act on a clump of one ball as they do on a ball:
/// it stops after `7 v^2 r / (10 lever g)` and `2 r^2 w / (5 lever g)`.
#[test]
fn a_clump_is_stopped_from_rolling_and_spinning() {
    let (r, rolling, spinning) = (0.03, 0.001, 0.002);
    let grip = Surface::new(0.0, 0.5);
    let wall = floor(grip)
        .with_rolling_resistance(Length::m(rolling))
        .with_spinning_resistance(Length::m(spinning));
    let start = |v: f64, spin: DVec3| {
        let c = Clump::new(&[ball(0.2, r, DVec3::Z * r)])
            .with_velocity(VelocityVec::m_per_s(v, 0.0, 0.0))
            .with_spin(spin);
        Clumps::new("floor", &[c], down(), grip, Time::ms(1.0)).with_wall(wall)
    };
    let mut rolls = start(0.5, DVec3::Y * (0.5 / r));
    run(&mut rolls, 5.0, 5);
    let far = 7.0 * 0.25 * r / (10.0 * rolling * G);
    let x = rolls.clump(0).position().to_si().x;
    // It stops within a stretch and not at the end of one.
    assert!((x - far).abs() < rolling / r * G * 1e-6, "{x} {far}");
    let stops = 2.0 * r * r * 10.0 / (5.0 * spinning * G);
    let mut spins = start(0.0, DVec3::Z * 10.0);
    run(&mut spins, 0.5 * stops, 5);
    assert!((spins.clump(0).spin().z - 5.0).abs() < 1e-8);
    run(&mut spins, stops, 5);
    assert!(spins.clump(0).spin().length() < 1e-9);
}

/// Jacks and rods dropped into a tray.
fn tray() -> Clumps {
    let mut clumps = Vec::new();
    for k in 0..8 {
        let mut rng = Rng::for_index(7, k);
        let r = 0.01;
        let shape: Vec<Sphere> = if k % 2 == 0 {
            (0..4)
                .map(|i| ball(0.01, r, DVec3::X * (0.015 * (i as f64 - 1.5))))
                .collect()
        } else {
            [DVec3::ZERO, DVec3::X, DVec3::Y, DVec3::Z]
                .iter()
                .map(|d| ball(0.01, r, *d * 0.018))
                .collect()
        };
        let turn = DVec3::new(rng.unit(), rng.unit(), rng.unit()) * 3.0;
        let at = DVec3::new(
            0.07 * (k % 2) as f64 - 0.035,
            0.07 * (k / 2 % 2) as f64 - 0.035,
            0.07 + 0.07 * (k / 4) as f64,
        );
        clumps.push(placed(&shape, turn, at).with_spin(turn));
    }
    let surface = Surface::new(0.3, 0.4);
    let mut tray =
        Clumps::new("tray", &clumps, down(), surface, Time::ms(1.0)).with_wall(floor(surface));
    for n in [DVec3::X, DVec3::NEG_X, DVec3::Y, DVec3::NEG_Y] {
        tray = tray.with_wall(plane(n, -0.075, surface));
    }
    tray
}

/// How far the nearest two surfaces are apart, or how far they are into each other, below zero.
fn deepest(system: &Clumps) -> f64 {
    system
        .meetings(&system.now.paces, 1.0)
        .iter()
        .map(|hit| system.spot(&system.now.paces, *hit).gap)
        .fold(f64::INFINITY, f64::min)
}

/// They all but come to rest, none inside another, the floor carries their weight, and the energy that
/// went is the heat that came.
#[test]
fn a_heap_of_jacks_settles_and_weighs_what_they_do() {
    let mut tray = tray();
    let energy = books(&tray);
    run(&mut tray, 1.5, 15);
    let took = |t: &Clumps| (0..5).map(|w| t.impulse_on_wall(w)).sum::<DVec3>();
    let before = took(&tray);
    run(&mut tray, 0.5, 5);
    let weight = took(&tray) - before;
    let speed = (0..tray.count())
        .map(|i| tray.clump(i).velocity().to_si().length())
        .fold(0.0, f64::max);
    let sunk = deepest(&tray);
    println!(
        "{} hits, {} J of {energy}, weight {weight}, speed {speed:e}, sunk {sunk:e}",
        tray.hits(),
        tray.dissipated_energy().to_si()
    );
    assert!(
        (books(&tray) - energy).abs() < 1e-9 * energy,
        "{}",
        books(&tray) - energy
    );
    assert!(tray.hits() > 50);
    // `g h^2 / 100 000`, and the rounding of where they are.
    assert!(sunk > -KEPT, "{sunk:e}");
    assert!(speed < 2e-3 && tray.now.unsettled > -1e-6, "{speed}");
    // The floor and, by friction, the sides, and nothing sideways.
    assert!((weight - DVec3::Z * -0.16 * G).length() < 1e-6, "{weight}");
}

/// Layers of balls two by two, touching, the lowest standing on `z = 0`.
fn block(layers: usize, m: f64, r: f64) -> Vec<Sphere> {
    (0..layers)
        .flat_map(|k| (0..4).map(move |i| (k as f64, (i % 2) as f64, (i / 2) as f64)))
        .map(|(k, x, y)| {
            let at = DVec3::new(2.0 * x - 1.0, 2.0 * y - 1.0, 2.0 * k + 1.0);
            ball(m, r, at * r)
        })
        .collect()
}

/// What lands flat comes up flat: at the restitution times the speed, not turning, and
/// `(1 - e^2) m v^2 / 2` short. Whatever it stands on, and with friction or without. All to
/// rounding: the solve goes on to `1e-14` of the speed, and a spin is that over an arm of 10 mm.
#[test]
fn what_lands_flat_comes_up_flat() {
    let rod = vec![
        ball(0.3, 0.01, DVec3::new(0.0, 0.0, 0.01)),
        ball(0.3, 0.01, DVec3::new(0.1, 0.0, 0.01)),
    ];
    let plate: Vec<Sphere> = (0..9)
        .map(|i| DVec3::new((i % 3) as f64, (i / 3) as f64, 0.5) * 0.02)
        .map(|at| ball(0.05, 0.01, at))
        .collect();
    let by = DVec3::new(0.4, -0.3, 0.2);
    let n = turned(by) * DVec3::Z;
    let v = 2.0;
    for shape in [rod, plate, block(1, 0.05, 0.02), block(4, 0.05, 0.02)] {
        for (e, mu) in [
            (0.0, 0.0),
            (0.5, 0.0),
            (1.0, 0.0),
            (0.0, 0.7),
            (0.5, 0.7),
            (1.0, 0.7),
        ] {
            let surface = Surface::new(e, mu);
            let c = placed(&shape, by, n * 0.001).with_velocity(VelocityVec::from_si(n * -v));
            let m = c.mass().to_si();
            let none = AccelerationVec::ZERO;
            let mut drop = Clumps::new("drop", &[c], none, surface, Time::ms(1.0))
                .with_wall(plane(n, 0.0, surface));
            let heat = run(&mut drop, 0.001, 1);
            let now = drop.clump(0);
            let out = (now.velocity().to_si() - n * (e * v)).length();
            let name = format!("{} balls, e {e}, mu {mu}", shape.len());
            assert!(out < 1e-11, "{name}: {out:e} m/s out");
            assert!(
                now.spin().length() < 1e-9,
                "{name}: turns at {}",
                now.spin()
            );
            let want = 0.5 * m * v * v * (1.0 - e * e);
            assert!((heat - want).abs() < 1e-11, "{name}: {heat} J, not {want}");
            // What stops dead may meet the wall again at the rounding of the speed it had.
            assert!(drop.hits() == 1 || e == 0.0, "{name}: {}", drop.hits());
        }
    }
}

/// Two ends land together if both are within a hundredth of `g h^2` of the floor, 98 nm at a
/// millisecond, and otherwise the lower lands alone.
#[test]
fn ends_land_together_only_if_both_are_there() {
    let surface = Surface::new(0.5, 0.0);
    for (up, together) in [(9e-8, true), (1.1e-7, false)] {
        let rod = Clump::new(&[
            ball(0.3, 0.01, DVec3::new(0.0, 0.0, 0.01)),
            ball(0.3, 0.01, DVec3::new(0.1, 0.0, 0.01 + up)),
        ])
        .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -1.0));
        let land =
            Clumps::new("land", &[rod], down(), surface, Time::ms(1.0)).with_wall(floor(surface));
        let found = land.along_with(&land.now.paces, Hit::Wall((0, 0), 0), 1e-3);
        assert_eq!(found.len() == 2, together, "{up:e} m up");
    }
}

/// Blocks in a row, each face against the next. Struck end on, the blow goes through them and the
/// last leaves with all of it, as with balls: they meet a pair at a time, each in four places.
#[test]
fn a_row_of_blocks_passes_a_blow_along() {
    let surface = Surface::new(1.0, 0.4);
    let mut row: Vec<Clump> = [0.0, 0.0801, 0.1601]
        .iter()
        .map(|z| placed(&block(2, 0.05, 0.02), DVec3::ZERO, DVec3::Z * *z))
        .collect();
    let v = DVec3::Z;
    row[0] = row[0].clone().with_velocity(VelocityVec::from_si(v));
    let mut row = Clumps::new("row", &row, AccelerationVec::ZERO, surface, Time::ms(1.0));
    run(&mut row, 0.0005, 1);
    for (i, want) in [DVec3::ZERO, DVec3::ZERO, v].iter().enumerate() {
        let c = row.clump(i);
        let out = (c.velocity().to_si() - *want).length();
        assert!(out < 1e-11, "block {i}: {}", c.velocity().to_si());
        assert!(c.spin().length() < 1e-9, "block {i}: {}", c.spin());
    }
    assert_eq!(row.hits(), 2);
}

/// A body rocking from one pair of feet to the other, which do not bounce or slide. What it turns
/// with about the feet it lands on is what it had about them before, so the rate goes by
/// `(I + m (h^2 - b^2)) / (I + m (h^2 + b^2))`: Housner's, for a block. Where that is less than
/// nothing it is wide enough for the feet it stood on to be driven down, and it stops dead. Two
/// feet of a pair share their grip as they creep to, so it is out by less than a tenth of `STRUCK`.
#[test]
fn a_rocking_body_slows_by_what_it_lands_with() {
    let rate = 1.0;
    let (mut rocked, mut stopped) = (0, 0);
    for (b, high) in [
        (0.02, 0.08),
        (0.03, 0.08),
        (0.05, 0.08),
        (0.05, 0.02),
        (0.1, 0.02),
    ] {
        let surface = Surface::new(0.0, 5.0);
        let tilt = 1e-9;
        // Turned about where the feet at `-b` touch, so that those at `b` are up.
        let raised = placed(&stool(b, high), DVec3::ZERO, DVec3::X * b);
        let q = turned(DVec3::Y * -tilt);
        let foot = DVec3::Z * 0.005;
        let balls: Vec<Sphere> = (0..raised.count())
            .map(|k| {
                let mut s = raised.ball(k);
                s.position = LengthVec::from_si(q * (s.position.to_si() - foot) + foot);
                s
            })
            .collect();
        let c = Clump::new(&balls);
        let (m, i, at) = (c.mass().to_si(), c.inertia().y_axis.y, c.position().to_si());
        let spin = DVec3::Y * rate;
        let c = c
            .with_velocity(VelocityVec::from_si(spin.cross(at)))
            .with_spin(spin);
        let had = c.kinetic_energy().to_si();
        let mut rock = Clumps::new("rock", &[c], AccelerationVec::ZERO, surface, Time::ms(1.0))
            .with_wall(floor(surface));
        let heat = run(&mut rock, 2.0 * 2.0 * b * tilt / (2.0 * b * rate), 1);
        let h = at.z;
        let part = (i + m * (h * h - b * b)) / (i + m * (h * h + b * b));
        let want = rate * part.max(0.0);
        let now = rock.clump(0).spin();
        println!("b {b}, h {h}: {part}, turns at {now}");
        assert!((now - DVec3::Y * want).length() < 1e-7, "{now}, not {want}");
        // About the feet it turns by, before and after.
        let left = 0.5 * (i + m * (h * h + b * b)) * want * want;
        assert!((had - heat - left).abs() < 1e-7 * had, "{heat} J of {had}");
        if part > 0.0 {
            rocked += 1;
        } else {
            stopped += 1;
        }
    }
    assert!(rocked >= 2 && stopped >= 2, "{rocked} and {stopped}");
}

/// Whatever meets, a wall or another body, however it comes and in however many places: none is left
/// parting at less than it should, none pulls or rubs harder than its friction, the bodies have
/// what they gave each other, and at least as much energy goes as would without friction. Newton's
/// rule by itself takes less of some and makes more of a few, and those are moved until as much goes
/// and no further. In one place alone it is [`struck`]'s.
#[test]
fn no_hit_in_several_places_gives_energy_back() {
    // By a wall and by a body.
    let (mut several, mut short, mut made) = ([0, 0], [0, 0], [0, 0]);
    let mut unsettled = Vec::new();
    let mut furthest: f64 = 0.0;
    for k in 0..12_000u64 {
        let mut rng = Rng::for_index(53, k);
        let two = usize::from(k % 2 == 1);
        let feet = 1 + (k / 2 % 5) as usize;
        let (mut upper, mut lower) = (Vec::new(), Vec::new());
        for i in 0..feet + 2 {
            let up = if i < feet { 0.01 } else { rng.range(0.03, 0.2) };
            let at = DVec3::new(rng.range(-0.1, 0.1), rng.range(-0.1, 0.1), up);
            upper.push(ball(rng.range(0.01, 0.5), 0.01, at));
            let under = DVec3::new(at.x, at.y, -up);
            lower.push(ball(rng.range(0.01, 0.5), 0.01, under));
        }
        let (e, mu) = (rng.unit(), rng.range(0.0, 1.5));
        let surface = Surface::new(e, mu);
        let mut any = |size: f64| {
            DVec3::new(rng.unit(), rng.unit(), rng.unit()) * (2.0 * size) - DVec3::splat(size)
        };
        let mut moving = |balls: &[Sphere], way: DVec3| {
            Clump::new(balls)
                .with_velocity(VelocityVec::from_si(any(1.0) + way))
                .with_spin(any(10.0))
        };
        // The upper is the second of the pair, which is the way the normal points at a wall too.
        let mut bodies = vec![moving(&upper, -DVec3::Z)];
        let mut hit = Hit::Wall((0, 0), 0);
        if two == 1 {
            bodies.insert(0, moving(&lower, DVec3::Z));
            hit = Hit::Pair((0, 0), (1, 0));
        }
        let mut land = Clumps::new("land", &bodies, down(), surface, Time::ms(1.0));
        if two == 0 {
            land = land.with_wall(floor(surface));
        }
        let was = &land.now.paces.clone();
        let group = land.along_with(was, hit, 1e-3);
        assert_eq!(group.len(), feet, "landing {k}");
        let met = group.iter().map(|t| -t.came.z).fold(0.0, f64::max);
        if met < 1e-2 || -group[0].came.z < 1e-2 {
            continue;
        }
        let noise = 1e-13 * met;
        let Some((now, given)) = land.struck_together(was, &group, e, noise) else {
            // It lands all the same, a place at a time, and `run` holds it to its books.
            unsettled.push(k);
            run(&mut land, 1e-3, 1);
            assert!(land.hits() > 0, "landing {k}");
            continue;
        };
        several[two] += usize::from(feet > 1);
        let mut pushed = [[DVec3::ZERO; 2]; 2];
        for (t, g) in given.iter().zip(&group) {
            let j = DVec3::Z * t.load + t.grip;
            for (slot, way) in [(1, 1.0), (0, -1.0)] {
                pushed[slot][0] += j * way;
                pushed[slot][1] += t.spot.arms[slot].cross(j) * way;
            }
            let after = land.rate(&now, t.hit, &t.spot).0.z;
            furthest = furthest.max((-e * g.came.z - after) / met);
            assert!(t.load >= 0.0, "landing {k}: {}", t.load);
            let most = mu * t.load + 1e-12 * met;
            assert!(t.grip.length() <= most, "landing {k}: {} of {most}", t.grip);
        }
        for (i, c) in land.bodies.iter().enumerate() {
            let [push, turn] = pushed[i + 1 - two];
            let out = (push / c.mass - (now[i].velocity - was[i].velocity)).length();
            assert!(out < 1e-9, "landing {k}: {out:e} m/s from nowhere");
            let out = (turn - (now[i].whirl - was[i].whirl)).length();
            assert!(out < 1e-9, "landing {k}: {out:e} from nowhere");
        }

        // The three it is made of, which settled for it.
        let of = |part: f64, rubs: bool| land.solved(was, &group, part, rubs, noise).unwrap().0;
        let scale = land.lost(was, &of(0.0, false));
        let least = (1.0 - e * e) * scale;
        let newton = land.lost(was, &of(e, true));
        let lost = land.lost(was, &now);
        // As closely as places left off at `STRUCK` have settled.
        let close = 1e-5 * scale;
        if newton < least - close {
            assert!(
                (lost - least).abs() < close,
                "landing {k} lost {lost}, not {least}, of {scale}"
            );
            short[two] += usize::from(feet > 1);
            made[two] += usize::from(feet > 1 && newton < -close);
        } else {
            assert!((lost - newton).abs() < close, "landing {k} was moved");
        }
        if feet == 1 {
            let (spot, answers) = (group[0].spot, land.answers(was));
            let by = |j| Clumps::yields(&answers, group[0].hit, &spot, j);
            let gives = DMat3::from_cols(by(DVec3::X), by(DVec3::Y), by(DVec3::Z));
            let j = struck(group[0].came, DVec3::Z, gives, surface).unwrap();
            let out = (pushed[1][0] - j).length();
            assert!(
                out < 1e-5 * j.length(),
                "landing {k}: {} not {j}",
                pushed[1][0]
            );
        }
    }
    println!(
        "{several:?} in several places: Newton's took too little of {short:?} and made energy of \
         {made:?}. Parting short by {furthest:e}. Not settled: {unsettled:?}"
    );
    assert!(several.iter().all(|n| *n > 3_000), "{several:?}");
    assert!(short.iter().all(|n| *n > 20), "{short:?}");
    assert!(made.iter().all(|n| *n > 0), "{made:?}");
    // A solve is left off at corrections of `STRUCK`, and what those leave is of that size.
    assert!(furthest < 5.0 * STRUCK, "{furthest:e}");
    // One in some thousands. More is a solver that has stopped settling.
    assert!(unsettled.len() < 20, "{unsettled:?}");
}

/// A rod dropped flat lands on both ends and lies still.
#[test]
fn a_rod_dropped_flat_lies_down() {
    let bar = [
        ball(0.4, 0.01, DVec3::X * -0.1),
        ball(0.4, 0.01, DVec3::X * 0.1),
    ];
    let surface = Surface::new(0.5, 0.3);
    let c = placed(&bar, DVec3::Y * 0.01, DVec3::Z * 0.1);
    let mut drop =
        Clumps::new("drop", &[c], down(), surface, Time::ms(1.0)).with_wall(floor(surface));
    let energy = books(&drop);
    run(&mut drop, 2.0, 10);
    let now = drop.clump(0);
    assert!(
        (now.position().to_si().z - 0.01).abs() < 1e-8,
        "{}",
        now.position().to_si()
    );
    assert!(
        now.kinetic_energy().to_si() < 1e-15,
        "{:e}",
        now.kinetic_energy().to_si()
    );
    assert!((books(&drop) - energy).abs() < 1e-12);
    // And it goes on lying there.
    run(&mut drop, 1.0, 10);
    assert!((drop.clump(0).position().to_si() - now.position().to_si()).length() < 1e-10);
}

/// The same run is the same bits, on every platform.
#[test]
fn a_heap_is_the_same_bits_everywhere() {
    let mut tray = tray();
    run(&mut tray, 0.4, 4);
    let mut digest = 0xcbf2_9ce4_8422_2325u64;
    for p in &tray.now.paces {
        for x in
            p.at.to_array()
                .into_iter()
                .chain(p.velocity.to_array())
                .chain(p.whirl.to_array())
                .chain(p.facing.to_array())
        {
            digest = (digest ^ x.to_bits()).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    assert!(tray.hits() > 10);
    assert_eq!(digest, 0xee9f_455b_922e_8d13, "{digest:#x}");
}

/// A step that is taken back can be taken again.
#[test]
fn a_restored_heap_goes_the_same_way() {
    let mut tray = tray();
    run(&mut tray, 0.3, 3);
    tray.checkpoint();
    run(&mut tray, 0.1, 1);
    let there = tray.clump(3);
    tray.restore();
    run(&mut tray, 0.1, 1);
    assert_eq!(tray.clump(3), there);
}

/// Its balls are drawn one by one, where they are.
#[test]
fn every_ball_of_every_body_is_shown() {
    let tray = tray();
    let shown: &dyn Bodies = tray.as_bodies().unwrap();
    assert_eq!(shown.count(), 32);
    let fifth = tray.clump(1).ball(1);
    assert_eq!(shown.position(5), fifth.position);
    assert_eq!(shown.radius(5), Some(fifth.radius));
    assert_eq!(shown.value(5), fifth.velocity.to_si().length());
}

/// What cannot be is named.
#[test]
fn impossible_bodies_are_refused_by_name() {
    let good = || ball(0.1, 0.01, DVec3::Z * 0.01);
    let surface = Surface::new(0.5, 0.3);
    let with = |clumps: &[Clump], step: f64| {
        Clumps::new("it", clumps, down(), surface, Time::s(step)).with_wall(floor(surface))
    };
    let refused = |system: Clumps, words: &str| {
        let mut system = system;
        let why = system
            .refusal()
            .unwrap_or_else(|| panic!("{words}: taken"))
            .to_string();
        assert!(why.contains(words), "{why} does not say {words}");
        assert!(system
            .step(Time::ZERO, Time::ms(1.0), &mut Exchange::new())
            .is_err());
    };
    assert!(with(&[Clump::new(&[good()])], 1e-3).refusal().is_none());
    refused(
        with(&[Clump::new(&[good()]), Clump::new(&[])], 1e-3),
        "body 1 has no balls",
    );
    for (words, spoil) in [
        (
            "mass of ball 1",
            (|b| b.mass = Mass::kg(0.0)) as fn(&mut Sphere),
        ),
        ("radius of ball 1", |b| b.radius = Length::m(f64::NAN)),
        ("inertia of ball 1", |b| b.inertia = -1.0),
        ("position of ball 1", |b| {
            b.position = LengthVec::m(f64::NAN, 0.0, 0.0)
        }),
        ("moves by itself", |b| b.spin = DVec3::X),
        ("moves by itself", |b| {
            b.velocity = VelocityVec::m_per_s(1.0, 0.0, 0.0)
        }),
    ] {
        let mut bad = good();
        spoil(&mut bad);
        refused(with(&[Clump::new(&[good(), bad])], 1e-3), words);
    }
    let one = || Clump::new(&[good()]);
    refused(
        with(
            &[one().with_velocity(VelocityVec::m_per_s(f64::NAN, 0.0, 0.0))],
            1e-3,
        ),
        "velocity of body 0",
    );
    refused(
        with(&[one().with_spin(DVec3::X * f64::INFINITY)], 1e-3),
        "spin of body 0",
    );
    refused(with(&[one()], 0.0), "contact step");
    refused(with(&[one()], f64::NAN), "contact step");
    refused(with(&[one()], 0.02), "shorter step");
    refused(with(&[one(), one()], 1e-3), "start overlapping");
    let low = Clump::new(&[good(), ball(0.1, 0.01, DVec3::Z * 0.009)]);
    refused(with(&[low], 1e-3), "ball 1 of body 0 starts inside wall 0");
    let bad = Surface {
        restitution: 1.2,
        friction: 0.0,
    };
    refused(
        with(&[one()], 1e-3).with_wall(plane(DVec3::X, -1.0, bad)),
        "restitution of wall 1",
    );
    refused(
        with(&[one()], 1e-3).with_wall(plane(DVec3::X * 1.001, -1.0, surface)),
        "normal of wall 1",
    );
    refused(
        with(&[one()], 1e-3).with_wall(plane(DVec3::X, f64::NAN, surface)),
        "offset of wall 1",
    );
    let bodies = |gravity: DVec3, surface: Surface, step: f64| {
        Clumps::new(
            "it",
            &[one()],
            AccelerationVec::from_si(gravity),
            surface,
            Time::s(step),
        )
    };
    refused(
        bodies(DVec3::Z * f64::NAN, surface, 1e-3),
        "gravity is not finite",
    );
    refused(
        bodies(DVec3::Z, bad, 1e-3),
        "restitution between the bodies",
    );
    let slick = Surface {
        restitution: 0.0,
        friction: -0.1,
    };
    refused(bodies(DVec3::Z, slick, 1e-3), "friction between the bodies");
    let mut slow = bodies(DVec3::ZERO, surface, 1e-300);
    let err = slow.step(Time::ZERO, Time::s(1.0), &mut Exchange::new());
    assert!(err
        .unwrap_err()
        .to_string()
        .contains("contact steps in one step"));
    let less = Length::m(-1e-3);
    refused(
        with(&[one()], 1e-3).with_rolling_resistance(less),
        "rolling resistance between",
    );
    refused(
        with(&[one()], 1e-3).with_spinning_resistance(less),
        "spinning resistance between",
    );
    let nan = Length::m(f64::NAN);
    refused(
        with(&[one()], 1e-3).with_rolling_resistance(nan),
        "rolling resistance",
    );
    refused(
        with(&[one()], 1e-3).with_spinning_resistance(nan),
        "spinning resistance",
    );
    refused(
        with(&[one()], 1e-3).with_wall(floor(surface).with_rolling_resistance(nan)),
        "rolling resistance of wall 1",
    );
    let mut fine = with(&[one()], 1e-3);
    let err = fine.step(Time::ZERO, Time::s(-1.0), &mut Exchange::new());
    assert!(err.unwrap_err().to_string().contains("time step"));
}

/// Fast enough to be through a wall and out again between two looks, it still hits it.
#[test]
fn nothing_passes_through_a_wall() {
    let bar = [
        ball(0.4, 0.01, DVec3::X * -0.1),
        ball(0.4, 0.01, DVec3::X * 0.1),
    ];
    let surface = Surface::new(1.0, 0.0);
    let c = placed(&bar, DVec3::Y * 0.5, DVec3::Z * 0.5)
        .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -900.0))
        .with_spin(DVec3::Y * 40.0);
    let mut fast =
        Clumps::new("fast", &[c], down(), surface, Time::ms(1.0)).with_wall(floor(surface));
    let energy = books(&fast);
    run(&mut fast, 0.01, 1);
    assert!(fast.hits() >= 1);
    let low = fast
        .clump(0)
        .ball(0)
        .position
        .to_si()
        .z
        .min(fast.clump(0).ball(1).position.to_si().z);
    assert!(low > 0.01, "{low}");
    println!(
        "{} hits, out by {:e} of {energy}",
        fast.hits(),
        books(&fast) - energy
    );
    assert!((books(&fast) / energy - 1.0).abs() < 1e-12);
    let wall = Hit::Wall((0, 0), 0);
    assert!(fast.spot(&fast.now.paces, wall).gap > 0.0);
}

/// Rods, jacks, plates and balls in a tray, all unlike, `heavy` saying whether in weight too.
fn mixed(seed: u64, friction: f64, heavy: bool) -> Clumps {
    let mut rng = Rng::for_index(1000, seed);
    let surface = Surface::new(rng.range(0.0, 1.0), friction);
    let r = 0.01;
    let mut clumps = Vec::new();
    for k in 0..12usize {
        let m = if heavy { rng.range(0.001, 0.1) } else { 0.01 };
        let places: Vec<DVec3> = match k % 4 {
            0 => (0..5)
                .map(|i| DVec3::X * (0.012 * (i as f64 - 2.0)))
                .collect(),
            1 => [DVec3::ZERO, DVec3::X, DVec3::Y, DVec3::Z]
                .iter()
                .map(|d| *d * 0.018)
                .collect(),
            2 => (0..9)
                .map(|i| DVec3::new((i % 3) as f64 - 1.0, (i / 3) as f64 - 1.0, 0.0) * 0.014)
                .collect(),
            _ => vec![DVec3::ZERO],
        };
        let shape: Vec<Sphere> = places.iter().map(|d| ball(m, r, *d)).collect();
        let turn = DVec3::new(rng.unit(), rng.unit(), rng.unit()) * 3.0;
        let at = DVec3::new(
            0.08 * (k % 2) as f64 - 0.04,
            0.08 * (k / 2 % 2) as f64 - 0.04,
            0.06 + 0.09 * (k / 4) as f64,
        );
        clumps.push(placed(&shape, turn, at).with_spin(turn * rng.range(0.0, 10.0)));
    }
    let mut tray =
        Clumps::new("tray", &clumps, down(), surface, Time::ms(1.0)).with_wall(floor(surface));
    for n in [DVec3::X, DVec3::NEG_X, DVec3::Y, DVec3::NEG_Y] {
        tray = tray.with_wall(plane(n, -0.085, surface));
    }
    tray
}

/// Trays that would be refused though nothing is wrong with them. In the first two the contacts
/// have settled, to the rounding of a stretch cut short by a hit or to what does after long, and
/// to ask them again for the finest there is would find them wanting. In the last, jammed by
/// friction, they go round between answers unless they go part of the way. One tray in fifty does
/// either within half a second, and which ones changes with every bit of the motion before it.
#[test]
fn a_jammed_tray_is_not_refused() {
    for (seed, friction, heavy, steps) in [
        (148, 1.0, true, 5),
        (167, 2.0, false, 2),
        (154, 2.0, true, 4),
    ] {
        let mut tray = mixed(seed, friction, heavy);
        let energy = books(&tray);
        for k in 0..steps {
            if let Err(e) = tray.step(Time::ZERO, Time::ms(100.0), &mut Exchange::new()) {
                panic!("{seed}: step {k}: {e}");
            }
            assert!(deepest(&tray) > -KEPT, "{seed}: {:e}", deepest(&tray));
            assert!(
                tray.now.unsettled > -1e-6,
                "{seed}: {:e}",
                tray.now.unsettled
            );
        }
        assert!((books(&tray) - energy).abs() < 1e-12 * energy);
    }
}

/// A plate dropped spinning on another that lies on ice: the friction between them brings the two
/// round together. The floor pushes straight up, so what they turn about the upright, about the
/// middle of the two, is still what it was, and so is how fast that middle goes.
#[test]
fn a_plate_brings_round_the_one_it_lies_on() {
    let plate: Vec<Sphere> = (0..9)
        .map(|i| {
            ball(
                0.1,
                0.01,
                DVec3::new((i % 3) as f64 - 1.0, (i / 3) as f64 - 1.0, 0.0) * 0.02,
            )
        })
        .collect();
    let under = placed(&plate, DVec3::ZERO, DVec3::Z * 0.01);
    let over = placed(&plate, DVec3::Z * 0.4, DVec3::new(0.004, 0.002, 0.035))
        .with_velocity(VelocityVec::m_per_s(0.05, 0.0, 0.0))
        .with_spin(DVec3::Z * 8.0);
    let mut ice = Clumps::new(
        "ice",
        &[under, over],
        down(),
        Surface::new(0.1, 0.8),
        Time::ms(1.0),
    )
    .with_wall(floor(Surface::new(0.1, 0.0)));
    let total = |s: &Clumps| {
        let (a, b) = (s.clump(0), s.clump(1));
        let apart = (b.position() - a.position()).to_si();
        let going = (b.velocity() - a.velocity()).to_si();
        let turning = a.angular_momentum() + b.angular_momentum() + apart.cross(going) * 0.45;
        (turning.z, (a.velocity() + b.velocity()).to_si().truncate())
    };
    let ((l, v), energy) = (total(&ice), books(&ice));
    run(&mut ice, 1.0, 10);
    let (l2, v2) = total(&ice);
    let (a, b) = (ice.clump(0), ice.clump(1));
    println!(
        "{} hits, spins {} and {}, out by {:e} of {l}",
        ice.hits(),
        a.spin(),
        b.spin(),
        l2 - l
    );
    let pressed = ice
        .now
        .held
        .iter()
        .filter(|t| matches!(t.hit, Hit::Pair(..)) && t.load > 0.0);
    assert!(pressed.count() >= 3);
    assert!((a.spin() - b.spin()).length() < 1e-6 && a.spin().z > 1.0);
    // Impulses keep it to rounding. What does not is moving the two apart where they have sunk, by
    // some micrometres in all, while one slides past the other at 0.05 m/s: 1e-6 of what there is.
    assert!((l2 - l).abs() < 1e-5 * l, "{:e}", l2 - l);
    assert!((v2 - v).length() < 1e-13);
    assert!((books(&ice) - energy).abs() < 1e-12);
}

/// Bouncing with nothing lost, a rod a hundred times as long as its ends are thick keeps all it
/// has, though it turns so slowly beside how fast it could turn about its own length.
#[test]
fn a_slim_rod_bounces_as_a_stout_one_does() {
    for k in 0..8 {
        let bar = [
            ball(0.4, 0.001, DVec3::X * -0.1),
            ball(0.4, 0.001, DVec3::X * 0.1),
        ];
        let c = placed(&bar, DVec3::Y * (0.4 * k as f64), DVec3::Z * 0.12)
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -0.12))
            .with_spin(DVec3::Y * 10.0);
        let before = c.kinetic_energy().to_si();
        let surface = Surface::new(1.0, 0.0);
        let mut sky = Clumps::new("rod", &[c], AccelerationVec::ZERO, surface, Time::ms(1.0))
            .with_wall(floor(surface));
        run(&mut sky, 1.0, 1);
        assert!(sky.hits() > 0, "{k}");
        let kept = sky.clump(0).kinetic_energy().to_si() / before;
        assert!((kept - 1.0).abs() < 1e-11, "{k}: kept {kept}");
    }
}

/// One ball lying on another on ice, the upper turning about the line between them or across it.
/// The resistance between them slows the one and turns the other at `lever g / (0.4 r^2)`.
#[test]
fn two_bodies_resist_turning_on_each_other_alike() {
    let (r, lever, t) = (0.03, 0.001, 0.02);
    let k = lever * G / (0.4 * r * r);
    for (axis, rolling, spinning) in [
        (DVec3::Z, 0.5 * lever, lever),
        (DVec3::Y, lever, 0.5 * lever),
    ] {
        let under = Clump::new(&[ball(0.2, r, DVec3::Z * r)]);
        let over = Clump::new(&[ball(0.2, r, DVec3::Z * (3.0 * r))]).with_spin(axis * 10.0);
        let ice = Surface::new(0.0, 0.0);
        let mut pair = Clumps::new("pair", &[under, over], down(), ice, Time::ms(1.0))
            .with_wall(floor(ice))
            .with_rolling_resistance(Length::m(rolling))
            .with_spinning_resistance(Length::m(spinning));
        run(&mut pair, t, 2);
        let (under, over) = (pair.clump(0).spin(), pair.clump(1).spin());
        assert!((under - axis * (k * t)).length() < 1e-10, "{under}");
        assert!((over - axis * (10.0 - k * t)).length() < 1e-10, "{over}");
        // Until the two turn as one, and from there they are left alone.
        run(&mut pair, 0.5, 5);
        let (under, over) = (pair.clump(0).spin(), pair.clump(1).spin());
        assert!((under - axis * 5.0).length() < 1e-10, "{under}");
        assert!((over - axis * 5.0).length() < 1e-10, "{over}");
    }
}

/// A shell with a weight to one side of its middle, held up by a resistance to rolling it cannot
/// overcome. Turning about the upright it goes on at the rate it had, and faces where that says.
#[test]
fn a_leaning_body_held_from_tipping_turns_on() {
    let r = 0.05;
    let set = [
        Sphere::shell(Mass::kg(0.1), Length::m(r), LengthVec::ZERO),
        ball(0.4, 0.01, DVec3::new(0.02, 0.0, -0.01)),
    ];
    let out = |h: f64, lever: f64, spin: DVec3| {
        let c = placed(&set, DVec3::Y * 0.6, DVec3::Z * r);
        // About the point it touches at, which is still.
        let going = spin.cross(c.position().to_si());
        let c = c.with_spin(spin).with_velocity(VelocityVec::from_si(going));
        let grip = Surface::new(0.0, 1.0);
        let wall = floor(grip).with_rolling_resistance(Length::m(lever));
        let mut table = Clumps::new("table", &[c], down(), grip, Time::s(h)).with_wall(wall);
        run(&mut table, 0.5, 1);
        table.clump(0)
    };
    let spin = DVec3::Z * 12.0;
    let errors: Vec<f64> = [2e-3, 1e-3, 5e-4]
        .into_iter()
        .map(|h| {
            let c = out(h, 0.5, spin);
            assert!((c.spin() - spin).length() < 1e-8, "{}", c.spin());
            let want = turned(spin * 0.5);
            (c.orientation() * DVec3::X - want * DVec3::X).length()
        })
        .collect();
    println!("facing out by {errors:?}");
    for pair in errors.windows(2) {
        assert!((pair[0] / pair[1] - 4.0).abs() < 0.1, "{errors:?}");
    }
    // Rolled over by a resistance at its limit there is no closed form, but it goes to one
    // answer, and as fast.
    let places: Vec<DVec3> = [1e-3, 5e-4, 2.5e-4, 1.25e-4]
        .into_iter()
        .map(|h| out(h, 0.002, DVec3::new(1.0, 2.0, 12.0)).position().to_si())
        .collect();
    let steps: Vec<f64> = places.windows(2).map(|p| (p[1] - p[0]).length()).collect();
    println!("moving by {steps:?}");
    for pair in steps.windows(2) {
        assert!((pair[0] / pair[1] - 4.0).abs() < 0.3, "{steps:?}");
    }
}

/// Thrown across a slope without a spin a ball slides, and its slip curls: `A u_down + B |u|` falls
/// at `B^2 - A^2`, `A = g sin` and `B = 3.5 mu g cos`. As it does for a ball that is not a clump.
#[test]
fn a_clump_thrown_across_a_slope_slides_to_the_closed_form() {
    let (r, v, mu) = (0.05, 3.0, 0.15);
    let slope = 15f64.to_radians();
    let (sin, cos) = slope.sin_cos();
    let n = DVec3::new(sin, 0.0, cos);
    let along = DVec3::new(cos, 0.0, -sin);
    let (a, b) = (G * sin, 3.5 * mu * G * cos);
    let t = 0.6 * b * v / (b * b - a * a);
    let surface = Surface::new(0.0, mu);
    let mut errors = Vec::new();
    for h in [2e-3, 1e-3, 5e-4] {
        let c =
            Clump::new(&[ball(0.2, r, n * r)]).with_velocity(VelocityVec::from_si(DVec3::Y * v));
        let mut hill = Clumps::new("hill", &[c], down(), surface, Time::s(h))
            .with_wall(plane(n, 0.0, surface));
        run(&mut hill, t, 1);
        let now = hill.clump(0);
        let slip = now.velocity().to_si() - (now.spin() * r).cross(n);
        assert!(slip.length() > 0.9 && slip.dot(along) > 0.1, "{slip}");
        let left = a * slip.dot(along) + b * slip.length();
        errors.push((left - (b * v - (b * b - a * a) * t)).abs() / b);
    }
    println!("{errors:?}");
    assert!(errors[2] < 1e-6, "{errors:?}");
    for pair in errors.windows(2) {
        assert!((3.5..4.5).contains(&(pair[0] / pair[1])), "{errors:?}");
    }
}

/// However long the step it is given, a body that turns fast is not carried far round in one.
#[test]
fn a_fast_top_is_given_shorter_steps() {
    let c = Clump::new(&[
        ball(1.0, 0.03, DVec3::X * -0.03),
        ball(1.0, 0.03, DVec3::X * 0.03),
    ])
    .with_spin(DVec3::new(80.0, 20.0, 40.0));
    let truth = turned(c.angular_momentum() / c.inertia().y_axis.y) * DVec3::X;
    let still = Surface::frictionless_elastic();
    let mut alone = Clumps::new("top", &[c], AccelerationVec::ZERO, still, Time::ms(10.0));
    run(&mut alone, 1.0, 1);
    let out = (alone.clump(0).orientation() * DVec3::X - truth).length();
    // A tenth of a radian a stretch is out by some 0.1^2 / 12 of the angle, here 90 rad.
    println!("out by {out}");
    assert!(out < 0.1, "{out}");
}

/// A body's balls are where it has turned them to and go as it does, and it can be given another
/// spin wherever it is facing.
#[test]
fn a_bodys_balls_go_round_with_it() {
    let (a, w, t) = (0.1, 3.0, 0.7);
    let c = Clump::new(&[
        ball(0.4, 0.01, DVec3::X * -a),
        ball(0.4, 0.01, DVec3::X * a),
    ])
    .with_spin(DVec3::Z * w);
    let still = Surface::frictionless_elastic();
    let mut alone = Clumps::new("bell", &[c], AccelerationVec::ZERO, still, Time::ms(1.0));
    run(&mut alone, t, 1);
    let now = alone.clump(0);
    let (sin, cos) = (w * t).sin_cos();
    let b = now.ball(1);
    assert!((b.position.to_si() - DVec3::new(cos, sin, 0.0) * a).length() < 1e-12);
    assert!((b.velocity.to_si() - DVec3::new(-sin, cos, 0.0) * (a * w)).length() < 1e-12);
    assert!((b.spin - DVec3::Z * w).length() < 1e-12);
    let other = DVec3::new(1.0, -2.0, 0.5);
    assert!((now.with_spin(other).spin() - other).length() < 1e-14);
}

/// Alone in the open two bodies' momentum is in the ledger, and it is not where a wall or gravity
/// takes some.
#[test]
fn the_ledger_holds_momentum_only_where_nothing_takes_it() {
    let c = Clump::new(&lopsided()).with_velocity(VelocityVec::m_per_s(1.0, -2.0, 3.0));
    let still = Surface::frictionless_elastic();
    let ms = Time::ms(1.0);
    let open = Clumps::new(
        "open",
        std::slice::from_ref(&c),
        AccelerationVec::ZERO,
        still,
        ms,
    );
    let held = |s: &Clumps, what: &str| s.ledger().get(what).unwrap_or(0.0);
    assert!((held(&open, crate::conserved::MOMENTUM_X) - 1.8).abs() < 1e-14);
    assert!((held(&open, crate::conserved::MOMENTUM_Y) + 3.6).abs() < 1e-14);
    assert!((held(&open, crate::conserved::MOMENTUM_Z) - 5.4).abs() < 1e-14);
    assert_eq!(
        held(
            &Clumps::new("fall", std::slice::from_ref(&c), down(), still, ms),
            crate::conserved::MOMENTUM_X
        ),
        0.0
    );
    let walled = Clumps::new("walled", &[c], AccelerationVec::ZERO, still, ms).with_wall(plane(
        DVec3::Z,
        -1.0,
        still,
    ));
    assert_eq!(held(&walled, crate::conserved::MOMENTUM_X), 0.0);
    let read: Vec<(String, f64)> = walled
        .readings()
        .iter()
        .map(|r| (r.label.to_string(), r.value))
        .collect();
    assert_eq!(read[0], ("hits".to_string(), 0.0));
    assert!((read[1].1 - 0.5 * 1.8 * 14.0).abs() < 1e-13);
}

/// A ball far along a floor is as near to it as one that is not.
#[test]
fn a_ball_far_along_a_floor_still_reaches_it() {
    let surface = Surface::new(0.0, 0.5);
    let c = Clump::new(&[ball(0.2, 0.05, DVec3::new(1e12, 0.0, 0.051))]);
    let mut far =
        Clumps::new("far", &[c], down(), surface, Time::ms(1.0)).with_wall(floor(surface));
    run(&mut far, 0.1, 1);
    let z = far.clump(0).position().to_si().z;
    assert!((z - 0.05).abs() < 1e-9, "{z}");
}

/// Two places on springs: how fast each goes out once neither is pressed. `answers[i][j]` is how a
/// push on `j` parts `i`, `e` the restitution at each, `up` how much higher the second is and `v` how fast
/// each comes in. A place is off, going in on `k`, or coming out on `k / e^2` from its dent, and
/// between one change and the next the motion is a sum of sines; when a change comes is found by
/// halving.
fn on_springs(answers: [[f64; 2]; 2], k: f64, e: [f64; 2], up: f64, v: [f64; 2]) -> [f64; 2] {
    #[derive(Clone, Copy, PartialEq)]
    enum Is {
        Off,
        In,
        Out,
    }
    let (mut y, mut u) = ([0.0, -up], v);
    let (mut is, mut dent) = ([Is::In, Is::Off], [0.0, 0.0]);
    loop {
        let hard = [0, 1].map(|i| match is[i] {
            Is::Off => 0.0,
            Is::In => k,
            Is::Out => k / (e[i] * e[i]),
        });
        // `z'' = -M z` for how far each spring is squeezed, each of the two swings by itself.
        let from = [0, 1].map(|i| if is[i] == Is::Out { dent[i] } else { 0.0 });
        let z = [y[0] - from[0], y[1] - from[1]];
        let m = [0, 1].map(|i| [0, 1].map(|j| answers[i][j] * hard[j]));
        let (half, det) = (
            0.5 * (m[0][0] + m[1][1]),
            m[0][0] * m[1][1] - m[0][1] * m[1][0],
        );
        let split = (half * half - det).sqrt();
        let squares = [half + split, half - split];
        // The parts of a vector along the two ways: (M - b) x / (a - b) is that along the first.
        let of = |x: [f64; 2]| {
            let first = [0, 1].map(|i| {
                (m[i][0] * x[0] + m[i][1] * x[1] - squares[1] * x[i]) / (squares[0] - squares[1])
            });
            [first, [x[0] - first[0], x[1] - first[1]]]
        };
        let (zs, us) = (of(z), of(u));
        let at = |t: f64| {
            let (mut now, mut going) = (from, [0.0; 2]);
            for w in 0..2 {
                let square = squares[w];
                // One off leaves the other's swing and a way with no spring in it.
                let (c, s, d) = if square > 1e-9 * squares[0] {
                    let r = square.sqrt();
                    ((r * t).cos(), (r * t).sin() / r, -r * (r * t).sin())
                } else {
                    (1.0, t, 0.0)
                };
                for i in 0..2 {
                    now[i] += zs[w][i] * c + us[w][i] * s;
                    going[i] += zs[w][i] * d + us[w][i] * c;
                }
            }
            (now, going)
        };
        // What each would be after `t`, given what it is.
        let next = |t: f64| {
            let (y, u) = at(t);
            [0, 1].map(|i| match is[i] {
                Is::Off if y[i] > dent[i] && dent[i] == 0.0 => Is::In,
                Is::Off if y[i] > dent[i] => Is::Out,
                Is::In if u[i] < 0.0 => Is::Out,
                Is::Out if y[i] < dent[i] => Is::Off,
                Is::Out if k * y[i] < hard[i] * (y[i] - dent[i]) * (1.0 - 1e-12) => Is::In,
                same => same,
            })
        };
        let look = 1e-3 / squares[0].sqrt();
        let mut late = look;
        while next(late) == is {
            late += look;
        }
        let mut soon = late - look;
        for _ in 0..80 {
            let middle = 0.5 * (soon + late);
            if next(middle) == is {
                soon = middle;
            } else {
                late = middle;
            }
        }
        let then = next(late);
        (y, u) = at(late);
        for i in 0..2 {
            if is[i] == Is::In && then[i] == Is::Out {
                dent[i] = y[i] * (1.0 - e[i] * e[i]);
            }
        }
        is = then;
        if is == [Is::Off, Is::Off] {
            return u.map(|u| -u);
        }
    }
}

/// Three balls 100 mm from first to last, 0.1 kg, the last `higher` than the first, coming down at
/// 1 m/s. The middle one is clear of the floor, so that there are two to share a hit.
fn uneven(higher: f64) -> Clump {
    let level = (0.05f64 * 0.05 - 0.25 * higher * higher).sqrt();
    let ends = [-1.0, 0.0, 1.0].map(|s: f64| {
        let up = 0.01 + 0.5 * higher * (1.0 + s) + 0.02 * (1.0 - s * s);
        ball(0.1 / 3.0, 0.01, DVec3::new(s * level, 0.0, up))
    });
    Clump::new(&ends).with_velocity(VelocityVec::m_per_s(0.0, 0.0, -1.0))
}

/// In a tray of one floor and no gravity, with contacts that give.
fn giving(bodies: &[Clump], surface: Surface, k: f64) -> Clumps {
    Clumps::new(
        "giving",
        bodies,
        AccelerationVec::ZERO,
        surface,
        Time::ms(2.0),
    )
    .with_wall(floor(surface))
    .with_contact_stiffness(Stiffness::from_si(k))
}

/// Steel, glass and nylon: Young's modulus in Pa, and Poisson's ratio.
const MADE_OF: [(f64, f64); 3] = [(206e9, 0.3), (70e9, 0.22), (3e9, 0.4)];

fn made_of((e, v): (f64, f64)) -> Elasticity {
    Elasticity::new(Pressure::from_si(e), v)
}

/// As [`giving`], by any of the three a contact can give by.
fn on_contacts(land: Clumps, give: Give) -> Clumps {
    match give {
        Give::Stiffness(k) => land.with_contact_stiffness(Stiffness::from_si(k)),
        Give::Modulus(e) => land.with_contact_modulus(Pressure::from_si(e)),
        Give::Each => {
            // Of steel, but for what says otherwise.
            let mut land = land;
            let bodies = land.bodies.iter_mut().map(|c| &mut c.elasticity);
            for made in bodies.chain(land.walls.iter_mut().map(|w| &mut w.elasticity)) {
                made.get_or_insert(made_of(MADE_OF[0]));
            }
            land
        }
        Give::Creep(_) => unreachable!("nobody asks for that"),
    }
}

/// How a hit of the first ball on the floor leaves the bodies, and the contacts of it.
fn first_hit(land: &Clumps) -> super::Landed {
    let (was, hit) = (&land.now.paces, Hit::Wall((0, 0), 0));
    land.followed(was, hit, land.give().unwrap())
        .unwrap_or_else(|w| panic!("{w}"))
}

/// Following a swing in parts of `T / 400` puts its phase out by `(2 pi / 400)^2 / 24` of the `pi`
/// radians a hit lasts, and coming out on the stiffer spring starts late by
/// `(2 pi / 400)^2 / 8 (1 - e^2) / e` of the speed.
const PHASE: f64 = 3.3e-5;
fn turning_round(e: f64) -> f64 {
    let parts = 400.0f64.max(40.0 / e);
    (std::f64::consts::TAU / parts).powi(2) / 8.0 * (1.0 - e * e) / e
}

/// Contacts that give let the second end share the hit, and by how much is the closed form's: from
/// both together, through both in part, to the first by itself. With what it takes and with friction
/// that slides one way all along, which turns the bar besides.
#[test]
fn an_end_that_comes_late_shares_what_is_left_of_the_hit() {
    let k = 1e6;
    let mut furthest = [0.0f64; 2];
    for (e, mu) in [(1.0, 0.0), (0.5, 0.0), (1.0, 0.3), (0.5, 0.3)] {
        let mut shared = 0;
        for higher in [0.0, 1e-7, 1e-6, 1e-5, 3e-5, 1e-4, 2e-4, 3e-4, 1e-3, 5e-3] {
            for spin in [0.0, 12.0] {
                let surface = Surface::new(e, mu);
                let c = uneven(higher)
                    .with_velocity(VelocityVec::m_per_s(5.0, 0.0, -1.0))
                    .with_spin(DVec3::Y * spin);
                let land = giving(&[c], surface, k);
                let was = &land.now.paces;
                let (m, i) = (0.1, land.bodies[0].inertia().y_axis.y);
                let hits = [0, 2].map(|k| Hit::Wall((0, k), 0));
                let arms = hits.map(|h| land.spot(was, h).arms[1]);
                let answers = arms.map(|a| {
                    arms.map(|b| {
                        let j = DVec3::new(-mu, 0.0, 1.0);
                        (j / m + (DVec3::Y * (b.cross(j).y / i)).cross(a)).z
                    })
                });
                let slides = |p: &super::Pace, n: usize| {
                    land.rate(std::slice::from_ref(p), hits[n], &land.spot(was, hits[n]))
                        .0
                };
                let v = [0, 1].map(|n| -slides(&was[0], n).z);
                let want = on_springs(answers, k, [e; 2], higher, v);
                let (now, given) = first_hit(&land);
                if (e, mu) == (1.0, 0.0) {
                    // Nothing takes any energy, to rounding however closely the hit is followed.
                    let kept = land.lost(was, &now).abs();
                    assert!(kept < 1e-13, "{higher:e} m: {kept:e} J of 1.3");
                }
                // The faster of the two, and a phase and a turning round.
                let fast = v[0].max(v[1]);
                let close = fast * (PHASE + turning_round(e));
                for (n, want) in want.iter().enumerate() {
                    let after = slides(&now[0], n);
                    assert!(after.x > 1.0, "it is to slide one way all along: {after}");
                    let out = (after.z - want).abs();
                    let which = usize::from(e < 1.0);
                    furthest[which] = furthest[which].max(out);
                    assert!(
                        out < close,
                        "e {e}, mu {mu}, {higher:e} m, {spin} rad/s: {out:e} from {}",
                        want
                    );
                }
                shared += usize::from(given.iter().any(|t| t.hit == hits[1] && t.load > 0.0));
            }
        }
        assert!((10..20).contains(&shared), "{shared} shared");
    }
    println!("out by {furthest:?} m/s at the most, with nothing lost and with some");
}

/// The mean over a part of a depth that goes through nothing is the triangle over the length: a
/// quarter of how far it goes either side when nothing is half way.
#[test]
fn a_place_met_in_a_part_presses_for_what_is_left_of_it() {
    for (middle, mean) in [
        (-3.0, 0.0),
        (-2.0, 0.0),
        (0.0, 0.5),
        (1.0, 1.125),
        (2.0, 2.0),
    ] {
        assert_eq!(pressed(middle, 2.0), mean, "{middle}");
    }
    assert_eq!(
        [pressed(0.7, 0.0), pressed(0.0, 0.0), pressed(-0.7, 0.0)],
        [0.7, 0.0, 0.0]
    );
}

/// A bar turning about a middle that is still, caught at one end from below and then at the other
/// from above. All that brings the second in is the turning.
#[test]
fn a_turning_bar_is_caught_at_both_ends() {
    let (k, e, l) = (1e6, 1.0, 0.05);
    let surface = Surface::new(e, 0.0);
    for up in [0.0, 1e-5, 1e-4] {
        let bar = [-l, 0.0, l].map(|x| ball(0.1 / 3.0, 0.01, DVec3::X * x));
        let bar = Clump::new(&bar).with_spin(DVec3::Y * -20.0);
        // So heavy that it stays.
        let jaw = Clump::new(&[
            ball(1e9, 0.01, DVec3::new(-l, 0.0, -0.02)),
            ball(1e9, 0.01, DVec3::new(l, 0.0, 0.02 + up)),
        ]);
        let none = AccelerationVec::ZERO;
        let land = Clumps::new("jaw", &[jaw, bar], none, surface, Time::ms(1.0))
            .with_contact_stiffness(Stiffness::from_si(k));
        let (was, hits) = (
            &land.now.paces,
            [Hit::Pair((0, 0), (1, 0)), Hit::Pair((0, 1), (1, 2))],
        );
        let (now, _) = land.followed(was, hits[0], Give::Stiffness(k)).unwrap();
        // The second pushes down, on the far side: it turns the bar the same way.
        let turns = l * l / land.bodies[1].inertia().y_axis.y;
        let (own, other) = (10.0 + turns, turns - 10.0);
        let want = on_springs([[own, other], [other, own]], k, [e; 2], up, [1.0, 1.0]);
        for (hit, want) in hits.iter().zip(want) {
            let spot = land.spot(was, *hit);
            let after = land.rate(&now, *hit, &spot).0.dot(spot.normal);
            assert!(
                (after - want).abs() < PHASE,
                "{up:e} m: {after}, not {want}"
            );
        }
    }
}

/// With nothing given back both ends stop, whichever comes first, since stopping the one drives the
/// other on. To what a stop is found to.
#[test]
fn a_bar_that_gives_nothing_back_stops_at_both_ends() {
    let surface = Surface::new(0.0, 0.0);
    for higher in [0.0, 1e-6, 1e-5, 5e-5, 1e-4, 2e-4] {
        let land = giving(&[uneven(higher)], surface, 1e6);
        let (now, given) = first_hit(&land);
        for ball in [0, 2] {
            let there = |t: &&super::Touch| t.hit == Hit::Wall((0, ball), 0);
            let t = given.iter().find(there).unwrap();
            assert!(t.load > 0.0, "{higher:e} m");
            let after = land.rate(&now, t.hit, &t.spot).0.z;
            assert!(after.abs() < 2.0 * STRUCK, "{higher:e} m: {after:e}");
        }
    }
}

/// One end of a leaning bar that rubs: what comes back is `e^2` of the work the pressing took, which
/// is Stronge's rule. Against the impulse the speeds go in straight lines, bent where the end stops
/// sliding, and it parts slower or faster than `e` of what it met at.
#[test]
fn a_leaning_end_that_rubs_gives_back_the_work_and_not_the_speed() {
    let (mut slower, mut faster) = (0, 0);
    for e in [0.3, 0.5, 1.0] {
        for mu in [0.2, 0.6, 1.2] {
            for along in [-1.0, -0.2, 0.2, 1.0] {
                let surface = Surface::new(e, mu);
                let bar = [-0.05, 0.0, 0.05].map(|x| ball(0.1 / 3.0, 0.01, DVec3::X * x));
                let c = placed(&bar, DVec3::Y * -0.6, DVec3::Z * 0.0382322)
                    .with_velocity(VelocityVec::m_per_s(along, 0.0, -1.0));
                let land = giving(&[c], surface, 1e6);
                let (was, hit) = (&land.now.paces, Hit::Wall((0, 0), 0));
                let spot = land.spot(was, hit);
                assert!(spot.gap.abs() < 1e-6, "{}", spot.gap);
                let answers = land.answers(was);
                let (x, z) = (
                    Clumps::yields(&answers, hit, &spot, DVec3::X),
                    Clumps::yields(&answers, hit, &spot, DVec3::Z),
                );
                let (across, both, up) = (x.x, x.z, z.z);
                let (mut slide, mut rise) = (along, -1.0);
                let (mut took, mut back) = (0.0, 0.0);
                loop {
                    // Sliding, or stuck if there is friction for it, or turned back.
                    let grip = if slide != 0.0 {
                        -mu * f64::signum(slide)
                    } else {
                        (-both / across).clamp(-mu, mu)
                    };
                    let (rises, slides) = (up + grip * both, both + grip * across);
                    let mut push = f64::INFINITY;
                    if slide * slides < 0.0 {
                        push = -slide / slides;
                    }
                    let mut stops = false;
                    if rise < 0.0 && rises > 0.0 && -rise / rises <= push {
                        (push, stops) = (-rise / rises, true);
                    }
                    let mut over = false;
                    if rise >= 0.0 {
                        // `rise p + rises p^2 / 2` more is all there is to come.
                        let more = e * e * took - back;
                        let to = ((rise * rise + 2.0 * rises * more).sqrt() - rise) / rises;
                        if to <= push {
                            (push, over) = (to, true);
                        }
                    }
                    let work = push * (rise + 0.5 * rises * push);
                    if rise < 0.0 {
                        took -= work;
                    } else {
                        back += work;
                    }
                    rise = if stops { 0.0 } else { rise + rises * push };
                    slide = if push == -slide / slides {
                        0.0
                    } else {
                        slide + slides * push
                    };
                    if over {
                        break;
                    }
                }
                let (now, _) = first_hit(&land);
                let after = land.rate(&now, hit, &spot).0;
                // Where it stops sliding is within a part of the hit, and its friction is wrong by
                // up to twice itself for that long: `2 mu` times `2 pi / 400` of the speed, which is
                // `0.006` at the least friction here. The most it is out by is a fifth of that.
                let out = (after.z - rise).abs().max((after.x - slide).abs());
                assert!(out < 2e-3, "e {e}, mu {mu}, {along}: {out:e} from {rise}");
                slower += usize::from(rise < e - 0.05);
                faster += usize::from(rise > e + 0.05);
            }
        }
    }
    println!("{slower} part slower than their restitution and {faster} faster");
    assert!(slower > 3 && faster > 3, "{slower} {faster}");
}

/// Two bars meeting, each the other's reflection, are one bar on a wall twice as stiff. Without
/// friction, since two such slide along together and do not rub.
#[test]
fn two_that_mirror_each_other_meet_as_one_does_a_wall() {
    for e in [1.0, 0.5, 0.0] {
        let surface = Surface::new(e, 0.0);
        let mut wall = giving(&[uneven(1e-4)], surface, 2e6);
        let above = uneven(1e-4);
        let below: Vec<Sphere> = (0..3)
            .map(|n| {
                let mut b = above.ball(n);
                (b.velocity, b.spin) = (VelocityVec::ZERO, DVec3::ZERO);
                b.position = LengthVec::from_si(b.position.to_si() * DVec3::new(1.0, 1.0, -1.0));
                b
            })
            .collect();
        let below = Clump::new(&below).with_velocity(VelocityVec::m_per_s(0.0, 0.0, 1.0));
        let none = AccelerationVec::ZERO;
        let mut pair = Clumps::new("pair", &[below, above], none, surface, Time::ms(1.0))
            .with_contact_stiffness(Stiffness::from_si(1e6));
        // Not a hit in no time, which these are not the same as.
        run(&mut wall, 1e-5, 1);
        run(&mut pair, 1e-5, 1);
        let (a, b, c) = (wall.clump(0), pair.clump(1), pair.clump(0));
        // What gives nothing back stops.
        assert!(e == 0.0 || a.spin().length() > 1e-3, "e {e}: {}", a.spin());
        let out = (a.velocity().to_si() - b.velocity().to_si()).length();
        assert!(out < 1e-9, "e {e}: {out:e} m/s");
        assert!((a.spin() - b.spin()).length() < 1e-7, "e {e}");
        assert!((b.spin() + c.spin()).length() < 1e-7, "e {e}");
    }
}

/// A contact far stiffer than anything here is a hit in no time: one end and then the other.
#[test]
fn a_hit_on_what_hardly_gives_is_a_hit_in_no_time() {
    let surface = Surface::new(1.0, 0.0);
    let spin = |k: Option<f64>| {
        let none = AccelerationVec::ZERO;
        let mut land = Clumps::new("bar", &[uneven(1e-5)], none, surface, Time::ms(1.0))
            .with_wall(floor(surface));
        if let Some(k) = k {
            land = land.with_contact_stiffness(Stiffness::from_si(k));
        }
        run(&mut land, 1e-3, 1);
        assert_eq!(land.hits(), if k == Some(1e6) { 1 } else { 2 });
        land.clump(0).spin().y
    };
    let (none, hard, soft) = (spin(None), spin(Some(1e13)), spin(Some(1e6)));
    // A bar turns by `v / l` of what its ends are out by.
    assert!((hard - none).abs() < 4.0 * PHASE / 0.05, "{hard} {none}");
    println!("{none} rad/s in no time and {soft} on 1e6 N/m");
    assert!((none + 7.635).abs() < 1e-3, "{none}");
    assert!((soft + 0.2826).abs() < 1e-3, "{soft}");
}

/// One ball is given back what it was told to be, and what it rubs by is [`resolve`]'s: a hit in
/// one place that does not press harder for sliding does not care how long it took.
#[test]
fn one_ball_that_gives_hits_as_one_that_does_not() {
    for e in [0.0, 0.01, 0.05, 0.1, 0.13, 0.3, 0.7, 1.0] {
        let rubs = [(0.0, 0.0), (0.1, 60.0), (0.8, 60.0)];
        let gives = [Give::Stiffness(1e6), Give::Modulus(1e10)];
        for ((mu, spin), give) in rubs.into_iter().flat_map(|r| gives.map(|g| (r, g))) {
            let surface = Surface::new(e, mu);
            let c = Clump::new(&[ball(0.2, 0.02, DVec3::Z * 0.02)])
                .with_velocity(VelocityVec::m_per_s(0.5, -0.2, -1.5))
                .with_spin(DVec3::new(spin, 5.0, -8.0));
            let none = AccelerationVec::ZERO;
            let mut hard = Clumps::new(
                "one",
                std::slice::from_ref(&c),
                none,
                surface,
                Time::ms(2.0),
            )
            .with_wall(floor(surface));
            let soft =
                Clumps::new("one", &[c], none, surface, Time::ms(2.0)).with_wall(floor(surface));
            let mut soft = on_contacts(soft, give);
            run(&mut hard, 1e-4, 1);
            run(&mut soft, 1e-4, 1);
            let (a, b) = (hard.clump(0), soft.clump(0));
            // What it parts at too much is pressed harder for, and rubbed for besides.
            let close = 1.5 * (if e > 0.0 { turning_round(e) } else { 0.0 } + PHASE);
            let out = a.velocity().to_si() - b.velocity().to_si();
            assert!(out.z.abs() < 1.2 * close, "e {e}, mu {mu}: {out} m/s");
            let across = out.truncate().length();
            assert!(
                across < 1.2 * mu * close + 1e-6,
                "e {e}, mu {mu}: {out} m/s"
            );
            // A solid ball turns by 5/2 of what it is pushed.
            let out = (a.spin() - b.spin()).length() * 0.02;
            assert!(out < 3.0 * mu * close + 2.5e-6, "e {e}, mu {mu}: {out:e}");
        }
    }
}

/// Dropped flat, what gives comes up as what does not: at the restitution times the speed, not
/// turning, however many places share it.
#[test]
fn what_gives_and_lands_flat_comes_up_flat() {
    let by = DVec3::new(0.4, -0.3, 0.2);
    let n = turned(by) * DVec3::Z;
    let shapes = [block(1, 0.05, 0.02), block(3, 0.05, 0.02)];
    let gives = [Give::Stiffness(1e7), Give::Modulus(1e11)];
    for (shape, give) in shapes.iter().flat_map(|s| gives.map(|g| (s, g))) {
        for (e, mu) in [
            (0.0, 0.0),
            (0.0, 0.7),
            (0.3, 0.0),
            (0.5, 0.7),
            (1.0, 0.0),
            (1.0, 0.7),
        ] {
            let surface = Surface::new(e, mu);
            let c = placed(shape, by, n * 0.001).with_velocity(VelocityVec::from_si(n * -2.0));
            let m = c.mass().to_si();
            let none = AccelerationVec::ZERO;
            let drop = Clumps::new("drop", &[c], none, surface, Time::ms(1.0))
                .with_wall(plane(n, 0.0, surface));
            let mut drop = on_contacts(drop, give);
            let heat = run(&mut drop, 0.001, 1);
            let now = drop.clump(0);
            let close = 2.0 * (PHASE + if e > 0.0 { turning_round(e) } else { 0.0 });
            let out = (now.velocity().to_si() - n * (2.0 * e)).length();
            assert!(out < close, "e {e}, mu {mu}: {out:e} m/s out");
            let want = 0.5 * m * 4.0 * (1.0 - e * e);
            let out = (heat - want).abs();
            assert!(out < m * 2.0 * e * close + 1e-10, "e {e}: {out:e} J");
            // With a force to follow, four feet leave together. With one to find they are found to a
            // tenth of `STRUCK` of the speed, over an arm of 20 mm. What rubs is first guessed at as
            // what it was for the load there is, and the rounding in that grows with the load, by a
            // thousand times and more where it goes by the depth to the three halves.
            let followed = mu == 0.0 || matches!(give, Give::Stiffness(_));
            let most = if e > 0.0 {
                if followed {
                    1e-10
                } else {
                    1e-8
                }
            } else {
                0.1 * STRUCK * 2.0 / 0.02
            };
            let spin = now.spin().length();
            assert!(spin < most, "e {e}, mu {mu}: {spin:e} rad/s");
            assert!(drop.hits() == 1 || e == 0.0, "{}", drop.hits());
        }
    }
}

/// Whatever meets, on however many uneven feet: it ends, no energy comes of it, none rubs harder
/// than its friction, and each has what the other lost.
#[test]
fn no_hit_that_gives_gives_energy_back() {
    let mut worst = f64::MAX;
    // By how many feet, by a wall or a body, and by whether nothing, some or all is given back.
    let mut hits = [[[0; 3]; 2]; 5];
    let (mut shared, mut round) = (0, 0);
    for n in 0..4_000u64 {
        let mut rng = Rng::for_index(61, n);
        let two = n % 2 == 1;
        let feet = 1 + (n / 2 % 5) as usize;
        let give = [Give::Stiffness(1e7), Give::Modulus(1e11)][(n / 10 % 2) as usize];
        let (mut upper, mut lower) = (Vec::new(), Vec::new());
        for i in 0..feet + 2 {
            let up = match i {
                0 => 0.01,
                i if i < feet => 0.01 + 3e-4 * rng.unit() * rng.unit(),
                _ => rng.range(0.03, 0.2),
            };
            let at = DVec3::new(rng.range(-0.1, 0.1), rng.range(-0.1, 0.1), up);
            upper.push(ball(rng.range(0.01, 0.5), 0.01, at));
            let under = DVec3::new(at.x, at.y, -at.z);
            lower.push(ball(rng.range(0.01, 0.5), 0.01, under));
        }
        let kind = (rng.unit() * 3.0) as usize;
        let e = [0.0, rng.range(0.01, 1.0), 1.0][kind];
        let mu = rng.range(0.0, 1.5);
        let surface = Surface::new(e, mu);
        let mut any = |size: f64| {
            DVec3::new(rng.unit(), rng.unit(), rng.unit()) * (2.0 * size) - DVec3::splat(size)
        };
        let mut moving = |balls: &[Sphere], way: DVec3| {
            Clump::new(balls)
                .with_velocity(VelocityVec::from_si(any(1.0) + way))
                .with_spin(any(3.0))
        };
        let mut bodies = vec![moving(&upper, -DVec3::Z)];
        let mut hit = Hit::Wall((0, 0), 0);
        if two {
            bodies.insert(0, moving(&lower, DVec3::Z));
            hit = Hit::Pair((0, 0), (1, 0));
        }
        let none = AccelerationVec::ZERO;
        let mut land = Clumps::new("land", &bodies, none, surface, Time::ms(5.0));
        if !two {
            land = land.with_wall(floor(surface));
        }
        let was = &land.now.paces;
        let spot = land.spot(was, hit);
        if -land.rate(was, hit, &spot).0.dot(spot.normal) < 1e-2 {
            continue;
        }
        hits[feet - 1][usize::from(two)][kind] += 1;
        let (now, given) = match land.followed(was, hit, give) {
            Ok(landed) => landed,
            // The fast and light may go round what they meet, and are told so.
            Err(w) if w.to_string().contains("too far round") => {
                round += 1;
                continue;
            }
            Err(w) => panic!("hit {n} with e {e}, mu {mu}: {w}"),
        };
        shared += usize::from(given.iter().filter(|t| t.load > 0.0).count() > 1);
        let scale: f64 = (land.bodies.iter().zip(was))
            .map(|(c, p)| c.mass * p.velocity.length_squared() + p.whirl.dot(c.spin_at(p)))
            .sum();
        worst = worst.min(land.lost(was, &now) / (0.5 * scale));
        for t in &given {
            assert!(t.load >= 0.0, "hit {n}: {}", t.load);
            assert!(
                t.grip.length() <= mu * t.load * (1.0 + 1e-9),
                "hit {n}: {} on {}",
                t.grip.length(),
                t.load
            );
        }
        // About the origin, going round as well as going along. A wall has the rest.
        let all = |paces: &[super::Pace]| {
            (land.bodies.iter().zip(paces)).fold((DVec3::ZERO, DVec3::ZERO), |(p, l), (c, q)| {
                let push = q.velocity * c.mass;
                (p + push, l + q.at.cross(push) + q.whirl)
            })
        };
        let (mut push, mut turn) = (DVec3::ZERO, DVec3::ZERO);
        for t in given.iter().filter(|_| !two) {
            let j = t.spot.normal * t.load + t.grip;
            push += j;
            turn += (was[0].at + t.spot.arms[1]).cross(j);
        }
        let ((p, l), (q, m)) = (all(was), all(&now));
        assert!((q - p - push).length() < 1e-12, "hit {n}: {}", q - p - push);
        assert!((m - l - turn).length() < 1e-12, "hit {n}: {}", m - l - turn);
    }
    println!("{hits:?}, {shared} of them shared; the least any lost was {worst:e}");
    let every = hits.iter().flatten().flatten();
    assert!(every.clone().all(|n| *n > 60) && shared > 1_500, "{hits:?}");
    assert!(round < 40, "{round} refused");
    // Friction too slight to feel makes a little of what the parts leave out, and no more.
    assert!(worst > -1e-8, "{worst:e}");
}

/// A block dropped a tenth of a degree off flat onto a floor that takes some and rubs: it ends
/// lying flat with its books in order, and does the same when it is run again.
#[test]
fn a_block_that_gives_lies_down_nearly_flat() {
    let surface = Surface::new(0.4, 0.5);
    let by = DVec3::new(0.002, 0.001, 0.0);
    let c = placed(&block(2, 0.05, 0.02), by, DVec3::Z * 0.05);
    let mut drop = Clumps::new("drop", &[c], down(), surface, Time::ms(1.0))
        .with_wall(floor(surface))
        .with_contact_stiffness(Stiffness::from_si(1e7));
    drop.checkpoint();
    let heat = run(&mut drop, 1.5, 30);
    let end = drop.clump(0);
    let (at, speed) = (end.position().to_si(), end.velocity().to_si().length());
    assert!(speed < 1e-6, "{speed}");
    assert!((at.z - 0.04).abs() < 1e-6, "{at}");
    // All of the fall is heat: from where its middle was to where it lies.
    let c = placed(&block(2, 0.05, 0.02), by, DVec3::Z * 0.05);
    let fell = 0.4 * G * (c.position().to_si().z - at.z);
    assert!((heat - fell).abs() < 1e-9, "{heat} J of {fell}");
    drop.restore();
    run(&mut drop, 1.5, 30);
    assert_eq!(drop.clump(0), end);
}

/// Balls of 0.1 kg and 10 mm, by where they are and how they go, across and up.
fn balls(of: &[[f64; 4]]) -> Vec<Clump> {
    of.iter()
        .map(|[x, z, across, up]| {
            Clump::new(&[ball(0.1, 0.01, DVec3::new(*x, 0.0, *z))])
                .with_velocity(VelocityVec::m_per_s(*across, 0.0, *up))
        })
        .collect()
}

/// One ball onto two that lie side by side, at once and midway: it comes straight back and they go
/// alike, by `J = (1 + e) m v c / (1 + 2 c^2)` along each line, with `c` the cosine of 30 degrees. Which
/// of the two was written first is nothing to it.
#[test]
fn one_onto_two_at_once_goes_neither_way() {
    let up = 0.02 * 0.75f64.sqrt();
    let gives = [Give::Stiffness(1e6), Give::Modulus(1e10)];
    for (e, give) in [1.0, 0.8, 0.3, 0.0]
        .into_iter()
        .flat_map(|e| gives.map(|g| (e, g)))
    {
        for (left, right) in [(1, 2), (2, 1)] {
            let mut set = [[0.0, up, 0.0, -1.0], [0.0; 4], [0.0; 4]];
            set[left][0] = -0.01;
            set[right][0] = 0.01;
            let surface = Surface::new(e, 0.0);
            let none = AccelerationVec::ZERO;
            let land = Clumps::new("three", &balls(&set), none, surface, Time::ms(1.0));
            let land = on_contacts(land, give);
            let (now, _) = land
                .followed(&land.now.paces, Hit::Pair((0, 0), (1, 0)), give)
                .unwrap();
            let c = 0.75f64.sqrt();
            let j = (1.0 + e) * c / (1.0 + 2.0 * c * c);
            let close = if e == 0.0 {
                STRUCK
            } else {
                PHASE + turning_round(e)
            };
            let want = [
                DVec3::Z * (2.0 * j * c - 1.0),
                DVec3::new(-0.5, 0.0, -c) * j,
                DVec3::new(0.5, 0.0, -c) * j,
            ];
            for (i, want) in [0, left, right].into_iter().zip(want) {
                let out = (now[i].velocity - want).length();
                assert!(
                    out < close,
                    "{give:?}, e {e}, body {i}: out by {out:e} from {want}"
                );
            }
            let aside = now[0].velocity.x.abs();
            // The place it is found at has its gap from the start, and the other where they met half
            // a part later, by when they have gone 2 um across the line they had: 1e-10 m further
            // apart, of the 200 um they sink by.
            let most = if e == 0.0 { STRUCK } else { 1e-6 };
            assert!(aside < most, "{give:?}, e {e}: {aside:e} m/s to one side");
        }
    }
}

/// A blow goes on through what is touched to what that touches, a ball or the floor, whatever is
/// between them, and by as much as the closed form for two places has it. Far enough apart it is
/// one hit and then another.
#[test]
fn a_blow_goes_on_through_what_it_strikes() {
    let k = 1e7;
    let mut furthest: f64 = 0.0;
    // The floor need not give back what the balls do.
    for (e, other) in [(1.0, 1.0), (0.8, 0.8), (0.4, 0.4), (1.0, 0.3), (0.3, 1.0)] {
        for gap in [0.0, 1e-6, 1e-5, 3e-5, 1e-4, 1e-3] {
            let surface = Surface::new(e, 0.0);
            let row = balls(&[
                [0.0, 0.0, 1.0, 0.0],
                [0.02, 0.0, 0.0, 0.0],
                [0.04 + gap, 0.0, 0.0, 0.0],
            ]);
            let none = AccelerationVec::ZERO;
            let row = Clumps::new("row", &row, none, surface, Time::ms(1.0))
                .with_contact_stiffness(Stiffness::from_si(k));
            let on = balls(&[[0.0, 0.03 + gap, 0.0, -1.0], [0.0, 0.01 + gap, 0.0, 0.0]]);
            let on = Clumps::new("on", &on, none, surface, Time::ms(2.0))
                .with_wall(floor(Surface::new(other, 0.0)))
                .with_contact_stiffness(Stiffness::from_si(k));
            let struck = Hit::Pair((0, 0), (1, 0));
            for (land, other, own, at_other) in [
                (&row, Hit::Pair((1, 0), (2, 0)), 20.0, e),
                (&on, Hit::Wall((1, 0), 0), 10.0, other),
            ] {
                let was = &land.now.paces;
                let (now, given) = land.followed(was, struck, Give::Stiffness(k)).unwrap();
                let after = [struck, other].map(|h| {
                    let spot = land.spot(was, h);
                    land.rate(&now, h, &spot).0.dot(spot.normal)
                });
                let passed = given.iter().any(|t| t.hit == other && t.load > 0.0);
                // The one struck goes `v / 2` for the 0.22 ms of a hit with all of it given back.
                assert!(passed || gap > 3e-5, "{gap:e} m");
                assert!(!passed || gap < 1e-3, "{gap:e} m");
                // What a push at the one does at the other, and at itself, per kilogram.
                let answers = [[20.0, -10.0], [-10.0, own]];
                let want = on_springs(answers, k, [e, at_other], gap, [1.0, 0.0]);
                for (after, want) in after.iter().zip(want) {
                    let out = (after - want).abs();
                    furthest = furthest.max(out);
                    assert!(
                        out < 2.0 * (PHASE + turning_round(e.min(at_other))),
                        "{} at e {e} and {gap:e} m: {after}, not {want}",
                        land.name
                    );
                }
            }
        }
    }
    println!("out by {furthest:e} m/s at the most");
}

/// Balls of 0.1 kg in a row on springs, each `gaps` from the next, the first coming at 1 m/s and
/// nothing lost: how each goes once nothing presses. A run of `n` that press is a free chain, whose
/// ways to swing are `cos(p pi (i + 1/2) / n)` at `2 sqrt(k / m) sin(p pi / 2 n)`, and when a place
/// closes or opens is found by halving.
fn a_row_on_springs(gaps: &[f64], k: f64) -> Vec<f64> {
    let n = gaps.len() + 1;
    // By how far each has gone and all the gaps before it, two press by the difference.
    let mut y: Vec<f64> = (0..n).map(|i| gaps[..i].iter().sum()).collect();
    let mut v = vec![0.0; n];
    v[0] = 1.0;
    let mut on = vec![false; n - 1];
    on[0] = true;
    let root = (k / 0.1f64).sqrt();
    let after = |y: &[f64], v: &[f64], on: &[bool], t: f64| {
        let (mut now, mut going) = (vec![0.0; n], vec![0.0; n]);
        let mut from = 0;
        while from < n {
            let long = 1 + on[from..].iter().take_while(|o| **o).count();
            for p in 0..long {
                let way = |i: usize| {
                    (p as f64 * std::f64::consts::PI * (i as f64 + 0.5) / long as f64).cos()
                };
                let size = if p == 0 { 1.0 } else { 0.5 } * long as f64;
                let part = |x: &[f64]| (0..long).map(|i| way(i) * x[from + i]).sum::<f64>() / size;
                let (at, u) = (part(y), part(v));
                let w = 2.0 * root * (0.5 * p as f64 * std::f64::consts::PI / long as f64).sin();
                let (c, s, d) = if p == 0 {
                    (1.0, t, 0.0)
                } else {
                    ((w * t).cos(), (w * t).sin() / w, -w * (w * t).sin())
                };
                for i in 0..long {
                    now[from + i] += way(i) * (at * c + u * s);
                    going[from + i] += way(i) * (at * d + u * c);
                }
            }
            from += long;
        }
        (now, going)
    };
    while on.iter().any(|o| *o) {
        // One that has only now closed or opened is on the side it is going to.
        let then = |t: f64| -> Vec<bool> {
            let (y, _) = after(&y, &v, &on, t);
            (0..n - 1).map(|i| y[i] > y[i + 1]).collect()
        };
        let look = 1e-3 / root;
        let mut late = look;
        while then(late) == on {
            late += look;
        }
        let mut soon = late - look;
        for _ in 0..80 {
            let middle = 0.5 * (soon + late);
            if then(middle) == on {
                soon = middle;
            } else {
                late = middle;
            }
        }
        let next = then(late);
        (y, v) = after(&y, &v, &on, late);
        on = next;
    }
    v
}

/// Down a row of up to six the blow comes to balls that nothing in the hit had touched, and takes
/// them in.
#[test]
fn a_blow_goes_down_a_row() {
    let k = 1e7;
    let surface = Surface::new(1.0, 0.0);
    let three = a_row_on_springs(&[0.0, 0.0], k);
    let want = [-0.1303, 0.1502, 0.9800];
    assert!(
        three.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-4),
        "{three:?}"
    );
    let mut furthest: f64 = 0.0;
    for gaps in [
        &[0.0, 0.0, 0.0][..],
        &[0.0, 0.0, 0.0, 0.0, 0.0],
        &[0.0, 1e-5, 2e-5],
        &[0.0, 3e-5, 0.0, 1e-5],
        &[0.0, 0.0, 5e-5, 0.0],
    ] {
        let mut x = 0.0;
        let mut set = vec![[0.0, 0.0, 1.0, 0.0]];
        for gap in gaps {
            x += 0.02 + gap;
            set.push([x, 0.0, 0.0, 0.0]);
        }
        let none = AccelerationVec::ZERO;
        let row = Clumps::new("row", &balls(&set), none, surface, Time::ms(2.0))
            .with_contact_stiffness(Stiffness::from_si(k));
        let was = &row.now.paces;
        let (now, given) = row
            .followed(was, Hit::Pair((0, 0), (1, 0)), Give::Stiffness(k))
            .unwrap();
        let last = Hit::Pair((gaps.len() - 1, 0), (gaps.len(), 0));
        assert!(
            given.iter().any(|t| t.hit == last && t.load > 0.0),
            "{gaps:?}"
        );
        for (i, (p, want)) in now.iter().zip(a_row_on_springs(gaps, k)).enumerate() {
            let out = (p.velocity.x - want).abs();
            furthest = furthest.max(out);
            // A phase for each that hands it on.
            let close = gaps.len() as f64 * PHASE;
            assert!(
                out < close,
                "{gaps:?}, ball {i}: {} not {want}",
                p.velocity.x
            );
        }
    }
    println!("out by {furthest:e} m/s at the most down a row");
}

/// Going by is not touching. One ball lands while another goes by it at 10 m/s, 20 um clear at the
/// nearest, though it comes nearer than nothing along the line there was between them. Where that
/// line has turned by more than a tenth of a radian and they do touch, it is refused.
#[test]
fn one_that_goes_by_is_not_struck() {
    let surface = Surface::new(1.0, 0.0);
    let pass = |clear: f64, behind: f64, k: f64| {
        let still = Clump::new(&[ball(0.1, 0.01, DVec3::Z * 0.01)])
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -1.0));
        let by = Clump::new(&[ball(0.1, 0.01, DVec3::new(0.02 + clear, -behind, 0.01))])
            .with_velocity(VelocityVec::m_per_s(0.0, 10.0, 0.0));
        let none = AccelerationVec::ZERO;
        let land = Clumps::new("by", &[still, by], none, surface, Time::ms(2.0))
            .with_wall(floor(surface))
            .with_contact_stiffness(Stiffness::from_si(k));
        land.followed(&land.now.paces, Hit::Wall((0, 0), 0), Give::Stiffness(k))
            .map(|(now, _)| now[1].velocity - DVec3::Y * 10.0)
            .map_err(|w| w.to_string())
    };
    for behind in [1e-3, 2e-3, 3e-3] {
        for k in [1e6, 1e7] {
            assert_eq!(
                pass(2e-5, behind, k),
                Ok(DVec3::ZERO),
                "{behind} m, {k:e} N/m"
            );
        }
    }
    let grazed = pass(-1e-5, 3e-4, 1e8).unwrap();
    assert!(grazed.x > 1e-3, "{grazed}");
    let why = pass(-1e-5, 2.5e-3, 1e6).unwrap_err();
    assert!(why.contains("too far round each other"), "{why}");
}

/// One a third of a million times lighter, just ahead of a ball that is stopping on another: it is
/// struck by what to it is a wall coming at 1 m/s, and goes at twice that along the line between.
#[test]
fn a_mote_is_struck_as_by_a_wall() {
    let surface = Surface::new(1.0, 0.0);
    let line = DVec3::new(1.0, 0.0, 1.0).normalize();
    for gap in [0.0, 1e-6, 2e-6] {
        let of = |m: f64, r: f64, at: DVec3, v: f64| {
            Clump::new(&[ball(m, r, at)]).with_velocity(VelocityVec::m_per_s(v, 0.0, 0.0))
        };
        let set = [
            of(1.0, 0.03, DVec3::ZERO, 1.0),
            of(1.0, 0.03, DVec3::X * 0.06, 0.0),
            of(3e-6, 0.001, line * (0.031 + gap), 0.0),
        ];
        let none = AccelerationVec::ZERO;
        let land = Clumps::new("mote", &set, none, surface, Time::ms(2.0))
            .with_contact_stiffness(Stiffness::from_si(1e8));
        let (now, _) = land
            .followed(
                &land.now.paces,
                Hit::Pair((0, 0), (1, 0)),
                Give::Stiffness(1e8),
            )
            .unwrap();
        let out = (now[2].velocity - line * 2f64.sqrt()).length();
        // The ball has lost `(w t)^2 / 4` of its speed by when it has come up and pushed, with `w`
        // of 14 142 per second and `t` of 3.4 us at the furthest, and the mote a phase.
        assert!(
            out < 1.42 * (6e-4 + PHASE),
            "{gap:e} m: {}",
            now[2].velocity
        );
    }
}

/// A ball into a corner, of the floor and of another ball: neither push does anything along the
/// other, so each gives back by its own restitution.
#[test]
fn each_place_of_a_hit_gives_back_its_own_part() {
    for (pair, wall) in [
        (0.9, 0.2),
        (0.2, 0.9),
        (0.9, 0.05),
        (0.05, 0.9),
        (0.011, 0.9),
        (0.02, 0.9),
        (1.0, 0.0),
    ] {
        let set = balls(&[[0.0, 0.01, -1.0, -1.0], [-0.02, 0.01, 0.0, 0.0]]);
        let none = AccelerationVec::ZERO;
        let land = Clumps::new("corner", &set, none, Surface::new(pair, 0.0), Time::ms(2.0))
            .with_wall(floor(Surface::new(wall, 0.0)))
            .with_contact_stiffness(Stiffness::from_si(1e6));
        // Parts short enough for the one that gives back least, or what a stop is found to.
        let least = pair.min(wall);
        let close = if least == 0.0 {
            STRUCK
        } else {
            PHASE + turning_round(least)
        };
        for hit in [Hit::Pair((0, 0), (1, 0)), Hit::Wall((0, 0), 0)] {
            let (now, _) = land
                .followed(&land.now.paces, hit, Give::Stiffness(1e6))
                .unwrap();
            let want = [
                DVec3::new(-0.5 * (1.0 - pair), 0.0, wall),
                DVec3::new(-0.5 * (1.0 + pair), 0.0, 0.0),
            ];
            for (p, want) in now.iter().zip(want) {
                let out = (p.velocity - want).length();
                assert!(out < close, "{pair} and {wall}: {} not {want}", p.velocity);
            }
        }
    }
}

/// The last two of a row meet as the first two do. By the time the blow comes down the row to them
/// they have sunk into each other, which nobody has done the work of, and none is to come of it.
#[test]
fn two_that_met_outside_a_hit_bring_no_energy_into_it() {
    // Friction too slight to feel, so that what the parts leave out is not mended at the end.
    let surface = Surface::new(1.0, 1e-13);
    for gap in [1e-6, 1e-5, 3e-5] {
        let set = balls(&[
            [0.0, 0.0, 1.0, 0.0],
            [0.02, 0.0, 0.0, 0.0],
            [0.04 + gap, 0.0, 0.0, 0.0],
            [0.06 + gap, 0.0, -1.0, 0.0],
        ]);
        let none = AccelerationVec::ZERO;
        let row = Clumps::new("row", &set, none, surface, Time::ms(2.0))
            .with_contact_stiffness(Stiffness::from_si(1e7));
        let was = &row.now.paces;
        let (now, given) = row
            .followed(was, Hit::Pair((0, 0), (1, 0)), Give::Stiffness(1e7))
            .unwrap();
        assert!(
            given.iter().filter(|t| t.load > 0.0).count() == 3,
            "{gap:e}"
        );
        let lost = row.lost(was, &now);
        // The first of them carries half of what the two sank by, and following a swing in parts
        // of `T / 400` is out by the square of `2 pi / 400` of what is in it.
        assert!(lost.abs() < 0.1 * 2.5e-4, "{gap:e} m: {lost:e} J of 0.1");
    }
}

/// Nothing given back, onto a ball that lies on the floor: one hit, and both lie still. Taken a pair
/// at a time the two pass it to and fro two hundred thousand times and the step is refused.
#[test]
fn a_ball_dropped_dead_on_one_that_lies_stops() {
    let surface = Surface::new(0.0, 0.0);
    let mut land = giving(
        &balls(&[[0.0, 0.031, 0.0, -1.0], [0.0, 0.01, 0.0, 0.0]]),
        surface,
        1e6,
    );
    run(&mut land, 0.01, 1);
    assert!(land.hits() <= 3, "{} hits", land.hits());
    for i in 0..2 {
        let v = land.clump(i).velocity().to_si().length();
        assert!(v < 2.0 * STRUCK, "body {i} at {v:e} m/s");
    }
}

/// Bodies of one to three balls thrown together about one of them, many touching at once: every
/// hit ends, none makes energy past what following it in parts is out by, what one loses the others have, and written in another order they
/// go the same way.
#[test]
fn whatever_meets_in_a_heap_keeps_its_books() {
    let (mut most, mut late, mut round) = ([0; 3], [0; 3], 0);
    let (mut kept, mut turned_about) = (0.0f64, 0.0f64);
    let mut least = f64::MAX;
    for n in 0..1_800u64 {
        let give = [Give::Stiffness(1e7), Give::Modulus(1e11), Give::Each][(n / 600) as usize];
        let mut rng = Rng::for_index(67, n);
        let count = 3 + (n % 5) as usize;
        let kind = n / 5 % 3;
        // With all of it given back and friction too slight to feel, nothing is mended at the end.
        let (e, mu) = match kind {
            0 => (1.0, 1e-13),
            1 => (rng.range(0.1, 1.0), 0.0),
            _ => (rng.range(0.0, 1.0), rng.range(0.0, 1.0)),
        };
        let mut set: Vec<Clump> = Vec::new();
        let mut dirs: Vec<DVec3> = Vec::new();
        while set.len() < count {
            let mut any =
                |s: f64| DVec3::new(rng.unit(), rng.unit(), rng.unit()) * 2.0 * s - DVec3::splat(s);
            if set.is_empty() {
                let middle = ball(0.1, 0.01, DVec3::ZERO);
                set.push(Clump::new(&[middle]).with_velocity(VelocityVec::from_si(any(1.0))));
                continue;
            }
            let way = any(1.0).normalize();
            if dirs.iter().any(|d| d.dot(way) > 0.4) {
                continue;
            }
            let (go, spin) = (any(1.0) - way, any(5.0));
            // The ones that come late, and find others already pressing.
            let off = 0.02
                + if rng.unit() < 0.5 {
                    0.0
                } else {
                    1e-4 * rng.unit()
                };
            let m = rng.range(0.03, 0.3);
            let mut of = vec![ball(m, 0.01, way * off)];
            if rng.unit() < 0.5 {
                of.push(ball(m, 0.01, way * (off + 0.015)));
            }
            set.push(
                Clump::new(&of)
                    .with_velocity(VelocityVec::from_si(go))
                    .with_spin(spin),
            );
            dirs.push(way);
        }
        if let Give::Each = give {
            for (i, c) in set.iter_mut().enumerate() {
                c.elasticity = Some(made_of(MADE_OF[i % 3]));
            }
        }
        let heap = |set: &[Clump]| {
            let none = AccelerationVec::ZERO;
            let heap = Clumps::new("heap", set, none, Surface::new(e, mu), Time::ms(2.0));
            on_contacts(heap, give)
        };
        let land = heap(&set);
        let was = &land.now.paces;
        let hit = Hit::Pair((0, 0), (1, 0));
        let spot = land.spot(was, hit);
        if land.rate(was, hit, &spot).0.dot(spot.normal) > -1e-2 {
            continue;
        }
        let (now, given) = match land.followed(was, hit, give) {
            Ok(landed) => landed,
            Err(w) if w.to_string().contains("too far round") => {
                round += 1;
                continue;
            }
            Err(w) => panic!("heap {n} with e {e}, mu {mu}: {w}"),
        };
        let pressed = given.iter().filter(|t| t.load > 0.0).count();
        let by = (n / 600) as usize;
        most[by] = most[by].max(pressed);
        late[by] += usize::from(pressed > 1);
        let scale: f64 = (land.bodies.iter().zip(was))
            .map(|(c, p)| c.mass * p.velocity.length_squared() + p.whirl.dot(c.spin_at(p)))
            .sum();
        let lost = land.lost(was, &now) / (0.5 * scale);
        least = least.min(lost);
        if kind == 0 {
            kept = kept.max(lost.abs());
        }
        let all = |paces: &[super::Pace]| {
            (land.bodies.iter().zip(paces)).fold((DVec3::ZERO, DVec3::ZERO), |(p, l), (c, q)| {
                let push = q.velocity * c.mass;
                (p + push, l + q.at.cross(push) + q.whirl)
            })
        };
        let ((p, l), (q, m)) = (all(was), all(&now));
        assert!((q - p).length() < 1e-12, "heap {n}: {}", q - p);
        assert!((m - l).length() < 1e-12, "heap {n}: {}", m - l);
        // The other way round, with the same hit first.
        if kind < 2 {
            set.reverse();
            let back = heap(&set);
            let hit = Hit::Pair((count - 2, 0), (count - 1, 0));
            let (then, _) = back.followed(&back.now.paces, hit, give).unwrap();
            for (p, q) in now.iter().zip(then.iter().rev()) {
                turned_about = turned_about.max((p.velocity - q.velocity).length());
            }
        }
    }
    println!(
        "{late:?} hits shared, {most:?} places in one; energy kept to {kept:e}, the least lost {least:e}, \
         and {turned_about:e} m/s by the order"
    );
    println!("{round} refused");
    for by in 0..3 {
        assert!(
            late[by] > 150 && most[by] >= 4,
            "{late:?} shared, {most:?} in one"
        );
    }
    assert!(round < 60, "{round} refused");
    // The square of `2 pi / 400`, which is what following a swing in parts is out by at the most.
    assert!(kept < 2.5e-4 && least > -2.5e-4, "{kept:e} and {least:e}");
    assert!(turned_about < 1e-9, "{turned_about:e}");
}

/// A ball dropped on the top of a pyramid of fourteen, which lies in a box and rubs: it comes straight
/// back, all of them end lying where they lay, and the books are in order. Some of these hits are
/// still pressing here and there when the contact step is out, but no harder than a landing.
#[test]
fn a_ball_dropped_on_a_pyramid_comes_straight_back() {
    let r = 0.01;
    let mut set = Vec::new();
    for layer in 0..3 {
        let up = r + layer as f64 * r * 2f64.sqrt();
        let place = |i: i32| (2 * i - (2 - layer)) as f64 * r;
        for i in 0..3 - layer {
            for j in 0..3 - layer {
                let at = DVec3::new(place(i), place(j), up);
                set.push(Clump::new(&[ball(0.0327, r, at)]));
            }
        }
    }
    let top = DVec3::Z * (r + 2.0 * r * 2f64.sqrt() + 0.021);
    let dropped = Clump::new(&[ball(0.0327, r, top)]);
    set.push(dropped.with_velocity(VelocityVec::m_per_s(0.0, 0.0, -1.0)));
    let surface = Surface::new(0.5, 0.3);
    let on = |give: Give| {
        let mut pile =
            Clumps::new("pile", &set, down(), surface, Time::ms(1.0)).with_wall(floor(surface));
        for side in [DVec3::X, -DVec3::X, DVec3::Y, -DVec3::Y] {
            pile = pile.with_wall(plane(side, -0.03, surface));
        }
        on_contacts(pile, give)
    };
    for (soft, hard) in [
        (Give::Stiffness(1e8), Give::Stiffness(1e9)),
        (Give::Modulus(110e9), Give::Modulus(1100e9)),
        (Give::Each, Give::Modulus(1100e9)),
    ] {
        let (mut pile, mut stiffer) = (on(soft), on(hard));
        run(&mut pile, 0.003, 3);
        let back = pile.clump(14).velocity().to_si();
        // As fast on contacts ten times as stiff, which is as far as a hit has to do with how stiff.
        run(&mut stiffer, 0.003, 3);
        let same = stiffer.clump(14).velocity().to_si();
        println!("{back} and {same}");
        assert!(
            back.z > 0.05 && (back.z - same.z).abs() < 1e-3,
            "{back} and {same}"
        );
        assert!(back.truncate().length() < 1e-6, "{back}");
        run(&mut pile, 0.2, 200);
        for (i, was) in set.iter().enumerate().take(14) {
            let now = pile.clump(i);
            let gone = (now.position().to_si() - was.position().to_si()).length();
            let speed = now.velocity().to_si().length();
            assert!(
                gone < 1e-4 && speed < 1e-3,
                "{i}: {gone:e} m, {speed:e} m/s"
            );
        }
    }
}

/// What is not a stiffness is refused by name, and so is a hit the bodies would not stay where they
/// are for: sinking too far, which for a ball is `v sqrt(m / k)`, lasting past the contact step,
/// which with all of it given back is `pi sqrt(m / k)`, or turning.
#[test]
fn a_contact_too_soft_to_be_a_hit_is_refused() {
    let one = |k: f64, e: f64, v: f64, step: f64| {
        let surface = Surface::new(e, 0.0);
        let c = Clump::new(&[ball(0.1, 0.02, DVec3::Z * 0.021)])
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v))
            .with_spin(DVec3::X * 500.0);
        Clumps::new("one", &[c], AccelerationVec::ZERO, surface, Time::ms(step))
            .with_wall(floor(surface))
            .with_contact_stiffness(Stiffness::from_si(k))
    };
    for k in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let why = one(k, 0.5, 1.0, 1.0);
        let why = why.refusal().unwrap_or_else(|| panic!("{k}")).to_string();
        assert!(why.contains("stiffness of a contact"), "{why}");
    }
    let bare = || {
        let c = Clump::new(&[ball(0.1, 0.02, DVec3::Z)]);
        let surface = Surface::new(0.5, 0.0);
        Clumps::new("one", &[c], down(), surface, Time::ms(1.0))
    };
    let why = |land: Clumps| land.refusal().map(|w| w.to_string()).unwrap_or_default();
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let why = why(on_contacts(bare(), Give::Modulus(bad)));
        assert!(why.contains("modulus of a contact"), "{bad}: {why}");
    }
    let (k, modulus) = (Give::Stiffness(1e6), Give::Modulus(1e10));
    assert_eq!(why(on_contacts(bare(), modulus)), "");
    for both in [
        on_contacts(on_contacts(bare(), k), modulus),
        on_contacts(on_contacts(bare(), modulus), k),
    ] {
        let why = why(both);
        assert!(why.contains("and not both"), "{why}");
    }
    let land = |k: f64, e: f64, v: f64, step: f64| {
        one(k, e, v, step)
            .step(Time::ZERO, Time::ms(20.0), &mut Exchange::new())
            .map_err(|w| w.to_string())
    };
    // Two millimetres is `sqrt(0.1 / k)` at 25 000 N/m, stopping dead or not.
    for e in [0.0, 0.5] {
        assert_eq!(land(25_500.0, e, 1.0, 10.0), Ok(()), "e {e}");
        let why = land(24_500.0, e, 1.0, 10.0).unwrap_err();
        assert!(why.contains("sinks further"), "{why}");
    }
    // A millisecond is `(1 + e) / 2` of `pi sqrt(0.1 / k)` at 555 000 N/m.
    assert_eq!(land(0.57e6, 0.5, 0.1, 1.0), Ok(()));
    let why = land(0.54e6, 0.5, 0.1, 1.0).unwrap_err();
    assert!(why.contains("lasts longer than the contact step"), "{why}");
    // And under gravity, where a hit that has come down to a landing by then would be let off.
    let falls = |k: f64, v: f64| {
        let c = Clump::new(&[ball(0.1, 0.02, DVec3::Z * 0.020001)])
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v));
        let surface = Surface::new(1.0, 0.0);
        Clumps::new("one", &[c], down(), surface, Time::ms(1.0))
            .with_wall(floor(surface))
            .with_contact_stiffness(Stiffness::from_si(k))
            .step(Time::ZERO, Time::ms(5.0), &mut Exchange::new())
            .map_err(|w| w.to_string())
    };
    assert_eq!(falls(1.05e6, 0.1), Ok(()));
    let why = falls(0.8e6, 0.1).unwrap_err();
    assert!(why.contains("lasts longer than the contact step"), "{why}");
    // Nine tenths of the way through, a third as hard as it came is less than `g h`.
    assert_eq!(falls(0.8e6, 0.02), Ok(()));
    // A pair sinks by the smaller of the two: `sqrt(m / k)` of 0.1 mm for a ball of 1 mm.
    let pair = |k: f64| {
        let small = Clump::new(&[ball(0.001, 0.001, DVec3::Z * 0.10101)])
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -1.0));
        let large = Clump::new(&[ball(1000.0, 0.1, DVec3::ZERO)]);
        let surface = Surface::new(0.5, 0.0);
        let none = AccelerationVec::ZERO;
        Clumps::new("two", &[small, large], none, surface, Time::ms(1.0))
            .with_contact_stiffness(Stiffness::from_si(k))
            .step(Time::ZERO, Time::ms(1.0), &mut Exchange::new())
            .map_err(|w| w.to_string())
    };
    assert_eq!(pair(1.02e5), Ok(()));
    assert!(pair(0.98e5).unwrap_err().contains("sinks further"));
    // `(1 + e) / 2` of `pi / sqrt(25 k)`, with 25 per kilogram what an end of the bar answers, is
    // 0.47 ms, and a tenth of a radian in it is 212 rad/s. A ball, above, may turn as it likes.
    let surface = Surface::new(0.5, 0.0);
    let turning = |spin: f64| {
        let c = uneven(1e-3).with_spin(DVec3::Z * spin);
        let mut land = giving(&[c], surface, 1e6);
        land.step(Time::ZERO, Time::us(1.0), &mut Exchange::new())
            .map_err(|w| w.to_string())
    };
    assert_eq!(turning(200.0), Ok(()));
    assert!(turning(225.0).unwrap_err().contains("turns too far"));
}

/// What a round contact takes in and gives back: `2/5 K d^(5/2)`, and `e^2` of it from `e^2` of the
/// depth, starting from the same force. And the mean over a part is the integral's, however short.
#[test]
fn a_round_contact_takes_and_gives_what_it_should() {
    let (k, d) = (3e9, 2e-5f64);
    let law = Law::Round(k);
    let close =
        |a: f64, b: f64, what: &str| assert!((a / b - 1.0).abs() < 1e-14, "{what}: {a} {b}");
    close(law.at(d), k * d.powf(1.5), "force");
    close(
        law.over(0.5 * d, 0.5 * d) * d,
        0.4 * k * d.powf(2.5),
        "work",
    );
    for e in [0.01, 0.3, 1.0] {
        let (back, left) = (law.back(e, d), e * e * d);
        close(back.at(left), law.at(d), "where it turns");
        let gives = back.over(0.5 * left, 0.5 * left) * left;
        close(gives, e * e * 0.4 * k * d.powf(2.5), "given back");
    }
    let mean = |m: f64, h: f64| ((m + h).powf(2.5) - (m - h).max(0.0).powf(2.5)) / (5.0 * h);
    for (m, h) in [(1.0, 0.5), (0.5, 0.5), (0.2, 0.5), (-0.3, 0.5)] {
        close(pressed_round(m, h), mean(m, h), "mean");
    }
    // `m^(3/2) (1 + h^2 / 8 m^2)`, where the difference above has no figures left.
    close(pressed_round(2.0, 1e-9), 2f64.powf(1.5), "a short part");
    close(pressed_round(2.0, 0.0), 2f64.powf(1.5), "no part");
    for (m, h) in [(0.0, 0.0), (-1.0, 0.0), (-1.0, 0.5), (-0.5, 0.5)] {
        assert_eq!(pressed_round(m, h), 0.0, "{m} {h}");
    }
    assert!(pressed_round(f64::NAN, 0.5).is_nan());
    // The force at the deepest of a landing says how fast it was: `1/2 v^2 / parts` is the work.
    let (v, parts) = (0.7, 30.0);
    let deepest = (1.25 * v * v / (k * parts)).powf(0.4);
    close(law.lands_at(law.at(deepest), parts), v, "landing");
    close(
        law.stiffest(0.0, v, parts),
        1.5 * k * deepest.sqrt(),
        "stiffest",
    );
    close(
        law.stiffest(deepest, 0.0, parts),
        1.5 * k * deepest.sqrt(),
        "there",
    );
    assert_eq!(law.lands_at(0.0, parts), 0.0);
}

/// A ball sinks by `(15 m v^2 / (16 E sqrt(R)))^(2/5)` and is there for `2.943` of that over `v`,
/// or `(1 + e) / 2` of it, which the two refusals tell: of a tenth of the radius, and of the contact
/// step. Two balls are one of `m1 m2 / (m1 + m2)` on a wall of `r1 r2 / (r1 + r2)`.
#[test]
fn a_round_contact_sinks_and_lasts_as_hertz_has_it() {
    let hit = |second: Option<(f64, f64)>, e: f64, v: f64, modulus: f64, step: f64| {
        let surface = Surface::new(e, 0.0);
        let first = Clump::new(&[ball(0.1, 0.02, DVec3::Z * 0.02)])
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v));
        let mut set = vec![first];
        set.extend(second.map(|(m, r)| Clump::new(&[ball(m, r, DVec3::Z * -r)])));
        let none = AccelerationVec::ZERO;
        let mut land = Clumps::new("one", &set, none, surface, Time::from_si(step));
        if second.is_none() {
            land = land.with_wall(floor(surface));
        }
        on_contacts(land, Give::Modulus(modulus))
            .step(Time::ZERO, Time::from_si(step), &mut Exchange::new())
            .map_err(|w| w.to_string())
    };
    // `2 int_0^1 (1 - x^(5/2))^(-1/2) dx`.
    let lasts = 2.943_275_184_324_704_7;
    for second in [None, Some((0.3, 0.03)), Some((0.01, 0.005f64))] {
        let (m, r): (f64, f64) = second.map_or((0.1, 0.02), |(m, r)| {
            (0.1 * m / (0.1 + m), 0.02 * r / (0.02 + r))
        });
        for (e, v) in [(1.0, 0.3), (0.5, 3.0), (0.0, 3.0)] {
            let least: f64 = 0.1 * second.map_or(0.02, |(_, r)| r.min(0.02));
            // The modulus at which it sinks by that much.
            let modulus = 15.0 * m * v * v / (16.0 * r.sqrt() * least.powf(2.5));
            let sinks = |by: f64| hit(second, e, v, modulus * by, 1.0);
            assert_eq!(sinks(1.0 + 1e-3), Ok(()), "{second:?}, e {e}, {v} m/s");
            let why = sinks(1.0 - 1e-3).unwrap_err();
            assert!(why.contains("sinks further"), "{why}");
            // A hundred times as hard, and it lasts this long, to a part or two of two hundred.
            let deep = least * 100f64.powf(-0.4);
            let time = 0.5 * (1.0 + e) * lasts * deep / v;
            let ends = |by: f64| hit(second, e, v, modulus * 100.0, time * by);
            assert_eq!(ends(1.01), Ok(()), "{second:?}, e {e}, {v} m/s");
            let why = ends(0.99).unwrap_err();
            assert!(why.contains("lasts longer"), "{why}");
        }
    }
}

/// Hertz's force is a power of the depth, so a hit at `s` times the speed is the same hit at `s^(4/5)`
/// times the depth, and at `s^(-2/5)` of it on a contact `s` times as hard. How late the second end
/// may come to share it goes with that, and every speed after is the same part of the one it met at.
/// It is exact, for whatever is lost and with friction, and no other power has it.
#[test]
fn a_harder_hit_on_round_contacts_is_the_same_one_deeper() {
    for (e, mu) in [(1.0, 0.0), (0.5, 0.0), (0.7, 0.3), (0.2, 0.2)] {
        let after = |speed: f64, hard: f64, late: f64| {
            let c = uneven(late).with_velocity(VelocityVec::m_per_s(0.3 * speed, 0.0, -speed));
            let surface = Surface::new(e, mu);
            let none = AccelerationVec::ZERO;
            let land = Clumps::new("bar", &[c], none, surface, Time::ms(5.0));
            let land = on_contacts(land.with_wall(floor(surface)), Give::Modulus(1e10 * hard));
            let (now, _) = first_hit(&land);
            let spin = land.bodies[0].spin_at(&now[0]);
            (now[0].velocity / speed, spin * 0.05 / speed)
        };
        let (v, w) = after(1.0, 1.0, 2e-5);
        // Neither end by itself nor both alike.
        assert!(w.y.abs() > 1e-3 && w.y.abs() < 0.5, "e {e}, mu {mu}: {w}");
        for (speed, hard) in [(0.1, 1.0), (4.0, 1.0), (1.0, 50.0), (3.0, 20.0)] {
            let deep = f64::powf(speed, 0.8) * f64::powf(hard, -0.4);
            let (p, q) = after(speed, hard, 2e-5 * deep);
            // The bar leans by the tenth of a millimetre at the most, and is not quite the same.
            let out = (p - v).length() + (q - w).length();
            assert!(
                out < 1e-3 * w.y.abs(),
                "e {e}, mu {mu}, {speed} and {hard}: {out:e}"
            );
        }
        // Left as high as it was, it is another hit.
        let (_, q) = after(4.0, 1.0, 2e-5);
        assert!(
            (q - w).length() > 0.1 * w.y.abs(),
            "e {e}, mu {mu}: {q} {w}"
        );
    }
}

/// A row on round contacts sends nearly all of it to the last, more than on springs, and as much
/// whatever it is made of and however fast. With both ends coming, each meets the middle as a wall.
#[test]
fn a_row_on_round_contacts_sends_off_the_last() {
    let surface = Surface::new(1.0, 0.0);
    let row = |set: &[[f64; 4]], give: Give| {
        let none = AccelerationVec::ZERO;
        let mut row = on_contacts(
            Clumps::new("row", &balls(set), none, surface, Time::ms(2.0)),
            give,
        );
        run(&mut row, 1e-3, 1);
        let v = (0..set.len()).map(|i| row.clump(i).velocity().to_si().x);
        v.collect::<Vec<_>>()
    };
    let three = |v: f64| {
        [
            [0.0, 0.0, v, 0.0],
            [0.02, 0.0, 0.0, 0.0],
            [0.04, 0.0, 0.0, 0.0],
        ]
    };
    let sprung = row(&three(1.0), Give::Stiffness(1e7));
    for (v, modulus) in [
        (1.0, 1e11),
        (0.1, 1e11),
        (1e-4, 1e11),
        (1.0, 1e10),
        (5.0, 1e11),
    ] {
        let went = row(&three(v), Give::Modulus(modulus));
        let (push, work) = went
            .iter()
            .fold((0.0, 0.0), |(p, w), x| (p + x / v, w + x * x / v / v));
        assert!(
            (push - 1.0).abs() < 1e-12 && (work - 1.0).abs() < 1e-12,
            "{went:?}"
        );
        // What the module says, which is what this finds and no closed form's.
        for (x, want) in went.iter().zip([-0.071, 0.076, 0.995]) {
            assert!(
                (x / v - want).abs() < 6e-4,
                "{v} m/s, {modulus:e} Pa: {went:?}"
            );
        }
        assert!(went[2] / v > sprung[2] + 0.01, "{went:?} {sprung:?}");
    }
    let both = [
        [0.0, 0.0, 1.0, 0.0],
        [0.02, 0.0, 0.0, 0.0],
        [0.04, 0.0, -1.0, 0.0],
    ];
    let went = row(&both, Give::Modulus(1e11));
    for (x, want) in went.iter().zip([-1.0, 0.0, 1.0]) {
        assert!((x - want).abs() < 1e-6, "{went:?}");
    }
}

/// The slower the longer, by the fifth root, so what creeps would outlast any step: a ball at a
/// billionth of a metre a second, alone or onto another that lies on the floor, comes back as it
/// should. At a tenth of a metre it is a hit still, and one that is there too long is told so.
#[test]
fn what_creeps_onto_a_round_contact_is_not_there_for_ever() {
    for e in [1.0, 0.4] {
        let surface = Surface::new(e, 0.0);
        for v in [1e-12, 1e-9, 9e-6, 1.1e-5, 1e-3] {
            let set = balls(&[[0.0, 0.01, 0.0, -v]]);
            let none = AccelerationVec::ZERO;
            let land = Clumps::new("slow", &set, none, surface, Time::ms(1.0));
            let mut land = on_contacts(land.with_wall(floor(surface)), Give::Modulus(110e9));
            run(&mut land, 1e-3, 1);
            let back = land.clump(0).velocity().to_si().z / v;
            assert!(
                (back - e).abs() < PHASE + turning_round(e),
                "{v:e}: {back} of {e}"
            );
        }
    }
    let dead = Surface::new(0.0, 0.0);
    for (n, (v, step)) in [(1.0, 1.0), (1e-9, 1.0), (1.0, 0.2)]
        .into_iter()
        .flat_map(|of| [(0, of), (1, of)])
    {
        let steel = [Give::Modulus(110e9), Give::Each][n];
        let set = balls(&[[0.0, 0.030001, 0.0, -v], [0.0, 0.01, 0.0, 0.0]]);
        let none = AccelerationVec::ZERO;
        let land = Clumps::new("dead", &set, none, dead, Time::ms(step));
        let mut land = on_contacts(land.with_wall(floor(dead)), steel);
        run(&mut land, 2e-6 / v, 1);
        run(&mut land, 0.01, 10);
        assert!(land.hits() <= 6, "{v:e} m/s: {} hits", land.hits());
        let left = land.clump(0).velocity().to_si().length() / v;
        assert!(left < 2.0 * STRUCK, "{v:e} m/s: {left:e} of it left");
    }
    // `2.943 (1.25 m / K)^(2/5) v^(-1/5)` with `K` of 1.33e7 is 2.9 ms.
    let bouncy = Surface::new(1.0, 0.0);
    let set = balls(&[[0.0, 0.01, 0.0, -0.1]]);
    let land = Clumps::new("soft", &set, AccelerationVec::ZERO, bouncy, Time::ms(1.0));
    let why = on_contacts(land.with_wall(floor(bouncy)), Give::Modulus(1e8))
        .step(Time::ZERO, Time::ms(1.0), &mut Exchange::new())
        .unwrap_err();
    assert!(why.to_string().contains("lasts longer"), "{why}");
}

/// What creeps onto one thing while another strikes it is no reason to take the blow on a spring. In
/// a row whose second drifts onto its third, and with a mote settling on a ball that lands, each goes
/// as it would on round contacts, whichever was written first.
#[test]
fn a_blow_on_what_creeps_is_a_blow_on_a_round_contact() {
    let surface = Surface::new(1.0, 0.0);
    let none = AccelerationVec::ZERO;
    for (apart, steel) in [0.0, 2e-6]
        .into_iter()
        .flat_map(|a| [(a, Give::Modulus(110e9)), (a, Give::Each)])
    {
        let mut set = [
            [0.0, 0.0, 1.0, 0.0],
            [0.02, 0.0, 1e-9, 0.0],
            [0.04, 0.0, 0.0, 0.0],
        ];
        set[0][0] -= apart;
        for turned in [false, true] {
            if turned {
                set.reverse();
            }
            let row = Clumps::new("row", &balls(&set), none, surface, Time::ms(1.0));
            let mut row = on_contacts(row, steel);
            run(&mut row, 1e-3, 1);
            for (i, want) in [-0.071, 0.076, 0.995].into_iter().enumerate() {
                let i = if turned { 2 - i } else { i };
                let went = row.clump(i).velocity().to_si().x;
                assert!(
                    (went - want).abs() < 6e-4,
                    "{apart:e} m, {turned}: {went} not {want}"
                );
            }
        }
    }
    let of = |m: f64, r: f64, up: f64, v: f64| {
        Clump::new(&[ball(m, r, DVec3::Z * up)]).with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v))
    };
    let set = [
        of(0.88, 0.03, 0.030005, 1.0),
        of(3.3e-5, 0.001, 0.061005, 1.0 + 5e-7),
    ];
    for steel in [Give::Modulus(110e9), Give::Each] {
        let land = Clumps::new("mote", &set, none, surface, Time::ms(1.0));
        let mut land = on_contacts(land.with_wall(floor(surface)), steel);
        run(&mut land, 1e-3, 1);
        let went = land.clump(0).velocity().to_si().z;
        // The mote takes up to three times its own mass of it.
        assert!((went - 1.0).abs() < 4.0 * 3.3e-5 / 0.88 + PHASE, "{went}");
    }
}

/// A blow may leave others creeping. A mote at 1 m/s off the first of two heavy balls that touch sends
/// it onto the second at two microns a second, which takes ten contact steps to pass on. The blow is
/// no longer one by then, and is not refused for it.
#[test]
fn what_a_blow_leaves_creeping_is_let_off() {
    let surface = Surface::new(1.0, 0.0);
    for steel in [Give::Modulus(110e9), Give::Each] {
        let of = |m: f64, x: f64, v: f64| {
            Clump::new(&[ball(m, 0.01, DVec3::X * x)])
                .with_velocity(VelocityVec::m_per_s(v, 0.0, 0.0))
        };
        let set = [of(1e-5, 0.0, 1.0), of(10.0, 0.02, 0.0), of(10.0, 0.04, 0.0)];
        let row = Clumps::new("row", &set, AccelerationVec::ZERO, surface, Time::ms(1.0));
        let mut row = on_contacts(row, steel);
        run(&mut row, 0.1, 10);
        let [mote, near, far] = [0, 1, 2].map(|i| row.clump(i).velocity().to_si().x);
        assert!((mote + 1.0).abs() < 1e-4, "{mote}");
        // Twice what the mote had, and the far one goes on ahead of the near one.
        assert!((near + far - 2e-6).abs() < 1e-10, "{near:e} {far:e}");
        assert!(far > near && near > -1e-9, "{near:e} {far:e}");
    }
}

/// However heavy what creeps is, and whatever it creeps onto, it is done in the contact step.
#[test]
fn what_creeps_is_done_in_a_step_whatever_it_weighs() {
    let surface = Surface::new(1.0, 0.0);
    let none = AccelerationVec::ZERO;
    let v = 1e-9;
    for m in [1e-6, 1e5] {
        let c = Clump::new(&[ball(m, 0.01, DVec3::Z * 0.01)])
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v));
        let land = Clumps::new("one", &[c], none, surface, Time::ms(1.0)).with_wall(floor(surface));
        let mut land = on_contacts(land, Give::Modulus(110e9));
        run(&mut land, 1e-3, 1);
        let back = land.clump(0).velocity().to_si().z / v;
        assert!((back - 1.0).abs() < PHASE, "{m:e} kg: {back}");
    }
    // A light one onto the first of two a hundred thousand times as heavy. At the slower of the two
    // what it goes in a part is no more than the rounding of where it is, and what the heavy ones
    // exchange is less than that of what there is: it comes back a thousandth out, and not at a fifth.
    for (v, within) in [(1e-6, 1e-4), (1e-9, 2e-3)] {
        let of = |m: f64, x: f64, v: f64| {
            Clump::new(&[ball(m, 0.01, DVec3::X * x)])
                .with_velocity(VelocityVec::m_per_s(v, 0.0, 0.0))
        };
        let set = [of(1e-4, 0.0, v), of(10.0, 0.02, 0.0), of(10.0, 0.04, 0.0)];
        let row = Clumps::new("row", &set, none, surface, Time::ms(1.0));
        let mut row = on_contacts(row, Give::Modulus(110e9));
        run(&mut row, 1e-3, 1);
        let back = row.clump(0).velocity().to_si().x / v;
        assert!((back + 1.0).abs() < within, "{v:e} m/s: {back}");
    }
}

/// Two that touch go by what both are made of, `1/E = (1 - v1^2) / E1 + (1 - v2^2) / E2`: a hit sinks
/// by a tenth of the radius at the speed Hertz has for that modulus and lasts as long as he has it,
/// on a wall and on another ball, whichever of the two is the softer.
#[test]
fn unlike_things_hit_as_hertz_has_them() {
    let hit = |second: Option<(f64, f64)>, of: [(f64, f64); 2], v: f64, step: f64| {
        let surface = Surface::new(1.0, 0.0);
        let first = Clump::new(&[ball(0.1, 0.02, DVec3::Z * 0.02)])
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v))
            .with_elasticity(made_of(of[0]));
        let mut set = vec![first];
        set.extend(second.map(|(m, r)| {
            Clump::new(&[ball(m, r, DVec3::Z * -r)]).with_elasticity(made_of(of[1]))
        }));
        let none = AccelerationVec::ZERO;
        let mut land = Clumps::new("one", &set, none, surface, Time::from_si(step));
        if second.is_none() {
            land = land.with_wall(floor(surface).with_elasticity(made_of(of[1])));
        }
        land.step(Time::ZERO, Time::from_si(step), &mut Exchange::new())
            .map_err(|w| w.to_string())
    };
    let [steel, glass, nylon] = MADE_OF;
    // Hardly any Poisson's ratio, and as much as there can be.
    let (cork, rubber) = ((20e6, 0.0), (10e6, 0.5));
    for of in [
        [steel, steel],
        [steel, glass],
        [nylon, steel],
        [cork, rubber],
        [steel, rubber],
    ] {
        let [a, b] = of.map(|(e, v)| (1.0 - v * v) / e);
        let modulus = 1.0 / (a + b);
        for second in [None, Some((0.3, 0.03)), Some((0.01, 0.005f64))] {
            let (m, r): (f64, f64) = second.map_or((0.1, 0.02), |(m, r)| {
                (0.1 * m / (0.1 + m), 0.02 * r / (0.02 + r))
            });
            let deep: f64 = 0.1 * second.map_or(0.02, |(_, r)| r.min(0.02));
            let v = (16.0 * modulus * r.sqrt() * deep.powf(2.5) / (15.0 * m)).sqrt();
            // A swing followed in parts is out by `(2 pi / 400)^2`, 2.5e-4, at the most.
            let sinks = |by: f64| hit(second, of, v * f64::powf(by, 1.25), 1.0);
            assert_eq!(sinks(1.0 - 4e-4), Ok(()), "{of:?}, {second:?}");
            let why = sinks(1.0 + 4e-4).unwrap_err();
            assert!(why.contains("sinks further"), "{why}");
            // At half the speed.
            let time = 2.943_275_184_324_704_7 * deep * 0.5f64.powf(0.8) / (0.5 * v);
            let ends = |by: f64| hit(second, of, 0.5 * v, time * by);
            assert_eq!(ends(1.01), Ok(()), "{of:?}, {second:?}");
            let why = ends(0.99).unwrap_err();
            assert!(why.contains("lasts longer"), "{why}");
        }
    }
}

/// Three alike in a row but for how hard they are. With the last far softer the first two are done
/// with each other before it is pressed, and with the first far softer it strikes the other two as
/// one body of twice the mass. Both are exact when one is softer by enough, and the nearer the more.
#[test]
fn in_a_row_the_soft_one_waits() {
    let row = |of: [f64; 3], turned: bool| {
        let mut set: Vec<Clump> = (0..3)
            .map(|i| {
                let v = if i == 0 { 1.0 } else { 0.0 };
                Clump::new(&[ball(0.0327, 0.01, DVec3::X * 0.02 * i as f64)])
                    .with_velocity(VelocityVec::m_per_s(v, 0.0, 0.0))
                    .with_elasticity(made_of((of[i], 0.3)))
            })
            .collect();
        if turned {
            set.reverse();
        }
        let none = AccelerationVec::ZERO;
        let surface = Surface::new(1.0, 0.0);
        let mut row = Clumps::new("row", &set, none, surface, Time::ms(20.0));
        run(&mut row, 0.02, 1);
        [0, 1, 2].map(|i| {
            let i = if turned { 2 - i } else { i };
            row.clump(i).velocity().to_si().x
        })
    };
    let third = 1.0 / 3.0;
    // While the first two press on each other the last takes what its modulus lets it, so those are out
    // by a part of how much softer it is: 0.122 of it, by the work it does on the second meanwhile.
    let last = |by: f64| (2, by, [0.0, 0.0, 1.0], 0.13 * by);
    // The other two swing against each other, by less the softer the first. How much less is found.
    let first = |by: f64, out: f64| (0, by, [-third, 2.0 * third, 2.0 * third], out);
    for (soft, by, want, within) in [
        last(1e-2),
        last(1e-3),
        last(1e-5),
        first(1e-3, 2e-3),
        first(1e-5, 4e-4),
    ] {
        let mut of = [1e12; 3];
        of[soft] *= by;
        let (went, back) = (row(of, false), row(of, true));
        for i in 0..3 {
            let (x, y) = (went[i], back[i]);
            assert!((x - want[i]).abs() < within, "{soft}, {by:e}: {went:?}");
            assert!((x - y).abs() < 1e-12, "{soft}, {by:e}: {went:?} {back:?}");
        }
    }
    // And by that part of it, no less: the work done on the second is of the first order.
    let went = row([1e12, 1e12, 1e9], false);
    assert!((went[1] / 1e-3 - 0.122).abs() < 1e-3, "{went:?}");
    // Alike, neither of them waits.
    let went = row([1e12; 3], false);
    assert!(went[1] > 0.07 && went[0] > -0.08, "{went:?}");
}

/// Where all are made of one thing it is the one modulus that makes, to the bit: in a row, creeping
/// and not, and on a floor. And a wall is what it is made of and not what the wall before it is.
#[test]
fn all_of_one_thing_is_one_modulus() {
    let surface = Surface::new(0.8, 0.2);
    let none = AccelerationVec::ZERO;
    let [steel, _, nylon] = MADE_OF.map(made_of);
    let ends = |mut land: Clumps| {
        run(&mut land, 4e-3, 4);
        let of = |i| {
            let c = land.clump(i);
            (c.position().to_si(), c.velocity().to_si(), c.spin())
        };
        (0..land.count()).map(of).collect::<Vec<_>>()
    };
    for drift in [0.0, 1e-9, 0.2] {
        // Onto the floor, the second on the first or creeping or coming onto it, and something far off
        // that creeps onto the floor.
        let set = balls(&[
            [0.0, 0.011, 0.1, -0.5],
            [0.0, 0.031, 0.0, -0.5 - drift],
            [0.5, 0.01, 0.0, -1e-9],
        ]);
        let of = |set: &[Clump]| Clumps::new("x", set, none, surface, Time::ms(1.0));
        let one = of(&set)
            .with_wall(floor(surface))
            .with_contact_modulus(steel.against(steel));
        let said: Vec<Clump> = set
            .iter()
            .map(|c| c.clone().with_elasticity(steel))
            .collect();
        let each = of(&said).with_wall(floor(surface).with_elasticity(steel));
        let (one, each) = (ends(one), ends(each));
        assert_eq!(one, each, "{drift}");
        assert!(one[1].1.z > 0.0 && one[2].1.z > 0.0, "{one:?}");
        let softer = of(&said).with_wall(floor(surface).with_elasticity(nylon));
        assert_ne!(ends(softer), one);
        let beside = plane(DVec3::X, -9.0, surface).with_elasticity(nylon);
        let steel_floor = floor(surface).with_elasticity(steel);
        let second = of(&said).with_wall(beside).with_wall(steel_floor);
        assert_eq!(ends(second), one, "{drift}");
    }
}

/// The slower a hit on something soft the longer, and on nylon one between `1e-5` and `1.7e-3` m/s
/// outlasts a millisecond. Under gravity those are landings already, so what bounces to rest on it
/// gets there, and lies as high as it should.
#[test]
fn what_bounces_on_something_soft_comes_to_rest() {
    let surface = Surface::new(0.5, 0.3);
    let [steel, _, nylon] = MADE_OF.map(made_of);
    let of = |x: f64, up: f64, made: Elasticity| {
        Clump::new(&[ball(0.0327, 0.01, DVec3::new(x, 0.0, up))]).with_elasticity(made)
    };
    let set = [
        of(0.0, 0.02, steel),
        of(0.001, 0.045, nylon),
        of(-9.0, 0.03, steel),
    ];
    let land = Clumps::new("soft", &set, down(), surface, Time::ms(1.0));
    let mut land = land.with_wall(floor(surface).with_elasticity(nylon));
    run(&mut land, 2.0, 200);
    assert!(land.hits() > 6, "{}", land.hits());
    let lies = land.clump(2);
    let (up, speed) = (lies.position().to_si().z, lies.velocity().to_si().length());
    assert!((up - 0.01).abs() < KEPT && speed < 1e-9, "{up}, {speed:e}");
}

/// What no material has, what only some of them say, and what is said twice over are refused by name,
/// whichever is said first. Plain balls have hits that take no time, and say so of a wall that would.
#[test]
fn what_is_made_of_nothing_is_refused() {
    let surface = Surface::new(0.5, 0.0);
    let steel = made_of(MADE_OF[0]);
    let land = |first: Option<Elasticity>, second: Option<Elasticity>, wall: Option<Elasticity>| {
        let of = |x: f64, e: Option<Elasticity>| {
            let c = Clump::new(&[ball(0.1, 0.01, DVec3::new(x, 0.0, 0.01))]);
            e.map_or(c.clone(), |e| c.with_elasticity(e))
        };
        let set = [of(0.0, first), of(1.0, second)];
        let on = floor(surface);
        let on = wall.map_or(on, |e| on.with_elasticity(e));
        Clumps::new("two", &set, down(), surface, Time::ms(1.0)).with_wall(on)
    };
    let why = |land: Clumps| land.refusal().map(|w| w.to_string()).unwrap_or_default();
    let all = Some(steel);
    assert_eq!(why(land(all, all, all)), "");
    assert_eq!(why(land(None, None, None)), "");
    for (e, v, says) in [
        (0.0, 0.3, "Young's modulus"),
        (-1.0, 0.3, "Young's modulus"),
        (f64::NAN, 0.3, "Young's modulus"),
        (f64::INFINITY, 0.3, "Young's modulus"),
        (1e9, -1.0, "Poisson's ratio"),
        (1e9, 0.51, "Poisson's ratio"),
        (1e9, 1.02, "Poisson's ratio"),
        (1e9, f64::NAN, "Poisson's ratio"),
    ] {
        let bad = Some(made_of((e, v)));
        // Nor is there a modulus to be had of it for all the contacts.
        for both in [
            steel.against(made_of((e, v))),
            made_of((e, v)).against(steel),
        ] {
            assert!(both.to_si().is_nan(), "{e}, {v}: {both:?}");
        }
        let (body, wall) = (why(land(all, bad, all)), why(land(all, all, bad)));
        assert!(body.contains(says) && body.contains("body 1"), "{body}");
        assert!(wall.contains(says) && wall.contains("wall 0"), "{wall}");
    }
    for v in [-0.7, 0.0, 0.5] {
        assert_eq!(why(land(Some(made_of((1e9, v))), all, all)), "", "{v}");
    }
    for (some, who) in [
        (land(all, None, all), ["body 0 says", "body 1 does not"]),
        (land(None, all, all), ["body 1 says", "body 0 does not"]),
        (land(all, all, None), ["body 0 says", "wall 0 does not"]),
        (land(None, None, all), ["wall 0 says", "body 0 does not"]),
    ] {
        let why = why(some);
        assert!(who.iter().all(|w| why.contains(w)), "{why}");
    }
    for (one, says) in [
        (Give::Stiffness(1e6), "stiffness"),
        (Give::Modulus(1e10), "modulus"),
    ] {
        let why = why(on_contacts(land(all, all, all), one));
        assert!(
            why.contains("one or the other") && why.contains(says),
            "{why}"
        );
    }
    let one = [ball(0.1, 0.01, DVec3::Z)];
    let plain = |wall: Wall| HardSpheres::new("plain", &one, down(), surface).with_wall(wall);
    assert!(plain(floor(surface)).refusal().is_none());
    let plain = plain(floor(surface).with_elasticity(steel));
    let why = plain.refusal().expect("refused").to_string();
    assert!(
        why.contains("wall 0") && why.contains("takes no time"),
        "{why}"
    );
}

/// As [`made_of`], of something that yields at this many pascals.
fn yielding(of: (f64, f64), strength: f64) -> Elasticity {
    made_of(of).with_yield_strength(Pressure::from_si(strength))
}

/// The speed from which a mass `m` on a round contact dents it, and the part of its speed it leaves one
/// with at `v`: Thornton's, for a pressure of 1.6 times what the metal yields at.
fn dents_from(modulus: f64, r: f64, m: f64, strength: f64) -> f64 {
    let p = 1.6 * strength;
    let half = std::f64::consts::FRAC_PI_2;
    (16.0 / 15.0 * half.powi(5) * p.powi(5) * r.powi(3) / (modulus.powi(4) * m)).sqrt()
}

fn dented(x: f64) -> f64 {
    if x >= 1.0 {
        return 1.0;
    }
    let wide = x + 2.0 * (1.2 - 0.2 * x * x).sqrt();
    (1.2 * 3f64.sqrt() * (1.0 - x * x / 6.0)).sqrt() * (x / wide).powf(0.25)
}

/// A hard hit dents what yields first and is given back less of: by how much is Thornton's closed form,
/// from where it begins to a thousand times as fast, on a wall and on another ball, whichever of the two
/// yields, and with a restitution besides, which multiplies it.
#[test]
fn a_dent_is_not_given_back() {
    let none = AccelerationVec::ZERO;
    let [steel, glass, nylon] = MADE_OF;
    let alu = (69e9, 0.33);
    let (mut worst, mut ran) = (0.0f64, [0; 3]);
    for (first, other, strength) in [
        (yielding(steel, 1e9), yielding(steel, 1e9), 1e9),
        (yielding(steel, 2e9), yielding(alu, 270e6), 270e6),
        (yielding(alu, 270e6), yielding(steel, 2e9), 270e6),
        (made_of(glass), yielding(steel, 300e6), 300e6),
        (yielding(nylon, 60e6), made_of(steel), 60e6),
    ] {
        let modulus = first.against(other).to_si();
        for second in [None, Some((0.3, 0.03))] {
            let (m, r): (f64, f64) = second.map_or((0.1, 0.02), |(m, r)| {
                (0.1 * m / (0.1 + m), 0.02 * r / (0.02 + r))
            });
            let from = dents_from(modulus, r, m, strength);
            let speeds = [0.5, 0.99, 1.01, 1.38, 3.0, 11.0, 25.0, 51.0, 100.0, 1000.0];
            let every = speeds
                .iter()
                .flat_map(|by| [1.0, 0.9, 0.4, 0.1].map(|e| (*by, e)));
            for (by, e) in every {
                let v = by * from;
                // Past a tenth of the radius it is refused. Three of the ten are still clear of that at
                // a thousand times, and all but nylon on the wall at a hundred.
                let past = (m / (std::f64::consts::PI * 1.6 * strength * r)).sqrt() * v;
                if past > 0.095 * second.map_or(0.02, |(_, r)| r.min(0.02)) {
                    continue;
                }
                ran[usize::from(by >= 100.0) + usize::from(by >= 1000.0)] += 1;
                let surface = Surface::new(e, 0.0);
                let mut set = vec![Clump::new(&[ball(0.1, 0.02, DVec3::Z * 0.02)])
                    .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v))
                    .with_elasticity(first)];
                set.extend(
                    second.map(|(m, r)| {
                        Clump::new(&[ball(m, r, DVec3::Z * -r)]).with_elasticity(other)
                    }),
                );
                let mut land = Clumps::new("one", &set, none, surface, Time::ms(5.0));
                if second.is_none() {
                    land = land.with_wall(floor(surface).with_elasticity(other));
                }
                let heat = run(&mut land, 5e-3, 1);
                let up = |i: usize| land.clump(i).velocity().to_si().z;
                let back = (up(0) - second.map_or(0.0, |_| up(1))) / v;
                let want = e * dented(1.0 / by);
                worst = worst.max((back - want).abs());
                // Coming out is followed in parts a tenth as fine as going in where little is given
                // back, and where in one of them it turns round is out by as much.
                assert!(
                    (back - want).abs() < 2e-4,
                    "{by}, {e}, {second:?}: {back} and not {want}"
                );
                let lost = 0.5 * m * v * v * (1.0 - want * want);
                assert!((heat - lost).abs() < 2e-4 * m * v * v, "{heat} {lost}");
            }
        }
    }
    println!("out by {worst:e} of the speed at the most, {ran:?} hits");
    assert_eq!(ran, [320, 36, 12]);
}

/// How deep it goes is from the work of it, `1/2 m v^2`, and what is given back has no part in that:
/// the pressure is the same all over past where it yields.
#[test]
fn a_dent_is_as_deep_as_the_work_makes_it() {
    let soft = yielding(MADE_OF[0], 100e6);
    let (m, r, p) = (0.1, 0.02, 160e6);
    let modulus = soft.against(soft).to_si();
    let wide = std::f64::consts::FRAC_PI_2 * p / modulus;
    let from = r * wide * wide;
    let hard = std::f64::consts::PI * p * r;
    // As far as it is elastic, and a force that grows from there by `pi p R` for each metre.
    let deep = 0.1 * r;
    let first = 8.0 / 15.0 * modulus * r.sqrt() * from.powf(2.5);
    let held = 4.0 / 3.0 * modulus * r.sqrt() * from.powf(1.5);
    let work = first + held * (deep - from) + 0.5 * hard * (deep - from) * (deep - from);
    let v = (2.0 * work / m).sqrt();
    for e in [1.0, 0.5, 0.0] {
        let sinks = |by: f64| {
            let surface = Surface::new(e, 0.0);
            let c = Clump::new(&[ball(m, r, DVec3::Z * r)])
                .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v * by))
                .with_elasticity(soft);
            let mut land = Clumps::new("one", &[c], down(), surface, Time::ms(5.0))
                .with_wall(floor(surface).with_elasticity(soft));
            land.step(Time::ZERO, Time::ms(5.0), &mut Exchange::new())
                .map_err(|w| w.to_string())
        };
        assert_eq!(sinks(1.0 - 4e-4), Ok(()), "{e}");
        let why = sinks(1.0 + 4e-4).unwrap_err();
        assert!(why.contains("sinks further"), "{why}");
    }
}

/// The law by itself: the force and how fast it grows meet where it yields, what it takes is the sum of
/// its two parts, and what it gives back goes by the flatter cap the dent leaves, `R' F = R F'` with
/// `F'` what the same width would take if nothing yielded.
#[test]
fn a_dented_contact_takes_and_gives_what_it_should() {
    let (modulus, r, p) = (110e9, 0.01f64, 1.6e9);
    let k = 4.0 / 3.0 * modulus * r.sqrt();
    let wide = std::f64::consts::FRAC_PI_2 * p / modulus;
    let (from, hard) = (r * wide * wide, std::f64::consts::PI * p * r);
    let law = Law::Dents { k, from, hard };
    let close =
        |a: f64, b: f64, what: &str| assert!((a / b - 1.0).abs() < 1e-12, "{what}: {a} {b}");
    close(hard, 1.5 * k * from.sqrt(), "how fast it grows");
    close(
        hard * from * 2.0 / 3.0,
        k * from.powf(1.5),
        "where it yields",
    );
    for by in [0.3, 1.000_001, 2.0, 50.0] {
        let deep = by * from;
        let force = if by > 1.0 {
            k * from.powf(1.5) + hard * (deep - from)
        } else {
            k * deep.powf(1.5)
        };
        close(law.at(deep), force, "force");
        let work = |deep: f64| {
            let past = (deep - from).max(0.0);
            0.4 * k * deep.min(from).powf(2.5)
                + k * from.powf(1.5) * past
                + 0.5 * hard * past * past
        };
        // A part that is wholly on one side of it has the mean exactly, down to where the two works
        // have too few figures left to take one from the other.
        let h = 0.5 * (deep - from).abs().min(deep);
        if h > 1e-3 * from {
            close(
                law.over(deep, h) * 2.0 * h,
                work(deep + h) - work(deep - h),
                "mean",
            );
        }
        // The width is as it would be with nothing yielding, and the cap is flatter.
        let around = (r * deep).sqrt();
        let flat = 4.0 * modulus * around.powi(3) / (3.0 * force);
        let left = around * around / flat;
        for e in [1.0, 0.3] {
            let back = law.back(e, deep);
            let depth = e * e * left;
            close(law.left(deep) * e * e, depth, "left");
            close(back.at(depth), force, "where it turns");
            let gives = back.over(0.5 * depth, 0.5 * depth) * depth;
            close(gives, e * e * 0.4 * force * left, "given back");
        }
        // And how fast a landing that goes so deep is, and how stiff the cap is then.
        let (parts, v) = (30.0, (2.0 * 30.0 * work(deep)).sqrt());
        close(law.lands_at(force, parts), v, "landing");
        let stiff = 1.5 * force / left;
        close(law.stiffest(0.0, v, parts), stiff, "stiffest");
        close(law.stiffest(deep, 0.0, parts), stiff, "there");
        assert_eq!(law.dented(deep), by > 1.0);
    }
    // A part that straddles nothing at the start, longer than all it goes before it yields. What is
    // elastic of it is taken as the spring past it, which is out by 3.7e-5 of the whole here.
    let (middle, either) = (20.0 * from, 30.0 * from);
    let mean = law.over(middle, either);
    let all = 0.4 * k * from.powf(2.5)
        + k * from.powf(1.5) * 49.0 * from
        + 0.5 * hard * (49.0 * from).powi(2);
    assert!((mean * 2.0 * either / all - 1.0).abs() < 1e-4, "{mean}");
}

/// What is not hit hard enough to dent goes as if nothing could, to the bit: in a row, on a floor, and
/// rubbing. And what creeps does not dent, whatever it is of.
#[test]
fn what_does_not_dent_is_as_it_was() {
    let none = AccelerationVec::ZERO;
    let ends = |made: Elasticity, e: f64, v: f64| {
        let surface = Surface::new(e, 0.2);
        let set: Vec<Clump> = balls(&[[0.0, 0.011, 0.5 * v, -v], [0.0, 0.031, 0.0, -v]])
            .into_iter()
            .map(|c| c.with_elasticity(made))
            .collect();
        let mut land = Clumps::new("x", &set, none, surface, Time::ms(1.0))
            .with_wall(floor(surface).with_elasticity(made));
        run(&mut land, 2e-3 / v, 4);
        [0, 1].map(|i| {
            let c = land.clump(i);
            (c.position().to_si(), c.velocity().to_si(), c.spin())
        })
    };
    let steel = MADE_OF[0];
    for e in [1.0, 0.7] {
        let plain = ends(made_of(steel), e, 0.5);
        assert!(plain[1].1.z > 0.0, "{plain:?}");
        assert_eq!(ends(yielding(steel, 5e9), e, 0.5), plain);
        assert_ne!(ends(yielding(steel, 5e8), e, 0.5), plain);
    }
    let lead = (16e9, 0.44);
    assert_eq!(
        ends(yielding(lead, 1e5), 0.7, 1e-6),
        ends(made_of(lead), 0.7, 1e-6)
    );
}

/// A cap as Thornton has it, for what follows: its force as the two go in and out of each other.
struct Cap {
    modulus: f64,
    r: f64,
    p: f64,
    e: f64,
    deep: f64,
}

impl Cap {
    fn force(&mut self, d: f64) -> f64 {
        use std::f64::consts::PI;
        let (k, p) = (4.0 / 3.0 * self.modulus, self.p);
        let from = self.r * (PI * p / (2.0 * self.modulus)).powi(2);
        let held = k * self.r.sqrt() * from.powf(1.5);
        let into = |d: f64| {
            if d > from {
                held + PI * p * self.r * (d - from)
            } else {
                k * self.r.sqrt() * d.max(0.0).powf(1.5)
            }
        };
        if d >= self.deep {
            self.deep = d.max(0.0);
            return into(d);
        }
        if self.deep == 0.0 {
            return 0.0;
        }
        let most = into(self.deep);
        let flat = if self.deep > from {
            k / most * ((2.0 * most + held) / (2.0 * PI * p)).powf(1.5)
        } else {
            self.r
        };
        let left = (most / (k * flat.sqrt())).powf(2.0 / 3.0) * self.e * self.e;
        most * ((d - self.deep + left).max(0.0) / left).powf(1.5)
    }
}

/// Balls of these masses in a row and touching, the first at `v`, followed in parts so short that what
/// is left of them is nothing here. How each goes when it is over. Once nothing presses that hit is
/// done: they are where they were when it began, and two that meet again find no dent.
fn a_row_that_dents(m: [f64; 3], v: f64, mut caps: [Cap; 2], part: f64) -> ([f64; 3], bool) {
    let (mut x, mut u) = ([0.0; 3], [v, 0.0, 0.0]);
    let (mut free, mut was, mut again) = (0, [0.0f64; 2], false);
    while free < 2000 {
        for i in 0..3 {
            x[i] += 0.5 * part * u[i];
        }
        let f = [0, 1].map(|i| {
            let d = x[i] - x[i + 1];
            // Pressed once more after it had begun to come out.
            again |= d > was[i] && was[i] > 0.0 && d < caps[i].deep * (1.0 - 1e-9);
            was[i] = d;
            caps[i].force(d)
        });
        if f == [0.0; 2] {
            caps.iter_mut().for_each(|c| c.deep = 0.0);
            x = [0.0; 3];
        }
        u[0] -= part * f[0] / m[0];
        u[1] += part * (f[0] - f[1]) / m[1];
        u[2] += part * f[1] / m[2];
        for i in 0..3 {
            x[i] += 0.5 * part * u[i];
        }
        let over = f == [0.0; 2] && u[0] <= u[1] && u[1] <= u[2];
        free = if over { free + 1 } else { 0 };
    }
    (u, again)
}

/// A row in which both contacts dent, and where a light one in the middle is thrown back and forth so
/// that a contact that has begun to come out is pressed again: it goes back in the way it came out, and
/// dents further only past where it was. Against the three followed by themselves with Thornton's caps,
/// which they are within 1e-5 of, by the parts a hit is followed in.
#[test]
fn a_blow_down_a_row_dents_all_it_goes_through() {
    let none = AccelerationVec::ZERO;
    let steel = MADE_OF[0];
    let mut pressed_again = 0;
    for (m, strengths, e) in [
        ([0.0327; 3], [1e9, 1e9, 1e9], 1.0),
        ([0.0327; 3], [1e9, 3e8, 2e9], 0.9),
        ([0.0327, 0.003, 0.05], [1e9, 1e9, 1e9], 1.0),
        ([0.0327, 0.01, 0.0327], [5e8, 1e9, 1e9], 0.8),
    ] {
        let v = 1.0;
        let set: Vec<Clump> = (0..3)
            .map(|i| {
                Clump::new(&[ball(m[i], 0.01, DVec3::X * 0.02 * i as f64)])
                    .with_velocity(VelocityVec::m_per_s(if i == 0 { v } else { 0.0 }, 0.0, 0.0))
                    .with_elasticity(yielding(steel, strengths[i]))
            })
            .collect();
        let surface = Surface::new(e, 0.0);
        let mut row = Clumps::new("row", &set, none, surface, Time::ms(5.0));
        run(&mut row, 5e-3, 1);
        let went = [0, 1, 2].map(|i| row.clump(i).velocity().to_si().x);
        let modulus = made_of(steel).against(made_of(steel)).to_si();
        let caps = [0, 1].map(|i| Cap {
            modulus,
            r: 0.005,
            p: 1.6 * f64::min(strengths[i], strengths[i + 1]),
            e,
            deep: 0.0,
        });
        let (want, again) = a_row_that_dents(m, v, caps, 2e-9);
        pressed_again += usize::from(again);
        println!("{went:?} against {want:?}, {again}");
        for i in 0..3 {
            assert!((went[i] - want[i]).abs() < 3e-5, "{went:?} {want:?}");
        }
    }
    assert!(pressed_again > 0, "none was pressed again");
}

/// A heap that dents and rubs keeps its books, and comes to rest where one that does not dent does.
#[test]
fn a_heap_that_dents_keeps_its_books_and_comes_to_rest() {
    let surface = Surface::new(0.9, 0.3);
    let steel = MADE_OF[0];
    let hits = |strength: f64| {
        let set: Vec<Clump> = balls(&[
            [0.0, 0.03, 0.0, -1.0],
            [0.001, 0.055, 0.0, -1.0],
            [-0.3, 0.1, 0.1, 0.0],
        ])
        .into_iter()
        .map(|c| c.with_elasticity(yielding(steel, strength)))
        .collect();
        let mut land = Clumps::new("heap", &set, down(), surface, Time::ms(1.0))
            .with_wall(floor(surface).with_elasticity(made_of(steel)));
        // The books are asked of in `run`.
        let heat = run(&mut land, 3.0, 300);
        assert!(heat > 0.0);
        for i in 0..3 {
            let lies = land.clump(i);
            let (up, falls) = (lies.position().to_si().z, lies.velocity().to_si().z);
            assert!(
                (up - 0.01).abs() < KEPT && falls.abs() < 1e-9,
                "{i}: {up} {falls:e}"
            );
        }
        land.hits()
    };
    let (soft, hard) = (hits(2e8), hits(1e11));
    assert!(soft < hard, "{soft} {hard}");
}

/// What nothing yields at is refused by name, on a body and on a wall, and no modulus is had of it.
#[test]
fn what_yields_at_nothing_is_refused() {
    let surface = Surface::new(0.5, 0.0);
    let steel = MADE_OF[0];
    let land = |body: Elasticity, wall: Elasticity| {
        let c = Clump::new(&[ball(0.1, 0.01, DVec3::Z * 0.01)]).with_elasticity(body);
        Clumps::new("one", &[c], down(), surface, Time::ms(1.0))
            .with_wall(floor(surface).with_elasticity(wall))
    };
    let why = |land: Clumps| land.refusal().map(|w| w.to_string()).unwrap_or_default();
    let fine = yielding(steel, 1e9);
    assert_eq!(why(land(fine, made_of(steel))), "");
    for y in [0.0, -1e9, f64::NAN, f64::INFINITY] {
        let bad = yielding(steel, y);
        let (body, wall) = (why(land(bad, fine)), why(land(fine, bad)));
        assert!(
            body.contains("yield strength") && body.contains("body 0"),
            "{body}"
        );
        assert!(
            wall.contains("yield strength") && wall.contains("wall 0"),
            "{wall}"
        );
        assert!(fine.against(bad).to_si().is_nan());
    }
}

/// A dent under something that rubs, and under each foot of a body that stands on four. A ball that
/// slides all through a hit is slowed by `mu (1 + e) v` across, with the `e` the dent leaves. A plate
/// that lands flat on four alike has a quarter of its mass on each, so it dents from another speed.
#[test]
fn a_dent_is_what_rubs_and_what_each_foot_makes() {
    let none = AccelerationVec::ZERO;
    let of = yielding(MADE_OF[0], 1e9);
    let modulus = of.against(of).to_si();
    for (e, v) in [(1.0, 1.0), (0.6, 3.0)] {
        let surface = Surface::new(e, 0.2);
        let c = Clump::new(&[ball(0.1, 0.02, DVec3::Z * 0.02)])
            .with_velocity(VelocityVec::m_per_s(20.0, 0.0, -v))
            .with_elasticity(of);
        let on = floor(surface).with_elasticity(of);
        let mut land = Clumps::new("one", &[c], none, surface, Time::ms(1.0)).with_wall(on);
        run(&mut land, 1e-3, 1);
        let went = land.clump(0).velocity().to_si();
        let want = e * dented(dents_from(modulus, 0.02, 0.1, 1e9) / v);
        assert!((went.z / v - want).abs() < 2e-4, "{went} {want}");
        let slowed = (20.0 - went.x) / v;
        assert!(
            (slowed - 0.2 * (1.0 + want)).abs() < 1e-4,
            "{slowed} {want}"
        );

        let foot = |x: f64, y: f64| ball(0.025, 0.02, DVec3::new(x, y, 0.02));
        let plate = [
            foot(-0.1, -0.1),
            foot(0.1, -0.1),
            foot(-0.1, 0.1),
            foot(0.1, 0.1),
        ];
        let c = Clump::new(&plate)
            .with_velocity(VelocityVec::m_per_s(0.0, 0.0, -v))
            .with_elasticity(of);
        let mut land = Clumps::new("four", &[c], none, surface, Time::ms(1.0)).with_wall(on);
        run(&mut land, 1e-3, 1);
        let (went, spin) = (land.clump(0).velocity().to_si(), land.clump(0).spin());
        let want = e * dented(dents_from(modulus, 0.02, 0.025, 1e9) / v);
        assert!((went.z / v - want).abs() < 2e-4, "{went} {want}");
        assert!(spin.length() < 1e-9, "{spin}");
    }
}

/// The ways a contact may push back, each on what it is given: not at all, as a spring, as a round one,
/// and as one that is of something that dents.
fn each_way(system: impl Fn(bool) -> Clumps) -> [(&'static str, Clumps); 4] {
    [
        ("rigid", system(false)),
        (
            "spring",
            system(false).with_contact_stiffness(Stiffness::from_si(1e7)),
        ),
        (
            "round",
            system(false).with_contact_modulus(Pressure::from_si(110e9)),
        ),
        ("dents", system(true)),
    ]
}

/// Nothing weighs anything and a hit gives nothing back, so what it leaves is rounding and no hit. It was
/// taken for one, and a ball stopped by a wall hit it a hundred thousand times and was refused.
#[test]
fn what_a_stop_leaves_is_no_hit() {
    let none = AccelerationVec::ZERO;
    let of = yielding(MADE_OF[0], 1e9);
    // At 0.7 m/s what stops a rigid one is rounded too, and at 1 it is not.
    for (e, mu, v) in [
        (0.0, 0.0, 1.0),
        (0.0, 0.0, 0.7),
        (0.0, 0.3, 1.0),
        (0.0, 0.3, 0.7),
        (0.005, 0.0, 1.0),
    ] {
        let surface = Surface::new(e, mu);
        let make = |set: &[[f64; 4]], made: bool| {
            let set: Vec<Clump> = balls(set)
                .into_iter()
                .map(|c| if made { c.with_elasticity(of) } else { c })
                .collect();
            let on = floor(surface);
            let on = if made { on.with_elasticity(of) } else { on };
            Clumps::new("stop", &set, none, surface, Time::ms(1.0)).with_wall(on)
        };
        let wall = each_way(|made| make(&[[0.0, 0.0101, 0.0, -v]], made));
        // Two that come at each other as fast, far enough up to touch only to their rounding.
        let apart = [[0.0, 0.5, 0.0, -0.5 * v], [0.0, 0.48, 0.0, 0.5 * v]];
        let pair = each_way(|made| make(&apart, made));
        for (way, mut land) in wall.into_iter().chain(pair) {
            // A rigid one parts at the restitution however small that is, and the others at none.
            let back = if way == "rigid" { e } else { 0.0 };
            run(&mut land, 30e-3, 30);
            assert_eq!(land.hits(), 1, "{way}, {e}, {mu}, {v}, {}", land.count());
            for i in 0..land.count() {
                let went = land.clump(i).velocity().to_si().length();
                let want = back * v / land.count() as f64;
                // Some tens of ulps, which is what a few hundred parts of a hit add up to.
                assert!((went - want).abs() < 1e-14, "{way}: {went}");
            }
        }
    }
}

/// A hit is one however slow it is. Two balls that touch to their rounding were further apart than they
/// could go in a contact step, so the place they met at was left out of their hit and nothing came of it.
#[test]
fn a_hit_is_one_however_slow() {
    let none = AccelerationVec::ZERO;
    let of = yielding(MADE_OF[0], 1e9);
    for v in [1e-15, 1e-12, 1e-9] {
        for e in [1.0, 0.5, 0.0] {
            let surface = Surface::new(e, 0.0);
            // By themselves, and as the near ends of two that stand on end.
            for long in [false, true] {
                let ends = |z: f64, next: f64, v: f64, made: bool| {
                    let mut set = vec![ball(0.03, 0.01, DVec3::Z * z)];
                    if long {
                        set.push(ball(0.03, 0.01, DVec3::Z * (z + next)));
                    }
                    let c = Clump::new(&set).with_velocity(VelocityVec::from_si(DVec3::Z * v));
                    if made {
                        c.with_elasticity(of)
                    } else {
                        c
                    }
                };
                let every = each_way(|made| {
                    let set = [ends(0.5, 0.02, -v, made), ends(0.48, -0.02, 0.0, made)];
                    Clumps::new("slow", &set, none, surface, Time::ms(1.0))
                });
                for (way, mut land) in every {
                    run(&mut land, 3e-3, 3);
                    assert_eq!(land.hits(), 1, "{way}, {v}, {e}, {long}");
                    let went = |i: usize| land.clump(i).velocity().to_si().z / v;
                    let (upper, lower) = (-0.5 * (1.0 - e), -0.5 * (1.0 + e));
                    // As the module has it: a thousandth where nothing is given back.
                    let near = if e == 0.0 { 1e-3 } else { 1e-4 };
                    assert!((went(0) - upper).abs() < near, "{way}, {v}: {}", went(0));
                    assert!((went(1) - lower).abs() < near, "{way}, {v}: {}", went(1));
                }
            }
        }
    }
}

/// What a body may be going at by rounding is by the hardest hit it has been in, and by that of whatever
/// struck it. What nothing has struck keeps none.
#[test]
fn what_a_hit_was_known_to_stays_with_both() {
    let surface = Surface::new(0.5, 0.0);
    let set = balls(&[
        [0.0, 0.50, 0.0, -2.0],
        [0.0, 0.47, 0.0, 0.0],
        [1.0, 0.50, 0.0, 0.0],
    ]);
    let none = AccelerationVec::ZERO;
    let mut land =
        Clumps::new("three", &set, none, surface, Time::ms(1.0)).with_wall(floor(surface));
    run(&mut land, 10e-3, 10);
    assert_eq!(land.hits(), 1);
    assert_eq!(land.now.doubt, [2e-13, 2e-13, 0.0]);
    // The lower one goes on at 1.5 to the floor, and comes back from it at less.
    run(&mut land, 0.35, 350);
    assert!(land.hits() > 1);
    assert_eq!(land.now.doubt, [2e-13, 2e-13, 0.0]);

    // One that is known to no better than that leaves the next one it strikes so, though it is slower.
    let set = balls(&[[0.0, 0.50, 0.0, -0.5], [0.0, 0.47, 0.0, 0.0]]);
    let mut land = Clumps::new("two", &set, none, surface, Time::ms(1.0));
    land.now.doubt[0] = 2e-13;
    run(&mut land, 30e-3, 30);
    assert_eq!(land.hits(), 1);
    assert_eq!(land.now.doubt, [2e-13, 2e-13]);
}

/// And it is that for what comes back later too: one left some way off by a stop comes up to what it
/// touches next at a speed that is rounding, and has landed there and not hit it. Either of the two may
/// be the one it was left to, and one that was in no such hit does hit, as slowly as that.
#[test]
fn what_comes_up_by_rounding_has_landed() {
    let surface = Surface::new(0.5, 0.0);
    let none = AccelerationVec::ZERO;
    // The slower goes less than the rounding of where it is in a step, and the other meets inside one.
    let cases = [1e-14, 1e-10].into_iter().flat_map(|v| {
        [
            (v, [0.0, 0.0], 1),
            (v, [100.0 * v, 0.0], 0),
            (v, [0.0, 100.0 * v], 0),
            (v, [0.5 * v, 0.0], 1),
        ]
    });
    for (v, doubt, hits) in cases {
        let off = 2.00037 * v;
        let set = balls(&[[0.0, 0.03 + off, 0.0, -v], [0.0, 0.01, 0.0, 0.0]]);
        let every = each_way(|made| {
            let of = yielding(MADE_OF[0], 1e9);
            let made = |c: Clump| if made { c.with_elasticity(of) } else { c };
            let set: Vec<Clump> = set.iter().cloned().map(made).collect();
            Clumps::new("late", &set, none, surface, Time::ms(1.0))
        });
        for (way, mut land) in every {
            land.now.doubt = doubt.to_vec();
            run(&mut land, 1.0, 1000);
            assert_eq!(land.hits(), 0, "{way}: not there yet");
            run(&mut land, 4.0, 4000);
            assert_eq!(land.hits(), hits, "{way}, {v}, {doubt:?}");
            let apart = (land.clump(0).position() - land.clump(1).position()).to_si();
            // They go on together, and where each is rounds by half an ulp a step, `2^-59` m. One let
            // through would be three seconds further in, at `v` or what is left of it.
            let rounds = 5000.0 * 0.5f64.powi(59);
            assert!(apart.z > 0.02 - rounds, "{way}, {v}: {apart}");
        }
    }
}

/// What lands flat lands on every foot, however slow: each is off the floor, or off what stands on it, by its
/// own rounding, which is more than it goes in a step. With one of them alone in the hit it came up turning.
#[test]
fn what_lands_flat_and_slow_lands_on_every_foot() {
    let none = AccelerationVec::ZERO;
    let of = yielding(MADE_OF[0], 1e9);
    let surface = Surface::new(0.5, 0.0);
    let plate = |z: f64, v: f64, made: bool, feet: usize| {
        let set: Vec<Sphere> = [(-0.1, -0.1), (0.1, -0.1), (-0.1, 0.1), (0.1, 0.1)][..feet]
            .iter()
            .map(|(x, y)| ball(0.025, 0.01, DVec3::new(*x, *y, z)))
            .collect();
        let c = Clump::new(&set).with_velocity(VelocityVec::from_si(DVec3::Z * v));
        if made {
            c.with_elasticity(of)
        } else {
            c
        }
    };
    for v in [1e-15, 1e-9, 1e-3] {
        for feet in [1, 4] {
            let on_floor = each_way(|made| {
                let on = plane(DVec3::Z, 0.48, surface);
                let on = if made { on.with_elasticity(of) } else { on };
                let set = [plate(0.49, -v, made, feet)];
                Clumps::new("floor", &set, none, surface, Time::ms(1.0)).with_wall(on)
            });
            let on_other = each_way(|made| {
                let set = [plate(0.5, -v, made, feet), plate(0.48, 0.0, made, feet)];
                Clumps::new("other", &set, none, surface, Time::ms(1.0))
            });
            let every = on_floor.into_iter().map(|w| (w, 0.5));
            for ((way, mut land), up) in every.chain(on_other.into_iter().map(|w| (w, -0.25))) {
                let gap = land
                    .spot(&land.now.paces, land.meetings(&land.now.paces, 1.0)[0])
                    .gap;
                assert!(gap > 0.0 && gap < 1e-16, "{gap:e}");
                run(&mut land, 3e-3, 3);
                let what = format!("{way}, {v}, {feet}, {}", land.count());
                assert_eq!(land.hits(), 1, "{what}");
                let c = land.clump(0);
                let went = c.velocity().to_si().z / v;
                assert!((went - up).abs() < 1e-4, "{what}: {went}");
                // Its feet go by no more than the same ten-thousandth of that.
                assert!(c.spin().length() * 0.1 < 1e-4 * v, "{what}: {}", c.spin());
            }
        }
    }
}
