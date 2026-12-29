use glam::{DMat3, DVec3};
use pantometry_core::conserved::quantity;
use pantometry_core::{Bodies, Domain, Exchange, Rng};
use pantometry_units::{AccelerationVec, Length, LengthVec, Mass, Time, VelocityVec};

use super::{coulomb, struck, turned, Clump, Clumps, Hit};
use crate::{rebound, resolve, Ground, Sphere, Surface, Wall, HEAT};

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
    assert_eq!(digest, 0x14cc_cb5a_a1b0_5665, "{digest:#x}");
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
        (169, 1.0, false, 3),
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
