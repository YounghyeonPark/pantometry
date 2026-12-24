//! [`Passage`] against the equations it is the solution of, solved here another way.
//!
//! The heat equation across a parabola between plates separates into
//!
//! ```text
//!   θ″ + Λ·6y(1−y)·θ = 0,   θ(0) = 0,   θ′(1) = 0
//!   mean temperature left at z:   θ̄(z) = Σ Gₙ e^(−Λₙz),   z = αs/(ub²)
//! ```
//!
//! and `Exact` finds the first terms of that sum by shooting. Everything the library says of the
//! film is held to it: `Λ₀` and the entrance are its two ends, and the outlet temperature and the
//! heat each cell loses are read off a block. The pressure is held to the momentum equation, solved
//! on a grid with the side walls in it, which also says what leaving them out costs.

use pantometry_core::units::{
    Area, DynamicViscosity, Length, Temperature, ThermalConductivity, Time,
};
use pantometry_core::{Domain, Exchange, Substance};
use pantometry_thermal::{Axis, Coolant, Face, Passage, Solid3D};

const INLET: f64 = 290.0;
const WALL: f64 = 350.0;

/// A litre a minute of water through 1 mm by 50 mm by 50 mm.
fn under() -> Passage {
    Passage {
        gap: Length::mm(1.0),
        width: Length::mm(50.0),
        length: Length::mm(50.0),
        fluid: Substance::water(),
        viscosity: DynamicViscosity::from_si(1.0e-3),
        mass_flow_kg_per_s: 0.998 / 60.0,
    }
}

/// Steps across the gap. Fourth order: at half this many the first eigenvalue moves by under 1e-11.
const ACROSS: usize = 1500;

/// `θ′(1)`, `∫wθ` and `∫wθ²` for a trial `Λ`, with `θ(0) = 0`, `θ′(0) = 1` and `w = 6y(1−y)`.
fn shoot(lambda: f64) -> (f64, f64, f64) {
    let h = 1.0 / ACROSS as f64;
    let w = |y: f64| 6.0 * y * (1.0 - y);
    let f = |y: f64, t: f64| -lambda * w(y) * t;
    let (mut t, mut d, mut mean, mut norm) = (0.0, 1.0, 0.0, 0.0);
    for i in 0..ACROSS {
        let y = i as f64 * h;
        let (at, to) = (y + h / 2.0, y + h);
        let (t1, d1) = (d, f(y, t));
        let (t2, d2) = (d + h / 2.0 * d1, f(at, t + h / 2.0 * t1));
        let (t3, d3) = (d + h / 2.0 * d2, f(at, t + h / 2.0 * t2));
        let (t4, d4) = (d + h * d3, f(to, t + h * t3));
        let middle = t + h / 2.0 * t2;
        let next = t + h / 6.0 * (t1 + 2.0 * t2 + 2.0 * t3 + t4);
        mean += h / 6.0 * (w(y) * t + 4.0 * w(at) * middle + w(to) * next);
        norm += h / 6.0 * (w(y) * t * t + 4.0 * w(at) * middle * middle + w(to) * next * next);
        d += h / 6.0 * (d1 + 2.0 * d2 + 2.0 * d3 + d4);
        t = next;
    }
    (d, mean, norm)
}

/// The first terms of the sum, `(Λₙ, Gₙ)`.
struct Exact(Vec<(f64, f64)>);

impl Exact {
    fn new(terms: usize) -> Exact {
        let mut found = Vec::new();
        let (mut at, mut before) = (0.1, shoot(0.1).0);
        while found.len() < terms {
            // They are at least ten apart after the first, and further each time.
            let next = at + 0.5 + found.len() as f64;
            let here = shoot(next).0;
            if (before < 0.0) != (here < 0.0) {
                let (mut lo, mut hi) = (at, next);
                for _ in 0..50 {
                    let mid = 0.5 * (lo + hi);
                    if (shoot(mid).0 < 0.0) == (before < 0.0) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let lambda = 0.5 * (lo + hi);
                let (_, mean, norm) = shoot(lambda);
                found.push((lambda, mean * mean / norm));
            }
            (at, before) = (next, here);
        }
        Exact(found)
    }

    /// `θ̄(z)`: what is left of the coolant's first distance from the wall's temperature.
    fn left(&self, z: f64) -> f64 {
        self.0.iter().map(|(l, g)| g * (-l * z).exp()).sum()
    }
}

/// How far along `s` is, `αs/(ub²)`.
fn along(p: &Passage, s: f64) -> f64 {
    let t = p.fluid.thermal.as_ref().unwrap();
    let alpha = t.conductivity.to_si() / (p.fluid.density.to_si() * t.specific_heat.to_si());
    alpha * s / (p.speed().to_si() * p.gap.to_si() * p.gap.to_si())
}

/// The two numbers a passage hands over, against the equation and against Lévêque's layer.
#[test]
fn the_film_far_on_and_near_the_inlet_are_the_equations_own() {
    let p = under();
    let water = p.coolant(Temperature::from_si(INLET), Face::XMax).unwrap();
    let k = 0.598;
    let first = Exact::new(1).0[0].0;
    let far = water.convection_w_per_m2_k * 1e-3 / k;
    assert!((far / first - 1.0).abs() < 1e-11, "{far} against {first}");

    // Γ(4/3), by the integral it is: ∫e^(−x³)dx over x ≥ 0, whose tail past 4 is below 1e-28.
    let n = 4000;
    let h = 4.0 / n as f64;
    let gamma: f64 = (0..=n)
        .map(|i| {
            let x = i as f64 * h;
            let weight = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * h / 3.0 * (-x * x * x).exp()
        })
        .sum();
    // Lévêque's mean film to `s`, the wall's shear 6u/b. At `s` the entrance, it is the developed.
    let alpha = k / (998.0 * 4182.0);
    let s = water.entrance.to_si();
    let near = 1.5 * k / gamma * (6.0 * p.speed().to_si() / (1e-3 * 9.0 * alpha * s)).cbrt();
    assert!(
        (near / water.convection_w_per_m2_k - 1.0).abs() < 1e-9,
        "{near}"
    );
    assert!((0.4..0.7).contains(&s), "{s}");
}

/// Between those two ends the mean film is within 0.8% of the exact one, over five decades of
/// distance. The bound is what joining them with one exponent costs, and it is nearly all used.
#[test]
fn between_its_ends_the_film_is_within_a_percent_of_the_exact_entry() {
    let exact = Exact::new(24);
    let p = under();
    let water = p.coolant(Temperature::from_si(INLET), Face::XMax).unwrap();
    let mut worst: f64 = 0.0;
    for i in -60..=40 {
        let z = 10_f64.powf(f64::from(i) / 20.0);
        let s = Length::from_si(z / along(&p, 1.0));
        let want = -exact.left(z).ln() / z;
        let got = water.mean_convection(s) * 1e-3 / 0.598;
        worst = worst.max((got / want - 1.0).abs());
    }
    assert!((0.005..0.008).contains(&worst), "{worst}");
}

/// A plate at one temperature: the outlet does not know the grid, and is the exact one to what the
/// blend costs.
#[test]
fn the_outlet_is_the_same_on_any_grid_and_near_the_exact_one() {
    let p = under();
    let exact = Exact::new(12);
    let want = WALL - (WALL - INLET) * exact.left(along(&p, 0.05));
    // So conductive that the half cell behind the film is nothing.
    let mut plate = Substance::copper();
    plate.thermal.as_mut().unwrap().conductivity = ThermalConductivity::from_si(1e15);
    let mut first = None;
    for n in [1usize, 5, 20, 50] {
        for towards in [Face::XMax, Face::XMin, Face::YMax, Face::YMin] {
            let b = Solid3D::new(
                "plate",
                plate.clone(),
                (n, n, 1),
                Length::from_si(0.05 / n as f64),
                Temperature::from_si(WALL),
            )
            .losing_to_coolant(
                Face::ZMin,
                p.coolant(Temperature::from_si(INLET), towards).unwrap(),
            );
            let got = b.outlet_temperature(Face::ZMin).unwrap().to_si();
            let same = *first.get_or_insert(got);
            assert!((got - same).abs() < 1e-10, "{n} {towards:?}: {got} {same}");
            // The film is 0.8% out at most, and here the coolant takes 11% of the way.
            assert!(
                ((got - INLET) / (want - INLET) - 1.0).abs() < 0.008,
                "{got} against {want}"
            );
        }
    }
}

/// What each cell loses in a step, from a wall at one temperature, is what the exact solution takes
/// there: strongest at the inlet, on a whole face and on a patch of one, either way along.
///
/// The outlet cannot see this. A film with the right mean in the wrong order has the same outlet.
#[test]
fn the_first_cells_are_cooled_hardest() {
    let p = under();
    let exact = Exact::new(24);
    let n = 10;
    let dx = 0.05 / n as f64;
    let watts = p.mass_flow_kg_per_s * 4182.0 * (WALL - INLET);
    let mut plate = Substance::copper();
    plate.thermal.as_mut().unwrap().conductivity = ThermalConductivity::from_si(1e5);
    // Cells of the block past the patch, on the low side and on the high one.
    for (before, after) in [(0usize, 0usize), (3, 1)] {
        for towards in [Face::XMax, Face::XMin] {
            let water: Coolant = p.coolant(Temperature::from_si(INLET), towards).unwrap();
            let b = Solid3D::new(
                "plate",
                plate.clone(),
                (before + n + after, n, 1),
                Length::from_si(dx),
                Temperature::from_si(WALL),
            )
            .joined(|axis, _, _, _| (axis == Axis::X).then_some(0.0));
            let mut b = if before + after == 0 {
                b.losing_to_coolant(Face::ZMin, water)
            } else {
                b.losing_to_coolant_within(Face::ZMin, [before, 0, before + n, n], water)
            };
            let dt = Time::from_si(1e-5);
            b.step(Time::ZERO, dt, &mut Exchange::new()).unwrap();
            let c = &plate.thermal.as_ref().unwrap().specific_heat;
            let joules_per_k = c.to_si() * plate.density.to_si() * dx * dx * dx;
            for i in 0..n {
                let at = before + if towards == Face::XMax { i } else { n - 1 - i };
                let lost = (WALL - b.temperature_at(at, 4, 0).to_si()) * joules_per_k / dt.to_si();
                let went = exact.left(along(&p, i as f64 * dx).max(1e-12))
                    - exact.left(along(&p, (i + 1) as f64 * dx));
                // From the inlet itself the sum of twenty-four terms is short, and what is lost up
                // to there is exactly one.
                let went = if i == 0 {
                    1.0 - exact.left(along(&p, dx))
                } else {
                    went
                };
                let want = watts * went / n as f64;
                assert!(
                    (lost / want - 1.0).abs() < 0.01,
                    "{before} {towards:?} {i}: {lost} W against {want} W"
                );
            }
        }
    }
}

/// With no entrance there is one coefficient at every distance, the inlet's included; with no film
/// there is none; and a surface held at the coolant's temperature is held there from end to end,
/// so an entrance changes nothing.
#[test]
fn an_entrance_of_nothing_and_a_film_without_end() {
    let mut water = under()
        .coolant(Temperature::from_si(INLET), Face::XMax)
        .unwrap();
    assert_eq!(water.mean_convection(Length::ZERO), f64::INFINITY);
    let entrance = water.entrance;
    let far = water.convection_w_per_m2_k;
    water.entrance = Length::ZERO;
    for mm in [0.0, 1e-6, 50.0] {
        assert_eq!(water.mean_convection(Length::mm(mm)), far);
    }
    let outlet = |h: f64, entrance: Length| {
        let mut plate = Substance::copper();
        plate.thermal.as_mut().unwrap().conductivity = ThermalConductivity::from_si(20.0);
        Solid3D::new(
            "plate",
            plate,
            (10, 1, 1),
            Length::mm(5.0),
            Temperature::from_si(WALL),
        )
        .losing_to_coolant(
            Face::ZMin,
            Coolant {
                convection_w_per_m2_k: h,
                entrance,
                ..water
            },
        )
        .outlet_temperature(Face::ZMin)
        .unwrap()
        .to_si()
    };
    let held = outlet(f64::INFINITY, entrance);
    assert_eq!(held, outlet(f64::INFINITY, Length::ZERO));
    // The half cells alone: 2k/dx over the wetted area.
    let g = 2.0 * 20.0 / 0.005 * water.area.to_si();
    let want = WALL - (WALL - INLET) * (-g / water.capacity_rate_w_per_k()).exp();
    assert!((held - want).abs() < 1e-10, "{held} against {want}");
    assert_eq!(outlet(0.0, entrance), INLET);
}

/// Coolant past a hole has still come that far: the cells after one are cooled as they would be
/// with the hole filled, but by a stream that has not warmed over it.
#[test]
fn a_hole_does_not_start_the_entrance_again() {
    let p = under();
    let flat = |hole: bool| {
        let mut plate = Substance::copper();
        plate.thermal.as_mut().unwrap().conductivity = ThermalConductivity::from_si(1e15);
        let mut b = Solid3D::new(
            "plate",
            plate,
            (10, 1, 1),
            Length::mm(5.0),
            Temperature::from_si(WALL),
        );
        if hole {
            b = b.empty(|i, _, _| (3..6).contains(&i));
        }
        let mut water = p.coolant(Temperature::from_si(INLET), Face::XMax).unwrap();
        // The area is what is there to wet, so a cell has the same with the hole and without.
        water.area = Area::from_si(2.5e-5 * if hole { 7.0 } else { 10.0 });
        b.losing_to_coolant(Face::ZMin, water)
            .outlet_temperature(Face::ZMin)
            .unwrap()
            .to_si()
    };
    let water = p.coolant(Temperature::from_si(INLET), Face::XMax).unwrap();
    let to = |cells: usize| {
        cells as f64 * water.mean_convection(Length::mm(5.0 * cells as f64)) * 2.5e-5
    };
    let rate = water.capacity_rate_w_per_k();
    let leaves = |g: f64| WALL - (WALL - INLET) * (-g / rate).exp();
    assert!((flat(false) - leaves(to(10))).abs() < 1e-10);
    assert!((flat(true) - leaves(to(3) + to(10) - to(6))).abs() < 1e-10);
}

/// The pressure, against the momentum equation on a grid that has the side walls in it: what plates
/// say is under it by what the walls hold back, 6.7% at ten gaps and 1.3% at fifty.
#[test]
fn the_pressure_is_the_momentum_equations_less_the_side_walls() {
    // −∇²u = 1 on a gap by a width, zero on all four sides, by sweeps on the quarter that symmetry
    // leaves. The five-point sum is second order; both grids and what they tend to.
    let mean_speed = |across: f64, n: usize| {
        let h = 0.5 / n as f64;
        let m = (across / 2.0 / h).round() as usize;
        let mut u = vec![0.0_f64; (n + 1) * (m + 1)];
        let at = |i: usize, j: usize| i + (n + 1) * j;
        let relax = 2.0 / (1.0 + (std::f64::consts::PI * h).sin());
        for _ in 0..(40 * n) {
            for j in 1..=m {
                for i in 1..=n {
                    let right = u[at(if i == n { n - 1 } else { i + 1 }, j)];
                    let up = u[at(i, if j == m { m - 1 } else { j + 1 })];
                    let want = 0.25 * (u[at(i - 1, j)] + right + u[at(i, j - 1)] + up + h * h);
                    let c = at(i, j);
                    u[c] += relax * (want - u[c]);
                }
            }
        }
        let mut sum = 0.0;
        for j in 1..=m {
            for i in 1..=n {
                let half = |on: bool| if on { 0.5 } else { 1.0 };
                sum += u[at(i, j)] * half(i == n) * half(j == m);
            }
        }
        sum / (n * m) as f64
    };
    for (across, short) in [(10.0, 0.067), (50.0, 0.0128)] {
        let (coarse, fine) = (mean_speed(across, 8), mean_speed(across, 16));
        let exact = fine + (fine - coarse) / 3.0;
        let mut p = under();
        p.width = Length::mm(across);
        p.mass_flow_kg_per_s *= across / 50.0;
        // u = G b²/μ times that, so the pressure over a length is μuL/(b²·that).
        let want = 1e-3 * p.speed().to_si() * 0.05 / (1e-6 * exact);
        let got = p.pressure_drop().unwrap().to_si();
        assert!((got - 200.0).abs() < 1e-9, "{got}");
        assert!(
            (want / got - 1.0 - short).abs() < 0.001,
            "{across}: {want} against {got}"
        );
        // And the power is that pressure moving a litre a minute's share of one.
        let power = p.pumping_power().unwrap().to_si();
        assert!((power / (200.0 * across / 50.0 / 60_000.0) - 1.0).abs() < 1e-12);
    }
}

/// What no passage can be is refused, saying which number it was, by everything that would use it.
#[test]
fn a_passage_nothing_can_be_is_refused_by_name() {
    type Spoil = fn(&mut Passage);
    let cases: [(&str, Spoil); 13] = [
        ("gap, m", |p| p.gap = Length::ZERO),
        ("gap, m", |p| p.gap = Length::from_si(f64::NAN)),
        ("width, m", |p| p.width = Length::mm(-50.0)),
        ("width, m", |p| p.width = Length::from_si(f64::INFINITY)),
        ("length, m", |p| p.length = Length::ZERO),
        ("mass flow", |p| p.mass_flow_kg_per_s = 0.0),
        ("viscosity", |p| {
            p.viscosity = DynamicViscosity::from_si(0.0)
        }),
        ("density", |p| p.fluid.density = 0.0 * p.fluid.density),
        ("conductivity", |p| {
            p.fluid.thermal.as_mut().unwrap().conductivity = ThermalConductivity::from_si(0.0);
        }),
        ("specific heat", |p| {
            let t = p.fluid.thermal.as_mut().unwrap();
            t.specific_heat = 0.0 * t.specific_heat;
        }),
        ("no thermal properties", |p| p.fluid.thermal = None),
        ("side walls", |p| p.width = Length::mm(9.9)),
        ("Reynolds number", |p| p.mass_flow_kg_per_s *= 3.46),
    ];
    for (what, spoil) in cases {
        let mut p = under();
        spoil(&mut p);
        let coolant = p.coolant(Temperature::from_si(INLET), Face::XMax);
        for why in [
            coolant.map(|_| ()).unwrap_err(),
            p.pressure_drop().map(|_| ()).unwrap_err(),
            p.pumping_power().map(|_| ()).unwrap_err(),
        ] {
            assert!(why.contains(what), "{what}: {why}");
        }
    }
    // Just inside both of the last two: ten gaps, and a Reynolds number of 2295.
    let mut p = under();
    p.width = Length::mm(10.0);
    p.mass_flow_kg_per_s *= 3.45 / 5.0;
    assert!((2290.0..2300.0).contains(&p.reynolds()), "{}", p.reynolds());
    assert!(p.pressure_drop().is_ok());
}
