//! A stream of coolant along a face, against what is known of one exactly.
//!
//! [`Solid3D::losing_to_coolant`] cools a face with something that comes in cold and leaves warm.
//! There are closed forms for that, and each here is blind to a different mistake:
//!
//! ```text
//!   a wall at one temperature   T_out = T_w − (T_w − T_in) e^(−ΣG/ṁc)      on any grid, exactly
//!   blocks that do not touch    T_n = T_in + ΣP_upstream/ṁc + P_n/(ṁc(1 − e^(−G/ṁc)))
//!   a plate that conducts       a line and two exponentials, their rates a quadratic's roots
//!   any balance at all          T_out = T_in + P/ṁc
//! ```
//!
//! The first cannot see where along the wall the heat left, the second cannot see conduction, and
//! the last cannot see the film. The third sees all of them, and is a rate rather than an equality,
//! because a wall that varies is not one temperature over a cell.

use pantometry_core::{
    units::{Area, Energy, Length, Temperature, ThermalConductivity, Time},
    Domain, Exchange, Schedule, Simulation, Substance,
};
use pantometry_thermal::{Axis, Coolant, Environment, Face, Solid3D, HEAT};

const INLET: f64 = 290.0;

/// A black solid of conductivity `k`: a face with a coolant must not radiate, so what it would send
/// is made as large as it can be.
fn solid(k: f64) -> Substance {
    let mut s = Substance::aluminium_6061();
    let t = s.thermal.as_mut().unwrap();
    t.conductivity = ThermalConductivity::from_si(k);
    t.emissivity = 1.0;
    s
}

fn water(towards: Face, rate: f64, h: f64, area: f64) -> Coolant {
    Coolant {
        inlet: Temperature::from_si(INLET),
        towards,
        mass_flow_kg_per_s: rate / 4182.0,
        specific_heat_j_per_kg_k: 4182.0,
        convection_w_per_m2_k: h,
        entrance: Length::ZERO,
        area: Area::from_si(area),
    }
}

fn block(k: f64, counts: (usize, usize, usize), dx: f64, at: f64) -> Solid3D {
    Solid3D::new(
        "plate",
        solid(k),
        counts,
        Length::from_si(dx),
        Temperature::from_si(at),
    )
}

fn step(b: &mut Solid3D, share_of_limit: f64) -> f64 {
    let dt = Time::from_si(share_of_limit * b.max_stable_dt(Time::ZERO).to_si());
    b.step(Time::ZERO, dt, &mut Exchange::new()).unwrap();
    dt.to_si()
}

/// One wall temperature, on four grids and from every side a stream can run: the outlet is the
/// exponential, and what the block lost in a step is what warmed the coolant by that much.
#[test]
fn a_wall_at_one_temperature_is_an_exponential_on_any_grid() {
    let (h, area, rate, wall) = (900.0, 4e-4, 0.35, 350.0);
    let mut checked = 0;
    for n in [1usize, 2, 5, 16] {
        for face in Face::ALL {
            for towards in Face::ALL {
                if towards.axes() == face.axes() {
                    continue;
                }
                let dx = 0.02 / n as f64;
                let k = 5.0;
                for joint in [f64::INFINITY, 2500.0] {
                    let mut b = block(k, (n, n, n), dx, wall)
                        .mounted_on(face, joint)
                        .losing_to_coolant(face, water(towards, rate, h, area));
                    // Film, joint and half cell in series, over the whole face.
                    let g = area / (1.0 / h + 1.0 / joint + dx / (2.0 * k));
                    let out = wall - (wall - INLET) * (-g / rate).exp();
                    let got = b.outlet_temperature(face).unwrap().to_si();
                    assert!(
                        (got - out).abs() < 1e-11,
                        "{face:?} {towards:?} {n}: {got} {out}"
                    );

                    let dt = step(&mut b, 0.5);
                    let lost = b.lost_energy().to_si();
                    assert!(
                        (lost / (rate * (out - INLET) * dt) - 1.0).abs() < 1e-11,
                        "{face:?} {towards:?} {n}: {lost}"
                    );
                    checked += 1;
                }
            }
        }
    }
    assert_eq!(checked, 4 * 6 * 4 * 2);
}

/// Cells with a joint of nothing between them, each generating: the coolant is all that joins them,
/// so each is `T_in`, plus what everything upstream put into the coolant, plus its own drop.
///
/// Marched and solved, and in both directions of the flow.
#[test]
fn chips_that_do_not_touch_are_warmed_by_the_ones_upstream() {
    // A stream each chip barely warms the way of, and one that leaves each at its temperature.
    for rate in [0.2_f64, 0.01] {
        let (h, dx) = (2000.0, 0.01);
        let k = 50.0;
        let watts = [3.0, 0.0, 5.0, 1.0, 0.0, 2.0].map(|w| w * rate / 0.2);
        let g = dx * dx / (1.0 / h + dx / (2.0 * k));
        let takes = rate * (1.0 - (-g / rate).exp());
        for towards in [Face::XMax, Face::XMin] {
            let mut b = block(k, (watts.len(), 1, 1), dx, INLET)
                .joined(|axis, _, _, _| (axis == Axis::X).then_some(0.0))
                .losing_to_coolant(
                    Face::ZMin,
                    water(towards, rate, h, dx * dx * watts.len() as f64),
                );
            for (n, w) in watts.iter().enumerate() {
                b.set_dissipation(*w, |i, _, _| i == n);
            }
            let n = watts.len();
            let along = |p: usize| if towards == Face::XMax { p } else { n - 1 - p };
            let mut want = vec![0.0; n];
            let mut upstream = 0.0;
            for p in 0..n {
                let i = along(p);
                want[i] = INLET + upstream / rate + watts[i] / takes;
                upstream += watts[i];
            }
            let solved = b.steady_state().unwrap();
            for i in 0..n {
                assert!(
                    (solved[i] - want[i]).abs() < 1e-6,
                    "{rate} {towards:?} solved {i}: {} against {}",
                    solved[i],
                    want[i]
                );
            }
            for _ in 0..20_000 {
                step(&mut b, 0.5);
            }
            for (i, want) in want.iter().enumerate() {
                let got = b.temperature_at(i, 0, 0).to_si();
                assert!(
                    (got - want).abs() < 1e-9,
                    "{rate} {towards:?} marched {i}: {got} against {want}"
                );
            }
            let out = b.outlet_temperature(Face::ZMin).unwrap().to_si();
            assert!((out - INLET - upstream / rate).abs() < 1e-9);
        }
    }
}

/// A strip that conducts along the flow and generates evenly. With `a = kA`, `g` the film a metre
/// and `s` the watts a metre,
///
/// ```text
///   a T″ = g (T − T_f) − s        ṁc T_f′ = g (T − T_f)        T′(0) = T′(L) = 0
/// ```
///
/// whose answer is a line of slope `s/ṁc` and two exponentials at the roots of
/// `r² + (g/ṁc) r − g/a = 0`. **Second order in the cell.**
#[test]
fn a_strip_that_conducts_meets_its_closed_form_at_second_order() {
    let (a, g, s, rate, length) = (0.02_f64, 40.0_f64, 1e4_f64, 1.5_f64, 0.06_f64);
    let root = ((g / rate).powi(2) + 4.0 * g / a).sqrt();
    let (r1, r2) = (0.5 * (-g / rate + root), 0.5 * (-g / rate - root));
    let slope = s / rate;
    // slope + b r1 + c r2 = 0 and slope + b r1 e^(r1 L) + c r2 e^(r2 L) = 0.
    let (e1, e2) = ((r1 * length).exp(), (r2 * length).exp());
    let b = -slope * (1.0 - e2) / (r1 * (e1 - e2));
    let c = (-slope - b * r1) / r2;
    // T_f(0) = T_in, with T_f = T − (s + a T″)/g.
    let at_zero = b + c - (s + a * (b * r1 * r1 + c * r2 * r2)) / g;
    let level = INLET - at_zero;
    let exact = |x: f64| level + slope * x + b * (r1 * x).exp() + c * (r2 * x).exp();
    // The two ends insulated, and the coolant leaving with everything that was made.
    let coolant = |x: f64| {
        exact(x) - (s + a * (b * r1 * r1 * (r1 * x).exp() + c * r2 * r2 * (r2 * x).exp())) / g
    };
    assert!((coolant(0.0) - INLET).abs() < 1e-9);
    assert!((coolant(length) - INLET - s * length / rate).abs() < 1e-9);

    let mut errors = Vec::new();
    for n in [16usize, 32, 64, 128] {
        let dx = length / n as f64;
        // One cell across, so the section and the half cell move with the grid; the conductivity
        // and the film are chosen to leave `a` and `g` what they are.
        let k = a / (dx * dx);
        let whole = g * dx;
        let half = 2.0 * k * dx;
        let h = 1.0 / (dx * dx * (1.0 / whole - 1.0 / half));
        assert!(h > 0.0);
        let strip = block(k, (n, 1, 1), dx, INLET)
            .losing_to_coolant(Face::ZMin, water(Face::XMax, rate, h, dx * dx * n as f64))
            .dissipating(s * length, |_, _, _| true);
        let field = strip.steady_state().unwrap();
        let worst = field
            .iter()
            .enumerate()
            .map(|(i, t)| (t - exact((i as f64 + 0.5) * dx)).abs())
            .fold(0.0, f64::max);
        errors.push(worst);
    }
    println!("  errors, K: {errors:?}");
    // Four a halving once the cells are short beside the exponentials, and nearer it each time.
    let ratios: Vec<f64> = errors.windows(2).map(|e| e[0] / e[1]).collect();
    println!("  ratios: {ratios:?}");
    assert!(ratios.windows(2).all(|r| r[1] > r[0]), "{ratios:?}");
    assert!((3.9..4.0).contains(&ratios[2]), "{ratios:?}");
    // And the strip is not at one temperature, or the rate is of nothing.
    assert!(exact(length) - exact(0.0) > 1.0);
}

/// The steady solve and a march are one operator: a plate with a hot spot, two streams, a joint
/// under one of them, a hole through a face, and a room on a third side.
#[test]
fn the_steady_solve_is_where_a_march_arrives() {
    let dx = 0.002;
    let mut b = block(30.0, (10, 6, 3), dx, 300.0)
        .losing_to_coolant(Face::ZMin, water(Face::XMax, 0.05, 1500.0, 2.4e-4))
        .losing_to_coolant(Face::YMax, water(Face::XMin, 0.02, 800.0, 1.2e-4))
        .losing_from(
            Face::XMin,
            Environment {
                ambient: Temperature::from_si(330.0),
                convection_w_per_m2_k: 200.0,
                area: Area::from_si(7.2e-5),
            },
        )
        .mounted_on(Face::ZMin, 4000.0)
        .empty(|i, j, k| (4..6).contains(&i) && j == 2 && k == 0)
        .dissipating(6.0, |i, j, k| i > 6 && j < 3 && k == 2);
    let solved = b.steady_state().unwrap();
    let mut far = f64::INFINITY;
    for _ in 0..200 {
        for _ in 0..500 {
            step(&mut b, 0.9);
        }
        far = 0.0;
        for k in 0..3 {
            for j in 0..6 {
                for i in 0..10 {
                    let c = i + 10 * (j + 6 * k);
                    let t = b.temperature_at(i, j, k).to_si();
                    if t.is_finite() {
                        far = f64::max(far, (t - solved[c]).abs());
                    }
                }
            }
        }
        if far < 1e-6 {
            break;
        }
    }
    assert!(far < 2e-6, "{far:e}");

    // What the source made, less what went to the room, left in one of the two streams.
    let carried: f64 = [(Face::ZMin, 0.05), (Face::YMax, 0.02)]
        .iter()
        .map(|(f, rate)| rate * (b.outlet_temperature(*f).unwrap().to_si() - INLET))
        .sum();
    let mut brought = 0.0;
    for k in 0..3 {
        for j in 0..6 {
            let t = b.temperature_at(0, j, k).to_si();
            // Radiation between the surface and the room, solved here by bisection.
            let (mut lo, mut hi) = (200.0_f64, 500.0_f64);
            for _ in 0..200 {
                let s = 0.5 * (lo + hi);
                let film = 200.0 * (330.0 - s) + 5.670374419e-8 * (330.0_f64.powi(4) - s.powi(4));
                if film > 2.0 * 30.0 / dx * (s - t) {
                    lo = s;
                } else {
                    hi = s;
                }
            }
            brought += dx * dx * 60.0 / dx * (lo - t);
        }
    }
    assert!(brought.abs() > 0.05, "{brought}");
    assert!(
        (carried - 6.0 - brought).abs() < 1e-4,
        "{carried} W carried, {brought} W brought"
    );
}

/// A long stream that comes up to its wall, so that a plate's level is set by `ṁc` and not by its
/// film. The steady solve steps the level by what the raised coolant leaves of the film: 650 cells
/// of it settle in the 2000 sweeps it is allowed, and by the film alone they do not.
#[test]
fn a_stream_that_comes_up_to_its_wall_is_still_solved() {
    let n = 650;
    // Every cell takes the coolant all the way, so the film is 650 times what the plate sheds a
    // kelvin.
    let mut plate = block(400.0, (n, 1, 1), 0.001, INLET)
        .losing_to_coolant(
            Face::ZMin,
            water(Face::XMax, 0.01, f64::INFINITY, 1e-6 * n as f64),
        )
        .dissipating(1.0, |_, _, _| true);
    plate.settle().unwrap();
    let out = plate.outlet_temperature(Face::ZMin).unwrap().to_si();
    assert!((out - INLET - 100.0).abs() < 1e-4, "{out}");
    assert!(plate.temperature_at(n - 1, 0, 0) > plate.temperature_at(0, 0, 0));
}

/// A black plate under a coolant with no film loses nothing: it does not radiate through the water
/// either. So one that generates has no balance, and is told so rather than searched for one.
#[test]
fn a_stream_with_no_film_carries_nothing() {
    let mut b = block(200.0, (4, 1, 1), 0.001, 400.0)
        .losing_to_coolant(Face::ZMin, water(Face::XMax, 0.01, 0.0, 4e-6))
        .dissipating(1.0, |_, _, _| true);
    let why = b.steady_state().unwrap_err().to_string();
    assert!(why.contains("it warms without limit"), "{why}");
    step(&mut b, 0.5);
    assert_eq!(b.lost_energy(), Energy::ZERO);
    assert_eq!(b.outlet_temperature(Face::ZMin).unwrap().to_si(), INLET);
}

/// **At the limit it reports**, from a field as rough as a grid holds, no cell leaves the range of
/// what it exchanges with: the coolant is a mean of its inlet and what it has passed.
#[test]
fn nothing_leaves_its_range_at_the_limit() {
    let (n, dx) = (12, 0.001);
    let mut tightest = f64::INFINITY;
    for h in [50.0, 5e4, f64::INFINITY] {
        for rate in [1e-4, 0.05, 1e3] {
            // An insulator, so that the film is most of what the limit is made of.
            let mut b = block(0.2, (n, 2, 1), dx, INLET)
                .losing_to_coolant(Face::ZMin, water(Face::XMax, rate, h, 2.4e-5));
            for i in 0..n {
                for j in 0..2 {
                    b.set_temperature(
                        i,
                        j,
                        0,
                        Temperature::from_si(if (i + j) % 2 == 0 { INLET } else { 400.0 }),
                    );
                }
            }
            for _ in 0..50 {
                step(&mut b, 1.0);
                for i in 0..n {
                    for j in 0..2 {
                        let t = b.temperature_at(i, j, 0).to_si();
                        assert!(
                            (INLET - 1e-9..=400.0 + 1e-9).contains(&t),
                            "{h} {rate}: {t}"
                        );
                        tightest = tightest.min(t - INLET).min(400.0 - t);
                    }
                }
            }
        }
    }
    // And the range was approached, or the limit is far from what it says.
    assert!(tightest < 1.0, "{tightest}");
}

/// Coolant without limit is a room at its inlet: the same block, to what a finite flow leaves.
#[test]
fn a_flow_without_end_is_a_room_at_the_inlet() {
    let grey = |k: f64| {
        let mut s = solid(k);
        // The room radiates and the coolant does not, so the surface must not.
        s.thermal.as_mut().unwrap().emissivity = 0.0;
        s
    };
    let make = || {
        Solid3D::new(
            "plate",
            grey(40.0),
            (6, 4, 2),
            Length::mm(2.0),
            Temperature::from_si(360.0),
        )
    };
    let mut room = make().losing_from(
        Face::YMin,
        Environment {
            ambient: Temperature::from_si(INLET),
            convection_w_per_m2_k: 700.0,
            area: Area::from_si(4.8e-5),
        },
    );
    let dt = Time::from_si(0.5 * room.max_stable_dt(Time::ZERO).to_si());
    for _ in 0..200 {
        room.step(Time::ZERO, dt, &mut Exchange::new()).unwrap();
    }
    let off = |rate: f64| {
        let mut b = make().losing_to_coolant(Face::YMin, water(Face::ZMax, rate, 700.0, 4.8e-5));
        for _ in 0..200 {
            b.step(Time::ZERO, dt, &mut Exchange::new()).unwrap();
        }
        (b.temperature_at(3, 0, 1).to_si() - room.temperature_at(3, 0, 1).to_si()).abs()
    };
    // Warmer by an amount that goes as one over the flow.
    let (near, far) = (off(1e3), off(1e5));
    assert!(
        near > 1e-6 && (near / far - 100.0).abs() < 0.5,
        "{near:e} {far:e}"
    );
}

/// A patch and a hole. The flow is divided among the lines that have something to cool, the
/// coolant passes what it does not wet as it is, and nothing outside the patch loses anything.
#[test]
fn it_wets_the_patch_and_not_the_hole() {
    let (h, dx, rate, wall) = (500.0, 0.002, 0.03, 350.0);
    let k = 10.0;
    let mut b = block(k, (8, 6, 1), dx, wall)
        // Two of the box's four lines have a cell missing, and one has none left at all.
        .empty(|i, j, _| (i == 3 && (j == 1 || j == 2)) || j == 4)
        .losing_to_coolant_within(Face::ZMin, [2, 1, 7, 5], water(Face::XMin, rate, h, 5.2e-5));
    // 5 × 4 cells less 2 less 5: 13, so 4 mm² each, on three lines.
    let g = 4e-6 / (1.0 / h + dx / (2.0 * k));
    let line = rate / 3.0;
    let after = |cells: f64| wall - (wall - INLET) * (-g * cells / line).exp();
    let want = (after(4.0) + after(4.0) + after(5.0)) / 3.0;
    let got = b.outlet_temperature(Face::ZMin).unwrap().to_si();
    assert!((got - want).abs() < 1e-11, "{got} against {want}");
    assert_eq!(b.patch_on(Face::ZMin), Some([2, 1, 7, 5]));

    step(&mut b, 0.5);
    for (i, j) in [(0, 1), (7, 3), (5, 0), (2, 5)] {
        assert_eq!(b.temperature_at(i, j, 0).to_si(), wall, "({i}, {j})");
    }
    // Entering at the high end, the first cell cooled hardest.
    assert!(b.temperature_at(6, 3, 0).to_si() < b.temperature_at(2, 3, 0).to_si());
}

/// A cell that melts changes the half cell behind the film, by a mutator between steps and by a step
/// alike, and the share it takes the coolant has to follow. Two blocks that came to one state by
/// different ways read one outlet, to the bit.
#[test]
fn a_cell_that_melts_takes_the_share_its_liquid_does() {
    let ice = Substance::ice();
    let water_there = Substance::water().thermal.unwrap();
    let fusion = ice.fusion.unwrap().with_liquid(water_there);
    let ice = ice.with_fusion(fusion);
    let wet = |at: f64| {
        Solid3D::new(
            "ice",
            ice.clone(),
            (4, 1, 1),
            Length::mm(2.0),
            Temperature::from_si(at),
        )
        .losing_to_coolant(Face::ZMin, water(Face::XMax, 0.01, 5000.0, 1.6e-5))
    };
    let as_ice = wet(273.15 - 1e-9);
    let mut melted = wet(273.15 - 1e-9);
    for i in 0..4 {
        melted.set_melted_fraction(i, 0, 0, 1.0);
    }
    let built = wet(273.15 + 1e-9);
    let read = |b: &Solid3D| b.outlet_temperature(Face::ZMin).unwrap().to_si();
    // Ice conducts four times what water does, so the two are far apart.
    assert!(INLET - read(&as_ice) > 1.2 * (INLET - read(&melted)));
    assert!((read(&built) - read(&melted)).abs() < 1e-8);
    let limit = |b: &Solid3D| b.max_stable_dt(Time::ZERO).to_si();
    assert!((limit(&built) / limit(&melted) - 1.0).abs() < 1e-9);
}

/// Under the scheduler with heat off the bus, the books close, and a step taken back leaves the
/// block as it was.
#[test]
fn the_books_close_and_a_step_can_be_taken_back() {
    struct Lamp(f64);
    impl Domain for Lamp {
        fn name(&self) -> &str {
            "lamp"
        }
        fn step(
            &mut self,
            _t: Time,
            dt: Time,
            bus: &mut Exchange,
        ) -> Result<(), pantometry_core::Violation> {
            self.0 -= 20.0 * dt.to_si();
            bus.publish(HEAT, 20.0 * dt.to_si());
            Ok(())
        }
        fn ledger(&self) -> pantometry_core::Ledger {
            pantometry_core::Ledger::new().with(HEAT, self.0)
        }
    }
    let plate = block(100.0, (10, 4, 2), 0.002, 300.0)
        .losing_to_coolant(Face::ZMin, water(Face::XMax, 0.4, 3000.0, 3.2e-4));
    let mut taken_back = plate.clone();
    taken_back.checkpoint();
    step(&mut taken_back, 0.5);
    assert!(taken_back.lost_energy() > Energy::ZERO);
    taken_back.restore();
    assert_eq!(taken_back.lost_energy(), Energy::ZERO);
    assert_eq!(
        taken_back.outlet_temperature(Face::ZMin),
        plate.outlet_temperature(Face::ZMin)
    );

    let mut sim = Simulation::new(Schedule::Multirate)
        .conservation_tolerance(1e-10)
        .with(Lamp(0.0))
        .with(plate);
    for _ in 0..1000 {
        sim.advance(Time::ms(100.0)).unwrap();
    }
    let plate = sim.domain_as::<Solid3D>("plate").unwrap();
    // All of it leaving in the water: 20 W over 0.4 W/K.
    let out = plate.outlet_temperature(Face::ZMin).unwrap().to_si();
    assert!((out - INLET - 50.0).abs() < 1e-6, "{out}");
}

/// What no stream can be is refused by name, by the step and the steady solve alike, and nothing
/// moves. Each is set on the second face, so a check that stops at the first is seen.
#[test]
fn a_stream_nothing_can_be_is_refused_by_name() {
    let good = || water(Face::XMax, 0.1, 1000.0, 1e-4);
    type Spoil = fn(&mut Coolant);
    let cases: [(&str, Spoil); 14] = [
        ("mass flow", |c| c.mass_flow_kg_per_s = 0.0),
        ("mass flow", |c| c.mass_flow_kg_per_s = -1.0),
        ("mass flow", |c| c.mass_flow_kg_per_s = f64::NAN),
        ("mass flow", |c| c.mass_flow_kg_per_s = f64::INFINITY),
        ("specific heat", |c| c.specific_heat_j_per_kg_k = 0.0),
        ("specific heat", |c| c.specific_heat_j_per_kg_k = f64::NAN),
        ("times its specific heat", |c| {
            c.mass_flow_kg_per_s = 1e-200;
            c.specific_heat_j_per_kg_k = 1e-200;
        }),
        ("entrance", |c| c.entrance = Length::mm(-1.0)),
        ("entrance", |c| c.entrance = Length::from_si(f64::NAN)),
        ("cannot flow towards ZMax", |c| c.towards = Face::ZMax),
        ("cannot flow towards ZMin", |c| c.towards = Face::ZMin),
        ("convection", |c| c.convection_w_per_m2_k = -1.0),
        ("area", |c| c.area = Area::from_si(f64::NAN)),
        ("ambient", |c| c.inlet = Temperature::from_si(-1.0)),
    ];
    for (what, spoil) in cases {
        let mut bad = good();
        spoil(&mut bad);
        let mut b = block(100.0, (3, 3, 3), 0.002, 320.0)
            .losing_to_coolant(Face::XMin, water(Face::YMax, 0.1, 1000.0, 1e-4))
            .losing_to_coolant(Face::ZMax, bad);
        let by_step = b
            .step(Time::ZERO, Time::from_si(1e-6), &mut Exchange::new())
            .unwrap_err()
            .to_string();
        let by_solve = b.steady_state().unwrap_err().to_string();
        for why in [by_step, by_solve] {
            assert!(why.contains(what) && why.contains("ZMax"), "{what}: {why}");
        }
        assert_eq!(b.temperature_at(1, 1, 1).to_si(), 320.0);
    }
    // On a patch, whose bounds are not along such a stream: built without a panic, then refused.
    for towards in [Face::ZMax, Face::ZMin] {
        let bad = Coolant { towards, ..good() };
        let mut b = block(100.0, (3, 3, 3), 0.002, 320.0).losing_to_coolant_within(
            Face::ZMax,
            [1, 1, 2, 2],
            bad,
        );
        let why = b
            .step(Time::ZERO, Time::from_si(1e-6), &mut Exchange::new())
            .unwrap_err()
            .to_string();
        assert!(why.contains("cannot flow towards"), "{why}");
    }
    // And the one it is a spoiled copy of runs.
    let mut b = block(100.0, (3, 3, 3), 0.002, 320.0).losing_to_coolant(Face::ZMax, good());
    step(&mut b, 0.5);
}

/// The last thing said of a face is what cools it.
#[test]
fn a_room_replaces_a_coolant_and_a_coolant_a_room() {
    let room = Environment {
        ambient: Temperature::from_si(INLET),
        convection_w_per_m2_k: 100.0,
        area: Area::from_si(1e-4),
    };
    let stream = water(Face::XMax, 0.1, 100.0, 1e-4);
    let make = || block(100.0, (3, 3, 3), 0.002, 320.0);
    let b = make()
        .losing_to_coolant(Face::ZMin, stream)
        .losing_from(Face::ZMin, room);
    assert!(b.coolant_on(Face::ZMin).is_none() && b.outlet_temperature(Face::ZMin).is_none());
    let b = make()
        .losing_to_coolant(Face::ZMin, stream)
        .losing_from_within(Face::ZMin, [0, 0, 2, 2], room);
    assert!(b.coolant_on(Face::ZMin).is_none());
    let b = make()
        .losing_from_within(Face::ZMin, [0, 0, 2, 2], room)
        .losing_to_coolant(Face::ZMin, stream);
    assert_eq!(b.coolant_on(Face::ZMin), Some(&stream));
    assert_eq!(b.patch_on(Face::ZMin), None);
}

/// Water that freezes in one step is held to the coolant **reaching** it and not to the inlet: a
/// step at the limit lands on what the cell meets, which a warm block upstream has made 90 K where
/// the inlet is 20 K. Held to the inlet's, the row's own limit is the shorter and the cell is
/// carried past what it touches.
#[test]
fn a_cell_that_freezes_is_held_to_the_coolant_that_reaches_it() {
    let ice = Substance::ice();
    let liquid = Substance::water().thermal.unwrap();
    let fusion = ice.fusion.unwrap().with_liquid(liquid);
    // Upstream, something with so much capacity that its own limit is never the one.
    let mut heavy = solid(0.6);
    let t = heavy.thermal.as_mut().unwrap();
    t.specific_heat = 50.0 * t.specific_heat;
    let stream = Coolant {
        inlet: Temperature::from_si(20.0),
        // Film enough over the flow to take it a quarter of the way.
        ..water(Face::XMax, 1e-3, 80.0, 8e-6)
    };
    let mut b = Solid3D::new(
        "pair",
        ice.with_fusion(fusion),
        (2, 1, 1),
        Length::mm(2.0),
        Temperature::from_si(273.16),
    )
    .joined(|axis, _, _, _| (axis == Axis::X).then_some(0.0))
    .losing_to_coolant(Face::ZMin, stream);
    b.fill(heavy, |i, _, _| i == 0);
    b.set_temperature(0, 0, 0, Temperature::from_si(300.0));
    // One line, so what reaches the second cell is what the first leaves.
    let g = 4e-6 / (1.0 / 80.0 + 1e-3 / 0.6);
    let reaching = 300.0 - 280.0 * (-g / 1e-3_f64).exp();
    assert!((60.0..120.0).contains(&reaching), "{reaching}");
    step(&mut b, 1.0);
    let landed = b.temperature_at(1, 0, 0).to_si();
    assert!(
        (landed - reaching).abs() < 1e-6,
        "{landed} against {reaching}"
    );
}
