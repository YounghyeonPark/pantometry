//! A block of a J2 metal, held and loaded past yield, against the closed forms of the states a
//! test machine drives: a bar pulled by its grip and by a dead load, a column that cannot spread,
//! and each one unloaded.
//!
//! Each of those is a **uniform** state, which a trilinear element reproduces exactly, so every
//! Gauss point of every element is the material point `a_point_that_yields.rs` checked, and what
//! is left to measure is the structural solve: that the initial-stress iteration finds the state,
//! that the reaction is its stress times the area, that unloading is elastic, and that a body that
//! never reaches yield is the body it was before any of this existed.
//!
//! Every expected number is derived in the comment above it from `E`, `ν`, `σy` and `H` alone.

use pantometry_core::Domain;
use pantometry_elastic::{Block, Elastic, Face, Formulation, Yield};
use pantometry_units::{Density, Length, Pressure};

const E: f64 = 200e9;
const NU: f64 = 0.3;
const SY: f64 = 250e6;
const H: f64 = 2e9;
const CELL: f64 = 1e-3;
const TOL: f64 = 1e-10;

fn steel() -> Elastic {
    Elastic::new(Pressure::from_si(E), NU, Density::from_si(7850.0)).expect("a material")
}

fn metal(hardening: f64) -> Yield {
    Yield::new(Pressure::from_si(SY), Pressure::from_si(hardening)).expect("a yield")
}

fn mu() -> f64 {
    E / (2.0 * (1.0 + NU))
}

fn bulk() -> f64 {
    E / (3.0 * (1.0 - 2.0 * NU))
}

/// A bar of `counts` elements on rollers at its three low faces, so it is free to stretch and
/// narrow and nothing else.
fn bar(counts: (usize, usize, usize), hardening: f64) -> Block {
    let mut b = Block::new("bar", counts, Length::from_si(CELL), steel());
    assert!(b.set_yield(steel(), metal(hardening)));
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    b
}

/// `|got − want| ≤ tol · scale`, with a message naming it.
fn close(label: &str, got: f64, want: f64, scale: f64, tol: f64) {
    let off = (got - want).abs();
    assert!(
        off <= tol * scale,
        "{label}: {got:.15e} against {want:.15e}, off {:.3e} of {scale:.3e}",
        off
    );
}

/// Every element's stress, and every Gauss point's plastic state, against one uniform state.
fn uniform(b: &Block, label: &str, stress: [f64; 6], alpha: f64, plastic_x: f64, tol: f64) {
    let (ex, ey, ez) = b.elements();
    let mut worst = (0.0f64, 0.0f64);
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                let s = b.stress_at(i, j, k).expect("an element");
                let got = [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy].map(|p| p.to_si());
                for (c, (g, w)) in got.iter().zip(&stress).enumerate() {
                    worst.0 = worst.0.max((g - w).abs() / SY);
                    close(&format!("{label} σ[{c}] at ({i},{j},{k})"), *g, *w, SY, tol);
                }
                for (p, point) in b
                    .plastic_at(i, j, k)
                    .expect("an element")
                    .iter()
                    .enumerate()
                {
                    worst.1 = worst
                        .1
                        .max((point.equivalent - alpha).abs() / alpha.max(1e-3));
                    close(
                        &format!("{label} ᾱ at ({i},{j},{k}) point {p}"),
                        point.equivalent,
                        alpha,
                        alpha.max(1e-3),
                        tol,
                    );
                    close(
                        &format!("{label} εp_xx at ({i},{j},{k}) point {p}"),
                        point.strain[0],
                        plastic_x,
                        alpha.max(1e-3),
                        tol,
                    );
                }
            }
        }
    }
    println!(
        "  {label}: worst stress {:.2e} of σy, worst ᾱ {:.2e}",
        worst.0, worst.1
    );
}

/// **A bar pulled by its grip follows the tensile curve, and the load cell reads it.**
///
/// Uniaxial stress along `x`, the sides free. For a strain `ε` past the first yield `σy/E`, the
/// strain is elastic plus plastic and the stress is on the hardened surface:
///
/// ```text
///   ε = σ/E + εp,  σ = σy + H·εp   ⇒   εp = (Eε − σy)/(E + H),  σ = σy + H·εp
/// ```
///
/// and the grip carries `σ` times the cross-section. The elastic energy left in the bar is
/// `σ²/2E` per unit volume and the plastic work `σy·εp + H·εp²/2`, both read from the solve's own
/// books, not from the curve.
#[test]
fn a_bar_pulled_by_its_grip_follows_the_tensile_curve() {
    let counts = (3, 2, 2);
    let mut b = bar(counts, H);
    let length = counts.0 as f64 * CELL;
    let area = (counts.1 * counts.2) as f64 * CELL * CELL;
    let volume = area * length;
    let first = SY / E;
    for strain in [0.5 * first, 1.5 * first, 3.0 * first, 6.0 * first] {
        b.displace(Face::XHigh, Length::from_si(strain * length));
        assert!(
            b.solve(TOL),
            "solved at {strain:.3e}: residual {:.3e}",
            b.residual()
        );
        let (plastic, stress) = if strain <= first {
            (0.0, E * strain)
        } else {
            let p = (E * strain - SY) / (E + H);
            (p, SY + H * p)
        };
        println!(
            "  ε = {strain:.3e}: {} passes, residual {:.2e}",
            b.iterations(),
            b.residual()
        );
        let label = format!("ε = {strain:.3e}");
        uniform(
            &b,
            &label,
            [stress, 0.0, 0.0, 0.0, 0.0, 0.0],
            plastic,
            plastic,
            1e-9,
        );
        close(
            &format!("{label} grip"),
            b.normal_reaction(Face::XHigh).to_si(),
            stress * area,
            SY * area,
            1e-9,
        );
        close(
            &format!("{label} narrowing"),
            b.mean_strain(1),
            -NU * stress / E - 0.5 * plastic,
            first,
            1e-9,
        );
        close(
            &format!("{label} elastic energy"),
            b.strain_energy().to_si(),
            stress * stress / (2.0 * E) * volume,
            SY * first * volume,
            1e-9,
        );
        close(
            &format!("{label} plastic work"),
            b.plastic_work().to_si(),
            (SY * plastic + 0.5 * H * plastic * plastic) * volume,
            SY * first * volume,
            1e-9,
        );
    }
}

/// **A dead load past yield stretches the bar to the curve, and taking it off leaves the plastic
/// strain and no stress.**
///
/// Under a traction `σ > σy` the strain is `σ/E + (σ − σy)/H`. Released, the bar goes back
/// elastically by `σ/E` and keeps `εp = (σ − σy)/H` — a uniaxial state unloads to zero stress
/// everywhere, so the elastic energy is gone and the plastic work is not.
#[test]
fn a_dead_load_stretches_to_the_curve_and_leaves_the_plastic_strain_when_released() {
    let counts = (2, 1, 1);
    // `E/100`, so each pass takes `E/(E + H)` = 0.990 of the error away and the last correction
    // is a hundredth of what is left: a solve that stopped on the correction would be `1e-8` out
    // where this asks for `1e-9`. That is what the rate in the stopping test is for.
    let hardening = H;
    let mut b = bar(counts, hardening);
    let sigma = 1.4 * SY;
    let plastic = (sigma - SY) / hardening;
    b.pull(Face::XHigh, Pressure::from_si(sigma));
    assert!(
        b.solve(TOL),
        "loaded: residual {:.3e}, {} passes",
        b.residual(),
        b.iterations()
    );
    println!(
        "  loaded: {} passes, residual {:.2e}",
        b.iterations(),
        b.residual()
    );
    close(
        "loaded strain",
        b.mean_strain(0),
        sigma / E + plastic,
        plastic,
        1e-9,
    );
    uniform(
        &b,
        "loaded",
        [sigma, 0.0, 0.0, 0.0, 0.0, 0.0],
        plastic,
        plastic,
        1e-9,
    );

    b.unload();
    assert!(b.solve(TOL), "released: residual {:.3e}", b.residual());
    println!(
        "  released: {} passes, residual {:.2e}",
        b.iterations(),
        b.residual()
    );
    assert_eq!(b.iterations(), 1, "an elastic unloading is one solve");
    close("released strain", b.mean_strain(0), plastic, plastic, 1e-9);
    uniform(&b, "released", [0.0; 6], plastic, plastic, 1e-9);
}

/// **A bar held at both ends and heated yields in compression.** The stress-free strain enters the
/// return, not only the load.
///
/// Rollers at both ends, the sides free, a stress-free strain `e` everywhere: the bar wants to
/// grow by `e` and may not, so `0 = σ/E + e + εp` along it. Past `Ee = σy` it flows in
/// compression, the hardened surface giving
///
/// ```text
///   ᾱ = (Ee − σy)/(E + H),   σ = −(σy + H·ᾱ),   εp_xx = −ᾱ
/// ```
///
/// and across it the free strain, the Poisson part of `σ`, and half of `ᾱ`. The elastic energy
/// is `σ²/2E` per unit volume, as for any uniaxial stress, and the plastic work the tensile bar's.
#[test]
fn a_bar_held_at_both_ends_and_heated_yields_in_compression() {
    let counts = (2, 1, 2);
    let mut b = bar(counts, H);
    b.roller(Face::XHigh);
    let volume = (counts.0 * counts.1 * counts.2) as f64 * CELL.powi(3);
    let area = (counts.1 * counts.2) as f64 * CELL * CELL;
    let free = 3.0 * SY / E;
    b.stress_free_strain(|_, _, _| free);
    assert!(b.solve(TOL), "residual {:.3e}", b.residual());
    println!("  {} passes", b.iterations());
    let alpha = (E * free - SY) / (E + H);
    let sigma = -(SY + H * alpha);
    // The solve is converged against the forces in play, and here the largest is the free
    // strain's load, `(3λ + 2μ)·e` = 7.5·σy a unit area, of which the stress is what is left: its
    // error is read against that. Measured 1.07e-9 of σy, 1.4e-10 of the load.
    let tol = 1e-9 * E * free / (1.0 - 2.0 * NU) / SY;
    uniform(
        &b,
        "heated",
        [sigma, 0.0, 0.0, 0.0, 0.0, 0.0],
        alpha,
        -alpha,
        tol,
    );
    close(
        "across",
        b.mean_strain(1),
        free - NU * sigma / E + 0.5 * alpha,
        free,
        1e-9,
    );
    close(
        "the end's reaction",
        b.normal_reaction(Face::XHigh).to_si(),
        sigma * area,
        SY * area,
        tol,
    );
    close(
        "elastic energy",
        b.strain_energy().to_si(),
        sigma * sigma / (2.0 * E) * volume,
        SY * SY / E * volume,
        tol,
    );
    close(
        "plastic work",
        b.plastic_work().to_si(),
        (SY * alpha + 0.5 * H * alpha * alpha) * volume,
        SY * SY / E * volume,
        tol,
    );
}

/// **A block sheared past yield caps its shear at `(σy + H·ᾱ)/√3`.** The one uniform state whose
/// plastic strain is all shear, so the shear rows of the plastic load and of the stress are what
/// carry it.
///
/// Simple shear `u = γ·y` along `x`, prescribed on the whole surface with one node inside free to
/// find it. The trial von Mises stress is `√3·μγ`, so
///
/// ```text
///   ᾱ = (√3·μγ − σy)/(3μ + H),   τ = (σy + H·ᾱ)/√3,   γp = √3·ᾱ
/// ```
#[test]
fn a_block_sheared_past_yield_caps_its_shear() {
    let mut b = Block::new("sheared", (2, 2, 2), Length::from_si(CELL), steel());
    assert!(b.set_yield(steel(), metal(H)));
    let mu = mu();
    let gamma = 4.0 * SY / (3f64.sqrt() * mu);
    b.prescribe_boundary(|p| {
        pantometry_units::LengthVec::from_si(glam::DVec3::new(gamma * p.to_si().y, 0.0, 0.0))
    });
    // The node inside starts at zero, off the answer, so the solve has to find it.
    assert!(b.solve(TOL), "residual {:.3e}", b.residual());
    println!("  {} passes", b.iterations());
    let alpha = (3f64.sqrt() * mu * gamma - SY) / (3.0 * mu + H);
    let tau = (SY + H * alpha) / 3f64.sqrt();
    uniform(
        &b,
        "sheared",
        [0.0, 0.0, 0.0, 0.0, 0.0, tau],
        alpha,
        0.0,
        1e-9,
    );
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..2 {
                for p in b.plastic_at(i, j, k).expect("an element") {
                    close("γp_xy", p.strain[5], 3f64.sqrt() * alpha, alpha, 1e-9);
                }
            }
        }
    }
}

/// **A grip on the low face pulls outward too.** [`Block::displace`] is outward-positive on either
/// end, so the mirror of the grip test gives the same stretch and the same stress.
#[test]
fn a_low_grip_pulls_outward_too() {
    let counts = (2, 1, 1);
    let length = counts.0 as f64 * CELL;
    let mut b = Block::new("bar", counts, Length::from_si(CELL), steel());
    assert!(b.set_yield(steel(), metal(H)));
    b.roller(Face::XHigh);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    let strain = 3.0 * SY / E;
    b.displace(Face::XLow, Length::from_si(strain * length));
    assert!(b.solve(TOL));
    close("stretch", b.mean_strain(0), strain, strain, 1e-12);
    let plastic = (E * strain - SY) / (E + H);
    uniform(
        &b,
        "low grip",
        [SY + H * plastic, 0.0, 0.0, 0.0, 0.0, 0.0],
        plastic,
        plastic,
        1e-9,
    );
}

/// **A block sheared by a load past yield flows to `γ = τ/μ + √3·ᾱ`.** The plastic shear's load
/// on a free surface is what carries it.
///
/// With the whole surface prescribed, a uniform plastic strain's load cancels at every node inside,
/// so the test above cannot see how large it is. Here only the bottom is held — clamped, which
/// simple shear `u = γ·y` along `x` leaves at rest — and the other faces carry the shear `τ`: along
/// `x` on the top, along `±y` on the two ends. Every free node on them balances a share of the
/// plastic load. Past `σy/√3` the hardened surface gives
///
/// ```text
///   ᾱ = (√3·τ − σy)/H,   γp = √3·ᾱ,   γ = τ/μ + γp
/// ```
#[test]
fn a_block_sheared_by_a_load_past_yield_flows_to_the_curve() {
    let counts = (2, 2, 2);
    let mut b = Block::new("sheared", counts, Length::from_si(CELL), steel());
    // A hardening of `E/10` keeps this to a few hundred passes; the slow end is the dead-load bar's.
    let hardening = 20e9;
    assert!(b.set_yield(steel(), metal(hardening)));
    b.clamp(Face::YLow);
    let tau = 1.2 * SY / 3f64.sqrt();
    b.traction(Face::YHigh, glam::DVec3::new(tau, 0.0, 0.0));
    b.traction(Face::XHigh, glam::DVec3::new(0.0, tau, 0.0));
    b.traction(Face::XLow, glam::DVec3::new(0.0, -tau, 0.0));
    assert!(
        b.solve(TOL),
        "residual {:.3e}, {} passes",
        b.residual(),
        b.iterations()
    );
    println!("  {} passes", b.iterations());
    let alpha = (3f64.sqrt() * tau - SY) / hardening;
    let gamma = tau / mu() + 3f64.sqrt() * alpha;
    uniform(
        &b,
        "sheared by a load",
        [0.0, 0.0, 0.0, 0.0, 0.0, tau],
        alpha,
        0.0,
        1e-9,
    );
    let top = b.displacement_at(1, counts.1, 1).to_si();
    close(
        "the top's slide",
        top.x,
        gamma * counts.1 as f64 * CELL,
        gamma * CELL,
        1e-9,
    );
}

/// **The work the grip did is the energy the bar keeps plus the work its flow dissipated**, the
/// grip's work integrated from its own load cell rather than read from the books.
///
/// The grip moves to first yield, on in four steps to five times that, and back to where its load
/// is zero. Along each step the load is linear in the grip's travel — `E` before yield, the tangent
/// `EH/(E + H)` past it, `E` again unloading — so the trapezoid `Σ ½(R_k + R_{k−1})·Δd` is the
/// exact integral, provided first yield and the turn are step ends, which they are. At the end
/// the bar holds no stress, so it keeps no energy, and the work is all plastic:
///
/// ```text
///   W = V·(σy·εp + H·εp²/2),   εp = (5·Eε_y − σy)/(E + H)
/// ```
///
/// And the ledger closes: what the body holds, what it dissipated and what it was given sum to
/// nothing at every step.
#[test]
fn the_grips_work_is_the_energy_kept_and_the_work_dissipated() {
    let counts = (3, 1, 2);
    let mut b = bar(counts, H);
    let length = counts.0 as f64 * CELL;
    let volume = (counts.0 * counts.1 * counts.2) as f64 * CELL.powi(3);
    let first = SY / E;
    let plastic = (5.0 * E * first - SY) / (E + H);
    let top = SY + H * plastic;
    let back = 5.0 * first - top / E;
    let mut path: Vec<f64> = vec![1.0, 2.0, 3.0, 4.0, 5.0]
        .into_iter()
        .map(|k| k * first)
        .collect();
    path.push(0.5 * (5.0 * first + back));
    path.push(back);
    let (mut d0, mut r0, mut work) = (0.0, 0.0, 0.0);
    let scale = SY * first * volume;
    for strain in path {
        let d = strain * length;
        b.displace(Face::XHigh, Length::from_si(d));
        assert!(b.solve(TOL), "at {strain:.3e}");
        let r = b.normal_reaction(Face::XHigh).to_si();
        work += 0.5 * (r + r0) * (d - d0);
        (d0, r0) = (d, r);
        let label = format!("ε = {strain:.4e}");
        close(
            &format!("{label}: work in against the grip's"),
            b.work_in().to_si(),
            work,
            scale,
            1e-9,
        );
        let ledger: f64 = b.ledger().quantities().map(|(_, v)| v).sum();
        close(&format!("{label}: the ledger"), ledger, 0.0, scale, 1e-12);
    }
    println!(
        "  work in {:.6e} J, the grip's {work:.6e} J, kept {:.3e} J",
        b.work_in().to_si(),
        b.strain_energy().to_si()
    );
    close(
        "released: kept",
        b.strain_energy().to_si(),
        0.0,
        scale,
        1e-9,
    );
    let want = (SY * plastic + 0.5 * H * plastic * plastic) * volume;
    close(
        "released: dissipated",
        b.plastic_work().to_si(),
        want,
        scale,
        1e-9,
    );
    close("released: the grip's work", work, want, scale, 1e-9);
}

/// **An element made of something else forgets what it flowed.** A bar that has yielded and is
/// then filled with a material that has no yield strength reports no plastic strain anywhere.
#[test]
fn an_element_made_of_something_else_forgets_what_it_flowed() {
    let mut b = bar((2, 1, 1), H);
    b.displace(Face::XHigh, Length::from_si(2.0 * 3.0 * SY / E * CELL));
    assert!(b.solve(TOL));
    assert!(b.peak_plastic_strain().0 > 0.0, "it flowed");
    assert_eq!(b.fill(Elastic::aluminium_6061(), |_, _, _| true), 2);
    assert_eq!(b.peak_plastic_strain(), (0.0, [0, 0, 0]));
    assert_eq!(b.plastic_at(1, 0, 0), Some(Default::default()));
}

/// **A column that cannot spread yields at `2μ·ε = σy`, and its mean stress never notices.**
///
/// Rollers on all four sides and one end, the other end pushed: the strain is `ε` along `x` and
/// nothing across. The trial deviator along the bar is `⅔·2μ(ε − εp)`, so the surface is reached at
/// `2με = σy` and past it
///
/// ```text
///   ᾱ = (2με − σy)/(3μ + H),   q = σy + H·ᾱ,   εp_xx = ᾱ
///   σxx = Kε + ⅔q,   σyy = σzz = Kε − ⅓q
/// ```
#[test]
fn a_column_that_cannot_spread_holds_its_mean_stress_and_caps_its_deviator() {
    let counts = (2, 2, 1);
    let mut b = bar(counts, H);
    b.roller(Face::YHigh);
    b.roller(Face::ZHigh);
    let length = counts.0 as f64 * CELL;
    let (mu, bulk) = (mu(), bulk());
    let first = SY / (2.0 * mu);
    for strain in [0.5 * first, 2.0 * first, 5.0 * first] {
        b.displace(Face::XHigh, Length::from_si(strain * length));
        assert!(
            b.solve(TOL),
            "solved at {strain:.3e}: residual {:.3e}",
            b.residual()
        );
        println!("  ε = {strain:.3e}: {} passes", b.iterations());
        let alpha = ((2.0 * mu * strain - SY) / (3.0 * mu + H)).max(0.0);
        let q = if alpha > 0.0 {
            SY + H * alpha
        } else {
            2.0 * mu * strain
        };
        let mean = bulk * strain;
        uniform(
            &b,
            &format!("column ε = {strain:.3e}"),
            [
                mean + 2.0 * q / 3.0,
                mean - q / 3.0,
                mean - q / 3.0,
                0.0,
                0.0,
                0.0,
            ],
            alpha,
            alpha,
            1e-9,
        );
    }
}

/// **Only the material that can flow flows.** Two confined layers in series under a dead load:
/// steel given a yield strength, aluminium given none, on the block's default formulation while the
/// steel takes the mean dilatation.
///
/// Every element carries `σxx = σ`, which is equilibrium along a series, and no strain across.
/// The aluminium is elastic at `ε_a = σ/M_a`, `M = K + 4μ/3` the confined modulus. The steel is past
/// its confined yield `M_s·σy/2μ` and on the column's curve above, which solved for the strain is
///
/// ```text
///   ε_s = (σ − 2μσy/(3μ + H)) / (K + 4μH/(3(3μ + H)))
/// ```
///
/// so the bar's mean strain is the two averaged by length, and the aluminium's points read zero.
#[test]
fn only_the_material_that_can_flow_flows() {
    let counts = (4, 1, 1);
    let mut b = Block::new("pair", counts, Length::from_si(CELL), steel());
    let aluminium = Elastic::aluminium_6061();
    assert_eq!(b.fill(aluminium, |i, _, _| i >= 2), 2);
    assert!(b.set_yield(steel(), metal(H)));
    assert_eq!(b.formulation(), Formulation::Full);
    for face in [Face::XLow, Face::YLow, Face::YHigh, Face::ZLow, Face::ZHigh] {
        b.roller(face);
    }
    let (mu, bulk) = (mu(), bulk());
    let confined_yield = (bulk + 4.0 * mu / 3.0) * SY / (2.0 * mu);
    let sigma = 600e6;
    assert!(sigma > 1.3 * confined_yield, "the steel is past its yield");
    b.pull(Face::XHigh, Pressure::from_si(sigma));
    assert!(b.solve(TOL), "residual {:.3e}", b.residual());
    println!("  {} passes", b.iterations());

    let (ea, na) = (aluminium.youngs_modulus.to_si(), aluminium.poisson_ratio);
    let (la, ma) = (
        ea * na / ((1.0 + na) * (1.0 - 2.0 * na)),
        ea / (2.0 * (1.0 + na)),
    );
    let strain_a = sigma / (la + 2.0 * ma);
    let strain_s =
        (sigma - 2.0 * mu * SY / (3.0 * mu + H)) / (bulk + 4.0 * mu * H / (3.0 * (3.0 * mu + H)));
    let alpha = (2.0 * mu * strain_s - SY) / (3.0 * mu + H);
    close(
        "mean strain",
        b.mean_strain(0),
        0.5 * (strain_s + strain_a),
        strain_s,
        1e-9,
    );
    let q = SY + H * alpha;
    let mean = bulk * strain_s;
    for i in 0..2 {
        let s = b.stress_at(i, 0, 0).expect("steel");
        close(&format!("steel {i} σxx"), s.xx.to_si(), sigma, SY, 1e-9);
        close(
            &format!("steel {i} σxx from the curve"),
            mean + 2.0 * q / 3.0,
            sigma,
            SY,
            1e-12,
        );
        close(
            &format!("steel {i} σyy"),
            s.yy.to_si(),
            mean - q / 3.0,
            SY,
            1e-9,
        );
        for p in b.plastic_at(i, 0, 0).expect("steel") {
            close(&format!("steel {i} ᾱ"), p.equivalent, alpha, alpha, 1e-9);
        }
    }
    for i in 2..4 {
        let s = b.stress_at(i, 0, 0).expect("aluminium");
        close(&format!("aluminium {i} σxx"), s.xx.to_si(), sigma, SY, 1e-9);
        close(
            &format!("aluminium {i} σyy"),
            s.yy.to_si(),
            la * strain_a,
            SY,
            1e-9,
        );
        for p in b.plastic_at(i, 0, 0).expect("aluminium") {
            assert_eq!(p, Default::default(), "aluminium {i} cannot flow");
        }
    }
}

/// **A body whose yield strength is never reached is the mean-dilatation body, bit for bit.**
///
/// Not a uniform state: a block clamped at one end, pulled sideways and pressed at the other, with
/// a stress-free strain that varies along it, so every component of the solve has something to
/// carry. A strength of `1e15` Pa is never reached, and the body must then be the same arithmetic
/// as one built with [`Formulation::MeanDilatation`] and no yield at all: the same displacements,
/// stresses, energy, reaction and residual, in every bit, in one solve.
///
/// Twice: as [`Block::set_yield`] leaves it, and set to [`Formulation::MeanDilatation`] and back
/// to [`Formulation::Full`] after, which rebuilds every stiffness — an entry that can flow keeps
/// the mean dilatation whatever the block's own formulation says. Each alone hides the other's
/// defect: the rebuild repairs a `set_yield` that built the wrong stiffness.
#[test]
fn a_yield_never_reached_is_the_mean_dilatation_body_bit_for_bit() {
    // 0: no yield, the mean dilatation chosen. 1: a yield never reached. 2: and the rebuild.
    let build = |how: u8| {
        let mut b = Block::new("cantilever", (4, 2, 3), Length::from_si(CELL), steel());
        if how == 0 {
            b.set_formulation(Formulation::MeanDilatation);
        } else {
            let never = Yield::new(Pressure::from_si(1e15), Pressure::from_si(H)).expect("a yield");
            assert!(b.set_yield(steel(), never));
            if how == 2 {
                b.set_formulation(Formulation::MeanDilatation);
                b.set_formulation(Formulation::Full);
            }
        }
        b.clamp(Face::XLow);
        b.traction(Face::XHigh, glam::DVec3::new(-3e7, 1e7, 2e6));
        b.stress_free_strain(|i, j, k| 1e-4 * (i as f64 - 0.5 * j as f64 + 0.25 * k as f64));
        assert!(b.solve(TOL), "solved");
        b
    };
    let plain = build(0);
    for how in [1, 2] {
        same_bits(&plain, &build(how));
    }
    // And the stress it did carry was real: this is not a body that nothing happened to.
    assert!(plain.peak_von_mises().0.to_si() > 1e7);
}

fn same_bits(plain: &Block, never: &Block) {
    assert_eq!(never.iterations(), 1, "nothing flowed, so one solve");
    assert_eq!(never.peak_plastic_strain().0, 0.0);
    assert_eq!(never.plastic_work().to_si(), 0.0);
    assert_eq!(
        plain.residual().to_bits(),
        never.residual().to_bits(),
        "residual"
    );
    let (nx, ny, nz) = plain.node_counts();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let (a, b) = (
                    plain.displacement_at(i, j, k),
                    never.displacement_at(i, j, k),
                );
                assert_eq!(a.to_si(), b.to_si(), "displacement at ({i},{j},{k})");
            }
        }
    }
    let (ex, ey, ez) = plain.elements();
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                assert_eq!(
                    plain.stress_at(i, j, k),
                    never.stress_at(i, j, k),
                    "({i},{j},{k})"
                );
            }
        }
    }
    assert_eq!(plain.strain_energy(), never.strain_energy(), "energy");
    for face in [Face::XLow, Face::XHigh] {
        assert_eq!(plain.reaction(face), never.reaction(face), "{face:?}");
    }
}

/// **A dead load past a perfectly plastic bar's limit has no answer, and the solve says so** —
/// running out of passes, and leaving the body's history where it was.
///
/// At `H = 0` a bar carries `σy` and no more; a traction of `1.1·σy` asks for an equilibrium that
/// does not exist, and every pass stretches it further.
#[test]
fn a_dead_load_past_the_limit_of_a_perfect_plastic_bar_is_refused() {
    let mut b = bar((1, 1, 1), 0.0);
    b.pull(Face::XHigh, Pressure::from_si(1.1 * SY));
    assert!(!b.solve(TOL), "solved a load with no equilibrium");
    println!("  {} passes, residual {:.2e}", b.iterations(), b.residual());
    assert!(!b.converged());
    assert_eq!(
        b.peak_plastic_strain().0,
        0.0,
        "the refused solve's flow was kept"
    );
    assert_eq!(b.plastic_work().to_si(), 0.0);
}

/// **A step taken back leaves the plastic state it found.** Checkpoint past yield, go further and
/// restore, and the body is the one that never went: the same plastic state and work, and the same
/// load solved again gives the same bits as a twin that was never taken further.
///
/// The twin solves the same stretch twice rather than once, because so does the restored body: an
/// accepted solve is within the tolerance of equilibrium, not at it, so solving it again moves it
/// by that much and the second solve is not the first.
#[test]
fn a_restored_step_leaves_the_plastic_state_it_found() {
    let counts = (2, 1, 1);
    let length = counts.0 as f64 * CELL;
    let first = SY / E;
    let stretch = |b: &mut Block, by: f64| {
        b.displace(Face::XHigh, Length::from_si(by * first * length));
        assert!(b.solve(TOL), "stretched by {by}");
    };
    let mut b = bar(counts, H);
    let mut twin = bar(counts, H);
    stretch(&mut b, 2.0);
    stretch(&mut twin, 2.0);
    let kept = (b.plastic_at(0, 0, 0), b.plastic_work());
    b.checkpoint();
    stretch(&mut b, 5.0);
    assert_ne!(
        b.plastic_at(0, 0, 0),
        kept.0,
        "the second stretch flowed further"
    );
    b.restore();
    assert_eq!(b.plastic_at(0, 0, 0), kept.0, "plastic state");
    assert_eq!(b.plastic_work(), kept.1, "plastic work");
    stretch(&mut b, 2.0);
    stretch(&mut twin, 2.0);
    println!("  solved again: {} passes", b.iterations());
    for (i, j, k) in [(0, 0, 0), (1, 0, 0)] {
        assert_eq!(
            b.plastic_at(i, j, k),
            twin.plastic_at(i, j, k),
            "({i},{j},{k})"
        );
    }
    assert_eq!(b.plastic_work(), twin.plastic_work());
    assert_eq!(b.strain_energy(), twin.strain_energy());
    assert_eq!(b.displacement_at(1, 1, 1), twin.displacement_at(1, 1, 1));
}

/// **A yield strength given after a checkpoint survives the restore**, because it is a property of
/// the body and not of its state — and the body restored to before it had any history still
/// flows from nothing.
#[test]
fn a_yield_given_after_a_checkpoint_survives_the_restore() {
    let counts = (2, 1, 1);
    let mut b = Block::new("bar", counts, Length::from_si(CELL), steel());
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    b.checkpoint();
    assert!(b.set_yield(steel(), metal(H)));
    b.restore();
    assert_eq!(b.yield_of(steel()), Some(metal(H)));
    let strain = 3.0 * SY / E;
    b.displace(
        Face::XHigh,
        Length::from_si(strain * counts.0 as f64 * CELL),
    );
    assert!(b.solve(TOL));
    let plastic = (E * strain - SY) / (E + H);
    uniform(
        &b,
        "restored",
        [SY + H * plastic, 0.0, 0.0, 0.0, 0.0, 0.0],
        plastic,
        plastic,
        1e-9,
    );
}

/// **A yield strength is given to a material the block is made of, or refused.**
#[test]
fn a_yield_is_given_to_a_material_the_block_has_or_refused() {
    let mut b = Block::new("b", (1, 1, 1), Length::from_si(CELL), steel());
    let other = Elastic::aluminium_6061();
    assert!(
        !b.set_yield(other, metal(H)),
        "a material it is not made of"
    );
    assert_eq!(b.yield_of(other), None);
    assert_eq!(b.yield_of(steel()), None);
    assert!(b.diagnostics().len() == 1);
    assert!(b.set_yield(steel(), metal(H)));
    assert_eq!(b.yield_of(steel()), Some(metal(H)));
    // A body that can flow says how it went, and declares the pass count a diagnostic.
    let labels: Vec<String> = b.readings().into_iter().map(|r| r.label).collect();
    for want in [
        "peak plastic strain",
        "plastic work",
        "plastic iterations",
        "work in",
    ] {
        assert!(labels.iter().any(|l| l == want), "{want} in {labels:?}");
    }
    assert_eq!(b.diagnostics(), &["residual", "plastic iterations"]);
}
