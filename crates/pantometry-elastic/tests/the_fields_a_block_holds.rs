//! The fields [`Block::field`] hands over, against the closed forms of states a trilinear element
//! holds exactly: a bar pulled elastically, the same bar pulled past yield by its grip, and one
//! creeping under a dead load.
//!
//! Each state is uniform, so every element carries the same stress and every node sits where a
//! linear displacement puts it, and a field that read the wrong component, the wrong element or the
//! wrong Gauss points' state would be off by a stress, a Poisson ratio or a strain, not by a
//! rounding. The last test is the wiring a uniform state cannot see: which element a position
//! reads, in a body whose elements all differ.
//!
//! Every expected number is derived in the comment above it from `E`, `ν`, `σy`, `H` and `A'`.

use pantometry_core::{Lattice, ScalarField};
use pantometry_elastic::{Axis, Block, Creep, Elastic, Face, Observable, Yield};
use pantometry_units::{Density, Length, LengthVec, Pressure, Temperature, Time};

const E: f64 = 200e9;
const NU: f64 = 0.3;
const SY: f64 = 250e6;
const H: f64 = 2e9;
const CELL: f64 = 1e-3;
const TOL: f64 = 1e-12;
/// The traction the elastic and the creeping bars are pulled by.
const LOAD: f64 = 100e6;

fn steel() -> Elastic {
    Elastic::new(Pressure::from_si(E), NU, Density::from_si(7850.0)).expect("a material")
}

/// A bar of `counts` elements on rollers at its three low faces, so it is free to stretch and
/// narrow and nothing else.
fn bar(counts: (usize, usize, usize)) -> Block {
    let mut b = Block::new("bar", counts, Length::from_si(CELL), steel());
    b.roller(Face::XLow);
    b.roller(Face::YLow);
    b.roller(Face::ZLow);
    b
}

fn at(x: f64, y: f64, z: f64) -> LengthVec {
    LengthVec::m(x, y, z)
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

/// Every element centre of `b`, and the position of it.
fn centres(b: &Block) -> Vec<([usize; 3], LengthVec)> {
    let (ex, ey, ez) = b.elements();
    let mut out = Vec::new();
    for k in 0..ez {
        for j in 0..ey {
            for i in 0..ex {
                let c = |n: usize| (n as f64 + 0.5) * CELL;
                out.push(([i, j, k], at(c(i), c(j), c(k))));
            }
        }
    }
    out
}

/// An element field of `b` read at every element centre and at a point inside each element's far
/// corner, against `want`.
fn every_element(b: &Block, what: Observable, want: f64, scale: f64, tol: f64) {
    let field = b.field(what);
    for (e, centre) in centres(b) {
        let corner = centre.to_si() + 0.49 * CELL;
        for p in [centre, LengthVec::from_si(corner)] {
            close(
                &format!("{} in {e:?} at {:?}", what.label(), p.to_si()),
                field.at(p, Time::ZERO),
                want,
                scale,
                tol,
            );
        }
    }
}

/// **A bar pulled elastically moves as `σx/E` along its length and narrows as `−νσy/E` across.**
///
/// Uniaxial stress `σ` along `x`, rollers on the three low faces: the displacement is linear,
///
/// ```text
///   u_x = σx/E,   u_y = −νσy/E,   u_z = −νσz/E,
/// ```
///
/// which a trilinear element holds exactly, so each component is right at a node **and between
/// them**. Every element carries `σ` along `x` and nothing else, whose von Mises stress is `σ`.
/// Nothing here can flow or creep, so both strains are zero everywhere.
#[test]
fn a_pulled_bar_moves_and_carries_what_the_closed_form_says() {
    let counts = (4, 2, 3);
    let mut b = bar(counts);
    b.pull(Face::XHigh, Pressure::from_si(LOAD));
    assert!(b.solve(TOL), "residual {:.3e}", b.residual());

    let strain = LOAD / E;
    let length = counts.0 as f64 * CELL;
    let scale = strain * length;
    // Off the nodes on purpose, as well as on them: a trilinear field that holds a linear one holds
    // it everywhere, and a sampler that only read nodes would pass at the nodes alone.
    let points = [
        [0.0, 0.0, 0.0],
        [length, 2.0 * CELL, 3.0 * CELL],
        [1.3 * CELL, 0.7 * CELL, 2.2 * CELL],
        [3.9 * CELL, 1.5 * CELL, 0.1 * CELL],
    ];
    for p in points {
        let want = [strain * p[0], -NU * strain * p[1], -NU * strain * p[2]];
        for axis in Axis::ALL {
            let got = b
                .field(Observable::Displacement(axis))
                .at(at(p[0], p[1], p[2]), Time::ZERO);
            close(
                &format!("u[{}] at {p:?}", axis.index()),
                got,
                want[axis.index()],
                scale,
                1e-9,
            );
        }
    }
    every_element(&b, Observable::VonMises, LOAD, LOAD, 1e-9);
    every_element(&b, Observable::PlasticStrain, 0.0, 1.0, 0.0);
    every_element(&b, Observable::CreepStrain, 0.0, 1.0, 0.0);

    // What each field says it is, which a sampler reads to place its values and a legend to label
    // them.
    for axis in Axis::ALL {
        let f = b.field(Observable::Displacement(axis));
        assert_eq!((f.lattice(), f.unit()), (Lattice::Nodal, "m"));
    }
    let vm = b.field(Observable::VonMises);
    assert_eq!((vm.lattice(), vm.unit()), (Lattice::Centred, "Pa"));
    for what in [Observable::PlasticStrain, Observable::CreepStrain] {
        let f = b.field(what);
        assert_eq!((f.lattice(), f.unit()), (Lattice::Centred, ""));
    }
}

/// **A bar pulled past yield by its grip carries the hardened stress and the plastic strain the
/// tensile curve gives, in every element.**
///
/// For a strain `ε` past the first yield `σy/E`:
///
/// ```text
///   ε = σ/E + εp,  σ = σy + H·εp   ⇒   εp = (Eε − σy)/(E + H)
/// ```
///
/// uniaxial, so the von Mises stress is `σ` and the equivalent plastic strain is `εp`.
#[test]
fn a_bar_pulled_past_yield_shows_its_flow_in_every_element() {
    let counts = (3, 2, 2);
    let mut b = bar(counts);
    assert!(b.set_yield(
        steel(),
        Yield::new(Pressure::from_si(SY), Pressure::from_si(H)).expect("a yield")
    ));
    let strain = 3.0 * SY / E;
    b.displace(
        Face::XHigh,
        Length::from_si(strain * counts.0 as f64 * CELL),
    );
    assert!(b.solve(1e-10), "residual {:.3e}", b.residual());
    let plastic = (E * strain - SY) / (E + H);
    let stress = SY + H * plastic;
    every_element(&b, Observable::VonMises, stress, SY, 1e-9);
    every_element(&b, Observable::PlasticStrain, plastic, plastic, 1e-9);
    every_element(&b, Observable::CreepStrain, 0.0, 1.0, 0.0);
}

/// **A bar creeping under a dead load shows the creep strain `A'σⁿΔt` in every element.**
///
/// A traction held on a bar free to narrow is statically determinate: the stress is `σ` whatever
/// the bar has crept, so the creep rate `A'σⁿ` is constant and a backward-Euler step of it is
/// exact. At `n = 1`, after one step, the equivalent creep strain is `A'σΔt`, uniaxial, and the von
/// Mises stress is still `σ`.
#[test]
fn a_bar_creeping_under_a_dead_load_shows_its_creep_in_every_element() {
    const Q: f64 = 50e3;
    const T0: f64 = 350.0;
    const R: f64 = 8.314_462_618_153_24;
    // A creep strain of a twentieth of the elastic one in the step taken.
    let dt = 1.0;
    let a_prime = 0.05 / E / dt;
    let creep = Creep::new(a_prime * (Q / (R * T0)).exp(), 1.0, Q).expect("a creep law");
    let mut b = bar((3, 2, 2));
    assert!(b.set_creep(steel(), creep));
    assert!(b.set_temperature(|_, _, _| Temperature::kelvin(T0)));
    b.pull(Face::XHigh, Pressure::from_si(LOAD));
    assert!(
        b.advance(Time::from_si(dt), 1e-10),
        "residual {:.3e}",
        b.residual()
    );
    let crept = a_prime * LOAD * dt;
    every_element(&b, Observable::CreepStrain, crept, crept, 1e-9);
    every_element(&b, Observable::VonMises, LOAD, LOAD, 1e-9);
    every_element(&b, Observable::PlasticStrain, 0.0, 1.0, 0.0);
}

/// **A position reads the element it is in, the nearest one outside the block, and nothing at a
/// position that is not a number.**
///
/// A uniform state cannot see which element a position reads, so here every element is different:
/// a cantilever clamped at `x = 0` and loaded on its far end bends, and no two elements of it carry
/// the same stress. The value at each element's centre must be that element's own
/// [`Block::stress_at`] — the definition, read through the field — and a position past a face
/// reads the element on that face.
#[test]
fn a_position_reads_its_own_element() {
    let counts = (4, 3, 2);
    let mut b = Block::new("cantilever", counts, Length::from_si(CELL), steel());
    b.clamp(Face::XLow);
    b.traction(Face::XHigh, glam::DVec3::new(0.0, 20e6, 5e6));
    assert!(b.solve(TOL), "residual {:.3e}", b.residual());
    let vm = b.field(Observable::VonMises);
    let own = |[i, j, k]: [usize; 3]| {
        b.stress_at(i, j, k)
            .expect("an element")
            .von_mises()
            .to_si()
    };
    let mut seen = Vec::new();
    for (e, centre) in centres(&b) {
        let got = vm.at(centre, Time::ZERO);
        assert_eq!(got.to_bits(), own(e).to_bits(), "element {e:?}");
        seen.push(got.to_bits());
    }
    // Every element different, or this test could not tell one from another.
    seen.sort_unstable();
    seen.dedup();
    assert_eq!(seen.len(), counts.0 * counts.1 * counts.2, "elements alike");

    // Past each face, the element on it.
    let size = [counts.0, counts.1, counts.2].map(|n| n as f64 * CELL);
    let outside = [
        ([-1.0, 0.5 * CELL, 0.5 * CELL], [0, 0, 0]),
        (
            [size[0] + 1.0, 0.5 * CELL, 0.5 * CELL],
            [counts.0 - 1, 0, 0],
        ),
        ([0.5 * CELL, -1.0, 1.5 * CELL], [0, 0, 1]),
        (
            [0.5 * CELL, size[1] + 1.0, 0.5 * CELL],
            [0, counts.1 - 1, 0],
        ),
        ([2.5 * CELL, 1.5 * CELL, -1.0], [2, 1, 0]),
        ([2.5 * CELL, 1.5 * CELL, size[2]], [2, 1, counts.2 - 1]),
    ];
    for (p, e) in outside {
        let got = vm.at(at(p[0], p[1], p[2]), Time::ZERO);
        assert_eq!(got.to_bits(), own(e).to_bits(), "{p:?} should read {e:?}");
    }

    for what in Observable::ALL {
        let got = b
            .field(what)
            .at(at(f64::NAN, 0.5 * CELL, 0.5 * CELL), Time::ZERO);
        assert!(got.is_nan(), "{}: {got} at a NaN position", what.label());
    }
}
