//! **The device's readings are taken over its solid cells**, as the CPU's are: a void holds a
//! placeholder, not a temperature.
//!
//! They were taken over every cell. A step both domains accepted — eight void cells in a corner,
//! under solid cells taken to 93.15 K by the bus — read a coldest of −280 °C on the device against
//! −180 °C on the CPU, and a mean of −180.46 °C against −180.00 °C: the device's voids sit at the
//! reference, or wherever the bus's share took them, since its spread adds to every cell.
//!
//! Skipped without an adapter, loudly, and only without one.

use pantometry_core::units::{Length, Temperature, Time};
use pantometry_core::{Domain, Exchange, Reading, Substance};
use pantometry_gpu::{GpuSolid, Unavailable, HEAT};
use pantometry_thermal::Solid3D;

const N: usize = 12;

fn corner(i: usize, j: usize, k: usize) -> bool {
    i < 2 && j < 2 && k < 2
}

fn block() -> Solid3D {
    Solid3D::new(
        "block",
        Substance::aluminium_6061(),
        (N, N, N),
        Length::from_si(1e-3),
        Temperature::celsius(20.0),
    )
}

fn on_the_device(cpu: Solid3D) -> Option<GpuSolid> {
    match GpuSolid::mirroring(cpu) {
        Ok(g) => Some(g),
        Err(why @ (Unavailable::NoAdapter | Unavailable::NoDevice(_))) => {
            println!("skipped: {why}");
            None
        }
        Err(why) => panic!("the device refused a block it can run: {why}"),
    }
}

/// The readings of both, label for label. Temperatures to 1e-9 K: every deviation here — 200, 100,
/// −50, −100, −200 and −300 K — is an integer `f32` holds exactly, so what is left is `f64`'s. The
/// device's reference is the CPU block's mean of its 1720 solid cells at 293.15 K, which comes to
/// 293.150000000009 K, 9e-12 high, and the CPU's own mean is a sum of 1720 kelvin that rounds
/// about as much: some 1e-11 K for a 12³ block, held here with room, and growing with the count
/// of cells. Joules to the bit, and a `NaN` as a `NaN`.
fn read_alike(what: &str, device: &[Reading], cpu: &[Reading]) {
    let labels = |r: &[Reading]| r.iter().map(|r| r.label.clone()).collect::<Vec<_>>();
    assert_eq!(labels(device), labels(cpu), "{what}: the same scalars");
    for (g, c) in device.iter().zip(cpu) {
        let alike = if c.value.is_nan() {
            g.value.is_nan()
        } else if c.unit == "C" {
            (g.value - c.value).abs() <= 1e-9
        } else {
            g.value.to_bits() == c.value.to_bits()
        };
        assert!(
            alike,
            "{what}: {} reads {} on the device and {} on the cpu",
            g.label, g.value, c.value
        );
    }
}

/// **A void under warmer solid cells is not the coldest cell**, before a step and after the bus
/// takes 300 K out of every solid cell.
#[test]
fn a_void_is_not_read_as_a_temperature_on_the_device() {
    let mut cpu = block().empty(corner);
    let Some(mut gpu) = on_the_device(cpu.clone()) else {
        return;
    };
    // Three arrangements of the solid cells, each read on both. Warmer than the voids, one warmer
    // still, so the peak, the mean and the coldest are three numbers and a coldest or a mean taken
    // over a void reads it; colder than the voids, one less cold, so a peak taken over a void reads
    // it; and all at 393.15 K, from which the bus then takes 300 K.
    let arrangements: [(&str, f64, f64); 3] = [
        ("solid cells at 393.15 K, one at 493.15 K", 393.15, 493.15),
        ("solid cells at 193.15 K, one at 243.15 K", 193.15, 243.15),
        ("solid cells at 393.15 K", 393.15, 393.15),
    ];
    for (what, all, one) in arrangements {
        for k in 0..N {
            for j in 0..N {
                for i in 0..N {
                    if !corner(i, j, k) {
                        cpu.set_temperature(i, j, k, Temperature::from_si(all));
                        gpu.set_temperature(i, j, k, Temperature::from_si(all));
                    }
                }
            }
        }
        cpu.set_temperature(N - 1, N - 1, N - 1, Temperature::from_si(one));
        gpu.set_temperature(N - 1, N - 1, N - 1, Temperature::from_si(one));
        read_alike(what, &gpu.readings(), &cpu.readings());
        let (mean, peak) = (
            gpu.mean_temperature().to_si(),
            gpu.peak_temperature().to_si(),
        );
        assert!(
            (mean - cpu.mean_temperature().to_si()).abs() <= 1e-9
                && (peak - cpu.peak_temperature().to_si()).abs() <= 1e-9,
            "{what}: the mean and the peak the device answers by name: {mean} K and {peak} K, the \
             cpu's {} K and {} K",
            cpu.mean_temperature().to_si(),
            cpu.peak_temperature().to_si()
        );
    }

    let capacity: f64 = cpu.cell_capacities().iter().sum();
    let dt = Time::from_si(cpu.max_stable_dt(Time::from_si(0.0)).to_si() * 0.5);
    for d in [&mut cpu as &mut dyn Domain, &mut gpu as &mut dyn Domain] {
        let mut bus = Exchange::new();
        bus.publish(HEAT, -300.0 * capacity);
        d.step(Time::from_si(0.0), dt, &mut bus)
            .expect("every solid cell left at 93.15 K");
    }
    read_alike("after 300 K out", &gpu.readings(), &cpu.readings());
    // And the void did fall with the rest on the device, below every solid cell and below absolute
    // zero, so the readings had something to skip. Read as the raw deviation from the block's
    // 293.15 K start, which is what the device holds there.
    let void = gpu.deviations()[0] as f64;
    assert!(
        void < -293.15,
        "the device's void sits {void} K from the start, so nothing here asked the readings to \
         skip it"
    );
}

/// **A block of nothing reads as the CPU's does**: a mean that is not a number, and the folds'
/// own starting points for the peak and the coldest.
#[test]
fn a_block_of_nothing_reads_as_the_cpus_does() {
    let cpu = block().empty(|_, _, _| true);
    let Some(gpu) = on_the_device(cpu.clone()) else {
        return;
    };
    read_alike("a block of nothing", &gpu.readings(), &cpu.readings());
}
