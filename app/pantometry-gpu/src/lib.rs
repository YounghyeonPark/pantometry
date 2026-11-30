//! An accelerator for pantometry's explicit stencils, with the CPU domain as the reference.
//!
//! # The one rule
//!
//! **`Solid3D` is the answer and this is a cache of it.** Where the two disagree, the CPU is
//! right. That is not modesty — it is the only arrangement under which the library's promises
//! survive a GPU at all, and it is what makes the comparison in `tests/` the point of the crate
//! rather than a nicety.
//!
//! # Why a GPU port is a different computation, not a faster one
//!
//! WGSL has no `f64`. Every number below is `f32`, against the domain's `f64`, so this is not the
//! same arithmetic run quicker — it is a lower-precision arithmetic. `tests/against_the_cpu.rs`
//! measures how far apart they land rather than asserting they agree, and the figure it reports
//! is the honest cost of the acceleration.
//!
//! That has a consequence worth stating plainly: `Simulation`'s conservation audit defaults to a
//! relative `1e-9`, and single precision cannot hold that. A scene using this needs
//! `conservation_tolerance_for(quantity::ENERGY, ..)` set to something `f32` can meet, and
//! choosing that number is choosing what the run is allowed to lose.
//!
//! # What is on the GPU and what is deliberately not
//!
//! The **stencil** is: each cell reads six neighbours and writes itself, in no particular order,
//! which is exactly the shape a GPU is for and exactly the shape that has no ordering problem.
//!
//! The **reductions are not.** A mean or a total summed with atomics depends on the order the
//! workgroups happened to finish, and floating-point addition is not associative — so the answer
//! would change between runs on one machine. [`GpuSolid::ledger`] reads the grid back and sums it
//! on the CPU in index order. That costs a transfer per audited step and buys back the thing the
//! whole workspace is built on.
//!
//! `Ensemble` solved the same problem on threads with fixed-size blocks, and the same discipline
//! would work here. It is not done yet because a readback is simpler and correct, and a faster
//! deterministic reduction is worth writing when somebody's grid is large enough to need it.
//!
//! # The buffer holds the **deviation**, and that is not a detail
//!
//! Cells carry `T − T₀`, not `T`. The first version stored absolute kelvin and diverged from the
//! reference by `1.4e-3` after two hundred steps — a thousand times what accumulation predicts —
//! and the cause was not accumulation at all.
//!
//! The update is `centre + F·(sum − 6·centre)`. On absolute temperatures near 293 K that sum is
//! about 1759, where `f32`'s resolution is `1.2e-4`. The difference being extracted from it is of
//! order `1e-3` K. **Subtracting two numbers that agree to five digits keeps less than one digit
//! of the answer**, every step, forever.
//!
//! On deviations the same numbers are near 1 K, where the resolution is `1.2e-7`, and the
//! subtraction keeps about four digits. The stencil is linear, so subtracting a constant commutes
//! with it exactly and the fix costs nothing — which is the useful part: single precision was not
//! the problem, spending it on an offset nobody needed was.

#![deny(missing_docs)]
#![forbid(unsafe_code)]

use pantometry_core::conserved::quantity;
use pantometry_core::units::{Length, Temperature, Time};
use pantometry_core::{Domain, Exchange, Ledger, Reading, Substance, Violation};
use pantometry_thermal::{Solid3D, STABLE_FOURIER_3D};

/// The heat channel, the same name the thermal crate publishes on.
pub const HEAT: &str = quantity::ENERGY;

/// A block of conducting material whose stencil runs on the GPU.
///
/// Mirrors `pantometry_thermal::Solid3D`: cubic cells, a seven-point stencil, insulated faces. What
/// differs is the arithmetic — `f32` here against `f64` there — and that difference is measured
/// rather than assumed.
pub struct GpuSolid {
    name: String,
    counts: (usize, usize, usize),
    dx: f64,
    alpha: f64,
    /// Heat capacity per cell, in J/K. **Per cell, not one number**: a block of two materials has
    /// two, and a void has none. `deposit` and `stored_heat` both divide by it.
    capacity: Vec<f64>,
    reference: f64,
    absorbed: f64,
    /// Joules the block generated for itself over the run, as the device made them. See
    /// [`Domain::ledger`](GpuSolid::ledger).
    supplied: f64,
    /// The watts the device makes in a second, `Σ Cᵢ·riseᵢ` over the rises it was given: the
    /// stated watts, each rounded to `f32` as the rise the kernel adds. Summed once, at
    /// construction, because the rises are uploaded once.
    made_watts: f64,
    /// Whether any cell's source is other than zero, which is when the CPU domain reports what it
    /// generated, and so when this does.
    generates: bool,
    /// The solid cells whose source is below zero: the cells a step can take below absolute zero
    /// when the bus does not take heat out. The CPU domain's list, by the CPU domain's rule.
    sinks: Vec<usize>,
    /// Whether a cell has been set or given heat since a step last asked the cells — at the start,
    /// and after [`set_temperature`](GpuSolid::set_temperature) or
    /// [`deposit`](GpuSolid::deposit). The CPU domain's flag, for the same refusal.
    unchecked: bool,
    gpu: Context,
    /// The last state read back, as **deviations** from `reference`. See the crate docs.
    /// The block this mirrors, kept for one thing: [`ScalarField::at`].
    ///
    /// Sampling a grid is trilinear interpolation, clamping at the faces, and — the part that is
    /// easy to get wrong — void handling, where "a sample belongs to the cell it is in, and if that
    /// cell is empty there is nothing there to sample" took a measurement to get right. A second
    /// copy of that here would be a second chance at it, so `Solid3D::sample_with` does it with
    /// this domain's values.
    cpu: Solid3D,
    /// The device's cells, read back. `RefCell` because the trait methods that need them are
    /// `&self` — see [`GpuSolid::sync`].
    mirror: std::cell::RefCell<Vec<f32>>,
    mirror_valid: std::cell::Cell<bool>,
    /// How many times the grid has been read back. See [`GpuSolid::readbacks`].
    readbacks: std::cell::Cell<usize>,
    /// Which cells are void, from the block itself — the CPU domain's own mask, which its readings
    /// skip, rather than a capacity of zero, which a solid cell of a substance with no thermal
    /// properties also has until a step refuses it.
    void: Vec<bool>,
    /// `mirror` as `f64` kelvin, for `sample_with`. Rebuilt on each sync rather than on each
    /// sample: a panel asks for one value per cell and would otherwise convert the grid per point.
    kelvin: std::cell::RefCell<Vec<f64>>,
}

/// The device, the pipeline and the two buffers the stencil ping-pongs between.
/// The part of a device context that does not depend on the block: the adapter, the queue, the
/// compiled shader and its layout.
///
/// **One per process, behind a `OnceLock`.** Every `GpuSolid::new` used to create its own
/// `wgpu::Instance`, request its own adapter and compile the shader again. Two costs, and the second
/// is the one that mattered: creating them **concurrently blocks**, so `cargo test --release` — the
/// command this crate's README gives — hung at the first row of the timing sweep while four other
/// tests held devices of their own. It ran in 32 s with `--test-threads=1` and not at all in ten
/// minutes without. Sharing is also simply right: the shader is identical every time.
struct Shared {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    /// What this actually ran on, from the adapter itself.
    ///
    /// A table of timings that does not name the device is prose nobody can check. `how_much_faster`
    /// prints it beside the numbers so the README's table has a machine attached to it.
    adapter: String,
    /// **One thread at a time on this device.** Every block in the process shares one, and two
    /// threads using it concurrently deadlock about one run in five.
    ///
    /// Narrowed by measurement and not by reasoning, in thirty-run blocks on
    /// `a_block_that_is_not_one_material`, which runs four tests and touches the device in three:
    ///
    /// | serialised | hangs of 30 |
    /// | --- | --- |
    /// | nothing | 7 |
    /// | the readback's submit, map and wait | 5 |
    /// | the readback and the teardown | 7 |
    /// | every `submit` | 4 |
    /// | every operation that touches the device | 0 |
    ///
    /// **No single call site is the culprit**, which is the finding. Four explanations were tried
    /// and each was refuted by the row above it. Device *creation* was never a candidate — that
    /// has always been behind a `OnceLock`. Printing the thread at each call moved the apparent
    /// location between runs, and adding enough of those prints stopped it happening at all:
    /// twenty-five clean rounds where seven hangs were expected, which is what a timing race looks
    /// like once you put I/O in it.
    ///
    /// So the lock is at the layer where the device is actually touched — [`Context`]'s own
    /// operations, which never call one another, so a plain `Mutex` cannot deadlock on itself.
    /// The cost is that GPU work does not overlap across threads. Nothing in this workspace does
    /// that today, and a wedged suite is a worse price.
    one_at_a_time: std::sync::Mutex<()>,
}

impl Shared {
    /// Take the device. A poisoned lock is not interesting here: a panicking caller has already
    /// failed, and the next thread is entitled to its turn rather than a second failure about the
    /// first.
    fn hold(&self) -> std::sync::MutexGuard<'_, ()> {
        self.one_at_a_time
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }
}

/// One block's buffers, on the process's shared device.
struct Context {
    shared: std::sync::Arc<Shared>,
    cells: [wgpu::Buffer; 2],
    /// The resolved operator, uploaded once: face conductances, mobility, and the per-cell source
    /// rise. They do not change unless the block is rebuilt, so they cost one transfer and not one
    /// a step.
    coefficients: [wgpu::Buffer; 5],
    uniforms: wgpu::Buffer,
    readback: wgpu::Buffer,
    /// One per direction of the ping-pong, built once.
    ///
    /// **This used to be built per step.** Nothing in it changes except which of the two cell
    /// buffers is read, so there are exactly two and they are known at construction. Six thousand
    /// bind groups over a sweep is waste; removing it did not move the timings measurably, and the
    /// claim here is only that the work was never needed.
    binds: [wgpu::BindGroup; 2],
    /// Which of `cells` currently holds the state.
    front: usize,
    count: usize,
}

/// What went wrong before there was anything to compute.
#[derive(Clone, Debug)]
pub enum Unavailable {
    /// The block asks for something the device kernel has no pass for, and the reasons.
    ///
    /// Not a fall back to the CPU: a device is what a scene *states*, and a run that silently
    /// changed where it ran is a run whose answer nobody asked for.
    Unsupported(String),
    /// No GPU this process can reach.
    NoAdapter,
    /// One was found and would not give a device.
    NoDevice(String),
    /// The substance has no diffusivity, so there is no stencil to run.
    NotConducting,
}

impl std::fmt::Display for Unavailable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Unavailable::Unsupported(why) => {
                write!(f, "this block cannot run on a device: {why}")
            }
            Unavailable::NoAdapter => write!(f, "no GPU adapter"),
            Unavailable::NoDevice(e) => write!(f, "no GPU device: {e}"),
            Unavailable::NotConducting => write!(f, "the substance has no diffusivity"),
        }
    }
}

impl std::error::Error for Unavailable {}

impl GpuSolid {
    /// A block of `counts` cubic cells of side `dx`, all starting at `initial`.
    ///
    /// Fails rather than falling back to the CPU. A silent fallback is the worst outcome here:
    /// a caller who asked for a GPU and got a slow CPU run with no message has no way to tell,
    /// and the measurement they are about to take is of the wrong thing.
    pub fn new(
        name: impl Into<String>,
        substance: Substance,
        counts: (usize, usize, usize),
        dx: Length,
        initial: Temperature,
    ) -> Result<GpuSolid, Unavailable> {
        GpuSolid::mirroring(Solid3D::new(name, substance, counts, dx, initial))
    }

    /// Run **this** block's operator on the device.
    ///
    /// The CPU domain resolves the stencil — face conductances, mobility, sources — and this
    /// uploads what it resolved. Everything difficult about a real block is already in those
    /// arrays: two materials meeting are a face conductance that is neither one's, a void is a
    /// conductance and a mobility of zero, a coating is a thin row with its own `k`. Reading the
    /// substances and rebuilding the operator here would be a second implementation of `resolve`,
    /// and the first defect it had would be a physics difference nobody could see.
    ///
    /// # What it refuses, and why refusing is right
    ///
    /// A film, a gap exchange or a phase change is not a stencil, and the device has no pass for
    /// one. Asking for the device with any of those present is an **error** — see
    /// [`Unsupported`](Unavailable::Unsupported) — rather than a quiet fall back to the CPU. A run
    /// that silently changed where it ran is a run whose answer nobody asked for, and the device is
    /// something a scene *states*, not something a heuristic picks.
    pub fn mirroring(cpu: Solid3D) -> Result<GpuSolid, Unavailable> {
        let why = cpu.unsupported_on_a_device();
        if !why.is_empty() {
            return Err(Unavailable::Unsupported(why.join("; ")));
        }
        let counts = cpu.counts();
        let n = counts.0 * counts.1 * counts.2;
        let dx = cpu.spacing().to_si();
        let alpha = STABLE_FOURIER_3D * dx * dx / cpu.max_stable_dt(Time::from_si(0.0)).to_si();

        let c = cpu.coefficients();
        let (kx, ky, kz, mobility, source) = (c.kx, c.ky, c.kz, c.mobility, c.source);
        let down = |v: &[f64]| v.iter().map(|x| *x as f32).collect::<Vec<f32>>();
        // The source is watts; the kernel adds a rise, so the conversion happens once here rather
        // than every step on the device. `mobility` is `dx/C`, so `S·dt/C` is `S·dt·mobility/dx`.
        let rise: Vec<f32> = source
            .iter()
            .zip(mobility)
            .map(|(w, m)| (w * m / dx) as f32)
            .collect();
        let (fx, fy, fz, fm) = (down(kx), down(ky), down(kz), down(mobility));

        let capacity: Vec<f64> = (0..n)
            .map(|c| {
                let (nx, ny, _) = counts;
                let (i, j, k) = (c % nx, (c / nx) % ny, c / (nx * ny));
                let _ = (i, j, k);
                cpu.cell_capacities()[c]
            })
            .collect();
        // **The mean, when it is a number.** A solid cell of `NaN` or `±∞`, which the first step
        // refuses by its place, makes the mean one too, and a reference of `NaN` made every cell
        // `NaN` here: the refusal named cell (0, 0, 0) for a `NaN` set at (3, 4, 5). Then it is the
        // mean of the solid cells that are numbers, or zero for a block with none, which nothing
        // steps from — the reference sets only where `f32`'s resolution is spent.
        let reference = {
            let mean = cpu.mean_temperature().to_si();
            if mean.is_finite() {
                mean
            } else {
                let (nx, ny, _) = counts;
                let (sum, held) = (0..n)
                    .filter(|&c| capacity[c] > 0.0)
                    .map(|c| {
                        cpu.temperature_at(c % nx, (c / nx) % ny, c / (nx * ny))
                            .to_si()
                    })
                    .filter(|t| t.is_finite())
                    .fold((0.0, 0usize), |(s, k), t| (s + t, k + 1));
                if held == 0 {
                    0.0
                } else {
                    sum / held as f64
                }
            }
        };

        // What a second of the rises above makes, in joules, as the kernel adds them: `Cᵢ` times the
        // `f32` rise, which is the stated watts to the rounding of that rise. A void cell has no
        // capacity and no rise, and adds nothing.
        let made_watts = capacity
            .iter()
            .zip(&rise)
            .fold(0.0, |total, (c, r)| total + c * *r as f64);
        let generates = source.iter().any(|w| *w != 0.0);
        let void: Vec<bool> = {
            let (nx, ny, _) = counts;
            (0..n)
                .map(|c| cpu.is_void(c % nx, (c / nx) % ny, c / (nx * ny)))
                .collect()
        };
        let sinks = (0..n)
            .filter(|&c| source[c] < 0.0 && capacity[c] > 0.0)
            .collect();

        // Zero, because the buffer holds `T - T0` and `T` starts uniform at `T0`. A block whose
        // cells already differ is uploaded below.
        let mut gpu = Context::new(n, 0.0, [&fx, &fy, &fz, &fm, &rise])?;
        let mut mirror = vec![0.0f32; n];
        let (nx, ny, _) = counts;
        for (c, slot) in mirror.iter_mut().enumerate() {
            let (i, j, k) = (c % nx, (c / nx) % ny, c / (nx * ny));
            let t = cpu.temperature_at(i, j, k).to_si();
            // **A void arrives as zero, not as the absence the CPU reports.**
            //
            // `Solid3D::temperature_at` answers `NaN` for a void, deliberately: a void has no
            // temperature and a zero or an ambient there is a value somebody would plot. A device
            // buffer has no way to say that — and worse, `0.0 * NaN` is `NaN`, so a single absent
            // cell uploaded as one poisoned the whole grid within a few steps *even though its
            // face conductances are zero*. The first version of this did exactly that and every
            // cell came back `NaN`.
            //
            // Zero is safe because the cell cannot move: its mobility is zero, so the kernel
            // writes back what it read. What it holds means nothing, and nothing reads it — the
            // CPU is the reference and answers the question about voids.
            //
            // **A solid cell that is not a number arrives as itself**, and the first step refuses
            // it by its place, as the CPU's does. It arrived as zero, the void's placeholder, which
            // with the reference above a number would put it at the reference, where the step
            // could not see it.
            *slot = if t.is_finite() {
                (t - reference) as f32
            } else if capacity[c] > 0.0 {
                t as f32
            } else {
                0.0
            };
        }
        gpu.upload(&mirror);

        let kelvin = mirror.iter().map(|v| reference + *v as f64).collect();
        let name = pantometry_core::Domain::name(&cpu).to_string();
        Ok(GpuSolid {
            cpu,
            kelvin: std::cell::RefCell::new(kelvin),
            name,
            counts,
            dx,
            alpha,
            capacity,
            reference,
            absorbed: 0.0,
            supplied: 0.0,
            made_watts,
            generates,
            sinks,
            unchecked: true,
            gpu,
            mirror: std::cell::RefCell::new(mirror),
            mirror_valid: std::cell::Cell::new(true),
            readbacks: std::cell::Cell::new(0),
            void,
        })
    }

    /// Cell counts along x, y and z.
    pub fn counts(&self) -> (usize, usize, usize) {
        self.counts
    }

    /// `α·dt/dx²`. Must stay at or under `STABLE_FOURIER_3D`.
    pub fn fourier_number(&self, dt: Time) -> f64 {
        self.alpha * dt.to_si() / (self.dx * self.dx)
    }

    /// The temperature of one cell, in kelvin.
    ///
    /// Reads the grid back if anything has changed since the last read, so a caller looping over
    /// every cell pays one transfer rather than one per cell.
    pub fn temperature_at(&mut self, i: usize, j: usize, k: usize) -> Temperature {
        self.sync();
        let (nx, ny, nz) = self.counts;
        let idx = i.min(nx - 1) + nx * (j.min(ny - 1) + ny * k.min(nz - 1));
        Temperature::from_si(self.reference + self.current()[idx] as f64)
    }

    /// Set one cell, for an initial condition.
    ///
    /// A temperature nothing can be at — not a number, or below absolute zero — is refused by the
    /// next step, in the CPU domain's words, as `Solid3D::set_temperature`'s is: to single
    /// precision, so one within 3.1e-5 K of 0 K, the resolution of a deviation of about −293 K,
    /// can land on either side of it here.
    ///
    /// A void's placeholder is the block's, so a void set here is set on the block this mirrors
    /// too: what the block held there is asked at each step beside what the device holds, and a
    /// void set to a number here is put right on both.
    pub fn set_temperature(&mut self, i: usize, j: usize, k: usize, t: Temperature) {
        self.sync();
        let (nx, ny, nz) = self.counts;
        if i >= nx || j >= ny || k >= nz {
            return;
        }
        if self.capacity[i + nx * (j + ny * k)] == 0.0 {
            self.cpu.set_temperature(i, j, k, t);
        }
        self.sync();
        self.mirror.get_mut()[i + nx * (j + ny * k)] = (t.to_si() - self.reference) as f32;
        self.gpu.upload(self.mirror.get_mut());
        self.mirror_valid.set(false);
        self.unchecked = true;
    }

    /// Put joules into one cell, as heat that arrived there.
    ///
    /// Heat that leaves the cell at a temperature nothing can be at, or any heat in a void, which
    /// has no capacity to hold it, is refused by the next step, as `Solid3D::deposit`'s is.
    pub fn deposit(
        &mut self,
        i: usize,
        j: usize,
        k: usize,
        joules: pantometry_core::units::Energy,
    ) {
        let (nx, ny, nz) = self.counts;
        if i >= nx || j >= ny || k >= nz {
            return;
        }
        self.sync();
        let idx = i + nx * (j + ny * k);
        self.sync();
        self.mirror.get_mut()[idx] += (joules.to_si() / self.capacity[idx]) as f32;
        self.absorbed += joules.to_si();
        self.gpu.upload(self.mirror.get_mut());
        self.mirror_valid.set(false);
        self.unchecked = true;
    }

    /// Every cell as a **deviation** from the starting temperature, in index order. One transfer.
    ///
    /// A copy rather than a borrow: the mirror lives behind a `RefCell` — because the trait methods
    /// that read it are `&self` and nothing hands this domain a `&mut` during a run — and handing
    /// out a reference into it would tie a caller's lifetime to a runtime borrow it cannot see.
    pub fn deviations(&self) -> Vec<f32> {
        self.current().clone()
    }

    /// Every cell as an absolute temperature in kelvin, in index order.
    pub fn cells(&self) -> Vec<f64> {
        self.current_kelvin().clone()
    }

    /// How many times this block's grid has been read back from the device, since it was built.
    ///
    /// A transfer is the cost the device's speed is paid in, and the claims about what costs one
    /// — a step that takes heat out reads back, a step after a cell was set reads back to ask it,
    /// a step that changed nothing reads nothing — are only claims until something counts them.
    pub fn readbacks(&self) -> usize {
        self.readbacks.get()
    }

    /// What this block is running on, as the adapter names itself.
    ///
    /// For a measurement to say where it was taken. A `191×` in this repository's prose had no
    /// machine, no build profile and no test behind it, and turned out to be nearer `48×`.
    pub fn device_name(&self) -> &str {
        &self.gpu.shared.adapter
    }

    /// Mean over the **solid** cells, summed on the CPU in index order, as `Solid3D`'s is: a void
    /// holds a placeholder, not a temperature. `NaN` for a block with no solid cell.
    pub fn mean_temperature(&mut self) -> Temperature {
        Temperature::from_si(self.over_what_is_there().1)
    }

    /// The hottest **solid** cell, as `Solid3D`'s is.
    pub fn peak_temperature(&mut self) -> Temperature {
        Temperature::from_si(self.over_what_is_there().0)
    }

    /// Peak, mean and coldest, in kelvin, over the **solid** cells — the CPU domain's rule and its
    /// folds.
    ///
    /// A void holds a placeholder, not a temperature, and the device's sit at the reference, or
    /// wherever the bus's share took them, since the spread adds it to every cell. Taken over every
    /// cell, a step both domains accepted — eight void cells in a corner, under solid cells taken
    /// to 93.15 K — read a coldest of −280 °C here against −180 °C on the CPU, and a mean of
    /// −180.46 °C against −180.00 °C.
    ///
    /// The mean is the reference and the mean deviation, summed in index order, which keeps the
    /// digits a sum of absolute kelvin would spend on the offset. With no solid cell the mean is
    /// `NaN`, the peak `f64::MIN` and the coldest `f64::MAX`, as the CPU's are.
    fn over_what_is_there(&self) -> (f64, f64, f64) {
        let cells = self.current();
        let (sum, n, peak, coldest) = cells
            .iter()
            .zip(&self.void)
            .filter(|(_, void)| !**void)
            .map(|(d, _)| *d as f64)
            .fold((0.0, 0usize, f64::MIN, f64::MAX), |(s, n, hi, lo), d| {
                let t = self.reference + d;
                (s + d, n + 1, hi.max(t), lo.min(t))
            });
        let mean = if n == 0 {
            f64::NAN
        } else {
            self.reference + sum / n as f64
        };
        (peak, mean, coldest)
    }

    /// Bring the mirror up to date, from `&self`.
    ///
    /// **This has to work without `&mut`, and that is the whole reason for the `RefCell`.** The
    /// trait methods that read a domain's state — `ledger`, `readings`, `ScalarField::at` — all take
    /// `&self`, and `Simulation::advance` calls `ledger` before and after each advance without ever
    /// handing back a `&mut`. So the mirror was never refreshed during a run: measured, a scene run
    /// on the device reported `peak = 120.0000011 °C` at **every frame** while the CPU's spot
    /// diffused 120 → 23.4 → 21.3 → 20.7. The audit read the same frozen ledger, which is an audit
    /// that cannot fail.
    ///
    /// One readback per advance, not per substep: `advance` reads the ledger twice and the flag is
    /// cleared once per `step`, so a multirate domain taking twenty substeps still transfers once
    /// when something finally asks.
    fn sync(&self) {
        if !self.mirror_valid.get() {
            self.gpu.download(&mut self.mirror.borrow_mut());
            self.readbacks.set(self.readbacks.get() + 1);
            self.mirror_valid.set(true);
            let reference = self.reference;
            let mirror = self.mirror.borrow();
            let mut kelvin = self.kelvin.borrow_mut();
            kelvin.clear();
            kelvin.extend(mirror.iter().map(|v| reference + *v as f64));
        }
    }

    /// The device's cells, current, as deviations from the reference.
    fn current(&self) -> std::cell::Ref<'_, Vec<f32>> {
        self.sync();
        self.mirror.borrow()
    }

    /// The same, as absolute kelvin, for [`Solid3D::sample_with`].
    fn current_kelvin(&self) -> std::cell::Ref<'_, Vec<f64>> {
        self.sync();
        self.kelvin.borrow()
    }

    /// Heat held, measured from the temperature it started at — the same reference `Solid3D` uses,
    /// and for the same reason: against absolute zero the interesting millijoule is lost in the
    /// last bits of a kilojoule.
    ///
    /// The buffer already holds deviations, which is exactly what a stored heat is measured from —
    /// the same fact that makes the `f32` arithmetic work at all.
    pub fn stored_heat(&mut self) -> pantometry_core::units::Energy {
        self.sync();
        pantometry_core::units::Energy::from_si(
            self.capacity
                .iter()
                .zip(self.current().iter())
                .map(|(c, d)| c * *d as f64)
                .sum::<f64>(),
        )
    }

    /// Heat taken from the bus over the run.
    pub fn absorbed_energy(&self) -> pantometry_core::units::Energy {
        pantometry_core::units::Energy::from_si(self.absorbed)
    }

    /// Joules the block generated for itself over the run, as the device made them: the stated
    /// watts, each rounded to the `f32` rise the kernel adds, times the `f32` steps it was given.
    /// `Solid3D::generated_energy` on the device.
    pub fn generated_energy(&self) -> pantometry_core::units::Energy {
        pantometry_core::units::Energy::from_si(self.supplied)
    }
}

impl Domain for GpuSolid {
    fn name(&self) -> &str {
        &self.name
    }

    /// `dx²/(6α)`, the same limit the CPU domain reports — the scheme is the same, only the
    /// precision differs.
    fn max_stable_dt(&self, _now: Time) -> Time {
        Time::from_si(STABLE_FOURIER_3D * self.dx * self.dx / self.alpha)
    }

    fn step(&mut self, _t: Time, dt: Time, bus: &mut Exchange) -> Result<(), Violation> {
        // **What the CPU domain refuses before anything moves, asked of it**: the numbers the block
        // was given, the step, the heat on the bus, this block's cells when one has been set or
        // given heat since a step last asked, and a conduction rate that is not a number — in the
        // CPU's order and its words, from the block this mirrors. None of it was asked: a source of
        // `NaN`, a cell at −10 K, a step of `NaN` seconds, `NaN` joules on the bus and a
        // conductivity of −1 each answered `Ok` here, and a scene's block started at −300 °C ran
        // at −300 °C. The cells asked are the device's, read back, once after each change — and a
        // void's, the block's too, since the device holds its voids at zero.
        let fault = {
            let kelvin = self.unchecked.then(|| self.current_kelvin());
            self.cpu
                .refusal(dt, bus, kelvin.as_deref().map(|k| k.as_slice()))
        };
        if let Some(fault) = fault {
            return Err(fault);
        }
        self.unchecked = false;

        let f = self.fourier_number(dt);
        if f > STABLE_FOURIER_3D + 1e-12 {
            return Err(Violation {
                quantity: "Fourier number".to_string(),
                site: format!("{} (explicit 3D conduction, on the GPU)", self.name),
                before: STABLE_FOURIER_3D,
                after: f,
                scale: STABLE_FOURIER_3D,
                tolerance: 1e-12,
            });
        }

        // This step's share of the bus, looked at, and taken once the step stands, as the CPU domain
        // takes it: a step refused below takes nothing.
        let gained = bus.peek_share(HEAT, dt);
        // **Whether anything can take a cell below absolute zero** — heat taken out, by the bus or
        // by a sink — and, when it can, the cells as the step found them, to put back if it does
        // not stand. Only such a step reads the grid back, before and after; one that takes nothing
        // out pays a compare, as the CPU domain's does.
        let taking_out = gained < 0.0 || !self.sinks.is_empty();
        let before = if taking_out {
            self.sync();
            Some(self.mirror.get_mut().clone())
        } else {
            None
        };

        // Placeless heat spreads evenly, as the CPU domain spreads it — a block has six faces and no
        // distinguished cell, so choosing one would invent a location the bus never carried. The
        // CPU domain adds it after its sweep, so that its film does not shed it in the step that
        // brings it; this block refuses films, air and clearances, and nothing in its step reads the
        // heat but conduction, to which a uniform rise gives nothing — so before the dispatch is
        // the same answer, to rounding, and saves a download.
        if gained != 0.0 {
            self.sync();
            // Spread to a uniform **rise**, in proportion to each cell's capacity rather than in
            // equal joules — equal joules would warm the low-capacity material more and so would
            // say where the heat landed, which the bus never carried. The CPU domain's rule.
            let total: f64 = self.capacity.iter().sum();
            let per_cell = if total > 0.0 {
                (gained / total) as f32
            } else {
                0.0
            };
            self.sync();
            for cell in self.mirror.get_mut().iter_mut() {
                *cell += per_cell;
            }
            self.gpu.upload(self.mirror.get_mut());
        }

        let (nx, ny, nz) = self.counts;
        // **Seconds, not the Fourier number.** The uniform-coefficient kernel folded `α dt/dx²`
        // into one scalar; the conductance form needs the step itself, because the coefficients
        // carry the rest. Passing the old scalar made the rise about eight hundred times too
        // large, and two hundred steps of that is a grid of `NaN`.
        let seconds = dt.to_si() as f32;
        self.gpu
            .dispatch(seconds, [nx as u32, ny as u32, nz as u32]);
        let _ = f;
        self.mirror_valid.set(false);

        // **Heat taken out that takes a cell below absolute zero is refused**, and the block, its
        // books and the bus are as the step found them — the CPU domain's rule, its words and its
        // cells: the sinks, and every solid cell when the bus takes heat out. A sink of 1000 W in
        // eight cells of aluminium took them to −43 K in a step the CPU refused, and here the
        // step answered `Ok`; the audit then stopped the run as **energy destroyed**, a reason
        // that was only true because the books below did not count what the sink took.
        //
        // **To single precision**, which near absolute zero is coarser than the CPU's answer: the
        // buffer holds a cell at 0 K as a deviation of about −293 K, which `f32` resolves to 2⁻¹⁵ K,
        // 3.1e-5 K, so a cell the CPU puts within that of 0 K can land on either side of it here.
        // Asked of the outcome, as the CPU asks it, and not widened into a slack that would refuse
        // what the CPU runs.
        if let Some(before) = before {
            self.sync();
            let found = {
                let cells = self.mirror.borrow();
                let below =
                    |c: usize| self.capacity[c] > 0.0 && self.reference + (cells[c] as f64) < 0.0;
                let first = if gained < 0.0 {
                    (0..cells.len()).find(|&c| below(c))
                } else {
                    self.sinks.iter().copied().find(|&c| below(c))
                };
                first.map(|c| (c, self.reference + cells[c] as f64))
            };
            if let Some((c, would)) = found {
                // The front buffer is the one the dispatch wrote, and it is given back the cells it
                // read: the step did not happen. **Read back again, not marked current**: the
                // download above rebuilt the kelvin `cells` and the field are drawn from, and
                // marking the mirror current left them at the refused step — measured, a field
                // reading −330.6 K after a refusal whose cells were all at 293 K.
                *self.mirror.get_mut() = before;
                self.gpu.upload(self.mirror.get_mut());
                self.mirror_valid.set(false);
                let (i, j, k) = (c % nx, (c / nx) % ny, c / (nx * ny));
                return Err(Violation::at(
                    &self.name,
                    format!(
                        "the heat taken out in this step would take cell ({i}, {j}, {k}) below \
                         absolute zero, to this many kelvin"
                    ),
                    would,
                ));
            }
        }
        let taken = bus.take_share(HEAT, dt);
        debug_assert_eq!(
            taken.to_bits(),
            gained.to_bits(),
            "the share looked at was not taken"
        );
        self.absorbed += taken;
        // What the kernel added of the block's own sources, at the step it was given — `f32`
        // seconds, as the dispatch was.
        self.supplied += self.made_watts * seconds as f64;
        Ok(())
    }

    /// Heat gained since the start, summed on the CPU, less what the block generated for itself.
    /// **Three contributions, not their sum**, for the reason `Solid3D::ledger` states in full.
    ///
    /// `Ledger` raises an entry's *scale* to the largest single contribution, and the audit judges a
    /// change against that scale. This recorded one entry — the net stored heat — and the buffer
    /// holds deviations from the block's **mean**, so that net is `Σ cᵢ(Tᵢ − T̄)`, which is
    /// identically zero when the capacities are equal. A relative tolerance against zero is not a
    /// tolerance, and it fired: measured, `6.77e-9 J` became `-1.39e-8 J` and was reported as a
    /// 148% change on the first step of a correct run.
    ///
    /// Splitting the sum by sign leaves the net untouched and makes the scale the heat that is
    /// actually distributed — 0.242 J for one cell 100 K above its neighbours, rather than the
    /// nanojoule the two halves cancel to. The CPU domain learned the same thing from a source
    /// opening its books at exactly zero.
    ///
    /// **Less what it generated**, because the ledger is what the *bus* moved and a joule the block
    /// made for itself never crossed it — `Solid3D`'s `stored + lost − supplied`, with nothing lost
    /// here because nothing here sheds. Without it the books grew by the block's own output: 4 W in
    /// a block of 12³ cells moved them from `−3.8e-11` to `0.966` J over 200 steps, and a scene of
    /// 30 W or 0.3 W on the device was stopped as **energy created**, a relative change of 1.0,
    /// while the CPU ran it. No scene with a source could run on the device; the test that had one
    /// stepped the block directly and compared temperatures, which were right.
    fn ledger(&self) -> Ledger {
        let cells = self.current();
        let (up, down) =
            self.capacity
                .iter()
                .zip(cells.iter())
                .fold((0.0f64, 0.0f64), |(up, down), (c, d)| {
                    let e = c * *d as f64;
                    if e >= 0.0 {
                        (up + e, down)
                    } else {
                        (up, down + e)
                    }
                });
        Ledger::new()
            .with(quantity::ENERGY, up)
            .with(quantity::ENERGY, down)
            .with(quantity::ENERGY, -self.supplied)
    }

    fn books_balance(&self) -> bool {
        // Not claimed. The books would balance in `f64`; in `f32` the sum drifts from what the bus
        // moved by more than the per-domain check allows, and claiming otherwise would make a
        // correct domain fail. See the crate docs on what single precision costs.
        false
    }

    /// Peak, mean and coldest over the **solid** cells, as `Solid3D`'s are, what it has absorbed,
    /// and what it generated when it has a source.
    fn readings(&self) -> Vec<Reading> {
        let (peak, mean, coldest) = self.over_what_is_there();
        let mut out = vec![
            Reading::new(&self.name, "peak", peak - 273.15, "C"),
            Reading::new(&self.name, "mean", mean - 273.15, "C"),
            // **`coldest`, which was missing.** The CPU reports four scalars and this reported
            // three, so a scene run on the device produced a CSV with a column absent and nothing
            // to say a column was absent. Found by comparing the two runs of one scene rather than
            // by reading either.
            Reading::new(&self.name, "coldest", coldest - 273.15, "C"),
            Reading::new(&self.name, "absorbed", self.absorbed, "J"),
        ];
        // **`generated`, which was missing**, as `coldest` was: the CPU reports what a block made
        // for itself whenever it has a source, and a run on the device wrote a report without the
        // column. The CPU's condition, so the two runs of one scene have the same scalars.
        if self.generates {
            out.push(Reading::new(&self.name, "generated", self.supplied, "J"));
        }
        out
    }

    /// **The field the run draws.** Without this a scene run on the device had no picture at all.
    ///
    /// `capture` asks each domain for one through `as_field`, and a `None` there means no panel —
    /// so the report drew nothing, the CSV had only scalars, and glTF, USD and the viewer had no
    /// geometry to carry. The CLI said "no field and no bodies — not drawn" about a block, which
    /// is true of what the domain *offered* and absurd about a block.
    ///
    /// Found by running one scene both ways, which is a thing no binary could do until the CLI, the
    /// viewer, the editor and this crate were one application.
    fn as_field(&self) -> Option<&dyn pantometry_core::ScalarField> {
        Some(self)
    }

    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }

    fn as_any_mut(&mut self) -> Option<&mut dyn std::any::Any> {
        Some(self)
    }
}

impl pantometry_core::ScalarField for GpuSolid {
    /// **Centred** — the values are cell averages and none sits on a boundary.
    ///
    /// Without this a caller sampling on this field's own grid gets its cell *boundaries*, and
    /// the peak of anything sharp comes out low. See [`pantometry_core::Lattice`].
    fn lattice(&self) -> pantometry_core::Lattice {
        pantometry_core::Lattice::Centred
    }

    /// **Kelvin**, the same as the domain this mirrors.
    fn unit(&self) -> &'static str {
        "K"
    }

    /// The block's own geometry, with the device's values.
    ///
    /// [`Solid3D::sample_with`] does the interpolation, the clamping and the void handling. A second
    /// copy here would be a second chance at the rule that took a measurement to get right — "a
    /// sample belongs to the cell it is in, and if that cell is empty there is nothing there to
    /// sample" — and the two pictures would have to agree for the CPU to be the reference at all.
    fn at(&self, p: pantometry_core::units::LengthVec, t: Time) -> f64 {
        self.cpu.sample_with(p, t, &self.current_kelvin())
    }
}

impl Drop for Context {
    /// **Give the buffers back to the driver now, not whenever.**
    ///
    /// Every `GpuSolid` used to own a whole `wgpu::Device`, so dropping one freed its allocations as
    /// a side effect of the device dying. Sharing the device removed that, and nine buffers a block
    /// at 8 MB each on a 128³ grid is 64 MB left to a lazy reclaim. An application that rebuilds a
    /// scene repeatedly — an editor, a batch of runs — is the case that cares.
    ///
    /// **This is hygiene, not a measured fix.** It was written to explain a 5.4× slowdown in the
    /// timing sweep and it did not explain it: the slowdown followed *position in the sweep* rather
    /// than grid size, dragged the CPU column along with it, and turned out to be the machine
    /// drifting under load. Kept because it is right, and recorded as unmeasured because the first
    /// version of this comment claimed a cause it had not established.
    fn drop(&mut self) {
        let _device = self.shared.hold();
        for b in self
            .cells
            .iter()
            .chain(self.coefficients.iter())
            .chain([&self.uniforms, &self.readback])
        {
            b.destroy();
        }
        // **And no poll here.** `destroy` is the part that is safe to do from a block's own drop.
        // Two attempts to make the device reclaim eagerly both wedged the suite past ten minutes:
        // `Maintain::Poll` after every `submit`, and `Maintain::Wait` in this drop — the latter
        // because `Wait` waits for the whole *device*, and three other tests were still submitting
        // to it. A shared device is shared: one block does not get to stop it.
    }
}

impl Shared {
    /// The process's device, made on first use and reused after.
    ///
    /// A failure is cached too: a machine with no adapter should not pay a probe per block, and the
    /// answer cannot change within a run.
    fn get() -> Result<std::sync::Arc<Shared>, Unavailable> {
        static SHARED: std::sync::OnceLock<Result<std::sync::Arc<Shared>, Unavailable>> =
            std::sync::OnceLock::new();
        SHARED.get_or_init(Shared::make).clone()
    }

    fn make() -> Result<std::sync::Arc<Shared>, Unavailable> {
        let instance = wgpu::Instance::default();
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            compatible_surface: None,
            force_fallback_adapter: false,
        }))
        .ok_or(Unavailable::NoAdapter)?;
        let info = adapter.get_info();
        let (device, queue) = pollster::block_on(adapter.request_device(
            &wgpu::DeviceDescriptor {
                label: Some("pantometry stencil"),
                required_features: wgpu::Features::empty(),
                // **Seven storage buffers, and the downlevel default is four.** The uniform-
                // coefficient kernel needed two — a source and a destination — and the conductance
                // form needs five more: three face conductances, the mobility and the source.
                // Asked for explicitly so an adapter that cannot provide them fails here, with a
                // reason, rather than at `create_bind_group_layout` with a validation panic.
                required_limits: wgpu::Limits {
                    max_storage_buffers_per_shader_stage: 8,
                    ..wgpu::Limits::downlevel_defaults()
                },
                memory_hints: wgpu::MemoryHints::default(),
            },
            None,
        ))
        .map_err(|e| Unavailable::NoDevice(e.to_string()))?;

        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("stencil"),
            entries: &[
                entry(0, true),
                entry(1, false),
                wgpu::BindGroupLayoutEntry {
                    binding: 2,
                    visibility: wgpu::ShaderStages::COMPUTE,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                entry(3, true),
                entry(4, true),
                entry(5, true),
                entry(6, true),
                entry(7, true),
            ],
        });
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("stencil"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: None,
            bind_group_layouts: &[&layout],
            push_constant_ranges: &[],
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("stencil"),
            layout: Some(&pipeline_layout),
            module: &shader,
            entry_point: "sweep",
            compilation_options: Default::default(),
            cache: None,
        });

        Ok(std::sync::Arc::new(Shared {
            device,
            queue,
            pipeline,
            layout,
            adapter: format!("{} ({:?}, {:?})", info.name, info.device_type, info.backend),
            one_at_a_time: std::sync::Mutex::new(()),
        }))
    }
}

impl Context {
    fn new(count: usize, initial: f32, operator: [&[f32]; 5]) -> Result<Context, Unavailable> {
        let shared = Shared::get()?;
        let device = &shared.device;
        let queue = &shared.queue;

        let bytes = (count * 4) as u64;
        let make = |label: &str, usage: wgpu::BufferUsages| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size: bytes.max(4),
                usage,
                mapped_at_creation: false,
            })
        };
        let storage = wgpu::BufferUsages::STORAGE
            | wgpu::BufferUsages::COPY_DST
            | wgpu::BufferUsages::COPY_SRC;
        let cells = [make("cells a", storage), make("cells b", storage)];
        // One buffer each, sized to its own array: the face conductances are not cell-sized.
        let labels = ["kx", "ky", "kz", "mobility", "source"];
        let coefficients: [wgpu::Buffer; 5] = std::array::from_fn(|a| {
            let b = device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(labels[a]),
                size: ((operator[a].len() * 4) as u64).max(4),
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
            queue.write_buffer(
                &b,
                0,
                &operator[a]
                    .iter()
                    .flat_map(|f| f.to_le_bytes())
                    .collect::<Vec<u8>>(),
            );
            b
        });
        queue.write_buffer(
            &cells[0],
            0,
            &vec![initial; count]
                .iter()
                .flat_map(|f| f.to_le_bytes())
                .collect::<Vec<u8>>(),
        );

        let uniforms = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("stencil uniforms"),
            size: 32,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let readback = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("readback"),
            size: bytes.max(4),
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });

        let binds = std::array::from_fn(|front| {
            let back = 1 - front;
            shared.device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some(if front == 0 {
                    "sweep a to b"
                } else {
                    "sweep b to a"
                }),
                layout: &shared.layout,
                entries: &[
                    wgpu::BindGroupEntry {
                        binding: 0,
                        resource: cells[front].as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 1,
                        resource: cells[back].as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 2,
                        resource: uniforms.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 3,
                        resource: coefficients[0].as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 4,
                        resource: coefficients[1].as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 5,
                        resource: coefficients[2].as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 6,
                        resource: coefficients[3].as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 7,
                        resource: coefficients[4].as_entire_binding(),
                    },
                ],
            })
        });

        Ok(Context {
            shared,
            cells,
            coefficients,
            uniforms,
            readback,
            binds,
            front: 0,
            count,
        })
    }

    fn upload(&mut self, cells: &[f32]) {
        let _device = self.shared.hold();
        let bytes: Vec<u8> = cells.iter().flat_map(|f| f.to_le_bytes()).collect();
        self.shared
            .queue
            .write_buffer(&self.cells[self.front], 0, &bytes);
    }

    fn download(&self, into: &mut [f32]) {
        let _device = self.shared.hold();
        let mut encoder = self
            .shared
            .device
            .create_command_encoder(&wgpu::CommandEncoderDescriptor { label: None });
        encoder.copy_buffer_to_buffer(
            &self.cells[self.front],
            0,
            &self.readback,
            0,
            (self.count * 4) as u64,
        );
        self.shared.queue.submit(Some(encoder.finish()));

        let slice = self.readback.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        self.shared.device.poll(wgpu::Maintain::Wait);
        rx.recv()
            .expect("the map completes")
            .expect("a mapped buffer");
        {
            let mapped = slice.get_mapped_range();
            // `as_chunks` rather than `chunks_exact`, which clippy asks for from 1.88. This
            // workspace has no MSRV — the library's 1.78 floor is a promise to people who depend on
            // the published crates, and nothing here is published — so the suggestion is free.
            // `pantometry-shape` has the same lint two lines from an `#[allow]`, for the opposite
            // reason: it *is* held to 1.78, and a lint is not a reason to break a promise.
            //
            // It is also the better code: each chunk is a `[u8; 4]` by type, so `from_le_bytes`
            // takes it whole instead of being handed four indexes that could be mistyped.
            let (quads, _) = mapped.as_chunks::<4>();
            for (out, bytes) in into.iter_mut().zip(quads) {
                *out = f32::from_le_bytes(*bytes);
            }
        }
        self.readback.unmap();
    }

    /// One sweep: read the front buffer, write the back one, then swap.
    ///
    /// Two buffers rather than one, because a stencil that reads and writes the same array reads
    /// some neighbours already updated and some not — a Gauss-Seidel sweep pretending to be
    /// Jacobi, which is a different scheme with a different stability limit and no ordering
    /// anybody chose.
    fn dispatch(&mut self, dt: f32, counts: [u32; 3]) {
        let _device = self.shared.hold();
        let mut uniforms = Vec::with_capacity(32);
        uniforms.extend(counts[0].to_le_bytes());
        uniforms.extend(counts[1].to_le_bytes());
        uniforms.extend(counts[2].to_le_bytes());
        uniforms.extend((self.count as u32).to_le_bytes());
        uniforms.extend(dt.to_le_bytes());
        uniforms.extend([0u8; 12]);
        self.shared.queue.write_buffer(&self.uniforms, 0, &uniforms);

        let back = 1 - self.front;
        let mut encoder = self
            .shared
            .device
            .create_command_encoder(&wgpu::CommandEncoderDescriptor { label: None });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                label: Some("sweep"),
                timestamp_writes: None,
            });
            pass.set_pipeline(&self.shared.pipeline);
            pass.set_bind_group(0, &self.binds[self.front], &[]);
            pass.dispatch_workgroups((self.count as u32).div_ceil(64), 1, 1);
        }
        self.shared.queue.submit(Some(encoder.finish()));
        self.front = back;
    }
}

fn entry(binding: u32, read_only: bool) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer {
            ty: wgpu::BufferBindingType::Storage { read_only },
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}

/// The seven-point stencil **in conductance form** — the same update `Solid3D` does, in `f32`.
///
/// `Cᵢ ΔTᵢ = dt Σ_f G_f (T_f − Tᵢ)`, with the per-face conductances and the per-cell mobility the
/// CPU domain resolved. It was `centre + F·(sum − 6·centre)`, which has no per-cell coefficient and
/// so is only the same operator when every cell is the same material — a limit the CPU's own
/// comment names, and the reason this port could run a homogeneous block and nothing else.
///
/// What the coefficients already carry, so the kernel does not have to: two materials meeting are a
/// face conductance that is neither one's; a **void** is a face conductance of zero and a mobility
/// of zero; a coating is a thin row with its own `k`. An outer face contributes no term at all,
/// which is the mirror boundary — a zero neighbour would be a wall at absolute zero and would drain
/// the block.
const SHADER: &str = r#"
struct Grid {
    nx: u32, ny: u32, nz: u32, total: u32,
    dt: f32, _pad0: f32, _pad1: f32, _pad2: f32,
};

@group(0) @binding(0) var<storage, read>       src: array<f32>;
@group(0) @binding(1) var<storage, read_write> dst: array<f32>;
@group(0) @binding(2) var<uniform>             g: Grid;
@group(0) @binding(3) var<storage, read>       kx: array<f32>;
@group(0) @binding(4) var<storage, read>       ky: array<f32>;
@group(0) @binding(5) var<storage, read>       kz: array<f32>;
@group(0) @binding(6) var<storage, read>       mobility: array<f32>;
@group(0) @binding(7) var<storage, read>       source: array<f32>;

@compute @workgroup_size(64)
fn sweep(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = id.x;
    if (n >= g.total) { return; }

    let i = n % g.nx;
    let j = (n / g.nx) % g.ny;
    let k = n / (g.nx * g.ny);

    let t = src[n];
    let xr = (g.nx + 1u) * (j + g.ny * k);
    let yr = g.nx * (j + (g.ny + 1u) * k);
    var flux = 0.0;
    if (i > 0u)          { flux = flux + kx[i + xr]      * (src[n - 1u] - t); }
    if (i + 1u < g.nx)   { flux = flux + kx[i + 1u + xr] * (src[n + 1u] - t); }
    if (j > 0u)          { flux = flux + ky[i + yr]      * (src[n - g.nx] - t); }
    if (j + 1u < g.ny)   { flux = flux + ky[i + g.nx + yr] * (src[n + g.nx] - t); }
    if (k > 0u)          { flux = flux + kz[n]           * (src[n - g.nx * g.ny] - t); }
    if (k + 1u < g.nz)   { flux = flux + kz[n + g.nx * g.ny] * (src[n + g.nx * g.ny] - t); }

    // A source is a constant over the step and commutes with the stencil exactly, so adding it
    // after costs nothing in order — unlike a flux proportional to `T`, which would be Lie
    // splitting. `mobility` is `dx/C`, and a source is watts, so the rise is `S·dt/C`: the
    // division is folded into the coefficient the same way the CPU folds it.
    dst[n] = t + g.dt * (mobility[n] * flux + source[n]);
}
"#;

/// The [`Accelerator`](pantometry_world::Accelerator) a scene's `"device": "gpu"` is honoured by.
///
/// # Why this lives here and not in the library
///
/// `pantometry-world` is in the library's workspace: thirteen external crates, every one
/// licence-gated by `deny.toml`, all of them compiling to `wasm32` and to Rust 1.78. A wgpu stack is
/// eighty-six crates and none of those three things. So the scene format *carries* the request and
/// an application honours it, which is what this is for:
///
/// ```no_run
/// use pantometry_gpu::OnTheGpu;
/// use pantometry_world::{OnDisk, Scene, World};
///
/// # fn main() -> Result<(), String> {
/// let scene: Scene = serde_json::from_str(
///     r#"{ "title": "on the device", "duration_s": 0.02, "frames": 3,
///          "conservation_tolerance": 1e-4,
///          "domains": [ { "kind": "block", "name": "part", "cells": [64, 64, 64],
///                        "cell_mm": 1.0, "material": "aluminium", "initial_c": 20.0,
///                        "device": "gpu" } ] }"#,
/// )
/// .map_err(|e| e.to_string())?;
///
/// let mut world = World::build_with_accelerator(scene, &OnDisk, &OnTheGpu)?;
///
/// // `run` fails with a `Violation` — the conservation audit, which is why the scene above
/// // loosens it: `f32` cannot hold the default `1e-9`.
/// let frames = world.run().map_err(|v| v.to_string())?;
/// # let _ = frames;
/// # Ok(())
/// # }
/// ```
///
/// `no_run` rather than `ignore`: it was `ignore`, which is a snippet nobody compiles, and the point
/// of an example on a trait implementation is that the signature still fits.
///
/// # What it refuses
///
/// Everything `GpuSolid::mirroring` refuses, with the same reasons — a film, a gap exchange, a phase
/// change — plus a domain kind that has no device port at all. Never a quiet fall back to the CPU:
/// the scene said where to run and an answer from somewhere else is not the answer it asked for.
pub struct OnTheGpu;

impl pantometry_world::Accelerator for OnTheGpu {
    fn take(
        &self,
        spec: &pantometry_world::DomainSpec,
        device: pantometry_world::Device,
        cpu: Box<dyn Domain>,
    ) -> Result<Box<dyn Domain>, String> {
        if device != pantometry_world::Device::Gpu {
            return Ok(cpu);
        }
        // Downcast rather than rebuild from the spec: the block the library built has its materials,
        // voids, coatings and sources already resolved, and those resolved coefficients are the
        // whole reason the device can run a real block at all.
        let block = cpu
            .as_any()
            .and_then(|a| a.downcast_ref::<Solid3D>())
            .ok_or_else(|| {
                format!(
                    "{}: only a block runs on the gpu, and this domain is not one",
                    spec.name()
                )
            })?;
        match GpuSolid::mirroring(block.clone()) {
            Ok(gpu) => Ok(Box::new(gpu)),
            Err(why) => Err(format!("{}: {why}", spec.name())),
        }
    }
}
