//! Run a scene and draw it.
//!
//! The asset is chosen by the output file's extension, because a run has several shapes and
//! only one of them is a picture.
//!
//! ```sh
//! pantometry                            # the built-in scene, checked, nothing written
//! pantometry run scene.json out.html    # a report: a view per domain, chosen from its shape
//! pantometry run scene.json out.svg     # a filmstrip: every frame, one page, still
//! pantometry run scene.json out.csv     # every domain's scalars over time, one row per frame
//! pantometry run scene.json out.json    # the frames themselves — fields, bodies and readings
//! pantometry run scene.json out.usda    # the whole run as USD: geometry, colour and scalars,
//!                                       # animated, for usdview / Omniverse / Houdini / Maya
//! pantometry run scene.json out.pvd     # every frame's fields as numbers, for ParaView: out.pvd
//!                                       # and its datasets in out/ (.vtm: the last frame only)
//! pantometry check s.json               # does it parse and build, without running it
//! pantometry emit s.json                # write the built-in scene out to start from
//! pantometry verify s.json              # the battery: margins, determinism, sweeps, geometry
//! pantometry verify s.json --deep       # and a third run per sweep, measuring the order
//! ```
//!
//! The spellings this took before the four binaries became one — `--check`, `--emit-default`, and a
//! bare scene path — still work, and `a_missing_file_says_which` checks both.
//!
//! `.html` is the one to reach for if you do not already know how you want this drawn. It picks
//! a view from each domain's *shape* — a profile for a 1D field, a heatmap for a 2D one, a
//! rotatable scene for bodies, a line chart for scalars — and opens in a browser with nothing
//! installed. `.csv` is the one that changed what this crate can say. **Fourteen of the thirty-nine**
//! shipped scenes have a domain the filmstrip cannot draw — measured by running each of them, not
//! counted once and left — and for several the scalar *is* the result:
//! scene 13's whole subject is a winding whose resistance follows its own temperature, and it
//! drew nothing at all.

use pantometry::prelude::ThermalNetwork;
// The views are a library now — `pantometry-view`, above `pantometry-scene`, above the kernel. They
// were modules in this binary, which is `publish = false`, so a consumer who could state a
// simulation and run it could not draw one.
use pantometry::view::{html_with, readings_csv, svg as filmstrip, to_json};
use pantometry_world::{Beside, Scene, World};

/// Build a scene **with the accelerator attached**.
///
/// The one thing the merge bought that could not be had before. `pantometry-world` refuses
/// `"device": "gpu"` on its own and says so by name — it has no device and cannot acquire one
/// without a dependency tree the library's promises forbid — so honouring the key needed a binary
/// that linked both the format and `pantometry-gpu`. There was no such binary. A scene that says
/// nothing still runs on the CPU, which is what every scene written before the key meant.
///
/// `beside` is the scene's own path, because a `parts` entry names a file **next to the scene**
/// rather than next to whoever is running it. Resolving against the working directory is what
/// this did until the first scene shipped with a part in it, and that scene then ran from
/// exactly one directory and failed from its own.
fn build(scene: Scene, beside: &str) -> Result<World, String> {
    World::build_with_accelerator(scene, &Beside::of(beside), &pantometry_gpu::OnTheGpu)
}

/// `pantometry sweep`: one number of a scene at several values, a run for each, and the last
/// frame's readings tabulated as CSV — on stdout, or in a file when one is named.
///
/// The number is named as the settings form names it, `particle.width_nm`, or by its pointer,
/// `/domains/0/width_nm`; `--list` prints both for every number the scene states. The values are
/// written out, `5,10,20`, or spaced, `5:20:4` and `1:1000:4:log`. Each point's progress goes to
/// stderr as it runs, so the table on stdout is only the table.
///
/// The arithmetic is [`editor_core::sweep`]'s, the editor's own, so a sweep here and one in the
/// window are one sweep. A value the scene refuses stays in the table with the reason, and the exit
/// is 0 when at least one value ran.
pub fn sweep(args: &[String]) -> i32 {
    match sweep_work(args) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("{e}");
            1
        }
    }
}

const SWEEP_USAGE: &str = "usage: pantometry sweep scene.json NAME=5,10,20 [out.csv]\n\
     \x20      pantometry sweep scene.json NAME=from:to:count[:log] [out.csv]\n\
     \x20      pantometry sweep scene.json --list";

fn sweep_work(args: &[String]) -> Result<(), String> {
    use editor_core::sweep;
    let (Some(path), rest) = (args.first(), args.get(1..).unwrap_or_default()) else {
        return Err(SWEEP_USAGE.to_string());
    };
    let text = read(path)?;
    let parameters = sweep::parameters(&text);
    if rest == ["--list"] {
        if parameters.is_empty() {
            return Err(format!("{path} states no number to sweep — does it parse?"));
        }
        for p in &parameters {
            // `0.0000000000002` is a 2e-13 s duration written so nobody can read it.
            let now = if p.now != 0.0 && !(1e-3..1e6).contains(&p.now.abs()) {
                format!("{:e}", p.now)
            } else {
                format!("{}", p.now)
            };
            println!("{}\t{}\t{now}\t{}", p.label, p.pointer, p.unit);
        }
        return Ok(());
    }
    let (spec, out) = match rest {
        [spec] => (spec, None),
        [spec, out] => (spec, Some(out)),
        _ => return Err(SWEEP_USAGE.to_string()),
    };
    let (p, values) = sweep::asked(&text, spec)?;
    let n = values.len();
    let files = Beside::of(path);
    let stop = std::sync::atomic::AtomicBool::new(false);
    let points = sweep::run_all(
        &text,
        &p.pointer,
        &values,
        &files,
        &stop,
        |i, point| match &point.error {
            None => eprintln!("  {} of {n}: {} = {} ran", i + 1, p.label, point.value),
            Some(e) => eprintln!(
                "  {} of {n}: {} = {} refused: {e}",
                i + 1,
                p.label,
                point.value
            ),
        },
    );
    // **A scene with no readings has no table**, and saying so beats a CSV of one column: scene 06's
    // orbits ran at every value and wrote `1e0,` and `2e0,`, exit 0.
    if sweep::ran(&points) > 0 && sweep::columns(&points).is_empty() {
        return Err(format!(
            "{} value(s) of {} ran, and {path} reports no readings: there is nothing to tabulate",
            sweep::ran(&points),
            p.label
        ));
    }
    let csv = sweep::csv(&p.label, &points);
    match out {
        Some(out) => {
            std::fs::write(out, &csv).map_err(|e| format!("{out}: {e}"))?;
            eprintln!("  wrote {out} ({} values)", points.len());
        }
        None => print!("{csv}"),
    }
    if points.iter().all(|pt| pt.error.is_some()) {
        return Err(format!("no value of {} ran", p.label));
    }
    Ok(())
}

/// Read a file, saying **which** file when it cannot be read.
///
/// `std::fs::read_to_string(path)?` propagates an `io::Error` that names the reason and not the
/// file, so a mistyped or missing path exits with
/// `Os { code: 2, kind: NotFound, message: "The system cannot find the file specified." }` and
/// nothing in it to act on. That is what a first run of this binary actually printed, and the
/// parse path one line further on had been reporting `file:line:column` the whole time — the two
/// halves of reading a file disagreed about whether the reader deserved to know its name.
///
/// A missing file also gets the sentence that fixes it, because "not found" is a complete
/// diagnosis and an incomplete answer: nothing in this repository is called `scene.json` until
/// somebody writes one.
fn read(path: &str) -> Result<String, String> {
    std::fs::read_to_string(path).map_err(|e| {
        if e.kind() == std::io::ErrorKind::NotFound {
            format!(
                "{path}: {e}\n  write one to start from with `--emit-default {path}`, or run a \
                 shipped scene from app/pantometry-world/scenes/"
            )
        } else {
            format!("{path}: {e}")
        }
    })
}

/// Write a file, saying which file when it cannot be written. The counterpart to [`read`], and
/// here for the same reason: a full disk or a read-only directory should not report itself as a
/// bare `Os { code: 13 }`.
fn write(path: &str, bytes: &str) -> Result<(), String> {
    std::fs::write(path, bytes).map_err(|e| format!("{path}: {e}"))
}

/// Print what went wrong and exit non-zero, rather than letting the runtime `Debug`-print it.
///
/// Returning `Result` from `main` is idiomatic and prints the **Debug** form: a `String` error
/// comes out wrapped in quotes with its newlines escaped, so the hint this binary attaches to a
/// missing file arrived as a literal backslash-n. Every other error path here already printed
/// and exited; this makes the last one agree with them.
/// `pantometry run | check | verify | emit`, which is what this binary was before it had windows.
pub fn run(args: &[String]) -> i32 {
    if let Err(e) = work(args) {
        eprintln!("{e}");
        return 1;
    }
    0
}

fn work(args: &[String]) -> Result<(), Box<dyn std::error::Error>> {
    // Validate without running. What an editor needs while somebody is typing: the same checks
    // `World::build` makes — the format version, the domain names, a `tracks` that points at a
    // node the scene defines — and none of the seconds a run costs.
    //
    // A separate path rather than a flag on the run, because "did this file parse" and "what did
    // this file do" are different questions and an editor asks the first one constantly.
    if args.first().map(String::as_str) == Some("--check") {
        let path = args.get(1).ok_or("--check needs a path")?;
        let text = read(path)?;
        let scene: Scene = match serde_json::from_str(&text) {
            Ok(s) => s,
            Err(e) => {
                // Line and column, because that is what an editor puts a squiggle under.
                eprintln!("{path}:{}:{}: {e}", e.line(), e.column());
                std::process::exit(1);
            }
        };
        match build(scene.clone(), path) {
            Ok(world) => {
                println!(
                    "{path}: format {}, {} domain(s), {:.3} s in {} frames",
                    scene.format,
                    scene.domains.len(),
                    scene.duration_s,
                    scene.frames
                );
                for spec in &world.scene().domains {
                    let placement = spec.placement();
                    let shape = match placement.extent {
                        Some(e) => {
                            let (nx, ny, nz) = e.samples;
                            format!("a field sampled {nx} x {ny} x {nz}")
                        }
                        None => "no field".to_string(),
                    };
                    println!("  {:<14} {shape}", spec.name());
                }
                // The dismissals: a stated condition a domain correctly ignored, with the
                // measurement that earns it. Printed because a dismissal nobody can see is
                // the silence it exists to replace.
                for note in world.notes() {
                    println!("  note: {note}");
                }
                return Ok(());
            }
            Err(why) => {
                eprintln!("{path}: {why}");
                std::process::exit(1);
            }
        }
    }

    // Choosing a grid, which `ARCHITECTURE.md` left open as the third assembly gap because it
    // "would be the first place in the workspace that guesses". It does not guess: it rasterises
    // at every candidate and prints what each one cost. See `pantometry_world::fit`.
    if args.first().map(String::as_str) == Some("fit") {
        let mut paths = Vec::new();
        let mut budget = 2_000_000usize;
        let mut material = "aluminium".to_string();
        let mut rest = args[1..].iter();
        while let Some(a) = rest.next() {
            match a.as_str() {
                "--cells" => {
                    budget = rest
                        .next()
                        .ok_or("--cells needs a number")?
                        .parse()
                        .map_err(|e| format!("--cells: {e}"))?;
                }
                "--material" => material = rest.next().ok_or("--material needs a name")?.clone(),
                other if other.starts_with("--") => {
                    return Err(format!(
                        "fit takes STL paths, --cells N and --material NAME, not {other}"
                    )
                    .into());
                }
                other => paths.push(other.to_string()),
            }
        }
        if paths.is_empty() {
            return Err("fit needs at least one STL".into());
        }
        let mut parts = Vec::new();
        for path in &paths {
            let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
            let mesh =
                pantometry::shape::Mesh::from_stl(&bytes).map_err(|e| format!("{path}: {e}"))?;
            // The name a scene will use is the file name, not the path it was read from, so a
            // fragment printed here is one a browser can use as well as a terminal.
            let name = std::path::Path::new(path)
                .file_name()
                .map_or_else(|| path.clone(), |n| n.to_string_lossy().into_owned());
            parts.push((name, mesh));
        }
        let fit = pantometry_world::fit::propose(&parts, budget)?;
        print!("{}", fit.render());
        match fit.recommended(0.5) {
            Some(c) => {
                println!(
                    "  the coarsest grid that holds every part with under half its volume in \
                     boundary cells:\n"
                );
                println!("{}", fit.scene_fragment(c, &material));
            }
            None => println!(
                "  no row holds every part under half boundary — raise --cells, or the parts have \
                 detail this grid cannot carry"
            ),
        }
        return Ok(());
    }

    // The measurements a passing audit does not make: margins, determinism, what moves when the
    // coupling window halves or every grid refines, and what the grid could not hold of a
    // designed part. See `pantometry_world::verify` for what each is and which shipped error it
    // exists because of.
    if args.first().map(String::as_str) == Some("verify") {
        let path = args.get(1).ok_or("verify needs a path")?;
        // The whole tail is matched, not just the third argument — `verify s.json --deep
        // --whatever` silently ignoring the rest would run something other than what was
        // typed and report it as verified.
        let deep = match &args[2..] {
            [] => false,
            [d] if d == "--deep" => true,
            rest => {
                eprintln!("verify takes a scene and optionally --deep, not {rest:?}");
                std::process::exit(1);
            }
        };
        let text = read(path)?;
        let scene: Scene = serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
        println!("{}", scene.title);
        let battery = match pantometry_world::verify::verify_with(&scene, deep, &Beside::of(path)) {
            Ok(b) => b,
            Err(why) => {
                eprintln!("{path}: {why}");
                std::process::exit(1);
            }
        };
        print!("{}", battery.render());
        if !battery.findings.is_empty() {
            std::process::exit(1);
        }
        return Ok(());
    }

    if args.first().map(String::as_str) == Some("--emit-default") {
        let path = args.get(1).ok_or("--emit-default needs a path")?;
        write(
            path,
            &(serde_json::to_string_pretty(&default_scene())? + "\n"),
        )?;
        println!("wrote {path}");
        return Ok(());
    }

    // The path is kept, not just the text: `parts` resolve beside the scene. The built-in
    // scene has no file, and an empty root leaves a relative name resolving against the working
    // directory -- which is right, because there is nothing else it could mean.
    let beside = args.first().cloned().unwrap_or_default();
    let scene = match args.first() {
        Some(path) => {
            serde_json::from_str::<Scene>(&read(path)?).map_err(|e| format!("{path}: {e}"))?
        }
        None => default_scene(),
    };
    let out = args.get(1);

    // **`--at <value>` picks the surface a field becomes**, for the two writers that write
    // geometry. Without it they export the boundary of the cells that hold a value, which is
    // what they have always written and is a picture of the grid as much as of the object; with
    // it they export where the field reaches that number, which is the question a field is
    // usually asked.
    //
    // The whole tail is matched, as `verify` matches its own: `run s.json out.gltf --at`
    // silently ignoring a missing number would export a different picture than the one typed.
    let surfaces = match &args[2.min(args.len())..] {
        [] => pantometry::view::mesh::Surfaces::Boundary,
        [flag, value] if flag == "--at" => match value.parse::<f64>() {
            Ok(level) if level.is_finite() => pantometry::view::mesh::Surfaces::At(level),
            _ => {
                eprintln!("--at takes a number, not {value:?}");
                std::process::exit(1);
            }
        },
        rest => {
            eprintln!("run takes a scene, an output and optionally --at <value>, not {rest:?}");
            std::process::exit(1);
        }
    };

    // **The shapes the scene designed, for the writers that draw geometry.** A run is the
    // simulation's *output* and an STL is its input, so the mesh is not in the run at all and the
    // exporters are handed it here — see `mesh::Designed` for the three ways of putting it in the
    // run instead and why each is worse.
    //
    // Read through `editor-core` because that is where the reader already lives and the editor's
    // viewport is its other caller. It needs nothing from the editor and `pantometry-world` would
    // be the tidier home; moving it is a refactor rather than part of this.
    let drawing = pantometry::view::mesh::Drawing::of(surfaces).and(
        editor_core::designed(&scene, &Beside::of(&beside))
            .into_iter()
            .map(|m| pantometry::view::mesh::Designed {
                // The site, `bracket/parts[0]`, which is the string a rasterisation finding
                // already carries — so a loss printed by `--check` names the node in the file.
                name: m.site,
                domain: m.name,
                place: m.place,
                surface: pantometry::view::mesh::mesh_surface(&m.triangles, 0),
            })
            .collect(),
    );

    println!("{}", scene.title);
    println!(
        "  {} domain(s), {:.3} s in {} frames, drift budget {:.0e}",
        scene.domains.len(),
        scene.duration_s,
        scene.frames,
        scene.conservation_tolerance
    );

    let mut world = build(scene, &beside)?;
    let frames = match world.run() {
        Ok(frames) => frames,
        // The whole reason to use this library: a run that stopped conserving says which
        // quantity and by how much, instead of quietly drawing something plausible.
        Err(v) => {
            eprintln!(
                "\nthe audit stopped the run at t = {:.4} s",
                world.time().to_si()
            );
            eprintln!("  {v}");
            std::process::exit(1);
        }
    };

    // A row per *domain*, not per panel. A domain with nothing to draw used to print no line
    // at all, so a scene of two coupled domains reported one row and looked complete — and a
    // scene where every domain was undrawable printed a header, a zero-byte SVG and exit 0.
    // A gap a reader can see beats an absence they cannot.
    let last = &frames[frames.len() - 1];
    for spec in &world.scene().domains {
        let Some(panel) = last.panels.iter().find(|p| p.name == spec.name()) else {
            // A network has no field on purpose — a conductance is not a distance — but the
            // number it exists to produce is the *drop across a joint*, and "not drawn" reports
            // none of it. The picture is not the only output.
            if let Some(net) = world.simulation().domain_as::<ThermalNetwork>(spec.name()) {
                let nodes: Vec<_> = net.handles().collect();
                println!("  {:<14} {:<12} node temperatures", spec.name(), "network");
                for (i, (node, label)) in nodes.iter().enumerate() {
                    // The drop against the previous node, which is the number a network exists
                    // to give and the one a single lumped mass cannot: it reports the housing
                    // and the winding as one temperature.
                    let drop = match i.checked_sub(1).map(|j| nodes[j]) {
                        Some((up, up_label)) => format!(
                            ",  {:.2} K below {up_label}",
                            net.temperature(up).to_si() - net.temperature(*node).to_si()
                        ),
                        None => String::new(),
                    };
                    println!(
                        "    {:<12} {:>8.2} C{}",
                        label,
                        net.temperature(*node).to_si() - 273.15,
                        drop
                    );
                }
                continue;
            }
            println!(
                "  {:<14} {:<12} no field and no bodies — not drawn",
                spec.name(),
                "—"
            );
            continue;
        };
        let shape = match panel.grid() {
            Some((nx, ny, 1)) => format!("{nx} x {ny}"),
            Some((nx, ny, nz)) => format!("{nx} x {ny} x {nz}"),
            None => format!("{} bodies", panel.values().len()),
        };
        // The run-wide extremum beside the final value. The final value alone cannot tell a
        // ball that bounced half a metre from one that never moved: both end at zero.
        let now = panel.values().iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let over_run = frames
            .iter()
            .flat_map(|f| f.panels.iter().filter(|p| p.name == spec.name()))
            .flat_map(|p| p.values().iter())
            .fold(0.0f64, |m, v| m.max(v.abs()));
        // **Four decimal places throws away anything small, and two shipped scenes are small.**
        // `15-a-hot-spot-in-a-block` reports an elastic displacement and
        // `31-a-protein-shaking-at-body-temperature` a residue's fluctuation; both are real
        // motions of around `1e-11 m` and both printed `0.0000 now, 0.0000 peak`, which reads as
        // "nothing moved" about a run in which something did. SI is the unit and the number is
        // the number, so the line changes notation rather than scale, and only when fixed point
        // would have discarded the value entirely.
        // `{:.4}` rounds anything under `5e-5` to `0.0000`, so the threshold is where the number
        // is **discarded** rather than merely shortened: `9.759e-4` printing as `0.0010` is two
        // significant figures and is left alone. Each of the pair is judged on its own, because
        // the bouncing ball's line is `3.441e-14 now, 2.8603 peak` and the whole point of it is
        // that those differ by fourteen orders.
        let discarded = |v: f64| v != 0.0 && v.abs() < 1e-4;
        let show = |v: f64| {
            if discarded(v) {
                format!("{v:.3e}")
            } else {
                format!("{v:.4}")
            }
        };
        println!(
            "  {:<14} {:<12} |{}| {} now, {} peak over the run",
            panel.name,
            shape,
            panel.unit,
            show(now),
            show(over_run)
        );
    }

    // **A fatigue life, where a structure asked for one**, every cycle it read and the life the
    // last gives. Not a reading in the frames: until a cycle has ended there is nothing to read,
    // and a column that appeared at the end of the first cycle would move every value after it.
    for f in world.fatigue() {
        println!("{f}");
    }

    // The asset to write is chosen by the extension, not by a flag.
    //
    // A run has several shapes and only one of them is a picture. A field is a raster, a body is
    // a point in space, and a source is a number over time — and for eight of the fourteen
    // shipped scenes at least one domain is that last thing, which the SVG could not draw at
    // all. `.csv` is the asset those domains always had and nothing collected.
    //
    // Extension rather than `--format` because the caller is already naming the file, and two
    // ways to say the same thing is one way to disagree with yourself.
    match out {
        Some(path) => {
            let ext = std::path::Path::new(path)
                .extension()
                .and_then(|e| e.to_str())
                .unwrap_or("")
                .to_ascii_lowercase();
            match ext.as_str() {
                "svg" => {
                    let svg = filmstrip(&world.scene().title, &frames, 6);
                    // A zero-byte file used to be written and reported as "0 KiB" — which a
                    // legitimate 937-byte strip also reports, so the one number on the line
                    // could not tell them apart. Bytes now, and an empty picture is refused
                    // rather than saved.
                    if svg.is_empty() {
                        eprintln!(
                            "\nnothing to draw: none of the {} domain(s) has a field or bodies. \
                             Try a .csv, which every domain can fill.",
                            world.scene().domains.len()
                        );
                        std::process::exit(1);
                    }
                    write(path, &svg)?;
                    println!("  wrote {path} ({} bytes, filmstrip)", svg.len());
                }
                "csv" => {
                    let csv = readings_csv(&frames);
                    write(path, &csv)?;
                    println!(
                        "  wrote {path} ({} bytes, {} columns over {} rows)",
                        csv.len(),
                        frames.first().map_or(0, |f| f.readings.len()),
                        frames.len()
                    );
                }
                "html" => {
                    // The report draws the design over the volume render, which is the one card
                    // where a designed part has cells to be over.
                    let page = html_with(world.scene().title.as_str(), &frames, &drawing);
                    write(path, &page)?;
                    println!(
                        "  wrote {path} ({} bytes, a report that opens in a browser)",
                        page.len()
                    );
                }
                "gltf" => {
                    // The last frame, because glTF is geometry and not an animation: it moves
                    // node transforms and morph targets, and a field whose values change is
                    // neither. The frames themselves are what `.json` is for.
                    let Some(last) = frames.last() else {
                        eprintln!(
                            "
nothing to export: the run produced no frames"
                        );
                        std::process::exit(1);
                    };
                    let out =
                        pantometry::view::gltf_with(world.scene().title.as_str(), last, &drawing);
                    for note in &out.skipped {
                        println!("  not exported: {note}");
                    }
                    // The choices, not only the omissions. A sphere has a radius that no body set
                    // carries, a subsampled surface is a coarser object than the one that ran, and
                    // the colour scale here is one frame's where every other view's is the run's.
                    // A reader who is not told is a reader who assumes otherwise.
                    for note in &out.notes {
                        println!("  note: {note}");
                    }
                    if out.document.contains("\"nodes\":[]") {
                        eprintln!(
                            "\nnothing in this scene is geometry, so the file would open \
                             empty. Try .html or .csv."
                        );
                        std::process::exit(1);
                    }
                    write(path, &out.document)?;
                    println!(
                        "  wrote {path} ({} bytes, geometry for Blender, three.js or a USD tool)",
                        out.document.len()
                    );
                }
                "usda" | "usd" => {
                    // **The whole run, not one frame.** USD has time samples on any attribute, so
                    // a field's colours animate and a body's positions animate, which is exactly
                    // what glTF cannot express and why `.gltf` above takes the last frame only.
                    let out = pantometry::view::usda_with(
                        world.scene().title.as_str(),
                        &frames,
                        &drawing,
                    );
                    for note in &out.skipped {
                        println!("  not exported: {note}");
                    }
                    for note in &out.notes {
                        println!("  note: {note}");
                    }
                    write(path, &out.document)?;
                    println!(
                        "  wrote {path} ({} bytes, {} frames on the timeline). Open it with \
                         `usdview {path}`, or in Omniverse, Houdini or Maya; `usdcat -o out.usdc \
                         {path}` if a pipeline wants the binary crate",
                        out.document.len(),
                        frames.len()
                    );
                }
                "vtm" | "pvd" => {
                    // **The field's numbers, not a picture of them**, for ParaView. `.vtm` is the
                    // last frame, as `.gltf` is; `.pvd` is every frame on ParaView's time slider.
                    // Either way the datasets go in a directory named for the file and beside it,
                    // `out.pvd` and `out/`, which is where the index's relative paths point.
                    let file = std::path::Path::new(path);
                    let dir = file
                        .file_stem()
                        .and_then(|s| s.to_str())
                        .filter(|s| !s.is_empty())
                        .ok_or_else(|| format!("{path}: no file name to name its directory by"))?;
                    let (index, files, skipped, notes) = if ext == "pvd" {
                        let s = pantometry::view::vtk_series(&frames, dir);
                        (s.collection, s.files, s.skipped, s.notes)
                    } else {
                        let Some(last) = frames.last() else {
                            eprintln!("\nnothing to export: the run produced no frames");
                            std::process::exit(1);
                        };
                        let w = pantometry::view::vtk(last, dir);
                        (w.index, w.datasets, w.skipped, w.notes)
                    };
                    for note in &skipped {
                        println!("  not exported: {note}");
                    }
                    for note in &notes {
                        println!("  note: {note}");
                    }
                    let datasets = files.iter().filter(|d| !d.file.ends_with(".vtm")).count();
                    if datasets == 0 {
                        eprintln!(
                            "\nnothing in this scene has a field, bodies or geometry, so ParaView \
                             would open nothing. Try .csv, which every domain can fill."
                        );
                        std::process::exit(1);
                    }
                    let beside = file.parent().unwrap_or(std::path::Path::new(""));
                    let mut bytes = index.len();
                    for d in &files {
                        let at = beside.join(&d.file);
                        if let Some(parent) = at.parent() {
                            std::fs::create_dir_all(parent)
                                .map_err(|e| format!("{}: {e}", parent.display()))?;
                        }
                        std::fs::write(&at, &d.document)
                            .map_err(|e| format!("{}: {e}", at.display()))?;
                        bytes += d.document.len();
                    }
                    write(path, &index)?;
                    println!(
                        "  wrote {path} and {datasets} dataset(s) in {} ({bytes} bytes{}). Open \
                         it in ParaView or VisIt",
                        beside.join(dir).display(),
                        if ext == "pvd" {
                            format!(", {} frames on the time slider", frames.len())
                        } else {
                            ", the last frame".to_string()
                        }
                    );
                }
                "json" => {
                    let json = to_json(world.scene().title.as_str(), &frames);
                    write(path, &json)?;
                    println!(
                        "  wrote {path} ({} bytes, {} frames)",
                        json.len(),
                        frames.len()
                    );
                }
                other => {
                    eprintln!(
                        "\ndon't know how to write {other:?}. Known: .html a report, .svg a \
                         filmstrip, .csv every domain's scalars over time, .json the frames \
                         themselves, .gltf the last frame's geometry, .usda the whole run as USD, \
                         .vtm the last frame's fields for ParaView, .pvd every frame's."
                    );
                    std::process::exit(1);
                }
            }
        }
        None => {
            println!("  name an output file: .html, .svg, .csv, .json, .gltf, .usda, .vtm or .pvd")
        }
    }
    Ok(())
}

/// A room ringing in its (1,1) mode, which is the cheapest scene that is worth looking at.
fn default_scene() -> Scene {
    serde_json::from_str(
        r#"{
  "title": "a small room ringing in its (1,1) mode",
  "schedule": "multirate",
  "duration_s": 0.02,
  "frames": 11,
  "conservation_tolerance": 1e-6,
  "domains": [
    { "kind": "room", "name": "room", "width_m": 4.4, "height_m": 3.1,
      "cells_across": 61,
      "release": { "as": "mode", "nx": 1, "ny": 1, "amplitude_pa": 1.0 } }
  ]
}"#,
    )
    .expect("the built-in scene parses")
}
