//! Edit a pantometry scene beside a 3D view of it — and leave it open while a script does the
//! editing.
//!
//! ```text
//! cargo run --release                 # opens on the built-in room
//! cargo run --release -- scene.json   # opens on a file
//! ```
//!
//! The left pane is the scene's JSON, checked as you type with the same two steps
//! `pantometry check` runs; a parse error is shown with its `line:column`. The viewport
//! draws every placed extent as a wireframe — live, from the text, before anything runs — and
//! **Run** streams the run in as it computes: each frame appears when it is captured, the
//! slider grows, and **stop** ends a long run between frames. **Verify** runs the battery
//! from `pantometry-world verify` and shows the same report the CLI prints.
//!
//! # The live loop
//!
//! With **watch file** on (it is on by default), the editor polls the file's modified time
//! and reloads when something else writes it — a script, an agent, another editor. With
//! **run on change** on as well, the reload runs the scene, so the loop
//! `script writes → editor rechecks → runs → draws` closes with no hand on the window.
//! An in-flight run is stopped and superseded when the file changes again, so the picture
//! converges on the latest text rather than queueing history.
//!
//! One rule keeps that honest: **unsaved edits in the pane are never clobbered.** If the pane
//! is dirty and the disk changes, the status line says so, loudly, and the disk's version
//! waits for an explicit `load`. The alternative silently discards somebody's typing, and
//! which of the two writers meant it is not the editor's call to make.
//!
//! Drag to rotate, scroll to zoom, and the camera is `viewer-core`'s — the same fit, the same
//! projection, the same clamps, because that arithmetic has been wrong here before and is not
//! being written a third time.
//!
//! # The two halves, kept apart
//!
//! ARCHITECTURE.md's platform rules: the authoring half is the composition root and may name
//! domains; the inspection half dispatches on the shape of the data. This file is the shell
//! over both and holds neither — authoring machinery lives in `editor-core`, and everything
//! painted below is painted from a *shape* (a box, points, paths, a reading) with the domain
//! name used only as a label. A domain added next year is drawn by the code below unchanged.

use crate::render;
use editor_core::Beside;
use eframe::egui;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc, Mutex};
use std::time::{Duration, Instant, SystemTime};

/// The editor window's size in points, and the size `--ui-dump` lays a frame out at unless told
/// otherwise.
///
/// **One number in one place.** It was `[1500.0, 950.0]` here and `1500.0` and `950.0` in
/// `main.rs`, and `docs/editor.png` agrees with `docs/editor.txt` only while those agree: the
/// picture is this window and the caption is that default, and the guard regenerates the caption
/// at the default whatever the picture was taken at.
pub const WINDOW: [f32; 2] = [1500.0, 950.0];

/// What the window is called, before the file and its state are added to it.
const WINDOW_TITLE: &str = "pantometry editor";

/// `pantometry edit [scene.json] [--run]`.
pub fn run(args: &[String]) -> i32 {
    match open(args) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("editor: {e}");
            1
        }
    }
}

fn open(passed: &[String]) -> eframe::Result {
    // `--run` starts the run on load, so `pantometry edit scene.json --run` opens on the picture
    // rather than on three clicks. Written because there was no way to *see* the shaded viewport
    // without a human at the keyboard, which made a rendering change unverifiable.
    //
    // The arguments come from the dispatcher, not from `std::env` — this is a subcommand now, and
    // reading the process's own arguments here would see `edit` as a filename.
    //
    // `--results TAB` opens the results panel on that tab, which is the same door `--ui-dump`
    // has, so a screenshot of a tab and a caption of it are of one frame. `--select PATH` is the
    // same again for a row of the tree: a cooled face selected is the view naming its faces.
    let mut path = None;
    let mut run_at_once = false;
    let mut tab = None;
    let mut select: Option<String> = None;
    let mut section: Option<viewer_core::Section> = None;
    let mut args = passed.iter();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--run" => run_at_once = true,
            // Refused twice, as `--ui-dump` refuses a flag given twice: one of two winning is a
            // window on a tab nobody asked for.
            "--results" if tab.is_some() => {
                eprintln!("pantometry edit: --results was given twice");
                std::process::exit(2);
            }
            "--results" => {
                let word = args.next();
                match word.and_then(|w| crate::results::Tab::named(w)) {
                    Some(t) => tab = Some(t),
                    None => {
                        let names: Vec<&str> =
                            crate::results::Tab::ALL.iter().map(|t| t.label()).collect();
                        eprintln!(
                            "pantometry edit: --results takes one of {}; got {}",
                            names.join(", "),
                            word.map_or("nothing", String::as_str)
                        );
                        std::process::exit(2);
                    }
                }
            }
            "--select" if select.is_some() => {
                eprintln!("pantometry edit: --select was given twice");
                std::process::exit(2);
            }
            "--select" => match args.next().filter(|p| p.starts_with('/')) {
                Some(p) => select = Some(p.clone()),
                None => {
                    eprintln!(
                        "pantometry edit: --select takes a row's path, such as /domains/bracket"
                    );
                    std::process::exit(2);
                }
            },
            "--section" if section.is_some() => {
                eprintln!("pantometry edit: --section was given twice");
                std::process::exit(2);
            }
            // Opens cut, which is how the shaded pass's cut is looked at without a hand on the
            // menu: with `PANTOMETRY_VIEWPORT_SHOT`, the pixels the pass wrote.
            "--section" => match args.next().and_then(|w| viewer_core::Section::read(w)) {
                Some(s) => section = Some(s),
                None => {
                    eprintln!(
                        "pantometry edit: --section takes an axis and millimetres, such as z,6 or -x,2.5"
                    );
                    std::process::exit(2);
                }
            },
            other if other.starts_with('-') => {
                eprintln!("pantometry edit: unknown option {other}");
                eprintln!(
                    "usage: pantometry edit [scene.json] [--run] [--results TAB] [--select PATH] \
                     [--section [-]AXIS,MM]"
                );
                std::process::exit(2);
            }
            other => path = Some(other.to_string()),
        }
    }
    eframe::run_native(
        WINDOW_TITLE,
        eframe::NativeOptions {
            // **Big enough that the viewport exists.** Three side panels have minimum widths, and a
            // side `Panel` is served before the `CentralPanel` is — so on the default 533-point
            // window the outliner, the text and the inspector took all of it and the paint callback
            // was handed a rect of **zero width**. It drew nothing, correctly, and looked exactly
            // like a renderer that did not work.
            viewport: egui::ViewportBuilder::default().with_inner_size(WINDOW),
            ..eframe::NativeOptions::default()
        },
        Box::new(move |cc| {
            // **No Ctrl+Q.** egui 0.34 began closing the window on it by default. This editor has
            // no "save first?" prompt — its rule is that unsaved edits are never clobbered — so a
            // key that drops the pane with nothing said would be a new way to lose them, arrived
            // with a dependency bump. Closing the window is still the window's own control.
            cc.egui_ctx.options_mut(|o| o.quit_shortcuts.clear());
            // **No file named means no file open.** It used to mean the built-in scene, which is
            // an answer to a question nobody asked: somebody who typed `pantometry edit` either
            // has a scene somewhere or wants to make one, and both of those are on the start
            // screen. `App::new(None)` still builds the built-in scene underneath, so `New
            // project` has something to hand back and the fields are all populated.
            let mut app = App::for_window(path, crate::start::list_file().as_deref());
            app.run_at_once = run_at_once;
            app.results.tab = tab;
            app.section = section;
            // A path the tree does not have is the settings pane saying so, on screen.
            if select.is_some() {
                app.selected = select;
            }
            Ok(Box::new(app))
        }),
    )
}

/// What a background job sent back.
enum Job {
    /// One captured frame to append, or the settled whole run — see [`editor_core::Streamed`].
    Frames(editor_core::Streamed),
    /// How the streaming run ended — finished or stopped, with what it ran and captured — or the
    /// violation that refused it.
    RunEnded(Result<Box<editor_core::Ran>, String>),
    /// The battery's rendered report and its findings count, or why it could not start.
    Verified(Result<(String, usize), String>),
    /// One value of a sweep, run — see [`crate::sweeping`].
    Swept(editor_core::sweep::Point),
    /// The sweep is over: every value ran, or it was stopped between two.
    SweepEnded,
}

/// Where the shaded pass actually puts a run's geometry, in world metres.
///
/// The `--drawn-extent` subcommand's whole body, and the only headless way to ask the editor's
/// viewport what it drew. `batches` is a method on `App`, `App::new` needs no window -- which is
/// what `--layout-at` already relies on -- and `Batch::positions` is framing-local, so multiplying
/// by the span and adding the centre puts it back in metres.
///
/// **Why a number and not a picture.** Six places in `batches` turn a run panel into geometry and
/// each has to apply `Panel::place`; five of six would look completely fine on any scene that
/// states no pose, which is all but one of them. A missed site collapses that panel onto the
/// origin, and the box below is what says so.
///
/// The two batches are reported apart on purpose. The lines carry the *scene's* boxes, which
/// `editor-core` has always placed correctly, so they would span the assembly even with every run
/// panel drawn at the origin -- and a single combined box would hide exactly the defect this
/// exists to catch.
pub fn drawn_extent(scene: Option<String>, run_path: &str) -> Result<String, String> {
    let mut app = App::new(scene);
    let text = std::fs::read_to_string(run_path).map_err(|e| format!("{run_path}: {e}"))?;
    let run = viewer_core::Run::from_json(&text)?.in_celsius();
    app.run = Some(RunView {
        run,
        frame: 0,
        playing: false,
        last_step: None,
        partial: false,
    });

    let world = app.world().unwrap_or([-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]);
    let framing = viewer_core::Framing::of(world);
    let ([solid, lines, _], _, _) = app.batches(&framing);

    let box_of = |b: &render::Batch| {
        if b.positions.is_empty() {
            return None;
        }
        let mut lo = [f64::MAX; 3];
        let mut hi = [f64::MIN; 3];
        for v in b.positions.as_chunks::<3>().0 {
            for a in 0..3 {
                // `Framing::local` subtracts the centre and divides by the span; this is that,
                // backwards.
                let w = v[a] as f64 * framing.span + framing.centre[a];
                lo[a] = lo[a].min(w);
                hi[a] = hi[a].max(w);
            }
        }
        Some([lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]])
    };
    let say = |b: Option<[f64; 6]>| match b {
        Some(v) => format!(
            "[{:.6} {:.6} {:.6} {:.6} {:.6} {:.6}]",
            v[0], v[1], v[2], v[3], v[4], v[5]
        ),
        None => "empty".to_string(),
    };
    Ok(format!(
        "world={} solid={} lines={}",
        say(Some(world)),
        say(box_of(&solid)),
        say(box_of(&lines))
    ))
}

/// A drag `--ui-dump` makes: from, to, and whether Shift is held throughout.
pub type DumpDrag = ((f32, f32), (f32, f32), bool);

/// Which state to build the frame in.
///
/// **A struct because the doors kept arriving.** Each field is a state the window can reach and a
/// frame built from nothing cannot: a scene chosen rather than opened, a menu opened by a click, a
/// run that only exists after a thread has reported, a level that only exists after a run. Passed
/// as eight arguments this tripped `clippy::too_many_arguments`, which was right — and named
/// fields at the call site say which `true` is which, where four bare booleans in a row do not.
pub struct Dump {
    /// The scene to open, or `None` for the start screen.
    pub path: Option<String>,
    /// Window width in points.
    pub width: f32,
    /// Window height in points.
    pub height: f32,
    /// Open on the New-project chooser with these kinds ticked.
    pub choosing: Option<Vec<String>>,
    /// Send a press and a release at each of these, in order.
    ///
    /// One opens a menu, which is what it was for. Two is the smallest thing that can show a
    /// state change survived leaving a screen: `Back` then `Custom…`, with the state in
    /// between on neither screen.
    pub click: Vec<(f32, f32)>,
    /// Press at the first point, walk to the second across several frames, and release there.
    ///
    /// **A click cannot stand in for a drag.** The asset panel's rows are drag sources and the
    /// viewport is the drop zone, and egui decides a press is a drag only once the pointer has
    /// moved past a threshold with the button held — then carries the payload until a release
    /// over the zone. One frame holding a press and a release at one point is none of that, so
    /// until this existed the drop path was code nothing here could reach.
    ///
    /// The third member holds Shift down throughout, which is how the view is drawn on rather than
    /// turned: a patch on a face, a box, a line.
    pub drag: Vec<DumpDrag>,
    /// Leave the pointer here with no button pressed, after every click and drag: the readout of
    /// what is under it is drawn only while the pointer is over the view.
    pub hover: Option<(f32, f32)>,
    /// Run the scene first, so everything that only exists after a run does.
    pub ran: bool,
    /// Run, then turn the isosurface on at its default level.
    pub iso: bool,
    /// Draw only the selection.
    pub solo: bool,
    /// Expand this area of the New-project screen, which is where its pictures are.
    pub open: Option<usize>,
    /// Show the kinds screen even with nothing ticked, which is what `Custom…` opens on.
    pub custom: bool,
    /// Run the scene *after* the clicks and drags, so a scene a click opened can be run.
    ///
    /// `ran` runs before any input, which is right for a file named on the command line and
    /// cannot reach a preset: a preset only exists once its tile is clicked. So the editor
    /// handing a run the preset's own files was a change no dump could see.
    pub run_after: bool,
    /// Show the middle pane's Source tab — the scene's text — rather than its settings form.
    pub source: bool,
    /// Select this row of the tree, so the settings pane is its form.
    pub select: Option<String>,
    /// Open the results panel on this tab rather than the one it chooses for itself.
    pub results: Option<crate::results::Tab>,
    /// Sweep this, `NAME=5,10,20`, in the sweep window, run before the frame is built — the
    /// window's own sweep, synchronously, as `ran` is the run button's.
    pub sweep: Option<String>,
    /// Look from this azimuth and elevation, in radians, before the first frame — so before the
    /// view is fitted, as a scene opened and then turned would be after Fit view.
    ///
    /// For a test that needs a face the opening view does not show: the module's cooled face is
    /// its bottom, and the view every scene opens on is from above since the camera stopped
    /// drawing a mirror image with `y` up.
    pub camera: Option<(f64, f64)>,
    /// Cut the picture by this section plane — see [`viewer_core::Section::read`] for how it is written.
    pub section: Option<viewer_core::Section>,
    /// Paint the frame reported as well, shaded pass and all, and write it here as a PPM. A pixel
    /// is a point.
    pub pixels: Option<String>,
}

/// Why there is no frame.
pub enum Refused {
    /// What was asked for could not be done.
    Asked(String),
    /// This machine has no OpenGL 3.3 to paint with. Not a defect in the frame, so it is told
    /// apart: a test skips on it, or does not.
    NoGl(String),
}

impl From<String> for Refused {
    fn from(why: String) -> Refused {
        Refused::Asked(why)
    }
}

/// The textures every frame so far has handed over, the font's among them.
///
/// The frame that is painted is the last, and its letters were sent with whichever frame first used
/// them. egui panics, in a debug build, on textures dropped without being applied: right for a
/// window and wrong for a dump, which is only read unless `--pixels` asks.
#[derive(Default)]
struct Atlas(egui::TexturesDelta);

impl Atlas {
    fn keep(&mut self, frame: egui::FullOutput) {
        self.0.append(frame.textures_delta);
    }
}

impl Drop for Atlas {
    fn drop(&mut self) {
        self.0.clear();
    }
}

/// A picture, `[r, g, b]` a pixel with the top row first, as a PPM.
fn write_picture(to: &str, size: [u32; 2], pixels: &[[u8; 3]]) -> Result<(), String> {
    let mut out = format!("P6\n{} {}\n255\n", size[0], size[1]).into_bytes();
    out.extend(pixels.iter().flatten());
    std::fs::write(to, out).map_err(|e| format!("{to}: {e}"))
}

/// One frame of the editor's interface, as text: every string it drew and where.
///
/// The `--ui-dump` subcommand's whole body, in the pattern `--layout-at` set. `App::new` needs no
/// window and `App::ui` needs no `eframe::Frame`, so a frame can be built, laid out and read
/// without a display — and the shaded viewport, which does need a GPU, arrives as a
/// `Shape::Callback` that is recorded, and run only when [`Dump::pixels`] asks for the picture.
///
/// # Two passes, and the second is the one reported
///
/// egui settles: a panel's width, a scroll area's extent and a menu's size can depend on what the
/// previous frame measured. One pass reports a layout mid-settle. Two is what the interaction
/// model needs and what a reader sees.
///
/// # Why text and rects rather than pixels
///
/// A screenshot answers "does it look right" only to somebody looking. This answers the questions
/// a test can hold: **is the control there at this width**, **was the label elided**, **is the
/// error where a reader will find it**. Elision is exact rather than inferred — egui ends a
/// truncated galley with `…`, so a label that did not fit says so in its own text.
///
/// # A refused run is an `Err`, not a frame
///
/// It used to be a one-line `String`, printed with exit code 0, so a caller had to know what the
/// string looked like before it could tell a refusal from a frame. `take.ps1` did not know, and
/// would have written `the run refused: …` over a figure's caption and printed `wrote`.
/// `--ui-dump` now prints the refusal to stderr and exits 1.
pub fn ui_dump(asked: Dump) -> Result<String, Refused> {
    let Dump {
        path,
        width,
        height,
        choosing,
        click,
        drag,
        hover,
        ran,
        iso,
        solo,
        open,
        custom,
        run_after,
        source,
        select,
        results,
        sweep,
        camera,
        section,
        pixels,
    } = asked;
    // The same two doors the window opens by, so what this reports is what a person would see.
    let mut app = App::launch(path);
    app.dumping = true;
    if let Some((azimuth, elevation)) = camera {
        app.camera.azimuth = azimuth;
        // Clamped only by the width of an `f32`: the flag reads one, and `π/2` as an `f32` is
        // 4e-8 past the `f64` one, which would turn the view upside down by that much.
        app.camera.elevation =
            elevation.clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
    }
    app.section = section;
    // And the third, which a window reaches by clicking New project. Without it the chooser is
    // the one screen this hook cannot see, which is the position the whole editor was in.
    if let Some(ticked) = choosing {
        app.start = true;
        // **The two screens, reached the way a person reaches them.** `--new` with nothing named
        // is what New project opens on: the shipped scenes, by what they are a simulation of.
        // Naming kinds is the screen behind `Custom…`, which is where a set of them can be ticked.
        app.picking = ticked.is_empty() && !custom;
        app.choosing = Some(ticked.into_iter().collect());
        // The tiles only exist once an area is expanded, and a frame built from nothing has all
        // fourteen shut. Without this the one screen carrying pictures is the one screen this hook
        // cannot see, which is the position the whole editor was in.
        app.area = open;
    }
    if ran {
        if let Err(e) = app.run_here() {
            return Err(format!("the run refused: {e}").into());
        }
    }
    if iso {
        // The same thing the menu's checkbox does: open at the middle of the run's scale,
        // because a level outside the range draws nothing.
        app.iso = app.iso_default();
    }
    // The same thing the outliner's checkbox does. A door rather than a click, because the state
    // worth looking at is solo *with the outliner not on screen*, and the checkbox is in the
    // outliner: there is no width at which a click can reach it and leave it hidden.
    app.solo = solo;
    app.source = source;
    app.results.tab = results;
    if let Some(path) = select {
        let frame = app.run.as_ref().map_or(0, |v| v.frame);
        let tree = editor_core::tree(&app.checked, app.run.as_ref().map(|v| &v.run), frame);
        if tree.find(&path).is_none() {
            let rows: Vec<&str> = tree.nodes.iter().map(|n| n.path.as_str()).collect();
            return Err(format!("--select: no row {path} in this scene; it has {rows:?}").into());
        }
        app.reveal(&path);
        app.selected = Some(path);
    }
    if let Some(spec) = sweep {
        let (p, values) =
            editor_core::sweep::asked(&app.text, &spec).map_err(|e| format!("--sweep: {e}"))?;
        app.sweeping.set(&p, &values);
        app.sweeping.started(p.clone(), values.len());
        let stop = AtomicBool::new(false);
        app.sweeping.points = editor_core::sweep::run_all(
            &app.text,
            &p.pointer,
            &values,
            &app.files(),
            &stop,
            |_, _| {},
        );
    }
    let ctx = egui::Context::default();
    let mut atlas = Atlas::default();
    let input = || egui::RawInput {
        screen_rect: Some(egui::Rect::from_min_size(
            egui::Pos2::ZERO,
            egui::vec2(width, height),
        )),
        ..Default::default()
    };
    atlas.keep(ctx.run_ui(input(), |ui| app.ui(ui)));
    // **A click, when one is asked for.** A menu's items live inside a closed menu, so a frame
    // built without input can see six menu titles and nothing under them — which made "this
    // command still has a home in a menu" a claim no test could reach. A press and a release at
    // a point is the smallest input that opens one, and egui needs the frame after to lay the
    // opened menu out.
    // **In order, because a state change needs two of them to be seen.** One click was enough to
    // open a menu, which is what this was written for. It is not enough to check that leaving a
    // screen and coming back kept anything: `Back` and then `Custom...` is two, and the state
    // between them is not on either screen.
    for &(x, y) in &click {
        let at = egui::pos2(x, y);
        let press = |down| egui::Event::PointerButton {
            pos: at,
            button: egui::PointerButton::Primary,
            pressed: down,
            modifiers: egui::Modifiers::default(),
        };
        let mut with_click = input();
        with_click.events = vec![egui::Event::PointerMoved(at), press(true), press(false)];
        atlas.keep(ctx.run_ui(with_click, |ui| app.ui(ui)));
        atlas.keep(ctx.run_ui(input(), |ui| app.ui(ui)));
    }
    // **A drag, frame by frame**, after the clicks and in the order given. The press lands on the
    // source; twelve moves carry it to the target, each its own frame, which is well past egui's
    // six-point threshold for deciding a press is a drag; the release is its own frame over the
    // target; and one more frame lets whatever the drop changed be laid out and reported.
    for &((x0, y0), (x1, y1), shift) in &drag {
        let (from, to) = (egui::pos2(x0, y0), egui::pos2(x1, y1));
        // Shift down before the press and up after the release, which is what a person holding
        // the key sends: egui 0.37 keeps the modifiers a `ModifiersChanged` last said, and the
        // button events carry their own.
        let modifiers = egui::Modifiers {
            shift,
            ..Default::default()
        };
        let button = |at, down| egui::Event::PointerButton {
            pos: at,
            button: egui::PointerButton::Primary,
            pressed: down,
            modifiers,
        };
        let mut press = input();
        press.events = vec![
            egui::Event::ModifiersChanged(modifiers),
            egui::Event::PointerMoved(from),
            button(from, true),
        ];
        atlas.keep(ctx.run_ui(press, |ui| app.ui(ui)));
        const STEPS: usize = 12;
        for step in 1..=STEPS {
            let at = from + (to - from) * (step as f32 / STEPS as f32);
            let mut moved = input();
            moved.events = vec![egui::Event::PointerMoved(at)];
            atlas.keep(ctx.run_ui(moved, |ui| app.ui(ui)));
        }
        let mut release = input();
        release.events = vec![egui::Event::PointerMoved(to), button(to, false)];
        atlas.keep(ctx.run_ui(release, |ui| app.ui(ui)));
        let mut after = input();
        after.events = vec![egui::Event::ModifiersChanged(egui::Modifiers::default())];
        atlas.keep(ctx.run_ui(after, |ui| app.ui(ui)));
    }
    // **A sweep a click started is waited for**, and drained the way the editor drains it, a
    // point at a time through `poll_jobs`. `App::ui` does not poll — `logic` does, on a window's
    // clock — so the window's own Run sweep button started a thread no frame here would read, and
    // only the synchronous `--sweep` door could be tested. Only a sweep: a run or a verify a click
    // starts is left as it was, which is what every dump before this one was built against.
    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(300);
    while app
        .busy
        .as_ref()
        .is_some_and(|(label, _)| *label == "sweeping")
    {
        app.poll_jobs();
        if std::time::Instant::now() > deadline {
            return Err(String::from("the sweep a click started had not ended after 300 s").into());
        }
        std::thread::sleep(std::time::Duration::from_millis(5));
    }
    if !app.sweeping.points.is_empty() {
        atlas.keep(ctx.run_ui(input(), |ui| app.ui(ui)));
    }
    if let Some((x, y)) = hover {
        let mut over = input();
        over.events = vec![egui::Event::PointerMoved(egui::pos2(x, y))];
        // **Half a second after the last click**, which is about what it takes a hand to go from
        // a menu's title to an item in it. egui shows no tooltip while the last click is more
        // recent than the last move plus 0.1 s, and at a sixtieth of a second a frame the hover
        // after a `--click` was 0.03 s behind it — so no tooltip inside a menu was a claim a dump
        // could read.
        if !click.is_empty() {
            over.time = Some(ctx.input(|i| i.time) + 0.5);
        }
        atlas.keep(ctx.run_ui(over, |ui| app.ui(ui)));
        // **And held there**, past egui's tooltip delay. Every frame here is a sixtieth of a second
        // after the last, so a hover was half a second short of any tooltip, and what a form's
        // label says on hover — the key as the file spells it — was a claim no dump could read.
        let mut held = input();
        held.time = Some(ctx.input(|i| i.time) + 1.0);
        atlas.keep(ctx.run_ui(held, |ui| app.ui(ui)));
    }
    if run_after {
        if let Err(e) = app.run_here() {
            return Err(format!("the run refused: {e}").into());
        }
        atlas.keep(ctx.run_ui(input(), |ui| app.ui(ui)));
    }
    let out = ctx.run_ui(input(), |ui| app.ui(ui));

    let mut texts: Vec<Drawn> = Vec::new();
    let mut callbacks: Vec<egui::Rect> = Vec::new();
    for clipped in &out.shapes {
        collect(
            &clipped.shape,
            clipped.clip_rect,
            &mut texts,
            &mut callbacks,
        );
    }
    let egui::FullOutput {
        shapes,
        textures_delta,
        ..
    } = out;
    atlas.0.append(textures_delta);
    if let Some(to) = pixels {
        let size = [width.round() as u32, height.round() as u32];
        let events = crate::offscreen::events().map_err(Refused::NoGl)?;
        let screen = crate::offscreen::Offscreen::new(&events, size).map_err(Refused::NoGl)?;
        let picture = app.painted(&ctx, shapes, &mut atlas.0, &screen)?;
        write_picture(&to, size, &picture)?;
    }
    // Reading order: down the screen, then across. A dump a person can scan and a test can index.
    texts.sort_by(|a: &Drawn, b| {
        (a.at.top() as i32)
            .cmp(&(b.at.top() as i32))
            .then((a.at.left() as i32).cmp(&(b.at.left() as i32)))
    });

    // **egui's own flag, not the ellipsis at the end of the string.** Read off the suffix, this
    // counted `New project…` and `Open a scene…` as truncated: a trailing `…` is the convention
    // for a control that opens a dialog, and two of them made a start screen report two elided
    // labels with nothing wrong. `Galley::elided` is set by the layout that did the eliding.
    let elided = texts.iter().filter(|d| d.elided).count();
    // **A codepoint the bundled face does not have draws a hollow square, and the dump could not
    // see it.** It reports the *string*, and the string is fine: `\u{25b8}` is a triangle by every
    // measure except the one that matters. The outliner drew two missing-glyph squares on every
    // row for as long as it existed, and a screenshot is what eventually said so.
    //
    // Asked of the family the string was laid out in, because coverage is per-family: the kind
    // tags are monospace and everything else is proportional.
    //
    // Control characters are not asked about: a `TextEdit`'s buffer carries its newlines and the
    // monospace face has no glyph for one, so the whole JSON pane reported itself unwritable on
    // the first run. egui lays a newline out as a line break rather than drawing it.
    let unwritable: Vec<&Drawn> = texts
        .iter()
        .filter(|d| {
            let printable: String = d.text.chars().filter(|c| !c.is_control()).collect();
            !ctx.fonts_mut(|f| f.has_glyphs(&d.font, &printable))
        })
        .collect();
    // **Cut off by the window rather than by a widget that scrolls.** The first form of this asked
    // whether a string reached past the right edge of the window, and the toolbar's path box failed
    // it honestly: a `TextEdit` lays its whole line out and clips it to its own box, so an absolute
    // path in a temp directory is 431 points of galley inside 220 points of field and nothing is
    // wrong. What is wrong is a string clipped by something that goes to the window's own edge --
    // a panel -- which is what `fit view` at x=704 of a 700-point window was.
    // Both edges. Written for the right one only, it stopped seeing anything the moment the
    // toolbar's two longest labels moved to a menu: what runs off a narrow window now is the
    // status bar's right-aligned indicator, pushed off the *left* at 40 points. A string clipped
    // by the window is lost whichever side it went out of.
    let cut = |d: &Drawn| {
        (d.at.right() > d.clip.right() + 0.5 && d.clip.right() >= width - 0.5)
            || (d.at.left() < d.clip.left() - 0.5 && d.clip.left() <= 0.5)
    };
    let cut_off = texts.iter().filter(|d| cut(d)).count();
    // **Two strings drawn over each other.** The viewport's bottom was claimed four times — the
    // scale bar, the count of what the shaded pass drew, the transport and the colour bar's label
    // — by four pieces of code that each took `rect.bottom()` and none of which knew about the
    // others. It is legible in a screenshot and invisible to every other column here.
    //
    // **Every pair, whatever it is clipped to.** The first rule was "same clip rect", on the
    // grounds that an open menu is drawn over the panel behind it and that is what a menu is —
    // and it read zero on the frame that is visibly a pile, because the pair that collides is the
    // transport, a widget in a scope of its own, against the readouts, which are painted. The
    // clip told them apart exactly where the count was needed. So: all of them, and a frame with
    // a menu open is expected to be non-zero; what is asserted is a frame with nothing open.
    //
    // Rects are shrunk first, because egui's galley boxes carry the line height's slack above and
    // below the glyphs and two abutting rows would otherwise count as a collision.
    //
    // **Above and below only.** The slack is vertical, and the shrink was on all four sides, so
    // two strings on one row could touch or run into each other by up to four points unseen. The
    // colour bar's two ends did exactly that on `docs/editor-protein.png` — `3.9674e-11` ending at
    // x=1121 and `9.5054e-11` starting there, read as one number — at `overlap=0`. A galley's
    // width is its glyphs' advance, so side by side, touching is touching.
    //
    // **What is seen of each, which is the string cut to its clip.** A scroll area lays out the
    // lines it has scrolled past and the painter clips them away; compared whole, scene 35's
    // summary note, scrolled under the form's heading, was counted on top of `Scene` and the form's
    // first line, which nobody can see. A string wholly outside its clip is seen nowhere.
    let piled = |a: &Drawn, b: &Drawn| {
        let slack = egui::vec2(0.0, 2.0);
        let seen = |d: &Drawn| d.at.intersect(d.clip).shrink2(slack);
        let (a, b) = (seen(a), seen(b));
        a.is_positive() && b.is_positive() && a.intersects(b)
    };
    let mut over = 0usize;
    for (i, a) in texts.iter().enumerate() {
        for b in texts.iter().skip(i + 1) {
            if piled(a, b) {
                over += 1;
            }
        }
    }
    // **A string written over the model.** `overlap` compares strings with strings, and the
    // model is not one: scene 29's colour bar name, its field's note and the shaded pass's draw
    // count were all written across the bracket at `overlap=0`. The shaded triangles as the last
    // paint projected them are the model; a string touching one is counted, unless it sits in a
    // label that belongs there — a domain's name at its corner, a face's name, a readout on its
    // plate. Shrunk as `piled` shrinks, for the same slack.
    let on_model = |d: &Drawn| {
        let r = d.at.shrink2(egui::vec2(0.0, 2.0));
        !app.attached
            .iter()
            .any(|a| a.expand(1.0).contains_rect(d.at))
            && app.cover.iter().any(|t| triangle_touches(t, r))
    };
    let over_model = texts.iter().filter(|d| on_model(d)).count();
    // **The viewport's rect, because that rect is the defect this whole hook exists for.** It
    // was handed zero width once and drew nothing, correctly, for an afternoon in the renderer.
    // Reported rather than inferred from what happens to be drawn inside it.
    let mut s = format!(
        "size={width}x{height}\ntexts={}\nelided={elided}\ncut={cut_off}\noverlap={over}\nover_model={over_model}\ncover={}\nunwritable={}\ncallbacks={}\n",
        texts.len(),
        // How many triangles `over_model` was read against: zero is a frame with no surfaces,
        // or a check that saw nothing, and a reader of `over_model=0` needs to know which.
        app.cover.len(),
        unwritable.len(),
        callbacks.len()
    );
    // **The check's own error, when there is one**, rather than a test inferring it from how a
    // message happens to be worded. A test that looked for ` (at ` — the wording of a file that
    // was not found — passed with a preset's PDB served half-length, because a truncated file is
    // a different error. Only when there is one, so the committed figures' headers do not move.
    if let Some(e) = &app.checked.error {
        s.push_str(&format!("error={}\n", e.replace('\n', " / ")));
    }
    for r in &callbacks {
        s.push_str(&format!(
            "viewport={:.0},{:.0} {:.0}x{:.0}\n",
            r.left(),
            r.top(),
            r.width(),
            r.height()
        ));
    }
    if let Some(r) = app.view_rect {
        s.push_str(&format!(
            "view={:.0},{:.0} {:.0}x{:.0}\n",
            r.left(),
            r.top(),
            r.width(),
            r.height()
        ));
    }
    // A string that sits on another is marked the way a cut one is, so the dump names the pair
    // rather than only counting it.
    for d in &texts {
        let on_another = texts.iter().any(|o| !std::ptr::eq(o, d) && piled(o, d));
        let unwritten = unwritable.iter().any(|o| std::ptr::eq(*o, d));
        s.push_str(&format!(
            "{}{} {:>5.0} {:>5.0} {:>5.0}  {}\n",
            if cut(d) {
                "!"
            } else if unwritten {
                "?"
            } else if !d.at.intersects(d.clip) {
                // Laid out and seen nowhere: scrolled past, or pushed below a section's foot.
                // `overlap` reads only what is seen, so this is where an unseen string shows.
                "~"
            } else {
                " "
            },
            if on_another {
                "="
            } else if on_model(d) {
                "^"
            } else {
                " "
            },
            d.at.left(),
            d.at.top(),
            d.at.width(),
            d.text.replace('\n', "\\n")
        ));
    }
    Ok(s)
}

/// One reading as the viewport's column writes it, and as the column is measured.
fn reading_line(r: &viewer_core::Reading) -> String {
    format!(
        "{} {} {} {}",
        r.domain,
        r.label,
        editor_core::magnitude(r.value),
        r.unit
    )
}

/// One band of the strip under the stage: the scale bar's, the colour bar's, the notes'.
///
/// `colour_bar` occupies `bottom - 34 .. bottom - 10` of whatever rect it is given and the scale
/// bar `bottom - 33 .. bottom - 14`.
const BAND: f32 = 26.0;

/// How far the bars reach above the bands they are in, when no note is written over them.
const OVER_BAND: f32 = 10.0;

/// A line of the readings, and how far the first is below the viewport's top.
const READING_LINE: f32 = 14.0;
const READING_TOP: f32 = 8.0;

/// How far from the view's left edge the scale bar and its label can reach: 16 points in, a fifth
/// of the view long at the most, and a label wider than a short bar hanging past its end.
fn scale_bar_reach(width: f32) -> f32 {
    16.0 + width * 0.2 + 24.0
}

/// Where the picture goes in the viewport, and what is written round it.
///
/// **Decided by sizes alone, never by where the camera points**: a layout that depended on the
/// view would jump while the model is turned.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stage {
    /// What the model is projected into.
    rect: egui::Rect,
    /// How many lines the readings may take, the line that counts the rest included.
    lines: usize,
}

impl Stage {
    /// `strip` is the height under the stage, `most` the most readings any frame has and `widest`
    /// the widest of them in points.
    ///
    /// **The readings go down the right or across the top, whichever leaves the stage's shorter
    /// side longer.** They always went down the right, for as wide as the widest is, however few
    /// they were: at 1100 points three lines under 40 points tall kept the model in a third of
    /// the view.
    ///
    /// Across the top they get a third of the height at the most and the last line counts the rest,
    /// which Results lists. Down the right they get the stage's height. Scene 39's 33 ran over the
    /// colour bar and the frame slider, and its last six off the end of the view.
    fn of(whole: egui::Rect, strip: f32, most: usize, widest: f32) -> Stage {
        // Never less than half the viewport: a small window keeps a picture, and the readouts may
        // then reach into it, which is legible; a stage of no size is not.
        let bottom = (whole.max.y - strip).max(whole.center().y);
        let open = egui::Rect::from_min_max(whole.min, egui::pos2(whole.max.x, bottom));
        if most == 0 {
            return Stage {
                rect: open,
                lines: 0,
            };
        }
        let fit = |height: f32| (((height - READING_TOP) / READING_LINE).floor() as usize).max(1);
        let right = (open.width() - widest - 16.0).max(0.0);
        let lines = fit(open.height() / 3.0).min(most);
        let top = READING_TOP + lines as f32 * READING_LINE;
        if right.min(open.height()) >= open.width().min(open.height() - top) {
            Stage {
                rect: egui::Rect::from_min_size(open.min, egui::vec2(right, open.height())),
                lines: fit(open.height()).min(most),
            }
        } else {
            Stage {
                rect: egui::Rect::from_min_max(egui::pos2(open.min.x, open.min.y + top), open.max),
                lines,
            }
        }
    }

    /// How many of `n` readings are written, and how many the last line says there are more of.
    fn split(&self, n: usize) -> (usize, usize) {
        if n <= self.lines {
            (n, 0)
        } else {
            let shown = self.lines.saturating_sub(1);
            (shown, n - shown)
        }
    }
}

/// What the colour bar shows: its ends, its name with its unit, and whether zero is its middle.
struct Legend {
    lo: f64,
    hi: f64,
    label: String,
    signed: bool,
}

impl Legend {
    /// The name with everything it says, which is what is written when there is room.
    fn full(&self) -> String {
        if self.signed {
            format!("{}  (0 at the middle)", self.label)
        } else {
            self.label.clone()
        }
    }
}

/// Whether a screen triangle and a rect share any point: a corner of either inside the other, or
/// an edge of the one crossing an edge of the other. Exact for the convex pair; a string's rect is
/// small against a model, so the cheap bounding-box test turns almost every triangle away first.
fn triangle_touches(t: &[egui::Pos2; 3], r: egui::Rect) -> bool {
    let bounds = egui::Rect::from_points(t);
    if !bounds.intersects(r) {
        return false;
    }
    if t.iter().any(|p| r.contains(*p)) {
        return true;
    }
    let cross = |o: egui::Pos2, a: egui::Pos2, b: egui::Pos2| {
        (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x)
    };
    let corners = [
        r.left_top(),
        r.right_top(),
        r.right_bottom(),
        r.left_bottom(),
    ];
    let inside = |p: egui::Pos2| {
        let s = [
            cross(t[0], t[1], p),
            cross(t[1], t[2], p),
            cross(t[2], t[0], p),
        ];
        s.iter().all(|v| *v >= 0.0) || s.iter().all(|v| *v <= 0.0)
    };
    if corners.iter().any(|c| inside(*c)) {
        return true;
    }
    let crosses = |a: egui::Pos2, b: egui::Pos2, c: egui::Pos2, d: egui::Pos2| {
        let (d1, d2) = (cross(a, b, c), cross(a, b, d));
        let (d3, d4) = (cross(c, d, a), cross(c, d, b));
        d1 * d2 < 0.0 && d3 * d4 < 0.0
    };
    (0..3).any(|i| {
        let (a, b) = (t[i], t[(i + 1) % 3]);
        (0..4).any(|j| crosses(a, b, corners[j], corners[(j + 1) % 4]))
    })
}

/// A menu on the bar, closing the way it did before egui 0.32.
///
/// egui 0.32 made every click inside a menu close it, and said so as a change that compiles and
/// behaves differently. These menus were written against the old rule — a command calls
/// `ui.close()` and a setting does not — so the radio buttons, the checkboxes and `Show
/// everything` leave the menu open to be read back, and with the new default each of them would
/// shut it. Submenus inherit the config, so `Domain → Add` follows the same rule.
fn menu<R>(ui: &mut egui::Ui, title: &str, add: impl FnOnce(&mut egui::Ui) -> R) {
    let config = egui::containers::menu::MenuConfig::new()
        .close_behavior(egui::PopupCloseBehavior::CloseOnClickOutside);
    let _ = egui::containers::menu::MenuButton::new(title)
        .config(config)
        .ui(ui, add);
}

/// One string the frame drew, where it went, and what was allowed to show of it.
struct Drawn {
    /// Where the string was laid out, in window points.
    at: egui::Rect,
    /// What it was clipped to. A widget that scrolls clips to itself; a panel clips to the window.
    clip: egui::Rect,
    /// The string, with newlines escaped.
    text: String,
    /// egui's own flag, set by the layout that shortened the line.
    elided: bool,
    /// The font it was laid out in, so glyph coverage is asked of the family that will draw it.
    font: egui::FontId,
}

/// Walk a shape tree, keeping the text and counting the paint callbacks.
///
/// `Shape::Vec` nests, so this recurses; a flat scan over `FullOutput::shapes` finds the panels'
/// own shapes and none of the widgets inside them.
fn collect(
    shape: &egui::Shape,
    clip: egui::Rect,
    texts: &mut Vec<Drawn>,
    callbacks: &mut Vec<egui::Rect>,
) {
    match shape {
        egui::Shape::Text(t) => {
            let text = t.galley.text().trim().to_string();
            if !text.is_empty() {
                texts.push(Drawn {
                    at: t.galley.rect.translate(t.pos.to_vec2()),
                    clip,
                    text,
                    elided: t.galley.elided,
                    // The family this was laid out in, so "can the font draw it" is asked of the
                    // font that will draw it. Sections cannot be empty in a laid-out galley; the
                    // fallback is the body font, which is what a caller with no opinion gets.
                    font: t.galley.job.sections.first().map_or_else(
                        || egui::FontId::proportional(12.0),
                        |s| s.format.font_id.clone(),
                    ),
                });
            }
        }
        egui::Shape::Vec(v) => {
            for s in v {
                collect(s, clip, texts, callbacks);
            }
        }
        egui::Shape::Callback(c) => callbacks.push(c.rect),
        _ => {}
    }
}

/// What the viewport must keep, whatever the panels want.
///
/// 280 points is about the smallest a shaded scene reads at — narrower and the colour bar, the
/// readings and the geometry compete for the same forty pixels. Named here because two places
/// have to agree about it: `panels_that_fit`, which decides how many panels there is room for,
/// and `panel_budget`, which decides how wide each of them may be. They disagreed, and the
/// viewport was zero points wide at four of the eleven widths `--ui-dump` was asked about.
pub const VIEWPORT_FLOOR: f32 = 280.0;

/// What the viewport keeps of the window's **height** while the results panel is open.
///
/// The width floor's twin. The panel takes the bottom of the window, and the viewport's readouts
/// hold fixed bands at its top and bottom: at a 550-point window the panel at its 45% share left
/// a view so short that the readings, the colour bar and the draw count were drawn over each other
/// eight times.
pub const VIEWPORT_FLOOR_HEIGHT: f32 = 320.0;

/// The shortest results panel: its tabs, one row of controls and a line under them.
pub const RESULTS_MIN: f32 = 120.0;

/// The narrowest useful outliner: a tree row with a disclosure arrow, a dot and a truncated name.
pub const OUTLINER_MIN: f32 = 170.0;

/// The narrowest useful scene text: JSON at this indent wraps unreadably below it.
pub const TEXT_MIN: f32 = 240.0;

/// The narrowest useful inspector: a label and a number-drag side by side.
pub const INSPECTOR_MIN: f32 = 200.0;

/// The narrowest useful asset panel: a file name and the button that adds it, side by side.
pub const ASSETS_MIN: f32 = 190.0;

/// The shortest a section sharing a column can be dragged: its heading and a few rows.
pub const SECTION_MIN: f32 = 90.0;

/// What a side panel costs beyond its own width: the gap egui leaves beside it.
///
/// Read from the style rather than written down — it is egui's number, not this program's, and
/// this program sets no style, so `Style::default()` is the one in force. Left out of both sums
/// at first, and with three panels up the viewport settled at **264** points against a floor of
/// 280: **two** of these, which is exactly the shortfall — this said three until the changelog
/// was written and the arithmetic checked, and 280 - 264 is 16. A floor that is missed by the width of
/// the separators is still a floor that does not hold.
fn panel_gap() -> f32 {
    egui::Style::default().spacing.item_spacing.x
}

/// What the panels do at a given window width, as one line.
///
/// The `--layout-at` subcommand's whole body. `panels_that_fit` is a method on `App` because it
/// reads the `show_*` flags; this asks it with all four on, which is the state a reader starts in
/// and the only one where the fitting has anything to decide.
///
/// **The widths come from the constants now.** They were written out as `170.0`, `240.0` and
/// `200.0` here, a second copy of `OUTLINER_MIN`, `TEXT_MIN` and `INSPECTOR_MIN` — so adding a
/// fourth panel would have left this reporting a viewport 190 points wider than the one the
/// program lays out, and the test that reads `view=` would have gone on passing. That is the
/// defect `the_viewport_always_has_room` documents itself having had.
pub fn layout_at(width: f32) -> String {
    let app = App::new(None);
    let (fits, dropped) = app.panels_that_fit(width);
    let taken: f32 = fits.columns().sum();
    let on = |b: bool| if b { "on" } else { "off" };
    format!(
        "width={width} view={} outliner={} text={} inspector={} assets={} dropped={}",
        width - taken,
        on(fits.outliner),
        on(fits.text),
        on(fits.inspector),
        on(fits.assets),
        if dropped.is_empty() {
            "none".to_string()
        } else {
            dropped.join(", ")
        },
    )
}

/// Which side panels are on screen this frame.
///
/// Not the same as the `show_*` flags: those are what the reader asked for, this is what there is
/// room for. Keeping them apart is what makes a widened window restore the panel by itself.
///
/// **Four panels in two columns.** The outliner sits above the inspector and the scene text above
/// the assets, so a window holds two side columns rather than four. Four were 1130 points of a
/// 1500-point window at their default widths, and the view had the **374 x 604** left over: the
/// smallest panel in a 3D editor was the 3D. Each pair is a column because each pair is one act —
/// choosing a row and reading what it is, writing the scene and adding to it — and the assets
/// stay against the view, so the drag that adds a part still crosses one boundary.
#[derive(Clone, Copy, Debug)]
struct Panels {
    outliner: bool,
    text: bool,
    inspector: bool,
    assets: bool,
}

impl Panels {
    /// The narrowest the outliner's column can be: the wider of the two sections it shows, or
    /// nothing when it shows neither.
    fn left_min(&self) -> f32 {
        let outliner = if self.outliner { OUTLINER_MIN } else { 0.0 };
        let inspector = if self.inspector { INSPECTOR_MIN } else { 0.0 };
        outliner.max(inspector)
    }

    /// The narrowest the scene text's column can be, the same way.
    fn middle_min(&self) -> f32 {
        let text = if self.text { TEXT_MIN } else { 0.0 };
        let assets = if self.assets { ASSETS_MIN } else { 0.0 };
        text.max(assets)
    }

    /// The columns on screen, each at its narrowest.
    fn columns(&self) -> impl Iterator<Item = f32> {
        [self.left_min(), self.middle_min()]
            .into_iter()
            .filter(|w| *w > 0.0)
    }
}

/// One thing the cursor can be over in the shaded view, with its readout already written.
///
/// The text is built when the geometry is, because that is when the value is in hand and because a
/// readout assembled per paint is a `format!` per candidate per frame.
struct Probed {
    at: [f64; 3],
    path: String,
    label: String,
}

/// One change the inspector collected this frame, held until the widgets let go of the text.
///
/// A pointer and a value rather than the spliced result: the splice reads `self.text`, and the
/// widgets are still borrowing it while the grid is being drawn. Applying it inside the loop
/// would also invalidate every pointer after the edited one, since a pointer is a position in a
/// string that just changed length.
enum Edited {
    /// A number a `DragValue` moved.
    Number(String, f64),
    /// A string a menu picked or a text field typed.
    Text(String, String),
}

/// The three directions a translate handle points, and the colour each is drawn in.
///
/// x red, y green, z blue: the convention every 3D tool shares, and the one place in this shell
/// where a colour means something other than a value.
const AXES: [([f64; 3], egui::Color32); 3] = [
    ([1.0, 0.0, 0.0], egui::Color32::from_rgb(226, 96, 88)),
    ([0.0, 1.0, 0.0], egui::Color32::from_rgb(120, 196, 116)),
    ([0.0, 0.0, 1.0], egui::Color32::from_rgb(108, 152, 232)),
];

/// How near the pointer has to be to a handle to take hold of it, in points.
const GRAB_RADIUS: f32 = 9.0;

/// What the three axis handles do.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Gizmo {
    /// Arrows along the axes: drag to move the domain.
    Move,
    /// Rings about the axes: drag to turn it.
    Turn,
}

/// How far `at` is from the segment `a`..`b`, in points.
///
/// A handle is a line and a pointer is a point, so the distance to the *segment* is the question
/// — not the distance to either end, which would let a click far past the tip take hold of it.
fn near_segment(at: egui::Pos2, a: egui::Pos2, b: egui::Pos2) -> f32 {
    let ab = b - a;
    let len2 = ab.length_sq();
    if len2 <= f32::EPSILON {
        return (at - a).length();
    }
    let t = (((at - a).dot(ab)) / len2).clamp(0.0, 1.0);
    (at - (a + ab * t)).length()
}

/// A parsed run being scrubbed through.
struct RunView {
    run: viewer_core::Run,
    frame: usize,
    /// Whether the frame advances on its own.
    ///
    /// A run is a sequence, and a slider alone makes a reader drag to see it move. What a reader
    /// is usually here to do is compare two frames, which is a key pressed twice — so there is a
    /// clock, a step either way, and the space bar.
    playing: bool,
    /// When the frame last advanced, so playback runs on a clock and not on the paint rate. At
    /// sixty frames a second a twelve-frame run is over in a fifth of a second.
    last_step: Option<Instant>,
    /// Whether what is on screen is a prefix of a stopped run rather than the run. Set from
    /// [`editor_core::RunEnd`], drawn on the canvas, because a prefix that looks complete is
    /// a picture of something that did not happen.
    partial: bool,
}

struct App {
    /// The scene text being edited, and where it loads from and saves to.
    text: String,
    path: String,
    /// Files the scene carries with it until it is saved: a preset's PDB or STL, which an unsaved
    /// `scene.json` has no directory to find. Empty for anything opened from disk. Saving writes
    /// them beside the scene and empties this, so from then on the scene reads what is on disk.
    held: &'static [(&'static str, &'static [u8])],
    /// The next streamed frame starts a new run rather than extending the one on screen.
    ///
    /// Set when a run starts. A stream used to send the whole run so far, so its first payload
    /// replaced whatever was showing; now it sends one frame at a time, and the first of them
    /// has to replace the previous run rather than be appended to it.
    fresh_run: bool,
    /// Every text this scene has been, so an edit can be taken back.
    ///
    /// **Committed on both sides of an edit.** The text pane is bound straight to `text`, so
    /// typing never passes through `editor_core::edit` at all; committing the current text
    /// *before* a splice folds that typing into a state of its own, and committing after
    /// records the splice. Undoing a removed domain therefore walks back through what was typed
    /// rather than discarding it. See [`editor_core::edit::History`].
    history: editor_core::edit::History,
    /// The result of checking `text`, refreshed whenever the text changes.
    checked: editor_core::Checked,
    /// The last run — possibly still growing, streamed frame by frame.
    run: Option<RunView>,
    /// The last run that **finished**, its scene and its frames at full precision — what
    /// File → Export… writes. `None` while a run streams, after one is stopped or refused, and
    /// before any: a prefix exported would be a file of something that did not happen, and the
    /// command line has never written one either.
    kept: Option<Box<editor_core::Ran>>,
    /// The verify report, its findings count, and whether its window is open.
    verify: Option<(String, usize)>,
    verify_open: bool,
    deep: bool,
    /// The in-flight background job, if any. One at a time: a second run pressed mid-run
    /// would race two worlds for one pane.
    busy: Option<(&'static str, mpsc::Receiver<Job>)>,
    /// Raised to end a streaming run between frames; replaced on every spawn.
    stop: Arc<AtomicBool>,
    status: String,
    /// The viewport camera — `viewer-core`'s, shared arithmetic with the viewer and the HTML
    /// report so all three open on the same picture.
    camera: viewer_core::Camera,
    /// Fit the camera on the next paint. Set when geometry appears or is replaced, not every
    /// frame — a camera that re-fits while you drag is a camera you cannot aim.
    needs_fit: bool,
    /// Frame the selection on the next paint. Separate from `needs_fit` because it fits a
    /// different box, and because the aspect ratio it needs only exists inside the viewport.
    pending_frame: bool,

    // The live loop.
    /// Poll the file for outside writes.
    watch: bool,
    /// Run automatically after an outside write is loaded.
    auto_run: bool,
    /// The pane has edits the disk does not. While true, outside writes are announced and
    /// never applied.
    dirty: bool,
    /// The modified time last loaded or saved, so an outside write is a *different* mtime
    /// rather than any mtime.
    known_mtime: Option<SystemTime>,
    /// When the file was last polled; polling is cheap but not free, and sixty times a
    /// second buys nothing over twice a second.
    last_poll: Option<Instant>,
    /// An auto-run is owed as soon as the current job ends — set when the file changed while
    /// something was in flight, so the picture converges on the latest text.
    rerun_owed: bool,

    // The outliner and the inspector.
    /// The selected row's path, or `None`. **A path, not an index**: the tree is rebuilt on every
    /// check and every streamed frame, and a selection keyed by row number moves under the hand
    /// that made it.
    selected: Option<String>,
    /// Paths collapsed in the outliner, and for a list inside an entry, [`App::folded`], the ones
    /// opened. Collapsed rather than expanded, so a tree that grows a
    /// branch shows it instead of hiding it.
    collapsed: std::collections::BTreeSet<String>,
    /// Paths the reader has hidden. Everything under one is hidden with it.
    hidden: std::collections::BTreeSet<String>,
    /// Draw only the selection, for reading one thing out of a crowded scene.
    solo: bool,
    /// Which field each drawn panel is coloured by, where it is not its own: a structure's von
    /// Mises stress on the structure. Set from the inspector; [`editor_core::coloured`] reads it.
    ///
    /// **Kept across runs**, keyed by name: re-running a scene is not asking to see something
    /// else, and a name the new run lacks falls back to the panel's own field.
    colour_by: std::collections::BTreeMap<String, String>,
    // The shaded viewport.
    /// The meshes on the GPU, shared with the paint callback.
    ///
    /// Behind a lock because `egui::PaintCallback` holds an `Arc<dyn Any + Send + Sync>`: the
    /// closure cannot borrow from `App`, so the two take turns on this instead.
    gpu: Arc<Mutex<render::Shared>>,
    /// What the meshes on the GPU were built from. A drag repaints sixty times a second and the
    /// geometry has not changed; rebuilding a 200 000-face boundary each time is the difference
    /// between a viewport you can aim and one you fight.
    built: Option<u64>,
    /// Draw surfaces at all. Off falls back to the flat splat painter, which is a *different
    /// picture* and not a style — see `viewport`.
    shaded: bool,
    /// Draw a run with nothing to place — its readings against time — on log axes. Off by
    /// default because a temperature is read on a linear one; on, a compartment's terminal phase
    /// is a straight line whose slope is its rate. See `editor_core::chart`.
    log_readings: bool,
    /// Say in the viewport how many triangles, lines and paints the shaded pass drew. Off by
    /// default: it is the one way to tell a pass that drew nothing from one never asked to, which
    /// is a question about the renderer, and on by default it was `3640 triangles, 12 lines, 64
    /// paints` under every model a reader opened.
    draw_counts: bool,
    /// Set by `--ui-dump` alone: keep what [`App::cover`] is computed from. A window never pays
    /// for a second copy of its surfaces.
    dumping: bool,
    /// The shaded surfaces as last built, framing-local, while [`App::dumping`]: positions and
    /// triangle indices, the same numbers the GPU was handed.
    solid_copy: Option<(Vec<f32>, Vec<u32>)>,
    /// The last paint's surfaces on screen, a triangle each, while [`App::dumping`] — so the dump
    /// can say which strings were written over the model, the one collision its `overlap` column
    /// could not see because the model is not a string.
    cover: Vec<[egui::Pos2; 3]>,
    /// Where the last paint wrote a label that belongs on the model — a domain's name at its
    /// corner, a face's name, the word beside a results ring. Over the model by design, so the
    /// dump does not count them.
    attached: Vec<egui::Rect>,
    /// The whole viewport the last paint was given: the stage the picture is projected into and
    /// the strip of readouts under it. The dump reports it as `view=` beside the stage's
    /// `viewport=`, which is the rect the paint callback was handed.
    view_rect: Option<egui::Rect>,
    /// Start a run on the first update. Set by `--run`; cleared once it has fired.
    run_at_once: bool,
    /// The window title last sent, so it is sent when it changes rather than every frame.
    title: String,
    /// What the cursor can be over in the shaded view, and the note each field's canvas carries.
    ///
    /// **Built with the meshes, not per paint.** The first version rebuilt every field's surface
    /// inside the readout, so a 128 cubed boundary — 200 000 faces — was meshed sixty times a
    /// second to answer a question about one pixel.
    shaded_probes: Vec<Probed>,
    shaded_notes: Vec<(String, &'static str)>,

    /// What the three handles do: move the domain along an axis, or turn it about one.
    ///
    /// One gizmo at a time, which is what every DCC tool does and for the same reason: arrows
    /// and rings occupying the same space would be six controls in the room a person aims at
    /// with one pointer.
    gizmo: Gizmo,
    /// Where on a rotation ring the drag started, in world metres.
    ///
    /// The angle a drag asks for depends on **where** the ring was taken hold of — the far side
    /// of a ring turns the other way — so the grip is remembered rather than recomputed from the
    /// pointer, which moves.
    grip: Option<[f64; 3]>,
    /// Which translate handle the pointer has hold of, as an index into [`AXES`].
    ///
    /// Held across frames because a drag is not one event: the press picks the handle, every
    /// frame after it moves the domain, and the release lets go. While it is `Some` the camera
    /// does **not** turn — a gizmo that spun the view while you dragged along it would be
    /// unusable, and the two gestures are the same gesture as far as egui is concerned.
    grabbed: Option<usize>,
    /// A shift-drag across a face that is drawing a patch, a box or a line rather than turning
    /// the view: what it began on and where it has reached. See [`crate::aim`].
    drawing: Option<crate::aim::Drag>,

    /// The framing this viewport is using, held still rather than recomputed from the geometry
    /// every frame.
    ///
    /// **The camera moves when it is asked to, and not when the scene changes shape.** Every
    /// projection here is relative to [`viewer_core::Framing::centre`], the centre of everything
    /// the scene contains, so any edit that moves or resizes geometry slides the whole picture
    /// under the reader. Dragging a handle was the case where that is fatal: moving the only
    /// domain in a scene moves the centre by the same amount, and the object does not appear to
    /// move **at all** — measured on scene 15, the box goes 3 mm, the centre goes 3 mm, apparent
    /// motion `0.000000000 m`. It reads as the box resisting the pointer, and it is the camera
    /// following it.
    ///
    /// It is the general rule rather than a special case for dragging, because the smaller
    /// version of it is the same surprise: a `cells` drag should make the block bigger, not make
    /// the room around it shrink.
    ///
    /// Cleared exactly where the camera is *asked* to move — **Fit view**, **Frame selection**,
    /// loading a file, and the first run arriving — all of which already set
    /// [`App::needs_fit`] or [`App::pending_frame`]. So there is one rule and no second list of
    /// places to keep in step.
    framing_hold: Option<viewer_core::Framing>,
    /// The box the camera was last fitted to and the stage's width over height then, so that a
    /// stage of another shape shows the same box. See [`App::settle_framing`].
    fitted: Option<([f64; 6], f64)>,
    /// The most readings a frame of the run has and the most characters in one, over the frames
    /// counted so far of the run of that generation: `(generation, frames, readings, characters)`.
    ///
    /// Over the run and not the frame, or the stage would change size as it plays.
    column: (u64, usize, usize, usize),

    /// The value whose surface to draw instead of the object's outside, if any.
    ///
    /// `None` draws the boundary of the cells that hold a value — where the block *is*. `Some(v)`
    /// draws where the field reaches `v`, which is a different question and the one a field is
    /// usually asked: not where the block is, but where it is 100 °C. The viewport has had a depth
    /// buffer since it was written and nothing here had a surface that needed one; this is that
    /// thing, and `ARCHITECTURE.md` names it as the condition.
    iso: Option<f64>,

    /// The section plane, if the picture is cut: View → Section, and the slider on the strip
    /// under the stage. The shaded pass cuts per fragment; the flat painter, the probe and the
    /// dump's `cover` leave out what is past it, so what is cut away is not offered to the pointer.
    section: Option<viewer_core::Section>,

    /// Whether the outliner and the inspector are on screen at all.
    /// Whether the start screen is up instead of a scene.
    ///
    /// Set when the editor is opened with no file named. Before this the editor opened onto the
    /// built-in scene whatever you meant by starting it, and a scene on disk was reachable only by
    /// typing its path into the toolbar's text box. See [`crate::start`].
    start: bool,
    /// What the start screen and File → Open recent list, read once at startup and after each
    /// open.
    recent: Vec<crate::start::Recent>,
    /// Whether `text` was read from `path` when the editor was made, rather than standing in for a
    /// file that would not open. Only a file that opened goes on the recent list.
    from_disk: bool,
    /// The kinds ticked in the New-project chooser, or `None` when it is not up.
    choosing: Option<std::collections::BTreeSet<String>>,
    /// Whether the chooser is showing the shipped scenes rather than the list of kinds.
    picking: bool,
    /// Which area of the preset screen is open, if any.
    area: Option<usize>,
    /// The preset tiles, decoded once each.
    art: crate::start::Art,
    show_outliner: bool,
    show_inspector: bool,
    show_text: bool,
    show_assets: bool,
    /// Whether the middle pane shows the scene's **source** rather than the settings form for the
    /// selected row. The form is the default; the text is still the model, one click away.
    source: bool,
    /// The last form built, and the text and row it was built for, as one hash.
    ///
    /// A form asks the format which words a string may be, by parsing the scene once per word,
    /// and egui draws every frame. Rebuilt when the text or the selection changes, and not sixty
    /// times a second in between.
    form_cache: Option<(u64, editor_core::Form)>,
    /// Whether the results panel is on screen under the view, once there is a run to read.
    show_results: bool,
    /// Whether the window was last too short for the results panel, so the note is said once.
    results_short_was: bool,
    /// What the results panel is asking, and where. See [`crate::results`].
    results: crate::results::Results,
    /// The sweep window: what it sweeps and what came back. See [`crate::sweeping`].
    sweeping: crate::sweeping::Sweeping,
    /// Counts the runs that have arrived and the frames they have grown by, so anything cached
    /// from a run knows when it is stale without hashing the run.
    run_generation: u64,
    /// What `panels_that_fit` last reported hiding, so the note is said once and not per paint.
    squeezed_was: Vec<&'static str>,
    /// The files beside the scene that a domain could read, as paths relative to it.
    ///
    /// Read from disk rather than embedded, because what belongs in this list is what *this*
    /// scene can name: a `parts/rod.stl` in the panel has to be a `parts/rod.stl` the build can
    /// open, and `Beside` resolves exactly that. A shipped binary carries no scenes directory,
    /// which is why the preset tiles are embedded and these are not.
    assets: Vec<String>,
}

impl App {
    fn new(path: Option<String>) -> App {
        let (text, path, status, from_disk) = match path {
            Some(p) => match std::fs::read_to_string(&p) {
                Ok(t) => (t, p.clone(), format!("loaded {p}"), true),
                Err(e) => (
                    default_scene(),
                    p.clone(),
                    format!("{p}: {e}; opened the built-in scene"),
                    false,
                ),
            },
            None => (
                default_scene(),
                String::from("scene.json"),
                String::from("the built-in scene"),
                false,
            ),
        };
        let checked = editor_core::check(&text, &Beside::of(&path));
        let known_mtime = mtime_of(&path);
        let scanned = path.clone();
        App {
            history: editor_core::edit::History::new(text.clone()),
            text,
            path,
            held: &[],
            fresh_run: false,
            checked,
            run: None,
            kept: None,
            verify: None,
            verify_open: false,
            deep: false,
            busy: None,
            stop: Arc::new(AtomicBool::new(false)),
            status,
            camera: viewer_core::Camera::default(),
            needs_fit: true,
            pending_frame: false,
            watch: true,
            auto_run: false,
            dirty: false,
            known_mtime,
            last_poll: None,
            rerun_owed: false,
            selected: None,
            collapsed: std::collections::BTreeSet::new(),
            hidden: std::collections::BTreeSet::new(),
            solo: false,
            colour_by: std::collections::BTreeMap::new(),
            gpu: Arc::new(Mutex::new(render::Shared::default())),
            built: None,
            shaded: true,
            log_readings: false,
            draw_counts: false,
            dumping: false,
            solid_copy: None,
            cover: Vec::new(),
            attached: Vec::new(),
            view_rect: None,
            run_at_once: false,
            title: String::new(),
            shaded_probes: Vec::new(),
            shaded_notes: Vec::new(),
            gizmo: Gizmo::Move,
            grip: None,
            grabbed: None,
            drawing: None,
            iso: None,
            section: None,
            framing_hold: None,
            fitted: None,
            column: (0, 0, 0, 0),
            start: false,
            recent: Vec::new(),
            from_disk,
            choosing: None,
            picking: false,
            area: None,
            art: crate::start::Art::default(),
            show_outliner: true,
            show_inspector: true,
            show_text: true,
            show_assets: true,
            source: false,
            form_cache: None,
            show_results: true,
            results_short_was: false,
            results: crate::results::Results::default(),
            sweeping: crate::sweeping::Sweeping::default(),
            run_generation: 0,
            squeezed_was: Vec::new(),
            assets: assets_beside(&scanned),
        }
    }

    /// The editor with nothing open: the start screen, and the list of what was open before.
    fn empty() -> App {
        let mut app = App::new(None);
        app.start = true;
        app.recent = crate::start::remembered();
        app.status = String::new();
        app
    }

    /// The editor as the command line asks for it: the file named, or the start screen.
    ///
    /// The window and `--ui-dump` both start here, so a dump shows what a person would see. Only
    /// the window then puts the file on the list — see [`App::keep_on_list`].
    fn launch(path: Option<String>) -> App {
        match path {
            Some(p) => {
                let mut app = App::new(Some(p));
                app.recent = crate::start::remembered();
                app
            }
            None => App::empty(),
        }
    }

    /// [`App::launch`], and the named file put on the recent list kept at `list` if it opened.
    ///
    /// The one place a launch writes the list. `--ui-dump` starts from `launch` and does not: a
    /// frame is looked at, not opened, and the tests' dumps share one path that stands for an
    /// empty list.
    fn for_window(path: Option<String>, list: Option<&std::path::Path>) -> App {
        let mut app = App::launch(path);
        if app.from_disk {
            app.keep_on_list(list);
        }
        app
    }

    /// Put the open file at the front of the recent list kept at `list`, and read the list back.
    ///
    /// **A file named on the command line was never put on the list.** Only the start screen's
    /// Open, File → Open… and Save as… did, so a person who opens scenes by `pantometry edit
    /// scene.json` — or by a file association, which is the same thing — came back to a start
    /// screen with no list on it, and on the machine this was found on no list had ever been
    /// written. A failure to write goes on the status bar: a list that quietly stops remembering
    /// is indistinguishable from a list nobody used.
    fn keep_on_list(&mut self, list: Option<&std::path::Path>) {
        let Some(list) = list else {
            self.status = format!(
                "{}; the recent list was not written: {}",
                self.status,
                crate::start::NOWHERE
            );
            return;
        };
        if let Err(e) = crate::start::remember_in(list, &self.path) {
            self.status = format!("{}; the recent list was not written: {e}", self.status);
        }
        self.recent = crate::start::remembered_in(list);
    }

    /// Open some text as a new, unsaved project.
    ///
    /// Two things do this now — `New project` from a preset, and `Create` from a set of kinds —
    /// and a second copy of "and also clear the mtime" is how one of them comes to think the file
    /// on disk is its own.
    fn open_text(
        &mut self,
        text: String,
        held: &'static [(&'static str, &'static [u8])],
        status: String,
    ) {
        self.text = text;
        self.history.reset(self.text.clone());
        self.path = String::from("scene.json");
        self.held = held;
        self.dirty = true;
        self.known_mtime = None;
        self.recheck();
        self.rescan_assets();
        self.needs_fit = true;
        self.start = false;
        self.choosing = None;
        self.picking = false;
        self.status = status;
    }

    /// Open `path`, and stay where we are if it will not open.
    ///
    /// **The start screen is left only on a successful read.** Leaving it on the attempt would put
    /// an empty editor and an error message where the two ways forward used to be.
    fn open(&mut self, path: String) {
        let was = std::mem::replace(&mut self.path, path);
        // `load_from_disk` lets go of what a preset held, and only when the read succeeds.
        if !self.load_from_disk() {
            self.path = was;
            return;
        }
        self.start = false;
        self.keep_on_list(crate::start::list_file().as_deref());
    }

    fn recheck(&mut self) {
        self.checked = editor_core::check(&self.text, &self.files());
        self.run = None;
    }

    /// Where this scene's files come from: what it holds, then the directory beside it.
    ///
    /// Every check, run and verify goes through this, because the three of them resolving a name
    /// differently is how a scene checks clean and then refuses to run.
    fn files(&self) -> pantometry_world::WithFiles {
        pantometry_world::WithFiles {
            held: self.held,
            beside: Beside::of(&self.path),
        }
    }

    /// Step the scene back through the history, or forward again.
    ///
    /// **The current text is folded in first.** Otherwise undo pressed after typing would step
    /// back from a state the history has never seen, discarding the typing with no way to reach
    /// it again. `commit` is a no-op when nothing was typed, so the ordinary case costs a string
    /// comparison.
    ///
    /// The selection is dropped. A path into the scene is only meaningful against the text it
    /// was taken from, and undoing a removed domain can move every path after it -- keeping the
    /// old one would leave the inspector pointed at a different value than the one highlighted.
    fn take_back(&mut self, backwards: bool) {
        // **Both directions**, and the redo case is the one that needed thinking about. If the
        // user typed and then pressed redo, the buffer holds a state the history has never
        // seen; stepping forward would overwrite it. Committing first makes the typing the
        // newest state, which truncates the redo tail -- so redo then correctly reports that
        // there is nothing ahead, instead of silently throwing the typing away to get there.
        //
        // In the ordinary case, where nothing was typed, this is a string comparison and no
        // step, so redo is unaffected.
        self.history.commit(self.text.clone());
        let stepped = if backwards {
            self.history.undo()
        } else {
            self.history.redo()
        };
        let Some(text) = stepped.map(str::to_string) else {
            self.status = String::from(if backwards {
                "nothing to undo"
            } else {
                "nothing to redo"
            });
            return;
        };
        self.text = text;
        self.selected = None;
        self.dirty = true;
        self.recheck();
        self.status = format!(
            "{} — {} back, {} forward",
            if backwards { "undid" } else { "redid" },
            self.history.steps_back(),
            self.history.steps_forward()
        );
    }

    /// Start a background job, refusing a second while one is in flight.
    fn spawn(&mut self, label: &'static str, job: impl FnOnce(mpsc::Sender<Job>) + Send + 'static) {
        if self.busy.is_some() {
            self.status = format!("still busy with the last job; {label} not started");
            return;
        }
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || job(tx));
        self.busy = Some((label, rx));
        self.status = format!("{label}…");
    }

    /// Sweep `p` over `values` in the background, a run per value, each point sent back as it
    /// finishes. The scene as it is now, with the stop flag the Stop button raises between runs.
    fn start_sweep(&mut self, p: editor_core::sweep::Parameter, values: Vec<f64>) {
        if self.busy.is_some() {
            self.status = String::from("still busy with the last job; the sweep not started");
            return;
        }
        let text = self.text.clone();
        let files = self.files();
        self.stop = Arc::new(AtomicBool::new(false));
        let stop = self.stop.clone();
        let pointer = p.pointer.clone();
        self.sweeping.started(p, values.len());
        self.spawn("sweeping", move |tx| {
            editor_core::sweep::run_all(&text, &pointer, &values, &files, &stop, |_, point| {
                let _ = tx.send(Job::Swept(point.clone()));
            });
            let _ = tx.send(Job::SweepEnded);
        });
    }

    fn start_run(&mut self) {
        let text = self.text.clone();
        // The path travels with the text, because a `parts` entry is resolved beside the scene
        // and the thread has no idea where the scene came from.
        let beside = self.files();
        self.stop = Arc::new(AtomicBool::new(false));
        let stop = self.stop.clone();
        // Only when the thread will really start: `spawn` refuses while another job runs, and a
        // flag set then would make that job's next frame throw its own run away.
        self.fresh_run = self.busy.is_none();
        // What Export would write stops being what is on screen the moment new frames arrive.
        if self.fresh_run {
            self.kept = None;
        }
        self.spawn("running", move |tx| {
            let end = editor_core::run_streaming_kept(&text, &beside, &stop, |streamed| {
                let _ = tx.send(Job::Frames(streamed));
            });
            let _ = tx.send(Job::RunEnded(end.map(Box::new)));
        });
    }

    /// A frame as the window would show it, painted where nobody sees it.
    ///
    /// egui's own painter, over the clear colour eframe uses, with the shaded pass run from its
    /// callback in its place among the shapes: what a window does, less the window.
    fn painted(
        &mut self,
        ctx: &egui::Context,
        shapes: Vec<egui::epaint::ClippedShape>,
        textures: &mut egui::TexturesDelta,
        screen: &crate::offscreen::Offscreen,
    ) -> Result<Vec<[u8; 3]>, String> {
        let clear = eframe::App::clear_color(self, &ctx.global_style().visuals);
        crate::offscreen::paint_frame(ctx, shapes, textures, screen, clear)?;
        let picture = screen.pixels()?;
        if let Ok(gpu) = self.gpu.lock() {
            gpu.destroy(&screen.gl);
            // The pass gives up quietly, because a window has a flat view to fall back to.
            if let Some(why) = &gpu.error {
                return Err(format!("the shaded pass drew nothing: {why}"));
            }
        }
        Ok(picture)
    }

    /// Run the scene on this thread and install the result, for `--ui-dump --ran`.
    ///
    /// **The colour bar, the readings, the transport, the probe and the isosurface strip do not
    /// exist until a run does**, so without this the dump could see the editor's empty half and
    /// nothing else — which is the position the whole editor was in before `--ui-dump`. The
    /// window's own path is `start_run`, which streams on a thread and reports through a channel;
    /// a frame built without an event loop has nowhere for that to arrive, so this takes the
    /// batch call `editor_core::run` and the same `viewer_core::Run::from_json` the channel does.
    fn run_here(&mut self) -> Result<(), String> {
        // The window's own call with nobody listening, so what Export holds afterwards is what it
        // holds after a run in the window; its last payload is `editor_core::run`'s bytes, which
        // `the_two_run_paths_are_one_run` pins.
        let ran = editor_core::run_streaming_kept(
            &self.text,
            &self.files(),
            &AtomicBool::new(false),
            |_| {},
        )?;
        let json = pantometry::view::to_json(&ran.scene.title, &ran.frames);
        let run = viewer_core::Run::from_json(&json)
            .map_err(|e| format!("the run's own JSON did not read back: {e}"))?
            .in_celsius();
        self.kept = Some(Box::new(ran));
        let last = run.frames.len().saturating_sub(1);
        self.status = editor_core::ran(run.frames.len());
        self.run = Some(RunView {
            run,
            frame: last,
            playing: false,
            last_step: None,
            partial: false,
        });
        self.run_generation += 1;
        self.needs_fit = true;
        Ok(())
    }

    fn start_verify(&mut self) {
        let text = self.text.clone();
        let deep = self.deep;
        let beside = self.files();
        self.spawn("verifying", move |tx| {
            let _ = tx.send(Job::Verified(editor_core::verify(&text, deep, &beside)));
        });
    }

    /// Drain everything the background job has sent. Drained, not sampled: a fast run can
    /// produce several frames per paint, and showing only the first of them would make the
    /// stream look slower than the simulation.
    fn poll_jobs(&mut self) {
        let Some((_, rx)) = &self.busy else { return };
        let mut ended = None;
        let mut streamed = Vec::new();
        let mut swept = Vec::new();
        while let Ok(job) = rx.try_recv() {
            match job {
                Job::Frames(s) => streamed.push(s),
                Job::Swept(p) => swept.push(p),
                other => {
                    ended = Some(other);
                    break;
                }
            }
        }
        // A sweep's points fill its table as each value finishes, which is what a progress count
        // beside an empty table would only promise.
        if !swept.is_empty() {
            let asked = self.sweeping.asked;
            self.sweeping.points.extend(swept);
            self.status = format!("sweeping: {} of {asked}", self.sweeping.points.len());
        }
        // **Every payload, in order.** This kept only the latest, which was right while each
        // one was the whole run so far; a frame now is only itself, and skipping one is a hole.
        for s in streamed {
            let (json, whole) = match s {
                editor_core::Streamed::Frame(json) => (json, false),
                editor_core::Streamed::Whole(json) => (json, true),
            };
            let run = match viewer_core::Run::from_json(&json) {
                Ok(run) => run.in_celsius(),
                // The editor wrote this JSON one call ago, so the viewer failing to read it
                // back is a wire-format defect, not a user mistake — say so.
                Err(e) => {
                    self.status = format!("the run's own JSON did not read back: {e}");
                    continue;
                }
            };
            // Follow the tail while the run grows, unless the person has scrubbed back — a
            // slider that snatches itself out of a hand is worse than one that lags.
            let follow = self.fresh_run
                || self
                    .run
                    .as_ref()
                    .is_none_or(|v| v.frame + 1 >= v.run.frames.len());
            let start = std::mem::take(&mut self.fresh_run) || self.run.is_none();
            // The camera fits the first run only: a rerun after an edit keeps the view the
            // person turned to, as it did when every payload replaced the run.
            if self.run.is_none() {
                self.needs_fit = true;
            }
            let run = match (&mut self.run, start || whole) {
                // Appended: the frame belongs to the run on screen.
                (Some(view), false) => {
                    let mut grown = std::mem::replace(
                        &mut view.run,
                        viewer_core::Run {
                            title: String::new(),
                            frames: Vec::new(),
                        },
                    );
                    grown.frames.extend(run.frames);
                    grown
                }
                // The first frame of a new run, or the settled whole: it replaces.
                _ => run,
            };
            let last = run.frames.len().saturating_sub(1);
            let frame = if follow {
                last
            } else {
                self.run.as_ref().map_or(last, |v| v.frame.min(last))
            };
            self.run = Some(RunView {
                run,
                frame,
                playing: false,
                last_step: None,
                partial: true,
            });
            self.run_generation += 1;
            self.status = format!("running: {} frame(s) so far", last + 1);
        }
        match ended {
            None => {}
            Some(Job::RunEnded(end)) => {
                self.busy = None;
                let end = end.map(|ran| match ran.end {
                    editor_core::RunEnd::Finished => {
                        self.kept = Some(ran);
                        editor_core::RunEnd::Finished
                    }
                    stopped => stopped,
                });
                match end {
                    Ok(editor_core::RunEnd::Finished) => {
                        if let Some(v) = &mut self.run {
                            v.partial = false;
                            // **And show the last frame.** Pressing run means "compute this and
                            // show me", and what was on screen when a run finished was frame
                            // zero — the initial condition, which is the one frame the reader
                            // already knew. Only on a *finished* run: a stopped one is a prefix,
                            // and jumping to the end of a prefix says it ended there.
                            v.frame = v.run.frames.len().saturating_sub(1);
                            self.status = editor_core::ran(v.run.frames.len());
                        }
                    }
                    Ok(editor_core::RunEnd::Stopped) => {
                        self.status =
                            String::from("stopped — what is on screen is a prefix, not the run");
                    }
                    Err(e) => {
                        // The frames already streamed stay on screen beside the reason the
                        // run ended, which is the view somebody debugging a violation wants.
                        self.status = e;
                    }
                }
                if std::mem::take(&mut self.rerun_owed) {
                    self.start_run();
                }
            }
            Some(Job::Verified(result)) => {
                self.busy = None;
                match result {
                    Ok((report, findings)) => {
                        self.verify = Some((report, findings));
                        self.verify_open = true;
                        self.status = match findings {
                            0 => String::from("verified: no structural findings"),
                            n => format!("verify: {n} finding(s) — see the report"),
                        };
                    }
                    Err(e) => self.status = e,
                }
                if std::mem::take(&mut self.rerun_owed) {
                    self.start_run();
                }
            }
            Some(Job::SweepEnded) => {
                self.busy = None;
                self.status = self.sweeping.finished();
                if std::mem::take(&mut self.rerun_owed) {
                    self.start_run();
                }
            }
            Some(Job::Frames(_)) | Some(Job::Swept(_)) => {
                unreachable!("frames and points are drained above")
            }
        }
    }

    /// Notice an outside write, and apply it only when the pane has nothing to lose.
    fn poll_disk(&mut self) {
        if !self.watch {
            return;
        }
        let due = self
            .last_poll
            .is_none_or(|t| t.elapsed() > Duration::from_millis(400));
        if !due {
            return;
        }
        self.last_poll = Some(Instant::now());
        let Some(disk) = mtime_of(&self.path) else {
            return;
        };
        if Some(disk) == self.known_mtime {
            return;
        }
        if self.dirty {
            // Announced, sticky, and not applied. Which of two writers meant it is not the
            // editor's call; the disk's version waits for an explicit `load`.
            self.status = format!(
                "{} changed on disk while the pane has unsaved edits — press revert to take \
                 the disk's version",
                self.path
            );
            self.known_mtime = Some(disk);
            return;
        }
        match std::fs::read_to_string(&self.path) {
            Ok(t) => {
                self.known_mtime = Some(disk);
                self.text = t;
                // A reload from disk is not an edit -- see `History::reset`.
                self.history.reset(self.text.clone());
                self.recheck();
                self.status = format!("reloaded {} (changed outside)", self.path);
                if self.auto_run && self.checked.error.is_none() {
                    if self.busy.is_some() {
                        // Converge on the latest text: end the in-flight run at the next
                        // frame boundary and owe a fresh one.
                        self.stop.store(true, Ordering::Relaxed);
                        self.rerun_owed = true;
                    } else {
                        self.start_run();
                    }
                }
            }
            Err(e) => self.status = format!("{}: {e}", self.path),
        }
    }
}

impl eframe::App for App {
    /// Give the GPU objects back while there is still a context to give them to.
    ///
    /// The only place it can be done: a `Drop` on the meshes would run after the window is gone and
    /// would have nothing to call, so the buffers and the two programs would stay allocated for the
    /// process's life. Harmless at exit and not harmless as a habit — the same reason
    /// `runtime/gpu`'s context destroys its buffers rather than leaving them to a lazy reclaim.
    fn on_exit(&mut self, gl: Option<&eframe::glow::Context>) {
        if let (Some(gl), Ok(shared)) = (gl, self.gpu.lock()) {
            shared.destroy(gl);
        }
    }

    /// Only while the window is hidden. A shown window builds a frame next, and the frame ticks
    /// at the point it always did — after the start screen and the chooser have had their turn,
    /// neither of which has anything to poll.
    fn logic(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        let hidden = ctx.input(|i| i.viewport().visible()) == Some(false);
        if hidden && self.choosing.is_none() && !self.start {
            self.tick(ctx);
        }
    }

    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        App::ui(self, ui);
    }
}

impl App {
    /// What a frame does that is not drawing: start a `--run`, drain the run thread, look at the
    /// file on disk, and ask to be called again while either has something to say.
    ///
    /// Its own method because eframe 0.34 stopped building frames for a window that is minimized
    /// or occluded and calls `App::logic` instead. Left inside the frame, a stream would stop
    /// draining and **Run on change** would stop answering the script that writes the file the
    /// moment the window was covered — the live loop is the case where nobody is looking at it.
    /// 0.31 slept a minimized window and still called the frame.
    fn tick(&mut self, ctx: &egui::Context) {
        if self.run_at_once {
            self.run_at_once = false;
            if self.checked.error.is_none() {
                self.start_run();
            } else {
                self.status = format!("--run: the scene does not check out: {}", self.status);
            }
        }
        self.poll_jobs();
        self.poll_disk();
        let title = self.window_title();
        if title != self.title {
            ctx.send_viewport_cmd(egui::ViewportCommand::Title(title.clone()));
            self.title = title;
        }
        if self.busy.is_some() {
            // A stream draws itself; without this, frames wait for a mouse wiggle.
            ctx.request_repaint_after(Duration::from_millis(60));
        } else if self.watch {
            ctx.request_repaint_after(Duration::from_millis(400));
        }
    }

    /// The file open, and `ran` once a run of it has finished.
    ///
    /// **The one thing outside the window that can tell a run has finished.** `take.ps1` waited a
    /// fixed fifteen seconds and photographed whatever was drawn, under a caption that is a
    /// finished run; on a slower machine or a heavier scene that was a run in progress under the
    /// caption of a finished one, and nothing would have said so. It waits for this instead.
    /// `ran` only for a run that *finished*: a stopped one leaves `partial` set, and so does one
    /// that ended in an error.
    fn window_title(&self) -> String {
        if self.start || self.choosing.is_some() {
            return String::from(WINDOW_TITLE);
        }
        let name = std::path::Path::new(&self.path)
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or(self.path.as_str());
        let ran = self.busy.is_none() && self.run.as_ref().is_some_and(|v| !v.partial);
        format!("{WINDOW_TITLE} — {name}{}", if ran { ", ran" } else { "" })
    }

    /// One frame of interface, from the root `Ui` alone.
    ///
    /// Split out of [`eframe::App::ui`] so a frame can be built **without a window**. The
    /// `eframe::Frame` argument was already unused — it is `_frame` — so nothing here ever needed
    /// eframe, and the shaded viewport is a `PaintCallback` that a headless run records and only
    /// `--pixels` executes, so no GL context is needed either.
    ///
    /// That is what `--ui-dump` runs. Before it existed the editor could not be looked at except
    /// by opening it, which is the same position the HTML report was in before `tools/report-check`
    /// — and this repository has already paid for that once: the viewport was handed a rect of zero
    /// width, drew nothing correctly, and cost an afternoon in the renderer before anybody printed
    /// the rect.
    fn ui(&mut self, ui: &mut egui::Ui) {
        // egui 0.34 hands a frame the root `Ui` rather than a `Context`, and panels are added to
        // that `Ui`. The context is still what input, memory and repaints are asked of; it is a
        // cheap handle, cloned so it can be read while `ui` is lent to a panel.
        let ctx = &ui.ctx().clone();
        // **Before anything else, and instead of it.** No menu bar, no toolbar, no panels: there is
        // nothing yet for any of them to act on, and a window of disabled controls is a worse
        // answer to "what now" than two buttons.
        // The chooser, which is the second half of the start screen rather than a window over
        // it: there is still nothing open, and the way back is a button on it.
        //
        // **Two screens.** New project offers the forty-eight shipped scenes by what they are a
        // simulation of; `Custom…` opens the list of kinds. The first screen asked the kind
        // question directly and answered it in the format's vocabulary — `bar`, `block`, `hall` —
        // which is right for a file and wrong for somebody deciding what to make.
        if self.choosing.is_some() && self.picking {
            let mut made = crate::start::Made::Nothing;
            egui::CentralPanel::default().show(ui, |ui| {
                made = crate::start::presets(ui, &mut self.area, &mut self.art);
            });
            match made {
                crate::start::Made::Back => {
                    self.choosing = None;
                    self.picking = false;
                }
                crate::start::Made::Custom => self.picking = false,
                crate::start::Made::Preset(i) => {
                    let preset = &pantometry_world::presets::PRESETS[i];
                    self.open_text(
                        preset.json.to_string(),
                        preset.files,
                        format!(
                            "a new scene from {} — save it to give it a name",
                            preset.title
                        ),
                    );
                }
                // **Named, not `_`.** This was `_ => {}`, which absorbed `Create` as well as
                // `Nothing` — so a Create affordance added to this screen would have done nothing
                // at all, with no compiler warning, because the catch-all already covered it.
                crate::start::Made::Nothing => {}
                crate::start::Made::Create => {
                    unreachable!("the preset screen has no Create; the kinds screen does")
                }
            }
            return;
        }
        if let Some(ticked) = self.choosing.as_mut() {
            let mut made = crate::start::Made::Nothing;
            let mut ticked = std::mem::take(ticked);
            egui::CentralPanel::default().show(ui, |ui| {
                made = crate::start::chooser(ui, &mut ticked);
            });
            match made {
                // **The ticks survive going back.** `ticked` was taken out of `self.choosing` at
                // the top of this block, and this arm neither restored it nor consumed it — so
                // `self.choosing` stayed `Some({})` and every checkbox cleared. It did not matter
                // while `Back` meant "leave the chooser"; it does now that it means "up one level
                // to the pictures", because `Custom…` comes straight back to this screen.
                crate::start::Made::Back => {
                    self.choosing = Some(ticked);
                    self.picking = true;
                    return;
                }
                crate::start::Made::Preset(i) => {
                    // **Custom can start from a preset.** Ticking a scene's kinds rather than
                    // opening it: what somebody wants from "start from that one" while building
                    // their own is its *physics*, not its numbers. The control is the combo box
                    // at the top of `start::chooser`, which this arm went without for a while —
                    // the wiring was here and nothing on the screen could reach it.
                    for k in pantometry_world::presets::PRESETS[i].kinds {
                        ticked.insert((*k).to_string());
                    }
                    self.choosing = Some(ticked);
                    return;
                }
                crate::start::Made::Custom => {
                    unreachable!("the kinds screen is what Custom opens; it does not offer it")
                }
                crate::start::Made::Create => {
                    let kinds: Vec<&str> = ticked.iter().map(String::as_str).collect();
                    let text = pantometry_world::templates::scene(&kinds);
                    let said = format!(
                        "a new scene of {} — save it to give it a name",
                        kinds.join(", ")
                    );
                    self.open_text(text, &[], said);
                }
                crate::start::Made::Nothing => self.choosing = Some(ticked),
            }
            return;
        }
        if self.start {
            let mut chose = crate::start::Chose::Nothing;
            egui::CentralPanel::default().show(ui, |ui| {
                chose = crate::start::screen(ui, &self.recent);
            });
            match chose {
                crate::start::Chose::New => {
                    self.choosing = Some(std::collections::BTreeSet::new());
                    self.picking = true;
                }
                crate::start::Chose::Open(p) => self.open(p),
                crate::start::Chose::Nothing => {}
            }
            return;
        }

        self.tick(ctx);

        // A menu bar. What belongs in one is everything a reader needs occasionally and should
        // not have to find on a crowded strip: which panels are on screen, what the viewport
        // draws, and the two file operations.
        egui::Panel::top("menu").show(ui, |ui| {
            // Wrapped for the reason the toolbar is: `menu::bar` is a plain horizontal row, and
            // below about 160 points `Domain` was laid out at x=114..157 of the window and clipped
            // by its edge. Measured through `--ui-dump`'s `cut`, which is what that column counts.
            ui.horizontal_wrapped(|ui| {
                menu(ui, "File", |ui| {
                    if ui.button("Open…").clicked() {
                        if let Some(p) = crate::start::pick() {
                            self.open(p);
                        }
                        ui.close();
                    }
                    // **The list, where the editor is.** It was only on the start screen, and
                    // nothing in the editor goes back to that screen: a person with a scene open
                    // had the file dialog and nothing else for the scene they had open before.
                    // The same entries, the same rule for one that has gone — named, greyed and
                    // not a way in.
                    let mut chosen: Option<String> = None;
                    ui.add_enabled_ui(!self.recent.is_empty(), |ui| {
                        ui.menu_button("Open recent", |ui| {
                            for r in &self.recent {
                                let name = crate::start::shown_name(&r.path);
                                if r.there {
                                    if ui.button(&name).on_hover_text(&r.path).clicked() {
                                        chosen = Some(r.path.clone());
                                    }
                                } else {
                                    ui.add_enabled(
                                        false,
                                        egui::Button::new(format!("{name} — missing")),
                                    )
                                    .on_disabled_hover_text(&r.path);
                                }
                            }
                        })
                        .response
                        .on_disabled_hover_text("nothing has been opened yet");
                    });
                    if let Some(p) = chosen {
                        self.open(p);
                        ui.close();
                    }
                    // **Named for what it does.** It re-reads the path already in the toolbar's
                    // box, which is a revert; called `Load`, it was the only thing on this menu
                    // that looked like a way to open a different file, and it was not one.
                    if ui.button("Revert").clicked() {
                        self.load_from_disk();
                        ui.close();
                    }
                    ui.separator();
                    if ui.button("Save").clicked() {
                        self.save_to_disk();
                        ui.close();
                    }
                    if ui.button("Save as…").clicked() {
                        if let Some(p) = crate::start::pick_save(&self.path) {
                            self.path = p;
                            self.save_to_disk();
                            self.keep_on_list(crate::start::list_file().as_deref());
                        }
                        ui.close();
                    }
                    // **The run, written out** — the file `pantometry run` writes, chosen by the
                    // extension typed or picked. Greyed with the reason while there is no
                    // finished run, rather than offered and then refused.
                    let why = self.cannot_export();
                    let export = ui
                        .add_enabled(why.is_none(), egui::Button::new("Export run…"))
                        .on_disabled_hover_text(why.unwrap_or_default());
                    if export.clicked() {
                        if let Some(p) = crate::start::pick_export(&self.path) {
                            self.export_to(&p);
                        }
                        ui.close();
                    }
                    ui.separator();
                    if ui.button("Quit").clicked() {
                        ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
                    }
                });
                menu(ui, "Edit", |ui| {
                    // **Undo is over the editor's own edits, not over typing.** The text pane
                    // is bound straight to the buffer and egui keeps a fine-grained undo for
                    // what it has focus over; taking that over would mean reimplementing
                    // keystroke coalescing to no benefit. What this covers is everything the
                    // editor does to the scene on the user's behalf -- a value, a string, a
                    // domain added or removed, a placement, a drag, a nudge -- and those are
                    // the ones with nothing on screen to type back.
                    let can_undo = self.history.can_undo();
                    let can_redo = self.history.can_redo();
                    if ui
                        .add_enabled(can_undo, egui::Button::new("Undo	Ctrl+Z"))
                        .clicked()
                    {
                        self.take_back(true);
                        ui.close();
                    }
                    if ui
                        .add_enabled(can_redo, egui::Button::new("Redo	Ctrl+Shift+Z"))
                        .clicked()
                    {
                        self.take_back(false);
                        ui.close();
                    }
                    ui.separator();
                    // **The gizmo, in Edit rather than View**, because it changes what a drag
                    // does to the scene rather than what the scene looks like. `View` is the
                    // menu of pictures.
                    ui.label("Handles");
                    if ui.radio(self.gizmo == Gizmo::Move, "Move	W").clicked() {
                        self.gizmo = Gizmo::Move;
                        self.grabbed = None;
                        self.grip = None;
                    }
                    if ui.radio(self.gizmo == Gizmo::Turn, "Turn	E").clicked() {
                        self.gizmo = Gizmo::Turn;
                        self.grabbed = None;
                        self.grip = None;
                    }
                    ui.separator();
                    ui.label(format!(
                        "{} back, {} forward",
                        self.history.steps_back(),
                        self.history.steps_forward()
                    ));
                });
                menu(ui, "View", |ui| {
                    // **Two pictures, not two styles.** Shaded draws the boundary of what is
                    // present, lit and depth-tested, which is what a solid looks like. Cells draws
                    // every sample as a translucent splat composited far to near, which is what is
                    // *inside* it. Neither is a rendering of the other and the labels say which
                    // question each answers.
                    ui.label(egui::RichText::new("Viewport").weak().size(11.0));
                    ui.radio_value(&mut self.shaded, true, "Shaded surfaces");
                    ui.radio_value(&mut self.shaded, false, "Cells (see inside)");
                    // For the scenes with nothing to place, whose viewport is their readings
                    // against time. It changes the picture, so it is here and not in a panel.
                    ui.checkbox(&mut self.log_readings, "Readings on log axes");
                    ui.checkbox(&mut self.draw_counts, "What the shaded pass drew");
                    ui.separator();
                    // **Solo is the outliner's.** It acts on the *selection*, and the
                    // outliner is where a selection is made — so the checkbox sits in its header,
                    // beside the thing it filters, with its state visible without opening
                    // anything. This was the eighth place a command was offered twice: seven came
                    // off the toolbar because a menu already held them, and this one went the
                    // other way, because here the panel is the better home and the menu was the
                    // copy.
                    // A third picture, and the menu says what each is for the same reason the
                    // other two do: a surface says where the object is, a splat cloud says what is
                    // inside it, and an isosurface says where a *value* is. None is a rendering of
                    // either other.
                    // **The toggle is here; the level is not.** A menu is where a thing is turned
                    // on and where a command is issued. It is not where a *continuous* value is set:
                    // the level's whole point is watching the surface move as you drag it, and the
                    // open menu was over the viewport it moves in. The slider and the two notes that
                    // go with it are on the strip at the bottom of the viewport now, beside the frame
                    // slider and under the colour bar whose scale they share.
                    let mut on = self.iso.is_some();
                    if ui.checkbox(&mut on, "Isosurface at a value").changed() {
                        // Opens at the middle of whatever the run's scale is, because a level
                        // outside the range draws nothing and an empty viewport reads as broken.
                        self.iso = on.then(|| self.iso_default()).flatten();
                    }
                    // **A section, to see inside.** Turned on and pointed here, for the reason the
                    // isosurface is: where it sits is a continuous value, and that slider is on the
                    // strip under the stage, where the cut can be watched as it moves.
                    let mut cut = self.section.is_some();
                    if ui.checkbox(&mut cut, "Section").changed() {
                        self.section = cut.then(|| self.section_through_middle(2, true));
                    }
                    if let Some(s) = self.section {
                        ui.horizontal(|ui| {
                            ui.label("normal to");
                            for (axis, name) in ["x", "y", "z"].into_iter().enumerate() {
                                if ui.selectable_label(s.axis == axis, name).clicked() {
                                    self.section = Some(self.section_through_middle(axis, s.above));
                                }
                            }
                        });
                        let mut flip = !s.above;
                        let word = format!("Keep the +{} side", ["x", "y", "z"][s.axis]);
                        if ui.checkbox(&mut flip, word).changed() {
                            self.section = Some(viewer_core::Section { above: !flip, ..s });
                        }
                    }
                    ui.separator();
                    if ui.button("Show everything").clicked() {
                        self.hidden.clear();
                        self.solo = false;
                    }
                    ui.separator();
                    if ui.button("Fit view").clicked() {
                        self.needs_fit = true;
                        ui.close();
                    }
                    if ui
                        .add_enabled(
                            self.selected.is_some(),
                            egui::Button::new("Frame selection"),
                        )
                        .clicked()
                    {
                        self.frame_selection();
                        ui.close();
                    }
                    // **Where the eye is, by name.** A drag reaches any of these only by luck, and
                    // a front or a top view is the one a drawing is read in. The keys are the
                    // digits in this order, because a numeric keypad is not on every keyboard.
                    ui.separator();
                    ui.label("Look from");
                    for (i, view) in viewer_core::StandardView::ALL.into_iter().enumerate() {
                        if ui
                            .add(egui::Button::new(view.name()).shortcut_text(format!("{}", i + 1)))
                            .clicked()
                        {
                            self.look(view);
                            ui.close();
                        }
                    }
                });
                // Adding and removing a domain, which used to mean typing an object into the
                // text pane from memory. The list is `pantometry-world`'s, so a twentieth domain
                // appears here without this file learning about it.
                // **What the window is made of, which is not what the view shows.** `View`
                // held eleven items doing three jobs — how the viewport draws, which panels are on
                // screen, and where the camera goes — while every other menu did one. These three
                // are the ones that are not about the picture at all: they are the window's
                // furniture, and `Window` is where a person looks for them.
                //
                // A seventh menu against three fewer items in the largest one. The count went the
                // wrong way and the mixing went the right way, which is the trade this makes on
                // purpose: a menu whose name predicts its contents is worth more than one fewer
                // name to read.
                menu(ui, "Window", |ui| {
                    ui.checkbox(&mut self.show_outliner, "Outliner");
                    ui.checkbox(&mut self.show_inspector, "Inspector");
                    ui.checkbox(&mut self.show_text, "Settings and source");
                    ui.checkbox(&mut self.show_assets, "Assets");
                    ui.checkbox(&mut self.show_results, "Results");
                });
                menu(ui, "Domain", |ui| {
                    let mut wanted: Option<&str> = None;
                    ui.menu_button("Add", |ui| {
                        for t in editor_core::TEMPLATES {
                            if ui.button(t.kind).on_hover_text(t.about).clicked() {
                                wanted = Some(t.kind);
                                ui.close();
                            }
                        }
                    });
                    if let Some(kind) = wanted {
                        match editor_core::add_domain(&self.text, kind) {
                            Ok(text) => {
                                self.history.commit(self.text.clone());
                                self.text = text;
                                self.history.commit(self.text.clone());
                                self.dirty = true;
                                self.recheck();
                                self.status = format!("added a {kind}");
                            }
                            Err(why) => self.status = why,
                        }
                        ui.close();
                    }
                    ui.separator();
                    // Only a row that *is* a domain. `selected` can be a reading or a group, and
                    // the core answers `None` for those rather than this file deciding.
                    let selected = self
                        .selected
                        .as_deref()
                        .and_then(editor_core::domain_named)
                        .map(str::to_string);
                    let label = match &selected {
                        Some(name) => format!("Delete {name}"),
                        None => "Delete (select a domain)".to_string(),
                    };
                    if ui
                        .add_enabled(selected.is_some(), egui::Button::new(label))
                        .clicked()
                    {
                        let name = selected.expect("enabled only when there is one");
                        match editor_core::remove_domain(&self.text, &name) {
                            Ok(text) => {
                                self.history.commit(self.text.clone());
                                self.text = text;
                                self.history.commit(self.text.clone());
                                self.dirty = true;
                                self.selected = None;
                                self.recheck();
                                self.status = format!("removed {name}");
                            }
                            Err(why) => self.status = why,
                        }
                        ui.close();
                    }
                });
                menu(ui, "Run", |ui| {
                    let runnable = self.checked.error.is_none() && self.busy.is_none();
                    if ui.add_enabled(runnable, egui::Button::new("Run")).clicked() {
                        self.start_run();
                        ui.close();
                    }
                    if ui
                        .add_enabled(self.busy.is_some(), egui::Button::new("Stop"))
                        .clicked()
                    {
                        self.stop.store(true, Ordering::Relaxed);
                        ui.close();
                    }
                    ui.separator();
                    if ui
                        .add_enabled(runnable, egui::Button::new("Verify"))
                        .clicked()
                    {
                        self.start_verify();
                        ui.close();
                    }
                    ui.checkbox(&mut self.deep, "Measure convergence order")
                        .on_hover_text(DEEP_VERIFY);
                    ui.separator();
                    if ui.button("Sweep a value…").clicked() {
                        self.sweeping.open = true;
                        ui.close();
                    }
                });
                menu(ui, "Watch", |ui| {
                    ui.checkbox(&mut self.watch, "Watch file");
                    ui.checkbox(&mut self.auto_run, "Run on change");
                });
            });
        });

        egui::Panel::top("bar").show(ui, |ui| {
            // **Wrapped, because a row of controls that does not fit loses its end silently.**
            // Measured through `--ui-dump` at the moment it gained one: in a 700-point window
            // `fit view` was laid out at x=704..746 — outside the window, drawn, clipped by the
            // panel and so invisible and unclickable; at 500 points the last three controls
            // (`watch file`, `run on change`, `fit view`) were not laid out at all. Neither
            // showed up as an elided label, because egui does not elide a button's text: the row
            // overflows instead. Wrapping is the one-word fix that keeps every control reachable
            // at every width, and `nothing_is_drawn_past_the_right_edge` is the check that failed
            // before it and holds it now.
            ui.horizontal_wrapped(|ui| {
                // **Labels laid out whole**, for the reason `results::row` gives: in a wrapping
                // row egui lays a wrapping label out from the row's left edge, so once a scene was
                // edited, `edited` claimed the box the file's name sat in and `--ui-dump` counted
                // the two as one string over another — `overlap=1` on every edited frame.
                ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
                // **The name, not a field.** This was an editable path 220 points wide, and it
                // was the only way into a file on disk — which is why it was a control at all.
                // `Open…` and `Save as…` are that now, so what is left is the question it also
                // answered: which file am I in. A name answers that; a path a person has to read
                // sideways does not, and the full one is a hover away.
                let name = std::path::Path::new(&self.path)
                    .file_name()
                    .map_or_else(|| self.path.clone(), |n| n.to_string_lossy().into_owned());
                ui.label(egui::RichText::new(name).strong())
                    .on_hover_text(&self.path);
                if self.dirty {
                    ui.label(egui::RichText::new("edited").weak());
                }
                ui.separator();
                let runnable = self.checked.error.is_none() && self.busy.is_none();
                if ui.add_enabled(runnable, egui::Button::new("run")).clicked() {
                    self.start_run();
                }
                if let Some(("running", _)) = self.busy {
                    if ui.button("stop").clicked() {
                        self.stop.store(true, Ordering::Relaxed);
                    }
                }
                if ui
                    .add_enabled(runnable, egui::Button::new("verify"))
                    .clicked()
                {
                    self.start_verify();
                }
                ui.checkbox(&mut self.deep, "measure order")
                    .on_hover_text(DEEP_VERIFY);
                ui.separator();
                if ui.button("fit view").clicked() {
                    self.needs_fit = true;
                }
                // The transport, beside the run controls rather than buried under the canvas: a
                // reader stepping through a run reaches for it constantly.
                if let Some(view) = &mut self.run {
                    let frames = view.run.frames.len();
                    if frames > 1 {
                        ui.separator();
                        if ui
                            .button("|<")
                            .on_hover_text("first frame (Home)")
                            .clicked()
                        {
                            view.frame = 0;
                            view.playing = false;
                        }
                        if ui
                            .button("<")
                            .on_hover_text("previous frame (left)")
                            .clicked()
                        {
                            view.frame = (view.frame + frames - 1) % frames;
                            view.playing = false;
                        }
                        let label = if view.playing { "pause" } else { "play" };
                        if ui.button(label).on_hover_text("space").clicked() {
                            view.playing = !view.playing;
                            view.last_step = None;
                        }
                        if ui.button(">").on_hover_text("next frame (right)").clicked() {
                            view.frame = (view.frame + 1) % frames;
                            view.playing = false;
                        }
                        if ui.button(">|").on_hover_text("last frame (End)").clicked() {
                            view.frame = frames - 1;
                            view.playing = false;
                        }
                    }
                }
            });
        });

        // Keys, because comparing two frames means pressing the same thing twice and a small
        // button is the wrong target for that. Skipped while the text pane has focus, or the
        // space bar would step the run instead of typing a space into the scene.
        let typing = ctx.memory(|m| m.focused().is_some());

        // **Undo, and the focus guard is the function's own.** `shortcut` refuses while a widget
        // has focus, because a focused text field owns its undo; putting this inside the
        // `if !typing` block below would pass a constant and leave that refusal untested in
        // everything but a test.
        //
        // Outside the `frames > 1` guard too: undo is about the scene, and the whole point is
        // that it works before anything has been run.
        let step = ctx.input(|i| {
            editor_core::edit::shortcut(
                i.modifiers.command,
                i.modifiers.shift,
                i.key_pressed(egui::Key::Z),
                i.key_pressed(egui::Key::Y),
                typing,
            )
        });
        if let Some(step) = step {
            self.take_back(step == editor_core::edit::Step::Back);
        }

        // W and E, which is what a person arrives from Blender or Unreal expecting. Guarded on
        // focus like everything else here, or they would be two letters somebody cannot type.
        if !typing {
            let wanted = ctx.input(|i| {
                if i.key_pressed(egui::Key::W) {
                    Some(Gizmo::Move)
                } else if i.key_pressed(egui::Key::E) {
                    Some(Gizmo::Turn)
                } else {
                    None
                }
            });
            // The standard views, on the digits in the View menu's order.
            let view = ctx.input(|i| {
                const KEYS: [egui::Key; 7] = [
                    egui::Key::Num1,
                    egui::Key::Num2,
                    egui::Key::Num3,
                    egui::Key::Num4,
                    egui::Key::Num5,
                    egui::Key::Num6,
                    egui::Key::Num7,
                ];
                KEYS.iter()
                    .position(|k| i.key_pressed(*k))
                    .map(|n| viewer_core::StandardView::ALL[n])
            });
            if let Some(view) = view {
                self.look(view);
            }
            if let Some(g) = wanted {
                if self.gizmo != g {
                    self.gizmo = g;
                    // Dropped, not carried: a grip is a point on a ring and means nothing to an
                    // arrow, and a handle index held across a mode change would be a drag the
                    // user started on a control that is no longer there.
                    self.grabbed = None;
                    self.grip = None;
                    self.status = match g {
                        Gizmo::Move => String::from("handles: move"),
                        Gizmo::Turn => String::from("handles: turn"),
                    };
                }
            }
        }

        if !typing {
            let frames = self.run.as_ref().map_or(0, |v| v.run.frames.len());
            if frames > 1 {
                let (mut step, mut jump, mut toggle) = (0i64, None, false);
                ctx.input(|i| {
                    if i.key_pressed(egui::Key::ArrowLeft) {
                        step -= 1;
                    }
                    if i.key_pressed(egui::Key::ArrowRight) {
                        step += 1;
                    }
                    if i.key_pressed(egui::Key::Home) {
                        jump = Some(0);
                    }
                    if i.key_pressed(egui::Key::End) {
                        jump = Some(frames - 1);
                    }
                    if i.key_pressed(egui::Key::Space) {
                        toggle = true;
                    }
                });
                if let Some(view) = &mut self.run {
                    if toggle {
                        view.playing = !view.playing;
                        view.last_step = None;
                    }
                    if let Some(f) = jump {
                        view.frame = f;
                        view.playing = false;
                    }
                    if step != 0 {
                        let n = frames as i64;
                        view.frame = (((view.frame as i64 + step) % n + n) % n) as usize;
                        view.playing = false;
                    }
                }
            }
        }

        // Playback, on a clock. Sixteen frames a second: a run is not a film and a reader is
        // comparing frames, not watching one.
        if let Some(view) = &mut self.run {
            let frames = view.run.frames.len();
            if view.playing && frames > 1 {
                let due = view
                    .last_step
                    .is_none_or(|t| t.elapsed() >= Duration::from_millis(62));
                if due {
                    view.frame = (view.frame + 1) % frames;
                    view.last_step = Some(Instant::now());
                }
                ctx.request_repaint_after(Duration::from_millis(20));
            }
        }

        egui::Panel::bottom("status").show(ui, |ui| {
            // **Three facts, in reading order.** What is wrong with the document, what you just
            // did, and what the editor is doing on its own — the last against the right edge.
            //
            // Wrapped in a plain `horizontal` this row stopped wrapping, a `horizontal` being one
            // line by definition, and the narrow-window notice — 380 points of it — was drawn past
            // the edge of a 420-point window and clipped; `--ui-dump`'s `cut` column found that in
            // the commit that caused it. A `right_to_left` row places the first widget added at
            // the right, so the indicator goes in first and everything else is nested in a
            // left-to-right layout inside what is left, which is also what stops the error being
            // pushed to the right-hand side of the window as it was for one commit.
            ui.with_layout(egui::Layout::right_to_left(egui::Align::TOP), |ui| {
                // **What the editor does when nobody clicks anything, said where a person looks
                // to find out what it is doing.** These were two checkboxes on the toolbar, which
                // is the wrong place for the same reason `measure order` is the right one: it
                // changes what a button does when you press it, so it belongs beside that button,
                // and these change what happens without anyone pressing anything. The toggles are
                // in the Watch menu; this is their state.
                let watching = match (self.watch, self.auto_run) {
                    (true, true) => Some("watching the file, running on change"),
                    (true, false) => Some("watching the file"),
                    (false, true) => Some("running on change, but not watching the file"),
                    (false, false) => None,
                };
                if let Some(what) = watching {
                    ui.label(egui::RichText::new(what).weak());
                }
                // **Solo, when its control is not on screen.** The checkbox is in the outliner's
                // header, so hiding the outliner — from the View menu, or by narrowing the window
                // until it is squeezed out — leaves the viewport drawing one domain out of five
                // with nothing on screen saying why. That is the shape this repository hunts: a
                // picture filtered by a control nobody can see. Said here, in the same place and
                // the same weight as what the editor does on its own, and only while it is true.
                if self.solo && !self.panels_that_fit(ctx.content_rect().width()).0.outliner {
                    ui.label(
                        egui::RichText::new("solo — drawing only the selection")
                            .weak()
                            .color(crate::edit::caution(ui.visuals())),
                    );
                }
                // **Both, not one or the other.** This was `match error { Some => error, None
                // => status }`, so while the text did not parse nothing the editor said about its
                // own actions reached the screen: saving a scene with a missing field wrote the
                // file and reported nothing. The two are facts about different things, and the
                // second is wanted most exactly when the first is true.
                ui.with_layout(egui::Layout::left_to_right(egui::Align::TOP), |ui| {
                    if let Some(e) = self.checked.error.as_deref() {
                        ui.add(
                            egui::Label::new(
                                egui::RichText::new(e).color(egui::Color32::from_rgb(220, 80, 80)),
                            )
                            .wrap(),
                        );
                        ui.separator();
                    }
                    if !self.status.is_empty() {
                        ui.add(egui::Label::new(egui::RichText::new(&self.status).weak()).wrap());
                    }
                });
            });
        });

        // Rebuilt every paint, from the checked scene and whatever the run has produced so far.
        // Cheap — a few hundred rows at most — and the alternative is a cache that goes stale
        // exactly when a streaming run is adding to it.
        let frame_at = self.run.as_ref().map_or(0, |v| v.frame);
        let tree = editor_core::tree(&self.checked, self.run.as_ref().map(|v| &v.run), frame_at);

        // **A size range on every panel, because `default_size` is only where they start.**
        // A side `Panel` grows to whatever its widest child asks for, and one outliner row is a
        // scene's title: "a hot spot in aluminium, meeting a wall of borosilicate halfway: 1
        // domain(s), 0.500 s in 11 frames". Measured on a 1706-pixel window, that row took the
        // outliner to **940 px** and left the viewport nothing at all — a 3D editor showing no 3D,
        // because of a caption. The rows truncate now and the panels have a ceiling.
        //
        // **And the viewport gets a floor**, which the ceiling alone does not give it. Every
        // side `Panel` is laid out before the `CentralPanel`, so the panels take what they ask for
        // and the viewport gets the remainder — including when the remainder is **nothing**. On the
        // default window before this it was exactly that: the paint callback was handed a rect of
        // zero width and drew nothing, correctly, looking precisely like a renderer that did not
        // work. Opening the window larger hid that rather than fixing it.
        //
        // So the panels yield, in the order they are worth least to somebody looking at a picture,
        // and the status bar says which one went. Their `show_*` flags are untouched, so widening
        // the window brings the panel back without anybody having to find the menu item again.
        let (fits, squeezed) = self.panels_that_fit(ctx.content_rect().width());
        // **Only when it changes.** This ran every paint, so at any width where something is
        // squeezed the status bar could say nothing else: an "added parts/rod.stl" was overwritten
        // in the frame it appeared in. It was survivable while the first panel went at 950 points,
        // and was not once the assets went at 1150, which was most windows.
        if squeezed != self.squeezed_was {
            if let Some(note) = squeezed_note(&squeezed) {
                self.status = note;
            }
            self.squeezed_was = squeezed;
        }
        // Each panel's ceiling is its minimum plus its share of what is over the floor, so the
        // three of them together can never take the viewport below `VIEWPORT_FLOOR`.
        //
        // **The ceiling alone, because `size_range` clamps the default too.** Both were written
        // — the ceiling and a `default_size` clamped to it — and sabotage found each of them
        // sufficient on its own: removing either left the panel exactly as wide, at all fourteen
        // widths, because the other did the clamping. Two mechanisms neither of which any test
        // could show to be necessary. The ceiling is the one kept, since it also holds a width a
        // reader has dragged, which `default_size` is not consulted about after the first frame.
        let share = self.panel_budget(ctx.content_rect().width(), &fits);
        let cap = |min: f32, most: f32| (min + share).min(most);
        // **The outliner above the inspector, in one column.** A row is chosen at the top and
        // read at the bottom; the split between them is the reader's to drag.
        if fits.outliner || fits.inspector {
            let least = fits.left_min();
            let most = cap(least, 460.0);
            egui::Panel::left("outliner")
                .resizable(true)
                .default_size(300.0)
                .size_range(least..=most)
                .show(ui, |ui| match (fits.outliner, fits.inspector) {
                    (true, true) => {
                        let room = ui.available_height();
                        let half = (room * 0.45).max(SECTION_MIN);
                        // **Filled to the height it was given.** A panel is as tall as what is in
                        // it and stores that as its size, so "nothing selected", two lines, made
                        // the inspector 90 points tall for the rest of the session.
                        egui::Panel::bottom("inspector")
                            .resizable(true)
                            .frame(egui::Frame::NONE.inner_margin(egui::Margin::symmetric(0, 4)))
                            .default_size(half)
                            .size_range(SECTION_MIN..=(room - SECTION_MIN).max(SECTION_MIN))
                            .show(ui, |ui| {
                                ui.set_min_height(ui.available_height());
                                self.inspector(ui, &tree);
                            });
                        egui::CentralPanel::no_frame().show(ui, |ui| self.outliner(ui, &tree));
                    }
                    (true, false) => self.outliner(ui, &tree),
                    _ => self.inspector(ui, &tree),
                });
        }

        // **The results, under everything but the tree.** Declared after the outliner and before
        // the other panels, so it spans from the tree to the window's right edge: under the view
        // alone it was 374 points wide on the default window, the statistics took 300 of them and
        // the chart beside them drew its time axis's four labels over each other. It is where a
        // commercial package keeps its tables, and for the same reason.
        //
        // Only with a run on screen — before one there is nothing to read, and an empty panel is a
        // fifth of the window saying so. At most a little under half the height between the bars,
        // and never so much that the view keeps less than `VIEWPORT_FLOOR_HEIGHT`; when even the
        // panel's own floor does not fit it goes, and the status bar says so once, as it does for
        // a side panel the width cannot hold.
        if self.show_results {
            if let Some(view) = &self.run {
                let room = ui.available_height();
                let most = (room - VIEWPORT_FLOOR_HEIGHT).min(room * 0.45);
                let short = most < RESULTS_MIN;
                if short != self.results_short_was {
                    if short {
                        self.status = String::from(
                            "the results hidden — the window is too short for them and the view",
                        );
                    }
                    self.results_short_was = short;
                }
                if !short {
                    let prefer = self.selected_domain();
                    egui::Panel::bottom("results")
                        .resizable(true)
                        .default_size(260.0)
                        .size_range(RESULTS_MIN..=most)
                        .show(ui, |ui| {
                            crate::results::panel(
                                ui,
                                &mut self.results,
                                &view.run,
                                view.frame,
                                prefer.as_deref(),
                                self.run_generation,
                            );
                        });
                }
            }
        }

        // **The scene text above the assets, in one column, against the view**: the drag that
        // adds a part crosses one boundary rather than three.
        if fits.text || fits.assets {
            let least = fits.middle_min();
            let most = cap(least, 560.0);
            egui::Panel::left("text")
                .resizable(true)
                .default_size(430.0)
                .size_range(least..=most)
                .show(ui, |ui| {
                    if !fits.text {
                        self.assets_panel(ui);
                        return;
                    }
                    if fits.assets {
                        let room = ui.available_height();
                        egui::Panel::bottom("assets")
                            .resizable(true)
                            .frame(egui::Frame::NONE.inner_margin(egui::Margin::symmetric(0, 4)))
                            .default_size((room * 0.3).max(SECTION_MIN))
                            .size_range(SECTION_MIN..=(room - SECTION_MIN).max(SECTION_MIN))
                            .show(ui, |ui| {
                                ui.set_min_height(ui.available_height());
                                self.assets_panel(ui);
                            });
                    }
                    egui::CentralPanel::no_frame().show(ui, |ui| {
                        // **Two tabs, one model.** The form is what a person sets a simulation up
                        // with; the source is the file it writes, byte for byte. Neither is a copy of
                        // the other: the form reads the text on every frame and writes it by splice.
                        ui.horizontal(|ui| {
                            if ui.selectable_label(!self.source, "Settings").clicked() {
                                self.source = false;
                            }
                            if ui.selectable_label(self.source, "Source").clicked() {
                                self.source = true;
                            }
                        });
                        ui.separator();
                        if let Some(summary) = &self.checked.summary {
                            // **Scrolled, at most two fifths of the section.** The summary and
                            // its notes sat above the form with nothing holding them, and with
                            // the assets under this section rather than in a column of their own
                            // scene 35's four-line clearance note ran down over `Assets` and its
                            // first row.
                            egui::ScrollArea::vertical()
                                .id_salt("summary")
                                .max_height(ui.available_height() * 0.4)
                                .show(ui, |ui| {
                                    ui.label(summary.clone());
                                    for note in &self.checked.notes {
                                        ui.colored_label(
                                            crate::edit::caution(ui.visuals()),
                                            format!("note: {note}"),
                                        );
                                    }
                                });
                            ui.separator();
                        }
                        if self.source {
                            egui::ScrollArea::vertical().show(ui, |ui| {
                                let edit = ui.add(
                                    egui::TextEdit::multiline(&mut self.text)
                                        .code_editor()
                                        .desired_width(f32::INFINITY)
                                        .desired_rows(34),
                                );
                                if edit.changed() {
                                    self.dirty = true;
                                    self.recheck();
                                }
                            });
                        } else {
                            self.settings(ui, &tree);
                        }
                    });
                });
        }

        if self.verify_open {
            let mut open = true;
            if let Some((report, findings)) = &self.verify {
                let title = match findings {
                    0 => "verify — no structural findings".to_string(),
                    n => format!("verify — {n} FINDING(S)"),
                };
                egui::Window::new(title).open(&mut open).show(ctx, |ui| {
                    egui::ScrollArea::both().show(ui, |ui| {
                        ui.label(egui::RichText::new(report.clone()).monospace());
                    });
                });
            }
            self.verify_open = open;
        }

        let sweeping = self
            .busy
            .as_ref()
            .is_some_and(|(label, _)| *label == "sweeping");
        // Why a sweep cannot start now, said beside its button rather than only on the status bar
        // after a press that did nothing.
        let blocked = self
            .busy
            .as_ref()
            .filter(|_| !sweeping)
            .map(|(label, _)| *label);
        if let Some(asked) = self.sweeping.show(ctx, &self.text, sweeping, blocked) {
            match asked {
                crate::sweeping::Asked::Run(p, values) => self.start_sweep(p, values),
                crate::sweeping::Asked::Stop => self.stop.store(true, Ordering::Relaxed),
            }
        }

        egui::CentralPanel::default().show(ui, |ui| {
            // The viewport is the drop target. `dnd_drop_zone` gives back whatever was released
            // over it, and the borrow of `self` inside the closure ends before it is read.
            let (_, dropped) =
                ui.dnd_drop_zone::<String, _>(egui::Frame::default(), |ui| self.viewport(ui));
            if let Some(name) = dropped {
                self.add_asset(&name);
            }
        });
    }
}

/// What the status bar says when panels have gone for want of room, or `None` when none have.
///
/// Every panel is named. One is "hidden — the window is too narrow for it and the view", which is
/// the sentence this has always said; several are listed and the pronoun follows them.
pub fn squeezed_note(dropped: &[&str]) -> Option<String> {
    let (last, rest) = dropped.split_last()?;
    if rest.is_empty() {
        return Some(format!(
            "{last} hidden — the window is too narrow for it and the view"
        ));
    }
    Some(format!(
        "{} and {last} hidden — the window is too narrow for them and the view",
        rest.join(", ")
    ))
}

/// Every file beside `scene` that a domain could read, as paths relative to the scene.
///
/// The scene's own directory and one level below it, which is where the shipped scenes keep
/// theirs — `parts/` and `structures/`. Sorted, so the panel does not reorder itself between
/// frames on a filesystem that does not promise an order.
///
/// **The extensions come from `editor_core::ASSET_EXTENSIONS`** rather than from a list here. A
/// panel offering a file the drop refuses would be a row that looks like the others and fails
/// when used, and two lists is how that happens.
pub fn assets_beside(scene: &str) -> Vec<String> {
    fn gather(out: &mut Vec<String>, prefix: &str, at: &std::path::Path) {
        let Ok(entries) = std::fs::read_dir(at) else {
            return;
        };
        for entry in entries.flatten() {
            let path = entry.path();
            if !path.is_file() {
                continue;
            }
            let Some(ext) = path.extension().and_then(|e| e.to_str()) else {
                continue;
            };
            if !editor_core::ASSET_EXTENSIONS.contains(&ext.to_ascii_lowercase().as_str()) {
                continue;
            }
            if let Some(name) = path.file_name().and_then(|n| n.to_str()) {
                out.push(format!("{prefix}{name}"));
            }
        }
    }

    let dir = match std::path::Path::new(scene).parent() {
        Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(),
        _ => std::path::PathBuf::from("."),
    };
    let mut out = Vec::new();
    gather(&mut out, "", &dir);
    if let Ok(entries) = std::fs::read_dir(&dir) {
        let mut subs: Vec<std::path::PathBuf> = entries
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.is_dir())
            .collect();
        subs.sort();
        for sub in subs {
            if let Some(name) = sub.file_name().and_then(|n| n.to_str()) {
                // A forward slash, whatever this platform writes: the string goes into a scene,
                // and a scene with a backslash in a path is a scene that opens on one machine.
                gather(&mut out, &format!("{name}/"), &sub);
            }
        }
    }
    out.sort();
    out
}

impl App {
    /// Load the file at `path` into the pane, replacing whatever is there.
    fn load_from_disk(&mut self) -> bool {
        match std::fs::read_to_string(&self.path) {
            Ok(t) => {
                self.text = t;
                self.history.reset(self.text.clone());
                self.dirty = false;
                self.known_mtime = mtime_of(&self.path);
                // Text from disk finds its files on disk. Cleared here rather than in `open`,
                // because Revert reads through this too: after a preset, Revert loads whatever
                // `scene.json` the working directory has, and that scene was being served the
                // preset's PDB ahead of its own directory's — and saved beside it next time.
                self.held = &[];
                self.recheck();
                self.rescan_assets();
                self.needs_fit = true;
                self.status = format!("loaded {}", self.path);
                true
            }
            Err(e) => {
                self.status = format!("{}: {e}", self.path);
                false
            }
        }
    }

    /// Why File → Export… cannot write anything now, or `None` when it can.
    fn cannot_export(&self) -> Option<&'static str> {
        if self.kept.is_some() {
            return None;
        }
        Some(match (&self.busy, &self.run) {
            (Some(("running", _)), _) => "the run is still going; export it when it finishes",
            (_, Some(v)) if v.partial => {
                "what is on screen is a prefix of a run that did not finish — run it to the end"
            }
            (_, Some(_)) => "the run on screen did not finish — run it to the end",
            (_, None) => "nothing has run yet — run the scene first",
        })
    }

    /// Write the last finished run to `path`, the kind chosen by its extension — the file
    /// `pantometry run scene.json path` writes for the same scene, through the same function.
    ///
    /// The run that **ran**, not the text in the pane: an edit since the run has not been run, and
    /// a file named for it would be a picture of a scene nobody computed. Its title is the run's.
    /// What the writer left out or chose goes in the status line under the line it wrote, as the
    /// command line prints them.
    fn export_to(&mut self, path: &str) {
        if let Some(why) = self.cannot_export() {
            self.status = format!("not exported: {why}");
            return;
        }
        let Some(kept) = self.kept.as_ref() else {
            return;
        };
        let drawing = crate::export::drawing(
            &kept.scene,
            &self.files(),
            pantometry::view::mesh::Surfaces::Boundary,
        );
        self.status = match crate::export::export(path, &kept.scene.title, &kept.frames, &drawing)
            .and_then(|written| written.write().map(|()| written))
        {
            Ok(written) => std::iter::once(written.wrote)
                .chain(written.said)
                .collect::<Vec<_>>()
                .join("\n"),
            Err(e) => format!("not exported: {e}"),
        };
    }

    /// Write the pane to `path`, and the files it holds beside it.
    ///
    /// A preset's PDB or STL is written where the scene will look for it, so the saved project
    /// opens on its own. Once they are on disk the scene reads them from there, which is what
    /// "beside" means for a file that has a directory.
    fn save_to_disk(&mut self) {
        match std::fs::write(&self.path, &self.text) {
            Ok(()) => {
                self.dirty = false;
                self.known_mtime = mtime_of(&self.path);
                self.status = format!("saved {}", self.path);
            }
            Err(e) => {
                self.status = format!("{}: {e}", self.path);
                return;
            }
        }
        if self.held.is_empty() {
            return;
        }
        match write_held(&Beside::of(&self.path).0, self.held) {
            Ok(notes) => {
                self.held = &[];
                if !notes.is_empty() {
                    self.status = format!("{}; {}", self.status, notes.join("; "));
                }
                self.recheck();
                self.rescan_assets();
            }
            // Kept held: the scene still has its files, and says why the disk does not.
            Err(e) => self.status = format!("{}; {e}", self.status),
        }
    }

    /// Look from a standard direction, keeping the framing and the zoom — what a drag keeps.
    ///
    /// Not refitted, because a refit is to the whole world and would throw away a framing held on
    /// the selection; Fit view is one key away when a view leaves the subject too big or small.
    fn look(&mut self, view: viewer_core::StandardView) {
        self.camera.look(view);
        self.status = format!("looking from the {}", view.name().to_lowercase());
    }

    /// Put the camera on the selection's box, if it has one.
    fn frame_selection(&mut self) {
        self.pending_frame = true;
    }

    /// The framing this paint draws in, after whatever the camera was asked to do since the last.
    ///
    /// **Frame selection re-frames: the selection's box becomes the framing.** It used to keep the
    /// whole scene's framing and move only the focal length, on the argument that re-centring
    /// "would move everything else relative to it". That argument is not true of this viewport:
    /// every reader — the handles, the shaded batches, the flat painter, the labels, the scale bar,
    /// the probe — takes the one framing settled here, so changing it moves nothing relative to
    /// anything else. What it does move is the subject from the edge of `f32` to the middle of it.
    ///
    /// And that is the whole problem with the old design, measured on scene 14, which holds a
    /// 20 mm bar, a 4.4 m room and orbits spanning 2.7e11 m. Under the world's framing the bar is
    /// `7.5e-14` of a span: `Framing::local` puts both its ends on the same `f32`,
    /// `[0.031563334, 0.06726968, -0.010378995]`, and no focal length separates two vertices that
    /// are one number. `Camera::fit` also measured the box from the *framing's* centre, 2.0e10 m
    /// from the bar, so "Frame selection" moved the bar to `(0.258, 0.850)` — the top edge of the
    /// viewport — with its two ends `2.4e-13` of the viewport apart. The scene opened on three
    /// planets' markers and the bar could not be looked at at all.
    ///
    /// Everything far from the selection goes off-screen, on the GPU by the clip planes and on the
    /// CPU by `Camera::sees`. **Fit view** clears the hold and returns to the whole world.
    ///
    /// A selection with no size — one body — keeps the current framing and says so: a zero box
    /// has no scale to frame at, and `Framing::of` would invent one metre for it.
    ///
    /// **A stage of another shape shows what the last one did.** The scale is measured in the
    /// stage's height, so a window made narrower kept the model's height and cut its sides off.
    /// The scale changes by the ratio of the two fits, which leaves alone what the reader did.
    fn settle_framing(&mut self, world: [f64; 6], aspect: f64) -> viewer_core::Framing {
        if std::mem::take(&mut self.pending_frame) {
            let want = self
                .selected
                .as_deref()
                .and_then(|p| tree_bounds(&self.checked, self.run.as_ref(), p));
            match want {
                Some(b) if (0..3).any(|a| b[a + 3] > b[a]) => {
                    let framing = viewer_core::Framing::of(b);
                    self.framing_hold = Some(framing);
                    self.camera.fit(b, &framing, aspect, 0.85);
                    self.fitted = Some((b, aspect));
                    // A fit asked for in the same frame is overruled, as it always was: the
                    // selection's fit used to run second and replace the world's.
                    self.needs_fit = false;
                    self.status = format!(
                        "framed on {} — fit view returns to the whole scene",
                        self.selected.as_deref().unwrap_or("the selection")
                    );
                    return framing;
                }
                Some(_) => self.status = "the selection has no size to frame".to_string(),
                None => {}
            }
        }
        if self.needs_fit {
            self.framing_hold = None;
        }
        let framing = *self
            .framing_hold
            .get_or_insert_with(|| viewer_core::Framing::of(world));
        if std::mem::take(&mut self.needs_fit) {
            self.camera.fit(world, &framing, aspect, 0.85);
            self.fitted = Some((world, aspect));
        }
        if let Some((b, was)) = self.fitted.filter(|(_, was)| *was != aspect) {
            let scale_at = |aspect| {
                let mut c = self.camera;
                c.fit(b, &framing, aspect, 0.85);
                c.scale
            };
            let by = scale_at(aspect) / scale_at(was);
            if by.is_finite() && by > 0.0 {
                self.camera.scale *= by;
            }
            self.fitted = Some((b, aspect));
        }
        framing
    }

    /// Whether a row is drawn, given what is hidden and whether the selection is soloed.
    ///
    /// Hiding is by **path prefix**, so hiding a domain hides its field and its readings with it,
    /// which is what a reader means by hiding a domain.
    fn visible(&self, path: &str) -> bool {
        if self
            .hidden
            .iter()
            .any(|h| editor_core::Tree::contains(h, path))
        {
            return false;
        }
        match (&self.solo, &self.selected) {
            (true, Some(sel)) => {
                editor_core::Tree::contains(sel, path) || editor_core::Tree::contains(path, sel)
            }
            _ => true,
        }
    }

    /// Whether a *panel or domain named `name`* is drawn. The viewport asks this.
    ///
    /// A name can appear in the tree twice — as the domain the scene states and as the panel a run
    /// filled it with — and hiding either should hide the drawing, which is one thing.
    fn draws(&self, name: &str) -> bool {
        self.visible(&format!("/run/{name}")) && self.visible(&format!("/domains/{name}"))
    }

    /// The field panel `drawn` is coloured by: another field of it if one was chosen and this run
    /// has it, else itself.
    fn shown(&self, drawn: &str) -> String {
        self.colour_by
            .get(drawn)
            .filter(|f| {
                self.run
                    .as_ref()
                    .is_some_and(|v| v.run.fields_of(drawn).contains(*f))
            })
            .map_or_else(|| drawn.to_string(), String::clone)
    }

    /// Colour `drawn` by `field`, one of its own other fields or itself. Returns `false`, changing
    /// nothing, for a field that is neither — the viewer's `App::colour`, which this mirrors.
    fn colour(&mut self, drawn: &str, field: &str) -> bool {
        if field == drawn {
            self.colour_by.remove(drawn);
        } else if self
            .run
            .as_ref()
            .is_some_and(|v| v.run.fields_of(drawn).iter().any(|f| f == field))
        {
            self.colour_by.insert(drawn.to_string(), field.to_string());
        } else {
            return false;
        }
        true
    }

    /// The asset panel: the files beside this scene that a domain could read.
    ///
    /// **A row is draggable and it is also a button.** The drag is what an asset browser is for.
    /// The button is what a check can reach: a drag is a press, a movement and a release, and
    /// `--ui-dump` drives one point at a time, so a feature reachable only by dragging is a
    /// feature nothing here can say still works. Both call the same [`App::add_asset`].
    fn assets_panel(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new("Assets").strong());
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui
                    .button("rescan")
                    .on_hover_text("read the scene's folder again")
                    .clicked()
                {
                    self.rescan_assets();
                }
            });
        });
        ui.separator();

        // What an unsaved preset carries is not beside it — there is no "beside" yet — so the
        // directory listing below cannot show it, and "no .pdb beside ." under a protein that has
        // one reads as the file being missing.
        for (name, _) in self.held {
            ui.weak(format!("{name} — carried until saved"));
        }

        if self.assets.is_empty() {
            // **Where it looked and what for.** A panel that renders empty and says nothing is
            // indistinguishable from one that is broken, and that is this workspace's oldest
            // defect rather than a hypothetical one.
            let dir = std::path::Path::new(&self.path)
                .parent()
                .map(|d| d.display().to_string())
                .filter(|d| !d.is_empty())
                .unwrap_or_else(|| ".".to_string());
            ui.weak(format!(
                "no .{} beside {dir}",
                editor_core::ASSET_EXTENSIONS.join(" or .")
            ));
            return;
        }

        // Cloned so a row can call back into `self`: a handful of short strings, once a frame.
        let names = self.assets.clone();
        let mut wanted: Option<String> = None;
        egui::ScrollArea::vertical()
            .auto_shrink([false, false])
            .show(ui, |ui| {
                for name in &names {
                    ui.horizontal(|ui| {
                        if ui
                            .button("+")
                            .on_hover_text("add it to the scene")
                            .clicked()
                        {
                            wanted = Some(name.clone());
                        }
                        ui.dnd_drag_source(
                            egui::Id::unique(("asset", name.as_str())),
                            name.clone(),
                            |ui| {
                                ui.label(egui::RichText::new(name).monospace().size(11.0));
                            },
                        )
                        .response
                        .on_hover_text("drag onto the view, or press +");
                    });
                }
            });
        if let Some(name) = wanted {
            self.add_asset(&name);
        }
    }

    /// Read the scene's folder again. Called where the path changes, not every frame: this is a
    /// directory listing and the editor draws sixty of them a second.
    fn rescan_assets(&mut self) {
        self.assets = assets_beside(&self.path);
    }

    /// Add `relative` to the scene as whatever its extension says it is, and recheck.
    ///
    /// The file is read from beside the scene, which is the same place `Beside` will look when the
    /// build opens it — so a row that adds cleanly is a row the build can resolve. A failure at
    /// either step leaves the text alone and says why in the status bar, for the reason the
    /// inspector's splices do: a half-applied edit is the worst outcome available here.
    fn add_asset(&mut self, relative: &str) {
        let dir = std::path::Path::new(&self.path)
            .parent()
            .map(|d| d.to_path_buf())
            .unwrap_or_default();
        let full = dir.join(relative);
        let bytes = match std::fs::read(&full) {
            Ok(b) => b,
            Err(e) => {
                self.status = format!("{}: {e}", full.display());
                return;
            }
        };
        match editor_core::asset_domain(relative, &bytes)
            .and_then(|domain| editor_core::add_domain_json(&self.text, &domain))
        {
            Ok(text) => {
                self.history.commit(self.text.clone());
                self.text = text;
                self.history.commit(self.text.clone());
                self.dirty = true;
                self.recheck();
                self.needs_fit = true;
                self.status = format!("added {relative}");
            }
            Err(why) => self.status = why,
        }
    }

    /// Whether a row's children are out of sight.
    ///
    /// A list inside an entry starts shut, where every other row starts open: scene 48's three
    /// bodies have forty-eight balls, and open they put the domain after them two screens down.
    fn folded(&self, path: &str) -> bool {
        self.collapsed.contains(path) != within_an_entry(path)
    }

    /// Open every row above `path`, so what was just added or picked is there to be seen.
    fn reveal(&mut self, path: &str) {
        for (at, _) in path.match_indices('/').skip(1) {
            let above = &path[..at];
            if self.folded(above) {
                self.fold(above);
            }
        }
    }

    /// Shut a row that is open, or open one that is shut.
    fn fold(&mut self, path: &str) {
        if !self.collapsed.remove(path) {
            self.collapsed.insert(path.to_string());
        }
    }

    /// The outliner: what is in this scene, as a tree you can select, hide and collapse.
    fn outliner(&mut self, ui: &mut egui::Ui, tree: &editor_core::Tree) {
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new("Outliner").strong());
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.checkbox(&mut self.solo, "solo")
                    .on_hover_text("draw only the selection");
            });
        });
        ui.separator();
        egui::ScrollArea::vertical()
            .auto_shrink([false, false])
            .show(ui, |ui| {
                // Rows whose parent is collapsed are skipped, and so are their children: a
                // collapsed branch has to hide the whole branch, not one level of it.
                let mut hide_below: Option<usize> = None;
                for (i, node) in tree.nodes.iter().enumerate() {
                    if let Some(d) = hide_below {
                        if node.depth > d {
                            continue;
                        }
                        hide_below = None;
                    }
                    let has_children = tree.nodes.get(i + 1).is_some_and(|n| n.depth > node.depth);
                    let is_collapsed = self.folded(&node.path);
                    if has_children && is_collapsed {
                        hide_below = Some(node.depth);
                    }
                    let selected = self.selected.as_deref() == Some(node.path.as_str());
                    let shown = self.visible(&node.path);

                    ui.horizontal(|ui| {
                        ui.add_space(node.depth as f32 * 12.0);
                        // **Painted, not typed.** Every icon in this column was a codepoint the
                        // bundled face does not have — `\u{25b8}`, `\u{25be}`, `\u{25cf}`,
                        // `\u{25cb}` and `\u{2013}` — so the whole column drew missing-glyph
                        // squares, two per row. A screenshot is the only thing that could have
                        // said so: `--ui-dump` reports the *string*, and the string is fine.
                        if has_children {
                            let (rect, _) = ui
                                .allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::hover());
                            let icon = ui.interact(
                                rect,
                                ui.scope_id().with(("fold", &node.path)),
                                egui::Sense::click(),
                            );
                            let openness = if is_collapsed { 0.0 } else { 1.0 };
                            egui::collapsing_header::paint_default_icon(ui, openness, &icon);
                            if icon.clicked() {
                                self.fold(&node.path);
                            }
                        } else {
                            ui.add_space(14.0);
                        }
                        // **The eye, drawn as one.** It was a filled dot for shown, a bar for a row
                        // hidden by its own toggle and a ring for one hidden by an ancestor, and
                        // the dot on every row read as a list's bullet: nothing said it could be
                        // clicked, or what it did. An eye open, an eye struck through, and an
                        // empty eye greyed — so a reader can see *that* a row is hidden and
                        // whether it was here or above.
                        let own = self.hidden.contains(&node.path);
                        let (rect, _) =
                            ui.allocate_exact_size(egui::vec2(16.0, 14.0), egui::Sense::hover());
                        let eye = ui.interact(
                            rect,
                            ui.scope_id().with(("eye", &node.path)),
                            egui::Sense::click(),
                        );
                        let ink = if shown {
                            ui.visuals().strong_text_color()
                        } else {
                            ui.visuals().weak_text_color()
                        };
                        paint_eye(
                            ui.painter(),
                            rect.center(),
                            if own {
                                Eye::Shut
                            } else if shown {
                                Eye::Open
                            } else {
                                Eye::Empty
                            },
                            ink,
                        );
                        if eye
                            .on_hover_text(if own { "show" } else { "hide" })
                            .clicked()
                        {
                            if own {
                                self.hidden.remove(&node.path);
                            } else {
                                self.hidden.insert(node.path.clone());
                            }
                        }
                        let mut text = egui::RichText::new(&node.name);
                        if !shown {
                            text = text.weak();
                        }
                        // The kind tag first, from the right, so the name gets what is left and
                        // truncates into it rather than widening the panel. The full name is on
                        // hover, which is where a name too long to show belongs.
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.label(
                                egui::RichText::new(
                                    node.tag.as_deref().unwrap_or(node.kind.label()),
                                )
                                .weak()
                                .monospace()
                                .size(10.0),
                            );
                            ui.with_layout(
                                egui::Layout::left_to_right(egui::Align::Center),
                                |ui| {
                                    // `Button::selected` with the frame only when selected,
                                    // rather than `SelectableLabel`: the two draw the same thing
                                    // and only one of them can truncate.
                                    let row = ui
                                        .add(
                                            egui::Button::new(text)
                                                .selected(selected)
                                                .frame(selected)
                                                .truncate(),
                                        )
                                        .on_hover_text(&node.name);
                                    if row.clicked() {
                                        self.selected = Some(node.path.clone());
                                    }
                                },
                            );
                        });
                    });
                }
            });
    }

    /// The range an isosurface level may take, from the run's own scale.
    ///
    /// The scale rather than this frame's spread, for the reason every picture here uses it: a
    /// slider that renormalised per frame would move the surface while the field stood still.
    fn iso_range(&self) -> (f64, f64) {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        if let Some(view) = &self.run {
            // The panels the viewport draws: a structure's stress, in pascals, is a level no
            // surface here is drawn at, and a slider spanning it is a slider of empty viewports.
            // In the field each is coloured by, because that is the field the shell is cut from.
            for panel in view.run.drawn() {
                if let Some((a, b)) = view.run.scale_of(&self.shown(&panel)) {
                    lo = lo.min(a);
                    hi = hi.max(b);
                }
            }
        }
        if lo.is_finite() && hi.is_finite() && hi > lo {
            (lo, hi)
        } else {
            (0.0, 1.0)
        }
    }

    /// What the *current frame's* fields actually span, as against the run's scale.
    ///
    /// The two differ by a lot whenever a field settles: a hot spot released 60 K above ambient is
    /// 7 K above it by the end, so most of a run-wide slider is outside every late frame. The
    /// slider keeps the run's range on purpose — a level has to mean one temperature across the
    /// whole run — and this is what lets the control say so rather than appear stuck.
    fn frame_range(&self) -> Option<(f64, f64)> {
        let view = self.run.as_ref()?;
        let frame = view.run.frames.get(view.frame)?;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for panel in frame.panels.iter().filter(|p| p.of().is_none()) {
            let panel = editor_core::coloured(
                frame,
                panel,
                self.colour_by.get(panel.name()).map(String::as_str),
            );
            if matches!(panel, viewer_core::Panel::Field { .. }) {
                for v in panel.values().iter().filter(|v| v.is_finite()) {
                    lo = lo.min(*v);
                    hi = hi.max(*v);
                }
            }
        }
        (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
    }

    /// Where the slider opens: the middle of the range, or nothing when there is no run to have a
    /// range. Turning it on before running would draw an empty viewport, which reads as broken.
    fn iso_default(&self) -> Option<f64> {
        self.run.as_ref()?;
        // The middle of **this frame**, not of the run. The run's range is what the slider spans,
        // but opening at the middle of it lands outside every late frame of a settling field —
        // scene 15's run is 60 K wide and its last frame is 7 K, so the midpoint reaches nothing
        // and the control would turn on showing an empty viewport. Which is the exact failure
        // this function was written to avoid, committed by the function itself.
        let (lo, hi) = self.frame_range().unwrap_or_else(|| self.iso_range());
        Some(0.5 * (lo + hi))
    }

    /// What the section slider spans along `axis`, in metres: the whole scene's extent, the run's
    /// panels included, so every place the model is can be cut through. A scene with nothing in
    /// it spans a metre about the origin, which is what [`App::world`]'s callers fall back to.
    fn section_range(&self, axis: usize) -> (f64, f64) {
        let w = self.world().unwrap_or([-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]);
        let a = axis.min(2);
        (w[a], w[a + 3])
    }

    /// A section normal to `axis` through the middle of the scene: turned on at either end it
    /// would cut away everything or nothing, and both of those read as a control that did not work.
    fn section_through_middle(&self, axis: usize, above: bool) -> viewer_core::Section {
        let (lo, hi) = self.section_range(axis);
        viewer_core::Section {
            axis: axis.min(2),
            at: 0.5 * (lo + hi),
            above,
        }
    }

    /// The selected row's domain, if the selection is one.
    fn selected_domain(&self) -> Option<String> {
        self.selected
            .as_deref()
            .and_then(editor_core::domain_named)
            .map(str::to_string)
    }

    /// Where this domain's handles sit: the centre of its placed box.
    ///
    /// The centre rather than the origin the pose states, because a pose of `[0, 0, 0]` puts the
    /// origin at the world origin, which for most scenes is a corner of the geometry and for some
    /// is outside it entirely. The handles are a thing to grab, and what they move is a delta, so
    /// where they are drawn is a matter of being reachable rather than of being correct.
    fn handle_origin(&self, name: &str) -> Option<[f64; 3]> {
        let placed = self.checked.boxes.iter().find(|b| b.name == name)?;
        let mut centre = [0.0; 3];
        for corner in &placed.corners {
            for (c, v) in centre.iter_mut().zip(corner) {
                *c += v / 8.0;
            }
        }
        Some(centre)
    }

    /// The inspector: everything the core knows about the selected row.
    ///
    /// The rows come from `editor_core::Node::detail` rather than being assembled here, because
    /// "what is this thing" is a question two shells should not answer differently.
    fn inspector(&mut self, ui: &mut egui::Ui, tree: &editor_core::Tree) {
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new("Inspector").strong());
        });
        ui.separator();
        let Some(path) = self.selected.clone() else {
            ui.weak(
                "nothing selected — pick a row in the outliner, or click something in the viewport",
            );
            return;
        };
        let Some(node) = tree.find(&path) else {
            // A selection that no longer exists is worth saying rather than blanking: it means
            // the scene was edited under it, which is a thing the reader did.
            ui.weak(format!("{path} is no longer in this scene"));
            return;
        };
        ui.label(egui::RichText::new(&node.name).heading());
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new(node.kind.label()).monospace().weak());
            ui.label(
                egui::RichText::new(&node.path)
                    .monospace()
                    .weak()
                    .size(10.0),
            );
        });
        if node.bounds.is_some() && ui.button("frame this").clicked() {
            self.frame_selection();
        }
        // **Colour by**, for a panel with other fields: the viewer's `C`, as a choice that names
        // what it chooses. One button a field rather than a drop-down, because a drop-down is two
        // clicks and `--ui-dump` drives one point at a time, so a control reachable only through
        // one is a control nothing here can say still works.
        if let Some(drawn) = path.strip_prefix("/run/") {
            let others = self
                .run
                .as_ref()
                .map(|v| v.run.fields_of(drawn))
                .unwrap_or_default();
            if !others.is_empty() {
                let now = self.shown(drawn);
                ui.label(egui::RichText::new("colour by").weak().size(11.0));
                let mut pick = None;
                for field in std::iter::once(drawn.to_string()).chain(others) {
                    // The field's own name less the panel's, which the world's repeat; a name
                    // that does not is shown whole.
                    let short = if field == drawn {
                        format!("{drawn} (its own)")
                    } else {
                        field
                            .strip_prefix(drawn)
                            .and_then(|s| s.strip_prefix(" - "))
                            .unwrap_or(&field)
                            .to_string()
                    };
                    if ui.selectable_label(now == field, short).clicked() {
                        pick = Some(field);
                    }
                }
                if let Some(field) = pick {
                    self.colour(drawn, &field);
                }
            }
        }
        ui.separator();

        // **What the row is and what came out**, and nothing to change. The values the scene
        // states are in the settings pane beside the tree, which is where a person sets something
        // up; this side is where they read what a run made of it. The two used to share this
        // panel, inputs above results, and the split is the same line drawn between two panels.
        //
        // **A long value wraps inside the panel.** A placed domain's bounds are two corners of
        // three coordinates, `(0.0000, 0.0000, 0.0000) .. (0.0120, 0.0120, 0.0120)` — 344 points
        // in a grid that does not wrap, beside a key, in a panel of 320. The grid laid itself out
        // past the window's edge (`--ui-dump` said `cut=1` for every selected domain) and the
        // viewport beside it was handed a rect that ran under the inspector, so with a run on
        // screen its readouts were drawn over the inspector's rows fifteen times.
        let room = (ui.available_width() - 90.0).max(120.0);
        egui::ScrollArea::vertical()
            .auto_shrink([false, false])
            .show(ui, |ui| {
                egui::Grid::new("props")
                    .num_columns(2)
                    .striped(true)
                    .spacing([10.0, 3.0])
                    .max_col_width(room)
                    .show(ui, |ui| {
                        for (k, v) in &node.detail {
                            ui.label(egui::RichText::new(k).weak().monospace().size(11.0));
                            ui.add(
                                egui::Label::new(egui::RichText::new(v).monospace().size(11.0))
                                    .wrap(),
                            );
                            ui.end_row();
                        }
                    });
            });
    }

    /// The form for `path`, rebuilt only when the text or the row has changed since the last one.
    fn form_for(&mut self, path: &str) -> editor_core::Form {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.text.hash(&mut h);
        path.hash(&mut h);
        let key = h.finish();
        if let Some((k, f)) = &self.form_cache {
            if *k == key {
                return f.clone();
            }
        }
        let f = editor_core::form(&self.text, path);
        self.form_cache = Some((key, f.clone()));
        f
    }

    /// Put an edit's result into the scene and select `select`, or say why there was none.
    ///
    /// Fold in anything typed since the last edit, then record this one. The first commit is a
    /// no-op when nobody typed, by construction. A refused edit says why on the status line and
    /// leaves the file alone: a splice that half applied would be the worst outcome available.
    fn splice_in(&mut self, result: Result<String, String>, select: Option<String>, said: String) {
        match result {
            Ok(text) => {
                self.history.commit(self.text.clone());
                self.text = text;
                self.history.commit(self.text.clone());
                self.dirty = true;
                self.recheck();
                if let Some(path) = select {
                    self.reveal(&path);
                    self.selected = Some(path);
                }
                if !said.is_empty() {
                    self.status = said;
                }
            }
            Err(why) => self.status = why,
        }
    }

    /// What a click in the view would set: the selected entry, when its list says where on its
    /// domain it is, and otherwise the results panel's probe, line, plane or box, when the panel
    /// is on screen. `None` when the domain is hidden, since a face nobody can see is not one to
    /// point at.
    fn aim(&self) -> Option<crate::aim::Aim> {
        if let Some(path) = self.selected.as_deref() {
            if let Some(placing) = editor_core::pick::placing_of(&self.text, path) {
                let (domain, key, index) = editor_core::pick::entry_of(path)?;
                if !self.draws(&domain) {
                    return None;
                }
                let target = self
                    .checked
                    .targets
                    .iter()
                    .find(|t| t.name == domain)?
                    .clone();
                return Some(crate::aim::Aim::Entry {
                    stated: editor_core::pick::stated(&self.text, path),
                    target,
                    key,
                    index,
                    placing,
                });
            }
        }
        if !self.show_results || self.results_short_was {
            return None;
        }
        let view = self.run.as_ref()?;
        let aimed = self.results.aimed(&view.run, view.frame)?;
        if !self.draws(&aimed.name) {
            return None;
        }
        Some(crate::aim::Aim::Results(aimed))
    }

    /// Why the selected entry cannot be pointed at, when it says where and [`App::aim`] has nothing
    /// for it: its domain hidden, or no grid of it in a scene that checks.
    fn unaimed(&self) -> Option<String> {
        let path = self.selected.as_deref()?;
        editor_core::pick::placing_of(&self.text, path)?;
        let (domain, _, _) = editor_core::pick::entry_of(path)?;
        if !self.draws(&domain) {
            return Some(format!(
                "{domain} is hidden — show it to point at its faces"
            ));
        }
        if !self.checked.targets.iter().any(|t| t.name == domain) {
            return Some(editor_core::pick::no_grid(&domain));
        }
        None
    }

    /// A click on the domain aimed at, at `hit`.
    fn pointed(&mut self, aim: &crate::aim::Aim, hit: editor_core::pick::Hit) {
        use pantometry_world::templates::Placing;
        match aim {
            crate::aim::Aim::Entry {
                target,
                key,
                index,
                placing,
                ..
            } => match placing {
                Placing::Face | Placing::FacePatch => {
                    let set = editor_core::pick::set_face(
                        &self.text, target, key, *index, hit.face, None,
                    );
                    // Read before the result is taken in: the note is about the file as it stands
                    // when nothing is written.
                    let note = editor_core::pick::area_note(&self.text, target, key, *index);
                    self.picked(
                        set,
                        &editor_core::pick::named(&target.name, key, *index),
                        note,
                    );
                }
                Placing::Cells => {
                    self.status = editor_core::pick::cells_need_a_drag(target);
                }
            },
            crate::aim::Aim::Results(a) => match self.results.clicked(a, hit.local) {
                Ok(said) | Err(said) => {
                    if !said.is_empty() {
                        self.status = said;
                    }
                }
            },
        }
    }

    /// A shift-drag across the domain aimed at, now let go.
    fn drew(&mut self, aim: &crate::aim::Aim, drag: &crate::aim::Drag) {
        use pantometry_world::templates::Placing;
        match aim {
            crate::aim::Aim::Entry {
                target,
                key,
                index,
                placing,
                ..
            } => {
                let Some(patch) = aim.patch(drag) else {
                    return;
                };
                let set = match placing {
                    Placing::Face | Placing::FacePatch => editor_core::pick::set_face(
                        &self.text,
                        target,
                        key,
                        *index,
                        drag.face,
                        Some(patch),
                    ),
                    Placing::Cells => editor_core::pick::set_cells(
                        &self.text, target, key, *index, drag.face, patch,
                    ),
                };
                self.picked(
                    set,
                    &editor_core::pick::named(&target.name, key, *index),
                    None,
                );
            }
            crate::aim::Aim::Results(a) => {
                match self.results.dragged(a, drag.face, drag.start, drag.end) {
                    Ok(said) | Err(said) => {
                        if !said.is_empty() {
                            self.status = said;
                        }
                    }
                }
            }
        }
    }

    /// A pick's edit into the scene, or why there was none. `note` is said after "already says
    /// that" when nothing was written — a stated area that is not its cells', for one.
    fn picked(
        &mut self,
        result: Result<Option<(String, String)>, String>,
        what: &str,
        note: Option<String>,
    ) {
        match result {
            Ok(Some((text, said))) => self.splice_in(Ok(text), None, said),
            Ok(None) => self.status = editor_core::pick::already(what, note),
            Err(why) => self.status = why,
        }
    }

    /// The settings pane: the selected row of the model tree, as a form that writes the scene.
    ///
    /// With nothing selected it is the scene's own settings — its duration, its frames, its
    /// schedule — which is the root of the tree and the first thing a new scene needs. A domain's
    /// row adds where it sits and lists it can start; a list's row adds an entry; an entry's row
    /// can be copied or taken out. Every one of those is a splice from `editor_core`, recorded so it
    /// can be undone, and the check runs on the same frame.
    fn settings(&mut self, ui: &mut egui::Ui, tree: &editor_core::Tree) {
        let path = self.selected.clone().unwrap_or_else(|| "/".to_string());
        // **The check's verdict first, here as well as on the canvas.** A form that adds an entry
        // is a form that can add one the build refuses — an oral dose with no depot, a part bigger
        // than its grid — and the sentence that says so belongs beside the button that caused it.
        // First, because a scene that stops being JSON takes the selected row with it, and the
        // line below would otherwise say only that the row has gone.
        if let Some(error) = &self.checked.error {
            ui.colored_label(egui::Color32::from_rgb(220, 80, 60), error.clone());
        }
        let Some(node) = tree.find(&path) else {
            // A selection that no longer exists is worth saying rather than blanking: it means
            // the scene was edited under it, which is a thing the reader did.
            ui.weak(format!("{path} is no longer in this scene"));
            return;
        };
        // The type first and the name after it, truncated: a scene's name is its title, and a
        // title laid out on one line ran past the panel and pushed every line under it out too.
        ui.horizontal(|ui| {
            ui.label(
                egui::RichText::new(node.tag.as_deref().unwrap_or(node.kind.label()))
                    .monospace()
                    .weak()
                    .size(10.0),
            );
            ui.add(egui::Label::new(egui::RichText::new(&node.name).strong()).truncate())
                .on_hover_text(&node.name);
        });
        if self.selected.is_none() {
            ui.weak("the scene itself — pick a row in the outliner to set up that part of it");
        }
        ui.separator();

        let form = self.form_for(&path);
        let mut change: Option<Edited> = None;
        let mut action: Option<(Result<String, String>, Option<String>, String)> = None;
        let mut moved: Option<(String, [f64; 3])> = None;
        let mut turned: Option<(String, [f64; 3], f64)> = None;

        egui::ScrollArea::vertical()
            .auto_shrink([false, false])
            .show(ui, |ui| {
                if form.rows.is_empty() {
                    ui.weak(match node.kind {
                        editor_core::NodeKind::List => "a list: select an entry to change it",
                        editor_core::NodeKind::Group => "a group: select a row under it",
                        _ => "nothing here is set in the scene",
                    });
                } else {
                    // **No wider than the pane.** A grid sizes its columns to what is in them,
                    // and an array's elements side by side are as wide as their numbers: scene
                    // 06's system and scene 14's sky ran their rows into the asset panel, the
                    // last number cut at the pane's edge. Capped, a row of them wraps.
                    let room = (ui.available_width() - 150.0).max(160.0);
                    egui::Grid::new("settings")
                        .num_columns(2)
                        .striped(true)
                        .spacing([10.0, 4.0])
                        .max_col_width(room)
                        .show(ui, |ui| {
                            for row in &form.rows {
                                match row {
                                    editor_core::Row::One(field) => {
                                        Self::setting_label(ui, &field.label, field.unit);
                                        if let Some(c) = Self::setting_widget(ui, field, true) {
                                            change = Some(c);
                                        }
                                    }
                                    editor_core::Row::Many { label, unit, items } => {
                                        Self::setting_label(ui, label, unit);
                                        ui.horizontal_wrapped(|ui| {
                                            for field in items {
                                                if let Some(c) =
                                                    Self::setting_widget(ui, field, false)
                                                {
                                                    change = Some(c);
                                                }
                                            }
                                        });
                                    }
                                }
                                ui.end_row();
                            }
                        });
                }

                // **What pointing at the model can set for this entry, and what its area says.**
                // The hint is where a person looking at the form looks; the note is the one a
                // click on the face it already has gives, here before any click — a stated area
                // that is not the area of the solid cells it is shared among.
                if let (Some(domain), Some((key, j))) = (&form.domain, &form.entry) {
                    if let Some(placing) = editor_core::pick::placing_of(&self.text, &path) {
                        use pantometry_world::templates::Placing;
                        ui.add_space(4.0);
                        ui.add(
                            egui::Label::new(
                                egui::RichText::new(match placing {
                                    Placing::Face => format!(
                                        "in the view: click a face of {domain} to set this one"
                                    ),
                                    Placing::FacePatch => format!(
                                        "in the view: click a face of {domain} to cool all of \
                                         it, or shift-drag across one for a patch"
                                    ),
                                    Placing::Cells => format!(
                                        "in the view: shift-drag across a face of {domain} to \
                                         draw this box there; its depth stays"
                                    ),
                                })
                                .weak(),
                            )
                            .wrap(),
                        );
                        let note = self
                            .checked
                            .targets
                            .iter()
                            .find(|t| t.name == *domain)
                            .and_then(|t| editor_core::pick::area_note(&self.text, t, key, *j));
                        if let Some(note) = note {
                            ui.add(
                                egui::Label::new(
                                    egui::RichText::new(format!("{domain} {key} {}{note}", j + 1))
                                        .color(crate::edit::caution(ui.visuals())),
                                )
                                .wrap(),
                            );
                        }
                    }
                }
                if let (Some(domain), Some((key, j))) = (&form.domain, &form.entry) {
                    ui.add_space(6.0);
                    ui.horizontal(|ui| {
                        if ui
                            .button("duplicate")
                            .on_hover_text("a copy of this entry, right after it")
                            .clicked()
                        {
                            action = Some((
                                editor_core::duplicate_entry(&self.text, domain, key, *j),
                                Some(format!("/domains/{domain}/{key}/{}", j + 1)),
                                format!(
                                    "copied {domain}'s {} entry {}",
                                    editor_core::edit::list_name(key),
                                    j + 1
                                ),
                            ));
                        }
                        if ui
                            .button("delete")
                            .on_hover_text("take this entry out of its list")
                            .clicked()
                        {
                            // The list's row, unless taking its last entry takes the row too: a
                            // list emptied to `[]` stays a row only when the format keeps a
                            // starting entry to add again, and selecting a row that has gone
                            // would say the list was "no longer in this scene".
                            let listed = self
                                .checked
                                .model
                                .domains
                                .iter()
                                .find(|d| d.name == *domain);
                            let last = listed
                                .and_then(|d| d.list(key))
                                .is_some_and(|l| l.entries.len() == 1);
                            let stays =
                                listed.is_some_and(|d| editor_core::edit::can_add(&d.kind, key));
                            let row = format!("/domains/{domain}/{key}");
                            // What holds the list: the domain, or the entry it is inside.
                            let holder = row.rsplit_once('/').map_or("/", |(up, _)| up);
                            let row = if last && !stays {
                                holder.to_string()
                            } else {
                                row
                            };
                            action = Some((
                                editor_core::remove_entry(&self.text, domain, key, *j),
                                Some(row),
                                format!(
                                    "removed {domain}'s {} entry {}",
                                    editor_core::edit::list_name(key),
                                    j + 1
                                ),
                            ));
                        }
                    });
                }

                if let Some(domain) = &form.domain {
                    if !form.adds.is_empty() {
                        ui.add_space(6.0);
                        ui.horizontal_wrapped(|ui| {
                            for key in &form.adds {
                                // Where the new entry will be: after whatever the list holds now.
                                let at = self
                                    .checked
                                    .model
                                    .domains
                                    .iter()
                                    .find(|d| d.name == *domain)
                                    .and_then(|d| d.list(key))
                                    .map_or(0, |l| l.entries.len());
                                // A list inside an entry by its own name: whose it is, the row
                                // above already says.
                                let word = key.rsplit('/').next().unwrap_or(key);
                                let hint = if at > 0 && word != key {
                                    "add another like the last, touching it".to_string()
                                } else {
                                    format!(
                                        "add a {word} entry to {domain}, from the format's own \
                                         starting point"
                                    )
                                };
                                if ui.button(format!("+ {word}")).on_hover_text(hint).clicked() {
                                    // Told which faces the part reaches, when the build said:
                                    // a new cooled face on one it does not is refused.
                                    let solid = self
                                        .checked
                                        .targets
                                        .iter()
                                        .find(|t| t.name == *domain && t.void.is_some())
                                        .map(editor_core::pick::Target::solid_faces);
                                    action = Some((
                                        editor_core::edit::add_entry_with(
                                            &self.text, domain, key, solid,
                                        ),
                                        Some(format!("/domains/{domain}/{key}/{at}")),
                                        format!(
                                            "added a {} entry to {domain}",
                                            editor_core::edit::list_name(key)
                                        ),
                                    ));
                                }
                            }
                        });
                    }
                }

                // Where the domain sits, which is the scene's business rather than the domain's:
                // `poses` is a map beside `materials`, not a field inside the object above. So it
                // is its own control with its own write, and it appears for a domain row whether
                // or not the file has ever said anything about placement — no shipped scene does.
                //
                // **Only for a domain that has an extent.** A thermal network, a compartment model
                // or a heater is not at anywhere, and `build` takes a pose for one and does
                // nothing with it: a drag there wrote the file, recorded an undo step and moved
                // nothing, with nothing on screen to say why. The tree's row has a box exactly
                // when the domain is placed, so that is the test.
                if let Some(domain) = editor_core::domain_named(&path)
                    .filter(|_| node.bounds.is_some())
                    .map(str::to_string)
                {
                    ui.add_space(6.0);
                    ui.separator();
                    let at = editor_core::pose_of(&self.text, &domain);
                    let mut to = at;
                    // A millimetre a pixel would be wrong for a room and right for a die, so the
                    // rate comes from what this scene is the size of. Still a rate and not a
                    // limit: nothing here bounds where a domain may go.
                    let speed = self
                        .checked
                        .bounds
                        .map(|b| {
                            ((b[3] - b[0]).max(b[4] - b[1]).max(b[5] - b[2]) / 400.0).max(1e-6)
                        })
                        .unwrap_or(1e-3);
                    ui.label(egui::RichText::new("placement").weak().size(11.0));
                    egui::Grid::new("placement")
                        .num_columns(2)
                        .striped(true)
                        .spacing([10.0, 4.0])
                        .show(ui, |ui| {
                            Self::setting_label(ui, "at_m", "m");
                            let mut dragged = false;
                            ui.horizontal(|ui| {
                                for slot in to.iter_mut() {
                                    dragged |=
                                        ui.add(egui::DragValue::new(slot).speed(speed)).changed();
                                }
                            });
                            if dragged {
                                moved = Some((domain.clone(), to));
                            }
                            ui.end_row();
                            // The turn, beside the position because they are one key in the
                            // file. Once it exists the generic walk offers it from the scene's
                            // `poses` group as well — this is the control that brings it into
                            // being, which is the only part that needed writing.
                            let (axis, degrees) = editor_core::turn_of(&self.text, &domain);
                            let (mut spin, mut about) = (degrees, axis);
                            Self::setting_label(ui, "degrees", "°");
                            if ui.add(egui::DragValue::new(&mut spin).speed(1.0)).changed() {
                                turned = Some((domain.clone(), about, spin));
                            }
                            ui.end_row();
                            Self::setting_label(ui, "turn.axis", "");
                            let mut tilted = false;
                            ui.horizontal(|ui| {
                                for slot in about.iter_mut() {
                                    tilted |=
                                        ui.add(egui::DragValue::new(slot).speed(0.05)).changed();
                                }
                            });
                            if tilted {
                                turned = Some((domain.clone(), about, spin));
                            }
                            ui.end_row();
                        });
                } else if let Some(domain) = editor_core::domain_named(&path) {
                    ui.add_space(6.0);
                    ui.separator();
                    ui.weak(if self.checked.balls.iter().any(|b| b.name == domain) {
                        "no placement of its own: each of its balls or bodies says where it starts"
                    } else {
                        "no placement: this domain is not at anywhere, so a pose would move nothing"
                    });
                }
            });

        if let Some((domain, to)) = moved {
            let result = editor_core::set_pose(&self.text, &domain, to);
            self.splice_in(result, None, String::new());
        }
        if let Some((domain, axis, degrees)) = turned {
            // An axis dragged through zero on every component is refused by the format rather
            // than normalised into a `NaN`, and the status line says so instead of the file
            // taking it. Dragging back out of zero recovers.
            let result = editor_core::set_turn(&self.text, &domain, axis, degrees);
            self.splice_in(result, None, String::new());
        }
        if let Some(edit) = change {
            let result = match &edit {
                Edited::Number(pointer, value) => {
                    editor_core::set_number(&self.text, pointer, *value)
                }
                Edited::Text(pointer, value) => editor_core::set_text(&self.text, pointer, value),
            };
            // A refused change says why and leaves the file alone. The reachable case is a
            // fraction dragged onto a count, which the widget's own step of one already makes
            // hard — but "hard to reach" is not "cannot happen".
            self.splice_in(result, None, String::new());
        }
        if let Some((result, select, said)) = action {
            self.splice_in(result, select, said);
        }
    }

    /// A form's label: what the key is called, the unit it names when it names one, and the key as
    /// the file spells it on hover.
    ///
    /// It was the key itself, in a monospace face, so the form read `duration_s (s)` and
    /// `conservation_tolerance`. The key is what the Source tab and the documentation say, so it
    /// is kept one hover away rather than dropped.
    fn setting_label(ui: &mut egui::Ui, key: &str, unit: &str) {
        let name = editor_core::caption(key);
        let text = if unit.is_empty() {
            name
        } else {
            format!("{name} ({unit})")
        };
        ui.label(egui::RichText::new(text).weak())
            .on_hover_text(egui::RichText::new(key).monospace());
    }

    /// The widget for one value, and the change it was given this frame, if any.
    ///
    /// `wide` is a value on a line of its own; an element of an array shares its line and takes
    /// only the room a number needs.
    fn setting_widget(
        ui: &mut egui::Ui,
        field: &editor_core::Editable,
        wide: bool,
    ) -> Option<Edited> {
        match &field.value {
            editor_core::Value::Number { now, integral } => {
                let mut value = *now;
                // A rate, not a range. Nothing here clamps: the scene's own check is the authority
                // on what is legal and it runs on every change already, so a limit invented in the
                // shell would be a second opinion that can only be wrong -- and wrong in the
                // direction of refusing a value the format takes.
                //
                // **Significant figures, and a rate that goes with them.** The drag printed two
                // decimals, so a protein's 2e-11 s duration and a conservation tolerance of 1e-9
                // both read `0.00` — the erasure `magnitude` was written for, a fourth time — and
                // a pixel moved either by 0.01, a hundred million times the value. The rate is now
                // a hundredth of the value a pixel, and 0.01 only from zero.
                let drag = if *integral {
                    egui::DragValue::new(&mut value)
                        .speed(1.0)
                        .fixed_decimals(0)
                } else {
                    let rate = if *now == 0.0 { 0.01 } else { now.abs() * 0.01 };
                    egui::DragValue::new(&mut value)
                        .speed(rate)
                        .custom_formatter(|v, _| editor_core::magnitude(v))
                        .custom_parser(|s| s.trim().parse::<f64>().ok())
                };
                ui.add(drag)
                    .changed()
                    .then(|| Edited::Number(field.pointer.clone(), value))
            }
            // A menu where the format has a set and a text box where it does not. The set is the
            // format's own -- see `editor_core::form` -- or, for a material, the catalogue plus the
            // scene's own declarations, so anything the file could already say is in it.
            editor_core::Value::Text { now, choices } if !choices.is_empty() => {
                let mut picked = now.clone();
                egui::ComboBox::from_id_salt(&field.pointer)
                    .selected_text(now.as_str())
                    .show_ui(ui, |ui| {
                        for choice in choices {
                            ui.selectable_value(&mut picked, choice.clone(), choice.as_str());
                        }
                    });
                (picked != *now).then(|| Edited::Text(field.pointer.clone(), picked))
            }
            // **A value on a line of its own wraps, and Enter writes nothing.** A single line lays
            // its whole string out and clips it to the field, so a scene's title was a sentence of
            // which a third could be read, and its hidden two thirds lay under the asset panel's
            // rows: `docs/editor-protein.png` was retaken with `overlap=2` from exactly that. A
            // wrapped field shows all of it. Enter would put a newline in the value, which no
            // value here means, so it is no key at all; a JSON string keeps any that is pasted.
            editor_core::Value::Text { now, .. } => {
                let mut typed = now.clone();
                let edit = if wide {
                    egui::TextEdit::multiline(&mut typed)
                        .desired_rows(1)
                        .return_key(None::<egui::KeyboardShortcut>)
                        .desired_width(f32::INFINITY)
                } else {
                    egui::TextEdit::singleline(&mut typed).desired_width(90.0)
                };
                ui.add(edit)
                    .changed()
                    .then(|| Edited::Text(field.pointer.clone(), typed))
            }
        }
    }

    /// What the meshes on the GPU depend on, as one number.
    ///
    /// Everything that changes the *geometry* and nothing that does not: the camera is a uniform and
    /// the frame counter is not, so a drag rebuilds nothing and a step rebuilds everything.
    ///
    /// A hash rather than a comparison of the parts, because the parts are a scene's text and a set
    /// of names and the alternative is keeping a copy of both. `DefaultHasher` is deterministic
    /// within a process, which is all a cache key needs — this is not a result, and nothing is
    /// pinned to it.
    fn geometry_key(&self, framing: &viewer_core::Framing) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        // **The framing, because every vertex is framing-local.** `batches` subtracts the centre
        // and divides by the span before anything narrows to `f32`, so a mesh built under one
        // framing and drawn under another is in the wrong place by exactly their difference —
        // while every label, handle and probe, which project afresh each paint, are in the right
        // one. It was left out while the framing changed only alongside the text, and it did not:
        // drag a domain, press Fit view, and the framing moved with nothing else in this key.
        for c in framing.centre {
            c.to_bits().hash(&mut h);
        }
        framing.span.to_bits().hash(&mut h);
        self.text.hash(&mut h);
        self.hidden.hash(&mut h);
        self.solo.hash(&mut h);
        // What a panel is coloured by is its colours, and every colour is in the mesh.
        self.colour_by.hash(&mut h);
        self.selected.hash(&mut h);
        // **The isosurface level changes the mesh, so it belongs in the key.** Left out, the
        // slider moved and the viewport kept the geometry it had already built — the control
        // worked, the mesher worked, and nothing happened. Hashed as bits because `f64` is not
        // `Hash`, and `None` as a distinct byte so "off" is not the same key as some level.
        match self.iso {
            Some(level) => {
                1u8.hash(&mut h);
                level.to_bits().hash(&mut h);
            }
            None => 0u8.hash(&mut h),
        }
        // The section's cut face is geometry, for the same reason. The cut itself is not — the
        // rasteriser clips on the plane every paint — but the face it leaves is built here.
        match self.section {
            Some(s) => {
                1u8.hash(&mut h);
                s.axis.hash(&mut h);
                s.at.to_bits().hash(&mut h);
                s.above.hash(&mut h);
            }
            None => 0u8.hash(&mut h),
        }
        if let Some(view) = &self.run {
            view.frame.hash(&mut h);
            view.run.frames.len().hash(&mut h);
            // A streaming run replaces its frames as it goes, so the count alone would leave the
            // last frame's geometry stale by one. The final frame's time settles it.
            if let Some(f) = view.run.frames.last() {
                f.t.to_bits().hash(&mut h);
            }
        } else {
            0u8.hash(&mut h);
        }
        h.finish()
    }

    /// The box everything on screen sits in: the scene's placed extents and the run's panels.
    ///
    /// **World, not each panel's own.** `Panel::bounds` is the box in whichever frame the panel
    /// is in, and a union of boxes from different frames is a box around nothing -- which is what
    /// the camera fitted to for as long as a run could state a placement and this could not read
    /// one.
    ///
    /// A method rather than four lines inside `viewport` so that `drawn_extent` frames what the
    /// viewport frames. A hook that computed its own world would be checking a second
    /// implementation and would agree with the first exactly until one of them changed.
    fn world(&self) -> Option<[f64; 6]> {
        let mut bounds = self.checked.bounds;
        if let Some(view) = &self.run {
            if let Some(frame) = view.run.frames.first() {
                for panel in &frame.panels {
                    bounds = Some(union(bounds, panel.world_bounds()));
                }
            }
        }
        match editor_core::around(self.starting()) {
            Some(b) => Some(union(bounds, b)),
            None => bounds,
        }
    }

    /// The balls drawn from the scene: those of every domain no run has drawn. With a run its own
    /// are in the same place at the start and not after it, and a reader looking at results is
    /// asking where they went.
    fn starting(&self) -> impl Iterator<Item = &editor_core::PlacedBall> {
        let ran = self.run.as_ref().and_then(|v| v.run.frames.first());
        self.checked.balls.iter().filter(move |b| {
            self.draws(&b.name) && !ran.is_some_and(|f| f.panels.iter().any(|p| p.name() == b.name))
        })
    }

    /// Whether the selected row is `ball`, or the body, the list or the domain it is in.
    fn selects(&self, ball: &editor_core::PlacedBall) -> bool {
        self.selected.as_deref().is_some_and(|sel| {
            sel.starts_with("/domains/") && editor_core::Tree::contains(sel, &ball.path)
        })
    }

    /// The three batches the shaded pass draws: surfaces, lines, and a dot in each small ball.
    ///
    /// Framing-local, in `f64` until the last step — see `render`'s module docs on why the centre
    /// must not be folded into the matrix instead.
    #[allow(clippy::type_complexity)]
    fn batches(
        &self,
        framing: &viewer_core::Framing,
    ) -> ([render::Batch; 3], Vec<Probed>, Vec<(String, &'static str)>) {
        let mut solid = render::Batch::new();
        let mut lines = render::Batch::new();
        let mut dots = render::Batch::new();
        let mut probes: Vec<Probed> = Vec::new();
        let mut notes: Vec<(String, &'static str)> = Vec::new();

        // The scene's placed extents, as wire boxes. Depth-tested with everything else, so a box
        // behind a solid is behind it.
        let wire = [0.42f32, 0.45, 0.5];
        let picked_colour = [1.0f32, 0.62, 0.12];
        let selected_name = self.selected.as_deref().and_then(|p| {
            p.strip_prefix("/run/")
                .or_else(|| p.strip_prefix("/domains/"))
                .or_else(|| p.strip_prefix("/readings/"))
                .map(|rest| rest.split('/').next().unwrap_or(rest).to_string())
        });
        for placed in &self.checked.boxes {
            if !self.draws(&placed.name) {
                continue;
            }
            let c = if selected_name.as_deref() == Some(placed.name.as_str()) {
                picked_colour
            } else {
                wire
            };
            let base = lines.vertices();
            for corner in placed.corners {
                lines.push(framing.local(corner), [0.0, 0.0, 1.0], c);
            }
            for (a, b) in editor_core::EDGES {
                lines.indices.push(base + a as u32);
                lines.indices.push(base + b as u32);
            }
        }

        // **The designed parts**, in the same place their voxels will be.
        //
        // Everything else in this viewport is a picture of a *run*: a field's cells, a level
        // through its values, a body's sphere. A part is a picture of the **scene**, so it draws
        // before there is a run and is the only three-dimensional thing on screen while somebody
        // is still authoring — which is most of the time an editor is open.
        //
        // Drawn only for a domain the current frame has no panel for. With a run there is
        // already a surface in that space and two surfaces in one place z-fight into a picture
        // of neither; the run wins, because a reader looking at results is asking about the
        // values and not about the shape they were sampled on.
        let running: std::collections::BTreeSet<&str> = self
            .run
            .as_ref()
            .and_then(|v| {
                v.run
                    .frames
                    .get(v.frame.min(v.run.frames.len().saturating_sub(1)))
            })
            .map(|f| f.panels.iter().map(|p| p.name()).collect())
            .unwrap_or_default();
        for m in &self.checked.meshes {
            if !self.draws(&m.name) || running.contains(m.name.as_str()) {
                continue;
            }
            let c = if selected_name.as_deref() == Some(m.name.as_str()) {
                picked_colour
            } else {
                // Deliberately unlike any colour scale in this workspace. A designed part
                // carries no value, and giving it one from the same palette a field uses would
                // invite reading a temperature off a thing that has none.
                [0.55f32, 0.57, 0.60]
            };
            let surface = pantometry::view::mesh::mesh_surface(&m.triangles, 0);
            let base = solid.vertices();
            for (p, n) in surface.positions.iter().zip(&surface.normals) {
                // The triangles are the STL's own; `m.place` is where the scene puts them. They
                // used to arrive here already in world metres, which drew correctly and was the
                // second convention in a file that has one.
                let at = editor_core::place(
                    m.place,
                    [f64::from(p[0]), f64::from(p[1]), f64::from(p[2])],
                );
                solid.push(framing.local(at), *n, c);
            }
            solid
                .indices
                .extend(surface.indices.iter().map(|i| base + i));
            notes.push((m.name.clone(), "part: as designed, not as rasterised"));
        }

        // **The balls of a body, where it starts**, in the parts' grey for the parts' reason, and
        // as big and as round as the run will draw them.
        for b in self.starting() {
            let c = if self.selects(b) {
                picked_colour
            } else {
                [0.55f32, 0.57, 0.60]
            };
            let sphere = pantometry::view::mesh::sized_spheres(
                &[b.at],
                &[b.radius_m],
                pantometry::view::mesh::BALL,
            );
            if b.radius_m < 0.01 * framing.span {
                dots.indices.push(dots.vertices());
                dots.push(framing.local(b.at), [0.0, 0.0, 1.0], c);
            }
            let base = solid.vertices();
            for (p, n) in sphere.positions.iter().zip(&sphere.normals) {
                solid.push(framing.local(p.map(f64::from)), *n, c);
            }
            solid
                .indices
                .extend(sphere.indices.iter().map(|k| base + k));
        }

        let Some(view) = &self.run else {
            return ([solid, lines, dots], probes, notes);
        };
        let Some(frame) = view
            .run
            .frames
            .get(view.frame.min(view.run.frames.len().saturating_sub(1)))
        else {
            return ([solid, lines, dots], probes, notes);
        };

        for panel in &frame.panels {
            // Another field of a domain is the same cells again, and drawn it covers the domain;
            // Results is where it is read.
            if !self.draws(panel.name()) || panel.of().is_some() {
                continue;
            }
            // **In the field it is coloured by**, which is drawn in its place: the readout names
            // that field, and the row a click selects is still the panel's.
            let path = format!("/run/{}", panel.name());
            let host = panel.name();
            let panel =
                editor_core::coloured(frame, panel, self.colour_by.get(host).map(String::as_str));
            let scale = view.run.scale_of(panel.name());
            match panel {
                viewer_core::Panel::Field {
                    name,
                    unit,
                    nx,
                    ny,
                    nz,
                    lattice,
                    values,
                    ..
                } => {
                    // The run's own extent first, the scene's placed box second — the same order
                    // the flat path uses, and for the same reason: a run opened without the file
                    // that produced it still knows where it was.
                    // `Panel::placed_corners` and not the raw extent: the extent is the
                    // domain's own box and the placement is where that box is. Eight corners rather
                    // than a box, so a turned part stays the shape it is — `field_shell` maps a unit
                    // cube through them and never needed it to be axis-aligned.
                    let from_run = panel
                        .placed_corners()
                        .map(|corners| editor_core::PlacedBox {
                            name: name.clone(),
                            corners,
                        });
                    let Some(b) = from_run
                        .as_ref()
                        .or_else(|| self.checked.boxes.iter().find(|b| b.name == host))
                    else {
                        continue;
                    };
                    let shell = editor_core::field_shell(
                        &b.corners,
                        (*nx, *ny, *nz),
                        *lattice,
                        values,
                        unit,
                        scale,
                        self.iso,
                    );
                    let base = solid.vertices();
                    for i in 0..shell.positions.len() {
                        solid.push(
                            framing.local(shell.positions[i]),
                            shell.normals[i],
                            shell.colours[i],
                        );
                    }
                    solid.indices.extend(shell.indices.iter().map(|i| base + i));

                    // **The cut face, filled with the field.** The shell is the boundary, so a
                    // section through it alone shows the inside of an empty box; this is what the
                    // plane passes through, and the readout offers its cells, because they are
                    // now what is on screen.
                    if let Some(section) = &self.section {
                        let cap = editor_core::field_cap(
                            &b.corners,
                            (*nx, *ny, *nz),
                            *lattice,
                            values,
                            unit,
                            scale,
                            section,
                        );
                        let base = solid.vertices();
                        for i in 0..cap.positions.len() {
                            solid.push(
                                framing.local(cap.positions[i]),
                                cap.normals[i],
                                cap.colours[i],
                            );
                        }
                        solid.indices.extend(cap.indices.iter().map(|i| base + i));
                        let mut from = 0;
                        while from < cap.source.len() {
                            let c = cap.source[from];
                            let to =
                                from + cap.source[from..].iter().take_while(|s| **s == c).count();
                            let n = (to - from) as f64;
                            let at: [f64; 3] = std::array::from_fn(|k| {
                                cap.positions[from..to].iter().map(|p| p[k]).sum::<f64>() / n
                            });
                            let c = c as usize;
                            let (i, j, k) = (
                                c % (*nx).max(1),
                                c / (*nx).max(1) % (*ny).max(1),
                                c / (nx * ny).max(1),
                            );
                            let v = values.get(c).copied().unwrap_or(f64::NAN);
                            probes.push(Probed {
                                at,
                                path: path.clone(),
                                label: format!(
                                    "{name} [{i},{j},{k}]   {} {unit}",
                                    editor_core::magnitude(v)
                                ),
                            });
                            from = to;
                        }
                    }

                    notes.push((name.clone(), shell.note));
                    // The readout offers the **surface's** vertices, because that is what is on
                    // screen: naming an interior cell a reader cannot see would answer about a
                    // different object.
                    for (at, cell) in shell.probes() {
                        let c = cell as usize;
                        let (i, j, k) = (
                            c % (*nx).max(1),
                            c / (*nx).max(1) % (*ny).max(1),
                            c / (nx * ny).max(1),
                        );
                        let v = values.get(c).copied().unwrap_or(f64::NAN);
                        probes.push(Probed {
                            at,
                            path: path.clone(),
                            label: format!(
                                "{name} [{i},{j},{k}]   {} {unit}",
                                editor_core::magnitude(v)
                            ),
                        });
                    }
                }
                viewer_core::Panel::Points {
                    positions,
                    values,
                    bonds,
                    ..
                } => {
                    let pts = panel.placed_positions();
                    if pts.is_empty() {
                        continue;
                    }
                    let _ = positions;
                    // The radius the exports use, so a body is the same size in the viewport, in
                    // Blender and in usdview: the run's own when it says one. When it does not,
                    // `mesh::body_radius` sizes it from the run's own bounds rather than from a
                    // constant, which is why an orbit and a block do not both get a dot.
                    // World positions, so the box paired with them is the world one.
                    // `body_radius` reads the box only as a fallback when there are fewer than two
                    // bodies -- the median nearest-neighbour distance it normally uses is invariant
                    // under a rigid motion -- but pairing a world point set with a local box is the
                    // kind of mismatch this whole change is about.
                    let bounds = panel.world_bounds();
                    let (radii, said) =
                        pantometry::view::mesh::drawn_radii(&pts, panel.radii(), &bounds);
                    let colouring = editor_core::Colouring::of(panel.unit(), values, scale);
                    for (i, centre) in pts.iter().enumerate() {
                        let sphere = pantometry::view::mesh::sized_spheres(
                            &[*centre],
                            &[radii[i]],
                            if said {
                                pantometry::view::mesh::BALL
                            } else {
                                pantometry::view::mesh::SPHERE
                            },
                        );
                        let colour = colouring.linear(values[i]);
                        // Only for a ball that is a dot's size when the whole of the scene is in
                        // view. A section through a bigger one would show its dot, in a ball with
                        // nothing in it.
                        if radii[i] < 0.01 * framing.span {
                            dots.indices.push(dots.vertices());
                            dots.push(framing.local(*centre), [0.0, 0.0, 1.0], colour);
                        }
                        let base = solid.vertices();
                        for (p, n) in sphere.positions.iter().zip(&sphere.normals) {
                            solid.push(
                                framing.local([p[0] as f64, p[1] as f64, p[2] as f64]),
                                *n,
                                colour,
                            );
                        }
                        solid
                            .indices
                            .extend(sphere.indices.iter().map(|k| base + k));
                    }
                    // **What joins them, from the file.** A protein arrived here as one sphere
                    // per residue and nothing between them, which reads as a bunch of grapes
                    // rather than as a chain -- and this painter is not the viewer's, so fixing
                    // `viewer_core::segments` left the editor exactly as it was. Two places draw
                    // the same panel, and the second is always the one that gets forgotten: the
                    // colour bar's overlapping labels were fixed here first and found in the
                    // viewer afterwards, the same way round.
                    for pair in bonds.as_chunks::<2>().0 {
                        let (a, b) = (pair[0] as usize, pair[1] as usize);
                        let (Some(from), Some(to)) = (pts.get(a), pts.get(b)) else {
                            continue;
                        };
                        // Each half in its own end'''s colour, so a bond between a mobile residue
                        // and a still one reads as the gradient it is.
                        let mid = [
                            (from[0] + to[0]) / 2.0,
                            (from[1] + to[1]) / 2.0,
                            (from[2] + to[2]) / 2.0,
                        ];
                        for (p, q, v) in [(*from, mid, values[a]), (mid, *to, values[b])] {
                            let colour = colouring.linear(v);
                            let base = lines.vertices();
                            lines.push(framing.local(p), [0.0, 0.0, 1.0], colour);
                            lines.push(framing.local(q), [0.0, 0.0, 1.0], colour);
                            lines.indices.push(base);
                            lines.indices.push(base + 1);
                        }
                    }
                }
                // **The shaded pass, from a panel rather than from a field.** Until now the
                // only producer of a lit triangle was `field_shell` -- an isosurface through
                // somebody's grid -- so an instrument drawn as its own surfaces arrived here as
                // lines and left as lines. A solid comes with its triangles; all this does is
                // place them and give each vertex a normal.
                viewer_core::Panel::Surface { values, .. } => {
                    let colouring = editor_core::Colouring::of(panel.unit(), values, scale);
                    let placed = panel.placed_surface_points();
                    let faces = panel.surface_faces();
                    // Accumulated from the faces that meet at each vertex, weighted by area
                    // because the cross product's length is twice it. A crease is made by
                    // duplicating a vertex, which is the producer's business and not this one's.
                    let mut normals = vec![[0.0f64; 3]; placed.len()];
                    for t in &faces {
                        let (a, b, c) = (placed[t[0]], placed[t[1]], placed[t[2]]);
                        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
                        let n = [
                            u[1] * v[2] - u[2] * v[1],
                            u[2] * v[0] - u[0] * v[2],
                            u[0] * v[1] - u[1] * v[0],
                        ];
                        for &i in t {
                            for (slot, add) in normals[i].iter_mut().zip(n) {
                                *slot += add;
                            }
                        }
                    }
                    let base = solid.vertices();
                    for (i, at) in placed.iter().enumerate() {
                        let n = normals[i];
                        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                        let unit_n = if len > 0.0 {
                            [
                                (n[0] / len) as f32,
                                (n[1] / len) as f32,
                                (n[2] / len) as f32,
                            ]
                        } else {
                            [0.0, 1.0, 0.0]
                        };
                        let value = values.get(i).copied().unwrap_or(0.0);
                        solid.push(framing.local(*at), unit_n, colouring.linear(value));
                    }
                    for t in &faces {
                        for &i in t {
                            solid.indices.push(base + i as u32);
                        }
                    }
                }
                viewer_core::Panel::Paths {
                    starts,
                    vertices,
                    values,
                    ..
                } => {
                    let colouring = editor_core::Colouring::of(panel.unit(), values, scale);
                    let placed = panel.placed_vertices();
                    let _ = vertices;
                    for (r, value) in values.iter().enumerate() {
                        let lo = starts[r] as usize;
                        let hi = starts.get(r + 1).map_or(placed.len(), |s| *s as usize);
                        let colour = colouring.linear(*value);
                        let base = lines.vertices();
                        for at in placed.iter().take(hi).skip(lo) {
                            lines.push(framing.local(*at), [0.0, 0.0, 1.0], colour);
                        }
                        for step in 0..hi.saturating_sub(lo).saturating_sub(1) {
                            lines.indices.push(base + step as u32);
                            lines.indices.push(base + step as u32 + 1);
                        }
                    }
                }
            }
        }
        ([solid, lines, dots], probes, notes)
    }

    /// Which side panels there is room for, and the first one that had to go.
    ///
    /// Widths are the minimums the panels are held to below; [`VIEWPORT_FLOOR`] is what the
    /// viewport must keep.
    fn panels_that_fit(&self, width: f32) -> (Panels, Vec<&'static str>) {
        const FLOOR: f32 = VIEWPORT_FLOOR;
        let mut fits = Panels {
            outliner: self.show_outliner,
            text: self.show_text,
            inspector: self.show_inspector,
            assets: self.show_assets,
        };
        // The viewport has a gap of its own, on the side no panel is against: with one panel up
        // the chrome measured 16 points, not 8, and the viewport settled at 272 against a floor
        // of 280. `+ gap` unconditionally is that side.
        let gap = panel_gap();
        let taken = |p: &Panels| gap + p.columns().map(|w| w + gap).sum::<f32>();
        // **Every panel that went, in the order it went.** This was an `Option` holding the first,
        // which was right while the first was the inspector and the test that guards this asked
        // after the inspector. With the assets going first it named them alone at 500 points —
        // where the assets, the inspector and the scene text had all gone — and the inspector
        // left without a word, which is the silent failure that test exists for.
        let mut dropped = Vec::new();

        // **Three steps, written out**, least useful first for somebody looking at a picture. The
        // scene text's column goes whole, assets and all: the assets are a palette of files to
        // add and the text is the scene, and neither is what a view is for. Dropping the assets
        // alone would free nothing, since the text is the wider of the two. Then the inspector,
        // which takes the outliner's column from its 200 points to the outliner's 170 and
        // describes a selection the viewport is already showing. The outliner is how you *choose*
        // what to look at, so it goes last.
        if width - taken(&fits) < FLOOR && (fits.assets || fits.text) {
            if fits.assets {
                dropped.push("the assets");
            }
            if fits.text {
                dropped.push("the scene text");
            }
            fits.assets = false;
            fits.text = false;
        }
        if width - taken(&fits) < FLOOR && fits.inspector {
            fits.inspector = false;
            dropped.push("the inspector");
        }
        if width - taken(&fits) < FLOOR && fits.outliner {
            fits.outliner = false;
            dropped.push("the outliner");
        }
        (fits, dropped)
    }

    /// What each shown side panel may grow to, so that the viewport keeps its floor.
    ///
    /// **`panels_that_fit` reserved the minimums and the panels spent their defaults.** Measured
    /// through `--ui-dump`, which reports the callback's own rect: at a 900-point window the
    /// arithmetic said `view=290` and the rect was **0 x 870** — the panels had taken 260, 430 and
    /// 320 against the 170, 240 and 200 that were budgeted, and the viewport got the remainder,
    /// which was nothing. Zero at 1000, 950, 900 and 700 points. That is the same zero-width rect
    /// the panel comment above was written about; dropping a panel had made it rarer and the sum
    /// still had the hole in it.
    ///
    /// So the budget is handed to the spenders. Every shown panel keeps its minimum and takes an
    /// equal share of what is left over the floor, which makes the sum of the maxima exactly
    /// `width - VIEWPORT_FLOOR`: the floor now holds however the panels are dragged, rather than
    /// only while nobody drags them. `size_range` clamps a remembered width into the range each
    /// frame, so narrowing the window pulls a panel in rather than eating the view.
    fn panel_budget(&self, width: f32, fits: &Panels) -> f32 {
        let mins: f32 = fits.columns().sum();
        let shown = fits.columns().count();
        if shown == 0 {
            return 0.0;
        }
        let gaps = (shown as f32 + 1.0) * panel_gap();
        (width - VIEWPORT_FLOOR - mins - gaps).max(0.0) / shown as f32
    }

    /// The scale the colour bar shows. The first drawn panel that has one: a viewport holding two
    /// quantities cannot draw one bar for both, and drawing the first with its name on it beats
    /// drawing none.
    fn legend(&self) -> Option<Legend> {
        let view = self.run.as_ref()?;
        let frame = view
            .run
            .frames
            .get(view.frame.min(view.run.frames.len().saturating_sub(1)))?;
        frame
            .panels
            .iter()
            .filter(|p| self.draws(p.name()) && p.of().is_none())
            .find_map(|panel| {
                let host = panel.name();
                let panel = editor_core::coloured(
                    frame,
                    panel,
                    self.colour_by.get(host).map(String::as_str),
                );
                let scale = view.run.scale_of(panel.name());
                scale.map(|(lo, hi)| Legend {
                    lo,
                    hi,
                    label: format!("{} / {}", panel.name(), panel.unit()),
                    signed: editor_core::scale_is_signed(scale),
                })
            })
    }

    /// Whether the strip carries a line of notes: how to read a field's colours, or the count of
    /// what the shaded pass drew.
    fn noted(&self) -> bool {
        self.run.as_ref().is_some_and(|v| {
            (self.shaded && self.draw_counts)
                || v.run.frames.get(v.frame).is_some_and(|f| {
                    f.panels.iter().any(|p| {
                        matches!(p, viewer_core::Panel::Field { .. })
                            && p.of().is_none()
                            && self.draws(p.name())
                    })
                })
        })
    }

    /// The most readings a frame of the run has, and the most characters in one: see
    /// [`App::column`]. Counts only the frames it has not.
    fn readings_extent(&mut self) -> (usize, usize) {
        let Some(view) = &self.run else {
            return (0, 0);
        };
        let frames = &view.run.frames;
        let (generation, counted, ..) = self.column;
        if generation != self.run_generation || counted > frames.len() {
            self.column = (self.run_generation, 0, 0, 0);
        }
        for f in &frames[self.column.1..] {
            self.column.2 = self.column.2.max(f.readings.len());
            for r in &f.readings {
                self.column.3 = self.column.3.max(reading_line(r).chars().count());
            }
        }
        self.column.1 = frames.len();
        (self.column.2, self.column.3)
    }

    /// The 3D viewport: wireframe extents from the text, run panels over them by shape.
    fn viewport(&mut self, ui: &mut egui::Ui) {
        let (response, painter) =
            ui.allocate_painter(ui.available_size(), egui::Sense::click_and_drag());
        let whole = response.rect;
        self.view_rect = Some(whole);

        // **The model has a stage, and the readouts have the strip under it.** The scale bar,
        // the colour bar, the line of notes and the transport took the viewport's bottom while
        // the camera fitted the model to the whole of it, so a fitted model sat under them:
        // scene 29's colour bar name `bracket / °C` was written over the bracket, and its note
        // over the bracket's foot. The picture is projected into `rect`, the stage, and only
        // what reads the picture is drawn in the strip.
        //
        // Counted, not measured, for the reason the transport is: a row for the frame slider
        // with its time, three for the isosurface level with its name and its note, 22 points a
        // widget row; then the bands of the bars and the notes, as many as there are.
        let rows = usize::from(self.run.as_ref().is_some_and(|v| v.run.frames.len() > 1)) * 2
            + usize::from(self.iso.is_some()) * 3
            + usize::from(self.section.is_some() && self.run.is_some()) * 2;
        let reserved = if rows == 0 {
            0.0
        } else {
            8.0 + rows as f32 * 22.0
        };
        // **The two bars share a band when they clear each other**, the colour bar's name whole and
        // the scale bar as long as it can be. A band each is what a narrow view needs — `room / Pa
        // (0 at the middle)` sat on `1 m` at 900 and 500 points — and 26 points off the model in
        // every other. The notes' band is there when there is a note.
        let legend = self.legend();
        let one_band = legend.as_ref().is_none_or(|l| {
            colour_name_room(&painter, whole, l, scale_bar_reach(whole.width()))
                >= bar_text_width(&painter, &l.full())
        });
        let bars = if one_band { 1.0 } else { 2.0 };
        let strip = reserved + bars * BAND + if self.noted() { BAND } else { OVER_BAND };
        // **And the readings go down the right or across the top**: see `Stage::of`.
        let (most, characters) = self.readings_extent();
        let widest = painter
            .layout_no_wrap(
                "0".repeat(characters),
                egui::FontId::monospace(11.0),
                egui::Color32::WHITE,
            )
            .size()
            .x;
        let stage = Stage::of(whole, strip, most, widest);
        let rect = stage.rect;
        let aspect = (rect.width() / rect.height().max(1.0)) as f64;

        // **The world this paint frames**, hoisted above the camera because the handles need it
        // and the handles have to answer before the camera does: one drag is either turning the
        // view or moving a domain, and whichever claims it, the other must not also act on it.
        let bounds = self.world();

        // **The one framing this paint uses**, settled here and above every reader of it — the
        // handles, the shaded batches and their cache key, the flat painter, the labels, the
        // scale bar and the probe — so no two of them can disagree within a frame.
        let framing = bounds.map(|world| self.settle_framing(world, aspect));

        // The translate handles, if a domain is selected and the scene has somewhere to put them.
        let mut moved: Option<(String, [f64; 3])> = None;
        // A turn is a third thing the drag can produce: a name, the world axis it was about, and
        // how far. Applied after the hit test for the same reason `moved` is -- the splice needs
        // `self.text` while the projection above still borrows `self.camera`.
        let mut turned: Option<(String, [f64; 3], f64)> = None;
        let mut holding = false;
        if let (Some(framing), Some(name)) = (framing, self.selected_domain()) {
            if let Some(origin) = self.handle_origin(&name) {
                let to_screen = |p: [f64; 3]| {
                    let q = self.camera.project(p, &framing, aspect);
                    egui::pos2(
                        rect.center().x + (q.x as f32) * rect.width() * 0.5,
                        rect.center().y - (q.y as f32) * rect.height() * 0.5,
                    )
                };
                let reach = framing.span * 0.35;
                let tip = |axis: [f64; 3]| {
                    [
                        origin[0] + axis[0] * reach,
                        origin[1] + axis[1] * reach,
                        origin[2] + axis[2] * reach,
                    ]
                };

                if response.drag_started() {
                    if let Some(at) = response.interact_pointer_pos() {
                        match self.gizmo {
                            Gizmo::Move => {
                                let base = to_screen(origin);
                                self.grabbed = AXES
                                    .iter()
                                    .enumerate()
                                    .map(|(i, (axis, _))| {
                                        (i, near_segment(at, base, to_screen(tip(*axis))))
                                    })
                                    .filter(|(_, d)| *d <= GRAB_RADIUS)
                                    .min_by(|a, b| a.1.total_cmp(&b.1))
                                    .map(|(i, _)| i);
                                self.grip = None;
                            }
                            Gizmo::Turn => {
                                // Nearest segment of any ring, and **which point of it** —
                                // the far side of a ring turns the other way, so the grip is
                                // part of the answer rather than a detail of finding it.
                                let mut best: Option<(f32, usize, [f64; 3])> = None;
                                for (i, (axis, _)) in AXES.iter().enumerate() {
                                    let pts = editor_core::edit::ring_points(origin, *axis, reach);
                                    for w in 0..pts.len() {
                                        let a = pts[w];
                                        let b = pts[(w + 1) % pts.len()];
                                        let d = near_segment(at, to_screen(a), to_screen(b));
                                        if d <= GRAB_RADIUS && best.is_none_or(|(bd, _, _)| d < bd)
                                        {
                                            best = Some((d, i, a));
                                        }
                                    }
                                }
                                self.grabbed = best.map(|(_, i, _)| i);
                                self.grip = best.map(|(_, _, p)| p);
                            }
                        }
                    }
                }
                if let Some(i) = self.grabbed {
                    holding = true;
                    if response.dragged() {
                        let d = response.drag_delta();
                        // Points to normalised device: the window is two across in both, and y
                        // runs the other way. Same mapping `project`'s screen conversion uses,
                        // read backwards.
                        let ndc = [
                            d.x as f64 / (rect.width() as f64 * 0.5).max(1.0),
                            -d.y as f64 / (rect.height() as f64 * 0.5).max(1.0),
                        ];
                        let axis = AXES[i].0;
                        match (self.gizmo, self.grip) {
                            (Gizmo::Move, _) => {
                                let t = editor_core::drag_along_axis(
                                    &self.camera,
                                    &framing,
                                    aspect,
                                    origin,
                                    axis,
                                    ndc,
                                );
                                if t != 0.0 {
                                    moved = Some((
                                        name.clone(),
                                        [axis[0] * t, axis[1] * t, axis[2] * t],
                                    ));
                                }
                            }
                            (Gizmo::Turn, Some(grip)) => {
                                let radians = editor_core::edit::turn_about_axis(
                                    &self.camera,
                                    &framing,
                                    aspect,
                                    origin,
                                    axis,
                                    grip,
                                    ndc,
                                );
                                if radians != 0.0 {
                                    turned = Some((name.clone(), axis, radians.to_degrees()));
                                }
                            }
                            // Held a ring and lost the grip: refuse rather than guess one.
                            (Gizmo::Turn, None) => {}
                        }
                    }
                }
            }
        }
        // **Pointing at the model** -- see `crate::aim`. An entry that says where, or the results
        // panel's probe, line, plane or box, decides what a click and a shift-drag set; the ray is
        // the projection read backwards, so the face under the pointer is the face drawn there.
        // Worked out before the camera, because a shift-drag that draws must not also turn it.
        let aim = framing.and_then(|_| self.aim());
        let shift = ui.input(|i| i.modifiers.shift);
        let ndc = |at: egui::Pos2| {
            (
                ((at.x - rect.center().x) / (rect.width() * 0.5).max(1.0)) as f64,
                ((rect.center().y - at.y) / (rect.height() * 0.5).max(1.0)) as f64,
            )
        };
        let camera = self.camera;
        let mut aimed_click: Option<editor_core::pick::Hit> = None;
        let mut drawn: Option<crate::aim::Drag> = None;
        // Whether the click was the aim's, so it does not also select what is under it.
        let mut consumed = false;
        match (framing, aim.as_ref()) {
            (Some(framing), Some(aim)) => {
                let ray = |at: egui::Pos2| {
                    let (x, y) = ndc(at);
                    camera.ray(x, y, &framing, aspect)
                };
                if response.drag_started() && shift && !holding && aim.drags() {
                    // From where the button went down, not where the drag was recognised: egui
                    // calls it a drag six points later, and a patch begun there would miss its
                    // first cell.
                    let from = ui
                        .input(|i| i.pointer.press_origin())
                        .or(response.interact_pointer_pos());
                    if let Some(h) = from.and_then(|p| aim.hit(&ray(p))) {
                        self.drawing = Some(crate::aim::Drag {
                            face: h.face,
                            start: h.local,
                            end: h.local,
                        });
                    }
                }
                if let Some(d) = self.drawing.as_mut() {
                    holding = true;
                    if let Some(p) = response.interact_pointer_pos() {
                        if let Some(end) = aim.end(d.face, &ray(p)) {
                            d.end = end;
                        }
                    }
                    if response.drag_stopped() {
                        drawn = self.drawing.take();
                    }
                }
                if response.clicked() && self.grabbed.is_none() {
                    let h = response
                        .interact_pointer_pos()
                        .and_then(|p| aim.hit(&ray(p)));
                    // An entry keeps the click even when it misses: a click beside the face meant
                    // for it is not a request to select something else and lose the entry. It says
                    // it missed, so a click that did nothing is not mistaken for one that did.
                    match aim {
                        crate::aim::Aim::Entry { target, .. } => {
                            consumed = true;
                            if h.is_none() {
                                self.status = editor_core::pick::missed(target);
                            }
                        }
                        crate::aim::Aim::Results(_) => consumed = h.is_some(),
                    }
                    aimed_click = h;
                }
            }
            _ => {
                self.drawing = None;
                // **An entry that cannot be pointed at says why**, and keeps the click: its domain
                // hidden, or not a grid the view knows. Silent, a click did nothing with no run
                // and took the entry's selection away with one.
                if response.clicked() && self.grabbed.is_none() {
                    if let Some(why) = self.unaimed() {
                        consumed = true;
                        self.status = why;
                    }
                }
            }
        }
        if let Some(aim) = aim.as_ref() {
            if let Some(h) = aimed_click {
                self.pointed(aim, h);
            }
            if let Some(d) = drawn {
                self.drew(aim, &d);
            }
        }

        if response.drag_stopped() {
            self.grabbed = None;
            self.grip = None;
        }
        // The pose is absolute in the file and the drag is a delta, so it is read, added to and
        // written back each frame. Applied after the hit test rather than inside it, because the
        // splice needs `self.text` and the projection above is still borrowing `self.camera`.
        if let Some((name, delta)) = moved {
            let at = editor_core::pose_of(&self.text, &name);
            let to = [at[0] + delta[0], at[1] + delta[1], at[2] + delta[2]];
            match editor_core::set_pose(&self.text, &name, to) {
                Ok(text) => {
                    // Fold in anything typed since the last edit, then record this one. The
                    // first commit is a no-op when nobody typed, by construction.
                    self.history.commit(self.text.clone());
                    self.text = text;
                    self.history.commit(self.text.clone());
                    self.dirty = true;
                    self.recheck();
                }
                Err(why) => self.status = why,
            }
        }

        // **A turn composes rather than replaces.** The file states one axis and one angle, and
        // the ring asks for a rotation about a *world* axis applied on top of whatever is there;
        // rotations do not commute, so the two are composed as rotations rather than added.
        // `editor_core::edit::compose_turns` is where that lives and where its tests are.
        if let Some((name, axis, degrees)) = turned {
            let now = editor_core::turn_of(&self.text, &name);
            let (next_axis, next_deg) = editor_core::edit::compose_turns(now, (axis, degrees));
            match editor_core::set_turn(&self.text, &name, next_axis, next_deg) {
                Ok(text) => {
                    self.history.commit(self.text.clone());
                    self.text = text;
                    self.history.commit(self.text.clone());
                    self.dirty = true;
                    self.recheck();
                }
                Err(why) => self.status = why,
            }
        }

        if response.dragged() && !holding {
            let d = response.drag_delta();
            self.camera.turn(d.x as f64 * 0.01, d.y as f64 * 0.01);
        }
        if response.hovered() {
            let scroll = ui.input(|i| i.smooth_scroll_delta.y) as f64;
            if scroll != 0.0 {
                self.camera.zoom(0.999_f64.powf(scroll * 3.0));
            }
        }
        // Where the cursor is, for the probe. `None` while dragging: a reader turning the model
        // is not asking what is under their finger, and a readout that flickers through every
        // body on the way is noise.
        let pointer = if response.dragged() {
            None
        } else {
            response.hover_pos()
        };
        let mut probe = Probe::default();
        // What the selection is, resolved to a name the panels can be matched against: the
        // outliner's paths are `/run/<name>` and `/domains/<name>` -- and below it the domain's
        // lists and entries, which select their domain's box -- and the viewport draws by name.
        let selected_name = self.selected.as_deref().and_then(|p| {
            p.strip_prefix("/run/")
                .or_else(|| p.strip_prefix("/domains/"))
                .or_else(|| p.strip_prefix("/readings/"))
                .map(|rest| rest.split('/').next().unwrap_or(rest).to_string())
        });

        let Some(framing) = framing else {
            // **Nothing to place, so the readings against time** — the numbers are the output,
            // and this is them drawn. `editor_core::chart` decides every coordinate; this paints
            // what it is handed and nothing else.
            if let Some(view) = &self.run {
                if let Some(drawing) = editor_core::diagram::view(
                    &self.checked.bodies,
                    &view.run,
                    self.log_readings,
                    whole.width() as f64,
                    whole.height() as f64,
                    view.frame,
                ) {
                    crate::results::paint(&painter, whole.min, &drawing);
                    return;
                }
            }
            painter.text(
                whole.center(),
                egui::Align2::CENTER_CENTER,
                editor_core::nothing_to_draw(self.checked.error.is_none(), self.run.is_some()),
                egui::FontId::proportional(14.0),
                ui.visuals().weak_text_color(),
            );
            return;
        };
        // Whether a projected point is between the planes the GPU clips at. The flat painter,
        // the labels and the probe all project on the CPU, where `Camera::project` can only
        // clamp; framed on one object, much of a scene of several scales is outside them, and a
        // point behind the eye projects to an enormous coordinate that a box edge is drawn from
        // and a label is clamped back onto the screen from. See `Camera::sees`.
        let seen = |p: [f64; 3]| self.camera.sees(&self.camera.project(p, &framing, aspect));
        // **And on the side of the section that is kept**, for what is model: a body, a splat, a
        // path, the probe's targets and the dump's `cover`. Not for what is *about* the model — a
        // domain's name, the results panel's plane, the faces an entry points at — which would
        // vanish with the half they are on and leave a reader not knowing what was cut.
        let section = self.section;
        let kept = |p: [f64; 3]| seen(p) && section.is_none_or(|s| s.keeps(p));

        // **The shaded pass.** Everything with a surface goes to the GPU with a depth buffer;
        // everything that is a *number* — labels, the colour bar, the readout — stays on egui on
        // top. The split is not stylistic: a caption has to be legible over whatever is behind it,
        // and geometry has to be occluded by whatever is in front of it, and one painter cannot do
        // both.
        if self.shaded {
            let key = self.geometry_key(&framing);
            if self.built != Some(key) {
                let ([solid, lines, dots], probes, notes) = self.batches(&framing);
                if self.dumping {
                    self.solid_copy = Some((solid.positions.clone(), solid.indices.clone()));
                }
                if let Ok(mut gpu) = self.gpu.lock() {
                    gpu.pending_solid = Some(solid);
                    gpu.pending_lines = Some(lines);
                    gpu.pending_dots = Some(dots);
                }
                self.shaded_probes = probes;
                self.shaded_notes = notes;
                self.built = Some(key);
            }
            let clip = self.camera.matrix(aspect);
            let plane = section.map_or(viewer_core::Section::NONE, |s| s.local(&framing));
            let gpu = self.gpu.clone();
            if std::env::var_os("PANTOMETRY_VIEWPORT").is_some() {
                eprintln!("viewport: adding a callback for rect {rect:?}");
            }
            painter.add(egui::PaintCallback {
                rect,
                callback: std::sync::Arc::new(eframe::egui_glow::CallbackFn::new(
                    move |info, glow_painter| {
                        if std::env::var_os("PANTOMETRY_VIEWPORT").is_some() {
                            eprintln!("viewport: the callback ran");
                        }
                        let px = info.viewport_in_pixels();
                        if let Ok(mut shared) = gpu.lock() {
                            shared.pixels_per_point = info.pixels_per_point;
                            shared.paint(
                                glow_painter.gl(),
                                glow_painter.intermediate_fbo(),
                                &clip,
                                plane,
                                [px.left_px, px.from_bottom_px, px.width_px, px.height_px],
                            );
                        }
                    },
                )),
            });
            // A driver that would not give a 3.3 core context loses the surfaces and keeps the
            // editor — and is told which of those happened, here, rather than shown an empty
            // rectangle that looks exactly like a scene with nothing in it.
            let failed = self.gpu.lock().ok().and_then(|g| g.error.clone());
            if let Some(why) = failed {
                self.shaded = false;
                self.status = format!("{why} — flat view instead");
            }
        }

        // **The projection returns a depth and this keeps it.** `Camera::project` computes
        // "distance from the eye, larger is further"; the closure here returned only a position,
        // so paint order was recovered afterwards by projecting each point a second time a
        // millimetre along world z and taking the reciprocal of the screen separation. That is
        // proportional to how far *off the view axis* a point is, not to how far away, and it
        // ordered 26% of a 6x6x6 splat lattice backwards — worst at the centre of the screen,
        // which is where the object is. The browser shell had always sorted by the real depth;
        // both call `editor_core::far_to_near` now, so there is one copy to be wrong.
        let project = |p: [f64; 3]| -> (egui::Pos2, f64) {
            let q = self.camera.project(p, &framing, aspect);
            (
                egui::pos2(
                    rect.center().x + (q.x as f32) * rect.width() * 0.5,
                    rect.center().y - (q.y as f32) * rect.height() * 0.5,
                ),
                q.depth,
            )
        };
        let to_screen = |p: [f64; 3]| -> egui::Pos2 { project(p).0 };

        // What the dump reads to find a string over the model: every shaded triangle, projected
        // the way every label is. A triangle with a corner the camera cannot see is left out
        // rather than clamped onto the screen as a sliver it is not.
        self.cover.clear();
        self.attached.clear();
        if self.dumping && self.shaded {
            if let Some((positions, indices)) = &self.solid_copy {
                let world = |v: usize| {
                    let at =
                        |a: usize| positions[3 * v + a] as f64 * framing.span + framing.centre[a];
                    [at(0), at(1), at(2)]
                };
                for k in 0..indices.len() / 3 {
                    let ps = [0, 1, 2].map(|c| world(indices[3 * k + c] as usize));
                    if ps.iter().all(|p| kept(*p)) {
                        self.cover.push(ps.map(to_screen));
                    }
                }
            }
        }

        // **The translate handles**, on top of everything because they are a control rather than
        // a picture — the same reason every caption and the colour bar are egui over the shaded
        // pass. Painted last, below, so nothing occludes what the pointer has to hit; the hit
        // test above uses the same origin and the same reach, so what is drawn is what is grabbed.
        //
        // In `Turn` the same list holds the **rings**: each is a closed polyline, and it comes
        // from `ring_points` — the one the hit test above walks — so what is drawn is what is
        // grabbed. That equality is the reason both go through the same function rather than
        // each computing a circle.
        let reach = framing.span * 0.35;
        let handles: Vec<(usize, Vec<egui::Pos2>)> = match self.selected_domain() {
            Some(name) => match self.handle_origin(&name) {
                Some(origin) => AXES
                    .iter()
                    .enumerate()
                    .map(|(i, (axis, _))| {
                        let world: Vec<[f64; 3]> = match self.gizmo {
                            Gizmo::Move => vec![
                                origin,
                                [
                                    origin[0] + axis[0] * reach,
                                    origin[1] + axis[1] * reach,
                                    origin[2] + axis[2] * reach,
                                ],
                            ],
                            Gizmo::Turn => {
                                let mut p = editor_core::edit::ring_points(origin, *axis, reach);
                                // Closed: the last segment back to the first is a segment a
                                // pointer can be over, and a ring with a gap in it is a ring
                                // that refuses in one place for no reason a person can see.
                                if let Some(first) = p.first().copied() {
                                    p.push(first);
                                }
                                p
                            }
                        };
                        (i, world.into_iter().map(to_screen).collect())
                    })
                    .collect(),
                None => Vec::new(),
            },
            None => Vec::new(),
        };

        // **One bottom, shared.** The scale bar, the colour bar, the count of what the shaded
        // pass drew and the frame transport each anchored to `rect.bottom()` on their own, and
        // with a run open the slider was laid out through the middle of the count: `--ui-dump`
        // reported `overlap=2` and marked `13`, `frame` and `0 triangles, 0 lines, 0 paints` as
        // sitting on each other.
        //
        // **Counted, not measured** — see `strip` at the top, where the stage is cut from the
        // same numbers. A number arrived at that way is exactly the kind that goes quietly wrong,
        // so `a_frame_of_the_editor_can_be_read` asserts `overlap` is zero on a run with both.
        // The bands of the strip above the transport: the scale bar and the colour bar, in one or
        // in two, and the fields' notes with, when asked for, the count of what the shaded pass drew.
        let floor =
            egui::Rect::from_min_max(whole.min, egui::pos2(whole.max.x, whole.max.y - reserved));

        // **Where a label hung from a corner may reach down to.** A domain's name sits above its
        // first corner, so the camera decides its height, while the strip under the stage holds
        // the readouts. With the results panel taking the bottom of the window, the built-in
        // room's corner fell on the draw count at 700 points; a name is held on the stage.
        //
        // **And never above the viewport's own top.** With the results panel taking the bottom
        // of a short window the bottom less the bands was above the viewport, every corner was
        // held there, and the painter clipped every name away with nothing said. Held inside, a
        // crowded short view may stack labels over the readouts, which is legible; clipped, it
        // was empty.
        let lowest = (rect.bottom() - 4.0).max(rect.top() + 16.0);
        // **What the corner labels have taken, so a second one finds room.** Two domains that
        // share a corner — a structure on its block's own grid, two pucks side by side — drew their
        // names on one spot and their notes on another: scene 25's `module` and `stress` at one
        // point. A name steps up past what is taken.
        let mut taken: Vec<(egui::Rect, String)> = Vec::new();
        // **A field's note, for the strip, not for its corner.** Hung below the field's first
        // corner it was written over the model wherever the camera put that corner — scene 29's
        // `field: false colour — nothing here is hot enough to glow` across the bracket's foot.
        // It says how to read the colours, so it goes where the colour bar is: one line, each
        // note once with the fields that carry it.
        let mut field_notes: Vec<(&'static str, Vec<String>)> = Vec::new();
        let clear = |taken: &[(egui::Rect, String)], r: egui::Rect| {
            !taken.iter().any(|(t, _)| {
                t.shrink2(egui::vec2(0.0, 2.0))
                    .intersects(r.shrink2(egui::vec2(0.0, 2.0)))
            })
        };

        // The scene's own geometry: every placed extent, wireframed. Drawn from the text, not
        // the run, so layout is visible while editing and before anything is computed.
        //
        // **Painted flat only when the shaded pass is off.** With surfaces on screen a wireframe
        // has to be behind them where it is behind them, and egui has no depth buffer to do that
        // with — so it moves into the line pass, which shares one. A box outline drawn over a solid
        // it is inside says the solid is not there.
        let wire = ui.visuals().weak_text_color();
        let highlight = egui::Color32::from_rgb(255, 190, 60);
        for placed in &self.checked.boxes {
            if !self.draws(&placed.name) {
                continue;
            }
            let picked = selected_name.as_deref() == Some(placed.name.as_str());
            let stroke = if picked {
                egui::Stroke::new(2.0_f32, highlight)
            } else {
                egui::Stroke::new(1.0_f32, wire)
            };
            if !self.shaded {
                for (a, b) in editor_core::EDGES {
                    if !kept(placed.corners[a]) || !kept(placed.corners[b]) {
                        continue;
                    }
                    painter.line_segment(
                        [to_screen(placed.corners[a]), to_screen(placed.corners[b])],
                        stroke,
                    );
                }
            }
            // The name, held inside the viewport. It hangs off a *projected* corner, so the
            // camera decides where it lands: in a 700-point window the only domain in scene 07
            // put its label at x=698 of 700 and the word was clipped to its first letters. Laid
            // out first and then clamped, rather than drawn and left where it fell.
            let colour = if picked {
                highlight
            } else {
                ui.visuals().text_color()
            };
            let galley = painter.layout_no_wrap(
                placed.name.clone(),
                egui::FontId::proportional(12.0),
                colour,
            );
            let at = to_screen(placed.corners[0]);
            // **Only a corner that is on screen holds a label up.** The clamp below pulls a label
            // in from just past the edge, which is what it is for; framed on one object, every
            // other domain's corner is far outside the rect or behind the eye, and the clamp
            // pulled each of their names onto the edge of a picture they are not in.
            if !seen(placed.corners[0]) || !rect.expand(galley.rect.width()).contains(at) {
                continue;
            }
            let x =
                at.x.min(rect.right() - galley.rect.width())
                    .max(rect.left());
            let mut place = egui::Rect::from_min_size(
                egui::pos2(x, at.y.min(lowest) - galley.rect.height()),
                galley.rect.size(),
            );
            // Up past what is taken, and no further than the viewport's top: a name stacked off
            // the picture is a name nobody reads.
            while !clear(&taken, place) && place.top() - galley.rect.height() >= rect.top() {
                place = place.translate(egui::vec2(0.0, -galley.rect.height()));
            }
            taken.push((place, placed.name.clone()));
            self.attached.push(place);
            // On a plate when there are surfaces under it: scene 29's `bracket` was dark grey on
            // the bracket's own green and read as a smudge.
            if self.shaded {
                painter.rect_filled(
                    place.expand(2.0),
                    2.0,
                    ui.visuals().extreme_bg_color.gamma_multiply(0.85),
                );
            }
            painter.galley(place.min, galley, colour);
        }

        // **What the results panel is reading, where it is.** The plane, the line, the probe or
        // the box, drawn over the picture like a handle is: a number about a place is only as
        // good as knowing which place, and the panel's coordinates are in the domain's own frame.
        if self.show_results {
            if let Some(view) = &self.run {
                let overlay = crate::results::overlay(&self.results, &view.run, view.frame);
                let ink = egui::Stroke::new(1.5_f32, egui::Color32::from_rgb(40, 200, 220));
                for line in &overlay.lines {
                    for pair in line.windows(2) {
                        if seen(pair[0]) && seen(pair[1]) {
                            painter.line_segment([to_screen(pair[0]), to_screen(pair[1])], ink);
                        }
                    }
                }
                for (mark, word) in &overlay.marks {
                    if seen(*mark) {
                        let at = to_screen(*mark);
                        painter.circle_stroke(at, 5.0, ink);
                        // In the ring's colour on a plate of the viewport's, so it reads over a
                        // surface of any colour and is known as the ring's and not the model's.
                        let galley = painter.layout_no_wrap(
                            word.to_string(),
                            egui::FontId::proportional(11.0),
                            ink.color,
                        );
                        // Right of the ring, else left, below or above: whichever is clear of the
                        // names. A maximum at a domain's first corner — every scene whose field
                        // peaks where its name hangs, 02, 04, 10, 14 and 39 — put `max` on the name.
                        let size = galley.size();
                        let place = [
                            egui::vec2(8.0, -size.y * 0.5),
                            egui::vec2(-8.0 - size.x, -size.y * 0.5),
                            egui::vec2(-size.x * 0.5, 8.0),
                            egui::vec2(-size.x * 0.5, -8.0 - size.y),
                        ]
                        .into_iter()
                        .map(|d| egui::Rect::from_min_size(at + d, size))
                        .find(|r| clear(&taken, r.expand(2.0)))
                        .unwrap_or_else(|| {
                            egui::Rect::from_min_size(at + egui::vec2(8.0, -size.y * 0.5), size)
                        });
                        painter.rect_filled(
                            place.expand(2.0),
                            2.0,
                            ui.visuals().extreme_bg_color.gamma_multiply(0.85),
                        );
                        self.attached.push(place);
                        painter.galley(place.min, galley, ink.color);
                    }
                }
            }
        }

        // **What is being pointed at, on the model.** The selected entry's face, patch or box; the
        // names of the faces toward the eye, so `x-max` is a place and not a word; the drag's
        // patch, box or line as it is drawn; and the face and cell under the pointer, with what a
        // click there would do.
        let mut aim_hover = false;
        if let Some(aim) = aim.as_ref() {
            let on_screen = |p: [f64; 3]| seen(p).then(|| to_screen(p));
            let eye = camera.ray(0.0, 0.0, &framing, aspect).origin;
            if let crate::aim::Aim::Entry {
                target,
                stated: Some(stated),
                ..
            } = aim
            {
                crate::aim::draw_stated(&painter, target, stated, eye, &on_screen);
            }
            if matches!(aim, crate::aim::Aim::Entry { .. }) {
                for (face, centre) in aim.facing(eye) {
                    if let Some(at) = on_screen(centre).filter(|at| rect.contains(*at)) {
                        let written = painter.text(
                            at,
                            egui::Align2::CENTER_CENTER,
                            face.spelled(),
                            egui::FontId::proportional(11.0),
                            ui.visuals().weak_text_color(),
                        );
                        self.attached.push(written);
                    }
                }
            }
            let cyan = egui::Color32::from_rgb(40, 200, 220);
            if let Some(d) = self.drawing.as_ref() {
                match aim.outline(d) {
                    Some(corners) => crate::aim::quad(
                        &painter,
                        &corners,
                        egui::Color32::from_rgba_unmultiplied(40, 200, 220, 70),
                        egui::Stroke::new(2.0_f32, cyan),
                        &on_screen,
                    ),
                    None => {
                        let place = aim.place();
                        if let (Some(a), Some(b)) = (
                            on_screen(place.apply(d.start)),
                            on_screen(place.apply(d.end)),
                        ) {
                            painter.line_segment([a, b], egui::Stroke::new(2.0_f32, cyan));
                        }
                    }
                }
            } else if let Some(at) = pointer.filter(|p| rect.contains(*p)) {
                let (x, y) = ndc(at);
                if let Some(h) = aim.hit(&camera.ray(x, y, &framing, aspect)) {
                    aim_hover = true;
                    if let crate::aim::Aim::Entry { target, .. } = aim {
                        let [u, v] = target.on(h.face, target.cell_at(h.local));
                        crate::aim::quad(
                            &painter,
                            &target.patch_corners(h.face, ([u, v], [u + 1, v + 1])),
                            egui::Color32::from_rgba_unmultiplied(40, 200, 220, 90),
                            egui::Stroke::new(1.5_f32, cyan),
                            &on_screen,
                        );
                    } else if let Some(p) = on_screen(aim.place().apply(h.local)) {
                        painter.circle_stroke(p, 5.0, egui::Stroke::new(1.5_f32, cyan));
                    }
                    let box_rect = crate::aim::draw_readout(
                        &painter,
                        rect,
                        at,
                        &format!("{}\n{}", aim.readout(&h), aim.hint()),
                        ui.visuals(),
                    );
                    self.attached.push(box_rect);
                }
            }
        }

        // How big any of this is. A viewport with no scale is a picture of a shape and not of a
        // part: the same wireframe serves a 40 mm die and a 4 m room, and until now nothing on
        // screen said which. Drawn from the framing's own span, so it is the model's metres and
        // not the window's pixels.

        scale_bar(
            &painter,
            floor,
            self.camera
                .across_per_metre(&framing, aspect)
                .map(|per| per * f64::from(rect.width()) * 0.5),
            ui.visuals().weak_text_color(),
        );

        // The run, by shape. Points are circles, paths are polylines, fields are splats, all
        // coloured by value on the run-wide scale — one scale across the run, never per frame,
        // for the reason viewer-core states; while a run streams, "the run" is the run so far,
        // and the colours settle when it does.
        // **The balls of a body before any run**, for the painter when the shaded pass is off, and
        // for the pointer either way: the one under it says which row it is, and a click opens it.
        let starts: Vec<&editor_core::PlacedBall> = self.starting().collect();
        let depths: Vec<f64> = starts.iter().map(|b| project(b.at).1).collect();
        for i in editor_core::far_to_near(&depths) {
            let b = starts[i];
            if !kept(b.at) {
                continue;
            }
            let at = to_screen(b.at);
            let up = self.camera.looks(b.radius_m, depths[i], &framing) as f32;
            let size = (up * rect.height() * 0.5).max(1.0);
            if !self.shaded {
                let fill = if self.selects(b) {
                    highlight
                } else {
                    egui::Color32::from_gray(150)
                };
                painter.circle(at, size, fill, egui::Stroke::new(1.0_f32, wire));
            }
            // A ring on the one ball selected, over the shaded pass: behind the rest of its body
            // its colour alone is a sliver of it.
            if self.selected.as_deref() == Some(b.path.as_str()) {
                painter.circle_stroke(at, size, egui::Stroke::new(2.0_f32, highlight));
            }
            probe.offer(pointer, at, size.max(6.0), depths[i], &b.path, || {
                starting_label(b)
            });
        }

        // Answered before `self.run` is borrowed mutably below: `draws` reads `self`, and the
        // borrow checker is right that it cannot do so while `view` is out.
        let visible_names: Vec<String> = self
            .run
            .as_ref()
            .and_then(|v| v.run.frames.first())
            .map(|f| {
                f.panels
                    .iter()
                    .filter(|p| self.draws(p.name()) && p.of().is_none())
                    .map(|p| p.name().to_string())
                    .collect()
            })
            .unwrap_or_default();
        // **Everything below is about a run, and there may not be one.** This used to be an
        // early `return`, which quietly took the rest of the function with it: the translate
        // handles are painted after this point, so on a scene that had not been run they were
        // computed, hit-tested and never drawn. Compiles, passes, does nothing.
        // Read before `self.run` is borrowed: both are `&self` methods, and the strip below
        // needs them while it holds the run mutably.
        let (iso_lo, iso_hi) = self.iso_range();
        let iso_frame = self.frame_range();
        let section_span = self.section.map(|s| self.section_range(s.axis));
        let iso = &mut self.iso;
        let section = &mut self.section;
        if let Some(view) = &mut self.run {
            if view.partial {
                painter.text(
                    egui::pos2(rect.left() + 8.0, rect.top() + 8.0),
                    egui::Align2::LEFT_TOP,
                    "streaming — a prefix of the run",
                    egui::FontId::proportional(12.0),
                    crate::edit::caution(ui.visuals()),
                );
            }
            let frames = view.run.frames.len();
            if frames > 1 || iso.is_some() || section.is_some() {
                // **One strip, because two `bottom_up` scopes on the same rect draw on top of
                // each other.** The frame slider was here first; the isosurface level joined it
                // when it left the View menu, and it stacks above rather than over.
                ui.scope_builder(egui::UiBuilder::new().max_rect(whole.shrink(8.0)), |ui| {
                    // Both sliders' rails, in a colour that reads on the viewport's grey: see the
                    // frame slider below. Scoped, so no other widget's fill changes.
                    let rail = ui.visuals().weak_text_color();
                    ui.visuals_mut().widgets.inactive.bg_fill = rail;
                    ui.with_layout(egui::Layout::bottom_up(egui::Align::LEFT), |ui| {
                        if frames > 1 {
                            // **The time above the slider, not beside it.** Side by side they are
                            // one row that does not fit a narrow viewport: at 260 points
                            // `t = 0.020000 s` was laid out past the right edge and clipped by
                            // it, which `--ui-dump`'s `cut` column reported. Wrapping the row
                            // would fix the clipping and make the transport's height depend on
                            // the width, which the band the readouts above it reserve cannot ask
                            // about. Two rows always is the arrangement with one answer.
                            // **A rail you can see, as long as the stage.** It was egui's default:
                            // 100 points of rail in `inactive.bg_fill`, which is the grey of the
                            // viewport it sits on, so the figure showed a knob, `13` and `frame`
                            // and no track — on a view 754 points wide, the number beside the
                            // rail was 121 points from the slider's left edge. The
                            // rail is in the weak text colour, set above, which is chosen to be
                            // read on that grey; it is filled to the knob, and given the stage's
                            // width less the number and the word.
                            let word = "frame";
                            let beside = ui.spacing().interact_size.x
                                + 2.0 * ui.spacing().item_spacing.x
                                + ui.fonts_mut(|f| {
                                    f.layout_no_wrap(
                                        word.into(),
                                        egui::TextStyle::Body.resolve(ui.style()),
                                        egui::Color32::PLACEHOLDER,
                                    )
                                    .size()
                                    .x
                                });
                            ui.spacing_mut().slider_width =
                                (ui.available_width() - beside).max(100.0);
                            ui.add(
                                egui::Slider::new(&mut view.frame, 0..=frames - 1)
                                    .text(word)
                                    .trailing_fill(true),
                            );
                            // **In the charts' unit.** This said seconds whatever the run, and
                            // the charts below said the unit the run's span is read in: scene
                            // 29's last frame was `t = 200.00 s` over a time axis in minutes.
                            let fs = &view.run.frames;
                            ui.label(format!(
                                "t = {}",
                                editor_core::chart::time_of_run(
                                    fs[fs.len() - 1].t - fs[0].t,
                                    fs[view.frame].t
                                )
                            ));
                        }
                        if let Some(level) = iso.as_mut() {
                            // **What this frame actually reaches**, because the slider spans the
                            // *run* and a frame is usually narrower. Scene 15's hot spot starts
                            // 60 K above ambient and has diffused to 7 K by the last frame, so
                            // seven eighths of the slider's travel draw the same tiny blob —
                            // which reads as a broken control rather than as a level nothing has
                            // reached.
                            //
                            // The range stays the run's: rescaling per frame would make "the
                            // surface at 300 K" a different temperature at every frame, which is
                            // the mistake every other picture here avoids. So the silence is
                            // labelled instead.
                            match iso_frame {
                                Some((flo, fhi)) => {
                                    let inside = (flo..=fhi).contains(level);
                                    let note = format!("this frame: {flo:.6} to {fhi:.6}");
                                    if inside {
                                        ui.label(egui::RichText::new(note).weak().size(11.0));
                                    } else {
                                        ui.label(
                                            egui::RichText::new(format!(
                                                "{note} — nothing reaches this level here"
                                            ))
                                            .weak()
                                            .size(11.0)
                                            .color(crate::edit::caution(ui.visuals())),
                                        );
                                    }
                                }
                                None => {
                                    ui.label(
                                        egui::RichText::new("no field in this frame")
                                            .weak()
                                            .size(11.0),
                                    );
                                }
                            }
                            // **The name above the slider, not beside it**, for the reason the
                            // time is above the frame slider. At egui 0.37's 13 points the row
                            // `0.00 isosurface level` ended at x=262 of a 260-point window, and
                            // `--ui-dump` marked it cut; a row of its own has one height at every
                            // width, which the band reserved above can count.
                            ui.add(egui::Slider::new(level, iso_lo..=iso_hi));
                            ui.label("isosurface level");
                        }
                        // **Where the cut is, in millimetres**, which is what a scene states its
                        // sizes in; the plane itself is kept in metres. The name above the slider
                        // says which side is gone, because a cut model and a model with a part
                        // missing look the same.
                        if let (Some(s), Some((lo, hi))) = (section.as_mut(), section_span) {
                            let mut mm = s.at * 1e3;
                            if ui
                                // The unit as the slider's word, as `frame` is the frame
                                // slider's: as a suffix egui lays it out as a second string
                                // touching the number, and `--ui-dump` counted the pair.
                                .add(egui::Slider::new(&mut mm, lo * 1e3..=hi * 1e3).text("mm"))
                                .changed()
                            {
                                s.at = mm * 1e-3;
                            }
                            let name = ["x", "y", "z"][s.axis.min(2)];
                            let sign = if s.above { "+" } else { "−" };
                            ui.label(format!("section in {name}, the {sign}{name} side cut away"));
                        }
                    });
                });
            }
            let frame = &view.run.frames[view.frame.min(frames - 1)];

            for panel in &frame.panels {
                if !visible_names.iter().any(|n| n == panel.name()) {
                    continue;
                }
                // In the field it is coloured by, as the shaded pass draws it; the colour bar
                // names that field, and a click still selects the panel's own row.
                let path = format!("/run/{}", panel.name());
                let host = panel.name();
                let panel = editor_core::coloured(
                    frame,
                    panel,
                    self.colour_by.get(host).map(String::as_str),
                );
                let scale = view.run.scale_of(panel.name());
                match panel {
                    viewer_core::Panel::Points {
                        name,
                        unit,
                        positions,
                        values,
                        ..
                    } => {
                        // Far to near, so a body in front covers one behind rather than whichever
                        // happened to be last in the array.
                        let pts = panel.placed_positions();
                        let _ = positions;
                        let depths: Vec<f64> = pts.iter().map(|p| project(*p).1).collect();
                        for i in editor_core::far_to_near(&depths) {
                            // Neither drawn nor offered to the probe: a body the GPU clipped is
                            // not under the cursor, wherever its direction happens to project.
                            if !kept(pts[i]) {
                                continue;
                            }
                            let at = to_screen(pts[i]);
                            // Its own size when the run says one, and never too small to see.
                            let size = panel.radii().get(i).map(|r| {
                                let up = self.camera.looks(*r, depths[i], &framing) as f32;
                                (up * rect.height() * 0.5).max(1.0)
                            });
                            if !self.shaded {
                                painter.circle_filled(
                                    at,
                                    size.unwrap_or(3.5),
                                    shade(values[i], scale),
                                );
                            }
                            // Anywhere on a ball is on the ball, not only near its centre.
                            let reach = size.unwrap_or(0.0).max(6.0);
                            probe.offer(pointer, at, reach, depths[i], &path, || {
                                format!(
                                    "{name} body {i}   {} {unit}",
                                    editor_core::magnitude(values[i])
                                )
                            });
                        }
                    }
                    viewer_core::Panel::Paths {
                        starts,
                        vertices,
                        values,
                        ..
                    } => {
                        for (r, value) in values.iter().enumerate() {
                            let lo = starts[r] as usize;
                            let hi = starts
                                .get(r + 1)
                                .map_or(vertices.len() / 3, |s| *s as usize);
                            if self.shaded {
                                continue;
                            }
                            let placed = panel.placed_vertices();
                            for w in lo..hi.saturating_sub(1) {
                                let (a, b) = (placed[w], placed[w + 1]);
                                if !kept(a) || !kept(b) {
                                    continue;
                                }
                                painter.line_segment(
                                    [to_screen(a), to_screen(b)],
                                    egui::Stroke::new(1.5_f32, shade(*value, scale)),
                                );
                            }
                        }
                    }
                    // A solid's edges, which is what a line painter can say about one. The
                    // shaded pass is the GPU's and this viewport is not it; the outliner names the
                    // panel `Surface` either way, so a reader is never left wondering what the
                    // wireframe is.
                    viewer_core::Panel::Surface { values, .. } => {
                        if !self.shaded {
                            let placed = panel.placed_surface_points();
                            for t in panel.surface_faces() {
                                let value = values.get(t[0]).copied().unwrap_or(0.0);
                                for k in 0..3 {
                                    let (a, b) = (placed[t[k]], placed[t[(k + 1) % 3]]);
                                    if !kept(a) || !kept(b) {
                                        continue;
                                    }
                                    painter.line_segment(
                                        [to_screen(a), to_screen(b)],
                                        egui::Stroke::new(0.7_f32, shade(value, scale)),
                                    );
                                }
                            }
                        }
                    }
                    viewer_core::Panel::Field {
                        name,
                        unit,
                        nx,
                        ny,
                        nz,
                        lattice,
                        values,
                        ..
                    } => {
                        // **The run's own extent first, the scene's placed box second.** A field
                        // carries the box it was sampled over now, so a run opened without the file
                        // that produced it still draws in the right place and at the right size. The
                        // placed box is the fallback for a run written before the format carried it,
                        // and a field with neither has nowhere to be drawn — which is said rather
                        // than shown as an absence.
                        let from_run =
                            panel
                                .placed_corners()
                                .map(|corners| editor_core::PlacedBox {
                                    name: name.clone(),
                                    corners,
                                });
                        let placed = from_run
                            .as_ref()
                            .or_else(|| self.checked.boxes.iter().find(|b| b.name == host));
                        let Some(b) = placed else {
                            continue;
                        };
                        let note = if self.shaded {
                            self.shaded_notes
                                .iter()
                                .find(|(n, _)| n == name)
                                .map(|(_, note)| *note)
                        } else {
                            draw_field(
                                &painter,
                                &project,
                                &kept,
                                b,
                                (*nx, *ny, *nz),
                                values,
                                unit,
                                scale,
                                pointer,
                                &mut probe,
                                (&path, name),
                                *lattice,
                            )
                        };
                        if let Some(note) = note {
                            match field_notes.iter_mut().find(|(n, _)| *n == note) {
                                Some((_, names)) => names.push(name.clone()),
                                None => field_notes.push((note, vec![name.clone()])),
                            }
                        }
                    }
                }
            }

            // The colour bar. Without it the viewport says *more* and *less* and never *how much* —
            // which is the whole difference between a picture and a reading, and the report grew one
            // for every view for the same reason.
            if let Some(legend) = &legend {
                // Beside the scale bar or in the band above it: see `one_band`.
                let up = if one_band { 0.0 } else { BAND };
                let above =
                    egui::Rect::from_min_max(floor.min, egui::pos2(floor.max.x, floor.max.y - up));
                colour_bar(&painter, above, legend, ui.visuals());
            }

            // The frame's readings, top-right: the numbers for everything that has no picture.
            //
            // `editor_core::magnitude`, not `{:.4}` — a cavity holding 3.19e-10 J printed `0.0000`
            // here beside a field the same run reported at 921 V/m.
            //
            // In the room `Stage::of` left them, and no further: what does not fit is counted.
            let readings = &frame.readings;
            let (shown, more) = stage.split(readings.len());
            let mut lines: Vec<(String, egui::Color32)> = readings[..shown]
                .iter()
                .map(|r| (reading_line(r), ui.visuals().text_color()))
                .collect();
            if more > 0 {
                lines.push((
                    format!("{more} more: Results, Readings"),
                    ui.visuals().weak_text_color(),
                ));
            }
            for (i, (line, ink)) in lines.into_iter().enumerate() {
                painter.text(
                    egui::pos2(
                        whole.right() - 8.0,
                        whole.top() + READING_TOP + i as f32 * READING_LINE,
                    ),
                    egui::Align2::RIGHT_TOP,
                    line,
                    egui::FontId::monospace(11.0),
                    ink,
                );
            }

            // The shaded view's readout, from the cache rather than from a fresh mesh.
            if self.shaded {
                for t in &self.shaded_probes {
                    if !kept(t.at) {
                        continue;
                    }
                    let (at, depth) = project(t.at);
                    probe.offer(pointer, at, 6.0, depth, &t.path, || t.label.clone());
                }
            }

            // The band over the bars: how to read the colours, left, and what the shaded pass
            // drew, right, when the View menu asks for it.
            let noted = floor.bottom() - (bars + 1.0) * BAND + 2.0;
            if !field_notes.is_empty() {
                let line = field_notes
                    .iter()
                    .map(|(note, names)| {
                        format!(
                            "{}: {}",
                            names.join(", "),
                            note.strip_prefix("field: ").unwrap_or(note)
                        )
                    })
                    .collect::<Vec<_>>()
                    .join("   ·   ");
                painter.text(
                    egui::pos2(floor.left() + 8.0, noted),
                    egui::Align2::LEFT_TOP,
                    line,
                    egui::FontId::proportional(11.0),
                    ui.visuals().weak_text_color(),
                );
            }
            // The only thing that distinguishes a pass drawing nothing from a pass never asked to
            // run — a renderer's question, so asked for rather than shown.
            if self.shaded && self.draw_counts {
                if let Ok(gpu) = self.gpu.lock() {
                    let (tris, lines, paints) = gpu.drawn;
                    painter.text(
                        egui::pos2(floor.right() - 8.0, noted),
                        egui::Align2::RIGHT_TOP,
                        format!("{tris} triangles, {lines} lines, {paints} paints"),
                        egui::FontId::monospace(10.0),
                        ui.visuals().weak_text_color(),
                    );
                }
            }
        }

        // The handles, over everything. Drawn from the positions computed before the geometry so
        // the hit test and the picture cannot drift apart.
        for (i, points) in &handles {
            let held = self.grabbed == Some(*i);
            let colour = AXES[*i].1;
            let stroke = egui::Stroke::new(if held { 3.5_f32 } else { 2.0_f32 }, colour);
            for pair in points.windows(2) {
                painter.line_segment([pair[0], pair[1]], stroke);
            }
            // An arrow gets a head; a ring does not, because a ring has no end and a blob on one
            // would read as the handle rather than as the whole circle being it.
            if self.gizmo == Gizmo::Move {
                if let Some(tip) = points.last() {
                    painter.circle_filled(*tip, if held { 6.0_f32 } else { 4.5_f32 }, colour);
                }
            }
        }

        // Which way the axes point, over the model so that it cannot hide the one thing that says
        // which way it is facing. In the top left: beside the readings when they are across the
        // top and leave room, and under the line that says a run is still streaming. It was in the
        // bottom left, which is where the camera a scene opens on puts the near end of a long
        // model and the names of its domains: scene 39's `thick heat` was written over the `z`.
        const TRIAD: f32 = 88.0;
        let top = if whole.width() - widest - 16.0 >= TRIAD {
            whole.top()
        } else {
            rect.top()
        };
        axis_triad(
            &painter,
            egui::pos2(whole.left() + 40.0, top + 60.0),
            &self.camera,
            ui.visuals().weak_text_color(),
        );

        // And what the cursor is over, if anything. A click on it selects.
        //
        // **Not while a handle is held.** A drag that ends on empty space reads as a click to
        // egui, so letting go of a handle over nothing would clear the selection and take the
        // handles away from under the pointer that was just using them.
        //
        // **And without a run only on something.** All that offers itself to the probe then is a
        // ball where it starts, so in most scenes `probe.path` is always `None` and this would
        // clear the selection on every click in the viewport — including the click that just
        // selected something. It was unreachable before the block above stopped being an early
        // `return`, which is the sort of thing removing a `return` quietly switches on.
        if response.clicked()
            && self.grabbed.is_none()
            && (self.run.is_some() || probe.path.is_some())
            && !consumed
        {
            // A click on nothing clears the selection, which is what every outliner does and is
            // the only way to get back to "no selection" without a keyboard.
            self.selected = probe.path.clone();
            if let Some(path) = &probe.path {
                self.reveal(path);
            }
        }
        // One readout at a time: over the domain being pointed at, the pointing's says what a
        // click would do, which is the question the pointer is asking there.
        if !aim_hover {
            if let Some(box_rect) = probe.draw(&painter, ui.visuals()) {
                self.attached.push(box_rect);
            }
        }
    }
}

/// What the pointer says of a ball that has not run: which it is, and how big across.
fn starting_label(b: &editor_core::PlacedBall) -> String {
    let row: Vec<&str> = b.path.rsplit('/').collect();
    let nth = |i: usize| {
        row.get(i)
            .and_then(|n| n.parse::<usize>().ok())
            .unwrap_or(0)
            + 1
    };
    let which = if row.get(1) == Some(&"balls") && row.get(3) == Some(&"clumps") {
        format!("body {}, ball {}", nth(2), nth(0))
    } else {
        format!("ball {}", nth(0))
    };
    format!(
        "{} {which}   {} mm across, before any run",
        b.name,
        editor_core::magnitude(2e3 * b.radius_m)
    )
}

/// Whether a tree path is a list inside an entry of a list: `/domains/columns/clumps/0/balls`.
fn within_an_entry(path: &str) -> bool {
    path.strip_prefix("/domains/")
        .is_some_and(|rest| rest.split('/').count() == 4)
}

/// The box a tree path refers to, for framing it.
///
/// Rebuilt from the same two sources the tree is, rather than carried on the selection: a
/// selection is a path and paths outlive the objects they name, so resolving late is what makes
/// a stale selection a missing box instead of a wrong one.
fn tree_bounds(
    checked: &editor_core::Checked,
    run: Option<&RunView>,
    path: &str,
) -> Option<[f64; 6]> {
    let frame = run.map_or(0, |v| v.frame);
    let tree = editor_core::tree(checked, run.map(|v| &v.run), frame);
    tree.find(path).and_then(|n| n.bounds)
}

/// The nearest thing under the cursor, and what to say about it.
///
/// A viewport you cannot point at makes a reader export a CSV to answer "what is that". Nearest
/// **to the eye** rather than nearest on screen among things within reach, so the thing named is
/// the thing they can see: two bodies overlapping in projection are two different answers and
/// only one of them is visible.
#[derive(Default)]
struct Probe {
    best: Option<(f64, egui::Pos2, String)>,
    /// The tree path of whatever the readout named, so a click selects the thing under the
    /// cursor. The outliner and the viewport are two views of one selection; a viewport you can
    /// read but not select from makes the reader find the row by hand.
    path: Option<String>,
}

impl Probe {
    fn offer(
        &mut self,
        pointer: Option<egui::Pos2>,
        at: egui::Pos2,
        reach: f32,
        depth: f64,
        path: &str,
        text: impl FnOnce() -> String,
    ) {
        let Some(p) = pointer else { return };
        if (p - at).length() > reach {
            return;
        }
        if self.best.as_ref().is_none_or(|(d, _, _)| depth < *d) {
            self.best = Some((depth, at, text()));
            self.path = Some(path.to_string());
        }
    }

    /// Draws the readout, and gives back its box: the dump's to leave alone over the model.
    fn draw(&self, painter: &egui::Painter, visuals: &egui::Visuals) -> Option<egui::Rect> {
        let Some((_, at, text)) = &self.best else {
            return None;
        };
        let font = egui::FontId::monospace(11.0);
        let galley = painter.layout_no_wrap(text.clone(), font, visuals.strong_text_color());
        let pad = egui::vec2(6.0, 3.0);
        let origin = *at + egui::vec2(10.0, -galley.size().y - 10.0);
        let box_rect = egui::Rect::from_min_size(origin, galley.size() + pad * 2.0);
        painter.rect_filled(box_rect, 3.0, visuals.extreme_bg_color);
        painter.rect_stroke(
            box_rect,
            3.0,
            egui::Stroke::new(1.0_f32, visuals.weak_text_color()),
            egui::StrokeKind::Inside,
        );
        painter.galley(origin + pad, galley, visuals.strong_text_color());
        painter.circle_stroke(
            *at,
            5.0,
            egui::Stroke::new(1.5_f32, visuals.strong_text_color()),
        );
        Some(box_rect)
    }
}

/// How wide a string is in the bars' type.
fn bar_text_width(painter: &egui::Painter, s: &str) -> f32 {
    painter
        .layout_no_wrap(
            s.to_string(),
            egui::FontId::monospace(10.0),
            egui::Color32::WHITE,
        )
        .rect
        .width()
}

/// How long the colour bar is in `rect`.
///
/// **Wide enough for its two ends and two characters between them.** The width was a share of the
/// viewport and nothing else, with a floor of 120 points — and `3.9674e-11` is 60 of them, so on
/// `docs/editor-protein.png` the two ends filled the floor exactly and read as
/// `3.9674e-119.5054e-11`. The middle label can be dropped; the ends cannot, so the bar grows.
fn colour_bar_width(painter: &egui::Painter, rect: egui::Rect, legend: &Legend) -> f32 {
    let scale = Some((legend.lo, legend.hi));
    let end = |u: f64| {
        bar_text_width(
            painter,
            &editor_core::magnitude(editor_core::bar_value(u, scale)),
        )
    };
    let ends = end(0.0) + end(1.0) + bar_text_width(painter, "00");
    (rect.width() * 0.28).clamp(120.0, 280.0).max(ends)
}

/// How much room the colour bar's name has left of it, when what is `left` of the view is taken.
fn colour_name_room(painter: &egui::Painter, rect: egui::Rect, legend: &Legend, left: f32) -> f32 {
    let bar = rect.right() - 16.0 - colour_bar_width(painter, rect, legend);
    bar - 8.0 - (rect.left() + left + 8.0)
}

/// A bar of the scale in use, with the numbers a reader needs to invert it.
///
/// The ends are `editor_core::bar_value`'s, so a diverging scale is labelled with the deflection
/// it actually covers rather than with the data's range — the two differ whenever the range is
/// not symmetric about zero, and labelling a symmetric scale with an asymmetric range is a lie
/// about where the neutral colour sits.
fn colour_bar(painter: &egui::Painter, rect: egui::Rect, legend: &Legend, visuals: &egui::Visuals) {
    let Legend { lo, hi, label, .. } = legend;
    let scale = Some((*lo, *hi));
    let font = egui::FontId::monospace(10.0);
    let label_of = |u: f64| editor_core::magnitude(editor_core::bar_value(u, scale));
    let span = |s: &str| bar_text_width(painter, s);
    let w = colour_bar_width(painter, rect, legend);
    let x0 = rect.right() - 16.0 - w;
    let y = rect.bottom() - 34.0;
    let steps = w as usize;
    for i in 0..steps {
        let u = i as f64 / (steps - 1).max(1) as f64;
        let [r, g, b] = editor_core::value_colour(editor_core::bar_value(u, scale), scale);
        painter.rect_filled(
            egui::Rect::from_min_size(egui::pos2(x0 + i as f32, y), egui::vec2(1.0, 9.0)),
            0.0,
            egui::Color32::from_rgb(r, g, b),
        );
    }
    // **The middle label only when all three fit.** They went in at 0, a half and 1 with no
    // regard for how wide they are: `303.58 314.59 325.59` clears on a 120-point bar and
    // `3.9674e-11 6.1364e-11 8.1054e-11` does not — it drew as `3.96746.13648.1054e-11`, three
    // numbers on top of one another, and a reader has no way to tell that from one long number.
    // The ends are what a bar is for and stay; the middle is a convenience and goes.
    // **The condition is that they do not overlap, exactly.** The left label starts at the bar's
    // left end, the right one ends at its right, and the middle is centred — so the middle clears
    // both when `w >= 2*max(left, right) + middle`, and not otherwise. A first attempt demanded a
    // gap of two characters on each side as well, which dropped the *bracket* figure's middle
    // label where it had always fitted: `texts=66` became `65` and the guard said so.
    let room = w >= 2.0 * span(&label_of(0.0)).max(span(&label_of(1.0))) + span(&label_of(0.5));
    let places: &[(f64, egui::Align2)] = if room {
        &[
            (0.0, egui::Align2::LEFT_TOP),
            (0.5, egui::Align2::CENTER_TOP),
            (1.0, egui::Align2::RIGHT_TOP),
        ]
    } else {
        &[
            (0.0, egui::Align2::LEFT_TOP),
            (1.0, egui::Align2::RIGHT_TOP),
        ]
    };
    for (u, align) in places {
        painter.text(
            egui::pos2(x0 + (*u as f32) * w, y + 11.0),
            *align,
            label_of(*u),
            font.clone(),
            visuals.weak_text_color(),
        );
    }
    // **The name stays inside the view.** It is right-aligned against the bar's left end and was
    // drawn whatever its width, so in a view near its 280-point floor `room / Pa  (0 at the
    // middle)` ran out of the viewport's left edge and over the asset section beside it — measured
    // at a 900-point window once the view had a column beside it rather than a gap. What does not
    // fit loses the note about the middle first, then its own end, and says so with an ellipsis.
    let room_left = colour_name_room(painter, rect, legend, 0.0);
    let full = legend.full();
    let name = if span(&full) <= room_left {
        full
    } else if span(label) <= room_left {
        label.to_string()
    } else {
        let mut kept: Vec<char> = label.chars().collect();
        loop {
            kept.pop();
            let shown = format!("{}…", kept.iter().collect::<String>());
            if kept.is_empty() || span(&shown) <= room_left {
                break if kept.is_empty() {
                    String::new()
                } else {
                    shown
                };
            }
        }
    };
    painter.text(
        egui::pos2(x0 - 8.0, y + 4.0),
        egui::Align2::RIGHT_CENTER,
        name,
        font,
        visuals.weak_text_color(),
    );
}

/// A bar of known length in model metres, so the viewport says how big the thing is.
///
/// `px_per_metre` is [`viewer_core::Camera::across_per_metre`] in pixels: a length square to the
/// view at the framing's centre, which is the one length a ruler can name. The length is then
/// rounded down a 1-2-5 ladder — the same reason the report's ticks use one, which is that a bar
/// labelled 0.3714 m is a bar nobody reads.
///
/// **It probed along world +x**, through the same projector as the geometry, and read the screen
/// distance as the scale. World +x is foreshortened by however the view is turned and lies off the
/// centre's depth, so at the camera every scene opens on (azimuth 0.7, elevation 0.4) the bar
/// measured 0.65 of the true scale and was drawn at 65% of the length its label named — a ruler
/// that changed length as the view turned.
fn scale_bar(
    painter: &egui::Painter,
    rect: egui::Rect,
    px_per_metre: Option<f64>,
    colour: egui::Color32,
) {
    let Some(px_per_metre) = px_per_metre.filter(|p| p.is_finite() && *p > 0.0) else {
        return;
    };
    // Aim for about a fifth of the window, then round down to 1, 2 or 5 times a power of ten.
    let want = (rect.width() as f64 * 0.2) / px_per_metre;
    let mag = 10f64.powf(want.log10().floor());
    let n = want / mag;
    let length = mag
        * if n >= 5.0 {
            5.0
        } else if n >= 2.0 {
            2.0
        } else {
            1.0
        };
    let px = (length * px_per_metre) as f32;
    if !(px.is_finite() && (12.0..rect.width() * 0.8).contains(&px)) {
        return;
    }
    let y = rect.bottom() - 14.0;
    let x0 = rect.left() + 16.0;
    let stroke = egui::Stroke::new(1.5_f32, colour);
    painter.line_segment([egui::pos2(x0, y), egui::pos2(x0 + px, y)], stroke);
    for x in [x0, x0 + px] {
        painter.line_segment([egui::pos2(x, y - 4.0), egui::pos2(x, y + 4.0)], stroke);
    }
    painter.text(
        egui::pos2(x0 + px * 0.5, y - 6.0),
        egui::Align2::CENTER_BOTTOM,
        metres(length),
        egui::FontId::monospace(10.0),
        colour,
    );
}

/// Which way the world's axes point: `x` red, `y` green, `z` blue, the order every CAD tool uses.
///
/// Drawn from [`viewer_core::Camera::axes`], which is the picture's own rotation, so the triad
/// cannot disagree with the model about which way is up. Back to front, so an axis pointing at the
/// eye is drawn over the other two; an axis pointing straight at the eye or away has no length on
/// the screen and keeps its letter at the centre, which is what it would look like.
fn axis_triad(
    painter: &egui::Painter,
    centre: egui::Pos2,
    camera: &viewer_core::Camera,
    ink: egui::Color32,
) {
    const LENGTH: f32 = 28.0;
    let colours = [
        egui::Color32::from_rgb(220, 70, 60),
        egui::Color32::from_rgb(80, 190, 80),
        egui::Color32::from_rgb(70, 130, 230),
    ];
    let axes = camera.axes();
    let mut order = [0usize, 1, 2];
    order.sort_by(|&a, &b| axes[a][2].total_cmp(&axes[b][2]));
    painter.circle_filled(centre, 2.0, ink);
    for i in order {
        let tip = centre + egui::vec2(axes[i][0] as f32, -(axes[i][1] as f32)) * LENGTH;
        painter.line_segment([centre, tip], egui::Stroke::new(2.0_f32, colours[i]));
        let label = centre + egui::vec2(axes[i][0] as f32, -(axes[i][1] as f32)) * (LENGTH + 8.0);
        painter.text(
            label,
            egui::Align2::CENTER_CENTER,
            ["x", "y", "z"][i],
            egui::FontId::monospace(11.0),
            colours[i],
        );
    }
}

/// A length in metres, on the unit an engineer would say it in.
fn metres(m: f64) -> String {
    let a = m.abs();
    if a >= 1e4 {
        format!("{m:.2e} m")
    } else if a >= 1.0 {
        format!("{} m", trim(format!("{m:.3}")))
    } else if a >= 1e-3 {
        format!("{} mm", trim(format!("{:.3}", m * 1e3)))
    } else if a >= 1e-6 {
        format!("{} um", trim(format!("{:.3}", m * 1e6)))
    } else {
        // **A molecule's scale bar read `0 um`.** Three decimals of a micron is a nanometre, and
        // the bar under aspirin is a fifth of one, so it rounded to nothing — a scale that says
        // the thing it measures has no size.
        format!("{} nm", trim(format!("{:.3}", m * 1e9)))
    }
}

/// Trailing zeros only count as trailing **after a decimal point**. Stripping them without that
/// check turned 500 into 5 in the report, and captioned a 500 um channel as a 5 um one.
fn trim(s: String) -> String {
    if !s.contains('.') {
        return s;
    }
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

#[allow(clippy::too_many_arguments)]
fn draw_field(
    painter: &egui::Painter,
    project: &impl Fn([f64; 3]) -> (egui::Pos2, f64),
    seen: &impl Fn([f64; 3]) -> bool,
    placed: &editor_core::PlacedBox,
    counts: (usize, usize, usize),
    values: &[f64],
    unit: &str,
    scale: Option<(f64, f64)>,
    pointer: Option<egui::Pos2>,
    probe: &mut Probe,
    // The row a click selects, and the field the readout names: two names once a panel is
    // coloured by another field of it, whose row is the panel's.
    (path, name): (&str, &str),
    lattice: viewer_core::Lattice,
) -> Option<&'static str> {
    let out = editor_core::field_splats(&placed.corners, counts, lattice, values, unit, scale);
    if out.splats.is_empty() {
        return Some(out.note);
    }

    // One splat's screen size: the box's own projected span divided by its grid, so a coarse
    // field draws fat cells and a fine one draws small ones instead of both drawing dots.
    let span_px = {
        let a = project(placed.corners[0]).0;
        let b = project(placed.corners[7]).0;
        (a - b).length()
    };
    let (nx, ny, nz) = counts;
    let radius =
        (span_px / (nx.max(ny).max(nz) as f32) * 0.7 / out.stride.max(1) as f32).clamp(1.0, 40.0);

    // Painter's algorithm, far to near, which is what makes a translucent volume composite in
    // the right order — on the depth the projection returned, not on a stand-in for it.
    let placed_at: Vec<(egui::Pos2, f64)> = out.splats.iter().map(|s| project(s.at)).collect();
    let depths: Vec<f64> = placed_at.iter().map(|(_, d)| *d).collect();
    let stride = out.stride.max(1);
    for i in editor_core::far_to_near(&depths) {
        let s = &out.splats[i];
        // A splat outside the planes the GPU clips at is neither painted nor offered to the
        // probe -- see `Camera::sees`.
        if !seen(s.at) {
            continue;
        }
        let (at, depth) = placed_at[i];
        let c = egui::Color32::from_rgba_unmultiplied(s.rgba[0], s.rgba[1], s.rgba[2], s.rgba[3]);
        painter.circle_filled(at, radius, c);
        // The grid index this splat came from, recovered from its place in the strided walk, so
        // the readout names a cell a reader can find in the CSV rather than a serial number.
        let per_row = nx.div_ceil(stride);
        let per_plane = per_row * ny.div_ceil(stride);
        let (gi, gj, gk) = (
            (i % per_row) * stride,
            (i / per_row % ny.div_ceil(stride)) * stride,
            (i / per_plane) * stride,
        );
        let v = values
            .get(gi + nx * (gj + ny * gk))
            .copied()
            .unwrap_or(f64::NAN);
        probe.offer(pointer, at, radius.max(4.0), depth, path, || {
            format!(
                "{name} [{gi},{gj},{gk}]   {} {unit}",
                editor_core::magnitude(v)
            )
        });
    }
    Some(out.note)
}

/// A value on the run-wide scale, as a colour.
///
/// `editor_core::value_colour`, which is `pantometry::view::ramp` — the same scale the HTML report
/// draws with, built in CIE LCh with lightness linear in the value. What was here was a straight
/// line in sRGB from blue to red, duplicated in the browser shell, covering 16.6 L\* against the
/// library scale's 74: a scale that a greyscale print, a projector and a colour-vision deficiency
/// all reduce to one flat block.
fn shade(value: f64, scale: Option<(f64, f64)>) -> egui::Color32 {
    let [r, g, b] = editor_core::value_colour(value, scale);
    egui::Color32::from_rgb(r, g, b)
}

/// What the verify option the command line calls `--deep` does, on hover over both its boxes.
///
/// **It was a checkbox reading `deep`**, beside `verify` on the toolbar and as `Deep` in the Run
/// menu, with nothing on either to say what was deeper. It is `pantometry_world::verify`'s third
/// run per sweep, and what that run buys is a number: each reading's order of convergence.
const DEEP_VERIFY: &str = "Verify reruns the scene once with the coupling window halved and \
once with the grid refined 2×. With this on, each of those gets a third run — window quartered, \
grid 4× — and the report gives each reading's measured order of convergence: about 1 for a \
first-order error, 2 for a second-order scheme. The added runs are the finest, so the slowest.";

/// The colour of a note that is a caution rather than an error: a partial run, an unread file, a
/// sweep point that refused.
///
/// **It was one amber, `(230, 180, 60)`, on either theme.** On the light panel (grey 248) that is
/// a contrast of 1.8:1, and on the widget grey it is 1.5:1, where WCAG asks 4.5:1 of body
/// text: a note that exists to be noticed was hard to read at all. The editor follows the
/// system's theme, and no one amber reads on both: the light theme gets a dark one, the dark
/// theme keeps the old one, and `a_caution_reads_on_every_ground_of_both_themes` holds each to
/// 4.5:1 on every ground it is drawn on.
pub(crate) fn caution(visuals: &egui::Visuals) -> egui::Color32 {
    if visuals.dark_mode {
        egui::Color32::from_rgb(230, 180, 60)
    } else {
        egui::Color32::from_rgb(140, 80, 0)
    }
}

/// Which eye an outliner row's visibility toggle shows.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Eye {
    /// Drawn: an open eye.
    Open,
    /// Hidden by this row's own toggle: an eye struck through.
    Shut,
    /// Hidden because a row above it is: an eye with no pupil.
    Empty,
}

/// An eye 12 points wide at `at`, as an outline of two arcs, for the outliner's toggle.
///
/// Each lid is `y = ±3.5 (1 − (x/6)²)`, a parabola: an outline that reads as an eye at seven
/// points high, from line segments and nothing the platform's trigonometry decides.
fn paint_eye(painter: &egui::Painter, at: egui::Pos2, eye: Eye, ink: egui::Color32) {
    const HALF: f32 = 6.0;
    const LID: f32 = 3.5;
    const STEPS: usize = 8;
    let mut outline = Vec::with_capacity(2 * STEPS);
    for i in 0..=STEPS {
        let x = -HALF + 2.0 * HALF * i as f32 / STEPS as f32;
        let u = x / HALF;
        outline.push(at + egui::vec2(x, -LID * (1.0 - u * u)));
    }
    for i in 1..STEPS {
        let x = HALF - 2.0 * HALF * i as f32 / STEPS as f32;
        let u = x / HALF;
        outline.push(at + egui::vec2(x, LID * (1.0 - u * u)));
    }
    let stroke = egui::Stroke::new(1.0_f32, ink);
    painter.add(egui::Shape::closed_line(outline, stroke));
    match eye {
        Eye::Open => {
            painter.circle_filled(at, 1.8, ink);
        }
        Eye::Shut => {
            painter.line_segment(
                [at + egui::vec2(-HALF, LID), at + egui::vec2(HALF, -LID)],
                egui::Stroke::new(1.5_f32, ink),
            );
        }
        Eye::Empty => {}
    }
}

/// The file's modified time, or `None` for a path that does not resolve to one.
fn mtime_of(path: &str) -> Option<SystemTime> {
    std::fs::metadata(path).and_then(|m| m.modified()).ok()
}

/// Union of an optional box with another box.
fn union(a: Option<[f64; 6]>, b: [f64; 6]) -> [f64; 6] {
    match a {
        None => b,
        Some(a) => [
            a[0].min(b[0]),
            a[1].min(b[1]),
            a[2].min(b[2]),
            a[3].max(b[3]),
            a[4].max(b[4]),
            a[5].max(b[5]),
        ],
    }
}

/// The scene the editor opens on with no file: the same built-in room `pantometry-world` runs
/// with no arguments, so the two front ends agree about where "hello" is.
fn default_scene() -> String {
    String::from(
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
}
"#,
    )
}

/// Write each held file under `dir` at the name the scene writes, and say what was not written.
///
/// **A file already there is kept, not overwritten**: a project saved into a directory that has
/// its own `structures/1CRN.pdb` is using that one, and replacing somebody's file because a
/// preset once carried one of the same name is not something a save should do quietly. A file
/// identical to the held bytes is not worth a note; a different one is, since the scene will
/// now read it. A failed write is an error, and the caller keeps holding the files.
fn write_held(dir: &std::path::Path, held: &[(&str, &[u8])]) -> Result<Vec<String>, String> {
    let mut notes = Vec::new();
    for (name, bytes) in held {
        let at = dir.join(name);
        match std::fs::read(&at) {
            Ok(there) if there == *bytes => {}
            Ok(_) => notes.push(format!("kept the {name} already there, which differs")),
            Err(_) => {
                if let Some(parent) = at.parent() {
                    std::fs::create_dir_all(parent)
                        .map_err(|e| format!("{} was not written: {e}", at.display()))?;
                }
                std::fs::write(&at, bytes)
                    .map_err(|e| format!("{} was not written: {e}", at.display()))?;
                notes.push(format!("wrote {name} beside it"));
            }
        }
    }
    Ok(notes)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **A file the window is started on goes on the recent list, and one that would not open
    /// does not.** The window started on a named file never wrote the list, so the start screen of
    /// someone who opens scenes from a shell or a file manager was always empty. The list is a
    /// temporary file named here, not `PANTOMETRY_RECENT`, which would change for every test
    /// running beside this one.
    #[test]
    fn a_file_the_window_starts_on_is_remembered() {
        let dir = std::env::temp_dir().join("pantometry-launch-remembers");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a temp dir");
        let list = dir.join("recent.json");
        let scene = dir.join("opened.json");
        std::fs::write(&scene, default_scene()).expect("writable");
        let scene = scene.to_string_lossy().into_owned();

        let app = App::for_window(Some(scene.clone()), Some(&list));
        assert!(app.from_disk, "{scene} did not open: {}", app.status);
        let kept: Vec<String> = crate::start::remembered_in(&list)
            .into_iter()
            .map(|r| r.path)
            .collect();
        assert_eq!(kept, std::slice::from_ref(&scene), "the list on disk");
        assert_eq!(app.recent.len(), 1, "the list File → Open recent shows");

        // A name that does not open is the built-in scene with a message, not a file anyone had
        // open, so it stays off the list and the list is as it was.
        let gone = dir.join("not-there.json").to_string_lossy().into_owned();
        let app = App::for_window(Some(gone.clone()), Some(&list));
        assert!(!app.from_disk);
        let kept: Vec<String> = crate::start::remembered_in(&list)
            .into_iter()
            .map(|r| r.path)
            .collect();
        assert_eq!(kept, [scene], "{gone} was put on the list");
    }

    /// **Balls that touch are drawn touching, in the view a machine with no GPU gets.** In the
    /// cradle two or three balls are always in contact, and seen square on they are all at one
    /// depth, so the nearest two centres are exactly two radii apart on the screen — in whatever
    /// frame, at whatever fit, by no formula of the painter's.
    #[test]
    fn balls_that_touch_are_drawn_touching_in_the_flat_view() {
        fn circles(shape: &egui::Shape, out: &mut Vec<egui::epaint::CircleShape>) {
            match shape {
                egui::Shape::Vec(v) => v.iter().for_each(|s| circles(s, out)),
                egui::Shape::Circle(c) => out.push(*c),
                _ => {}
            }
        }
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/40-two-balls-in-two-balls-out.json");
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        assert!(app.from_disk, "{}", app.status);
        app.run_here().expect("the cradle runs");
        app.shaded = false;
        app.camera.azimuth = 0.0;
        app.camera.elevation = 0.0;
        let ctx = egui::Context::default();
        let input = || egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(1500.0, 950.0),
            )),
            ..Default::default()
        };
        ctx.run_ui(input(), |ui| app.ui(ui))
            .drop_without_applying_deltas();
        let out = ctx.run_ui(input(), |ui| app.ui(ui));
        let mut drawn = Vec::new();
        for s in &out.shapes {
            circles(&s.shape, &mut drawn);
        }
        out.drop_without_applying_deltas();

        // The outliner's bullets and a splitter's grip are circles too, of 2 px and under, and a
        // body that says no size is a dot of 3.5: none of those is a ball at its size.
        drawn.retain(|c| c.radius > 3.6);
        assert_eq!(drawn.len(), 5, "a circle a ball: {drawn:?}");
        drawn.sort_by(|a, b| a.center.x.total_cmp(&b.center.x));
        let nearest = drawn
            .windows(2)
            .map(|w| w[1].center.x - w[0].center.x)
            .fold(f32::INFINITY, f32::min);
        for c in &drawn {
            // Screen positions are `f32`, near a thousand, so each is good to about 1e-4.
            assert!(
                (nearest - 2.0 * c.radius).abs() < 1e-3,
                "centres {nearest} px apart and a radius of {} px",
                c.radius
            );
        }
    }

    /// WCAG 2's contrast ratio between two opaque colours.
    fn contrast(a: egui::Color32, b: egui::Color32) -> f64 {
        fn lum(c: egui::Color32) -> f64 {
            let lin = |v: u8| {
                let s = f64::from(v) / 255.0;
                if s <= 0.04045 {
                    s / 12.92
                } else {
                    ((s + 0.055) / 1.055).powf(2.4)
                }
            };
            0.2126 * lin(c.r()) + 0.7152 * lin(c.g()) + 0.0722 * lin(c.b())
        }
        let (x, y) = (lum(a), lum(b));
        (x.max(y) + 0.05) / (x.min(y) + 0.05)
    }

    /// **The caution colour reads on everything it is drawn on, in both themes.** The panels, the
    /// windows, the text fields and the widget grey the viewport's strip shares — and the old
    /// single amber is measured on the light ones, so the figure in `caution`'s comment is this
    /// test's and not a guess.
    #[test]
    fn a_caution_reads_on_every_ground_of_both_themes() {
        for v in [egui::Visuals::light(), egui::Visuals::dark()] {
            let ink = caution(&v);
            for (name, ground) in [
                ("panel", v.panel_fill),
                ("window", v.window_fill),
                ("text field", v.extreme_bg_color),
                ("widget", v.widgets.inactive.bg_fill),
            ] {
                let c = contrast(ink, ground);
                assert!(
                    c >= 4.5,
                    "dark_mode {}: {ink:?} on the {name} {ground:?} is {c:.2}:1",
                    v.dark_mode
                );
            }
        }
        let old = egui::Color32::from_rgb(230, 180, 60);
        let light = egui::Visuals::light();
        let on_panel = contrast(old, light.panel_fill);
        let on_widget = contrast(old, light.widgets.inactive.bg_fill);
        assert!(
            (on_panel - 1.8).abs() < 0.05 && (on_widget - 1.5).abs() < 0.05,
            "the old amber measured {on_panel:.3} and {on_widget:.3}, not the 1.8 and 1.5 quoted"
        );
    }

    /// **A stream arrives in the editor as the run it is**: its first frame replaces the run on
    /// screen, later frames append across paints, and the settled whole lands on the batch run.
    ///
    /// The stream used to send the whole run so far, so taking the latest payload was the whole
    /// story. It sends one frame at a time now, which gives the editor three new ways to be
    /// wrong: appending a new run to the old one, dropping a frame that arrived in the same
    /// paint as another, and appending the settled whole instead of taking it.
    #[test]
    fn a_streamed_run_arrives_in_the_editor_as_the_run_it_is() {
        let mut app = App::new(None);
        app.run_here().expect("the built-in scene runs");
        let batch = app.run.as_ref().expect("a run").run.frames.clone();
        assert!(
            batch.len() >= 3,
            "the built-in scene has {} frames",
            batch.len()
        );

        let stop = AtomicBool::new(false);
        let mut payloads = Vec::new();
        editor_core::run_streaming(&app.text, &app.files(), &stop, |s| payloads.push(s))
            .expect("the built-in scene streams");
        let (whole, frames) = payloads.split_last().expect("payloads");

        let (tx, rx) = mpsc::channel();
        app.busy = Some(("running", rx));
        app.fresh_run = true;
        let times = |app: &App| -> Vec<f64> {
            app.run
                .as_ref()
                .expect("a run")
                .run
                .frames
                .iter()
                .map(|f| f.t)
                .collect()
        };

        // Two frames in one paint: both kept, and the old run is gone rather than extended.
        for s in &frames[..2] {
            assert!(tx.send(Job::Frames(s.clone())).is_ok());
        }
        app.poll_jobs();
        assert_eq!(
            times(&app),
            [batch[0].t, batch[1].t],
            "a new run did not start clean"
        );

        // The rest, over a second paint: appended to what is there.
        for s in &frames[2..] {
            assert!(tx.send(Job::Frames(s.clone())).is_ok());
        }
        app.poll_jobs();
        let want: Vec<f64> = batch.iter().map(|f| f.t).collect();
        assert_eq!(
            times(&app),
            want,
            "the appended frames are not the run's frames"
        );

        // The whole: taken, not appended, and the batch run exactly.
        assert!(tx.send(Job::Frames(whole.clone())).is_ok());
        app.poll_jobs();
        assert_eq!(
            times(&app),
            want,
            "the settled run was appended rather than taken"
        );
        let editor_core::Streamed::Whole(json) = whole else {
            panic!("the last payload was not the whole run")
        };
        assert_eq!(
            json,
            &editor_core::run(&app.text, &app.files()).expect("the batch run"),
            "the whole run is not the batch run"
        );
    }

    /// **A save writes a preset's files where the scene will look, and keeps one already there.**
    #[test]
    fn a_saved_preset_brings_its_files_and_keeps_what_was_there() {
        let dir = std::env::temp_dir().join(format!("pantometry-held-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a temporary directory");

        let held: &[(&str, &[u8])] = &[("structures/a.pdb", b"held a"), ("b.stl", b"held b")];
        std::fs::write(dir.join("b.stl"), b"somebody's own b").expect("an existing file");

        let notes = write_held(&dir, held).expect("both are handled");
        assert_eq!(
            std::fs::read(dir.join("structures/a.pdb")).expect("written, directory and all"),
            b"held a"
        );
        assert_eq!(
            std::fs::read(dir.join("b.stl")).expect("still there"),
            b"somebody's own b",
            "a file already beside the scene was overwritten"
        );
        assert_eq!(
            notes,
            [
                "wrote structures/a.pdb beside it",
                "kept the b.stl already there, which differs"
            ]
        );
        // Saved again, nothing differs from what it would write and nothing is said about a.
        let again = write_held(&dir, held).expect("a second save");
        assert_eq!(again, ["kept the b.stl already there, which differs"]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// **A pointer is measured against the handle's line, not against its ends.**
    ///
    /// The distinction is the whole function. Measuring to the nearer endpoint would make the
    /// middle of a long handle unreachable, and measuring to the infinite line would let a click
    /// far past the tip take hold of it — a handle that grabs from off-screen is worse than one
    /// that does not grab at all, because the thing it moves is somewhere the pointer is not.
    /// **The title says `ran` for a finished run and for nothing else**, because `take.ps1`
    /// photographs the window the moment it does. A run in progress, a run that stopped or failed
    /// — all of which leave `partial` set — and a screen with no scene must not say it.
    #[test]
    fn the_title_says_ran_only_once_a_run_has_finished() {
        let mut app = App::new(None);
        assert_eq!(app.window_title(), "pantometry editor — scene.json");
        app.run_here().expect("the built-in scene runs");
        assert_eq!(app.window_title(), "pantometry editor — scene.json, ran");
        app.run.as_mut().expect("a run").partial = true;
        assert_eq!(app.window_title(), "pantometry editor — scene.json");
        app.run.as_mut().expect("a run").partial = false;
        // A second run started and not yet streamed: the first is still on screen, finished,
        // and it is not the run the window is about to show.
        app.busy = Some(("running", mpsc::channel().1));
        assert_eq!(app.window_title(), "pantometry editor — scene.json");
        app.busy = None;
        app.start = true;
        assert_eq!(app.window_title(), "pantometry editor");
        app.start = false;
        app.choosing = Some(Default::default());
        assert_eq!(app.window_title(), "pantometry editor");
    }

    #[test]
    fn a_handle_is_grabbed_by_its_length() {
        let a = egui::pos2(100.0, 100.0);
        let b = egui::pos2(200.0, 100.0);

        // Beside the middle: the perpendicular distance, exactly.
        assert!((near_segment(egui::pos2(150.0, 107.0), a, b) - 7.0).abs() < 1e-4);
        // On it: nothing.
        assert!(near_segment(egui::pos2(150.0, 100.0), a, b) < 1e-6);
        // Past the tip: the distance to the tip, not to the line it lies on.
        assert!((near_segment(egui::pos2(260.0, 100.0), a, b) - 60.0).abs() < 1e-4);
        assert!((near_segment(egui::pos2(40.0, 100.0), a, b) - 60.0).abs() < 1e-4);
        // Diagonally past the tip: the hypotenuse, which the infinite-line answer would miss.
        let corner = near_segment(egui::pos2(203.0, 104.0), a, b);
        assert!((corner - 5.0).abs() < 1e-4, "got {corner}");
    }

    /// **A handle seen exactly end-on is a point, and does not divide by zero.**
    ///
    /// It happens whenever an axis points at the camera, which is a rotation away at any moment.
    #[test]
    fn a_handle_with_no_length_is_still_measurable() {
        let p = egui::pos2(50.0, 50.0);
        assert!(near_segment(egui::pos2(53.0, 54.0), p, p) - 5.0 < 1e-4);
        assert!(near_segment(p, p, p) < 1e-6);
    }

    /// The width over height these tests paint at, and the one the fit is told, as the viewport
    /// tells it its own.
    const ASPECT: f64 = 16.0 / 9.0;

    /// Scene 14, run, with the bar selected and "Frame selection" pressed and painted once.
    ///
    /// A 20 mm bar, a 4.4 m room and three planets on orbits spanning 2.7e11 m, in one run: the
    /// scene the editor opened on as three markers, with the bar nowhere to be seen.
    fn scene_14_framed_on(path: &str) -> (App, viewer_core::Framing) {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/14-a-world.json");
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        app.run_here().expect("scene 14 runs");
        let world = app.world().expect("scene 14 has geometry");
        // The first paint, which fits the world as opening a file does.
        let _ = app.settle_framing(world, ASPECT);
        app.selected = Some(path.to_string());
        app.frame_selection();
        let framing = app.settle_framing(world, ASPECT);
        (app, framing)
    }

    /// **The viewport draws a structure and not its other fields over it.**
    ///
    /// Scene 38's strip carries its displacement along each axis and its von Mises stress as
    /// fields of it, on the same cells. Drawn as panels they were five more solids in one place,
    /// and the stress — uniform along a strip pulled at its ends — would be the one colour on
    /// screen. The viewport with them in the run has to be the viewport without them.
    #[test]
    fn a_structures_other_fields_are_not_drawn_over_it() {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/38-a-rubber-strip-pulled-far.json");
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        app.run_here().expect("scene 38 runs");
        let world = app.world().expect("scene 38 has geometry");
        let framing = app.settle_framing(world, ASPECT);
        let view = app.run.as_ref().expect("a run");
        assert!(
            view.run.fields_of("strip").len() >= 4,
            "the strip has no fields: {:?}",
            view.run.panels()
        );
        let picture = |app: &App| {
            let ([solid, lines, _], _, _) = app.batches(&framing);
            assert!(!solid.indices.is_empty(), "the strip draws a solid");
            (
                solid.positions,
                solid.colours,
                solid.indices,
                lines.positions,
                lines.colours,
            )
        };
        let with = picture(&app);
        for frame in &mut app.run.as_mut().expect("a run").run.frames {
            frame.panels.retain(|p| p.of().is_none());
        }
        assert!(
            with == picture(&app),
            "the other fields changed the viewport"
        );
    }

    /// **Colour by puts another field of a structure in its place, and a click still finds it.**
    ///
    /// Scene 38's strip, coloured from the inspector by its von Mises stress. The viewport has to
    /// draw the stress's own shell — its cells, on its run-wide scale — where the strip's was;
    /// the readout has to name the stress and select the strip's row, which is the only row
    /// there is; the isosurface has to span pascals; and the mesh cache has to know, or the
    /// shaded pass keeps the picture it had.
    #[test]
    fn colour_by_draws_another_field_in_the_panels_place() {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/38-a-rubber-strip-pulled-far.json");
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        app.run_here().expect("scene 38 runs");
        let world = app.world().expect("scene 38 has geometry");
        let framing = app.settle_framing(world, ASPECT);
        let stress = "strip - von Mises";
        {
            let view = app.run.as_mut().expect("a run");
            // The last frame, where the strip has been pulled and carries a stress.
            view.frame = view.run.frames.len() - 1;
        }
        let own = app.batches(&framing);
        let own_key = app.geometry_key(&framing);
        let own_iso = app.iso_range();
        let own_frame = app.frame_range();

        assert!(
            !app.colour("strip", "no such field"),
            "a name that is no field"
        );
        assert!(app.colour_by.is_empty(), "and it changed nothing");
        assert!(
            app.colour("strip", stress),
            "the strip's stress is a field of it"
        );
        assert_ne!(
            app.geometry_key(&framing),
            own_key,
            "the mesh cache cannot tell the stress from the displacement"
        );

        let ([solid, ..], probes, _) = app.batches(&framing);
        let view = app.run.as_ref().expect("a run");
        let frame = &view.run.frames[view.frame];
        let rider = frame
            .panels
            .iter()
            .find(|p| p.name() == stress)
            .expect("the stress is in the frame");
        let viewer_core::Panel::Field {
            nx,
            ny,
            nz,
            lattice,
            values,
            unit,
            ..
        } = rider
        else {
            panic!("the stress is a field");
        };
        let shell = editor_core::field_shell(
            &rider.placed_corners().expect("the stress has its box"),
            (*nx, *ny, *nz),
            *lattice,
            values,
            unit,
            view.run.scale_of(stress),
            None,
        );
        // `Batch::push` stores a colour's three floats as they are.
        let want: Vec<f32> = shell.colours.iter().flatten().copied().collect();
        assert!(!want.is_empty(), "the stress has a surface");
        assert!(
            solid
                .colours
                .windows(want.len())
                .any(|w| w == want.as_slice()),
            "the stress's own shell is not what the viewport drew"
        );
        assert!(
            solid.colours != own.0[0].colours,
            "colouring by the stress left the colours as they were"
        );

        let strips: Vec<&Probed> = probes.iter().filter(|p| p.path == "/run/strip").collect();
        assert!(!strips.is_empty(), "nothing on screen selects the strip");
        assert!(
            probes.iter().all(|p| !p.path.contains(" - ")),
            "a readout selects a row the outliner does not have: {:?}",
            probes.iter().map(|p| &p.path).collect::<Vec<_>>()
        );
        assert!(
            strips
                .iter()
                .all(|p| p.label.starts_with(&format!("{stress} [")) && p.label.ends_with(" Pa")),
            "the readout names something other than the stress: {}",
            strips[0].label
        );

        // The strip is pulled evenly and its stress is one value, 1804289 Pa in both frames,
        // which has no range: `iso_range` then spans `0..1`, its rule for a field with none.
        // The displacement's range is what it spanned before, and is the thing to tell apart.
        let want = match view.run.scale_of(stress) {
            Some((lo, hi)) if hi > lo => (lo, hi),
            _ => (0.0, 1.0),
        };
        assert_ne!(want, own_iso, "the stress's range is the displacement's");
        assert_eq!(
            app.iso_range(),
            want,
            "the isosurface spans the displacement"
        );
        // And what this frame reaches, which places the slider's default and its note: the
        // stress's own values here, where the displacement's were.
        let lo = values.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(lo <= hi, "the stress has no finite value in this frame");
        assert_ne!(
            Some((lo, hi)),
            own_frame,
            "the stress reaches what the displacement does"
        );
        assert_eq!(
            app.frame_range(),
            Some((lo, hi)),
            "this frame's reach is the displacement's"
        );

        // And back: its own is the picture it had.
        assert!(app.colour("strip", "strip"));
        let back = app.batches(&framing);
        assert!(
            back.0[0].colours == own.0[0].colours && back.0[0].positions == own.0[0].positions,
            "colouring by its own field is not the picture it opened on"
        );
        assert_eq!(app.geometry_key(&framing), own_key);
    }

    /// Every file under `dir`, relative to it with `/`, with its bytes, sorted by name.
    fn files_under(dir: &std::path::Path) -> Vec<(String, Vec<u8>)> {
        let mut out = Vec::new();
        let mut todo = vec![dir.to_path_buf()];
        while let Some(d) = todo.pop() {
            for e in std::fs::read_dir(&d).expect("the directory was written") {
                let p = e.expect("an entry").path();
                if p.is_dir() {
                    todo.push(p);
                } else {
                    let rel = p
                        .strip_prefix(dir)
                        .expect("under dir")
                        .to_string_lossy()
                        .replace('\\', "/");
                    out.push((rel, std::fs::read(&p).expect("readable")));
                }
            }
        }
        out.sort();
        out
    }

    /// A fresh, empty directory for one export.
    fn fresh(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir()
            .join("pantometry-export-test")
            .join(std::process::id().to_string())
            .join(name);
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a scratch directory");
        dir
    }

    /// **File → Export… writes the file `pantometry run` writes, byte for byte**, every kind.
    ///
    /// The editor exports frames its streaming run kept and the command line writes frames
    /// `World::run` returned, so this is also the claim that the two paths are one run at full
    /// precision: a `.vtm`'s arrays are the doubles themselves, where the JSON the two-paths test
    /// compares keeps seven figures. One executable makes both, so the platform's `exp` cannot
    /// tell them apart the way it does two binaries.
    ///
    /// **The designed part is only in the drawing**, which each door builds for itself from the
    /// scene, so a scene with an STL is here: scene 29's bracket, cut to two frames over the same
    /// step and beside a copy of its part. Scene 22 was here first, chosen for having `parts` —
    /// which there are a volume-fraction mixture, no geometry at all, and an editor that drew no
    /// designed part at all exported identical bytes for it.
    #[test]
    fn an_exported_run_is_the_file_the_command_line_writes() {
        let scenes =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../pantometry-world/scenes");
        let every: Vec<&str> = crate::export::KINDS.iter().map(|(e, _)| *e).collect();
        let drawn = ["html", "gltf", "usda"];

        let bracket = fresh("bracket-scene");
        std::fs::create_dir_all(bracket.join("parts")).expect("a parts directory");
        std::fs::copy(
            scenes.join("parts/l-bracket.stl"),
            bracket.join("parts/l-bracket.stl"),
        )
        .expect("the bracket's part is shipped");
        let mut short: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(scenes.join("29-a-designed-bracket-becomes-cells.json"))
                .expect("scene 29 is shipped"),
        )
        .expect("scene 29 parses");
        let (seconds, frames) = (short["duration_s"].as_f64(), short["frames"].as_f64());
        let per_frame = seconds
            .zip(frames)
            .map(|(s, f)| s / f)
            .expect("29 is timed");
        short["duration_s"] = (2.0 * per_frame).into();
        short["frames"] = 2.into();
        let short_path = bracket.join("short.json");
        std::fs::write(&short_path, short.to_string()).expect("the short scene is written");

        // Refused, and named: scene 10's field is one-dimensional and a glTF of it would open
        // empty. The command line exits on a refusal, so it is not asked for these; what is held
        // is that the editor refuses exactly them, with the sentence the command line prints.
        for (name, scene, kinds, refused) in [
            (
                "07",
                scenes.join("07-bouncing-ball.json"),
                &every[..],
                &[][..],
            ),
            (
                "10",
                scenes.join("10-lamp-on-a-mirror.json"),
                &every[..],
                &["gltf"][..],
            ),
            ("29, short", short_path, &drawn[..], &[][..]),
        ] {
            let scene = scene.to_string_lossy().into_owned();
            let mut app = App::new(Some(scene.clone()));
            app.run_here().expect("the scene runs");
            let mut said_no = Vec::new();
            for ext in kinds {
                let ours = fresh(&format!("{name}-{ext}-editor"));
                let theirs = fresh(&format!("{name}-{ext}-cli"));
                let file = format!("out.{ext}");
                app.export_to(&ours.join(&file).to_string_lossy());
                if app.status.starts_with("not exported: nothing") {
                    assert!(
                        files_under(&ours).is_empty(),
                        "{name} .{ext}: refused and wrote"
                    );
                    said_no.push(*ext);
                    continue;
                }
                assert!(
                    app.status.starts_with("wrote "),
                    "{name} .{ext}: {}",
                    app.status
                );
                let code = crate::cli::run(&[
                    scene.clone(),
                    theirs.join(&file).to_string_lossy().into_owned(),
                ]);
                assert_eq!(code, 0, "{name} .{ext}: the command line refused");
                let (a, b) = (files_under(&ours), files_under(&theirs));
                assert!(!a.is_empty(), "{name} .{ext}: nothing was exported");
                assert_eq!(
                    a.iter().map(|(n, _)| n).collect::<Vec<_>>(),
                    b.iter().map(|(n, _)| n).collect::<Vec<_>>(),
                    "{name} .{ext}: the files"
                );
                for ((n, x), (_, y)) in a.iter().zip(&b) {
                    assert!(
                        x == y,
                        "{name} .{ext}: {n} differs ({} against {} bytes)",
                        x.len(),
                        y.len()
                    );
                }
                if name.starts_with("29") {
                    assert!(
                        a.iter()
                            .any(|(_, x)| String::from_utf8_lossy(x).contains("bracket/parts[0]")),
                        "{name} .{ext}: the designed part is not in it"
                    );
                }
            }
            assert_eq!(said_no, refused, "{name}: the kinds refused");
        }
    }

    /// **Nothing is exported without a finished run, and the reason is on screen.** A prefix of a
    /// stopped run written out would be a file of something that did not happen, and an
    /// extension nothing writes is refused with the ones that are, as the command line does.
    #[test]
    fn export_is_refused_without_a_finished_run() {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/07-bouncing-ball.json")
            .to_string_lossy()
            .into_owned();
        let dir = fresh("refused");
        let out = dir.join("out.json").to_string_lossy().into_owned();

        let mut app = App::new(Some(scene));
        assert!(app.cannot_export().is_some(), "nothing has run");
        app.export_to(&out);
        assert!(
            app.status.starts_with("not exported: nothing has run yet"),
            "{}",
            app.status
        );

        app.run_here().expect("scene 07 runs");
        assert!(
            app.cannot_export().is_none(),
            "a finished run is exportable"
        );

        // A run that stopped: the frames on screen are a prefix and nothing is kept.
        app.kept = None;
        app.run.as_mut().expect("a run").partial = true;
        app.export_to(&out);
        assert!(
            app.status
                .starts_with("not exported: what is on screen is a prefix"),
            "{}",
            app.status
        );

        app.run_here().expect("scene 07 runs again");
        app.export_to(&dir.join("out.stl").to_string_lossy());
        assert!(
            app.status
                .starts_with("not exported: don't know how to write \"stl\""),
            "{}",
            app.status
        );
        assert!(
            files_under(&dir).is_empty(),
            "a refusal wrote {:?}",
            files_under(&dir).iter().map(|(n, _)| n).collect::<Vec<_>>()
        );
    }

    /// The GPU's view of a framing-local vertex: `Camera::matrix` applied in `f32`, as the
    /// shader does, then divided through by `w`. Returns the normalised device position and
    /// whether the clip test keeps it.
    fn on_the_gpu(camera: &viewer_core::Camera, local: [f32; 3]) -> ([f32; 2], bool) {
        let m = camera.matrix(ASPECT);
        let v = [local[0], local[1], local[2], 1.0f32];
        let mut clip = [0.0f32; 4];
        for (row, out) in clip.iter_mut().enumerate() {
            *out = (0..4).map(|col| m[4 * col + row] * v[col]).sum();
        }
        let w = clip[3];
        let kept = w > 0.0 && (0..3).all(|a| clip[a].abs() <= w);
        ([clip[0] / w, clip[1] / w], kept)
    }

    /// **Framed on the bar, the bar fills the viewport.** Measured through `Camera::project`,
    /// which is what the labels, the handles, the probe and the flat painter use.
    ///
    /// Two claims. The exact one: `Camera::fit` is linear in the focal length, so the end that
    /// projects furthest out lands at **0.85** of the half-frame, which is the `fill` asked for,
    /// to rounding. The other is the stated fraction: the bar spans at least **0.7** of the
    /// viewport along its longer screen axis. Measured at 0.760 — the far end, seen in
    /// perspective from the default camera, lands at 0.67 rather than 0.85 — so 0.7 is the floor
    /// of "fills most of it" and not a tolerance on a number.
    ///
    /// Fitting within the world's framing, which is what this used to do, put the bar's two ends
    /// `2.4e-13` of the viewport apart, and both at `(0.258, 0.850)` — on the edge of the frame,
    /// not in the middle of it. The fit measured the box from the framing's centre, 2.0e10 m
    /// away, so it moved a point to the edge, and a focal length cannot spread a point.
    #[test]
    fn framing_the_bar_fills_the_viewport_with_it() {
        let (app, framing) = scene_14_framed_on("/run/bar");
        let a = app.camera.project([0.0, 0.0, 0.0], &framing, ASPECT);
        let b = app.camera.project([0.02, 0.0, 0.0], &framing, ASPECT);
        let fraction = ((b.x - a.x).abs() / 2.0).max((b.y - a.y).abs() / 2.0);
        let outer = a.x.abs().max(a.y.abs()).max(b.x.abs()).max(b.y.abs());
        println!(
            "  the bar spans {fraction:.4} of the viewport: ends at ({:.4}, {:.4}) and ({:.4}, {:.4})",
            a.x, a.y, b.x, b.y
        );
        assert!(
            (outer - 0.85).abs() < 1e-12,
            "the bar's outer end is at {outer} of the half-frame, and the fit asked for 0.85"
        );
        assert!(
            fraction >= 0.7,
            "framed on the bar, its two ends span {fraction:.3e} of the viewport, not 0.7"
        );
        assert!(
            app.camera.sees(&a) && app.camera.sees(&b),
            "the bar's ends are outside the clip planes"
        );
    }

    /// **The bar's ends are two vertices after the narrowing to `f32` the GPU path does.**
    ///
    /// Read from what `batches` uploads — the bar's placed box in the line batch — and put
    /// through the camera's matrix in `f32`, as the shader does. Under the world's framing both
    /// ends of a 20 mm bar sit `7.5e-14` of a span from each other, which is below one `f32` step
    /// at a coordinate of `0.07`: the upload held one number twice, and the two ends were the
    /// same point at any focal length.
    #[test]
    fn the_bars_two_ends_survive_the_narrowing_to_f32() {
        let (app, framing) = scene_14_framed_on("/run/bar");
        let at = app
            .checked
            .boxes
            .iter()
            .position(|b| b.name == "bar")
            .expect("scene 14 places a bar");
        // Every box is drawn here and each pushes its eight corners in order.
        assert!(app.checked.boxes.iter().all(|b| app.draws(&b.name)));
        let ([_, lines, _], _, _) = app.batches(&framing);
        let corner = |k: usize| {
            let i = 3 * (8 * at + k);
            [
                lines.positions[i],
                lines.positions[i + 1],
                lines.positions[i + 2],
            ]
        };
        // Corner 0 is the low one and bit 0 steps along x, which is the bar's length.
        let (lo, hi) = (corner(0), corner(1));
        assert_ne!(lo, hi, "the bar's two ends were uploaded as one f32 vertex");
        let ((p, kept_p), (q, kept_q)) = (on_the_gpu(&app.camera, lo), on_the_gpu(&app.camera, hi));
        let apart = ((q[0] - p[0]).abs() / 2.0).max((q[1] - p[1]).abs() / 2.0);
        println!("  on the GPU the bar's ends are {apart:.4} of the viewport apart");
        assert!(kept_p && kept_q, "the bar's ends are clipped: {p:?} {q:?}");
        // The same 0.7 as the test above, because it is the same picture through the other path:
        // `one_camera_two_paths` holds the matrix and `project` to 2.4e-7 of each other.
        assert!(
            apart >= 0.7,
            "after the f32 matrix the bar's ends are {apart:.3e} of the viewport apart"
        );
    }

    /// **What is far from the selection goes off-screen**, on both paths.
    ///
    /// The three planets are 6e10 to 1.5e11 m from a bar 20 mm long. The GPU clips them — every
    /// one fails the matrix's clip test — and the CPU painters, which can only clamp, are told
    /// not to draw them by `Camera::sees`. The second half is the one that needed code: one of
    /// the three is behind the eye, `project` clamps its depth to the near plane and puts it at
    /// about `(-2.8e14, -8.8e14)`, and the flat painter drew from there.
    #[test]
    fn framed_on_the_bar_the_planets_are_not_drawn() {
        let (app, framing) = scene_14_framed_on("/run/bar");
        let view = app.run.as_ref().expect("a run");
        let frame = &view.run.frames[view.frame];
        let sky = frame
            .panels
            .iter()
            .find(|p| p.name() == "sky")
            .expect("scene 14 has a sky");
        let bodies = sky.placed_positions();
        // Body 0 is the sun, at the origin, which is the bar's own end; the rest are planets.
        let planets: Vec<[f64; 3]> = bodies
            .iter()
            .copied()
            .filter(|p| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt() > 1e9)
            .collect();
        assert_eq!(planets.len(), 3, "scene 14 has three planets: {bodies:?}");
        for p in &planets {
            let (_, kept) = on_the_gpu(&app.camera, framing.local(*p));
            let q = app.camera.project(*p, &framing, ASPECT);
            println!(
                "  planet at {p:?}: depth {:.3e}, on screen at ({:.3}, {:.3})",
                q.depth, q.x, q.y
            );
            assert!(
                !kept,
                "the GPU would draw a planet framed on the bar: {p:?}"
            );
            assert!(
                !app.camera.sees(&q),
                "the CPU painters would draw a planet framed on the bar: {p:?} at ({}, {})",
                q.x,
                q.y
            );
        }
    }

    /// **Fit view returns to the whole world**, framing and focal length both.
    ///
    /// The framing the hold carries after Fit view is the world's, and the camera is the one a
    /// fresh file opens on — so every body, the three planets included, is back inside the
    /// viewport.
    #[test]
    fn fit_view_returns_from_the_selection_to_the_world() {
        let (mut app, framed) = scene_14_framed_on("/run/bar");
        let world = app.world().expect("geometry");
        assert_ne!(
            framed,
            viewer_core::Framing::of(world),
            "the bar was not framed"
        );
        // What the Fit view button and the strip's `fit view` do.
        app.needs_fit = true;
        let framing = app.settle_framing(world, ASPECT);
        assert_eq!(framing, viewer_core::Framing::of(world));
        let mut fresh = viewer_core::Camera::default();
        fresh.fit(world, &framing, ASPECT, 0.85);
        assert_eq!(
            app.camera.scale, fresh.scale,
            "the focal length is not the world's"
        );

        let view = app.run.as_ref().expect("a run");
        let sky = view.run.frames[view.frame]
            .panels
            .iter()
            .find(|p| p.name() == "sky")
            .expect("a sky");
        for p in sky.placed_positions() {
            let q = app.camera.project(p, &framing, ASPECT);
            assert!(
                app.camera.sees(&q) && q.x.abs() <= 1.0 && q.y.abs() <= 1.0,
                "after Fit view a body is off-screen: {p:?} at ({}, {})",
                q.x,
                q.y
            );
        }
    }

    /// **The shaded meshes are rebuilt when the framing changes**, because they are built in it.
    ///
    /// Every vertex `batches` uploads is framing-local, and the cache key held the text, the
    /// selection, the frame and the level — so a framing that moved with nothing else kept the
    /// old meshes under a camera fitted to the new one. That already happened before this
    /// change: drag a domain, then press Fit view.
    #[test]
    fn the_geometry_cache_follows_the_framing() {
        let (app, framed) = scene_14_framed_on("/run/bar");
        let world = viewer_core::Framing::of(app.world().expect("geometry"));
        assert_ne!(
            app.geometry_key(&framed),
            app.geometry_key(&world),
            "two framings, one cache key: the meshes built in one are drawn in the other"
        );
    }

    /// **An entry that cannot be pointed at says why.** Scene 25's cooled face aims at the module;
    /// with the module hidden there is nothing to aim at, and the reason is a sentence rather than
    /// a click that does nothing — or, with a run on screen, one that takes the entry's selection
    /// away. A domain row aims at nothing and has nothing to say.
    #[test]
    fn an_entry_that_cannot_be_pointed_at_says_why() {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/25-what-140-kelvin-does-to-the-solder.json");
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        app.selected = Some("/domains/module/cooling/0".to_string());
        assert!(app.aim().is_some(), "the cooled face aims at nothing");
        assert_eq!(app.unaimed(), None);
        app.hidden.insert("/domains/module".to_string());
        assert!(app.aim().is_none(), "a hidden domain was aimed at");
        let why = app.unaimed().expect("a hidden domain says nothing");
        assert!(why.contains("module is hidden"), "{why}");
        app.selected = Some("/domains/module".to_string());
        assert_eq!(app.unaimed(), None);
    }

    /// **A sweep in the background arrives point by point, and ends.** The window's own path: the
    /// job runs each value on a thread, `poll_jobs` drains each point into the table as it lands,
    /// and the end frees the editor and says what ran. Two widths of scene 28, in order.
    #[test]
    fn a_sweep_in_the_background_fills_its_table_and_ends() {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/28-an-eigenstate-that-does-not-move.json");
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        let (p, values) = editor_core::sweep::asked(&app.text, "particle.width_nm=5,10")
            .expect("the width sweeps");
        app.start_sweep(p, values);
        assert!(
            app.busy.is_some(),
            "the sweep did not start: {}",
            app.status
        );
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(120);
        while app.busy.is_some() {
            app.poll_jobs();
            assert!(
                std::time::Instant::now() < deadline,
                "the sweep had not ended after 120 s: {}",
                app.status
            );
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        let ran: Vec<f64> = app.sweeping.points.iter().map(|p| p.value).collect();
        assert_eq!(ran, [5.0, 10.0]);
        // **Each point is its own width's run**, not only its own label: the value a point carries
        // is the one asked for, copied, and a job that swept the wrong number would still carry it.
        // The energy is the third level's discrete eigenvalue at that width.
        const HBAR: f64 = 1.054_571_817e-34;
        const ELECTRON_KG: f64 = 9.109_383_701_5e-31;
        let s = (3.0 * std::f64::consts::PI / 402.0).sin();
        for p in &app.sweeping.points {
            let dx = p.value * 1e-9 / 201.0;
            let want = 2.0 * HBAR * HBAR / (ELECTRON_KG * dx * dx) * s * s;
            let got = p
                .readings
                .iter()
                .find(|r| r.label == "<E>")
                .unwrap_or_else(|| panic!("{} nm: {:?}", p.value, p.error))
                .value;
            assert!(
                (got / want - 1.0).abs() < 1e-9,
                "{} nm: {got:e} against {want:e}",
                p.value
            );
        }
        assert_eq!(app.status, "swept 2 value(s)");
        assert_eq!(app.sweeping.ended.as_deref(), Some("swept 2 value(s)"));

        // **A second sweep is its own table**, not the first's with more rows under it.
        let (p, values) =
            editor_core::sweep::asked(&app.text, "particle.width_nm=20").expect("one width");
        app.start_sweep(p, values);
        drain(&mut app);
        let ran: Vec<f64> = app.sweeping.points.iter().map(|p| p.value).collect();
        assert_eq!(ran, [20.0], "the first sweep's rows stayed");
        assert_eq!(app.status, "swept 1 value(s)");
    }

    /// **The window's run is what Export holds — once it finishes, and not before or after a
    /// stop.** `run_here` is the dump's path; this is the button's, through the thread and the
    /// channel. Pressing run drops the last run's frames at once, since the screen is about to
    /// stop showing them; a finished run exports the bytes `run_here`'s does; a stopped one holds
    /// nothing and says it is a prefix.
    #[test]
    fn the_window_run_is_what_is_exported() {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/10-lamp-on-a-mirror.json");
        let dir = fresh("window");
        let at = |f: &str| dir.join(f).to_string_lossy().into_owned();
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        app.run_here().expect("scene 10 runs");
        app.export_to(&at("here.json"));
        assert!(app.status.starts_with("wrote "), "{}", app.status);

        app.start_run();
        assert_eq!(
            app.cannot_export(),
            Some("the run is still going; export it when it finishes"),
            "the last run was still exportable under a new one"
        );
        drain(&mut app);
        assert!(app.cannot_export().is_none(), "{}", app.status);
        app.export_to(&at("window.json"));
        assert!(app.status.starts_with("wrote "), "{}", app.status);
        assert!(
            std::fs::read(at("here.json")).expect("written")
                == std::fs::read(at("window.json")).expect("written"),
            "the window's run exported other bytes than the dump's"
        );

        app.start_run();
        app.stop.store(true, std::sync::atomic::Ordering::Relaxed);
        drain(&mut app);
        assert!(
            app.status.starts_with("stopped"),
            "the run was not stopped: {}",
            app.status
        );
        app.export_to(&at("stopped.json"));
        assert!(
            app.status
                .starts_with("not exported: what is on screen is a prefix"),
            "{}",
            app.status
        );
        assert!(!dir.join("stopped.json").exists(), "a prefix was written");
    }

    /// Poll a job to its end, as `logic` does on a window's clock.
    fn drain(app: &mut App) {
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(120);
        while app.busy.is_some() {
            app.poll_jobs();
            assert!(
                std::time::Instant::now() < deadline,
                "the job had not ended after 120 s: {}",
                app.status
            );
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
    }

    /// **Stop reaches a sweep, between two runs, and says what ran.** Raised the moment the sweep
    /// starts, over forty values of scene 15: the job's stop is the editor's, so it ends after at
    /// most the one value already running, and the status says it stopped rather than finished. A
    /// flag the job did not share would let all forty run.
    #[test]
    fn stop_ends_a_sweep_between_runs() {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/15-a-hot-spot-in-a-block.json");
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        let p = editor_core::sweep::parameters(&app.text)
            .into_iter()
            .find(|p| p.pointer.starts_with("/domains/") && !p.integral)
            .expect("a number of the block's");
        let values: Vec<f64> = (0..40).map(|i| p.now + i as f64).collect();
        app.start_sweep(p, values);
        app.stop.store(true, Ordering::Relaxed);
        drain(&mut app);
        let ran = app.sweeping.points.len();
        assert!(ran < 40, "all forty ran: the stop never reached the job");
        assert!(
            app.status
                .starts_with(&format!("stopped after {ran} of 40")),
            "{}",
            app.status
        );
        // And the window keeps saying so after the status bar has moved on.
        assert_eq!(app.sweeping.ended.as_deref(), Some(app.status.as_str()));
    }

    /// **The reading a sweep's table opens on is worked out as its points arrive.** It was worked
    /// out on the first frame drawn with a point in, when one point could not have moved, and kept:
    /// every sweep opened on its first reading — scene 28's norm, a flat line at one. Drawn after the
    /// first point and again at the end, nothing is kept that nobody chose, and the end opens on the
    /// position, the first reading that moves.
    #[test]
    fn a_sweeps_reading_is_chosen_as_its_points_arrive() {
        let scene = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../pantometry-world/scenes/28-an-eigenstate-that-does-not-move.json");
        let mut app = App::new(Some(scene.to_string_lossy().into_owned()));
        app.sweeping.open = true;
        let (p, values) = editor_core::sweep::asked(&app.text, "particle.width_nm=5,10,20")
            .expect("the width sweeps");
        app.start_sweep(p, values);
        let ctx = egui::Context::default();
        let frame = |app: &mut App| {
            ctx.run_ui(egui::RawInput::default(), |ui| app.ui(ui))
                .drop_without_applying_deltas();
        };
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(120);
        while app.sweeping.points.is_empty() {
            app.poll_jobs();
            assert!(std::time::Instant::now() < deadline, "no point arrived");
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
        frame(&mut app);
        drain(&mut app);
        frame(&mut app);
        assert_eq!(
            app.sweeping.column, None,
            "a reading was kept that nobody chose"
        );
        let cols = editor_core::sweep::columns(&app.sweeping.points);
        let opens =
            editor_core::sweep::moving(&app.sweeping.points, &cols).map(|k| cols[k].label.clone());
        assert_eq!(opens.as_deref(), Some("<x>"));
    }

    /// A shipped scene run for one frame, and the window it is seen in painted twice: as it is, and
    /// with the shaded pass left out. With them, the surfaces as the labels' own projection places
    /// them, and the viewport.
    struct Seen {
        size: [usize; 2],
        with: Vec<[u8; 3]>,
        without: Vec<[u8; 3]>,
        cover: Vec<[egui::Pos2; 3]>,
        view: egui::Rect,
    }

    fn seen(screen: &crate::offscreen::Offscreen, scene: &str, seconds: f64) -> Seen {
        seen_with(screen, scene, seconds, true)
    }

    /// As above, with the dots in small balls or without them.
    fn seen_with(
        screen: &crate::offscreen::Offscreen,
        scene: &str,
        seconds: f64,
        dots: bool,
    ) -> Seen {
        let path = format!(
            "{}/../pantometry-world/scenes/{scene}",
            env!("CARGO_MANIFEST_DIR")
        );
        let text = std::fs::read_to_string(&path).expect("a shipped scene");
        let mut app = App::new(Some(path));
        // What is drawn is where the surfaces are, which a shorter run does not move for a block.
        let mut scene: serde_json::Value = serde_json::from_str(&text).expect("a scene");
        scene["duration_s"] = seconds.into();
        scene["frames"] = 1.into();
        app.text = scene.to_string();
        app.run_here().expect("the scene runs");
        app.dumping = true;
        let [w, h] = screen.size();
        let input = || egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(w as f32, h as f32),
            )),
            ..Default::default()
        };
        let ctx = egui::Context::default();
        let mut atlas = Atlas::default();
        atlas.keep(ctx.run_ui(input(), |ui| app.ui(ui)));
        let egui::FullOutput {
            shapes,
            textures_delta,
            ..
        } = ctx.run_ui(input(), |ui| app.ui(ui));
        atlas.0.append(textures_delta);
        // The surfaces alone: a wire is a pixel wide and has no inside to hold.
        app.gpu.lock().expect("the pass").pending_lines = None;
        if !dots {
            app.gpu.lock().expect("the pass").pending_dots = None;
        }
        let bare: Vec<_> = shapes
            .iter()
            .filter(|s| !matches!(s.shape, egui::Shape::Callback(_)))
            .cloned()
            .collect();
        assert_eq!(shapes.len(), bare.len() + 1, "one callback in the frame");
        let mut again = Atlas(atlas.0.clone());
        let Ok(without) = app.painted(&ctx, bare, &mut again.0, screen) else {
            panic!("the frame without the pass does not paint");
        };
        let Ok(with) = app.painted(&ctx, shapes, &mut atlas.0, screen) else {
            panic!("the frame does not paint");
        };
        Seen {
            size: [w as usize, h as usize],
            with,
            without,
            cover: app.cover.clone(),
            view: app.view_rect.expect("a viewport"),
        }
    }

    /// **The surfaces are where the labels say they are, to the pixel, and the frame around them is
    /// left as it was.**
    ///
    /// The labels, the picking and the handles project on the CPU in `f64`; the picture is a matrix
    /// on the GPU in `f32`, then a viewport rect turned upside down for OpenGL. Nothing compared
    /// the two on a screen. The pass is also run in the middle of egui's painting, so state it does
    /// not put back spoils what egui paints next.
    fn surfaces_are_where_they_are_said_to_be(s: &Seen, least: usize) {
        let [w, h] = s.size;
        // Inside a triangle by the sign of three areas, at a pixel's centre.
        let mut covered = vec![false; w * h];
        for t in &s.cover {
            let side = |a: egui::Pos2, b: egui::Pos2, x: f32, y: f32| {
                (b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x)
            };
            let r = egui::Rect::from_points(t);
            let clamp = |v: f32, most: usize| (v.max(0.0) as usize).min(most);
            for y in clamp(r.top(), h)..clamp(r.bottom() + 1.0, h) {
                for x in clamp(r.left(), w)..clamp(r.right() + 1.0, w) {
                    let (px, py) = (x as f32 + 0.5, y as f32 + 0.5);
                    let of = [
                        side(t[0], t[1], px, py),
                        side(t[1], t[2], px, py),
                        side(t[2], t[0], px, py),
                    ];
                    if of.iter().all(|v| *v >= 0.0) || of.iter().all(|v| *v <= 0.0) {
                        covered[y * w + x] = true;
                    }
                }
            }
        }
        // The viewport with nothing in it, which is the colour most of it is without the pass.
        let mut colours = std::collections::BTreeMap::new();
        let inside =
            |x: usize, y: usize| s.view.contains(egui::pos2(x as f32 + 0.5, y as f32 + 0.5));
        for y in 0..h {
            for x in 0..w {
                if inside(x, y) {
                    *colours.entry(s.without[y * w + x]).or_insert(0usize) += 1;
                }
            }
        }
        let empty = *colours
            .iter()
            .max_by_key(|(_, n)| **n)
            .expect("a viewport")
            .0;

        let near = |x: usize, y: usize| {
            (y.saturating_sub(1)..(y + 2).min(h))
                .flat_map(move |j| (x.saturating_sub(1)..(x + 2).min(w)).map(move |i| (i, j)))
        };
        let (mut solid, mut astray, mut missing, mut spoiled) = (0, 0, 0, 0);
        for y in 0..h {
            for x in 0..w {
                let i = y * w + x;
                let drawn = s.with[i] != s.without[i];
                if !inside(x, y) {
                    spoiled += usize::from(drawn);
                    continue;
                }
                // A pixel each way is the edge: a sample inside a pixel whose centre is not.
                if drawn && !near(x, y).any(|(i, j)| covered[j * w + i]) {
                    astray += 1;
                }
                // Where a label or the colour bar is over the model there is nothing to see.
                if s.without[i] == empty && near(x, y).all(|(i, j)| covered[j * w + i]) {
                    solid += 1;
                    missing += usize::from(!drawn);
                }
            }
        }
        assert!(solid > least, "only {solid} pixels are inside a surface");
        assert_eq!(
            missing, 0,
            "of {solid} pixels inside a surface, nothing is drawn there"
        );
        assert_eq!(astray, 0, "pixels drawn with no surface over them");
        assert_eq!(
            spoiled, 0,
            "pixels outside the viewport that the pass changed"
        );
    }

    fn view(w: f32, h: f32) -> egui::Rect {
        egui::Rect::from_min_size(egui::pos2(738.0, 58.0), egui::vec2(w, h))
    }

    /// The two views this was measured in, by hand. In 366 by 374 with an 88 point strip, five
    /// lines 179 points wide: down the right the stage is 171 across, over the top it is 286 - 78 =
    /// 208 high. In 754 by 604: 559 by 516 down the right, and 438 high across the top.
    #[test]
    fn the_readings_go_where_they_leave_the_model_more_room() {
        let narrow = Stage::of(view(366.0, 374.0), 88.0, 5, 179.0);
        assert_eq!(narrow.rect.size(), egui::vec2(366.0, 208.0));
        assert_eq!(narrow.rect.top(), 58.0 + 78.0, "under the readings");
        let wide = Stage::of(view(754.0, 604.0), 88.0, 5, 179.0);
        assert_eq!(wide.rect.size(), egui::vec2(559.0, 516.0));
        assert_eq!(wide.rect.top(), 58.0, "beside them");
        let none = Stage::of(view(366.0, 374.0), 88.0, 0, 0.0);
        assert_eq!(none.rect.size(), egui::vec2(366.0, 286.0));
    }

    /// Whatever the view, no line of the readings is written on the stage or under it, and every
    /// reading is either written or counted.
    #[test]
    fn readings_that_do_not_fit_are_counted() {
        let mut counted = 0;
        for w in [280.0, 366.0, 500.0, 754.0, 1200.0] {
            for h in [200.0, 320.0, 374.0, 604.0, 900.0] {
                for most in [1, 3, 16, 33, 80] {
                    let whole = view(w, h);
                    let s = Stage::of(whole, 114.0, most, 252.0);
                    assert!(whole.contains_rect(s.rect));
                    assert!(s.rect.width() >= 0.5 * w - 0.01 || s.rect.height() >= h / 3.0);
                    let (shown, more) = s.split(most);
                    assert_eq!(shown + more, most, "{w}x{h}, {most} readings");
                    let written = shown + usize::from(more > 0);
                    assert!(
                        written >= 1 && written <= s.lines,
                        "{w}x{h}, {most} readings"
                    );
                    let end = whole.top() + READING_TOP + written as f32 * READING_LINE;
                    let left = whole.right() - 8.0 - 252.0;
                    assert!(
                        end <= s.rect.top() + 0.01
                            || (left >= s.rect.right() && end <= s.rect.bottom() + 0.01),
                        "{w}x{h}: {most} readings end at {end}, the stage is {:?}",
                        s.rect
                    );
                    counted += usize::from(more > 0);
                }
            }
        }
        assert!(counted > 10, "only {counted} views were too short for all");
    }

    /// **A window made narrower keeps the model inside it, as large as a fresh fit would**, and
    /// keeps what the reader zoomed to. The scale is in the stage's height, so the model kept its
    /// height and lost its sides.
    #[test]
    fn a_stage_of_another_shape_shows_the_same_box() {
        let mut app = App::new(None);
        let world = [0.0, 0.0, 0.0, 3.0, 1.0, 0.4];
        let worst = |app: &mut App, aspect| {
            let framing = app.settle_framing(world, aspect);
            (0..8)
                .map(|i| {
                    let p = [0, 1, 2].map(|a| world[a + if i >> a & 1 == 0 { 0 } else { 3 }]);
                    let q = app.camera.project(p, &framing, aspect);
                    q.x.abs().max(q.y.abs())
                })
                .fold(0.0, f64::max)
        };
        app.needs_fit = true;
        assert!((worst(&mut app, 2.5) - 0.85).abs() < 1e-9);
        for aspect in [0.6, 1.0, 3.0, 0.4] {
            let w = worst(&mut app, aspect);
            assert!((w - 0.85).abs() < 1e-9, "at {aspect} the box reaches {w}");
        }
        let fitted = app.camera.scale;
        app.camera.scale *= 2.0;
        let _ = worst(&mut app, 2.5);
        let _ = worst(&mut app, 0.4);
        assert!(
            (app.camera.scale / fitted - 2.0).abs() < 1e-9,
            "twice as large stays twice as large"
        );
    }

    /// The readings are measured over the run, so the stage does not change size as it plays.
    #[test]
    fn the_stage_is_the_same_at_every_frame() {
        let scene = "46-a-green-read-uphill-down-and-across.json";
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../pantometry-world/scenes/");
        let mut app = App::new(Some(format!("{dir}{scene}")));
        app.run_here().expect("the scene runs");
        // One frame a reading short and another with a longer one, whatever the scene writes.
        let frames = &mut app.run.as_mut().expect("a run").run.frames;
        assert!(frames.len() > 2 && frames[0].readings.len() > 1);
        frames[0].readings.pop();
        frames[1].readings[0]
            .label
            .push_str(" and what it was before");
        app.run_generation += 1;
        let frames = &app.run.as_ref().expect("a run").run.frames;
        let lines = |f: &viewer_core::Frame| {
            let of = |r| reading_line(r).chars().count();
            (
                f.readings.len(),
                f.readings.iter().map(of).max().unwrap_or(0),
            )
        };
        let each: Vec<_> = frames.iter().map(lines).collect();
        let most = each.iter().map(|e| e.0).max().expect("frames");
        let widest = each.iter().map(|e| e.1).max().expect("frames");
        assert!(
            each[0].0 < most && each[0].1 < widest && each[2].1 < widest,
            "every frame is the same, so this says nothing"
        );
        for frame in [0, each.len() - 1] {
            app.run.as_mut().expect("a run").frame = frame;
            assert_eq!(app.readings_extent(), (most, widest));
        }
        // Another run is counted from nothing, one of as many frames too.
        for f in &mut app.run.as_mut().expect("a run").run.frames {
            f.readings.truncate(1);
        }
        app.run_generation += 1;
        assert_eq!(app.readings_extent().0, 1);
    }

    /// **Balls 43 mm across on a green metres long are there to be seen.** Each is a pixel or two
    /// across and stood out from the background by 56 to 123 of 255, summed over its pixels and
    /// their three colours. With its dot it is 624 to 629.
    ///
    /// Over the scene's whole five seconds: at half a second the balls are close together, the
    /// span is small, and none has a dot.
    #[test]
    fn a_ball_of_a_pixel_or_two_is_seen() {
        crate::offscreen::testing::on_a_screen([1100, 720], |screen| {
            let scene = "46-a-green-read-uphill-down-and-across.json";
            let s = seen(screen, scene, 5.0);
            let bare = seen_with(screen, scene, 5.0, false);
            let mut balls: Vec<egui::Pos2> = Vec::new();
            for t in &s.cover {
                assert!(
                    egui::Rect::from_points(t).size().max_elem() < 1.0,
                    "a triangle as large as a pixel is a ball that shows by itself"
                );
                if balls.iter().all(|b| b.distance(t[0]) > 4.0) {
                    balls.push(t[0]);
                }
            }
            assert!(balls.len() >= 2, "balls apart on the screen: {balls:?}");
            for b in balls {
                // How far the picture is from the background round the ball, summed.
                let stands_out = |s: &Seen| -> u32 {
                    (-3..=3)
                        .flat_map(|j| (-3..=3).map(move |i| (i, j)))
                        .map(|(i, j)| {
                            let (x, y) = ((b.x as i32 + i) as usize, (b.y as i32 + j) as usize);
                            let k = y * s.size[0] + x;
                            (0..3)
                                .map(|c| u32::from(s.with[k][c].abs_diff(s.without[k][c])))
                                .sum::<u32>()
                        })
                        .sum()
                };
                let (dotted, alone) = (stands_out(&s), stands_out(&bare));
                assert!(dotted > alone, "{dotted} with a dot, {alone} without");
            }
        });
    }

    /// A dot is for a small ball only: a section through a big one would show it.
    #[test]
    fn only_a_small_ball_has_a_dot() {
        let dots = |scene: &str| {
            let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../pantometry-world/scenes/");
            let mut app = App::new(Some(format!("{dir}{scene}")));
            app.run_here().expect("the scene runs");
            let framing = viewer_core::Framing::of(app.world().expect("a world"));
            let ([solid, _, dots], ..) = app.batches(&framing);
            assert!(solid.vertices() > 0, "{scene} draws no balls");
            (dots.vertices(), dots.indices.len())
        };
        assert_eq!(dots("46-a-green-read-uphill-down-and-across.json"), (3, 3));
        assert_eq!(dots("40-two-balls-in-two-balls-out.json"), (0, 0));
    }

    #[test]
    fn a_bracket_is_drawn_where_its_labels_say() {
        crate::offscreen::testing::on_a_screen([1100, 720], |screen| {
            let s = seen(screen, "29-a-designed-bracket-becomes-cells.json", 0.5);
            surfaces_are_where_they_are_said_to_be(&s, 3000);
        });
    }

    #[test]
    fn balls_are_drawn_where_their_labels_say() {
        crate::offscreen::testing::on_a_screen([1100, 720], |screen| {
            let s = seen(screen, "40-two-balls-in-two-balls-out.json", 0.05);
            surfaces_are_where_they_are_said_to_be(&s, 100);
        });
    }
}
