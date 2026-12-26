//! **An OpenGL context with nothing on the screen, and what was drawn in it.**
//!
//! `render.rs` draws only inside eframe's paint callback, and eframe opens a window, so nothing
//! without a window could run the pass. `--ui-dump` recorded the callback and never executed it:
//! every test held where the geometry was *sent* and none held what came out, which is how the back
//! edges of a box were drawn over its front with every test passing.
//!
//! # A pbuffer, not a hidden window
//!
//! What a hidden window's own framebuffer holds is not defined: the desktop owns those pixels. A
//! pbuffer's are the context's. It is still the *default* framebuffer, which is the one egui
//! paints and the pass is handed, so nothing in either knows the difference.
//!
//! A display still has to be asked for through a window on Windows, so one is made and never shown.

use eframe::glow::{self, HasContext};
use glutin::config::{ConfigSurfaceTypes, ConfigTemplateBuilder};
use glutin::context::{ContextApi, ContextAttributesBuilder, PossiblyCurrentContext, Version};
use glutin::display::GetGlDisplay;
use glutin::prelude::*;
use glutin::surface::{PbufferSurface, Surface, SurfaceAttributesBuilder};
use glutin_winit::DisplayBuilder;
use std::num::NonZeroU32;
use std::sync::Arc;
use winit::event_loop::EventLoop;
use winit::raw_window_handle::HasWindowHandle;
use winit::window::Window;

/// A current context and the pixels it draws into. The fields drop in the order they are written,
/// which is the order the driver needs.
pub struct Offscreen {
    /// The functions, shared because egui's painter wants its own handle.
    pub gl: Arc<glow::Context>,
    size: [u32; 2],
    _context: PossiblyCurrentContext,
    _surface: Surface<PbufferSurface>,
    _window: Window,
}

impl Offscreen {
    /// A context current on this thread, `size` pixels across and down, or why not.
    pub fn new(events: &EventLoop<()>, size: [u32; 2]) -> Result<Offscreen, String> {
        let [w, h] = size.map(NonZeroU32::new);
        let (Some(w), Some(h)) = (w, h) else {
            return Err(format!(
                "nothing to draw on: {}x{} pixels",
                size[0], size[1]
            ));
        };
        // Zero bits of depth and the first format that matches, as eframe asks for its window.
        let wanted = ConfigTemplateBuilder::new()
            .with_surface_type(ConfigSurfaceTypes::PBUFFER)
            .with_depth_size(0);
        let (window, config) = DisplayBuilder::new()
            .with_window_attributes(Some(Window::default_attributes().with_visible(false)))
            .build(events, wanted, |mut configs| {
                configs.next().expect("the builder refuses an empty list")
            })
            .map_err(|e| format!("no OpenGL display: {e}"))?;
        let window = window.ok_or("no window to ask a display of")?;
        let handle = window
            .window_handle()
            .map_err(|e| format!("no window handle: {e}"))?
            .as_raw();
        let display = config.display();
        // 3.3 core, which is what the pass's shaders are written in.
        let asked = ContextAttributesBuilder::new()
            .with_context_api(ContextApi::OpenGl(Some(Version::new(3, 3))))
            .build(Some(handle));
        // SAFETY: the window outlives the context and the surface, being the last field to drop.
        let (context, surface) = unsafe {
            let context = display
                .create_context(&config, &asked)
                .map_err(|e| format!("no OpenGL 3.3 context: {e}"))?;
            let area = SurfaceAttributesBuilder::<PbufferSurface>::new().build(w, h);
            let surface = display
                .create_pbuffer_surface(&config, &area)
                .map_err(|e| format!("no {w}x{h} pbuffer: {e}"))?;
            (context, surface)
        };
        let context = context
            .make_current(&surface)
            .map_err(|e| format!("the context would not become current: {e}"))?;
        // SAFETY: the context is current on this thread and the display is the one that made it.
        let gl = unsafe {
            glow::Context::from_loader_function_cstr(|name| display.get_proc_address(name))
        };
        Ok(Offscreen {
            gl: Arc::new(gl),
            size,
            _context: context,
            _surface: surface,
            _window: window,
        })
    }

    /// How many pixels across and down.
    #[cfg(test)]
    pub fn size(&self) -> [u32; 2] {
        self.size
    }

    /// Everything drawn so far, `[r, g, b]` a pixel, the top row first — or the error OpenGL is
    /// holding, which it reports to nobody who does not ask.
    pub fn pixels(&self) -> Result<Vec<[u8; 3]>, String> {
        self.pixels_of(None)
    }

    /// The same, of a framebuffer the size of the screen.
    pub fn pixels_of(&self, from: Option<glow::Framebuffer>) -> Result<Vec<[u8; 3]>, String> {
        let [w, h] = self.size.map(|n| n as usize);
        let mut buf = vec![0u8; w * h * 4];
        // SAFETY: `buf` is exactly the size of the read, at four bytes a pixel and no row padding.
        let error = unsafe {
            self.gl.bind_framebuffer(glow::FRAMEBUFFER, from);
            self.gl.read_pixels(
                0,
                0,
                w as i32,
                h as i32,
                glow::RGBA,
                glow::UNSIGNED_BYTE,
                glow::PixelPackData::Slice(Some(&mut buf)),
            );
            self.gl.get_error()
        };
        if error != glow::NO_ERROR {
            return Err(format!("OpenGL error {error:#x}"));
        }
        // Read bottom row first, and handed over top row first.
        Ok((0..h)
            .rev()
            .flat_map(|row| buf[row * w * 4..][..w * 4].as_chunks::<4>().0)
            .map(|p| [p[0], p[1], p[2]])
            .collect())
    }
}

/// The event loop a display is asked for through. A process may make one of these, once.
///
/// Not only on the main thread, because a test does not run there. macOS allows nothing else.
pub fn events() -> Result<EventLoop<()>, String> {
    let mut builder = EventLoop::builder();
    #[cfg(windows)]
    winit::platform::windows::EventLoopBuilderExtWindows::with_any_thread(&mut builder, true);
    #[cfg(target_os = "linux")]
    {
        winit::platform::x11::EventLoopBuilderExtX11::with_any_thread(&mut builder, true);
        winit::platform::wayland::EventLoopBuilderExtWayland::with_any_thread(&mut builder, true);
    }
    builder.build().map_err(|e| format!("no display: {e}"))
}

/// One frame of egui, painted with egui's own painter — and with it every paint callback in the
/// frame, in its place among the shapes, which is how eframe runs the shaded pass.
pub fn paint_frame(
    ctx: &eframe::egui::Context,
    shapes: Vec<eframe::egui::epaint::ClippedShape>,
    deltas: &mut eframe::egui::TexturesDelta,
    screen: &Offscreen,
    clear: [f32; 4],
) -> Result<(), String> {
    // `true` is dithering, which eframe has on.
    let mut painter = eframe::egui_glow::Painter::new(screen.gl.clone(), "", None, true)
        .map_err(|e| format!("egui's painter would not start: {e}"))?;
    let primitives = ctx.tessellate(shapes, 1.0);
    painter.clear(screen.size, clear);
    painter.paint_and_update_textures(screen.size, 1.0, &primitives, deltas);
    painter.destroy();
    Ok(())
}

/// A screen for a test to draw on.
#[cfg(test)]
pub mod testing {
    use super::{events, Offscreen};
    use std::panic::{catch_unwind, AssertUnwindSafe};
    use std::sync::mpsc::{channel, Sender};
    use std::sync::{Mutex, OnceLock};
    use winit::event_loop::EventLoop;

    type Job = Box<dyn FnOnce(&Result<EventLoop<()>, String>) + Send>;

    /// Run `test` with a screen of this size, on the one thread that may make one: a process has
    /// one event loop, and each test runs on a thread of its own.
    ///
    /// **A machine with no OpenGL 3.3 skips, and says so — except Windows, where it fails.** CI
    /// runs this on Linux with no display. The gate runs it on Windows, where a skip would be the
    /// only run these tests get, reported as a pass; and a Windows machine without it cannot open
    /// the editor's window either.
    pub fn on_a_screen(size: [u32; 2], test: fn(&Offscreen)) {
        static THREAD: OnceLock<Mutex<Sender<Job>>> = OnceLock::new();
        let jobs = THREAD.get_or_init(|| {
            let (send, take) = channel::<Job>();
            std::thread::spawn(move || {
                // macOS makes one on the main thread and panics anywhere else.
                let events = if cfg!(target_os = "macos") {
                    Err(String::from("a test is not on the main thread"))
                } else {
                    events()
                };
                for job in take {
                    job(&events);
                }
            });
            Mutex::new(send)
        });
        let (say, said) = channel();
        let job: Job = Box::new(move |events| {
            let ran = catch_unwind(AssertUnwindSafe(|| {
                let events = events.as_ref().map_err(String::clone)?;
                test(&Offscreen::new(events, size)?);
                Ok::<(), String>(())
            }));
            let _ = say.send(ran);
        });
        jobs.lock()
            .expect("no test holds this while it panics")
            .send(job)
            .expect("the thread outlives the tests");
        match said.recv().expect("every job answers") {
            Ok(Ok(())) => {}
            Ok(Err(why)) if cfg!(windows) => panic!("nothing was drawn: {why}"),
            Ok(Err(why)) => println!("SKIPPED, nothing was drawn: {why}"),
            // Said again on this thread: the harness shows a failed test what its own thread wrote.
            Err(panicked) => panic!(
                "{}",
                panicked
                    .downcast_ref::<String>()
                    .map(String::as_str)
                    .or_else(|| panicked.downcast_ref::<&str>().copied())
                    .unwrap_or("a test panicked with no message")
            ),
        }
    }
}
