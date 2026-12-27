//! **Shaded surfaces with a depth buffer, in the viewport, on the GPU.**
//!
//! What this replaces is the reason it exists. The viewport drew a field as translucent circles
//! sorted far to near — a volume render by painter's algorithm — and a body as a filled circle. It
//! reads as a point cloud, which is the same criticism the HTML report's first draft earned, and it
//! is not what a reader comparing this against usdview or 3ds Max sees there.
//!
//! # Three things it is careful about
//!
//! **The geometry is `pantometry_view::mesh`.** The same function that writes glTF and USD builds
//! what is on screen here, so the editor cannot disagree with an export about how big a solid is or
//! where its boundary lies. That arithmetic has already been wrong once — a 40 mm cube exported 80
//! mm across, because a field sampled corner to corner means an end node owns half a cell — and the
//! fix belongs in one place.
//!
//! **The colour is `editor_core::Colouring`**, which is Planck's law where the field is hot enough
//! to glow and `pantometry_view::ramp` where it is not — the same decision the flat painter made,
//! now made once. It arrives here already in **linear** RGB, because a shader interpolates across a
//! triangle and multiplies by a light, and both of those are wrong in sRGB: the glTF exporter
//! shipped that defect and every export came out about 2.3× too bright in the midtones.
//!
//! **Vertices are framing-local.** `Framing::local` subtracts the centre in `f64` and only the
//! result narrows, so a 9 mm block sitting 200 mm from the origin arrives as numbers of order one.
//! Folding the centre into the matrix instead was measured disagreeing with `Camera::project` by
//! `4.4e-6` — `f32` keeping two digits of seven out of a subtraction.

use eframe::glow::{self, HasContext};

/// What the viewport owns on the GPU, shared with the paint callback.
///
/// `egui::PaintCallback` holds an `Arc<dyn Any + Send + Sync>`, so the meshes cannot live in `App`
/// and be borrowed into the closure — they live here behind one lock, and the closure and the frame
/// builder take turns. The GL context does not exist until a callback runs, which is also why the
/// meshes are built there rather than at start-up.
#[derive(Default)]
pub struct Shared {
    solid: Option<Mesh>,
    lines: Option<Mesh>,
    dots: Option<Mesh>,
    /// Uploaded on the next callback, then dropped. `None` means what is on the GPU is current.
    pub pending_solid: Option<Batch>,
    /// As above, for the line pass.
    pub pending_lines: Option<Batch>,
    /// As above, for the dots: one at the middle of each ball that may be too small to see.
    ///
    /// **[`DOT`] points across however far away it is, and behind the ball it marks.** Scene 46's
    /// golf balls are 43 mm on a green metres across, a pixel or two, and a sphere of that size is a
    /// smudge that a glance passes over. A ball big enough to see hides its own dot, and so does whatever is in
    /// front of it, which a circle painted over the picture would not know.
    pub pending_dots: Option<Batch>,
    /// How many pixels a point is, for the size of a dot. Zero, as made, is one.
    pub pixels_per_point: f32,
    /// Why there is no shaded viewport, if there is not.
    ///
    /// A machine whose driver will not give a 3.3 core context should lose the surfaces and keep the
    /// editor — and should be **told which of those happened**, in the viewport, rather than shown
    /// an empty rectangle that looks exactly like a scene with nothing in it.
    pub error: Option<String>,
    /// Where the pass draws before egui sees it. See [`Samples`].
    samples: Option<Samples>,
    /// The driver would not make one, and has been asked: the pass draws straight over egui, with
    /// a stepped edge, rather than asking again on every paint.
    unsampled: bool,
    /// How many triangles and lines the last paint actually drew, and how many paints there have
    /// been.
    ///
    /// A statistics readout, which every DCC viewport has — and the only way to tell a viewport
    /// drawing nothing from a viewport that was never asked to. The first version of this pass drew
    /// nothing and looked identical to a callback that had not run; there was no logger installed,
    /// so `egui_glow`'s own warning about an unrecognised callback went nowhere.
    pub drawn: (usize, usize, u64),
}

impl Shared {
    /// Upload anything pending and draw both passes.
    ///
    /// `clip` is column-major from [`viewer_core::Camera::matrix`], `plane` is the section from
    /// [`viewer_core::Section::local`] or [`viewer_core::Section::NONE`], and `pixels` is the
    /// callback's own viewport, which the depth clear is scissored to. `onto` is the framebuffer
    /// egui is painting, which is bound again before this returns.
    pub fn paint(
        &mut self,
        gl: &glow::Context,
        onto: Option<glow::Framebuffer>,
        clip: &[f32; 16],
        plane: [f32; 4],
        pixels: [i32; 4],
    ) {
        if self.error.is_some() {
            return;
        }
        for (held, pending, mode) in [
            (&mut self.solid, self.pending_solid.take(), glow::TRIANGLES),
            (&mut self.lines, self.pending_lines.take(), glow::LINES),
            (&mut self.dots, self.pending_dots.take(), glow::POINTS),
        ] {
            if held.is_none() {
                match Mesh::new(gl, mode) {
                    Ok(m) => *held = Some(m),
                    Err(why) => {
                        // On stderr as well as in the struct: losing the 3D view of a 3D editor is
                        // not something to mention only in a status line somebody may not read.
                        eprintln!("viewport: {why}");
                        self.error = Some(why);
                        return;
                    }
                }
            }
            if let (Some(mesh), Some(batch)) = (held.as_mut(), pending) {
                mesh.upload(gl, &batch);
            }
        }

        let size = [pixels[2].max(1), pixels[3].max(1)];
        if !self.unsampled && self.samples.as_ref().is_none_or(|s| s.size != size) {
            if let Some(old) = self.samples.take() {
                old.destroy(gl);
            }
            match Samples::new(gl, size) {
                Ok(s) => self.samples = Some(s),
                Err(why) => {
                    eprintln!("viewport: {why} -- drawn without smoothing");
                    self.unsampled = true;
                }
            }
            unsafe {
                gl.bind_framebuffer(glow::FRAMEBUFFER, onto);
            }
            // Without its own depth buffer the pass needs the window's, and a window may have
            // none. Drawn anyway, the far side of a solid comes out over the near one and nothing
            // says so.
            if self.unsampled && !has_depth(gl, onto) {
                let why = "the window has no depth buffer".to_string();
                eprintln!("viewport: {why}");
                self.error = Some(why);
                return;
            }
        }

        // **The depth buffer is the whole point, and egui does not want one.** egui paints in order
        // with depth testing off, so it has to be turned on here and turned back off, or every
        // widget painted after this frame fails its test against geometry it knows nothing about.
        // Drawn straight over egui, only the depth is cleared, and only inside this rect: the
        // colour there is whatever egui has already painted underneath, and `glClear` obeys the
        // scissor rather than the viewport. The samples are cleared whole, and to nothing, so that
        // what is laid over egui is what this pass drew.
        unsafe {
            gl.enable(glow::SCISSOR_TEST);
            if let Some(samples) = &self.samples {
                gl.bind_framebuffer(glow::FRAMEBUFFER, Some(samples.many));
                gl.viewport(0, 0, size[0], size[1]);
                gl.scissor(0, 0, size[0], size[1]);
                gl.clear_color(0.0, 0.0, 0.0, 0.0);
                gl.clear(glow::COLOR_BUFFER_BIT);
            } else {
                gl.scissor(pixels[0], pixels[1], pixels[2], pixels[3]);
            }
            // Nothing here is see-through, and a face that came out of the blend mixed with the
            // face behind it would be.
            gl.disable(glow::BLEND);
            // The section, cut by the rasteriser: see the vertex shader.
            gl.enable(glow::CLIP_DISTANCE0);
            gl.enable(glow::DEPTH_TEST);
            gl.depth_func(glow::LESS);
            gl.depth_mask(true);
            gl.clear_depth_f64(1.0);
            gl.clear(glow::DEPTH_BUFFER_BIT);
            // Off, because a slice through a voxel boundary shows its inside faces and a solid with
            // its far side culled reads as a shell of the wrong thickness.
            gl.disable(glow::CULL_FACE);
            // A dot's size is the vertex shader's to say.
            gl.enable(glow::PROGRAM_POINT_SIZE);
        }

        for mesh in [self.solid.as_ref(), self.lines.as_ref(), self.dots.as_ref()]
            .into_iter()
            .flatten()
        {
            mesh.draw(gl, clip, plane, DOT * self.pixels_per_point.max(1.0));
        }
        unsafe {
            gl.disable(glow::PROGRAM_POINT_SIZE);
            gl.disable(glow::CLIP_DISTANCE0);
            gl.disable(glow::DEPTH_TEST);
            gl.depth_mask(false);
        }
        if let Some(samples) = &self.samples {
            samples.lay_over(gl, onto, pixels);
        }
        self.drawn = (
            self.solid.as_ref().map_or(0, |m| m.count as usize / 3),
            self.lines.as_ref().map_or(0, |m| m.count as usize / 2),
            self.drawn.2 + 1,
        );
        // **A way to ask the pass what it did, from outside.** `PANTOMETRY_VIEWPORT` prints the
        // counts and the viewport rect on every paint. Written because a viewport that drew nothing
        // and a viewport that was never asked to run look identical from a screenshot, and there is
        // no logger in this binary for `egui_glow`'s own warnings to reach.
        if std::env::var_os("PANTOMETRY_VIEWPORT").is_some() {
            eprintln!(
                "viewport: {} triangles, {} lines, paint {}, scissor {:?}, {} samples a pixel",
                self.drawn.0,
                self.drawn.1,
                self.drawn.2,
                pixels,
                self.samples.as_ref().map_or(1, |s| s.count)
            );
        }
        if let Some(path) = std::env::var_os("PANTOMETRY_VIEWPORT_SHOT") {
            match self.snapshot(gl, pixels, std::path::Path::new(&path)) {
                Ok(lit) => eprintln!("viewport: wrote {path:?}, {lit} pixels not background"),
                Err(why) => eprintln!("viewport: no snapshot: {why}"),
            }
        }
    }

    /// Read the viewport back out of the framebuffer and write it as a PPM.
    ///
    /// **The point of this is that it is not a screenshot.** Capturing the window from outside gets
    /// whatever the desktop compositor feels like handing over — a DPI-virtualised `PrintWindow`
    /// returned a plausible image of the panels with the 3D content simply absent, and a screen grab
    /// got a different application's window, because a background process cannot raise a window on
    /// Windows. This reads the pixels the pass itself just wrote, which is the only thing that
    /// answers "did the geometry land where the matrix said".
    ///
    /// A PPM because it is eleven bytes of header and no dependency. Returns how many pixels differ
    /// from the corner pixel, which is a one-number answer to "is anything there".
    fn snapshot(
        &self,
        gl: &glow::Context,
        pixels: [i32; 4],
        path: &std::path::Path,
    ) -> Result<usize, String> {
        let (w, h) = (pixels[2].max(1) as usize, pixels[3].max(1) as usize);
        let mut buf = vec![0u8; w * h * 4];
        unsafe {
            gl.read_pixels(
                pixels[0],
                pixels[1],
                w as i32,
                h as i32,
                glow::RGBA,
                glow::UNSIGNED_BYTE,
                glow::PixelPackData::Slice(Some(&mut buf)),
            );
        }

        // GL reads bottom-up; a PPM is written top-down.
        let mut out = format!("P6\n{w} {h}\n255\n").into_bytes();
        let corner = [buf[0], buf[1], buf[2]];
        let mut lit = 0usize;
        for row in (0..h).rev() {
            for col in 0..w {
                let i = 4 * (row * w + col);
                let rgb = [buf[i], buf[i + 1], buf[i + 2]];
                // "Not background" against the corner pixel rather than against white: the editor
                // follows the system theme and the background is whatever egui painted.
                if rgb.iter().zip(&corner).any(|(a, b)| a.abs_diff(*b) > 6) {
                    lit += 1;
                }
                out.extend(rgb);
            }
        }
        std::fs::write(path, out).map_err(|e| e.to_string())?;
        Ok(lit)
    }

    /// Give everything back. Called from `eframe::App::on_exit`, which is where the context still
    /// exists — dropping these without a context leaks the driver's objects for the process's life.
    pub fn destroy(&self, gl: &glow::Context) {
        for mesh in [self.solid.as_ref(), self.lines.as_ref(), self.dots.as_ref()]
            .into_iter()
            .flatten()
        {
            mesh.destroy(gl);
        }
        if let Some(samples) = &self.samples {
            samples.destroy(gl);
        }
    }
}

/// Four samples a pixel and a depth buffer of the pass's own.
///
/// One sample decides a pixel by its centre, so an edge steps by a whole pixel at a time.
///
/// **Not the window's `multisampling` option**, which is one line and does this for the whole
/// window. eframe takes the first pixel format that matches and panics when there is none, so on a
/// driver without a multisampled one the editor would not have opened at all. Here the same driver
/// loses the smoothing and keeps the editor.
///
/// **The depth buffer is the larger half.** The pass turned the depth test on against the window's,
/// and eframe asks for zero bits of one unless told otherwise. On the machine this was found on the
/// window had none, the test passed everything, and the last triangle drawn was the one seen: the
/// back edges of a box over its front, a protein's bonds over its atoms.
struct Samples {
    /// The framebuffer with several samples a pixel, which is what the meshes are drawn into.
    many: glow::Framebuffer,
    colour: glow::Renderbuffer,
    depth: glow::Renderbuffer,
    /// Those averaged, one a pixel, in a texture that can be laid over egui.
    one: glow::Framebuffer,
    average: glow::Texture,
    program: glow::Program,
    vao: glow::VertexArray,
    size: [i32; 2],
    count: i32,
}

/// Whether the framebuffer bound for drawing, which is `onto`, has a depth buffer.
fn has_depth(gl: &glow::Context, onto: Option<glow::Framebuffer>) -> bool {
    // The window's own attachments have names of their own.
    let depth = if onto.is_some() {
        glow::DEPTH_ATTACHMENT
    } else {
        glow::DEPTH
    };
    let kind = unsafe {
        gl.get_framebuffer_attachment_parameter_i32(
            glow::DRAW_FRAMEBUFFER,
            depth,
            glow::FRAMEBUFFER_ATTACHMENT_OBJECT_TYPE,
        )
    };
    kind != glow::NONE as i32
}

/// One triangle that covers the screen, from the vertex number alone.
const LAY_VERTEX: &str = r#"#version 330 core
void main() {
    vec2 at = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));
    gl_Position = vec4(at * 2.0 - 1.0, 0.0, 1.0);
}
"#;

/// The average as it is. A pixel a quarter covered comes out of it a quarter opaque with its colour
/// already multiplied by that, which is what egui's own blend expects.
const LAY_FRAGMENT: &str = r#"#version 330 core
uniform sampler2D u_average;
uniform ivec2 u_corner;
out vec4 f_colour;
void main() {
    f_colour = texelFetch(u_average, ivec2(gl_FragCoord.xy) - u_corner, 0);
}
"#;

impl Samples {
    /// Allocate for a viewport of `size` pixels, or say why not. Leaves its own framebuffer bound.
    fn new(gl: &glow::Context, size: [i32; 2]) -> Result<Samples, String> {
        let program = link(gl, LAY_VERTEX, LAY_FRAGMENT)?;
        unsafe {
            let count = gl.get_parameter_i32(glow::MAX_SAMPLES).clamp(1, 4);
            let samples = Samples {
                many: gl.create_framebuffer()?,
                colour: gl.create_renderbuffer()?,
                depth: gl.create_renderbuffer()?,
                one: gl.create_framebuffer()?,
                average: gl.create_texture()?,
                program,
                vao: gl.create_vertex_array()?,
                size,
                count,
            };

            gl.bind_framebuffer(glow::FRAMEBUFFER, Some(samples.many));
            for (buffer, format, attachment) in [
                (samples.colour, glow::RGBA8, glow::COLOR_ATTACHMENT0),
                (
                    samples.depth,
                    glow::DEPTH_COMPONENT24,
                    glow::DEPTH_ATTACHMENT,
                ),
            ] {
                gl.bind_renderbuffer(glow::RENDERBUFFER, Some(buffer));
                gl.renderbuffer_storage_multisample(
                    glow::RENDERBUFFER,
                    count,
                    format,
                    size[0],
                    size[1],
                );
                gl.framebuffer_renderbuffer(
                    glow::FRAMEBUFFER,
                    attachment,
                    glow::RENDERBUFFER,
                    Some(buffer),
                );
            }
            gl.bind_renderbuffer(glow::RENDERBUFFER, None);
            let many = gl.check_framebuffer_status(glow::FRAMEBUFFER);

            gl.bind_framebuffer(glow::FRAMEBUFFER, Some(samples.one));
            gl.bind_texture(glow::TEXTURE_2D, Some(samples.average));
            gl.tex_image_2d(
                glow::TEXTURE_2D,
                0,
                glow::RGBA8 as i32,
                size[0],
                size[1],
                0,
                glow::RGBA,
                glow::UNSIGNED_BYTE,
                glow::PixelUnpackData::Slice(None),
            );
            // Read by `texelFetch`, but a texture whose filter wants mipmaps it does not have is
            // incomplete and reads as black.
            for filter in [glow::TEXTURE_MIN_FILTER, glow::TEXTURE_MAG_FILTER] {
                gl.tex_parameter_i32(glow::TEXTURE_2D, filter, glow::NEAREST as i32);
            }
            gl.framebuffer_texture_2d(
                glow::FRAMEBUFFER,
                glow::COLOR_ATTACHMENT0,
                glow::TEXTURE_2D,
                Some(samples.average),
                0,
            );
            gl.bind_texture(glow::TEXTURE_2D, None);
            let one = gl.check_framebuffer_status(glow::FRAMEBUFFER);

            if many != glow::FRAMEBUFFER_COMPLETE || one != glow::FRAMEBUFFER_COMPLETE {
                samples.destroy(gl);
                return Err(format!(
                    "no framebuffer of {count} samples a pixel ({many:#x}, {one:#x})"
                ));
            }
            Ok(samples)
        }
    }

    /// Average the samples and lay them over what egui has painted, inside `pixels` and nowhere else.
    fn lay_over(&self, gl: &glow::Context, onto: Option<glow::Framebuffer>, pixels: [i32; 4]) {
        let [w, h] = self.size;
        unsafe {
            gl.bind_framebuffer(glow::READ_FRAMEBUFFER, Some(self.many));
            gl.bind_framebuffer(glow::DRAW_FRAMEBUFFER, Some(self.one));
            gl.blit_framebuffer(
                0,
                0,
                w,
                h,
                0,
                0,
                w,
                h,
                glow::COLOR_BUFFER_BIT,
                glow::NEAREST,
            );

            gl.bind_framebuffer(glow::FRAMEBUFFER, onto);
            gl.viewport(pixels[0], pixels[1], pixels[2], pixels[3]);
            gl.scissor(pixels[0], pixels[1], pixels[2], pixels[3]);
            gl.enable(glow::BLEND);
            gl.blend_equation(glow::FUNC_ADD);
            gl.blend_func(glow::ONE, glow::ONE_MINUS_SRC_ALPHA);
            gl.use_program(Some(self.program));
            gl.active_texture(glow::TEXTURE0);
            gl.bind_texture(glow::TEXTURE_2D, Some(self.average));
            if let Some(u) = gl.get_uniform_location(self.program, "u_average") {
                gl.uniform_1_i32(Some(&u), 0);
            }
            if let Some(u) = gl.get_uniform_location(self.program, "u_corner") {
                gl.uniform_2_i32(Some(&u), pixels[0], pixels[1]);
            }
            gl.bind_vertex_array(Some(self.vao));
            gl.draw_arrays(glow::TRIANGLES, 0, 3);
            gl.bind_vertex_array(None);
            gl.bind_texture(glow::TEXTURE_2D, None);
        }
    }

    fn destroy(&self, gl: &glow::Context) {
        unsafe {
            gl.delete_framebuffer(self.many);
            gl.delete_framebuffer(self.one);
            gl.delete_renderbuffer(self.colour);
            gl.delete_renderbuffer(self.depth);
            gl.delete_texture(self.average);
            gl.delete_program(self.program);
            gl.delete_vertex_array(self.vao);
        }
    }
}

/// How many points across a dot is: enough to be found and to have a colour.
pub const DOT: f32 = 3.0;

/// One mesh on the GPU: triangles, lines or dots.
struct Mesh {
    program: glow::Program,
    vao: glow::VertexArray,
    buffers: [glow::Buffer; 4],
    /// How many indices to draw. Zero is a valid state — a run with nothing present — and draws
    /// nothing rather than being an error.
    count: i32,
    /// `TRIANGLES`, `LINES` or `POINTS`.
    mode: u32,
}

/// What to draw, with a colour already resolved for every vertex.
///
/// Deliberately not `pantometry_view::mesh::Surface`: lines arrive here too, and the caller has
/// already placed every value on the run-wide scale. Keeping the colour out would mean the shader
/// knowing about scales, which is what `editor_core::Colouring` exists to own.
pub struct Batch {
    /// Framing-local positions, three floats a vertex.
    pub positions: Vec<f32>,
    /// Unit normals, three floats a vertex. Empty for a line batch.
    pub normals: Vec<f32>,
    /// Linear RGB, three floats a vertex.
    pub colours: Vec<f32>,
    /// Triangles, vertex pairs for a line batch, or a vertex a dot.
    pub indices: Vec<u32>,
}

impl Batch {
    /// An empty batch, which draws nothing.
    pub fn new() -> Batch {
        Batch {
            positions: Vec::new(),
            normals: Vec::new(),
            colours: Vec::new(),
            indices: Vec::new(),
        }
    }

    /// How many vertices are in it, which is what the next index has to be offset by.
    pub fn vertices(&self) -> u32 {
        (self.positions.len() / 3) as u32
    }

    /// Add one vertex.
    pub fn push(&mut self, at: [f32; 3], normal: [f32; 3], colour: [f32; 3]) {
        self.positions.extend(at);
        self.normals.extend(normal);
        self.colours.extend(colour);
    }
}

impl Default for Batch {
    fn default() -> Batch {
        Batch::new()
    }
}

const SHADER_VERTEX: &str = r#"#version 330 core
layout(location = 0) in vec3 a_position;
layout(location = 1) in vec3 a_normal;
layout(location = 2) in vec3 a_colour;

uniform mat4 u_clip;
// The section plane, `viewer_core::Section::local`: what is where dot(n, p) > w is not drawn.
// (0, 0, 0, 1) when there is none, which removes nothing.
uniform vec4 u_plane;
// How many pixels across a dot is. Nothing else reads it.
uniform float u_dot;

out vec3 v_normal;
out vec3 v_colour;

void main() {
    // The plane is stated in the units the positions are in, so the test is one dot product and no
    // matrix stands between where a vertex is and which side it is on. The rasteriser cuts each
    // triangle on it, so the cut is a straight edge through a face, not the staircase of whole
    // triangles a CPU filter would leave -- and an edge like any other, smoothed like any other. A
    // `discard` in the fragment shader takes a pixel or leaves it, whatever its samples say.
    gl_ClipDistance[0] = u_plane.w - dot(u_plane.xyz, a_position);
    // The normal is rotated by the same matrix's linear part. A framing is one uniform scale on all
    // three axes -- `Framing` keeps a single span precisely so that a cube is drawn as a cube -- so
    // the inverse transpose is that matrix up to a factor, and normalising absorbs the factor.
    v_normal = mat3(u_clip) * a_normal;
    v_colour = a_colour;
    gl_Position = u_clip * vec4(a_position, 1.0);
    gl_PointSize = u_dot;
}
"#;

/// Two lights and an ambient, which is the smallest arrangement that shows a shape: a key over the
/// viewer's shoulder and a fill from the other side and below, so a face turned away is dark rather
/// than black. One light leaves half of every object unreadable; none is the flat-coloured blob the
/// splats already were.
const SHADER_FRAGMENT: &str = r#"#version 330 core
in vec3 v_normal;
in vec3 v_colour;

uniform int u_lit;

out vec4 f_colour;

void main() {
    vec3 shade = vec3(1.0);
    if (u_lit != 0) {
        // Two-sided. A voxel boundary is closed and outward-facing, but a slice through one is not,
        // and a surface lit from behind should read as turned away rather than as absent -- an unlit
        // black face is indistinguishable from a hole, and a hole is a physical claim here.
        vec3 n = normalize(v_normal);
        if (!gl_FrontFacing) {
            n = -n;
        }
        vec3 key = normalize(vec3(-0.35, 0.55, 1.0));
        vec3 fill = normalize(vec3(0.6, -0.4, 0.4));
        float l = 0.30 + 0.62 * max(dot(n, key), 0.0) + 0.22 * max(dot(n, fill), 0.0);
        shade = vec3(min(l, 1.25));
    }
    vec3 linear = clamp(v_colour * shade, 0.0, 1.0);
    // egui's glow painter draws into a framebuffer it treats as sRGB, so the encode belongs here.
    // Leaving it out is the glTF exporter's defect in the other direction: linear written where
    // sRGB is expected comes out dark and muddy rather than too bright.
    f_colour = vec4(pow(linear, vec3(1.0 / 2.2)), 1.0);
}
"#;

/// Compile and link one program, or say why not.
fn link(gl: &glow::Context, vertex: &str, fragment: &str) -> Result<glow::Program, String> {
    unsafe {
        let program = gl
            .create_program()
            .map_err(|e| format!("no shader program: {e}"))?;
        let mut shaders = Vec::new();
        for (kind, source) in [
            (glow::VERTEX_SHADER, vertex),
            (glow::FRAGMENT_SHADER, fragment),
        ] {
            let s = gl
                .create_shader(kind)
                .map_err(|e| format!("no shader: {e}"))?;
            gl.shader_source(s, source);
            gl.compile_shader(s);
            if !gl.get_shader_compile_status(s) {
                return Err(format!(
                    "the viewport shader did not compile: {}",
                    gl.get_shader_info_log(s)
                ));
            }
            gl.attach_shader(program, s);
            shaders.push(s);
        }
        gl.link_program(program);
        if !gl.get_program_link_status(program) {
            return Err(format!(
                "the viewport shader did not link: {}",
                gl.get_program_info_log(program)
            ));
        }
        for s in shaders {
            gl.detach_shader(program, s);
            gl.delete_shader(s);
        }
        Ok(program)
    }
}

impl Mesh {
    /// Compile the program and allocate the buffers, or say why not.
    fn new(gl: &glow::Context, mode: u32) -> Result<Mesh, String> {
        let program = link(gl, SHADER_VERTEX, SHADER_FRAGMENT)?;
        unsafe {
            let vao = gl
                .create_vertex_array()
                .map_err(|e| format!("no vertex array: {e}"))?;
            // Four separate calls rather than an array default: a `glow::Buffer` is the driver's
            // name for an object and there is no such thing as a blank one.
            let mut made = Vec::with_capacity(4);
            for _ in 0..4 {
                made.push(gl.create_buffer().map_err(|e| format!("no buffer: {e}"))?);
            }
            let buffers: [glow::Buffer; 4] = [made[0], made[1], made[2], made[3]];
            Ok(Mesh {
                program,
                vao,
                buffers,
                count: 0,
                mode,
            })
        }
    }

    /// Replace what is on the GPU with `batch`.
    ///
    /// Called when the frame, the visibility set or the scene changes — not every paint. A drag
    /// redraws sixty times a second and re-uploading a boundary each time is the difference between
    /// a viewport you can aim and one you fight.
    fn upload(&mut self, gl: &glow::Context, batch: &Batch) {
        // A normal per vertex either way: an unbound attribute reads whatever the last upload left
        // there, and for a line batch that would be somebody else's geometry.
        let zeros = vec![0.0f32; batch.positions.len()];
        let normals = if batch.normals.len() == batch.positions.len() {
            &batch.normals
        } else {
            &zeros
        };
        unsafe {
            gl.bind_vertex_array(Some(self.vao));
            for (index, data) in [(0u32, &batch.positions), (1, normals), (2, &batch.colours)] {
                gl.bind_buffer(glow::ARRAY_BUFFER, Some(self.buffers[index as usize]));
                gl.buffer_data_u8_slice(glow::ARRAY_BUFFER, as_bytes(data), glow::DYNAMIC_DRAW);
                gl.enable_vertex_attrib_array(index);
                gl.vertex_attrib_pointer_f32(index, 3, glow::FLOAT, false, 12, 0);
            }
            gl.bind_buffer(glow::ELEMENT_ARRAY_BUFFER, Some(self.buffers[3]));
            gl.buffer_data_u8_slice(
                glow::ELEMENT_ARRAY_BUFFER,
                as_bytes(&batch.indices),
                glow::DYNAMIC_DRAW,
            );
            gl.bind_vertex_array(None);
        }
        self.count = batch.indices.len() as i32;
    }

    /// Draw it. Depth state is the caller's, because both passes share one buffer.
    fn draw(&self, gl: &glow::Context, clip: &[f32; 16], plane: [f32; 4], dot: f32) {
        if self.count == 0 {
            return;
        }
        unsafe {
            gl.use_program(Some(self.program));
            if let Some(u) = gl.get_uniform_location(self.program, "u_clip") {
                gl.uniform_matrix_4_f32_slice(Some(&u), false, clip);
            }
            if let Some(u) = gl.get_uniform_location(self.program, "u_plane") {
                gl.uniform_4_f32_slice(Some(&u), &plane);
            }
            if let Some(u) = gl.get_uniform_location(self.program, "u_dot") {
                gl.uniform_1_f32(Some(&u), dot);
            }
            if let Some(u) = gl.get_uniform_location(self.program, "u_lit") {
                gl.uniform_1_i32(Some(&u), i32::from(self.mode == glow::TRIANGLES));
            }
            gl.bind_vertex_array(Some(self.vao));
            gl.draw_elements(self.mode, self.count, glow::UNSIGNED_INT, 0);
            gl.bind_vertex_array(None);
        }
    }

    /// Give the buffers and the program back.
    fn destroy(&self, gl: &glow::Context) {
        unsafe {
            gl.delete_program(self.program);
            gl.delete_vertex_array(self.vao);
            for b in self.buffers {
                gl.delete_buffer(b);
            }
        }
    }
}

/// A slice of plain numbers as the bytes the driver wants, in native order.
fn as_bytes<T: Copy>(v: &[T]) -> &[u8] {
    // SAFETY: called only with `f32` and `u32`, which have no padding and no invalid bit patterns.
    // The result borrows `v`, so it cannot outlive it, and the length is exact.
    unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, std::mem::size_of_val(v)) }
}

/// **What comes out of the pass, against what a page of arithmetic says.** Every test before these
/// held what was handed to it: the numbers in a batch, the matrix, the counts.
///
/// Each shape is stated in clip space, `u_clip` being the identity, so a corner at `x` is at pixel
/// `(x + 1) / 2` of the viewport and nothing of this program's says where it lands.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::offscreen::testing::on_a_screen;
    use crate::offscreen::Offscreen;

    const SCREEN: [u32; 2] = [200, 160];
    /// The viewport: off the corner of the screen, 64 pixels to a unit across and 48 up.
    const VIEW: [i32; 4] = [30, 20, 128, 96];
    const AS_IT_IS: [f32; 16] = [
        1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
    ];
    const UNCUT: [f32; 4] = viewer_core::Section::NONE;
    /// What is on the screen before the pass: a fifth of full, which is a whole number of bytes.
    const BEHIND: [u8; 3] = [51, 51, 51];
    const RED: [f32; 3] = [0.633, 0.0, 0.0];
    const BLUE: [f32; 3] = [0.0, 0.0, 0.633];
    /// `0.633` seen face on. The key light is `(-0.35, 0.55, 1)` and the fill `(0.6, -0.4, 0.4)`, so
    /// `0.30 + 0.62 * 0.8377 + 0.22 * 0.4851 = 0.9261`, and `0.5862 ^ (1 / 2.2)` of 255 is 200.04.
    ///
    /// Near a whole byte on purpose. This was 0.8, which comes to 222.50: one driver rounds that
    /// down and another up, and six of these failed on the second with nothing wrong.
    const LIT: u8 = 200;
    const UP: [f32; 3] = [0.0, 0.0, 1.0];

    /// A rectangle at depth `z`, nearer being less, wound anticlockwise.
    fn slab(b: &mut Batch, x: [f32; 2], y: [f32; 2], z: f32, normal: [f32; 3], colour: [f32; 3]) {
        let n = b.vertices();
        for (i, j) in [(0, 0), (1, 0), (1, 1), (0, 1)] {
            b.push([x[i], y[j], z], normal, colour);
        }
        b.indices.extend([n, n + 1, n + 2, n, n + 2, n + 3]);
    }

    fn line(b: &mut Batch, from: [f32; 3], to: [f32; 3], colour: [f32; 3]) {
        let n = b.vertices();
        for p in [from, to] {
            b.push(p, [0.0; 3], colour);
        }
        b.indices.extend([n, n + 1]);
    }

    /// The pixels of the whole screen, looked up from the bottom left as OpenGL counts them.
    struct Picture(Vec<[u8; 3]>);

    impl Picture {
        fn at(&self, x: i32, y: i32) -> [u8; 3] {
            let [w, h] = SCREEN.map(|n| n as i32);
            self.0[((h - 1 - y) * w + x) as usize]
        }
        /// How many pixels of the rectangle are exactly this.
        fn count(&self, [x, y, w, h]: [i32; 4], what: [u8; 3]) -> usize {
            (y..y + h)
                .flat_map(|j| (x..x + w).map(move |i| (i, j)))
                .filter(|(i, j)| self.at(*i, *j) == what)
                .count()
        }
        /// How many pixels anywhere are exactly this.
        fn all(&self, what: [u8; 3]) -> usize {
            self.count([0, 0, SCREEN[0] as i32, SCREEN[1] as i32], what)
        }
    }

    const EVERY: usize = (SCREEN[0] * SCREEN[1]) as usize;

    /// The pass, over a screen cleared to `BEHIND`.
    fn drawn(
        screen: &Offscreen,
        pass: &mut Shared,
        solid: Batch,
        lines: Batch,
        plane: [f32; 4],
        view: [i32; 4],
    ) -> Picture {
        drawn_over(screen, pass, solid, lines, plane, view, BEHIND)
    }

    fn drawn_over(
        screen: &Offscreen,
        pass: &mut Shared,
        solid: Batch,
        lines: Batch,
        plane: [f32; 4],
        view: [i32; 4],
        behind: [u8; 3],
    ) -> Picture {
        let gl = &screen.gl;
        let [r, g, b] = behind.map(|c| f32::from(c) / 255.0);
        let onto = no_depth(gl);
        unsafe {
            gl.bind_framebuffer(glow::FRAMEBUFFER, Some(onto));
            gl.disable(glow::SCISSOR_TEST);
            gl.clear_color(r, g, b, 1.0);
            gl.clear(glow::COLOR_BUFFER_BIT);
        }
        pass.pending_solid = Some(solid);
        pass.pending_lines = Some(lines);
        pass.paint(gl, Some(onto), &AS_IT_IS, plane, view);
        let seen = screen.pixels_of(Some(onto));
        unsafe { gl.delete_framebuffer(onto) };
        Picture(seen.expect("the pass leaves OpenGL no error"))
    }

    /// A framebuffer the size of the screen with **no depth buffer**, as the editor's window may
    /// have none.
    ///
    /// Made here because it cannot be asked for: eframe asks for zero bits, a driver answers with
    /// what it has, and the one this was written on has no format without 16 or more. So the window
    /// itself hides a pass that leans on it.
    fn no_depth(gl: &glow::Context) -> glow::Framebuffer {
        unsafe {
            let onto = gl.create_framebuffer().expect("a framebuffer");
            let colour = gl.create_renderbuffer().expect("a renderbuffer");
            gl.bind_renderbuffer(glow::RENDERBUFFER, Some(colour));
            let [w, h] = SCREEN.map(|n| n as i32);
            gl.renderbuffer_storage(glow::RENDERBUFFER, glow::RGBA8, w, h);
            gl.bind_framebuffer(glow::FRAMEBUFFER, Some(onto));
            gl.framebuffer_renderbuffer(
                glow::FRAMEBUFFER,
                glow::COLOR_ATTACHMENT0,
                glow::RENDERBUFFER,
                Some(colour),
            );
            assert!(!has_depth(gl, Some(onto)));
            onto
        }
    }

    /// A pass with only dots in it, over what `solid` draws.
    fn dotted(
        screen: &Offscreen,
        pass: &mut Shared,
        solid: Batch,
        dots: &[([f32; 3], [f32; 3])],
        plane: [f32; 4],
    ) -> Picture {
        let mut b = Batch::new();
        for (at, colour) in dots {
            b.indices.push(b.vertices());
            b.push(*at, UP, *colour);
        }
        pass.pending_dots = Some(b);
        drawn(screen, pass, solid, Batch::new(), plane, VIEW)
    }

    /// **A dot is a few pixels across wherever it is, and is hidden by what is in front of it.**
    #[test]
    fn a_dot_is_a_few_pixels_and_hidden_by_a_nearer_face() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let green = [0.0, 1.0, 0.0];
            // Neither unlit nor lit changes a colour of one.
            let is = |p: &Picture| p.0.iter().filter(|c| c[1] > c[0].max(c[2])).count();
            // In front of the red face, behind it, and where there is no face.
            let front = [([0.0, 0.0, -0.9], green)];
            let behind = [([0.0, 0.0, 0.0], green)];
            let alone = [([0.9, 0.9, 0.0], green)];
            // A disc three across is 7.07 pixels, and touches 16 at the most.
            let n = is(&dotted(screen, &mut pass, two(true), &front, UNCUT));
            assert!((5..=16).contains(&n), "{n} pixels in front");
            let n = is(&dotted(screen, &mut pass, two(true), &behind, UNCUT));
            assert_eq!(n, 0, "seen through a face");
            let n = is(&dotted(screen, &mut pass, two(true), &alone, UNCUT));
            assert!((5..=16).contains(&n), "{n} pixels where nothing is");
            // Past the section it goes with the rest.
            let cut = [1.0, 0.0, 0.0, 0.25];
            let n = is(&dotted(screen, &mut pass, two(true), &alone, cut));
            assert_eq!(n, 0, "drawn past the section");
            // As large to the eye on a screen of twice the pixels.
            pass.pixels_per_point = 2.0;
            let n = is(&dotted(screen, &mut pass, two(true), &alone, UNCUT));
            assert!((24..=49).contains(&n), "{n} pixels at two a point");
            pass.destroy(&screen.gl);
        });
    }

    /// Red in front of blue, the red one put in first or last.
    fn two(red_first: bool) -> Batch {
        let mut b = Batch::new();
        for red in [red_first, !red_first] {
            if red {
                slab(&mut b, [-0.5, 0.5], [-0.5, 0.5], -0.5, UP, RED);
            } else {
                slab(&mut b, [-0.75, 0.75], [-0.75, 0.75], 0.5, UP, BLUE);
            }
        }
        b
    }

    /// **The nearer face is the one seen, whichever was drawn first.** The pass tested against the
    /// window's depth buffer and the window had none, so the last triangle drawn was the one seen:
    /// the back edges of a box over its front. What is drawn on here has none either.
    #[test]
    fn a_nearer_face_hides_a_farther_one() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            for red_first in [true, false] {
                let p = drawn(screen, &mut pass, two(red_first), Batch::new(), UNCUT, VIEW);
                // 64 by 48 pixels of red inside 96 by 72 of blue, the edges on pixel boundaries.
                assert_eq!(p.all([LIT, 0, 0]), 64 * 48, "red first: {red_first}");
                assert_eq!(p.all([0, 0, LIT]), 96 * 72 - 64 * 48);
                assert_eq!(p.all(BEHIND), EVERY - 96 * 72, "nothing else is touched");
                assert_eq!(p.at(94, 68), [LIT, 0, 0], "and red is in the middle");
            }
            assert_eq!(pass.drawn, (4, 0, 2));
            pass.destroy(&screen.gl);
        });
    }

    /// The section plane cuts a face where it stands, and a line with it.
    #[test]
    fn a_section_cuts_at_its_plane() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let mut wire = Batch::new();
            line(
                &mut wire,
                [-1.0, 0.76, -0.9],
                [1.0, 0.76, -0.9],
                [0.0, 1.0, 0.0],
            );
            // What is past `x = 0.25` is cut: 80 pixels of the viewport's 128 are kept.
            let cut = [1.0, 0.0, 0.0, 0.25];
            let p = drawn(screen, &mut pass, two(true), wire, cut, VIEW);
            assert_eq!(p.all([LIT, 0, 0]), (80 - 32) * 48);
            assert_eq!(p.all([0, 0, LIT]), (80 - 16) * 72 - (80 - 32) * 48);
            let beyond = [
                VIEW[0] + 80,
                0,
                SCREEN[0] as i32 - VIEW[0] - 80,
                SCREEN[1] as i32,
            ];
            assert_eq!(
                p.count(beyond, BEHIND),
                (beyond[2] * beyond[3]) as usize,
                "nothing past the plane, the line included"
            );
            let green = (0..SCREEN[1] as i32)
                .filter(|y| p.at(VIEW[0] + 40, *y)[1] > 100)
                .count();
            assert!(green >= 1, "the line is drawn on the side that is kept");
            pass.destroy(&screen.gl);
        });
    }

    /// **An edge between pixels is a quarter, a half or three quarters of one**, and the shape's
    /// area is what its corners say.
    #[test]
    fn a_slanted_edge_is_drawn_smooth() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let mut b = Batch::new();
            for p in [[-0.8, -0.8, 0.0], [0.8, -0.8, 0.0], [-0.6, 0.7, 0.0]] {
                b.push(p, UP, RED);
            }
            b.indices.extend([0, 1, 2]);
            let p = drawn(screen, &mut pass, b, Batch::new(), UNCUT, VIEW);
            let (mut area, mut part) = (0.0, 0);
            let mut quarters = [0usize; 5];
            for [r, _, _] in &p.0 {
                let share = (f64::from(*r) - 51.0) / (f64::from(LIT) - 51.0);
                // Four samples, so a pixel is a whole number of quarters, to a byte of 149.
                assert!(
                    ((share * 4.0).round() - share * 4.0).abs() < 4.0 / 149.0,
                    "{share} of a pixel is no number of quarters"
                );
                quarters[(share * 4.0).round() as usize] += 1;
                area += share;
                part += usize::from(share > 0.1 && share < 0.9);
            }
            // One of the three missing is a pass with fewer samples than four.
            assert!(
                quarters.iter().all(|n| *n > 0),
                "quarters seen: {quarters:?}"
            );
            // Two slanted edges, 72 pixels tall each, and more than one pixel of most rows.
            assert!(part > 144, "only {part} pixels are part covered");
            // Half of 1.6 by 1.5, at 64 by 48 pixels. A sample standing for a quarter of a pixel is
            // the resolution, so a quarter for each pixel the edge goes through is the most it can
            // be out.
            let want = 0.5 * 1.6 * 1.5 * 64.0 * 48.0;
            let most = part as f64 / 4.0;
            assert!((area - want).abs() < most, "{area} pixels, not {want}");
            pass.destroy(&screen.gl);
        });
    }

    /// **An edge is a mix of the shape and what is behind it, and of nothing else.** Over a
    /// background of its own colour a shape is invisible, slanted edges and all; blended as though
    /// its colour had not been multiplied by its cover, or over black, it has an outline.
    #[test]
    fn an_edge_has_no_fringe() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let mut b = Batch::new();
            for p in [[-0.8, -0.8, 0.0], [0.8, -0.8, 0.0], [-0.6, 0.7, 0.0]] {
                b.push(p, UP, RED);
            }
            b.indices.extend([0, 1, 2]);
            let same = [LIT, 0, 0];
            let p = drawn_over(screen, &mut pass, b, Batch::new(), UNCUT, VIEW, same);
            // One byte for each of the two roundings: the average's and the blend's.
            let worst = p.0.iter().map(|[r, _, _]| r.abs_diff(LIT)).max();
            assert!(
                worst <= Some(2),
                "an outline {worst:?} bytes from the shape"
            );
            pass.destroy(&screen.gl);
        });
    }

    /// A line is hidden by a face in front of it and drawn over one behind it, in its own colour:
    /// lines are not lit.
    #[test]
    fn a_line_is_hidden_by_what_is_in_front_of_it() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let mut face = Batch::new();
            slab(&mut face, [-0.5, 0.5], [-0.5, 0.5], 0.0, UP, RED);
            let mut wires = Batch::new();
            // Through the middle of a row of pixels: 58 and 77 up the viewport's 96.
            let row = |k: f32| (k + 0.5) / 48.0 - 1.0;
            line(
                &mut wires,
                [-1.0, row(58.0), -0.5],
                [1.0, row(58.0), -0.5],
                [0.0, 1.0, 0.0],
            );
            line(
                &mut wires,
                [-1.0, row(37.0), 0.5],
                [1.0, row(37.0), 0.5],
                [0.0, 1.0, 0.0],
            );
            let p = drawn(screen, &mut pass, face, wires, UNCUT, VIEW);
            let (beside, over) = (VIEW[0] + 8, VIEW[0] + 64);
            let front = VIEW[1] + 58;
            let back = VIEW[1] + 37;
            assert_eq!(
                p.at(beside, front),
                [0, 255, 0],
                "unlit, so it is the colour given"
            );
            assert_eq!(p.at(over, front), [0, 255, 0], "in front of the face");
            assert_eq!(p.at(beside, back), [0, 255, 0], "past the end of the face");
            assert_eq!(p.at(over, back), [LIT, 0, 0], "behind the face");
            assert_eq!(pass.drawn, (2, 2, 1));
            pass.destroy(&screen.gl);
        });
    }

    /// **A face seen from inside is lit as one that faces the reader.** A slice through a solid
    /// shows the backs of its far side, and unlit they are black, which reads as a hole.
    #[test]
    fn the_back_of_a_face_is_lit_too() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let mut b = Batch::new();
            // Turned about: wound the other way, with its normal pointing away.
            slab(&mut b, [0.5, -0.5], [-0.5, 0.5], 0.0, [0.0, 0.0, -1.0], RED);
            let p = drawn(screen, &mut pass, b, Batch::new(), UNCUT, VIEW);
            assert_eq!(p.all([LIT, 0, 0]), 64 * 48);
            pass.destroy(&screen.gl);
        });
    }

    /// The viewport takes a new size, and what was drawn last is gone from it.
    #[test]
    fn a_view_of_a_new_size_is_filled() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let whole = |colour| {
                let mut b = Batch::new();
                slab(&mut b, [-1.0, 1.0], [-1.0, 1.0], 0.0, UP, colour);
                b
            };
            let small = [100, 90, 20, 30];
            for (view, colour, seen) in [
                (VIEW, RED, [LIT, 0, 0]),
                (small, BLUE, [0, 0, LIT]),
                ([0, 0, 200, 160], RED, [LIT, 0, 0]),
            ] {
                let p = drawn(screen, &mut pass, whole(colour), Batch::new(), UNCUT, view);
                let area = (view[2] * view[3]) as usize;
                assert_eq!(p.count(view, seen), area, "{view:?} is filled");
                assert_eq!(p.all(BEHIND), EVERY - area, "and nothing beside it");
            }
            // The size it was, so what was drawn last is still there to be cleared.
            let last = [0, 0, 200, 160];
            let nothing = Batch::new;
            let p = drawn(screen, &mut pass, nothing(), nothing(), UNCUT, last);
            assert_eq!(p.all(BEHIND), EVERY, "nothing to draw draws nothing");
            assert_eq!(pass.drawn, (0, 0, 4));
            pass.destroy(&screen.gl);
        });
    }

    /// The same picture twice is the same bytes.
    #[test]
    fn a_picture_is_drawn_the_same_twice() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let mut once = || drawn(screen, &mut pass, two(true), Batch::new(), UNCUT, VIEW).0;
            assert!(once() == once());
            pass.destroy(&screen.gl);
        });
    }

    /// A view one pixel wider than the driver will smooth, which is how a driver's refusal is had
    /// from one that does not refuse.
    fn too_wide(gl: &glow::Context) -> [i32; 4] {
        let most = unsafe { gl.get_parameter_i32(glow::MAX_RENDERBUFFER_SIZE) };
        [0, 0, most + 1, SCREEN[1] as i32]
    }

    fn refused(screen: &Offscreen, pass: &mut Shared, onto: Option<glow::Framebuffer>) -> Picture {
        let gl = &screen.gl;
        unsafe {
            gl.bind_framebuffer(glow::FRAMEBUFFER, onto);
            gl.disable(glow::SCISSOR_TEST);
            gl.clear_color(0.2, 0.2, 0.2, 1.0);
            gl.clear(glow::COLOR_BUFFER_BIT);
        }
        let mut b = Batch::new();
        slab(&mut b, [-1.0, 1.0], [-1.0, 1.0], -0.5, UP, RED);
        slab(&mut b, [-1.0, 1.0], [-1.0, 1.0], 0.5, UP, BLUE);
        pass.pending_solid = Some(b);
        pass.pending_lines = Some(Batch::new());
        pass.paint(gl, onto, &AS_IT_IS, UNCUT, too_wide(gl));
        // The refusal itself, which is OpenGL's to report and this test's doing.
        while unsafe { gl.get_error() } != glow::NO_ERROR {}
        Picture(screen.pixels_of(onto).expect("no error but the refusal"))
    }

    /// **A driver that will not smooth still draws, with the near face in front**, against the
    /// window's own depth buffer.
    #[test]
    fn a_driver_that_will_not_smooth_still_draws() {
        on_a_screen(SCREEN, |screen| {
            assert!(
                has_depth(&screen.gl, None),
                "this screen was to have a depth buffer"
            );
            let mut pass = Shared::default();
            let p = refused(screen, &mut pass, None);
            assert!(
                pass.unsampled && pass.samples.is_none(),
                "the driver did not refuse"
            );
            assert_eq!(pass.error, None);
            assert_eq!(p.all([LIT, 0, 0]), EVERY);
            pass.destroy(&screen.gl);
        });
    }

    /// **And on a window with no depth buffer it says so and draws nothing**, rather than drawing
    /// the far side of a solid over the near one.
    #[test]
    fn a_window_with_no_depth_buffer_is_told() {
        on_a_screen(SCREEN, |screen| {
            let mut pass = Shared::default();
            let p = refused(screen, &mut pass, Some(no_depth(&screen.gl)));
            assert_eq!(
                pass.error.as_deref(),
                Some("the window has no depth buffer")
            );
            assert_eq!(p.all(BEHIND), EVERY);
            pass.destroy(&screen.gl);
        });
    }
}
