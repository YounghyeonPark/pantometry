'use strict';
// What the report must do when it is actually run.
//
//     node tools/report-check/check.js out1.html out2.html ...
//
// Every assertion here is about something that came out of the viewer, not about the HTML that
// went in. A string check cannot tell "the heatmap drew 2,834 cells" from "the heatmap threw on
// line 3 and the page is blank", and both of those have shipped from this repository before in
// other renderers.

const { load } = require('./harness.js');

let failures = 0;
let checks = 0;
let current = '';

function ok(cond, what, detail) {
  checks++;
  if (cond) return true;
  failures++;
  console.log('  FAIL  ' + what + (detail ? '\n          ' + detail : ''));
  return false;
}
function note(s) { console.log('        ' + s); }

// --- CIELAB, so the page's own colour table can be checked where it will be used ----------------
function lightness(r, g, b) {
  const lin = (c) => {
    c /= 255;
    return c <= 0.04045 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4);
  };
  const [R, G, B] = [lin(r), lin(g), lin(b)];
  const y = (0.2126729 * R + 0.7151522 * G + 0.0721750 * B) / 1.0000001;
  return y > 216 / 24389 ? 116 * Math.cbrt(y) - 16 : 24389 / 27 * y;
}

// --- which way is up ---------------------------------------------------------------------------
// The report's camera, run: its own `basis` and `project`, lifted out of the page and called with a
// camera this harness sets. z is up and the picture is right-handed, the application's
// `viewer_core::Camera` convention. The bodies view drew the mirror image with y up and the volume
// view drew y up the right way round, and nothing here could see either, because the stub counts
// calls and has no pixels to be upside down in.
//
// Everything is read through `project`, by a central difference at the framed centre: how far the
// page moves right, up and toward the eye per unit along each world axis. There the projection's
// gradient is exactly the rotation times `fo`, the focal scale at the pivot (the depth row is
// scaled by `fo` here to match), so the determinant of that matrix is `fo^3` for a right-handed
// picture and `-fo^3` for a mirror. The difference's
// error is O(h^2) on a rational function with unit-scale derivatives: 1e-8 at h = 1e-4, held here
// to 1e-6.
function checkCamera(r) {
  const scripts = [...r.html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map((x) => x[1]);
  const code = scripts[scripts.length - 1];
  const grab = (name) => {
    const m = code.match(new RegExp('\\nfunction ' + name + '\\([^)]*\\)\\{[\\s\\S]*?\\n\\}\\n'));
    return m ? m[0] : null;
  };
  const b = grab('basis'), p = grab('project');
  if (!ok(b && p, 'the page has the camera\'s basis and projection to run',
          'basis ' + !!b + ', project ' + !!p)) return;
  const cam = { az: 0, el: 0, dist: 2.5 };
  const lib = new Function('cam', b + p + 'return { basis: basis, project: project };')(cam);
  const W = 400, s = { c: [0, 0, 0], span: 1, fo: W * 0.6 }, fo = s.fo / cam.dist, h = 1e-4;
  // Rows: right, up, toward the eye. Columns: world x, y, z. The page's y runs down and `d` grows
  // away from the eye, so both are negated.
  const gradient = () => [0, 1, 2].map((k) => {
    const at = (t) => { const q = [0, 0, 0]; q[k] = t; return lib.project(q, s, W, W); };
    const a = at(h), z = at(-h);
    return [(a.x - z.x) / (2 * h), -(a.y - z.y) / (2 * h), -(a.d - z.d) / (2 * h) * fo];
  });
  const det = (g) => g[0][0] * (g[1][1] * g[2][2] - g[2][1] * g[1][2])
                   - g[1][0] * (g[0][1] * g[2][2] - g[2][1] * g[0][2])
                   + g[2][0] * (g[0][1] * g[1][2] - g[1][1] * g[0][2]);
  const half = Math.PI / 2;
  let worst = 0, sideways = 0, notUp = null;
  for (const az of [0, 0.7, -0.62, 1.9, Math.PI, -2.4]) {
    for (const el of [-half, -0.9, -0.4, 0, 0.4, 1.2, half]) {
      cam.az = az; cam.el = el;
      const g = gradient();
      worst = Math.max(worst, Math.abs(det(g) / (fo * fo * fo) - 1));
      // +z: never to the side, and up the page whenever the eye is off the poles.
      sideways = Math.max(sideways, Math.abs(g[2][0]) / fo);
      if (Math.abs(el) < half && !(g[2][1] > 0) && notUp === null) notUp = [az, el, g[2][1]];
      // The volume view reads `basis` directly: right x up must point at the eye, -fwd.
      const B = lib.basis(), x = B.right, u = B.up;
      const c = [x[1] * u[2] - x[2] * u[1], x[2] * u[0] - x[0] * u[2], x[0] * u[1] - x[1] * u[0]];
      worst = Math.max(worst, ...c.map((v, i) => Math.abs(v + B.fwd[i])));
    }
  }
  ok(worst < 1e-6, 'the picture is right-handed at 42 cameras, both poles among them',
     'worst departure ' + worst.toExponential(2));
  ok(sideways < 1e-6, 'and +z never runs across the page', 'it did by ' + sideways.toExponential(2));
  ok(notUp === null, 'and runs up it whenever the eye is off the poles', JSON.stringify(notUp));

  // The names: azimuth 0 and elevation 0 look from -y with x to the right; a positive elevation is
  // above, so the top of the scene is nearer the eye.
  cam.az = 0; cam.el = 0;
  let g = gradient();
  ok(Math.abs(g[0][0] / fo - 1) < 1e-6 && Math.abs(g[1][2] / fo + 1) < 1e-6,
     'azimuth 0, elevation 0 has x to the right and the eye at -y',
     'x right ' + (g[0][0] / fo) + ', y toward the eye ' + (g[1][2] / fo));
  cam.el = 0.4;
  g = gradient();
  ok(g[2][2] > 0, 'a positive elevation looks from above', '+z toward the eye by ' + g[2][2]);
}

// --- how big a ball is ---------------------------------------------------------------------------
// A body that says its radius is drawn at it. The page works the size out from the share `project`
// hands back; this works it out from two points: the centre, and the point one radius to the
// camera's right of it, which is at the centre's own depth. The distance between the two on the page
// is the radius, whatever the page's formula is. Read off the first drawing, before anything here has
// moved the camera, so the camera is the one the page starts with.
//
// Returns how many bodies were drawn at a size of their own, which is what the count below needs.
function checkBalls(r) {
  const scripts = [...r.html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map((x) => x[1]);
  const code = scripts[scripts.length - 1];
  const start = /\nvar cam = (\{[^}]*\})/.exec(code);
  const grab = (name) =>
    code.match(new RegExp('\\nfunction ' + name + '\\([^)]*\\)\\{[\\s\\S]*?\\n\\}\\n'))[0];
  const own = (cam) => new Function(grab('basis') + grab('focal') + grab('framed') + grab('project')
    + 'var cam = ' + cam + ', OPEN = cam; return { basis: basis, framed: framed, project: project };')();
  const run = JSON.parse(r.byId.run.textContent);
  let held = 0;
  for (const c of r.canvases) {
    if (c.dataset.kind !== 'scene') continue;
    const slot = c.dataset.slot;
    const p = run.frames[0].panels.find((q) => q.name === c.dataset.panel);
    if (!p || !p.q) continue;
    if (!ok(start, 'the page says what camera it starts with')) return held;
    const lib = own(start[1]);
    const right = lib.basis().right, rect = c.getBoundingClientRect();
    const s = lib.framed(p.b, rect.width, rect.height);
    const want = p.q.map((radius, i) => {
      const at = [0, 1, 2].map((k) => p.p[3 * i + k]);
      const rim = at.map((v, k) => v + radius * right[k]);
      const a = lib.project(at, s, rect.width, rect.height);
      const z = lib.project(rim, s, rect.width, rect.height);
      return { x: a.x, y: a.y, d: a.d, r: Math.hypot(z.x - a.x, z.y - a.y) };
    }).sort((a, z) => z.d - a.d);
    const drawn = c._ctx._seen.arcs.slice(-want.length);
    ok(drawn.length === want.length, slot + ': a circle for every ball',
       drawn.length + ' circles for ' + want.length);
    const off = Math.max(...want.map((q, i) => (drawn[i]
      ? Math.max(Math.abs(drawn[i][0] - q.x), Math.abs(drawn[i][1] - q.y),
                 Math.abs(drawn[i][2] - Math.max(1.5, q.r))) : Infinity)));
    ok(off < 1e-6, slot + ': every ball is drawn at its own size, where it is',
       'the worst is ' + off + ' px out');
    // A ball under a pixel and a half is drawn at that, as scene 41's are on their table: it says
    // where the ball is and nothing about its size, so it is not counted.
    held += want.filter((q) => q.r > 1.5).length;
  }
  return held;
}

// --- how much of the picture a scene fills -------------------------------------------------------
// The furthest corner of what a 3D view frames lands 0.85 of the way to the edge, when the page
// opens. Every view was drawn at one focal length and none of them reached 0.4 of the way up.
//
// The camera here is this file's own, written from the convention in `viewer_core::Camera` (azimuth
// 0.7, elevation 0.4, 2.5 spans away) and not lifted out of the page, and what it is held against is
// what was drawn:
//
// - bodies: their box is drawn as lines when it is a real wall, so the run is told that it is;
// - a volume: every sample is made the top of its scale but one, so each ray that meets the box
//   leaves the background, and the lit part of the image is the box's outline. It is read to a
//   pixel of a buffer about 150 high, at both of the sizes a volume is drawn at;
// - paths and solids have no box to draw, and the furthest vertex is only ever inside it: held to
//   the edge and not to 0.85.
//
// Counts what it held into `fitted`, by kind of view.
const LOOK = (() => {
  const ca = Math.cos(0.7), sa = Math.sin(0.7), ce = Math.cos(0.4), se = Math.sin(0.4);
  return { right: [ca, -sa, 0], up: [se * sa, se * ca, ce], fwd: [ce * sa, ce * ca, -se], dist: 2.5 };
})();
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
// Where a point in the box's own frame lands, as shares of a half picture right and up of the middle,
// when the box's furthest corner is at 0.85.
function placer(b, w, h) {
  const e = [0, 1, 2].map((k) => b[k + 3] - b[k]), span = Math.max(...e);
  const plain = (q) => {
    const n = q.map((v, k) => (v - (b[k] + b[k + 3]) / 2) / span);
    const d = dot(LOOK.fwd, n) + LOOK.dist;
    return [dot(LOOK.right, n) / d / (w / 2), dot(LOOK.up, n) / d / (h / 2)];
  };
  const corners = [];
  for (let i = 0; i < 8; i++) corners.push([0, 1, 2].map((k) => b[k + ((i >> k) & 1 ? 3 : 0)]));
  const most = Math.max(...corners.map(plain).flat().map(Math.abs));
  const place = (q) => plain(q).map((v) => 0.85 * v / most);
  place.corners = corners;
  return place;
}
// How far the box reaches right, left, up and down of the middle.
function reach(b, w, h) {
  const place = placer(b, w, h), at = place.corners.map(place);
  const side = (f) => Math.max(...at.map(f));
  return [side((q) => q[0]), side((q) => -q[0]), side((q) => q[1]), side((q) => -q[1])];
}
function checkFit(path) {
  // A strip along x is the one box here that is held by the picture's width: every other scene CI
  // runs meets the top or the bottom first, and a fit that forgot the width passed them all.
  const filled = (strip) => (run) => {
    for (const f of run.frames) {
      for (const p of f.panels) {
        if (strip && p.kind === 'points') p.b = [0, 0, 0, 1, 0.02, 0.02];
        if (strip && p.kind === 'field' && p.nz > 1) p.e = [0, 0, 0, 1, 0.02, 0.02];
        if (p.kind === 'points') p.boxed = true;
        if (p.kind === 'field' && p.nz > 1) {
          const mid = (p.nz >> 1) * p.nx * p.ny + (p.ny >> 1) * p.nx + (p.nx >> 1);
          p.v = p.v.map((_, i) => (i === mid ? 0 : 1));
        }
      }
    }
  };
  // The last page is one whose raycasts cost a second each, so it plays rough.
  for (const [rough, strip] of [[false, false], [false, true], [true, false]]) {
    const r = load(path, { edit: filled(strip), slow: rough ? 1000 : 0 });
    const run = JSON.parse(r.byId.run.textContent);
    if (rough) {
      if (run.frames.length < 2) break;
      r.step(1);
    }
    let volumes = 0;
    for (const c of r.canvases) {
      const p = run.frames[0].panels.find((q) => q.name === c.dataset.panel);
      const slot = c.dataset.slot, w = parseFloat(c.clientWidth), h = parseFloat(c.style.height);
      if (c.dataset.kind === 'volume') {
        const image = r.images.filter((i) => i.slot === slot).pop();
        if (!ok(image, slot + ': the raycast handed over an image')) continue;
        const small = image.width * image.height < 12000;
        ok(small === rough, slot + ': a volume is drawn ' + (rough ? 'rough' : 'in full') + ' '
           + (rough ? 'while its run cannot keep up' : 'when the page opens'),
           'the buffer was ' + image.width + ' by ' + image.height);
        // The whole picture above the colour bar, or a wide box is fitted to a narrower one.
        const ph = h - 34;
        let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
        for (let j = 0; j < image.height; j++) {
          for (let i = 0; i < image.width; i++) {
            const at = 4 * (j * image.width + i);
            if (image.data[at] === 10 && image.data[at + 1] === 14 && image.data[at + 2] === 19) continue;
            x0 = Math.min(x0, i); x1 = Math.max(x1, i + 1);
            y0 = Math.min(y0, j); y1 = Math.max(y1, j + 1);
          }
        }
        const got = [2 * x1 / image.width - 1, 1 - 2 * x0 / image.width,
                     1 - 2 * y0 / image.height, 2 * y1 / image.height - 1];
        const want = reach(p.e, w, ph);
        // A corner is a point, and the rays either side of it miss it: up to two pixels short.
        const slack = [4 / image.width, 4 / image.width, 4 / image.height, 4 / image.height];
        const out = got.map((v, k) => Math.abs(v - want[k]) / slack[k]);
        ok(Math.max(...out) <= 1, slot + ': the volume fills its picture' + (rough ? ', drawn rough' : ''),
           'right, left, up, down: drawn ' + got.map((v) => v.toFixed(3)) + ', wanted '
           + want.map((v) => v.toFixed(3)));
        volumes++; fitted.volume++;
        // The designed outline lands on the render: each end of each edge, where this camera puts it.
        const des = (run.design || {})[c.dataset.panel];
        if (des && des.e && !rough && !strip) {
          const place = placer(p.e, w, ph), lines = c._ctx._seen.lines;
          const off = Math.max(...des.e.map((v, k) => {
            const q = place([0, 1, 2].map((a) => des.p[3 * v + a]));
            return lines[k] ? Math.max(Math.abs(lines[k][0] - w / 2 * (1 + q[0])),
                                       Math.abs(lines[k][1] - ph / 2 * (1 - q[1]))) : Infinity;
          }));
          ok(off < 1e-6, slot + ': the designed outline is where the cells are',
             'the worst end is ' + off + ' px out');
        }
      } else if (c.dataset.kind === 'scene' && !rough) {
        const lines = c._ctx._seen.lines;
        const got = [Math.max(...lines.map((q) => q[0])) / (w / 2) - 1,
                     1 - Math.min(...lines.map((q) => q[0])) / (w / 2),
                     1 - Math.min(...lines.map((q) => q[1])) / (h / 2),
                     Math.max(...lines.map((q) => q[1])) / (h / 2) - 1];
        const want = reach(p.b, w, h);
        ok(Math.max(...got.map((v, k) => Math.abs(v - want[k]))) < 1e-9,
           slot + ': the box round the bodies fills its picture',
           'right, left, up, down: drawn ' + got + ', wanted ' + want);
        fitted.scene++;
      } else if ((c.dataset.kind === 'layout' || c.dataset.kind === 'solid') && !rough && !strip) {
        const far = Math.max(...c._ctx._seen.lines.map((q) =>
          Math.max(Math.abs(q[0] / (w / 2) - 1), Math.abs(q[1] / (h / 2) - 1))));
        ok(far > 0.4 && far <= 0.85 + 1e-9, slot + ': what is drawn fills its picture',
           'the furthest vertex is ' + far.toFixed(3) + ' of the way to the edge');
        fitted[c.dataset.kind]++;
      }
    }
    // Stopping puts the picture back, and so does saving it while it plays.
    if (rough && volumes) {
      const all = r.canvases.filter((c) => c.dataset.kind === 'volume').map((c) => c.dataset.slot);
      // What was drawn by one thing done and by nothing before it: a full picture left by the last
      // question would answer this one.
      const drawn = (doing) => {
        r.images.length = 0;
        doing();
        return all.map((slot) => {
          const i = r.images.filter((q) => q.slot === slot).pop();
          return i ? (i.width * i.height > 40000 ? 'full' : i.width * i.height > 12000 ? 'half' : 'rough')
            : 'none';
        });
      };
      const each = (got, want) => got.every((q) => q === want);
      const play = () => r.byId.play.onclick();
      let got = drawn(play);
      ok(each(got, 'full'), 'pausing draws every volume in full', got.join(' '));
      play();
      got = drawn(() => r.step(1));
      ok(each(got, 'rough'), 'and playing again draws them rough', got.join(' '));
      got = drawn(() => r.savePng(all[0]));
      ok(got[0] === 'full' && each(got.slice(1), 'none'),
         all[0] + ': a saved figure is at full quality while the run plays rough', got.join(' '));
      // A cost is what it would be at full quality. Taken as it was, a rough drawing looks cheap, the
      // next is finer and too dear, and the picture flickers between the two for the whole run.
      r.scroll(all.slice(0, 1));
      r.slow = 160;
      r.step(2);
      const steady = new Set();
      for (let i = 0; i < 6; i++) steady.add(drawn(() => r.step(1))[0]);
      ok(steady.size === 1 && steady.has('rough'), 'and it is as rough on every tick',
         [...steady].join(' '));
      // The first drawing is the slowest, so a run judged by it alone would stay rough for good.
      r.slow = 0.01;
      r.scroll(all);
      r.step(3);
      got = drawn(() => r.step(1));
      ok(each(got, 'full'), 'a run that has caught up is drawn in full while it plays', got.join(' '));
    }
  }
}

// --- what is off the screen is not drawn ---------------------------------------------------------
function checkSkips(path) {
  const r = load(path);
  const work = (c) => Object.values(c._ctx._calls).reduce((a, b) => a + b, 0);
  const slots = r.canvases.map((c) => c.dataset.slot);
  // Drawn once when the page opens, all of them, before the browser has said what is on the screen.
  ok(r.canvases.every((c) => work(c) > 0), 'every view is drawn when the page opens');
  r.scroll(slots.slice(0, 1));
  let was = r.canvases.map(work);
  r.press('End');
  let now = r.canvases.map(work);
  ok(now[0] > was[0], slots[0] + ': the view on the screen is drawn when the frame moves');
  ok(now.every((n, i) => i === 0 || n === was[i]), 'and no view off it is',
     slots.filter((_, i) => i > 0 && now[i] !== was[i]).join(', '));
  if (slots.length > 1) {
    was = now;
    r.scroll(slots.slice(1, 2));
    now = r.canvases.map(work);
    ok(now[1] > was[1], slots[1] + ': a view that missed a frame is drawn when it is scrolled to');
    ok(now[0] === was[0], slots[0] + ': and one that missed nothing is not');
    r.press('Home');
    was = r.canvases.map(work);
    r.print();
    now = r.canvases.map(work);
    ok(now[0] > was[0] && now.slice(2).every((n, i) => n > was[i + 2]),
       'printing draws every view that missed a frame');
    was = now;
    r.press('End');
    now = r.canvases.map(work);
    ok(now[0] === was[0], 'and after it what is off the screen is left alone again');
  }
}

let balls = 0;
const fitted = { scene: 0, volume: 0, layout: 0, solid: 0 };

function checkReport(path) {
  current = path;
  console.log('\n=== ' + path);
  let r;
  try {
    r = load(path);
  } catch (e) {
    failures++;
    console.log('  FAIL  the viewer did not run: ' + e.message);
    return;
  }
  checkCamera(r);
  balls += checkBalls(r);
  checkFit(path);
  checkSkips(path);

  // --- the colour table that reached the page -------------------------------------------------
  const maps = JSON.parse(r.byId.maps.textContent);
  ok(maps.seq && maps.seq.length === 256 * 6, 'the sequential table is 256 entries',
     'got ' + (maps.seq || '').length + ' hex characters');
  ok(maps.div && maps.div.length === 256 * 6, 'the diverging table is 256 entries');
  let back = 0;
  let prev = -1;
  for (let i = 0; i < 256; i++) {
    const L = lightness(parseInt(maps.seq.substr(6 * i, 2), 16),
                        parseInt(maps.seq.substr(6 * i + 2, 2), 16),
                        parseInt(maps.seq.substr(6 * i + 4, 2), 16));
    if (prev >= 0 && L < prev - 0.1) back++;
    prev = L;
  }
  ok(back === 0, 'no step of the sequential scale is darker than the one below it',
     back + ' of 255 steps run backwards, which is what the four-stop ramp did');

  // --- the designed outline, over the cells it became --------------------------------------------
  //
  // The report draws a wireframe of the shape the scene designed over its volume render, which is
  // the only picture that *shows* the rasterisation loss instead of printing it. It is drawn with
  // `moveTo`/`lineTo` per edge, so the count is the assertion: a report whose run carries a design
  // must issue at least one line per edge in the volume view, and a report that carries none must
  // issue none from this.
  //
  // A count and not a pixel, because the overlay is projected through the raycast's own camera
  // inverted -- a check that it drew *somewhere* would pass with every edge off the canvas. The
  // caption assertion below is what says the picture claims to have one.
  const run = JSON.parse(r.byId.run.textContent);
  const design = run.design || {};
  for (const c of r.canvases) {
    if (c.dataset.kind !== 'volume') continue;
    const d = design[c.dataset.panel];
    const lines = c._ctx ? c._ctx._calls.moveTo : 0;
    if (d && d.e) {
      const edges = d.e.length / 2;
      ok(lines >= edges, c.dataset.slot + ': the designed outline was drawn',
         edges + ' edges in the run, ' + lines + ' line starts on the canvas');
      const cap = r.byId['cap-' + c.dataset.slot];
      ok(cap && /designed/.test(cap.textContent),
         c.dataset.slot + ': the caption says what the outline is',
         cap ? cap.textContent : '(no caption)');
    } else if (d) {
      const cap = r.byId['cap-' + c.dataset.slot];
      ok(cap && /not drawn/.test(cap.textContent),
         c.dataset.slot + ': an outline too big to draw says so',
         cap ? cap.textContent : '(no caption)');
    }
  }

  // --- every view drew something ----------------------------------------------------------------
  const slots = r.canvases.map((c) => c.dataset.slot);
  ok(slots.length > 0, 'the page has at least one view');

  // How many frames the run holds, read off the clock the page itself draws. Two checks below ask
  // what stepping does, and a run of one frame answers them the other way round -- see each.
  const total = (/frame \d+ \/ (\d+)/.exec(r.byId.tick.textContent) || [, '0'])[1] | 0;
  ok(total > 0, 'the clock says how many frames there are', r.byId.tick.textContent);
  for (const c of r.canvases) {
    const slot = c.dataset.slot;
    const ctx = c._ctx;
    if (!ok(ctx, slot + ': the view asked for a drawing context')) continue;
    const drew = ctx._calls.fillRect + ctx._calls.drawImage + ctx._calls.stroke + ctx._calls.fill;
    ok(drew > 2, slot + ': the view drew something',
       'fillRect ' + ctx._calls.fillRect + ', drawImage ' + ctx._calls.drawImage
       + ', stroke ' + ctx._calls.stroke);
    // The backing store must follow the element, not a number baked into the markup: the report
    // ships width="1400" and the element is 1148 CSS pixels wide.
    ok(c.width !== 1400 || c.clientWidth === 1400,
       slot + ': the canvas was sized from the element and not from the markup',
       'canvas.width is still ' + c.width + ' for a ' + c.clientWidth + ' px element');
    ok(r.caption(slot).length > 10, slot + ': the view wrote a caption',
       JSON.stringify(r.caption(slot)));
  }

  // --- numbers on the page ------------------------------------------------------------------------
  for (const c of r.canvases) {
    const slot = c.dataset.slot;
    const kind = c.dataset.kind;
    const text = (c._ctx ? c._ctx._seen.text : []).join(' | ');
    if (kind === 'heatmap' || kind === 'slices' || kind === 'profile') {
      // Ticks are bare numbers and the unit is named once on the axis — "x / mm" — so this looks
      // for the unit token wherever it is, not for a unit glued to every tick. An axis whose
      // extent collapsed to nothing says "cell index" instead, and that is also an answer.
      ok(/(^|[\s/])(nm|µm|mm|m)\b/.test(text) || /cell index/.test(text),
         slot + ': a spatial axis is labelled in real units',
         'the labels drawn were ' + JSON.stringify((c._ctx ? c._ctx._seen.text : []).slice(0, 14)));
    }
    if (kind === 'heatmap' || kind === 'slices' || kind === 'volume'
        || kind === 'scene' || kind === 'layout') {
      // The colour bar draws at least three tick labels plus the unit.
      const labels = (c._ctx ? c._ctx._seen.text : []).length;
      ok(labels >= 3, slot + ': the view drew a colour bar with numbers on it',
         labels + ' text runs in total');
    }
    if (kind === 'series') {
      const t = c._ctx ? c._ctx._seen.text : [];
      const numeric = t.filter((s) => /^-?[\d.]/.test(s) || /e[+-]?\d/.test(s));
      ok(numeric.length >= 6, slot + ': the scalar chart has axis numbers',
         'only ' + numeric.length + ' numeric labels: ' + JSON.stringify(t.slice(0, 10)));
    }
  }

  // --- taking a figure away ------------------------------------------------------------------
  // A report ends up in a document. Without this the only way to get a figure out of one was a
  // screenshot at whatever size the window happened to be.
  for (const c of r.canvases) {
    const slot = c.dataset.slot;
    const a = r.savePng(slot);
    if (!ok(a, slot + ': the PNG button produced a download')) continue;
    ok(/^data:image\/png/.test(a.href || ''), slot + ': and it is a data URL, not a fetch',
       'href was ' + JSON.stringify((a.href || '').slice(0, 40)));
    ok(/\.png$/.test(a.download || ''), slot + ': with a .png filename',
       'filename was ' + JSON.stringify(a.download));
  }

  // --- pointing at things ---------------------------------------------------------------------
  for (const c of r.canvases) {
    const slot = c.dataset.slot;
    if (!['heatmap', 'slices', 'profile', 'scene', 'series'].includes(c.dataset.kind)) continue;
    // The element is 1148 CSS pixels wide in the stub; aim at the middle of it.
    const rect = c.getBoundingClientRect();
    let aims = [[0.5, 0.5], [0.4, 0.45], [0.6, 0.55], [0.5, 0.35], [0.35, 0.6]]
      .map(([fx, fy]) => [rect.width * fx, rect.height * fy]);
    if (c.dataset.kind === 'scene') {
      // **At the bodies, and at every one of them.** Five points in the middle found one because
      // a body with no size was a disc 148 pixels in radius: four satellites covered the view.
      const p = run.frames[0].panels.find((q) => q.name === c.dataset.panel);
      aims = c._ctx._seen.arcs.slice(-p.v.length);
      ok(aims.length === p.v.length && aims.every((q) => r.hover(slot, q[0], q[1]).length > 0),
         slot + ': every body answers where it is drawn');
      if (!p.q) {
        const most = Math.max(...aims.map((q) => q[2]));
        // Seven pixels at the middle of the picture; the nearest corner of the box is at two thirds
        // of that distance or more.
        ok(most <= 7 / 0.65, slot + ': a body with no size is a mark and hides nothing',
           'the largest is ' + most.toFixed(1) + ' px in radius');
      }
    }
    let got = '';
    for (const [x, y] of aims) {
      got = r.hover(slot, x, y);
      if (got) break;
    }
    ok(got.length > 0, slot + ': hovering reads a value back',
       'the readout stayed empty over ' + aims.length + ' points');
  }

  // --- the animation runs, and how fast --------------------------------------------------------
  // **Before the transport checks, not after.** Pressing a key pauses playback — that is what a
  // reader wants and it is also what made the first version of this measurement vacuous: every
  // report reported a median frame time of 0.0 ms, because by then the loop was paused and
  // `step` was timing an early return. The frame counter is asserted to have moved, so a future
  // change that pauses here fails instead of reporting a very fast nothing.
  // With three views on the screen, which is as many as a window shows: a page of thirteen was
  // timed drawing all of them, and the page does not do that any more.
  r.scroll(slots.slice(0, 3));
  const seen = new Set([r.byId.tick.textContent]);
  const times = [];
  for (let i = 0; i < 12; i++) {
    const one = r.step(1);
    if (!one.length) break;
    times.push(one[0]);
    seen.add(r.byId.tick.textContent);
  }
  ok(times.length === 12, 'the loop kept scheduling for twelve frames',
     'it stopped after ' + times.length);
  // Distinct ticks, not "the tick differs from the first one": twelve steps of a twelve-frame run
  // wrap exactly back to where they started, and comparing the ends said the loop had not moved.
  // **A run of one frame has nowhere to advance to**, and this asserted that every run does.
  // It went unnoticed because CI points this checker at scenes, and the shipped scenes all run
  // for a dozen frames or more; the first example to write a report is what found it. The
  // question is still worth asking of a one-frame page -- it is the opposite question.
  if (total > 1) {
    ok(seen.size > 1, 'the loop actually advanced the frame while timing',
       'the tick never changed, so the times below measure an early return');
  } else {
    ok(seen.size === 1, 'a one-frame run stays on its one frame while the loop times it',
       'the tick moved through ' + seen.size + ' values and there is only one frame');
  }
  if (times.length) {
    const sorted = times.slice().sort((a, b) => a - b);
    const median = sorted[sorted.length >> 1];
    note('median frame ' + median.toFixed(1) + ' ms, worst ' + sorted[sorted.length - 1].toFixed(1)
         + ' ms, with ' + Math.min(3, slots.length) + ' of ' + slots.length + ' view(s) on the screen');
    // 62 ms is the loop's own interval at 1x. A frame that takes longer than that cannot keep up
    // with its own clock, and this stub does no compositing, so a browser has strictly less room.
    ok(median < 62, 'a frame is drawn inside the interval the loop asks for',
       'median ' + median.toFixed(1) + ' ms against a 62 ms budget');
  }

  // --- dragging a 3D view, and a display that is not 1x ------------------------------------------
  r.scroll(slots);
  const spin = r.canvases.find((c) => ['scene', 'volume', 'layout'].includes(c.dataset.kind));
  if (spin) {
    const listeners = spin._listeners;
    const before = spin._ctx._calls.fillRect + spin._ctx._calls.drawImage;
    (listeners.pointerdown || []).forEach((f) => f({ clientX: 100, clientY: 100, pointerId: 1 }));
    (listeners.pointermove || []).forEach((f) => f({ clientX: 160, clientY: 130, pointerId: 1 }));
    (listeners.pointerup || []).forEach((f) => f({ pointerId: 1 }));
    const after = spin._ctx._calls.fillRect + spin._ctx._calls.drawImage;
    ok(after > before, spin.dataset.slot + ': dragging redrew the view',
       'the camera moved and nothing was painted');
  }

  // A high-DPI display gets a bigger backing store, not a blurrier one. The report ships
  // `width="1400"`; a viewer that ignores the device pixel ratio hands a 2x screen half the
  // resolution it can show, and draws 13 px labels at about 10.
  const hi = load(path, { dpr: 2 });
  for (const c of hi.canvases) {
    const one = r.canvases.find((q) => q.dataset.slot === c.dataset.slot);
    ok(c.width === one.width * 2, c.dataset.slot + ': a 2x display gets a 2x backing store',
       'it is ' + c.width + ' wide at dpr 2 and ' + one.width + ' at dpr 1');
    ok((c.style.height || '') === (one.style.height || ''),
       c.dataset.slot + ': and the same size on the page',
       'CSS height went from ' + one.style.height + ' to ' + c.style.height);
  }

  // --- the transport ----------------------------------------------------------------------------
  const before = r.byId.tick.textContent;
  r.press('ArrowRight');
  const after = r.byId.tick.textContent;
  if (total > 1) {
    ok(before !== after, 'the right arrow advances a frame',
       'the tick said ' + JSON.stringify(before) + ' both times');
  } else {
    // Not a skip. A transport that runs off the end of a one-frame run is a transport that would
    // index past the array on any run, and the clock is where that shows.
    ok(before === after && /frame 1 \/ 1/.test(after),
       'the right arrow stays put on a run of one frame',
       'the tick went from ' + JSON.stringify(before) + ' to ' + JSON.stringify(after));
  }
  r.press('Home');
  ok(/frame 1 \//.test(r.byId.tick.textContent), 'Home returns to the first frame',
     r.byId.tick.textContent);

}

const paths = process.argv.slice(2);
if (!paths.length) {
  console.error('usage: node check.js <report.html> [...]');
  process.exit(2);
}
paths.forEach(checkReport);
note(balls + ' balls held to their size');
note(Object.entries(fitted).map(([k, n]) => n + ' ' + k).join(', ')
     + ' views held to how much of the picture they fill');
// The check above is conditional on a run whose bodies say how big they are. CI passes one and says
// so with this, so that dropping the scene from its list fails instead of checking nothing.
if (process.env.REPORT_CHECK_BALLS) {
  ok(balls > 0, 'some report given here has balls that say their size', 'none of '
     + paths.length + ' did');
  // The same for each kind of 3D view: two of the four were in no report CI gave this.
  for (const [k, n] of Object.entries(fitted)) {
    ok(n > 0, 'some report given here has a ' + k + ' view to hold', 'none of ' + paths.length + ' did');
  }
}

console.log('\n' + checks + ' checks, ' + failures + ' failed');
process.exit(failures ? 1 : 0);
