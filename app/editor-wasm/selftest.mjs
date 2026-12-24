// The browser path, exercised without a browser.
//
// `runtime/viewer` learned this once already: a window nobody can photograph proves the program
// did not panic, which is a much weaker claim than it looks. A page nobody clicks is the same
// claim again. This module imports nothing — no wasm-bindgen, no environment — so any host can
// instantiate it, and Node is a host. What runs below is exactly what the page runs: the same
// bytes, the same exports, the same length-prefixed contract.
//
//   cargo build --release -p editor-wasm --target wasm32-unknown-unknown
//   node editor-wasm/selftest.mjs
//
// Runs every claim and exits non-zero if any failed, so it can be a gate step rather than a thing
// to read -- and it is one now, in the app gate and in CI's `the app` job. For twenty days before
// that it was neither, and it was failing.

import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { spawnSync } from 'node:child_process';

const here = dirname(fileURLToPath(import.meta.url));
const wasmPath = join(here, '..', 'target', 'wasm32-unknown-unknown', 'release', 'editor_wasm.wasm');

const { instance } = await WebAssembly.instantiate(readFileSync(wasmPath), {});
const w = instance.exports;
const mem = w.memory;
const enc = new TextEncoder(), dec = new TextDecoder();

function take(ptr) {
  const len = new DataView(mem.buffer).getUint32(ptr, true);
  const body = dec.decode(new Uint8Array(mem.buffer, ptr + 4, len));
  w.pantometry_free(ptr, len + 4);
  return JSON.parse(body);
}
function call(fn, str) {
  const bytes = enc.encode(str);
  const ptr = w.pantometry_alloc(bytes.length);
  new Uint8Array(mem.buffer, ptr, bytes.length).set(bytes);
  const out = take(fn(ptr, bytes.length));
  w.pantometry_free(ptr, bytes.length);
  return out;
}

let failures = 0;
function ok(claim, condition, detail = '') {
  if (condition) { console.log(`  ok    ${claim}`); }
  else { console.log(`  FAIL  ${claim}${detail ? ' — ' + detail : ''}`); failures++; }
}

const HOT = JSON.stringify({
  title: 'a block hot enough to glow',
  duration_s: 2.0, frames: 4,
  domains: [{
    kind: 'block', name: 'block', cells: [6, 6, 6], cell_mm: 5.0,
    initial_c: 1200.0, hot_spot: { at: [3, 3, 3], above_k: 400.0 },
  }],
});

console.log('the browser path, in a host that is not a browser');

// A scene checks, and its geometry comes back for the page to wireframe.
const checked = call(w.pantometry_check, HOT);
ok('a valid scene checks clean', !checked.error, checked.error);
ok('the summary names the scene', (checked.summary || '').includes('hot enough to glow'));
ok('one placed box comes back', checked.boxes.length === 1);
ok('the box has eight corners', checked.boxes[0].corners.length === 8);
ok('the bounds are finite', Array.isArray(checked.bounds) && checked.bounds.every(Number.isFinite));

// A bad scene is an error with a position, not a crash.
const bad = call(w.pantometry_check, '{ "title": ');
ok('a truncated scene reports line:column', /^1:/.test(bad.error || ''), bad.error);

// A scene that did not check must not be runnable off the back of the stored text: the module
// refuses with the check's own message rather than deriving a second, worse one. This ordering
// -- check something bad, then press run -- is what a page with a missing guard would do, and
// it is how this claim came to be here.
const refused = take(w.pantometry_run());
ok('run refuses a scene that did not check', /^1:/.test(refused.error || ''), refused.error);

// **An empty canvas says why it is empty**, in all three of its cases. The page asks
// `editor_core::nothing_to_draw` the same two questions the desktop does, and until this file ran
// in the gate that call was compiled and never executed: a sabotage there would have passed
// everything. The three sentences are written out here rather than shared, so a change to one
// arrives as a failure to read rather than as agreement with itself.
const DRAW = JSON.stringify({ aspect: 1.6, frame: 0, fit: true });
const unchecked = call(w.pantometry_draw, DRAW);
ok('an empty canvas says a scene that does not check does not',
   (unchecked.empty || '').includes('the scene does not check'), unchecked.empty);
const NETWORK = readFileSync(
  join(here, '..', 'pantometry-world', 'scenes', '11-motor-thermal-network.json'), 'utf8');
call(w.pantometry_check, NETWORK);
const unrun = call(w.pantometry_draw, DRAW);
ok('and one that has not run that it has not',
   (unrun.empty || '').includes('until it runs'), unrun.empty);
take(w.pantometry_run());
// **And one that ran and reports readings is not empty at all**: it is its readings against
// time, as strokes and text in the canvas's pixels, which is `editor_core::chart` — the same
// call the desktop paints. Held to the run: a legend entry for every reading, and a stroke
// that stays inside the canvas it was asked for.
const CHART = JSON.stringify({ aspect: 1.6, frame: 0, fit: true, width: 800, height: 500 });
const readings = call(w.pantometry_draw, CHART);
ok('and one that ran and reports readings is drawn as them, not as a sentence',
   !!readings.chart && !readings.empty, JSON.stringify(readings).slice(0, 200));
const legends = new Set((readings.chart?.texts || []).map(t => t[1]));
const named = (readings.readings || []).map(r => `${r.domain} ${r.label}`);
ok('with a legend entry for every reading the run reports',
   named.length > 0 && named.every(n => legends.has(n)),
   `${named.filter(n => !legends.has(n)).join(', ') || 'no readings named'}`);
const inside = (readings.chart?.strokes || []).every(([pts]) =>
  pts.every(([x, y]) => x >= 0 && x <= 800 && y >= 0 && y <= 500));
ok('and every stroke inside the canvas it was asked for', inside);
const logged = call(w.pantometry_draw, JSON.stringify({ ...JSON.parse(CHART), log: true }));
ok('and asked for log axes, it says so',
   (logged.chart?.texts || []).some(t => t[1].endsWith('(log)')));
ok('and a thermal network has no discs', (readings.chart?.discs || []).length === 0);

// **A compartment model is drawn as its body above the chart**: a disc per compartment and
// depot from `editor_core::diagram`, the same call the desktop paints. Held to the scene and the
// frame: as many discs as the scene has compartments and depots, inside the canvas, each
// compartment named, and a filled disc for every concentration the frame has above zero.
const TABLET = readFileSync(
  join(here, '..', 'pantometry-world', 'scenes', '34-a-tablet-that-meets-the-liver-first.json'),
  'utf8');
const tablet = JSON.parse(TABLET).domains[0];
call(w.pantometry_check, TABLET);
take(w.pantometry_run());
const BODY = JSON.stringify({ aspect: 1.6, frame: 40, fit: true, width: 800, height: 600 });
const body = call(w.pantometry_draw, BODY);
const discs = body.chart?.discs || [];
ok('a compartment model is drawn as a disc per compartment and depot',
   discs.length === tablet.volumes.length + tablet.depots.length,
   `${discs.length} discs for ${tablet.volumes.length} + ${tablet.depots.length}`);
ok('every disc inside the canvas',
   discs.every(([[x, y], r]) => r > 0 && x - r >= 0 && x + r <= 800 && y - r >= 0 && y + r <= 600));
const bodyTexts = new Set((body.chart?.texts || []).map(t => t[1]));
ok('every compartment named', tablet.volumes.every(c => bodyTexts.has(c.label)),
   tablet.volumes.map(c => c.label).filter(l => !bodyTexts.has(l)).join(', '));
const positive = (body.readings || []).filter(r => r.unit === 'mg/L' && r.value > 0).length;
const filled = discs.filter(([, , fill]) => typeof fill === 'string').length;
ok('and a filled disc for every concentration above zero',
   positive === tablet.volumes.length && filled === positive, `${filled} filled, ${positive} positive`);
// And a head on every vessel that carries drug: a three-point stroke in the diagram's FLOW colour
// for every flow the frame reads as not zero, each vessel's own reading.
const flowing = (body.readings || []).filter(r => r.unit === 'mg/h' && r.value !== 0).length;
const headed = (body.chart?.strokes || [])
  .filter(([points, colour]) => colour === '#d66028' && points.length === 3).length;
ok('and a head on every vessel that carries drug',
   flowing === tablet.perfusions.length && headed === flowing, `${headed} heads, ${flowing} flows`);

// The run is the CLI's run.
call(w.pantometry_check, HOT);
const ran = take(w.pantometry_run());
ok('the scene runs', !ran.error, ran.error);
ok('it produced its frames', ran.frames === 5, `got ${ran.frames}`);

// The draw call hands back primitives with every colour resolved.
const drawn = call(w.pantometry_draw, JSON.stringify({
  azimuth: 0.7, elevation: 0.4, distance: 2.5, scale: 1.0,
  aspect: 1.6, frame: 0, fit: true,
}));
ok('the wireframe has twelve edges per box', drawn.lines.length === 12);
ok('the field became cells to paint', drawn.dots.length > 100, `${drawn.dots.length} dots`);
ok('every coordinate is finite', drawn.dots.every(d => Number.isFinite(d[0]) && Number.isFinite(d[1])));
ok('the camera came back fitted', Number.isFinite(drawn.camera.scale) && drawn.camera.scale > 0);

// **A run belongs to the text it ran.** Another scene checked after it is that scene's outline and
// none of the old one's cells, readings or clock.
call(w.pantometry_check, NETWORK);
const replaced = call(w.pantometry_draw, DRAW);
ok('checking another scene lets go of the run of the last one', !!replaced.empty && !replaced.dots,
   JSON.stringify(replaced).slice(0, 200));

// And the colour is Planck's, not a palette: a 1473 K block is orange, so across the cells the
// red channel dominates the blue. This is the claim the whole colour module exists for, checked
// through the boundary the page actually uses.
ok('the canvas says the colour is computed',
   (drawn.notes || []).some(n => n.includes("Planck's")), JSON.stringify(drawn.notes));
const channels = drawn.dots
  .map(d => /rgba\((\d+),(\d+),(\d+)/.exec(d[3]))
  .filter(Boolean)
  .map(m => [+m[1], +m[2], +m[3]]);
ok('the cells carry rgba colours', channels.length > 100);
const reddest = channels.filter(c => c[0] > 8);
ok('a glowing block runs red over blue',
   reddest.length > 0 && reddest.every(c => c[0] >= c[2]),
   `${reddest.length} lit cells`);

// A cool scene must NOT claim a computed colour — the fallback is the honest half.
const COOL = HOT.replace('"initial_c":1200', '"initial_c":20').replace('"initial_c": 1200', '"initial_c": 20');
call(w.pantometry_check, COOL);
take(w.pantometry_run());
const cool = call(w.pantometry_draw, JSON.stringify({ aspect: 1.6, frame: 0, fit: true }));
ok('a cool field says it is false colour',
   (cool.notes || []).some(n => n.includes('false colour')), JSON.stringify(cool.notes));
ok('and a block with one field offers nothing to colour it by',
   Array.isArray(cool.colourings) && cool.colourings.length === 0, JSON.stringify(cool.colourings));

// --- colour by, which the native editor's inspector offers and this page offers in its header ---
// Scene 38's strip is held on rollers and pulled evenly on one face, so its stress is the same in
// every element while its displacement grows along it. That is the check: coloured by its stress,
// the strip is its 12 x 3 x 1 elements in one colour; coloured by its own field, its 13 x 4 x 2
// nodes in many. A page that drew the panel whatever it was asked would pass neither half.
const STRIP = readFileSync(
  join(here, '..', 'pantometry-world', 'scenes', '38-a-rubber-strip-pulled-far.json'), 'utf8');
ok('the strip checks', !call(w.pantometry_check, STRIP).error);
ok('and runs', !take(w.pantometry_run()).error);
const stripDraw = by => call(w.pantometry_draw, JSON.stringify({
  aspect: 1.6, frame: 99, fit: true, ...(by === undefined ? {} : { colour_by: by }),
}));
const colours = d => new Set(d.dots.map(x => x[3]));
const own = stripDraw();
const offer = own.colourings || [];
ok('the strip is offered with its own field first and its stress among the rest',
   offer.length === 1 && offer[0].panel === 'strip' && offer[0].fields[0] === 'strip'
   && offer[0].fields.includes('strip - von Mises') && offer[0].shown === 'strip'
   && offer[0].unit === 'm', JSON.stringify(offer));
ok('drawn in its own field: a cell per node, in more than one colour',
   own.dots.length === 13 * 4 * 2 && colours(own).size > 1,
   `${own.dots.length} dots, ${colours(own).size} colours`);
const stress = stripDraw({ strip: 'strip - von Mises' });
const shown = (stress.colourings || [])[0] || {};
ok('coloured by its stress, the stress is what is shown, in pascals',
   shown.shown === 'strip - von Mises' && shown.unit === 'Pa' && shown.range.endsWith('throughout'),
   JSON.stringify(shown));
ok('and drawn as a cell per element, every one the same colour',
   stress.dots.length === 12 * 3 * 1 && colours(stress).size === 1,
   `${stress.dots.length} dots, ${colours(stress).size} colours`);
// And a name that is not the strip's field draws the strip, as a choice carried from another scene
// would be: the native editor's rule, through the same call.
for (const by of [{ strip: 'no such field' }, { strip: 'strip' }, { elsewhere: 'strip - von Mises' }]) {
  const d = stripDraw(by);
  ok(`colour_by ${JSON.stringify(by)} draws the strip in its own field`,
     JSON.stringify(d.dots) === JSON.stringify(own.dots) && d.colourings[0].shown === 'strip');
}

// --- a section plane ---------------------------------------------------------------------------
// The block is 6 x 6 x 6 cells of 5 mm from the origin, so its cell centres are at 2.5, 7.5, ...
// 27.5 mm and every count below is read off that: what a plane keeps is the centres on its side,
// and what it cuts is the one layer it is in.
console.log('\na section plane');
{
  const cutDraw = (section, more = {}) => call(w.pantometry_draw, JSON.stringify({
    azimuth: 0.7, elevation: 0.4, distance: 2.5, scale: 1, aspect: 1.6, frame: 1, fit: true,
    ...(section === undefined ? {} : { section }), ...more,
  }));
  // **The two sides of one plane are the picture, and nothing of it twice.** Every stroke is on
  // one side whole, or is two pieces that meet and end where it ended; every dot is on one. Both
  // lists keep the order of the uncut one, so they are walked against it. For a plane that no
  // vertex and no centre is on.
  const partition = (whole, a, b) => {
    const near = (p, q) => Math.hypot(p[0] - q[0], p[1] - q[1]) < 1e-9;
    let i = 0, j = 0, split = 0;
    for (const l of whole.lines) {
      const same = m => m && JSON.stringify(m) === JSON.stringify(l);
      if (same(a.lines[i])) { i++; continue; }
      if (same(b.lines[j])) { j++; continue; }
      const p = a.lines[i++], q = b.lines[j++];
      if (!p || !q || p[4] !== l[4] || q[4] !== l[4]) return `a stroke is in neither side: ${l}`;
      const ends = [[p, q], [q, p]].some(([m, n]) => near(m, l) && near(m.slice(2), n)
        && near(n.slice(2), l.slice(2)));
      if (!ends) return `${l} came back as ${p} and ${q}`;
      split++;
    }
    if (i !== a.lines.length || j !== b.lines.length) return 'a side has strokes the whole has not';
    const all = d => d.map(x => JSON.stringify(x)).sort().join();
    if (all([...a.dots, ...b.dots]) !== all(whole.dots)) return 'the dots are not shared out';
    return split;
  };

  call(w.pantometry_check, COOL);
  take(w.pantometry_run());
  const whole = cutDraw();
  ok('with no section there is no cut face and none is said',
     whole.dots.length === 216 && whole.caps.length === 0 && whole.section === null,
     `${whole.dots.length} dots, ${whole.caps?.length} caps, ${JSON.stringify(whole.section)}`);
  const below = cutDraw('z,12'), above = cutDraw('-z,12');
  ok('z,12 keeps the two layers below it and cuts the third, all 36 cells of it',
     below.dots.length === 72 && below.caps.length === 36, `${below.dots.length}, ${below.caps.length}`);
  ok('-z,12 keeps the four above and cuts the same layer',
     above.dots.length === 144 && above.caps.length === 36, `${above.dots.length}, ${above.caps.length}`);
  ok('its box keeps its four bottom edges and four uprights',
     below.lines.length === 8 && above.lines.length === 8, `${below.lines.length}, ${above.lines.length}`);
  ok('and the two sides make up the picture, its four uprights ended on the plane',
     partition(whole, below, above) === 4, `${partition(whole, below, above)}`);
  // Looked down on, the plane is in front of what is under it and behind what is over it; looked
  // up at, the other way about.
  const up = { elevation: -0.4 };
  ok('the cut face goes in front from the side that is gone, and behind from the other',
     below.caps_over === true && above.caps_over === false
     && cutDraw('z,12', up).caps_over === false && cutDraw('-z,12', up).caps_over === true);
  ok('and says where it is, over what, and which side is gone',
     JSON.stringify(below.section) === JSON.stringify({
       above: true, axis: 'z', mm: 12, range: [0, 30],
       said: 'section in z at 12.0000 mm, the +z side cut away' }), JSON.stringify(below.section));

  // **The cut face is coloured from the cells it cuts.** The dots z,18 draws and z,16 does not are
  // the layer at 17.5 mm, which holds the hot spot; the face at 16 mm is through that layer, so
  // their colours are the same thirty-six. Another layer has none of the hot spot in it.
  const rgb = c => (c.match(/\d+/g) || []).slice(0, 3).map(Number);
  const colours = list => list.map(c => rgb(c).join()).sort();
  const at16 = cutDraw('z,16'), at18 = cutDraw('z,18');
  const lower = new Set(at16.dots.map(d => JSON.stringify(d)));
  const layer = colours(at18.dots.filter(d => !lower.has(JSON.stringify(d))).map(d => d[3]));
  const face = colours(at16.caps.map(c => c[1]));
  ok('the cut face is in the colours of the cells it is through',
     layer.length === 36 && new Set(layer).size > 1 && JSON.stringify(face) === JSON.stringify(layer),
     `${layer.length} cells in ${new Set(layer).size} colours; ${face[0]} ... ${face.at(-1)}`);
  ok('each a square of four corners, on the canvas',
     at16.caps.every(([ring]) => ring.length === 4 && ring.flat().every(Number.isFinite)));

  // **An axis alone goes through the middle**, 15 mm, which is the boundary between two layers:
  // three layers a side, and a face from either. The plane it says is the plane it drew, so
  // sending it back is the same picture.
  for (const side of ['', '-']) {
    const mid = cutDraw(side + 'z');
    ok(`${side}z cuts through the middle, with a face`,
       mid.dots.length === 108 && mid.caps.length === 36 && mid.section.mm === 15,
       `${mid.dots.length}, ${mid.caps.length}, ${mid.section?.mm}`);
    ok('and sending back where it says it is draws the same',
       JSON.stringify(cutDraw(`${side}z,${mid.section.mm}`)) === JSON.stringify(mid));
  }
  const over = cutDraw('z,31'), under = cutDraw('z,-1');
  ok('a plane past the block keeps all of it, one before it none, and neither has a face',
     JSON.stringify([over.lines, over.dots]) === JSON.stringify([whole.lines, whole.dots])
     && over.caps.length + under.caps.length + under.lines.length + under.dots.length === 0,
     `${over.dots.length}; ${under.lines.length}, ${under.dots.length}`);
  for (const word of ['w', 'w,3', 'z,six', '', 'z,', 6]) {
    const no = cutDraw(word);
    ok(`the section ${JSON.stringify(word)} is refused rather than drawn uncut`,
       (no.error || '').includes(`got ${JSON.stringify(word)}`) && no.lines === undefined, no.error);
  }

  // Bodies, which have no box and no face: 108 atoms, on one side or the other.
  const crystal = readFileSync(join(here, '..', 'pantometry-world', 'scenes', '08-atoms-crystal.json'), 'utf8');
  call(w.pantometry_check, crystal);
  take(w.pantometry_run());
  const atoms = cutDraw();
  const near = cutDraw('x'), far = cutDraw('-x');
  ok('a crystal is shared out between the two sides of its middle',
     atoms.dots.length === 108 && near.dots.length > 0 && far.dots.length > 0
     && partition(atoms, near, far) === 0 && near.caps.length === 0,
     `${near.dots.length} + ${far.dots.length}, ${partition(atoms, near, far)}`);
  // A box whose middle is a boundary its millimetres do not land on: 24 mm of 1 mm cells, where one
  // side of this plane had a face of 864 cells and the other had none.
  const ball = readFileSync(join(here, '..', 'pantometry-world', 'scenes', '35-a-hot-ball-beside-a-bored-hole.json'), 'utf8');
  call(w.pantometry_check, ball);
  take(w.pantometry_run());
  const faces = ['z', '-z'].map(s => cutDraw(s).caps.length);
  ok('scene 35 cut through its middle has a face from both sides', faces.every(n => n > 800),
     faces.join(', '));
}

// The battery runs in the page too, and says the same things.
call(w.pantometry_check, HOT);
const verified = take(w.pantometry_verify(0));
ok('verify returns a report', typeof verified.report === 'string' && verified.report.length > 50);
ok('the report carries the determinism line', (verified.report || '').includes('determinism'));
// **The same verdict the native battery gives, not "no findings".** This claimed the scene was
// clean, and it stopped being clean when the battery learned to say that a field flat to a fraction
// of a percent is not being carried by its grid: after 2 s a one-cell hot spot in a 30 mm block has
// diffused to within 1.22 C everywhere. Nothing ran this file, so it said "1 findings" to nobody.
// Shortening the run does not make it clean either -- a one-cell spike trips the window check
// instead, at every duration and frame count from 0.1 s and 4 frames to 1 s and 16 -- so the claim
// is the one this path exists for: `pantometry verify` on the same scene, natively, prints digest
// ee2cbba196f05075 and exactly this one finding, and the page has to say the same.
// The digest is over the run's JSON, so a format number moves it: it was 05c4c2408b996043 at
// format 3 and 4a38ba05ac7bddfa at format 4, and that run's bytes with `"format": 5` set back to 4
// hash to it exactly.
ok('verify gives the native digest', (verified.report || '').includes('digest          ee2cbba196f05075'),
   (verified.report || '').split('\n').find(l => l.startsWith('digest')));
ok('and the one finding native verify gives', verified.findings === 1
   && (verified.report || '').includes('the grid is not carrying the answer'),
   `${verified.findings} findings`);


// --- CAD, which is the whole reason this page is an IDE and not a viewer ----------------------
// A scene's `parts` names a file. On a machine that is a path; here there is no filesystem, so
// the page hands the bytes over and the name is a label. The claims below run that path end to
// end -- a real binary STL, built here from the format's own layout, through the boundary, into
// the voxeliser -- in a host that is not a browser.

function putBytes(u8) {
  const ptr = w.pantometry_alloc(u8.length);
  new Uint8Array(mem.buffer, ptr, u8.length).set(u8);
  return [ptr, u8.length];
}
function sendPart(name, u8) {
  const nb = enc.encode(name);
  const np = w.pantometry_alloc(nb.length);
  new Uint8Array(mem.buffer, np, nb.length).set(nb);
  const [dp, dl] = putBytes(u8);
  const out = take(w.pantometry_part(np, nb.length, dp, dl));
  w.pantometry_free(np, nb.length);
  w.pantometry_free(dp, dl);
  return out;
}
function forgetPart(name) {
  const nb = enc.encode(name);
  const np = w.pantometry_alloc(Math.max(1, nb.length));
  if (nb.length) new Uint8Array(mem.buffer, np, nb.length).set(nb);
  const out = take(w.pantometry_forget_part(np, nb.length));
  w.pantometry_free(np, Math.max(1, nb.length));
  return out;
}

// A binary STL of an axis-aligned box, written from the format: 80 bytes of header, a
// little-endian triangle count, then 50 bytes per triangle. Millimetres, which is what
// `Mesh::from_stl` reads -- a fixture in metres voxelises to nothing, which is a mistake this
// repository has already made once.
function boxStl(lo, hi) {
  const c = [
    [lo[0], lo[1], lo[2]], [hi[0], lo[1], lo[2]], [hi[0], hi[1], lo[2]], [lo[0], hi[1], lo[2]],
    [lo[0], lo[1], hi[2]], [hi[0], lo[1], hi[2]], [hi[0], hi[1], hi[2]], [lo[0], hi[1], hi[2]],
  ];
  const quads = [[0,1,2,3],[5,4,7,6],[4,5,1,0],[3,2,6,7],[4,0,3,7],[1,5,6,2]];
  const tris = [];
  for (const [a, b, cc, d] of quads) { tris.push([c[a], c[b], c[cc]]); tris.push([c[a], c[cc], c[d]]); }
  const buf = new ArrayBuffer(84 + tris.length * 50);
  const dv = new DataView(buf);
  dv.setUint32(80, tris.length, true);
  tris.forEach((t, i) => {
    let o = 84 + i * 50 + 12;               // the normal is left at zero; the reader recomputes
    for (const v of t) for (const x of v) { dv.setFloat32(o, x, true); o += 4; }
  });
  return new Uint8Array(buf);
}

const ASSEMBLY = JSON.stringify({
  title: 'one uploaded part',
  duration_s: 0.1, frames: 2,
  domains: [{
    kind: 'block', name: 'assembly', cells: [4, 4, 4], cell_mm: 5.0, initial_c: 20.0,
    parts: [{ stl: 'bracket.stl', material: 'copper' }],
  }],
});

// **A scene naming a file nobody uploaded is refused, and the refusal says what is here.**
// The failure this prevents is the one that wastes an afternoon: a misspelt name and a message
// that says only "not found", with three files sitting in the tab under other spellings.
forgetPart('');
const missing = call(w.pantometry_check, ASSEMBLY);
ok('an un-uploaded part is refused', !!missing.error && missing.error.includes('bracket.stl'),
   JSON.stringify(missing.error));
ok('and the refusal says nothing has been uploaded',
   !!missing.error && missing.error.includes('nothing has been uploaded'), missing.error);

// **Uploading reports what the module now holds**, which is what the page's list shows.
const stl = boxStl([0, 0, 0], [20, 20, 20]);
const added = sendPart('bracket.stl', stl);
ok('an upload is acknowledged by name', !added.error && added.names.length === 1
   && added.names[0] === 'bracket.stl', JSON.stringify(added));
ok('and by size', added.bytes === stl.length, `${added.bytes} against ${stl.length}`);

// **And now the same scene builds** -- same bytes, same builder, same voxeliser as the CLI.
const built = call(w.pantometry_check, ASSEMBLY);
ok('the scene builds once its part is here', !built.error, JSON.stringify(built.error));
ok('and the voxeliser reports what it cost',
   built.notes.some(n => n.includes('bracket.stl') && n.includes('filled')),
   JSON.stringify(built.notes));
ok('and the block is drawn', built.boxes.length === 1, String(built.boxes.length));

// **A 20 mm box on a 20 mm grid fills every cell**, the claim that says the bytes were read as
// millimetres and landed where the scene put them rather than merely parsing.
ok('a 20 mm part on a 20 mm block fills all 64 cells',
   built.notes.some(n => n.includes('filled 64 cells')), JSON.stringify(built.notes));

// **The run is the CLI's run.** A check that builds and a run that does not is the failure worth
// separating, because the page shows the first and the user asked for the second.
const ranOut = take(w.pantometry_run());
ok('an uploaded assembly runs', !ranOut.error, JSON.stringify(ranOut.error));

// **Forgetting is real**, or a page that lets somebody remove a file would keep running the old
// bytes and show a stale answer as a fresh one.
const cleared = forgetPart('bracket.stl');
ok('forgetting empties the list', !cleared.error && cleared.names.length === 0, JSON.stringify(cleared));
const gone = call(w.pantometry_check, ASSEMBLY);
ok('and the scene is refused again', !!gone.error && gone.error.includes('bracket.stl'), gone.error);

// **An empty upload is refused where it can be named.** A zero-byte file is what a failed read in
// the page looks like; `Mesh::from_stl` would call it a malformed mesh, which is true and about
// the wrong thing.
const empty = sendPart('nothing.stl', new Uint8Array(0));
ok('an empty upload is refused as an upload', !!empty.error && empty.error.includes('empty'),
   JSON.stringify(empty.error));


// --- fitting a grid, which is the step between "I dropped a file on this" and "here is a scene"
// A user who uploads CAD has no way to know what `cells` and `cell_mm` hold it, and getting it
// wrong does not fail -- a part finer than the grid rasterises to nothing and the run is well
// behaved about a different object.

function fitGrid(budget, material) {
  const mb = enc.encode(material);
  const mp = w.pantometry_alloc(Math.max(1, mb.length));
  if (mb.length) new Uint8Array(mem.buffer, mp, mb.length).set(mb);
  const out = take(w.pantometry_fit(budget, mp, mb.length));
  w.pantometry_free(mp, Math.max(1, mb.length));
  return out;
}

forgetPart('');
sendPart('bracket.stl', boxStl([0, 0, 0], [45, 30, 4]));
sendPart('boss.stl', boxStl([18, 12, 4], [27, 18, 12]));

const fitted = fitGrid(400000, 'aluminium');
ok('a fit comes back with a table', !fitted.error && fitted.table.includes('cell_mm'),
   JSON.stringify(fitted.error || fitted.table.slice(0, 60)));

// **The extent is the union of the parts**, which is the first thing that would be wrong if the
// two files were being fitted separately rather than onto one grid.
ok('the assembly is the union of its parts',
   fitted.table.includes('45.0 x 30.0 x 12.0 mm'), fitted.table.split('\n')[0]);

// **The ladder resolves the thinnest feature by powers of two.** The boss is 4 mm through, so the
// rows are 4, 2, 1, 0.5 mm -- each one a sentence about the assembly rather than a round number.
for (const mm of ['4.000', '2.000', '1.000', '0.500']) {
  ok(`the ladder has a ${mm} mm row`, fitted.table.includes(mm), fitted.table);
}

// **A coarse row loses the small part and the table says so**, which is the failure this whole
// step exists to prevent: at 4 mm the boss fills four cells and is 40% short by volume.
const coarse = fitted.table.split('\n').find(l => l.includes('4.000'));
ok('the coarsest row is charged 100% boundary', coarse.includes('100.0'), coarse);

// **The recommendation is a scene fragment that names every uploaded part.**
ok('a fragment comes back', !!fitted.fragment, JSON.stringify(fitted.fragment));
ok('and it names both parts',
   fitted.fragment.includes('bracket.stl') && fitted.fragment.includes('boss.stl'),
   fitted.fragment);
ok('and carries the grid it measured',
   fitted.fragment.includes(`"cells": [${fitted.cells.join(', ')}]`), fitted.fragment);

// **And the fragment builds.** A table nobody can act on is a table; this is the round trip from
// two dropped files to a running scene with nothing in between to get wrong.
const assembled = call(w.pantometry_check, `{ "title": "from the fitter", "duration_s": 1.0, "frames": 2,
  "domains": [{ "kind": "block", "name": "assembly", "initial_c": 20.0,
${fitted.fragment} }] }`);
ok('the suggested grid builds', !assembled.error, JSON.stringify(assembled.error));
ok('with both parts in it',
   assembled.notes.filter(n => n.includes('filled')).length === 2, JSON.stringify(assembled.notes));

// **A budget too small to hold anything is an answer, not a crash.** `fragment` is null and the
// table still says what each row cost, which is what a user needs in order to raise it.
const starved = fitGrid(50, 'aluminium');
ok('an impossible budget still returns a table', !starved.error && !!starved.table,
   JSON.stringify(starved.error));
ok('and recommends nothing rather than guessing', starved.fragment === null,
   JSON.stringify(starved.fragment));

forgetPart('');
const nothing = fitGrid(400000, 'aluminium');
ok('fitting nothing is refused by name', !!nothing.error && nothing.error.includes('at least one'),
   JSON.stringify(nothing.error));


// --- the material menu, which a page must not type out for itself ------------------------------
const cat = take(w.pantometry_materials()).materials;
ok('the catalogue comes back', Array.isArray(cat) && cat.length >= 5, JSON.stringify(cat));
ok('and every name in it builds a scene',
   cat.every(m => !call(w.pantometry_check, `{ "title": "t", "duration_s": 1e-4, "frames": 2,
     "domains": [{ "kind": "block", "name": "b", "cells": [2,2,2], "cell_mm": 1.0,
       "initial_c": 20.0, "material": ${JSON.stringify(m)} }] }`).error),
   JSON.stringify(cat));
// The claim that makes it worth exporting at all: a name the menu offers and the builder refuses
// is the failure a hardcoded list produces, and it would look like a user error.
ok('and a name outside it is refused',
   !!call(w.pantometry_check, `{ "title": "t", "duration_s": 1e-4, "frames": 2,
     "domains": [{ "kind": "block", "name": "b", "cells": [2,2,2], "cell_mm": 1.0,
       "initial_c": 20.0, "material": "unobtainium" }] }`).error);


// --- pointing at the model ------------------------------------------------------------------------
// Scene 25: a module of 8 x 8 x 8 cells of 1.5 mm, cooled on z-min, and a structure on the same
// grid held on three faces. The arithmetic of a pick is `editor_core::pick`'s and is held in the
// native editor's tests; what is new here is the boundary — the page's normalised pointer, the
// camera the paint used, the text that comes back — so the claims are that a pointer lands where
// the paint drew, and that what is written is what a cell count predicts.
{
  const scenes = join(here, '..', 'pantometry-world', 'scenes');
  const module25 = readFileSync(join(scenes, '25-what-140-kelvin-does-to-the-solder.json'), 'utf8');
  const checked = call(w.pantometry_check, module25);
  ok('scene 25 checks for pointing', !checked.error, JSON.stringify(checked.error));
  // Its entries that say where, read off the file: one cooled face, one heat source and three
  // regions on the module, three held faces and three regions on the structure.
  ok('and offers every entry that says where, in the file\'s order', JSON.stringify(
    (checked.places || []).map(p => `${p.label}/${p.placing}`)) === JSON.stringify([
    'module cooling 1/face-patch', 'module dissipation 1/cells', 'module regions 1/cells',
    'module regions 2/cells', 'module regions 3/cells', 'stress held 1/face', 'stress held 2/face',
    'stress held 3/face', 'stress regions 1/cells', 'stress regions 2/cells',
    'stress regions 3/cells']), JSON.stringify(checked.places));

  const COOLING = '/domains/module/cooling/0';
  // From below: z is up, so the cooled face z-min faces only an eye under the module.
  const cam = { azimuth: 0.7, elevation: -0.4, distance: 2.5, scale: 1, aspect: 1.6 };
  const painted = call(w.pantometry_draw, JSON.stringify({ ...cam, fit: true, aim: COOLING }));
  Object.assign(cam, painted.camera);
  const aim = painted.aim || {};
  const point = (req) => call(w.pantometry_point, JSON.stringify({ ...cam, ...req }));
  ok('a paint with an aim names the faces toward the eye', (aim.faces || []).length === 3,
     JSON.stringify(aim));
  ok('and the pointer at each name is over that face', (aim.faces || []).every(([x, y, face]) =>
    (point({ aim: COOLING, act: 'hover', at: [x, y] }).over || '').startsWith(face + ' · cell ')),
     JSON.stringify((aim.faces || []).map(([x, y]) => point({ aim: COOLING, act: 'hover', at: [x, y] }).over)));
  const zmin = (aim.faces || []).some(f => f[2] === 'z-min');
  ok('the face the entry states is drawn on the model, filled where it faces the eye',
     zmin && (aim.quads || []).length === 1 && aim.quads[0][1] === true && aim.quads[0][2] === false,
     JSON.stringify(aim.quads));
  // **The test of one camera.** The paint drew z-min's corners; a pointer a twentieth of the way
  // in from each, toward the middle of the four, is in that corner's cell, which the grid says
  // without the module: corners in the face's order (0,0), (8,0), (8,8), (0,8), so cells (0,0),
  // (7,0), (7,7), (0,7). A twentieth of the face is 0.4 of a cell, so perspective cannot carry it
  // into the next one. A point that framed the camera differently from the paint — an aspect of
  // its own, a fit of its own — lands in another cell or off the face. The names above are at face
  // centres and cannot tell: a face is large, and a wrong aspect landed on the same three.
  const quad = aim.quads?.[0]?.[0] || [];
  const mid = [0, 1].map(k => quad.reduce((a, c) => a + c[k], 0) / 4);
  const corners = quad.map(c => point({
    aim: COOLING, act: 'hover', at: [0, 1].map(k => 0.95 * c[k] + 0.05 * mid[k]),
  }).over);
  ok('a pointer just inside each drawn corner of z-min is in that corner\'s cell',
     JSON.stringify(corners) === JSON.stringify(
       ['z-min · cell 0, 0', 'z-min · cell 7, 0', 'z-min · cell 7, 7', 'z-min · cell 0, 7']),
     JSON.stringify(corners));

  const xmin = (aim.faces || []).find(f => f[2] === 'x-min');
  const at = xmin ? [xmin[0], xmin[1]] : [0, 0];
  const cooling = text => JSON.parse(text).domains.find(d => d.name === 'module').cooling[0];
  // 64 cells of 1.5 mm on a face, every one solid: 64 x 2.25 mm^2.
  const face_cm2 = 8 * 8 * 1.5 * 1.5 / 100;
  const clicked = point({ aim: COOLING, act: 'click', at });
  ok('a click on x-min sets the cooled face to it, with the whole face\'s area',
     !!clicked.text && cooling(clicked.text).face === 'x-min'
     && cooling(clicked.text).area_cm2 === face_cm2 && cooling(clicked.text).from === undefined,
     JSON.stringify(clicked.said));
  call(w.pantometry_check, clicked.text);
  const again = point({ aim: COOLING, act: 'click', at });
  ok('and a second click there writes nothing and says so',
     again.text === undefined && (again.said || '').endsWith('already says that'),
     JSON.stringify(again));
  call(w.pantometry_check, module25);
  const missed = point({ aim: COOLING, act: 'click', at: [0.99, 0.99] });
  ok('a click beside the module says it missed, and writes nothing',
     missed.text === undefined && missed.said === 'that click missed module — click one of its faces',
     JSON.stringify(missed));

  // A shift-drag let go where it began is the one cell under the pointer, which the readout names.
  const under = (point({ aim: COOLING, act: 'hover', at }).over || '').match(/cell (\d+), (\d+)/);
  const [u, v] = under ? [+under[1], +under[2]] : [-1, -1];
  const shown = point({ aim: COOLING, act: 'outline', at, to: at });
  ok('a drag being drawn is outlined and writes nothing',
     (shown.outline || []).length === 4 && shown.text === undefined, JSON.stringify(shown));
  const patch = point({ aim: COOLING, act: 'drag', at, to: at });
  const p = patch.text ? cooling(patch.text) : {};
  ok('let go, it is a patch of the one cell the readout named, with one cell\'s area',
     p.face === 'x-min' && JSON.stringify(p.from) === JSON.stringify([u, v])
     && JSON.stringify(p.to) === JSON.stringify([u + 1, v + 1]) && p.area_cm2 === 1.5 * 1.5 / 100,
     `${JSON.stringify(p)} under cell ${u}, ${v}`);
  // Dragged on, to where the readout names another cell, it spans both, inclusive, and its area is
  // its cells' — so the drag's end is read, not only its start.
  const to = [at[0] + 0.03, at[1] + 0.03];
  const far = (point({ aim: COOLING, act: 'hover', at: to }).over || '').match(/^x-min · cell (\d+), (\d+)/);
  const [s, t] = far ? [+far[1], +far[2]] : [-1, -1];
  const wide = point({ aim: COOLING, act: 'drag', at, to });
  const q = wide.text ? cooling(wide.text) : {};
  const lo = [Math.min(u, s), Math.min(v, t)], hi = [Math.max(u, s) + 1, Math.max(v, t) + 1];
  const cells = (hi[0] - lo[0]) * (hi[1] - lo[1]);
  ok('dragged on to another cell, it spans both and the cells between, with their area',
     cells > 1 && JSON.stringify(q.from) === JSON.stringify(lo) && JSON.stringify(q.to) === JSON.stringify(hi)
     && Math.abs(q.area_cm2 - cells * 1.5 * 1.5 / 100) <= 1e-12 * cells,
     `${JSON.stringify(q)}, readouts ${u},${v} and ${s},${t}`);

  const HEAT = '/domains/module/dissipation/0';
  const heatClick = point({ aim: HEAT, act: 'click', at });
  ok('a click for a heat source asks for a drag and writes nothing',
     heatClick.text === undefined
     && heatClick.said === 'shift-drag across a face of module to draw this box there',
     JSON.stringify(heatClick));
  // On x-min the face's axes are j and k; the depth along i is the scene's own, 0..8.
  const heat = point({ aim: HEAT, act: 'drag', at, to: at });
  const h = heat.text ? JSON.parse(heat.text).domains.find(d => d.name === 'module').dissipation[0] : {};
  ok('a drag for it sets the box\'s footprint and keeps its depth',
     JSON.stringify(h.from) === JSON.stringify([0, u, v]) && JSON.stringify(h.to) === JSON.stringify([8, u + 1, v + 1]),
     JSON.stringify(h));

  // The structure's second held face is y-min; a held face is a whole face, so a patch is dropped.
  const held = point({ aim: '/domains/stress/held/1', act: 'drag', at, to: [at[0] + 0.02, at[1]] });
  const hf = held.text ? JSON.parse(held.text).domains.find(d => d.name === 'stress').held[1] : {};
  ok('a drag for a held face sets the face and no patch', hf.face === 'x-min' && hf.from === undefined,
     JSON.stringify({ said: held.said, entry: hf }));
  const nowhere = point({ aim: '/domains/module/nothing/0', act: 'hover', at });
  ok('a path that is no entry is refused by name',
     (nowhere.unaimed || '').startsWith('/domains/module/nothing/0 is not an entry'),
     JSON.stringify(nowhere));
}

// --- a sweep, a value at a time ---------------------------------------------------------------------
// Scene 28 is an electron in the third state of a hard-walled well of 200 points, and its energy is
// the discrete Hamiltonian's eigenvalue, (2ħ²/m·dx²)·sin²(3π/2(N+1)) with dx = width/(N+1): so a
// sweep of the width has an answer at every value that is written here from the constants, and a
// sweep that ran the wrong text, edited the wrong number or read the wrong frame misses it.
console.log('\nsweeping a value, a run at a time');
{
  const scenes = join(here, '..', 'pantometry-world', 'scenes');
  const WELL = readFileSync(join(scenes, '28-an-eigenstate-that-does-not-move.json'), 'utf8');
  const sweep = o => call(w.pantometry_sweep, JSON.stringify(o));
  const level = (widthNm, cells) => {
    const HBAR = 1.054571817e-34, ELECTRON_KG = 9.1093837015e-31;
    const dx = widthNm * 1e-9 / (cells + 1);
    const s = Math.sin(3 * Math.PI / (2 * (cells + 1)));
    return 2 * HBAR * HBAR / (ELECTRON_KG * dx * dx) * s * s;
  };
  // The CSV, as `pantometry sweep` writes it: every number at full precision.
  const table = () => sweep({ act: 'csv' }).csv.trim().split('\n').map(l => l.split(','));

  call(w.pantometry_check, WELL);
  const list = sweep({ act: 'list' });
  ok("the numbers offered are the settings form's, the scene's own first",
     JSON.stringify(list.parameters.map(p => p.label)) === JSON.stringify([
       'conservation_tolerance', 'duration_s', 'frames', 'particle.cells',
       'particle.start.eigenstate', 'particle.width_nm']),
     JSON.stringify(list.parameters.map(p => p.label)));
  ok('it opens on the first number a domain states, a count, at the next four whole numbers',
     list.chosen === '/domains/0/cells' && list.now === 'now 200'
       && JSON.stringify(list.range) === JSON.stringify({ count: 5, from: 200, to: 204 }),
     JSON.stringify({ chosen: list.chosen, now: list.now, range: list.range }));
  const width = list.parameters.find(p => p.label === 'particle.width_nm');
  const chose = sweep({ act: 'list', pointer: width.pointer });
  ok('choosing the width starts it at half to twice, five values',
     chose.chosen === width.pointer && chose.now === 'now 10 nm'
       && JSON.stringify(chose.range) === JSON.stringify({ count: 5, from: 5, to: 20 }),
     JSON.stringify(chose));
  const even = sweep({ act: 'values', pointer: width.pointer, from: 5, to: 20, count: 4 });
  ok('a range is spaced evenly and said before it runs',
     JSON.stringify(even.values) === '[5,10,15,20]' && even.said === '4 run(s), at 5, 10, 15, 20 nm',
     JSON.stringify(even));
  const log = sweep({ act: 'values', pointer: width.pointer, from: 1, to: 1000, count: 4, log: true });
  ok('a logarithmic range steps by one ratio and reaches both ends exactly',
     log.values?.length === 4 && log.values[0] === 1 && log.values[3] === 1000
       && log.values.slice(1).every((v, i) => Math.abs(v / log.values[i] - 10) < 1e-12),
     JSON.stringify(log));
  const fraction = sweep({ act: 'values', pointer: list.chosen, listed: '150.5' });
  ok('a whole number refuses a fraction, as the command line does',
     fraction.error === 'particle.cells is a whole number in this file and 150.5 is not one',
     JSON.stringify(fraction));

  const started = sweep({ act: 'start', pointer: width.pointer, listed: '20, 5, 10' });
  ok('a sweep starts with what it will run', started.asked === 3
       && started.label === 'particle.width_nm' && started.said === '3 run(s), at 20, 5, 10 nm',
     JSON.stringify(started));
  const first = sweep({ act: 'step' });
  ok('a step runs one value and says how far it is', first.value === 20 && first.ran === 1
       && first.asked === 3 && first.done === false && first.refused === null,
     JSON.stringify(first));
  const mid = sweep({ act: 'view' });
  ok('between steps the sweep is running and says no ending', mid.running === true
       && mid.ended === null && mid.rows.length === 1, JSON.stringify({ running: mid.running, ended: mid.ended }));
  // The text box changes while the sweep runs: what runs next is the scene the sweep started from.
  call(w.pantometry_check, HOT);
  const second = sweep({ act: 'step' });
  const third = sweep({ act: 'step' });
  const past = sweep({ act: 'step' });
  ok('the last value says done, and a step after it runs nothing',
     second.value === 5 && third.value === 10 && third.done === true
       && past.done === true && past.ran === 3 && past.value === undefined,
     JSON.stringify({ second, third, past }));
  const rows = table();
  const e = rows[0].indexOf('particle.<E> [J]');
  const energies = rows.slice(1).map(r => [+r[0], +r[e]]);
  ok("each width reads its own eigenvalue, though the text box held another scene by then",
     e > 0 && energies.length === 3
       && energies.every(([wnm, got]) => Math.abs(got / level(wnm, 200) - 1) < 1e-9),
     JSON.stringify(energies.map(([wnm, got]) => [wnm, got, level(wnm, 200)])));
  const ratio = energies[1][1] / energies[2][1];
  ok('halving the width multiplies the level by four', Math.abs(ratio - 4) < 1e-8, `${ratio}`);
  // A symmetric state sits in the middle of its well: <x> is half the width, and moves with it.
  const x = rows[0].indexOf('particle.<x> [m]');
  ok('<x> is half of each width', x > 0 && rows.slice(1).every(r => Math.abs(+r[x] / (+r[0] * 0.5e-9) - 1) < 1e-12),
     JSON.stringify(rows.slice(1).map(r => [r[0], r[x]])));
  const view = sweep({ act: 'view', width: 560, height: 240 });
  ok('the table opens on the first reading that moves, <x>: the norm holds one number',
     JSON.stringify(view.columns) === JSON.stringify(['particle norm', 'particle <x> / m', 'particle <E> / J'])
       && view.pick === 1 && view.head === 'particle.width_nm / nm',
     JSON.stringify({ columns: view.columns, pick: view.pick, head: view.head }));
  ok('its rows are in the order they ran, each beside its value',
     JSON.stringify(view.rows) === JSON.stringify([
       ['20', '1.0000e-8', false], ['5', '2.5000e-9', false], ['10', '5.0000e-9', false]]),
     JSON.stringify(view.rows));
  ok('and it says how it ended', view.running === false && view.ended === 'swept 3 value(s)',
     JSON.stringify(view.ended));
  const level3 = sweep({ act: 'view', column: 2, width: 560, height: 240 });
  const words = (level3.chart?.texts || []).map(t => t[1]);
  ok('the energy chosen is charted against the width, in their units',
     level3.pick === 2 && (level3.chart?.strokes || []).length > 0
       && words.includes('particle.width_nm / nm') && words.includes('J') && words.includes('particle <E>'),
     JSON.stringify(words));
  const norm = sweep({ act: 'view', column: 0 });
  ok('so is the norm, which holds one', norm.pick === 0
       && norm.rows.every(r => r[1] === '1.0000') && !norm.chart.texts.some(t => t[1] === 'J'),
     JSON.stringify({ pick: norm.pick, rows: norm.rows }));

  // The sweep's point at the scene's own value is the run button's run, to the run file's figures.
  call(w.pantometry_check, WELL);
  const ran = take(w.pantometry_run());
  const own = call(w.pantometry_draw, JSON.stringify({
    azimuth: 0.7, elevation: 0.4, distance: 2.5, scale: 1, aspect: 1, frame: ran.frames - 1, fit: true,
  }));
  const button = (own.readings || []).find(r => r.label === '<E>')?.value;
  ok("the point at the scene's own width is the run button's run",
     button !== undefined && button.toExponential(6) === energies[2][1].toExponential(6),
     `${button} against ${energies[2][1]}`);

  // A refusal is that value's answer, and a stop ends the sweep between values.
  sweep({ act: 'start', pointer: list.chosen, listed: '20, -1, 5, 10' });
  sweep({ act: 'step' });
  const refused = sweep({ act: 'step' });
  ok('a value the scene refuses is kept with why, and the sweep goes on',
     refused.value === -1 && refused.done === false
       && (refused.refused || '').includes('invalid value: integer `-1`'),
     JSON.stringify(refused));
  const stopped = sweep({ act: 'stop' });
  const after = sweep({ act: 'step' });
  ok('a stop runs nothing more and says what ran',
     stopped.ended === 'stopped after 2 of 4 — the table is what ran' && after.done === true
       && after.ran === 2, JSON.stringify({ stopped, after }));
  const cut = sweep({ act: 'view' });
  const cutRows = table();
  ok('the table of a stopped sweep is the prefix that ran, its refusal in words',
     cut.rows.length === 2 && cut.rows[1][2] === true && cut.rows[1][1].startsWith('refused: ')
       && cutRows.length === 3 && cutRows[2].at(-1) !== '' && cut.ended === stopped.ended,
     JSON.stringify(cut.rows));

  const bad = sweep({ act: 'start', pointer: list.chosen, listed: 'abc' });
  const kept = sweep({ act: 'view' });
  ok('a sweep that cannot start is refused and the last one stays',
     bad.error === '"abc" in "abc" is not a number' && kept.ran === 2 && kept.label === 'particle.cells',
     JSON.stringify({ bad, ran: kept.ran }));
  call(w.pantometry_check, '{');
  const none = sweep({ act: 'list' });
  ok('a scene that does not parse offers nothing to sweep, and says so',
     none.chosen === null && none.parameters.length === 0
       && none.nothing === 'this scene states no number to sweep — it has to parse first',
     JSON.stringify(none));
}


// --- bodies, where the scene puts them ------------------------------------------------------------
// A fitted camera follows what it frames, so three planets moved as one draw the same dots as the
// three left where they were. The set was drawn at the origin whatever its pose said, while the
// camera framed the place it had been moved to.
{
  const planets = poses => {
    const scene = JSON.stringify({
      title: 'planets', duration_s: 7200.0, frames: 2, ...(poses ? { poses } : {}),
      domains: [{
        kind: 'orbit', name: 'planets', central_kg: 1.989e30,
        radii_m: [5.79e10, 1.082e11, 1.496e11], inclinations_deg: [7.0, 3.4, 0.0],
        satellite_kg: 3.3e23,
      }],
    });
    const checked = call(w.pantometry_check, scene);
    if (checked.error) return checked;
    const ran = take(w.pantometry_run());
    if (ran.error) return ran;
    return call(w.pantometry_draw, JSON.stringify({ aspect: 1.6, frame: 99, fit: true }));
  };
  const here = planets(null);
  const moved = planets({ planets: { at_m: [4.0e11, -2.0e11, 1.0e11] } });
  const apart = (here.dots || []).map((d, i) =>
    Math.hypot(d[0] - moved.dots?.[i]?.[0], d[1] - moved.dots?.[i]?.[1]));
  // The positions are of the order of 1e11 m in doubles, and the picture is of the order of one.
  ok('bodies moved as one draw the same dots under a camera that follows them',
     apart.length === 4 && apart.every(a => a < 1e-9),
     here.error || moved.error || JSON.stringify(apart));
}

// **Balls that touch are drawn touching.** In the cradle two or three balls are always in contact,
// and seen square on they are all at one depth, so the nearest two centres are two radii apart on the
// page exactly. A dot is `[x, y, size]` with `x` in half widths and the size in half the page's
// shorter side, which is why both a wide page and a tall one are asked.
{
  const cradle = readFileSync(
    join(here, '..', 'pantometry-world', 'scenes', '40-two-balls-in-two-balls-out.json'), 'utf8');
  const checked = call(w.pantometry_check, cradle);
  const ran = checked.error ? checked : take(w.pantometry_run());
  for (const aspect of [1.6, 0.625]) {
    const seen = ran.error ? ran : call(w.pantometry_draw, JSON.stringify({
      azimuth: 0, elevation: 0, distance: 2.5, scale: 1.0, aspect, frame: 0, fit: true }));
    const dots = seen.dots || [];
    const across = dots.map(d => d[0] * aspect / Math.min(aspect, 1)).sort((a, b) => a - b);
    const nearest = Math.min(...across.slice(1).map((x, i) => x - across[i]));
    ok(`balls that touch are drawn touching on a page ${aspect} times as wide as it is tall`,
       dots.length === 5 && dots.every(d => d[2] > 0 && Math.abs(nearest / (2 * d[2]) - 1) < 1e-9),
       seen.error || `${dots.length} dots, centres ${nearest} apart, sizes ${dots.map(d => d[2])}`);
  }
}

// --- the page itself ------------------------------------------------------------------------------
// Everything above drives the module and runs no line of the page. `pagetest.mjs` runs the page's
// own script against this module, in a process of its own because it replaces globals the page
// reads. It holds a count, and the count is pinned: a claim that stopped being reached would
// otherwise leave "all held" true of fewer claims.
const PAGE_CLAIMS = 60;
const page = spawnSync(process.execPath, [join(here, 'pagetest.mjs')],
                       { encoding: 'utf8', timeout: 600000 });
process.stdout.write((page.stdout || '') + (page.stderr || ''));
ok(`the page's own script runs on this module, and its ${PAGE_CLAIMS} claims hold`,
   page.status === 0 && page.stdout.includes(`\npage: all ${PAGE_CLAIMS} held\n`),
   `exit ${page.status}${page.error ? ', ' + page.error : ''}`);

console.log(failures ? `\n${failures} failed` : '\nall claims held');
process.exit(failures ? 1 : 0);
