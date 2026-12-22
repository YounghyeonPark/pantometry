// The page itself, run: `site/index.html`'s own module script under Node, on a document that is
// only as much of a DOM as the page touches, against the release `.wasm` the page fetches.
//
// `selftest.mjs` drives the module through its exports and never runs a line of the page. The
// page "paints and decides nothing", which is true of geometry and physics, and not of the code
// that decides what it asks for: the menu that chooses a field, the request that carries the
// choice, the menu that has to survive a redraw. That code was run once, by hand, and then was in
// no gate. `selftest.mjs` runs this file as its last claim, so it is in the app gate and in CI's
// `the app` job without a line of either changing.
//
//   node editor-wasm/pagetest.mjs     (after the release build selftest.mjs names)
//
// What this cannot see: layout, paint and the canvas, which the fake document discards. A claim
// here is about what the page sent and what it built, read off the module's own boundary.

import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

const here = dirname(fileURLToPath(import.meta.url));
const wasmPath = join(here, '..', 'target', 'wasm32-unknown-unknown', 'release', 'editor_wasm.wasm');
const pagePath = join(here, '..', 'site', 'index.html');
const strip = join(here, '..', 'pantometry-world', 'scenes', '38-a-rubber-strip-pulled-far.json');

// --- a document as large as the page uses ---------------------------------------------------
class El {
  constructor(tag, id) {
    this.tag = tag; this.id = id; this.children = []; this.style = {}; this.listeners = {};
    this.value = ''; this.checked = false; this.disabled = false; this.hidden = false;
    this.textContent = ''; this.className = ''; this.selected = false;
    const classes = new Set();
    this.classList = {
      toggle: (c, on) => { if (on ?? !classes.has(c)) classes.add(c); else classes.delete(c); },
      add: c => classes.add(c), remove: c => classes.delete(c), contains: c => classes.has(c),
    };
    this.width = 800; this.height = 500;
  }
  set innerHTML(_) { this.children = []; }
  get innerHTML() { return ''; }
  // A select's value is its selected option's, as a browser's is.
  appendChild(c) { this.children.push(c); if (this.tag === 'select' && c.selected) this.value = c.value; return c; }
  append(...cs) { for (const c of cs) this.appendChild(c); }
  addEventListener(k, f) { (this.listeners[k] ||= []).push(f); }
  setPointerCapture() {} releasePointerCapture() {} click() {}
  getBoundingClientRect() { return { left: 0, top: 0, width: 800, height: 500 }; }
  querySelectorAll(sel) {
    const cls = sel.replace('.', ''), out = [];
    const walk = e => { for (const c of e.children) { if (c.className === cls) out.push(c); walk(c); } };
    walk(this);
    return out;
  }
  // Paint is discarded, but the order of it is kept: a face painted under what it is in front of
  // is hidden, and nothing else here would say so.
  getContext() {
    return new Proxy({}, {
      get: (_, k) => k === 'measureText' ? () => ({ width: 0 }) : () => { painted.push(k); },
      set: () => true,
    });
  }
}
const painted = [];
const byId = {};
const $ = id => (byId[id] ||= new El(id === 'canvas' ? 'canvas' : 'div', id));
const created = [];
globalThis.document = {
  getElementById: $, createElement: tag => { const e = new El(tag); created.push(e); return e; },
  addEventListener() {},
};
globalThis.addEventListener = () => {};
globalThis.devicePixelRatio = 1;
// A download is a Blob handed to an `<a>`: kept here to be read back.
const blobs = [];
URL.createObjectURL = b => { blobs.push(b); return `blob:${blobs.length}`; };
URL.revokeObjectURL = () => {};
// Panels the page's markup starts hidden, which this document does not read.
$('sweeping').hidden = true;

// --- the module, with its draw call read at the boundary ------------------------------------
// Every request the page hands `pantometry_draw` and every answer, decoded from the module's
// memory exactly as the page decodes them, before the page frees them.
const fetched = [], sent = [], answered = [];
// The same for `pantometry_sweep`, with a hook a claim can set to act after an answer.
const swept = [];
let onSwept = null;
const dec = new TextDecoder();
globalThis.fetch = async url => { fetched.push(url); return null; };
WebAssembly.instantiateStreaming = async (_, imports) => {
  const { instance, module } = await WebAssembly.instantiate(readFileSync(wasmPath), imports);
  const ex = { ...instance.exports };
  const draw = ex.pantometry_draw;
  ex.pantometry_draw = (ptr, len) => {
    sent.push(JSON.parse(dec.decode(new Uint8Array(ex.memory.buffer, ptr, len))));
    const out = draw(ptr, len);
    const n = new DataView(ex.memory.buffer).getUint32(out, true);
    answered.push(JSON.parse(dec.decode(new Uint8Array(ex.memory.buffer, out + 4, n))));
    return out;
  };
  const sweep = ex.pantometry_sweep;
  ex.pantometry_sweep = (ptr, len) => {
    const asked = JSON.parse(dec.decode(new Uint8Array(ex.memory.buffer, ptr, len)));
    const out = sweep(ptr, len);
    const n = new DataView(ex.memory.buffer).getUint32(out, true);
    const answer = JSON.parse(dec.decode(new Uint8Array(ex.memory.buffer, out + 4, n)));
    swept.push([asked, answer]);
    onSwept?.(asked, answer);
    return out;
  };
  return { instance: { exports: ex }, module };
};

let failures = 0, claims = 0;
function ok(claim, condition, detail = '') {
  claims++;
  if (condition) { console.log(`  ok    ${claim}`); }
  else { console.log(`  FAIL  ${claim}${detail ? ' — ' + detail : ''}`); failures++; }
}
// The page debounces its check and yields before a run, so a claim waits for what it reads
// rather than for a guessed number of ticks. A wait that runs out is the claim failing.
async function until(pred, ms = 60000) {
  const end = Date.now() + ms;
  while (!pred()) {
    if (Date.now() > end) return false;
    await new Promise(r => setTimeout(r, 10));
  }
  return true;
}
const last = () => answered[answered.length - 1];
const status = () => $('status').textContent;
function type(text) {
  $('text').value = text;
  for (const f of $('text').listeners.input || []) f();
}
function menus() {
  return $('colouring').children.filter(c => c.tag === 'label')
    .map(l => ({ label: l, pick: l.children.find(c => c.tag === 'select') }));
}

console.log('the page itself, on a document that is not a browser');

const html = readFileSync(pagePath, 'utf8');
const open = '<script type="module">';
const start = html.indexOf(open);
const script = html.slice(start + open.length, html.indexOf('</script>', start));
await import('data:text/javascript,' + encodeURIComponent(script));

// --- boot and the scene it opens with -------------------------------------------------------
ok('the page boots on the release module', await until(() => status().startsWith('ready')), status());
ok('fetching the module beside it', fetched.length === 1 && fetched[0] === 'editor_wasm.wasm',
   JSON.stringify(fetched));
// Before a run there is nothing to colour, so the block is its outline.
ok('and has the module draw the outline of the block it opens with',
   answered.length > 0 && !last().error && last().lines.length > 0 && last().dots.length === 0,
   JSON.stringify(last()?.error ?? [last()?.lines?.length, last()?.dots?.length]));
ok('which offers nothing to colour it by', $('colouring').children.length === 0
   && Array.isArray(last().colourings) && last().colourings.length === 0,
   JSON.stringify(last().colourings));

$('run').onclick();
ok('pressing run runs it', await until(() => status().startsWith('ran')), status());
// `"frames": 20` is twenty steps, and a run keeps the state it started from as well: 21.
ok('and says the 20 frames the scene asked for, with a slider over all 21',
   status() === 'ran: 20 frames after the start' && +$('frame').max === 20 && +$('frame').value === 20
   && !$('frame').disabled,
   `${status()}; max ${$('frame').max}, value ${$('frame').value}, disabled ${$('frame').disabled}`);
ok('which the module draws in colour', !last().error && last().dots.length > 0,
   JSON.stringify(last()?.error ?? last()?.dots?.length));

// --- a section, on the block it opened with ---------------------------------------------------
// 8 x 8 x 8 cells of 5 mm: 512 cells, a middle at 20 mm, and 64 cells to a layer.
const lastSent = () => sent[sent.length - 1];
ok('with no section the page asks for none and hides its controls',
   lastSent().section === undefined && $('cutting').hidden && last().dots.length === 512,
   `${lastSent().section}, ${last().dots.length}`);
painted.length = 0;
$('cut').value = 'z';
$('cut').onchange();
ok('choosing z asks for a plane through the middle, and the module draws half and a face',
   lastSent().section === 'z' && last().dots.length === 256 && last().caps.length === 64,
   `${lastSent().section}, ${last().dots.length}, ${last().caps?.length}`);
ok('the controls show what was cut: a slider over the block, at 20 mm, and the words',
   !$('cutting').hidden && !$('cut-at').disabled && +$('cut-at').min === 0 && +$('cut-at').max === 40
   && +$('cut-at').value === 20 && !$('cut-flip').checked
   && $('cut-said').textContent === 'section in z at 20.0000 mm, the +z side cut away',
   `${$('cut-at').min}..${$('cut-at').max} at ${$('cut-at').value}; ${$('cut-said').textContent}`);
ok('seen from the side that is gone, the face is painted over every cell',
   last().caps_over === true && painted.filter(k => k === 'closePath').length === 64
   && painted.indexOf('closePath') > painted.lastIndexOf('arc'),
   `${painted.indexOf('closePath')} against ${painted.lastIndexOf('arc')}`);
$('cut-at').value = '12.5';
$('cut-at').oninput();
ok('moving the slider moves the plane: three layers kept, and the third is what it is through',
   lastSent().section === 'z,12.5' && last().dots.length === 3 * 64 && last().caps.length === 64,
   `${lastSent().section}, ${last().dots.length}, ${last().caps?.length}`);
painted.length = 0;
$('cut-flip').checked = true;
$('cut-flip').onchange();
ok('keeping the + side is the same plane from the other side',
   lastSent().section === '-z,12.5' && last().dots.length === 6 * 64 && last().caps.length === 64,
   `${lastSent().section}, ${last().dots.length}`);
ok('whose face is painted before anything', last().caps_over === false
   && painted.lastIndexOf('closePath') < painted.indexOf('arc'),
   `${painted.lastIndexOf('closePath')} against ${painted.indexOf('arc')}`);
$('cut').value = 'x';
$('cut').onchange();
ok('another axis starts from its own middle, the side kept', lastSent().section === '-x'
   && last().section.mm === 20 && last().dots.length === 256, `${lastSent().section}`);
// Opened from a file, another scene: a block of 10 mm, whose middle is 5 mm.
$('cut-at').value = '12.5';
$('cut-at').oninput();
await $('open').onchange({ target: { files: [{ name: 'small.json', text: async () => JSON.stringify({
  title: 'a small block', duration_s: 1, frames: 2,
  domains: [{ kind: 'block', name: 'small', cells: [4, 4, 4], cell_mm: 2.5, initial_c: 20 }],
}) }] } });
ok('a scene opened from a file has none of the last one\'s cells, and is cut through its own middle',
   last().dots.length === 0 && last().lines.length === 8 && last().section?.mm === 5
   && +$('cut-at').max === 10 && lastSent().section === '-x,5', JSON.stringify(last().section));
$('cut').value = '';
$('cut').onchange();
ok('off is off', lastSent().section === undefined && last().section === null
   && last().lines.length === 12 && $('cutting').hidden, `${lastSent().section}`);

// --- a scene that does not parse ------------------------------------------------------------
type('{');
ok('text that is not a scene is refused, in red',
   await until(() => $('status').classList.contains('bad')), status());
ok('and run and verify are greyed', $('run').disabled && $('verify').disabled);

// --- colour by, on scene 38's strip ---------------------------------------------------------
type(readFileSync(strip, 'utf8'));
ok('scene 38 checks', await until(() => !$('run').disabled && !$('status').classList.contains('bad')),
   status());
$('run').onclick();
ok('and runs', await until(() => status().startsWith('ran')), status());

const offered = menus();
ok('one menu, for the strip', offered.length === 1 && offered[0].label.textContent.startsWith('strip'),
   offered.map(m => m.label.textContent).join(' | '));
const pick = offered[0]?.pick;
const names = (pick?.children || []).map(o => o.textContent);
ok('offering its own field and each other one by its short name',
   names[0] === 'its own' && names.includes('von Mises') && names.includes('displacement x'),
   names.join(', '));
ok('opened on its own', pick?.value === 'strip', pick?.value);
const rangeOf = () => $('colouring').children.find(c => c.className === 'range')?.textContent;
ok('with its range in metres', /^m, /.test(rangeOf() || ''), rangeOf());
const ownDots = last().dots.length;

pick.value = 'strip - von Mises';
pick.onchange();
ok('choosing the stress sends it', sent[sent.length - 1].colour_by?.strip === 'strip - von Mises',
   JSON.stringify(sent[sent.length - 1].colour_by));
ok('and the module draws the elements, in one colour',
   last().dots.length === 36 && new Set(last().dots.map(d => d[3])).size === 1,
   `${last().dots.length} dots (its own ${ownDots})`);
ok('with the range in pascals, throughout', /^Pa, .*throughout$/.test(rangeOf() || ''), rangeOf());
const chosen = menus()[0]?.pick;
ok('and the menu shows the stress chosen', chosen?.value === 'strip - von Mises', chosen?.value);

// A redraw with nothing changed keeps the very same menu, so one held open survives playback.
$('frame').oninput();
ok('a redraw keeps the menu it had', menus()[0]?.pick === chosen);

chosen.value = 'strip';
chosen.onchange();
ok('choosing its own again sends no choice', !('strip' in (sent[sent.length - 1].colour_by || {})),
   JSON.stringify(sent[sent.length - 1].colour_by));
ok('and draws the nodes again', last().dots.length === ownDots, `${last().dots.length}`);

// --- pointing at the model, on scene 25 -------------------------------------------------------
// The canvas is 800 x 500 at one pixel per CSS pixel, so a point the module projected to (x, y)
// is at client (400 + 400 x, 250 - 250 y): `draw`'s own mapping.
const module25 = join(here, '..', 'pantometry-world', 'scenes', '25-what-140-kelvin-does-to-the-solder.json');
const COOLING = '/domains/module/cooling/0';
type(readFileSync(module25, 'utf8'));
// Waited for by what only scene 25 offers: scene 38's held faces are in the menu already.
ok('scene 25 checks', await until(() => !$('run').disabled
   && $('aim').children[1]?.textContent === 'module cooling 1'), status());
const aimPick = $('aim');
ok('"point at" offers nothing first and then its 11 entries that say where',
   aimPick.children.length === 12 && aimPick.children[0].textContent === 'nothing'
   && aimPick.children[1].textContent === 'module cooling 1' && !aimPick.disabled,
   aimPick.children.map(o => o.textContent).join(', '));
aimPick.value = COOLING;
aimPick.onchange();
ok('choosing the cooled face sends it with the camera', sent[sent.length - 1].aim === COOLING,
   JSON.stringify(sent[sent.length - 1].aim));
ok('and the module names its faces to point at', (last().aim?.faces || []).length === 3,
   JSON.stringify(last().aim));

const fire = (kind, at, extra = {}) => {
  for (const f of $('canvas').listeners[kind] || []) f({ clientX: at[0], clientY: at[1], pointerId: 1, shiftKey: false, ...extra });
};
const pixel = name => {
  const f = (last().aim?.faces || []).find(g => g[2] === name);
  return f ? [400 + 400 * f[0], 250 - 250 * f[1]] : [-1, -1];
};
const scene = () => JSON.parse($('text').value);
const cooled = () => scene().domains.find(d => d.name === 'module').cooling[0];

// A plain drag first, while the face is still z-min, and let go on x-min's name: were every press a
// click, this one would write x-min. Afterwards it is too late to tell, since x-min is written.
let at = pixel('x-min');
const before = $('text').value, azimuth = sent[sent.length - 1].azimuth;
fire('pointerdown', [at[0] - 40, at[1]]); fire('pointermove', at); fire('pointerup', at);
ok('a plain drag turns the view and writes nothing',
   $('text').value === before && cooled().face === 'z-min' && sent[sent.length - 1].azimuth !== azimuth,
   `${cooled().face}; azimuth ${azimuth} -> ${sent[sent.length - 1].azimuth}`);

at = pixel('x-min');
fire('pointermove', at);
ok('the pointer over x-min reads it, beside the pointer',
   !$('pointer').hidden && $('pointer').textContent.startsWith('x-min · cell '), $('pointer').textContent);
fire('pointerdown', at); fire('pointerup', at);
ok('a click there makes the cooled face x-min in the scene\'s text', cooled().face === 'x-min',
   JSON.stringify(cooled()));
ok('and the status line says what was written', status().startsWith('module cooling 1: x-min'), status());
ok('and the entry is still the one pointed at once the text is checked again',
   await until(() => $('aim').value === COOLING && sent[sent.length - 1].aim === COOLING), $('aim').value);

at = pixel('x-min');
fire('pointermove', at);
const under = $('pointer').textContent.match(/cell (\d+), (\d+)/);
fire('pointerdown', at, { shiftKey: true }); fire('pointermove', at, { shiftKey: true });
fire('pointerup', at, { shiftKey: true });
const c = cooled();
ok('a shift-drag let go where it began writes the one cell the readout named',
   !!under && c.face === 'x-min' && JSON.stringify(c.from) === JSON.stringify([+under[1], +under[2]])
   && JSON.stringify(c.to) === JSON.stringify([+under[1] + 1, +under[2] + 1]),
   `${JSON.stringify(c)} under ${under?.[0]}`);

aimPick.value = '';
aimPick.onchange();
ok('choosing nothing sends no aim', !('aim' in sent[sent.length - 1]), JSON.stringify(sent[sent.length - 1].aim));
const still = $('text').value;
fire('pointerdown', at); fire('pointerup', at);
ok('and a click then writes nothing', $('text').value === still);

// --- a sweep, on scene 28 ----------------------------------------------------------------------
// The module's answers are held in selftest.mjs against the well's eigenvalue; here, what the page
// asks for, in what order, and what it builds from the answers.
const well = join(here, '..', 'pantometry-world', 'scenes', '28-an-eigenstate-that-does-not-move.json');
type(readFileSync(well, 'utf8'));
ok('scene 28 checks', await until(() => !$('run').disabled && $('summary').textContent.startsWith('an electron')),
   $('summary').textContent);
$('sweep').onclick();
ok('the sweep button opens the panel on the first number a domain states, at its own range',
   !$('sweeping').hidden && $('sw-value').value === '/domains/0/cells'
   && [$('sw-from').value, $('sw-to').value, $('sw-count').value].join() === '200,204,5'
   && $('sw-said').textContent === '5 run(s), at 200, 201, 202, 203, 204' && !$('sw-run').disabled,
   `${$('sw-value').value}: ${$('sw-from').value} to ${$('sw-to').value}, ${$('sw-count').value}; ${$('sw-said').textContent}`);
$('sw-value').value = '/domains/0/width_nm';
$('sw-value').onchange();
ok('choosing the width starts it at its own range',
   [$('sw-from').value, $('sw-to').value, $('sw-count').value].join() === '5,20,5'
   && $('sw-now').textContent === 'now 10 nm', `${$('sw-from').value} to ${$('sw-to').value}; ${$('sw-now').textContent}`);
$('sw-listed').value = '20, 5, ten';
$('sw-listed').oninput();
ok('values that do not parse are said, and run is greyed',
   $('sw-said').className === 'bad' && $('sw-said').textContent.endsWith('is not a number') && $('sw-run').disabled,
   $('sw-said').textContent);
$('sw-listed').value = '20, 5, 10';
$('sw-listed').oninput();
ok('written out, they take the range\'s place', $('sw-said').textContent === '3 run(s), at 20, 5, 10 nm'
   && !$('sw-run').disabled, $('sw-said').textContent);

const from = swept.length;
$('sw-run').onclick();
ok('run sweep runs it to the end and says so', await until(() => status() === 'swept 3 value(s)'), status());
const acts = swept.slice(from).map(([a]) => a.act);
ok('a value per step, each asked for after the last was shown',
   acts.filter(a => a === 'step').length === 3 && acts[0] === 'start'
   && acts.every((a, i) => a !== 'step' || acts[i + 1] === 'view'),
   acts.join(' '));
const cells = () => $('sw-table').children.map(tr => tr.children.map(td => td.textContent));
ok('the table: the width, and the first reading that moves, a row a value in the order they ran',
   JSON.stringify(cells()) === JSON.stringify([['particle.width_nm / nm', 'particle <x> / m'],
     ['20', '1.0000e-8'], ['5', '2.5000e-9'], ['10', '5.0000e-9']]), JSON.stringify(cells()));
const readingPick = $('sw-reading');
ok('the reading menu offers all three, on <x>',
   readingPick.children.map(o => o.textContent).join(', ') === 'particle norm, particle <x> / m, particle <E> / J'
   && readingPick.value === '1' && !readingPick.disabled, readingPick.children.map(o => o.textContent).join(', '));
readingPick.value = '2';
readingPick.onchange();
ok('choosing the energy asks for it and tabulates it',
   swept[swept.length - 1][0].column === 2 && cells()[0][1] === 'particle <E> / J' && /e-21$/.test(cells()[1][1]),
   JSON.stringify(cells()));
$('sw-value').value = '/domains/0/cells';
$('sw-value').onchange();
ok('choosing another value leaves the table of the sweep that ran', cells()[0][0] === 'particle.width_nm / nm'
   && cells().length === 4, JSON.stringify(cells()[0]));

created.length = 0;
$('sw-csv').onclick();
const link = created.find(e => e.tag === 'a');
const csv = blobs.length ? await blobs[blobs.length - 1].text() : '';
ok('save CSV hands over the table at full precision, under the value\'s name',
   link?.download === 'sweep-particle.width_nm.csv' && csv.split('\n')[0] ===
     'particle.width_nm,particle.norm,particle.<x> [m],particle.<E> [J],error'
   && csv.trim().split('\n').length === 4 && csv.includes('\n2e1,'), `${link?.download}: ${csv.slice(0, 120)}`);

// Stop, pressed while the second value's answer is coming back: nothing after it runs.
$('sw-value').value = '/domains/0/width_nm';
$('sw-value').onchange();
$('sw-from').value = '5'; $('sw-to').value = '20'; $('sw-count').value = '20'; $('sw-listed').value = '';
$('sw-listed').oninput();
onSwept = (asked, answer) => {
  if (asked.act === 'step' && answer.ran === 2) setTimeout(() => $('sw-stop').onclick(), 0);
};
const before20 = swept.length;
$('sw-run').onclick();
const stoppedSaid = 'stopped after 2 of 20 — the table is what ran';
ok('stop ends it between values', await until(() => status() === stoppedSaid), status());
onSwept = null;
const after = swept.slice(before20).map(([a]) => a.act);
ok('it ran two, asked the module to stop, and ran nothing more',
   after.filter(a => a === 'step').length === 2 && after.includes('stop')
   && after.lastIndexOf('step') < after.indexOf('stop'), after.join(' '));
ok('and the table is the two that ran, with how it ended', cells().length === 3
   && $('sw-ended').textContent === stoppedSaid && $('sw-stop').hidden && !$('sw-run').disabled,
   `${JSON.stringify(cells())}; ${$('sw-ended').textContent}`);
type('{');
ok('with the panel open, text that does not parse offers nothing to sweep, and run is greyed',
   await until(() => $('sw-now').textContent === 'this scene states no number to sweep — it has to parse first')
   && $('sw-run').disabled && $('sw-value').disabled && cells().length === 3,
   `${$('sw-now').textContent}; run disabled ${$('sw-run').disabled}`);

console.log(failures ? `page: ${failures} of ${claims} failed` : `page: all ${claims} held`);
process.exit(failures ? 1 : 0);
