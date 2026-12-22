# The editor, in a browser

```sh
cd app
cargo build --release -p editor-wasm --target wasm32-unknown-unknown
cp target/wasm32-unknown-unknown/release/editor_wasm.wasm site/
cd site && python -m http.server 8000      # any static server; wasm needs http, not file://
```

Then open `http://localhost:8000`. Edit the scene on the left, **run**, scrub the frames, and
**verify**. The physics is running in the tab: there is no backend, and nothing is uploaded.

**point at** sets where an entry is by pointing at the model, as the native editor's view does.
Choose a cooled face, a held or pressed one, a heat source or a region; the faces a click can
land on are named on the model and what the entry states is drawn on it. A click on a face sets
the entry's `face`; a shift-drag draws a patch on a cooled face, or a heat source's or a
region's footprint, keeping its depth; a plain drag still turns the view. The edit is written
into the text on the left and checked, so it can be read, kept or typed over like any other.

**sweep** opens a panel under the page: one number of the scene, a range for it or values written
out, a run per value, and the table and a chart of one reading against the value, filling in as
each run lands. It is the native editor's Run → Sweep a value… and `pantometry sweep`, through the
same `editor_core::sweep`, and **save CSV** writes what the CLI writes. Stop takes effect between
values. The table is of the sweep that ran: the scene is kept as it was when the sweep started, so
editing the text while it runs, or choosing another value, does not relabel what is there.

**section** cuts one side of the picture away at a plane normal to `z`, `x` or `y`, through the
middle of the scene to begin with; the slider moves it, in millimetres, and **keep the + side** turns
it round. What is drawn is ended on the plane, and a field is filled in on it, cell by cell, by the
native editor's `editor_core::field_cap`. Another scene opened from a file is cut through its own
middle; editing the text leaves the plane where it is. A click can still land on a face that is cut
away, as in the native editor.

## CAD

**add CAD**, or drop the files on the window. A `.json` dropped here is a scene and anything else
is a part, because guessing wrong about which is which is worse than having two ways in.

The bytes go into the wasm module and stay there. A scene's `parts` names a file:

```json
"parts": [
  { "stl": "bracket.stl", "material": "aluminium" },
  { "stl": "insert.stl",  "material": "copper" }
]
```

On a machine that string is a path. Here there is no filesystem, so it is the **name the file was
dropped under** — and the two are the same scene, which is the point rather than a convenience.
`World::build` reads from a disk, `World::build_with` reads from wherever it is given, and a test
asserts the same STL voxelises to the same block cell by cell from either source. If those could
diverge this page would be a demo: a thing that looks like the product and answers a slightly
different question.

Naming a file that is not here is refused, and the refusal lists the names that **are** — somebody
with three files in a tab and one misspelling should be told which spellings exist rather than
"not found".

### fit grid

The step between dropping a file and having a scene. A `parts` entry needs `cells` and `cell_mm`,
and nothing about a CAD file says what those should be — while getting them wrong does not fail:
a part finer than the grid rasterises to **nothing**, and the run is perfectly well behaved about a
different object.

**fit grid** rasterises the uploaded parts at every candidate cell size and prints what each one
cost. The ladder is a statement about the assembly rather than about millimetres — the thinnest
dimension of any part gets 1, 2, 4, 8 … cells — and every number in the table was measured rather
than predicted, because `Loss::volume_error` is a lattice-point count that can get *worse* under
refinement and change sign. The rule for the recommended row is one sentence, so it can be
disagreed with by reading the table: the coarsest grid on which every part is present, nothing was
undecidable, and the worst boundary fraction is under a half. The fragment it prints goes straight
into a `block` domain.

The same thing from a terminal is `pantometry-world fit part.stl [more.stl …] --cells N`.

### what each part is, and assembling them

Dropping CAD lists each file with a **material menu**, and the menu is asked for rather than typed
out here: it is `Substance::CATALOGUE` itself, fetched across the boundary, so a page cannot offer
a name the builder then refuses. A part nothing was chosen for is aluminium, which is what a
`block` defaults to.

**assemble** writes the scene. It takes the grid the fitter measured and the material each file was
tagged with, and composes the `block` domain that puts them all on one mesh — everything outside
the parts becoming void, which is what an assembly in air *is*. That is the last of the four steps
the browser was for: upload, say what each thing is, put them together, watch it run.

Everything a part costs is reported the way the CLI reports it: filled cells, volume error, how
much of it is in boundary cells, thin runs, triangles under a cell. A rib finer than the grid does
not fail, it *disappears*, and the run is perfectly well behaved about a different object.

## Why there is no server

The whole library compiles to `wasm32-unknown-unknown` — kernel, eleven domains, the scene
format, the builder and the view layer — so every question this page asks is answered locally by
the same code the CLI runs. A backend would only be a slower copy of what is already in the tab.

## Two shells, one core

`editor-core` holds checking, placement geometry, running, verifying and the rule that decides
what colour a field's cells are. The native window and this page are both shells over it, and
the camera is `viewer-core`'s in both — the same argument that kept one camera keeps one colour
rule. What is only in `editor-wasm` is marshalling and one projection loop; what is only here is
a canvas, a text box and an event loop.

## Checked without a browser

`node editor-wasm/selftest.mjs` instantiates the same `.wasm` the page fetches and exercises
every export: a scene checks, a bad scene reports `line:column`, an unchecked scene is refused,
a run produces its frames, the field becomes cells with **Planck's colours** and the canvas says
so, a cool field says *false colour* instead, and the battery returns its report. The module
imports nothing, so any host can run it — and a page nobody clicks proves as little as a window
nobody photographs.

That drives the module and runs no line of this page, so its last claim runs one that does:
`editor-wasm/pagetest.mjs` imports `index.html`'s own module script under Node, on a document
only as large as the page touches, and reads every draw request and answer at the module's
boundary. It boots, runs the opening block, cuts it with
a section from both sides and along another axis, is refused a scene that does not parse, runs scene
38 and colours its strip by its stress from the menu and back, then opens scene 25, points at its
cooled face and sets it by a click and a patch by a shift-drag, with a plain drag between that
turns the view and writes nothing, then sweeps scene 28's width from the panel, chooses a reading,
saves the CSV and stops a sweep of twenty after two — 60 claims, a count `selftest.mjs` pins so a claim that
stopped being reached fails it. Layout and paint it cannot see: the document
discards them, and a claim here is about what the page sent and what it built.

The CAD path is in there too, end to end in a host that is not a browser: the test writes a
**binary STL from the format's own layout**, hands it across the boundary, and checks that a
20 mm box on a 20 mm block fills all 64 cells — which is the claim that says the bytes were read
as millimetres and landed where the scene put them, rather than merely parsing. Then it forgets
the file and asserts the same scene is refused again, because a page that lets somebody remove a
part and keeps running the old bytes shows a stale answer as a fresh one.

That test earned its place immediately: it found that `run` would happily execute the last text
handed to `check` **even when the check had failed**, because the page's disabled button was the
only thing stopping it. The module refuses now, with the check's own message.
