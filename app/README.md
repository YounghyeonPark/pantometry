# The app: run, check, verify, view and edit

```sh
cd app
cargo run --release -- --help
cargo run --release -- run    pantometry-world/scenes/15-a-hot-spot-in-a-block.json out.html
cargo run --release -- view   out.json
cargo run --release -- edit   scene.json --run
```

One binary, named `pantometry`. It was four, in four workspaces: the scene format's CLI, a wgpu
viewer, an egui editor and a compute accelerator.

## Why one boundary and not four

The split existed for a reason that is still true, and the numbers are measured rather than argued:

| | external crates |
| --- | --- |
| the library, all twenty published crates | **12** |
| `bindings/python`, which is split out for this | 19 |
| `app/` — the viewer, the editor, the CLI and the accelerator, one workspace | 381 |

`deny.toml` gates every one of the library's twelve by licence, CI builds it with `--locked`, and
the same crates compile to `wasm32` and to Rust 1.78. None of that can carry a GPU stack, a window
toolkit or a libpython link. **Nothing in `crates/` depends on anything here.** The arrow points one
way and always did.

That argument is about the boundary between the library and everything above it. It was never an
argument for three boundaries *above* it. The viewer, the editor, the CLI and the accelerator are
all things you do to a run; they share the camera, the colour scale and the scene format; and they
were held apart by nothing but the order they were written in.

### What it bought

**`"device": "gpu"` works from the command line.** `pantometry-world` refuses that key on its own —
it has no device and cannot acquire one without a dependency tree the library's promises forbid — so
honouring it needed an application that linked both the format and an accelerator. There was no such
application, so the key had never been used end to end by anything.

The first run of `one_scene_two_devices`, which is the test that could not exist before, found three
defects at once:

| | |
| --- | --- |
| the mirror was never synced | `ledger`, `readings` and `as_field` are all `&self` and `Simulation::advance` never hands back a `&mut`, so the device's cells were read back at construction and never again. `peak` read **120.0000011 °C at every one of five frames** while the CPU's spot diffused to 20.34 |
| `as_field` was missing | so `capture` made no panel: no report view, no CSV field, no glTF, no USD, no viewer. The CLI said "no field and no bodies — not drawn" about a block |
| the ledger's scale was its own net | which is `Σ cᵢ(Tᵢ − T̄)`, identically zero for equal capacities. A relative tolerance against zero is not a tolerance, and once the mirror moved it fired on a correct run at `1.487e0` |

**And three `--exclude` flags went away.** The `wasm`, `wasm-determinism` and `msrv` jobs each
carried `--exclude pantometry-world`, because WebAssembly, determinism and the 1.78 floor are
promises the *library* makes and an application should not be held to them. Everything left in that
workspace is published and every one of it is held. An exclusion is a promise with a hole in it; the
hole is a workspace boundary cargo enforces now, rather than a flag somebody has to remember on
three lines.

### What it cost, stated rather than hidden

**`pantometry-world` left the library's `deny.toml`, so this workspace grew one.** It was a member
there, so its dependencies were licence-gated with the library's twelve; it is here now beside
stacks that had never been gated at all. `app/deny.toml` gates the 277 its three targets resolve, and its allow-list was built
by censusing what is actually here rather than by copying the library's.

Its first run found **four advisories**, all reached through `eframe` and none fixable from here:
two denial-of-service vulnerabilities in `quick-xml 0.30` (via `accesskit_unix` → `atspi` →
`zbus_xml`, which parses D-Bus introspection XML from the *local* accessibility bus, and whose
requirement `^0.30` has no patched release in range), and `paste` and `ttf-parser` unmaintained —
a proc macro that never reaches a binary, and the parser for the fonts egui embeds. Each went into
the ignore list with that argument beside it rather than as a bare id.

**The list is empty now, and none of the seven was argued away.** Three more arrived on 2026-10-18,
and six of the seven came in through eframe's `accesskit` feature, which nothing here used; it is
off. The seventh, `ttf-parser`, came two ways: through egui 0.31's epaint, which egui 0.34 replaced
with skrifa, and through winit's Adwaita title bar for GNOME's Wayland, which is off as well. The
cost of each is stated in `pantometry-app`'s Cargo.toml — no screen-reader tree, and a plain title
bar with no title text on a Wayland compositor that will not decorate windows itself. The library's
own twelve remain clean, and nothing in `crates/` depends on anything here.

**The thirty-four scenes left the library's gate**, and the five since were born here. Their
closed-form checks — scene 21's `2.6e-14`, scene 24's `8.4e-5`, scene 39's crack held under Rice's
strip — are among the strongest physics tests
in the repository, and `cargo test --locked --workspace` in the root no longer runs them. They run
here. `CLAUDE.md` says both gates, not one, and CI has a job for each.

## The crates

| | |
| --- | --- |
| `pantometry-app` | the binary. `main.rs` dispatches; `cli.rs`, `view.rs` and `edit.rs` are what used to be three `main`s |
| `pantometry-world` | the scene format, the `World` builder, the verify battery, and the forty-three scenes |
| `pantometry-gpu` | `Solid3D`'s stencil as a compute shader, with the CPU domain as the reference. Its own README |
| `viewer-core` | reads a run **file** and turns it into something a renderer can draw. No GPU, no window |
| `editor-core` | the GUI-free half of the editor: check, place, run, verify, and the geometry the viewport draws |
| `editor-wasm` | the same editor machinery compiled for a browser |

### `viewer-core` does not link the library, and now a test says so

It is the load-bearing decision in that crate: if a viewer can be written against the file and
nothing else, the wire format is complete. It has been worth it once already — a field carried a
grid and not the extent it was sampled over, so a 9×9×9 block framed as a nine-metre cube at the
origin, and the fix went into the *format*.

That used to be a workspace boundary. In one workspace `pantometry = { workspace = true }` is one
line away in any manifest, and `editor-core` — which links the library deliberately — sits beside it
sharing the same dependency table. `the_wire_format_is_enough` checks the manifest: nothing from
`crates/`, and still two serde crates, because a viewer that had grown a dozen dependencies could
satisfy the first half and have stopped being an independent reading of the format.

## The gate

Two workspaces, two gates. This one:

```sh
cd app
cargo fmt --all --check
cargo clippy --locked --workspace --all-targets -- -D warnings
# CI runs this job on Linux; a `cfg` that holds here can leave dead code there. No Linux linker.
cargo clippy --locked --workspace --all-targets --target x86_64-unknown-linux-gnu -- -D warnings
cargo test --locked --workspace
# The doctests on Linux too, in WSL, because CI compiles them there. See tools/doctest-linux.
bash ../tools/doctest-linux/run.sh
RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps
# The same for rustdoc: a link to an item a `cfg` holds to Windows is broken on Linux.
RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps --target x86_64-unknown-linux-gnu
cargo deny check
cargo build --locked -p editor-wasm --target wasm32-unknown-unknown
cargo build --locked --release -p editor-wasm --target wasm32-unknown-unknown
node editor-wasm/selftest.mjs     # the browser path, run -- see below
```

The last two lines run the browser editor: `editor-wasm/selftest.mjs` instantiates the `.wasm` the
page fetches and drives it through the page's exports under Node, which needs nothing the module
does not import, and last runs `editor-wasm/pagetest.mjs`, the page's own script on a fake
document against that module. Nothing ran it until 2026-09-29, and it had been failing one claim since
2026-09-09 — a scene it called clean, which the battery had since learned to fault correctly.

`cargo doc` is in it because this tree went unchecked for as long as it existed and had a broken
intra-doc link in `editor-core` from the day that file was written.

The device tests skip loudly on a machine with no adapter, and a runner has none. A software
rasteriser is deliberately not used: it would be checking a different implementation than anyone
runs. A skip that says why is a result; a skip that says nothing is the shape of a suite that has
stopped testing anything.
