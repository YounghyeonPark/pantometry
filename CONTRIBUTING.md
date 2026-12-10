# Contributing

Issues and pull requests are welcome. This file is short on process and long on the two or
three conventions that are unusual enough that a contributor would otherwise discover them by
having a change sent back.

## Run what CI runs

**Run it as a script.** The first line is load-bearing and the last line is how you know:

```sh
set -euo pipefail

cargo fmt --all --check
cargo clippy --locked --workspace --all-targets -- -D warnings
# CI's clippy runs on Linux, and a `cfg` that holds here can leave code there that nothing reads.
# Needs `rustup target add x86_64-unknown-linux-gnu`. It writes no Linux object code, so it needs no
# Linux linker; build scripts and proc-macros still run on this machine.
cargo clippy --locked --workspace --all-targets --target x86_64-unknown-linux-gnu -- -D warnings
cargo test --locked --workspace
cargo test --locked --workspace --release
RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps
# And rustdoc: a link to an item a `cfg` holds to Windows is broken on Linux, where CI documents.
RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps --target x86_64-unknown-linux-gnu
cargo deny check                       # needs `cargo install cargo-deny`

# The examples are tests that print.
for e in beam_hot_spot airy_pattern detector_snr room_modes melting lens_spots \
         heat_in_three_dimensions room_in_three_dimensions busbar_rating optical_bench \
         espresso_shot portafilter_flow ligand_binding aspirin_relaxes drug_candidate agents_quickstart readme_check; do
  cargo run --locked --release --example "$e"
done

# MSRV. CI has a `build (Rust 1.78)` job and this block did not have the step, while CLAUDE.md's
# copy of the same gate did — the two documents described two different gates, in both
# directions, and each was missing what the other had.
cargo +1.78 build --locked --workspace

echo "the gate passed"     # and if this line does not appear, it did not
```

**A change that touches no code** — prose, the agent team, CI's own files, the citation — can go
through `bash tools/prose-gate/run.sh` instead. It checks that condition itself and refuses
otherwise, then runs every test that reads what changed. See
[tools/prose-gate/README.md](tools/prose-gate/README.md).

### Why those jobs, and not others

Two of them enforce a claim rather than catch a typo. The suite runs on **Linux, macOS and
Windows** because `rng::tests::the_stream_is_pinned` asserts a hardcoded digest of ten thousand
draws: a platform that rounded differently would fail there rather than quietly render a different
image. And it runs again under **`wasm32-wasip1` in wasmtime**, because "and in WebAssembly" is a
claim about *results*, which compiling for the target does not establish.

`--locked` throughout, so a stale `Cargo.lock` fails the build rather than being silently updated:
CI compiles what a contributor compiled.

**CI's test jobs run the dev profile at opt-level 2, and this gate does not.** The unoptimised
suite took 22 minutes of CI's time on Linux and Windows and 3.5 times as long as the same suite at
opt-level 2, with the same tests passing, so CI sets `CARGO_PROFILE_DEV_OPT_LEVEL=2` on every step
that runs tests. Debug assertions and overflow checks stay on. What that moves is the only run at
opt-level 0: it happens here, in `cargo test` above, and nowhere else. This is one more reason the
gate is not a copy of what CI already did — it runs what CI has decided not to.

`-D warnings` is passed to clippy and rustdoc rather than set in `RUSTFLAGS`, because `RUSTFLAGS`
reaches dependencies too and would break the build on somebody else's warning. Clippy runs the
rustc lints as well, so our own warnings are still errors.

**The MSRV is set by the lockfile, not by the code.** CI builds on 1.78, and that number came out
of a failure worth recording: the job was first pinned at 1.75 and died with `failed to parse lock
file` before compiling anything, because `Cargo.lock` is format version 4 and cargo could not read
that until 1.78. The newest language feature in the workspace is `let ... else` from 1.65, so the
source would go lower.

Which floor applies depends on who is asking. A consumer depending on `pantometry-optics` never
receives this lockfile, so their constraint is the source and its dependencies. CI passes
`--locked` deliberately, so its constraint is the lockfile format. The declared `rust-version`
follows CI, because it is the stronger of the two and a declared MSRV should be a promise about
what has been compiled.

This block carried three `--exclude pantometry-world` flags for as long as that application was a
member of this workspace: WebAssembly, determinism and the 1.78 floor are promises the *library*
makes to the people who depend on it, and an unpublished application with no dependents was not
held to them. The application lives in [`app/`](app/README.md) now, which is its own workspace and
which cargo keeps out of this one, so there is nothing left to exclude and every member here is
published and held to all three.

### This gate has reported a result it had not earned, eighteen times

**This table is the index, and it is the only place the count is kept.** It used to say eight while
holding six rows, with eight more instances described in the prose below it and one described only
in `CLAUDE.md` — which said this file "has all eight" and then narrated a ninth of its own. Two
documents numbering two different sets is the same defect as a stale count, so the numbering lives
here and `CLAUDE.md` points at it. `the_unearned_passes_are_counted_where_they_are_listed` holds
this heading, the two sentences in `CLAUDE.md` that state the count and `CHANGELOG.md`'s preamble
to these rows.

The first six are one mistake — reading the *output* of a check as evidence the check **ran** —
and the rest are the ways that is not the only one.

| | what was done | what happened |
| --- | --- | --- |
| 1 | unchained lines | a failure in the middle scrolled past and the last line's status was read as the gate's |
| 2 | `... \|\| break` in the examples loop | one example failed, the loop stopped, and the only symptom was output that was not there |
| 3 | `cargo clippy ... ; echo OK` | a version bump had invalidated `Cargo.lock`, so `--locked` refused to start and `OK` printed anyway |
| 4 | `cargo clippy ... \| tail -1` under `set -e` | a pipeline's exit status is its **last** command's, and `tail` succeeded. This is what `pipefail` is for |
| 5 | `cargo publish` twice per crate, once through `grep` and once to read `$?` | the first call published, the second failed with "already exists", and the release loop stopped on its first crate |
| 6 | a script that edited two files, then `cargo fmt --all --check`, then committed | the script wrote the first file, raised on the second file's anchor, and **the commit still ran** — unformatted code and half a changelog, red on `main` |
| 7 | `gh run watch --exit-status` | returned zero with a job still `queued` |
| 8 | `gh run list --limit 1` after a push | that is the **previous** commit's run, and with `cancel-in-progress` it had five jobs `cancelled` — neither a pass nor a failure |
| 9 | a checkout that moved, without `cargo clean` | binaries kept the old `env!("CARGO_MANIFEST_DIR")`; six tests would have validated the *old* tree and printed `ok` had it still been on disk |
| 10 | `grep FAILED` over a test log still being written | `cargo test` was in the background and the failing binary had not run yet. `4a3654f` shipped `heat_crosses_a_join_and_not_a_gap` failing and it reached `main` |
| 11 | a test that reads a file, without `cfg(not(target_family = "wasm"))` | twenty-seven checks green here, `test (wasm32-wasip1, wasmtime)` red |
| 12 | `catch_unwind` in a test compiled for `wasm32` | that target is `panic="abort"`, so it caught nothing; compiled clean under `--no-run` and trapped in CI with exit 134 |
| 13 | clippy **1.96** locally against CI's **1.98** | two lints that do not exist in 1.96 were failing every job that runs clippy, and both workspaces' gates were green |
| 14 | the library gate alone, with `app/` unrun | `native viewer` and `gpu accelerator` sat red on `main` over `cargo fmt`, twenty steps passing on every commit in between |
| 15 | a change *inside* the library that broke a workspace outside it | `extent_m` on `PanelData::Field` made the viewer's `deny_unknown_fields` reader refuse every run file, with the gate green |
| 16 | two gate runs writing one log | a stopped run's child kept going, the new one truncated the log under it, and a twenty-four-step gate produced forty-four markers and both verdicts |
| 17 | the `wasm32-wasip1` tests compiled with `--no-run` and not run | `documented_version` had no wasm `cfg` and compiled, as a missing `cfg` always does; under wasmtime it had passed over nothing on every commit, and when `81c7dae` made that a failure CI went red with every step here green |
| 18 | clippy for this machine's target, `x86_64-pc-windows-gnu`, and no other | `ea2088c` held a pinned test to `windows-gnu` with a `cfg` and left the constant it reads without one; on Linux nothing read it, and CI's `fmt, clippy, docs` refused it under `-D warnings` with every step here green |

### Run it **once**, and make a second run refuse

The entries above are all about reading a check's output as evidence it ran. This one is about
reading a **log** that had two authors, and it is the first where the thing this document calls
the authority was itself the unreliable part.

A gate run was stopped and its child kept going. A second run started, truncated the log under
the first, and the two interleaved. What came out for a twenty-four-step gate:

- **forty-four** step markers rather than twenty-four, twenty of the steps appearing twice,
- `the gate passed` **and** `THE GATE DID NOT PASS`, both in one file,
- and the first of those was read, and reported, before the count was.

Stopping a gate does not stop what it started. Nothing in `set -e`, `&&`, or one-check-per-command
helps: each individual check really did run and really did report its own exit code, and the
arithmetic on top of them was over two runs.

The fix is a lock the second run cannot take, so that it refuses instead of joining in:

```sh
if ! (set -o noclobber; echo $$ > "$L.lock") 2>/dev/null; then
  echo "another run holds $L.lock (pid $(cat "$L.lock" 2>/dev/null)) -- refusing"
  exit 98
fi
trap 'rm -f "$L.lock"' EXIT
```

And the cheap check that catches it having happened anyway: the number of step markers in the log
has to equal the number of steps, and no step may appear twice.

### `set -euo pipefail` is not the fix it looks like, and that is measured

The sixth entry above happened **with `set -eo pipefail` on the first line**, which is why this is
longer than a one-line warning. Measured in the shell these commands actually run in:

```sh
( set -e; false; echo "reached" )                    # prints "reached", exits 0
python -c "raise SystemExit(1)" && echo "reached"    # exits 1
python -c "raise SystemExit(1)" || exit 1            # exits 1
bash -c 'set -e; false; echo "reached"'              # exits 1
```

`set -e` does not take effect in a pasted block here — not even for a builtin. It works in a fresh
`bash -c`, so the option is right and the **paste** is what defeats it.

So: save the gate as a file and run the file, chain every step with `&&`, or run each check as its own
command and read its exit code. The last is what caught the sixth one after three shell guards had
not. And a doubled command is caught by none of them — running each check **once** is the only fix for
that.

**Entry 10, which reached `main`.** `cargo test --locked --workspace` takes long enough here to be
moved to the background, and its output file is then a transcript that is still being written — so
a `grep` over it for `FAILED` finds nothing, because the failing binary has not run yet. Commit
`4a3654f` shipped `heat_crosses_a_join_and_not_a_gap` failing on that reading, and it was found a
commit later by a clean worktree at that sha rather than by the gate. Nor by CI: no run exists for
`4a3654f`. It went up in one push whose tip, `3f53fde`, was fourteen commits later, CI runs a push's
tip, and by then the test was fixed. Reading a partial file is the same mistake as reading a
roll-up: wait for the exit code, and read *that*. The claim that a test suite passed is the one
claim in this repository that has never survived being inferred.

This paragraph called entry 10 the first to reach `main`, and entry 17 the second, until
2026-11-16. Measured against CI's history that day, entries 6, 10, 11, 12, 13, 14, 15, 17 and 18
reached it. CI went red on seven of them. For 6 the run was `cancelled` by the next push, after
`fmt, clippy, docs` had already failed. For 10 and 15 no run exists at the commit, because each
went up in a push whose tip was a later one. Neither a run nor a commit message ties any other
entry to `main`.

Two more of the same shape, outside the shell.

`gh run watch --exit-status` has returned zero with a job still `queued`, so a run was read as green
before a job had started — ask each job for its own `conclusion`.

And `gh run list --limit 1` immediately after a push returns the run for the **previous** commit,
because the new one has not been created yet. Read once that way, a force-push's run was mistaken for
the run of the commit after it — and that run had five jobs `cancelled`, which is neither a pass nor a
failure and would have been reported as one or the other. Select by `headSha`:

```sh
SHA=$(git rev-parse HEAD)
gh run list --limit 10 --json databaseId,headSha -q ".[] | select(.headSha==\"$SHA\") | .databaseId"
```

`cancelled` is its own outcome and worth naming. `concurrency: cancel-in-progress: true` is on this
workflow, so any push supersedes the run before it — which is right, and means a run found by recency
rather than by SHA is quite likely to be one that was killed.

And a script that edits several files fails **halfway**, not cleanly. The mild version writes nothing
while having already printed success for the edits it thought it made; the version that reached `main`
wrote the first file and raised on the second's anchor — a `130x` where the file says `130×` — leaving
a tree that was neither the old state nor the new one. Check every anchor **before** writing any file.
That costs one pass over the inputs and is the difference between an edit that did not happen and an
edit that half did.

The eighth is the only one in the failure direction, and it earned its place by how close it came to
being a pass. This checkout moved from `C:\dev\pantometry-core` to `C:\dev\pantometry`, and the next
`cargo test` re-linked and ran a binary compiled before the move, with the old path still baked in
through `env!("CARGO_MANIFEST_DIR")` — cargo's fingerprint survived a change to an environment
variable its own dep-info records. Six citation tests panicked reading files from a directory that no
longer existed, which is the loud version; had the old checkout still been on disk, the same six would
have validated *its* files and printed `ok` — a verdict about a tree that is not the one being
committed. So: after a checkout moves, `cargo clean` **every workspace in it** before believing
anything a gate says — this tree has three, each with its own `target/`, and the viewer's suite
failed the same way the library's had, five tests reading fixtures from the dead path. A binary's
dep-info (`target/debug/deps/*.d`) states the `CARGO_MANIFEST_DIR` it was really compiled with,
which is how this one was diagnosed.

CI additionally builds on Rust 1.78, builds for `wasm32-unknown-unknown`, and runs the whole
suite under `wasm32-wasip1` with wasmtime. Those three catch different things and none of them
is decoration — see below.

### The two targets, and the `cfg` a document test needs

```sh
CARGO_TARGET_WASM32_WASIP1_RUNNER=wasmtime CARGO_PROFILE_DEV_OPT_LEVEL=2 \
  cargo test --locked --workspace --target wasm32-wasip1
cargo build --locked --workspace --target wasm32-unknown-unknown
```

**Run, not compiled.** This block used to say `--no-run` and leave the running to CI's
`test (wasm32-wasip1, wasmtime)` job, on the grounds that compiling catches a test that reads a
document off a disk and has no `#![cfg(not(target_family = "wasm"))]`. It does not: a missing `cfg`
compiles, always, and what it does is decided only when the binary runs with no repository to read.
Sometimes the "a check that stopped finding things would pass forever" assertion fires —
`the_documents_link_to_things_that_exist` shipped without the line, twenty-seven checks green — and
sometimes nothing fires at all: `documented_version` read the missing repository as "packaged" and
passed over nothing under wasmtime on every commit, until `81c7dae` made that a failure and CI was
the first to run it (entry 17 above). `counts_in_prose` and `citation_is_valid` carry the line.

Use the wasmtime release CI pins — the version and the hash are in `.github/workflows/ci.yml` — and the
same `opt-level`, which is CI's for the reason given there. `CARGO_TARGET_WASM32_WASIP1_RUNNER` takes
a full path if wasmtime is not on `PATH`. Measured on 2026-11-07 on Windows with v49.0.0's zip,
checked against the digest the release API reports for it: 1427 passed and 85 ignored, 312 s with
the build cold.

**The second kind of miss is a different mechanism.** `rustc --print cfg
--target wasm32-wasip1` says `panic="abort"`, so `catch_unwind` compiles there and catches nothing:
a test that used it to check that a constructor refuses bad input compiled clean under `--no-run`
and trapped in CI with `wasm trap: unreachable` and exit 134 — the assertion firing as designed and
taking the process with it. The guard is `#[cfg(panic = "unwind")]` on the part that needs
unwinding, not on the test. This one can also be checked without wasmtime: `rustc --print cfg` gives
the target's panic strategy, and the panic message's absence from the `wasm32-wasip1` binary —
beside the strings either side of it, which are present — says the block was compiled out.

### What the gate does not cover, and where those live instead

The gate is the toolchain a Rust change needs. Three things need another one, and each is its own
CI job with its own procedure:

| | needs | run it with |
| --- | --- | --- |
| `bindings/python` | maturin, a Python | `bindings/python/README.md` |
| `app/` — the CLI, the viewer, the editor, the accelerator | its own workspace and lockfile, and a GL context for the shaded viewport | `app/README.md` |
| the HTML report's viewer | node | `node tools/report-check/check.js <report.html>` |

The last is new and is worth a sentence, because it closes a gap that had been open since the
report existed: `pantometry-view::report` inlines about four hundred lines of JavaScript into every
page it writes, and **nothing had ever executed it.** Every test asserted on the HTML as a string
— the page contains a canvas with this `data-kind`, the page mentions that unit, the page has
seven cards — and all of those pass just as well when the viewer throws on its first line and the
reader gets a column of empty boxes. `tools/report-check` runs it against a stub canvas and
asserts on what it drew.

Its README carries one finding worth reading before writing any harness: the first version ran the
viewer under `vm.runInContext` and reported the volume renderer at 118 ms a frame. A `vm` context
costs 30x on hot numeric code — 133 ms against 3964 ms on one identical loop — so the renderer was
4 ms and an afternoon went into optimising something that was not slow. **A harness is a thing
that produces results, and it needs the same suspicion as a test.**

### The gate has to be on the toolchain CI uses

Nothing pins a version — CI takes `dtolnay/rust-toolchain@stable`, so **stable is the contract** and
a local gate on anything older is reporting about a different repository.

It has happened, and it looked like success: the gate was clippy **1.96** while CI had moved to
**1.98**, and two lints that do not exist in 1.96 were failing every job that runs clippy. Both
gates were green. `rustup update` first, and if that brings new lints in, they were already failing
CI and this is when you find out rather than after a push.

**And on the target CI uses.** CI's clippy runs on `ubuntu-latest`, and a gate on another platform
checks a different set of `cfg`s. `ea2088c` pinned a digest of the classical Ewald sum that only
`x86_64-pc-windows-gnu` reproduces, because its phases come from the platform's `sin_cos`, and put
the `cfg` on the test but not on the constant the test reads. Everywhere else that constant was
dead code: clippy here checked the one platform where it is read, and CI's refused it (entry 18). The second clippy
line in the block above checks the library as Linux sees it, and `app/`'s block has the same line.
Clippy writes no Linux object code, so the step needs the target's standard library and no Linux
linker. Build scripts and proc-macros still compile and run on this machine, and today none of them
needs a Linux library: `wayland-sys` would ask `pkg-config` for one, and does not because `winit`'s
`wayland-dlopen` feature is on. A dependency that did need one would make this step fail here and
pass in CI, which is the loud direction. With that `cfg` removed again, the Linux clippy line fails
on the constant and the line before it passes.

Rustdoc has the same blind spot. CI documents on Linux too, and a doc link to an item a `cfg` holds
to Windows resolves here and is broken there, which `-D warnings` refuses and clippy, which reads
doc comments, never resolves. So both blocks document for Linux as well. On 2026-11-14 a public
`#[cfg(windows)]` function, with another public function whose doc links to it, failed that line in
each workspace, with the host's `cargo doc` and both clippy lines green. No public item in either
workspace is held to one platform today, so it has caught nothing yet. Doctests are what it does
not reach, because rustdoc compiles them only under `cargo test`. The library's also run under
`wasm32-wasip1`, where `cfg(windows)` is false as well. `app/`'s run under `cargo test` here, and
on Linux through `tools/doctest-linux/run.sh`, which runs them in WSL as CI's `the app` job runs
them on ubuntu. There is one today, in `pantometry-gpu`. Until 2026-11-17 this paragraph said
that compiling them for Linux here would need a Linux linker, and this machine had one, in WSL's
Ubuntu. On that day a doctest calling a `#[cfg(windows)]` function passed `cargo test` here and
both Linux lines, and failed that step alone.

The MSRV job is the other half of the same rule and points the other way: `crates/` is built with
**1.78** and a lint suggesting something stabilised after that is a suggestion to break a promise.
Both `#[allow]`s in `pantometry-shape/src/voxels.rs` are there for exactly that, with the version
each suggestion needs written beside it. `app/` has no floor and takes the suggestions.

### A green gate is not a green CI, and this tree has three workspaces

The gate formats, lints and tests **one** of them. `app/` and `bindings/python` each have their own
lockfile, their own dependency tree and their own CI job, and the gate touches none of them.

It was five. `runtime/viewer`, `runtime/editor` and `runtime/gpu` were three separate workspaces
above the library, which is three boundaries where the argument only ever supported one — see
`app/README.md`. Merging them did not make this section unnecessary: it made it two workspaces to
remember instead of four.

Found the ordinary way, which is by looking: two jobs had been failing on `main` — `native viewer`
and `gpu accelerator` — both on `cargo fmt --check`, over one over-long `eprintln!` and one
over-long function signature. Twenty steps had passed on every commit in between.

Worse than formatting, and the reason this is a section rather than a footnote: a change *inside*
the library can break a workspace outside it and the gate cannot see that either. Adding
`extent_m` to `PanelData::Field` made `pantometry-view::to_json` write a key the viewer's
`deny_unknown_fields` reader refused, so every run file the library produced stopped opening —
while the gate stayed green, because nothing in `crates/` reads that format back.

So, before a commit that changes a **wire format, a public type in `pantometry-scene`, or anything
`pantometry-view` writes**, run `app/` too — and in fact run it before any commit, because the
thirty-eight scenes and their closed-form checks live there now:

```sh
cd app
cargo fmt --all --check
cargo clippy --locked --workspace --all-targets -- -D warnings
cargo clippy --locked --workspace --all-targets --target x86_64-unknown-linux-gnu -- -D warnings
cargo test --locked --workspace
bash ../tools/doctest-linux/run.sh   # the doctests on Linux too, in WSL -- see its README
RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps
RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps --target x86_64-unknown-linux-gnu
cargo deny check
cargo build --locked -p editor-wasm --target wasm32-unknown-unknown
cargo build --locked --release -p editor-wasm --target wasm32-unknown-unknown
node editor-wasm/selftest.mjs     # the browser path, run -- see app/README.md
```

And read the jobs, not the roll-up: `gh run view <id> --json jobs` gives each one its own
`conclusion`, which is how those two were found still failing under a run whose summary nobody had
opened.

The block's last two lines run the browser editor: the release build is the `.wasm` the page
fetches, and `selftest.mjs` drives it through the page's own exports under Node. `CLAUDE.md` and
`app/README.md` have had them since `e031626`, on 2026-09-29, and this block went on without them
for forty-seven days, because nothing compared the copies but their example loops.
`every_written_out_gate_runs_the_same_commands`, in `counts_in_prose`, now holds every copy of a
gate in these three documents, the library's wasm lines included, to the same commands in the same
order; only where wasmtime is may differ. Against this block as it was, it failed on those two
lines, and with them it passes.

## The conventions that are not obvious

### Check against a closed form, never against another implementation

A test that compares a function to a second implementation of the same idea passes when both
are wrong in the same way, which is the usual way to be wrong. So every claim here is checked
against something structurally different: an analytic result, an exactly known limit, a
quantity computed by a different route, or a convergence *rate*.

That last one is worth naming, because it caught a real defect. The acoustic domain read every
room mode 1.4% low, which looks exactly like discretisation error and invites a loose
tolerance. What showed it was not discretisation was that refining the grid **halved** the
error instead of quartering it — a second-order scheme converging at first order means the
boundary condition is wrong. No single run could have said that.

**A closed form is exact as mathematics and has to be evaluated as arithmetic.** A tolerance that
counts only what the *code* rounds is too tight by whatever the *reference* rounds, and the
difference can be a platform. `pantometry-protein` compares its eigenvalues against
`4 sin²(jπ/2N)`: exact, and evaluated with the platform's `sin`, which is not correctly rounded,
is not required to be, and is not the same function on two machines. The floor counted the
solver's rotations and nothing else, and it held here — error exactly zero — and on Ubuntu and
macOS, and failed on CI's Windows runner at `8.88e-16` against `4.44e-16`. One ulp for `sin`, one
more for squaring it, half for rounding the square: three, and the bound is now `rotations + 3`.

The library's own answers did not move. Everything it computes uses `+ - * / sqrt`, all of which
IEEE-754 defines exactly, so "bit-for-bit across platforms" still holds — what varied was the
thing it was being checked against, which is the one place in that crate where a platform can
differ at all.

### A tolerance has to be earned

`1e-9` because the arithmetic earns it, or `2e-2` because a penalty contact is a non-smooth
potential and the symplectic bound does not apply. Never a number chosen because it made the
test pass. If a tolerance is loose, the comment says which physical or numerical effect is
using up the budget.

Judge a residual against a **scale**, not against itself. A correct system's net conserved
quantity is often exactly zero, so a relative tolerance on it is meaningless; `Ledger` records
the largest contribution beside the total for this reason, and `Violation` carries it.

### Nothing is random, and nothing consults a clock

Fixed steps, no wall clock, no unordered reduction. Randomness comes from
`Rng::for_index(seed, index)`, which hashes a work item into its own stateless stream — so
results are identical whatever order the work is done in, and a parallel run agrees with a
serial one bit for bit. `rng::tests::the_stream_is_pinned` fixes the generator's output as a
constant, and **changing that constant is never the fix**.

This is also why the `wasm32-wasip1` job exists. It runs the pinned digest and every
closed-form comparison under a different target, so a platform that rounded differently would
fail there rather than quietly producing different physics.

**The promise is about operations, and only some operations keep it.** IEEE-754 makes `+ − × ÷`
and `sqrt` correctly rounded, so the same everywhere. It does not do that for `exp`, `ln`, `sin`,
`cos` or `tanh`: `f64::exp` and the rest call the platform's C library, which is a different
function on two machines. **`pantometry_core::math::{exp, ln, sin_cos_turns}` are the
workspace's own** — original code written from published methods, under the crate's own licence
— built from the first set in a written order, with no fused multiply–add, held within 0.520,
0.508 and 0.503 ulp of mpmath, and `math::tests::the_bits_are_pinned` and
`the_sin_cos_bits_are_pinned` pin their bits, which the platform matrix, the release job and
`wasm32-wasip1` all run. `sin_cos_turns(t)` is `(sin 2πt, cos 2πt)`, in turns so that its
reduction is exact. A hot path that needs any of them should call them; generalized Born calls
`exp` and `ln`, and every sampler on `Rng` calls them: `gaussian`, `normal` and `poisson`,
`in_disc`, `on_sphere`, `on_hemisphere` and `cosine_hemisphere`, with
`rng::tests::the_samplers_are_pinned` holding all seven beside the stream's own digest. Every
other transcendental is still the platform's, and a result that passes through one repeats on one
machine and is not promised across machines. Say so where it happens, as `pantometry-forcefield`
does.

### The kernel must never depend on a domain

`pantometry-core` knows about conservation, integration, scheduling and boundaries. It knows
nothing about light, heat, motion, sound, electricity or matter. If a new physics needs the kernel changed,
the kernel was wrong — with one narrow exception, which is that the *coupling mechanism* itself
can turn out to be under-specified. That happened once and `ARCHITECTURE.md` explains why it was not a
violation of the rule.

Domain crates do not depend on each other either. Rustdoc enforces this in a way worth
knowing: an intra-doc link from `pantometry-acoustic` to `Bar1D` does not resolve, because the
dependency is not there, and `-D warnings` turns that into a build failure.

The same rule runs the other way for the two layers above the domains. `pantometry-scene` and
`pantometry-view` depend on the kernel and on each other, and on **no domain at all** — so a physics
added tomorrow is captured and drawn without either being edited. Each proves that rather than
asserting it: the scene layer's test defines a physics inside the test file, and the view
layer's tests are driven by frames written out by hand. A test that ran a real simulation could
not tell *the right view for this shape of data* apart from *the right view for that domain*.

### Every public item is documented

`#![deny(missing_docs)]` in all **twenty-five** crates. A one-line summary that names the unit is enough
for a constructor; anything with a trap in it should say what the trap is.

### Say what was wrong, not only what changed

Commit messages here record the mistake as well as the fix, because the mistake is usually the
more useful half. Several of them document a wrong assumption of the author's that the tests
caught — which grid a boundary condition belongs to, why a statistical test passed on one seed
and not on three others, why an obvious-looking neighbour shell turned out to discriminate
nothing. If you find something like that, write it down.

## What a good pull request looks like

- One idea. A fix and a refactor in the same change are two changes.
- Tests that would fail without it, checked against something independent.
- No new dependency without saying what it buys. The library's workspace has twelve, three of which
  reach a *published* artifact, and `deny.toml` gates the licences; `app/` is a workspace of its
  own and has a `deny.toml` of its own.
- `cargo fmt` clean and `clippy -D warnings` clean.

## Reporting something

An issue with a failing case is worth more than a description. If it is a physics
disagreement, the most useful form is: what the code produced, what the closed form says, and
how the two diverge as something is refined.

## Licence

By contributing you agree that your work is dual-licensed under MIT and Apache-2.0, as the
rest of the workspace is. The README's licence section states this in the standard wording.
