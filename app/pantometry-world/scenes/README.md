# Scenes

Forty-eight worlds described as data, covering **all fourteen** of the library's domains — `forcefield`, the last to arrive, has one now that it has energies to show: aspirin relaxing out of a clash, `33`. Before it, `pharmacokinetic` was the last one without a scene, and what kept it out was never that a compartment has nowhere to be drawn: `network` is the same shape and three scenes state it — forty-seven of them
one question at a time, and one that is actually a world. The count above this line used to read
"twenty-seven of them ... and one", which is twenty-eight and was never the number of files in this
directory; **twenty-five** state a single kind of domain and twenty-three state more, so no split of them
into "one physics" and "a world" was ever going to be a count of anything. Nothing here is Rust: the
physics, the resolution, the coupling and the run length are all in the file, and the same
binary runs all of them.

```sh
cd app
cargo run --release -- pantometry-world/scenes/03-room-pulse.json
cargo run --release -- run pantometry-world/scenes/03-room-pulse.json out.svg
cargo run --release -- check pantometry-world/scenes/03-room-pulse.json
```

`--check` parses and builds without running: the format version, the domain names, a `tracks`
pointing at a node the scene defines. It reports a parse failure as `file:line:column` with the
keys that were expected, which is what an editor puts a squiggle under. CI runs it over every
scene, because it would otherwise be the one entry point nothing exercises.

Every file carries a `format` number, and **absence means 1** — which is what all forty-eight here
are: nothing has yet changed what an existing key means. A version this build cannot read is refused
rather than half-run: `deny_unknown_fields` catches a key that was *added*, but not one whose
meaning changed, and that is what the number is for.

No second argument prints the numbers and checks them. A second argument writes an asset, and
**the extension chooses which** — because a run has several shapes and only one is a picture:

| | |
| --- | --- |
| `out.html` | A report that **picks a view per domain from its shape**, and opens in a browser. A 3D field gets two: a rotatable render and every slice |
| `out.svg` | A filmstrip: every frame on one page, one colour scale throughout so frames compare |
| `out.csv` | Every domain's scalars over time, one row per frame, units in the header |
| `out.json` | The frames themselves — fields as grids, bodies as positions in space, readings beside them |
| `out.gltf` | The last frame as **surfaces** — a field's boundary, a body's sphere, with normals — for Blender, three.js or any glTF reader |
| `out.usda` | The **whole run** as USD: geometry, colour and every domain's scalars, animated on a timeline, for usdview, Omniverse, Houdini or Maya |
| `out.pvd` | Every frame's **numbers**, for ParaView or VisIt: a field as image data (a centred field's values on its cells), bodies, paths and surfaces as poly data, on the time slider, with the datasets in `out/`. `out.vtm` is the last frame alone. A structure is one dataset here: its `|u|`, its displacement along each axis and as one vector — the one ParaView's *Warp By Vector* takes — and its von Mises stress and plastic or creep strain on its cells, so the warped part can be coloured by its stress. Each is a panel of its own in `.json`; `.gltf` and `.usda` draw the structure once |

The editor's **File → Export run…** writes the same files for a run it finished, through the same
function.

`.csv` is the one that reaches the domains a picture cannot. Twenty of these forty-eight scenes have
a domain with no field and no bodies, and for several the scalar *is* the result: `13` is about a
winding whose resistance follows its own temperature, and it drew nothing at all. As a table it
shows the feedback directly — 12.46 W at 25 °C rising to 16.01 W at 99 °C, with the resistance
going 3.11 to 4.00 Ω beside it.

`.html` is for someone who can state a simulation and does not want to decide how to draw it.
The shape of the data makes the choice, not the domain's name: scalars over time become a line
chart, a 1D field a profile over a ghost of the whole run, a 2D field an animated heatmap, and
bodies a rotatable depth-sorted scene. A new domain gets a sensible picture without the reporter
learning about it — which is the same reason `Domain::as_field` exists.

One scale per panel, fixed across every frame, in all four views. A frame that rescales makes a
quantity *look* constant while it changes by orders of magnitude, and that is the one thing a
picture of a simulation must never do.

And the picture has numbers on it. Every spatial axis is in metres — a room is 4.4 m by 3.1 m and
not "61 x 43" — because a field carries the box it was sampled over; hovering reads back the
sample under the cursor, its index, its position and its value; the scalar chart groups series by
unit so two temperatures forty kelvin apart no longer draw the same line; and the colour scale is
built in CIE LCh so a larger value is never darker than a smaller one. The scale that shipped
before this ran backwards for 89 of its 255 steps.

**All four writers are `pantometry-view`, and none of them is this application's.** This crate is
`publish = false`, so while they lived here they were unreachable — a consumer who could state a
simulation could not draw it. `pantometry_view::{html, svg, readings_csv, to_json}` takes the frames
`pantometry_scene::capture` produces, and everything the table above describes is available to any
program without going near a scene file.

`.gltf` is the one that leaves this workspace. **Thirty-nine** of the forty-eight scenes have geometry
to export — bodies, ray paths, a 3D field as its cell centres — and the other **nine** are
**refused with a reason** rather than written as an empty scene: a 1D or 2D field is a graph, not
something to put in a 3D viewer, and the message says which panel and why.

Those two were nineteen and ten, and had been wrong by three in each direction for long enough that
nothing records when they stopped being right. The first moved again at 0.21.0, when a protein's
alpha carbons became a thirty-first scene with bodies to export; the second did not, and moved
when a compartment model with nothing to place became the thirty-second. The first moved again when
aspirin's atoms became a thirty-third scene with bodies to export, measured for that scene alone on
2026-10-02 (a glTF of its 21 atoms as spheres; the bonds are not in it, because the glTF writer draws bodies and not what joins them). The second moved again when a tablet became a
thirty-fourth scene with nothing to place, refused on 2026-10-19 with the thirty-second's message.
Nothing counts them: `counts_in_prose.rs` guards the
*total* half of this sentence and says in its own doc why it leaves the numerator alone — a
numerator is a different count with a different source, and this one needs every scene exported to
establish. So it is a **release-time** count now, with the command in `RELEASING.md`, rather than a
number somebody remembers. Measured again 2026-12-19, at 0.25.0, and the four scenes of balls
exported one by one on 2026-12-23, scenes 44 and 45 on 2026-12-25, scene 46 on 2026-12-26, scene 47 on 2026-12-27, and scene 48 on 2026-12-29.

The recommendation on record is to export into the rendering tools rather than rebuild them. This
is that, and it cost no dependency: glTF is JSON with the binary base64'd inside it, which is the
same reason SVG was chosen over a raster format.

Nothing generated is committed — with three exceptions, and they are named so that this sentence stays true. `tools/presets` writes `presets.rs` and the chooser's tiles, which are build *inputs* rather than outputs and cannot be produced without a GPU; `tools/parts` writes the six STL solids a `block` domain names, which a scene needs on disk before it runs; `tools/math-reference` writes the four tables `pantometry_core::math`'s `exp`, `ln`, and sine and cosine are tested against, which need mpmath to make. All three are inputs, and all three are held against something other than the script that wrote them.

`cargo run --release -- emit scene.json`, from `app/`, writes a starting point.

## Sound — `pantometry-acoustic`

| Scene | What it shows |
| --- | --- |
| `01-room-mode` | The (1,1) mode of a 4.4 × 3.1 m room: the whole field breathing in and out together, one nodal line each way |
| `02-room-higher-mode` | The (3,2) mode of the same room — more nodal lines, a higher note, and a shorter run to catch it |
| `03-room-pulse` | A clap near a corner. No standing shape, so it travels, reflects off all four walls and interferes with itself |
| `16-a-room-with-a-ceiling` | The same room with a **ceiling**, released in its oblique (1,1,1) mode. 97.46 Hz, and the peak rides `\|cos(2πft)\|` to within 0.3% at 23 nodes across |

`16` is the scene `01`–`03` cannot be. A floor plan does not have the floor-to-ceiling mode
inaccurately; it does not have it. At 2.4 m that mode is 71 Hz, and the number of modes below a
given frequency grows as `f³` rather than `f²` — which is why a real room's resonances merge into
a hiss where a two-dimensional model keeps them separable much further up.

It costs what the third dimension costs: 23 × 17 × 13 nodes rather than 23 × 17, and `√3` in the
Courant limit rather than `√2`. That is the trade, stated rather than hidden, and `Room` remains
the right model for a floor plan.

## Heat — `pantometry-thermal`, and the two ways domains meet

| Scene | What it shows |
| --- | --- |
| `04-heater-and-bar` | A plain channel. The heater's joules have no *place*, so they land in the bar's first cell and conduct along it |
| `05-beam-on-bar` | A shared boundary. The beam's joules do have a place, so a spot forms where it points and then spreads |

Those two are the same physics told twice, and the difference between them is the whole
argument for `Interface` and `Flux`. A conservation audit passes either way; only the picture
tells them apart.

| Scene | What it shows |
| --- | --- |
| `15-a-hot-spot-in-a-block` | One cell of a 9×9×9 aluminium block starting 60 K hot, and the spot spreading in **three** dimensions. The scene that a one-dimensional bar cannot express: heat going sideways is the whole job of a spreader plate |
| `19-a-coating-stops-the-heat` | A **heated face** in a 9×9×18 block that is aluminium for half its depth and **borosilicate** for the other half. 150× the conductivity leaves the metal nearly isothermal and the glass barely touched, so the entire temperature drop sits on one face — and the test asserts the largest cell-to-cell step along z is exactly the interface one, which is what a block with the coating quietly not applied would fail. Measured: the metal levels to **3.03%** across its own half, the interface step is **9.4656 K of a 19.1152 K rise** with the next steepest at 7.3315, and four cells into the glass is 0.14% of the metal. **It was one cell at +60 K** — 0.145 J over 1 458 cells — so every one of those claims was true and was a claim about 0.08 K; heating the whole face is eighty-one times the energy. The pulse is a `regions` entry rather than a `hot_spot` now, and that is what lets the resolution sweep run at all: a hot spot is one cell, so refining halves its physical size, and `verify` refuses. It measures 0.106% on the peak |
| `20-melting-a-block-of-ice` | A hundred watts into 1331 mm³ of ice at −10 °C. The mean holds at **exactly 0.000 °C** for 3.6 of the 5 s while `melted` climbs a straight line at 326.9 mm³/s — which is `P/ρL` and has no rate constant in it — and then the leftover 67.9 J warms what is now all water by 27.126 K, against 27.126 predicted. The scene a domain with no latent heat cannot express: without it the block would sail through zero and finish near 190 °C |

| `21-a-wax-thermal-buffer` | Twenty watts into 10 648 mm³ of **n-octadecane**, which is not in the kernel's catalogue and is named from the scene format's **material library**, `pantometry-world/materials/octadecane.json`, every number in it with its source. It holds 27.980 °C from the first frame at 10.9 s to the end while `melted` climbs 97.2408 mm³/s against a `P/ρL` of 97.2408, agreeing to **2.6e-14** — the same closed form `20` measures, with the density and latent heat read from the library's entry. The 1200 J of reserve runs out at 60 s and the melting stops dead at 5156 mm³, 48.4% of the block. The energy accounts to `1.5e-14`: 139.5281 J to warm 9.241 g of wax by 7.98 K and 1060.4719 J to melt half of it, which is all 1200 J and not most of it |

`20` is the one that needs latent heat, and its plateau is the whole of what latent heat *is*: a
temperature that stops moving while energy keeps arriving. Ice is the only entry in the catalogue that
melts, and a block that cannot melt does not report a `melted` column at all — so the column's
presence is itself the check that `"material": "ice"` reached the domain.

| `22-wax-in-an-aluminium-matrix` | The same wax as `21`, now four fifths of a **composite** whose other fifth is aluminium — the scene's `composites` block mixes the library's wax with a catalogue metal. It holds the same 27.980 °C, and `melted` climbs **121.5510 mm³/s against 97.2408** for the pure wax: exactly `1/0.8`, a ratio with no material property left in it. 1200.0000 J = 152.7349 warming + 1047.2651 melting, to `2.9e-14` |
| `23-a-part-radiating-to-its-lid` | A hot part sealed in a housing, surrounded on five sides by **nothing** and facing a cooled lid across a two-cell clearance. The part has no conducting face to anywhere, so its heat leaves by the parallel-plate exchange across the gap and by the air around it — a two-body lumped system with a closed form. It sheds **101.93 K in 600 s against 102.05 K** from an RK4 integration of `σA(T₁⁴−T₂⁴)/(1/ε₁+1/ε₂−1)`, `hA(T−T∞)` and the air on each body’s wetted faces, agreeing to **0.12%**. **It was a vacuum and called itself a housing.** `cooling` reaches a block’s six outer faces and nothing else, so a part rasterised inside one had no convective path at all; the scene was honest about being radiation-only and was 65 K wrong for anyone reading it as a housing — 471.22 K with still air in the cavity against 536.22 without. The answer is still a **surface-finish** answer: the same geometry in polished copper, ε = 0.04, sheds far less across the gap |
| `24-a-power-module-junction-to-ambient` | A silicon die dissipating **45 W** through the stack under it — a 100 um solder joint, a 0.63 mm alumina DBC, copper, an interface material and a 3000 W/m^2K cold plate. The scene the format could not state at all before `dissipation`: every other source here hands watts to the *bus*, which carries an amount and no location, so a die's heat would have spread over the baseplate as fast as over the die and there would be no junction temperature to read. At steady state it is a resistance stack, and the test writes every term of it out from the geometry: **227.16 C measured against 227.17 C** for a 4.1594 K/W path, agreeing to `8.4e-5` of the 187 K rise. The scene **names** that place now: it read the block’s `peak` — the hottest cell anywhere, which is the junction here only because the die spans the whole cross-section — and states `probes` for the junction and the baseplate instead. The two agree to the bit, which is a check of its own: a `peak` comes from the cells the domain holds and a probe from `ScalarField::at`, which interpolates. **Three of those terms could not be written until `contact` existed.** The solder is 100 um and the ceramic 0.63 mm against a 1.5 mm cell, and a region is a box of cells — so 1.5 mm was the thinnest either could be written as, and the solder carried fifteen times its own resistance. That is a **floor** and not a discretisation error: the resolution sweep doubles a region's bounds with the counts, so refining does not approach anything, and no grid this scene can hold reaches 100 um either — that is 120 cells a side. And the **largest** resistance in a real junction-to-ambient path was absent altogether: a baseplate is bolted to its cold plate through an interface material, 1.3889 K/W here against the 3.1379 the whole stack used to be. The two errors pushed opposite ways and left something plausible — the scene answered **32.5% low** on the number it is named after. The mounting is 33% of the path now and the film 56%; the ceramic is 0.18 K/W and the solder 0.01 |
| `25-what-140-kelvin-does-to-the-solder` | The same module as `24`, with a **structure** on the same grid whose stress-free strain is the block's temperature — the first scene that couples two physics on one mesh, and the first to reach `pantometry-elastic` at all. The failure mode of a real module is not its temperature: it is the solder, fatigued by silicon at 2.6e-6 per kelvin sitting on solder at 2.19e-5. Its die, solder and ceramic are the **material library's**, each number with its source. Assembled at its reflow temperature of 217 C, so it is **already strained before it is switched on** — cold, the solder wants `2.19e-5 x (40 - 217)` = `-3.8763e-3` exactly. The library's SAC305 yields at 22 MPa against 50.7 GPa — a strain of 0.0434%, a ninth of that free strain — and **its solder and its copper flow**: the structure's `plastic` key names both, with no hardening. At the build's solve every one of the 64 solder elements has flowed, and 176 of the copper's 256; the silicon and the ceramic stay elastic and inside their strengths — the stress that breaks each, since neither yields. No element carries more than its yield strength, `0.999995` at worst, which the model guarantees rather than reports — and it was not so until both flowed. **Solved linear, as it was until this key**, every solder element was past yield, with the scene's own 30 MPa solder the outer corner of the joint at 6.435× in von Mises, and the **copper** carried 113 MPa against its 70, 1.61×, which the solder's number had hidden; with only the solder flowing, the copper's load rose to 2.65×. **And its solder creeps.** SAC305 is above 0.6 of its melting point in kelvin at 40 C and above 0.9 at this scene's hot end, and the structure's `creep` key gives it Schubert et al.'s law for SnAgCu (ECTC 2003, fitted to Sn3.5-3.8Ag0.7Cu and applied to SAC305 as is common) in its low-stress Norton limit: `1.304e-5` per second at 1 MPa, `n = 6.41`, `Q = 54.041 kJ/mol`. With no hardening the solder carries at most its 22 MPa, so that limit understates the hyperbolic sine's rate by at most `(sinh x / x)^n` = **1.36×**, at yield. The scene steps in **0.625 s windows**, 96 of them under its 12 frames. Measured on what the body integrates — a peak is one point's, and the window moves that point's strain between plastic and creep while keeping the sum — the creep work is 9.5% off its first-order limit at 96 windows and the plastic work the run adds **42%** off its own: at 192 and 384 windows the plastic work is 4.3561e-3 and 3.9539e-3 J against the scene's 5.0607e-3, and the creep work 1.3080e-2 and 1.3421e-2 against its 1.2449e-2. The creep carries most of what the warming does to the solder: over the minute the run adds **0.00506 J** of plastic work against **0.01245 J** of creep, 0.41 of it and 0.29 at 384 windows, where without creep it added 0.01772 J of plastic work, and the solder ends at 9.7 MPa at most. The strain energy falls from 0.03997 J cold to **0.00749 J** twenty seconds in and rises 9.4% after it, 12.8% in the limit of the window; without creep it rose 24.1% from its least, 0.00865 J, every frame to the end, 0.01074 J, loading the solder the other way until it flowed in reverse. A linear body fell all the way, 8.4×, because it was stress-free only at 217 C. Steady-state creep only: no primary transient and no damage. Nor is the plastic and creep work returned as heat, and measured it need not be: the 0.0175 J done during the run, all of it put into the solder's 0.371 J/K, would warm it 0.05 K, against the 2700 J the die dissipates — 6.5 parts in a million, which is still more than this scene's conservation tolerance, so a ledger that ever books it must book it as a source. **It ran on the scene's own copies of these three until the library**, and the library's sources found them off: SAC305's yield 30 MPa against the datasheets' 22, its modulus 41 GPa where an untextured polycrystal of tin is 50.7, the die's 'yield' 7 GPa where a back-ground die breaks at 329 MPa. With the weaker solder the warming flows it more before creep relaxes it: 0.41 of the creep work where it was 0.15 |
| `44-three-chips-on-one-cold-plate` | Three **30 W** dice in a row on one copper baseplate, half a litre a minute of water along its underside in a channel 1 mm deep, and a structure following the field. The first scene to state a `coolant`. The dice run at **63.1, 68.7 and 71.5 °C** in the order the water reaches them. Settled, the water leaves `Q/mc` = 2.587672 K warmer than it came, and the run goes there within `5e-6` K. Most of the 8.3 K between the dice is **not** the warm water: that is 1.7 K. The film is strongest at the inlet, 3909 W/m²K over the plate's length against the 1453 it would settle to, and the last die has the weakest of it. Given that same 3909 from end to end, the dice stand 0.9 K apart. See below for what more flow buys |
| `45-three-chips-switched-on-and-off-over-water` | **Three dice on solder over one cold plate, switched together, and a life for each one's joint**: 60 W a die for 20 s and none for 20, twice, over half a litre a minute of water in a channel 0.7 mm deep. The file is half the module, cut down its mirror plane, so it states half of each. The dice reach **110.8, 118.8 and 122.2 °C** in the order the water meets them, and their solder lasts **14 407, 12 292 and 11 586 cycles**: the last die downstream fails first. The first scene whose stages switch several sources and whose `fatigue` names `joints`; one life over all the solder would be the life of none of them. The joints' creep and plastic work, put back over their volumes, are the body's own to the two sums' rounding, and each life is scene 37's law written out. Two cycles are enough for the life: the second does 4 to 5% less work than the first, and a third moves the lives by less than 0.02% more. The copper is elastic here; letting it yield moves them by 0.4% at most. Halving the window takes 2% off all three. See below for what more flow buys |
| `26-poiseuille-in-a-cooling-channel` | Water driven down a 2 mm channel by a body force, the first scene to reach `pantometry-fluid` — the domain this workspace's own docs call the hardest to trust, because *it looks like a fluid* is the easiest wrong answer in computational physics to accept. So it is written around an exact solution, and against the **discrete** parabola rather than the continuum one: a no-slip wall imposed by reflecting the first cell makes the linear interpolation vanish there, and a parabola is not its own linear interpolation, so the settled mean is `(gh²/12v)(1 + 2/n²)` exactly. Measured `6.691655e-3` against `6.691982e-3` m/s. The tolerance is the **startup transient**, predicted rather than chosen: 4 s is 9.9 time constants of `h²/(pi² v)`, leaving `5.0e-5` of the answer, and the run is off by `4.9e-5` |
| `27-a-cavity-ringing-at-its-own-frequency` | A 120 x 120 mm vacuum box seeded in its `(1,0,1)` mode, the first scene to reach `pantometry-em`. A resonance is a property of the box, so `f = (c/2)sqrt((l/a)^2 + (n/d)^2)` is what it is checked against: **1.766304 GHz measured against 1.766544**, off `1.4e-4` — and the bound is **Yee's own dispersion**, `(k dx)^2/24` = 1.4e-3, with the measurement required to come out *under* the continuum because a wave on this grid travels slow. The energy the audit watches is **not** `1/2 eE^2 + 1/2 uH^2`: E and H are half a step apart, so the naive sum swings 7.4% about the quantity leapfrog actually conserves, which holds to the bit across every frame. `div B` stays at 1.9e-13 — an identity of the discrete curl, not a convergence |
| `28-an-eigenstate-that-does-not-move` | An electron in the third state of a 10 nm hard-walled well — the eleventh domain to reach a scene, and the strongest claim a solver can be given: **an eigenstate is stationary.** Energy, position expectation and norm are asserted frame by frame and none of them moves at all. Checked against the **discrete** Hamiltonian's exact eigenvalue `(2hbar^2/m dx^2) sin^2(n pi/2(N+1))`, and the gap to the continuum `n^2 pi^2 hbar^2/2mL^2` is `theta^2/3` exactly — 1.8320e-4 measured against 1.8322e-4 predicted, which is the grid being measured as the grid instead of as the physics |
| `29-a-designed-bracket-becomes-cells` | The first scene whose geometry comes from a **file** rather than from numbers in the JSON: an L-bracket named as an ASCII STL, rasterised onto 2 mm cells, carrying a module’s **20 W** from the tip of one arm, round the corner, into a bolt pad at the tip of the other. The check is the **outline**, not the mesh — the shoelace area of the seven-point profile times the 20 mm extrusion is 33 000 mm3, which 4 125 cells would hold and 4 100 do, **-0.61%**. Comparing against `Mesh::volume` instead would only say the crate agrees with itself, since that is the divergence theorem over the same triangles the rasteriser read. **It cooled over its whole footprint into still air** until `verify` learned to say when a grid is idle: every cell shed where it stood, so 4 100 cells rasterised from a shape all held the same number and the field spanned **0.067 K** at a Biot number of 8.6e-4. The route is the only reason the shape is in the file, and there was no route. It holds **51.8655 °C at the module against 30.2982 at the bolts** now — 21.57 K across a path the outline decides. **Its top film cooled nothing until the grid was cut to the part’s height:** the bracket filled ten layers of a twelve-layer grid, the 16.5 cm² of still air on `z-max` sat on the empty twelfth, and the answer was 52.4420 °C. The format refuses a film on a face no solid cell is on now, as it refused a patch of void. It starts at 43.7 °C rather than 20: from cold, most of the run charged the bracket’s mass rather than establishing the gradient, and nine test binaries walk every shipped scene, so 900 s cost nine times over. From 43.7, just above the settled mean of 43.26, the peak rises all the way and 200 s ends 0.063% of the rise short of the settled 51.8857; from 44 it overshot. That needed `cooling` to name a *box* on a face: stating a smaller area does not do it, because the area is divided among the cells on the face, so a tenth of the area is a tenth of the conductance spread over all of it |
| `30-two-phases-crossing-at-a-clearance` | Two blackened copper busbars, identical but for their current, one turned a quarter turn and lifted to a 4 mm clearance — an arrangement where *not conducting* is the design requirement. **The first scene to state a `poses` entry**, and it exists because the other twenty-nine could not fail: under the identity a domain’s own coordinates and the world’s are the same thing, so three separate consumers dropped the placement in turn and every scene agreed with all of them. **It was two domains and they could not see each other.** Two surfaces at 335.6 K and 319.0 K, ε = 0.9, four millimetres apart, exchange **6.5711 mW** across the 8 × 8 mm patch where they cross — 7.64% of what the cooler bar dissipates — and two `Solid3D` domains exchange nothing but bus totals, which carry an amount and no location. As one block it is `find_gaps`, the same pairing `23` is checked on. The closed form is a **pair**: each bar sheds convectively and radiatively *and* trades with the other, solved by iteration from the constants, giving 22.0246 and 6.2523 K against a measured **22.0218 and 6.2493**. Uncoupled they would sit at 22.4333 and 5.8139, so the exchange is forty times the tolerance the balance is asserted to. Each bar is a **lump** and that is the physics: with every watt leaving at the ends, a 32 mm copper bar 8 mm square at 0.344 W varies by `P·L/(8kA)` = 53.6 mK, and it measures 0.585 |
| `35-a-hot-ball-beside-a-bored-hole` | A 12 mm **copper ball** at 80 °C cast into a 40 × 24 × 24 mm aluminium block at 20 °C, beside a 4 mm **hole bored right through** it — **the first scene whose geometry is stated by its dimensions**, with `shapes`, rather than counted out in cells or read from a file. The hole is written 30 mm long through 24 mm, which is how a through-hole is drawn, and turned a quarter about x to run along y; a void may run past the block and a filled shape may not. The check counts the cells by **integers**: every centre is an odd number of half-millimetres, so "strictly inside" is `|2p − 24|² < 144` for the ball and `(2x − 60)² + (2z − 24)² < 16` for the hole, neither of which an odd sum of squares can equal — **912** copper cells, 0.80% over the ball's volume, and **288** cut, twelve a slice in every one of the 24. Insulated, so `Σ C·T` holds at the scene's 1e-9 and the field stays inside the 20 to 80 °C it began in, heading for the **23.37 °C** the capacities alone give: one second in, the ball's centre is still above it and the far corner, at 20.51 °C, still below. The field is mirror-symmetric in y and z **exactly** — 0.0 K, not a small number — which is where a quarter turn through the platform's `sin`, a cosine of 6e-17 where it should be 0, would have shown |
| `36-the-same-bracket-cut-along-its-surface` | **Scene 29's bracket, cut** — the same STL, the same 20 W and the same two films, and one line more: `"surface": "cut"`. The grid cuts the part rather than filling whole cells, each film lies on the part's own surface and radiates at aluminium's emissivity, and the rest of the surface is insulated. The stated areas are closed forms — the pad 12 × 8 mm, the top the outline's 1650 mm² — and the build refuses a cut block whose surface measures a stated area more than a billionth off: the pad measures 0.9600000000000003 cm² and the top 16.500000000000142, where the staircase counted 16.4. From scene 29's 43.7 °C the peak rises for two frames and then falls, and ends the 200 s at **51.1858 °C** against the staircase's 51.8655. The check is **one answer reached two ways**: Aitken's Δ² over the last three frames' peaks says the run is heading for 324.304861181 K, and the steady solve says 324.304861176 — 5e-9 K apart with 0.031 K still to go, inside the 6.2e-9 the extrapolation and the solve's stop carry between them. It runs its 200 s in 6.2 s where the staircase takes 2.3. Its picture is the staircase's: the viewer draws a cut block's field cell by cell |
| `37-the-same-module-switched-on-and-off` | **Scene 25's module and solder, switched on and off**: 45 W for 30 s and none for 30, three times, with one key more on the structure — `"fatigue": { "material": "sac305", "law": "zhang-snagcu", "cycle_s": 60 }`. **The number the whole chain from heat to stress exists for is a life**, and this is the scene that reads one: the creep work and the plastic work each 60 s cycle does in the solder, over the solder layer's 64 elements, and Zhang, Dasgupta and Haswell's energy-partitioning law for SnAgCu (ECTC 2003) at the last cycle's — `W_p = 198 N_p^-0.8` and `W_c = 1.23e4 N_c^-1.4` in MJ/m³, each a damage of its own, `1/N = 1/N_p + 1/N_c`. Both halves count because the solder does both: **0.07924, 0.07652 and 0.07648 MJ/m³ of creep and 0.05158, 0.04705 and 0.04705 of plastic work** — the first cycle relaxes what reflow at 217 C left in the joint, and the work the law reads, the two together, moves **0.033%** from the second cycle to the third, so the cycle has settled — and a life of **4534 cycles**, of which the creep half alone would give 5234 and the plastic half 33 897. **The window is the one error this scene carries that matters**: halving it from 0.625 s moves the life 4534 → 4400 and a quarter 4339, differences of 134 and 61, a ratio of 2.20 against the 2 of a first-order scheme. Extrapolated, the life is about 4280, so **the scene's reads 6% long**. The split moves much more than the life: the third cycle's plastic work goes 0.04705 → 0.03912 → 0.03513 MJ/m³ and its creep 0.07648 → 0.08375 → 0.08731, limits near 0.0311 and 0.0909, so at this window the plastic is 51% high, the creep 16% low, and the two errors in the life partly cancel; in the limit the plastic is 0.34 of the creep and its half takes 7.5% off the creep half's life, where at this window it takes 13%. Kept, because the corner element at `[7, 7, 5]`, the one the law gives the shortest life, is the larger question: 0.1916 MJ/m³ in the last cycle, 1.55× the mean, and on its own a life of 3350. The law is fitted to a joint's failure, which neither the mean nor one corner is; the mean over the whole layer gives the longer of the two lives, and the scene says which it is. The cycles' creep work put back over the layer's volume is the body's own, 0.050164 J, which `tests/scene.rs` holds to the two sums' rounding; the plastic work is held to the solder's elements' own sum, 8.8e-16 apart, since the copper flows too and the body's book counts it. `pantometry verify` exits 1 on it with two findings, and both are this window and this ending: halving the window moves a reading 2.8% of its own range, and the module, switched off for its last 30 s, ends within 1.04 K across against the 132 K the run covered — a lump at the instant it stops, while its answer is the cycles before. **It read Syed's creep law until the material library**, `N_f = (0.0019 ΔW)^-1`, and 4936 cycles: with the scene's own 30 MPa solder the plastic work was four and five orders below the creep and Syed's was the law for it, and with the library's 22 MPa SAC305 the plastic is 0.6 of the creep and a creep law would leave it out. The constants are for a SnAgCu near a point richer in silver than SAC305 — the paper names Sn3.9Ag0.6Cu, and Ladani's thesis (UMD 2006, Table 3-4), which they are read from, Sn3.8Ag0.7Cu |

| `31-a-protein-shaking-at-body-temperature` | Crambin's 46 alpha carbons, read out of the Protein Data Bank entry `1CRN` sitting beside this file, joined by 688 springs at a 15 Å cutoff and shaking along the 132 collective modes its own fold has. **The first scene whose geometry is a measurement rather than a design** — `29` names an STL somebody drew, and this names coordinates somebody refined. **It is also the first with no resolution to sweep**, and that is the interesting part: every other spatial scene here states a grid and `verify` halves it to ask whether the answer is the problem's or the discretisation's, while a structure *is* its own resolution and `refined()` refuses it in as many words. What could quietly be doing the work instead is the **cutoff**, so that is what is swept: at 10, 12, 18 and 20 Å — from 334 springs to 936 — the softest mode is still best matched by the softest mode of the 15 Å reference, winning by **0.361** at its closest against the **0.085** a direction picked without looking would score. The first version of that check asked for an overlap above 0.9 and measured 0.815, 0.927, 0.849 and 0.809; moving the bar to fit would have been choosing a number, so the claim became an ordering with no number in it. The structure file is a **second copy** of the one `pantometry-protein` is checked against and a test holds the two byte for byte, because the copy that drifts is the one nothing compares |
`22` is the pair to read with `21`, and the ratio between them is the whole point. Diluting the wax to four
fifths by volume makes a cubic millimetre of buffer hold a fifth less latent heat, so the same twenty watts
clear it a quarter faster — and `1.25` is `1/0.8` with the density and the latent heat cancelled out. The
*engineering* reason for the aluminium is the other number: 5 W/m·K against the wax's 0.334, fifteen times
better at getting heat in and out of the thing that stores it, which is what a metal-matrix phase-change
buffer is for.

**That conductivity is inert in this scene, and the sentence above was worth checking rather than
believing.** The block has no cooling, one material and a spatially uniform source, so every face flux is
identically zero and a uniform field is an exact fixed point of the update — for *any* conductivity.
Measured, with the wax the scene declared for itself before the material library: 0.5, 5.0 and
30.0 W/m·K, a sixtyfold range inside the bounds the format enforces, produce **byte-identical** output in
every frame, and so do the same three with the reserve cut so the plateau cannot mask them — an identity
of the update, which no wax's numbers move. What the scene does exercise is the mixture's density and
latent heat, and those are live — `melted` differs from `21` by 23% and `tests/scene.rs` holds it to the
first-principles rule `ρL = φ_wax ρ_wax L_wax` to `1e-12`. The conductivity is live too, checked
separately with that earlier wax by giving the same composite a half-block step and fitting the
slowest Neumann mode: `α = k/ρc_p` predicts a decay rate of 5.8487e-2 s⁻¹ and the solver gives
5.8503e-2, **+0.03%**. It is the *scene* that does not ask the question, not the solver that cannot answer
it. A cooled face would make it ask; that is a change to a shipped scene's physics and has not been made.

That 5 is **the caller's choice and the format checks it**. No single conductivity exists for a composite
without knowing its microstructure, so the scene has to say which, and a value outside the Voigt and Reuss
bounds — 0.4173 to 33.6672 for this pair — is refused with both bounds and the tighter Hashin–Shtrikman
pair in the message, because a file has nowhere else to learn them. 5 sits inside HS's 0.5826 to 24.164,
which is where an aluminium foam at a fifth by volume belongs.

The latent heat dilutes by **mass** and not by volume, and that is the trap the scene exists to make
visible: four fifths of the volume is 56.25% of the mass, so the composite stores 133.3 kJ/kg and not
189.6. Using the volume fraction there would put the plateau 42% wrong.

`21` is the one that needs **no catalogue entry at all**. A wax is what a phase-change buffer is
actually made of, and the kernel's catalogue of nine will never ship every material somebody has a
datasheet for — so a scene can write a `Substance` out in full in its `materials` block, and `21` was
the format's first to. It names its wax from the scene format's **material library** now,
`pantometry-world/materials/`, one file a material with the source of every number in it, because
`21` and `22` each typed the same datasheet and the copies had drifted: `22`'s had no liquid. It found
the datasheet wrong as well — the wax was 6% too light and conducted 7% too well against Faden et al.'s
2019 review, and its expansion was a volumetric coefficient written as a linear one. Nothing downstream
can tell a library entry from a declaration or from `"ice"`; `23`, `30`, `38` and `39` still declare
their own, each a finish or a scene's own constants rather than a material another file names.

Three mistakes in a declaration are refused rather than accepted: an impossible substance, a name that
shadows a catalogue or library material, and — the one that is not obvious — a declaration **nothing
goes on to use**. `material` on a block is optional and defaults to aluminium, so declaring a wax and forgetting to
name it gives a block of metal that runs, audits and renders while answering about the wrong substance.
That is the same failure `19`'s empty region has, one level up, and it gets the same treatment.

This scene also carries the first `liquid` block: the melt conducts 0.152 W/m/K against the solid's
0.334, so the buffer insulates itself as it melts, which is the physically interesting thing about a wax
and something a single conductivity cannot say.

`19` is the one that needs `Solid3D::fill`, and it is the format's first `regions` key. A region is
**half-open** — `to` is one past the last cell — and one that selects no cells is refused rather than
ignored, because a mistyped bound is otherwise invisible: a block of one material runs, audits and
renders, and nothing anywhere says the coating was not applied.

`15` is the first scene whose field is a volume, and the report draws it as **every z-slice at
once** rather than as one plane with the rest behind a slider — because a viewer who never
touches a slider would see a picture of a solid that was really a picture of one plane through
it. The filmstrip has no room for that, so it draws the middle slice and *says* `z-slice 5/9` in
the label.

Its claim in `tests/scene.rs` is the one only three dimensions can make: the neighbour one cell
away along **z** is exactly as warm as the one along x. A model that resolved a plane and stacked
it, or that used the wrong spacing on one axis, fails there and passes everything else.

| Scene | What it shows |
| --- | --- |
| `11-motor-thermal-network` | A copper winding, electrical steel around it and an aluminium housing: three materials, two joints, and the drop across each. **It starts under load** — 36 W for 300 s and 12 W after, three times the loss, which is 1.73 times the current — and that is the whole point of it. The winding peaks at **72.82 °C** and settles back to 59.64; the same scene at a constant 12 W climbed monotonically to 55.04 and reported that, which is **17.8 K low** for choosing an insulation class. A first-order network under a constant source cannot overshoot at all, so the peak being above the end is a claim `stages` is required for. The shape is the winding’s own time constant: 62 J/K across 0.9 W/K is 69 s, against 216 s for the stator, so the winding tracks the load while everything behind it is still climbing |

The first of five scenes with **nothing to draw** -- `11`, `12`, `13`, `32` and `34`, which is the list
`tests/scene.rs` holds as `NOTHING_TO_DRAW`. A network's nodes have capacities, not positions, so
`as_field` declines to invent a continuum and the renderer has no panel to make — the numbers
are the output. **The editor draws them**: with no panel, both editors' viewports are the run's
readings against time, one plot per unit, a cursor at the frame on screen, on log axes when
**View → Readings on log axes** (or the browser's `log`) is ticked — where scene `34`'s four days
end as a straight line falling at its slowest mode. `editor_core::chart` computes every
coordinate for both. That is also the point: a `lump` would report the motor as one temperature, and
the winding runs 13 K above the housing at half a time constant in. The thing that fails is not
the thing you can measure.

A compartment model, `32` or `34`, is also drawn above its chart as the body it describes — a disc
per compartment coloured by its concentration, joined by its perfusions, each with a head pointing
the way the domain's `mg/h` reading of its flow says — from `editor_core::diagram`. The run still
carries no panel, so the list is unchanged.

The scene test carries a matching list, so an undrawable scene has to earn its place with an
explicit check rather than passing by having nothing to check.

## Electricity — `pantometry-electrical`

| Scene | What it shows |
| --- | --- |
| `17-a-busbar-with-a-notch` | A 12 × 5 × 5 mm copper busbar with a notch three cells deep, leaving a **2 mm ligament**, driven at 1 mV. The resistance is **solved** rather than stated: 12.39 µΩ, against 8.28 µΩ for the full section. It is also **4.65% above** the answer the shape has, and that is the interesting part — its sweep would not run at all until a blocked cell learned to refine into its eight children, and what it then measured is that a notch converges at `h^(4/3)` and not `h²`. Current crowds into a re-entrant corner: the conducting wedge subtends `3π/2`, so `λ = π/ω = 2/3` and a quadratic functional of the field goes as `h^(2λ)`. Measured 1.33534, 1.33296, 1.33318, 1.33367 across six grids, bracketing 4/3. The slot is one cell wide here, so the notch roots are one cell apart and the corner is not resolved at all. Refining is cheap — `R·t` is exactly thickness-independent — but the scene *refuses* 0.0156 mm on its own 1e-9 drift budget, so the finest thing it can say about itself still has 0.046% in it |
| `18-an-espresso-shot` | Two 30 mm baskets, identical but for the ring against the wall. Nothing states a flow rate — Darcy’s law is solved on the permeability that 250 µm at `ε = 0.45` gives. **It is a shot now**: 25 s, 10.26 g from a 4.29 g dose, **19.90% extraction** — the middle of the 18–22% a barista pulls to — at 8.31% TDS. It ran for **eight seconds** before, delivering 3.28 g at 4.81%, a quarter of a shot on a scene named for one; every claim it made was about the *comparison* between the two baskets, and Darcy at a fixed pressure gives a constant flow, so nothing failed. The gap makes that ring 2.9× more permeable, so it runs **79% faster** — the flow ratio is 1.786775, which columns in parallel give exactly — and pours **18.34 g at 4.82% TDS against 10.26 g at 8.31%**: nearly twice the liquid at 58% of the strength. The diagnosis is the reading that separates the two hypotheses: an even basket extracts its ring and its core alike at 1.0000, and the gapped one’s ring outruns the core it starved at 1.1539 |

The scene that shows why a field formulation is worth the solve. `ρL/A` is a statement about a
uniform bar, and a bar with a notch is not one — so the file states a *shape* and a material, and
the resistance comes out. The test asserts two bounds rather than the measured value: above
`ρL/A` for the full section, because removing conductor cannot help, and above a naive series
estimate that treats the notched slice as a shorter bar, because the current also has to spread
back out. The excess over the second **is** the spreading resistance, and it has no closed form
for this shape.

The potential is the panel, in volts. What a picture of it shows is where the current is going.

| Scene | What it shows |
| --- | --- |
| `12-winding-heats-a-motor` | The same motor as `11`, with the watts **computed** instead of stated: 62 m of 0.35 mm² copper at 1.75 A |

`11` says 12 W. This one derives 11.93 W from a length of wire, and the two settle within a
fifth of a kelvin of each other — so the guess was a good one, and this scene is what would have
caught it if it had not been. A stated number cannot be wrong, which is another way of saying it
is not a model.

Evaluated at 90 °C, which is worth 27.5%: copper gains 0.393% per kelvin, so the same coil on a
cold bench dissipates 9.35 W. The temperature is a parameter rather than an omission, and it is
one the *simulation* does not set — a domain cannot read another's state inside the step loop,
so closing that feedback is the caller's job and `pantometry-electrical` says why.

| Scene | What it shows |
| --- | --- |
| `13-winding-that-heats-itself` | The same coil with `tracks` set: its resistance follows its own temperature, so it settles 16 K hotter than one held at ambient |

**The only place in this repository where two domains are coupled by hand**, and it is worth
saying why that is allowed. Domains never read each other *inside* the step loop — they meet on
the bus, which carries amounts and not state. This runs between frames, in the code that owns
the simulation. It needed `Simulation::domain_as_mut`, which did not exist: a caller could read a
domain and not write one, so this loop was closable from nowhere at all. FRICTION 18.

The amplification is `1/(1 − g)` with `g = I²R₂₀·α·R_th`, and the test checks it as a ratio
against the same scene with `tracks` removed. Measured 1.281. Convection alone predicts 1.310;
the housing's linearised radiative conductance at 74.6 °C is 0.036 W/K against 0.294 for
convection, and including it gives 1.280 — so the 2.2% gap is radiation stiffening the heat path,
not error.

## A world — four crates at once

| Scene | What it shows |
| --- | --- |
| `14-a-world` | A laser and a lamp both heating one bar, sound crossing a room, three planets orbiting. Five domains, one clock, one bus, one audit at 1e-9 |

Every other scene here is one physics, or two meeting. This is the first with more than two, and
it exists because the crate split's claim is that domains *compose* — a claim verified in pairs
and never beyond. Building it found two things pairwise coupling cannot reach.

**A second consumer of one channel silently got nothing.** `Exchange::take` empties a channel, so
the second domain to take gets zero while every total agrees, because everything published was
consumed. Two plates under one lamp warm at the rate of one plate. That is refused now, and it
had been in every released version.

**A world's tolerance is set by its loosest domain.** The first attempt included the atom box,
which runs at 5e-2 over a few of its own time units; the rest of this scene holds 1e-9 over
0.2 seconds.
Those are not reconcilable, and that is physics rather than a defect — a Lennard-Jones fluid and
a planetary orbit do not share a clock. "Physics for simulated worlds" means *a* world, not all
of them at once.

Two consequences that shape any scene like this. Declaration order is execution order, so a
producer declared after its consumer publishes into a step that has already taken — the audit
catches it as *published but not consumed*, which is how the lamp got moved above the bar. And
the plain channel is a single global resource: many producers may write to it, exactly one domain
may consume it.

## Motion — `pantometry-mechanics`

| Scene | What it shows |
| --- | --- |
| `06-orbits` | Four satellites on circular orbits round one mass, each tilted out of the reference plane. The inner ones lap the outer ones, which is Kepler's third law drawn rather than asserted |
| `07-bouncing-ball` | A penalty contact with a dashpot, losing height each bounce — and a thermal lump taking the joules it dissipates |
| `40-two-balls-in-two-balls-out` | **Newton's cradle** laid on a line: two balls arrive at three at rest, two leave, and a wall at each end sends them back. The balls are `balls`, hit at their surfaces at instants found in closed form, and the hits of a touching row are taken a pair at a time, which is what makes as many leave as came. Held at every frame of two periods to `1e-12` m |
| `41-a-break-on-a-pool-table` | A cue ball at **8 m/s** into fifteen on a nine-foot table, with the cloth's friction and cushions that give back three quarters. There is no closed form for where the balls go, so what is checked is what holds wherever they go: the slide before the hit is `v t - mu g t^2 / 2`, no ball leaves the table, the cloth gets every joule the balls lose, and by the end each ball rolls without slipping |
| `42-three-balls-race-down-a-slope` | A solid ball and a hollow one roll down a slope of three in four, and a third with a tenth of the friction slides. **The one with no grip wins**, 1.632 m in 0.8 s against 1.345 and 1.130: a ball that rolls has to be turned as well as moved. All three are held to their closed forms at `1e-9` m, and so is the heat the sliding one leaves |
| `43-a-pile-settles-and-weighs-what-it-is` | **Thirty balls** let go in four layers over a tray they only just fit. They settle in four layers, and over the run the tray has pushed back the weight times the time, to `1e-9` of it |

| `46-a-green-read-uphill-down-and-across` | **How far a ball rolls**, on a green of a two per cent slope: three golf balls leave a Stimpmeter's ramp at 1.83 m/s, up it, down it and across. The first scene to state a `rolling_resistance_mm`, 1.67 here, which stops a ball on the level after 3.054 m, a green of ten feet. Uphill reads **2.433 m** and downhill **4.103**, and the third curls 0.417 m downhill in going 3.105 across. All three are held to closed forms within a micrometre. Brede's correction for a slope, twice the product of the two readings over their sum, gives 3.0545 m: the level green's reading over the cosine of the slope, so it is out by two parts in ten thousand here |
| `47-three-spinning-balls-stop-in-turn` | **How long a ball spins on the spot.** Three balls the size and weight of a pool ball turn at 30 rad/s, each on a floor with half the `spinning_resistance_mm` of the last: 0.5, 0.25 and 0.125. They stop after 2.00 s, 4.00 and 7.99, each twice as late. Nothing moves, so it is in the readings: each ball's energy is held to `(1 - t/T)^2` of what it began with, at every frame, and the floor ends with all of it. The levers are chosen to be told apart and measured on nothing |
| `48-three-columns-on-one-slope-and-the-tallest-falls` | **What stands and what tips.** The first scene of bodies that are not round, `clumps`: columns of 40 mm balls held together two by two, three, four and five layers high, on one slope of 2 in 9. A column of `n` layers has its middle `n` radii up and its feet one radius to each side, so it stands on anything under 1 in `n`. Three and four stand, and in a second and a half go 5e-16 m, which is rounding; five goes over. As far as 56 degrees, the last frame before its feet slip, it is within 1.1e-6 s of the integral of its energy. It lands on ten of its balls at once, 0.64 s in, and does not rock: it slides 2.7 mm down the slope on what its feet were slipping at, and lies still from 0.68 s |

`07` needs that lump, and `41` to `43`, `46` to `48` need theirs. Without a consumer the contact publishes heat that arrives nowhere and
the kernel refuses the step, which is correct and is worth seeing once.

## Stretch — `pantometry-elastic` past small strain

| Scene | What it shows |
| --- | --- |
| `38-a-rubber-strip-pulled-far` | A **rubber strip** 24 × 6 × 2 mm, E 2 MPa and ν 0.499, on rollers at its three low faces and pulled along its length by a dead load of **1 MPa**, half its modulus — with `"kinematics": "finite"` and `"formulation": "mean-dilatation"`, **the first scene whose body is not small-strain**. Hooke's law, which every structure was until that key, says the strip grows by half; the neo-Hookean solid the library integrates says **0.806**, and the strip reaches it. `tests/scene.rs` solves the closed form of uniaxial stress by bisection, `μ(t² − 1) + λ ln(a t²) = 0` for the side and `μ(a² − t²)/a` for the load, and holds six readings to it within `1e-8`: the three strains, the volume change, **8.9e-4** where the first-order sum of the strains would say 0.295, the true stress 1.804 MPa, the load over the area it has drawn in to, and the strain energy. The worst, the energy, measured `1.7e-9` off. Every element carries the same state, so the grid is not what is read and refining it moves nothing: `pantometry verify` is clean |

`38`'s load is **dead**: per area as drawn, along the normal as drawn, however the strip moves.
Pulling, that is the load a weight hung on the strip makes. Pressing, it is not what a press does,
and `a_structure_stretched_far` holds what follows: a rubber bar pressed at 2.5 times its modulus
is found turned half a turn through its own rollers and stretched 7.27 times, the load carried as
a pull — an equilibrium of what was stated, which the solve reaches because it does not follow the
load from zero. The `kinematics` key on the structure says so where it is documented.

## Crack — `pantometry-elastic`'s fracture

| Scene | What it shows |
| --- | --- |
| `39-a-thick-bond-line-cracks-and-a-thin-one-holds` | Two **epoxy bond lines**, E 3 GPa and ν 0.35, cooled 100 K from their cure between clamped adherends, each the half of its layer above the mid-plane with a flaw there, against one toughness of **70 J/m²**. The same grid, 48 × 4 elements in plane strain, at two sizes: 0.5 mm of half-layer and 0.25 mm. The `crack` key on a structure is what grows them. The thick line's flaw reads 84.5 J/m² and **runs from 1 mm to 5.5 mm** of its 6, stopping at 68.6 J/m² with 72.7 a cell back; the thin line reads 42.2 and **holds**. It holds against one peak; its crack also states `paris`, `da/dN = C G_maxᵐ` with C 3e-15 m a cycle per (J/m²)⁴ and m 4, constants of the scene's own rather than a fitted epoxy, through 10⁵ cycles of the same cooling, and **fatigue grows it from 0.5 mm to 1.75 mm** in 97 363 of them, its `G` rising from 42.2 to 46.1 J/m². `tests/scene.rs` holds every length it crossed below its `G_ss`, the `fatigue cycles` reading to the sum of what its cells took on the `G` of copies, the next cell's 4 641 past the 2 637 left, and its release by trapezoids, measured 2.7e-4 off; the law itself is held against closed forms by `pantometry-elastic`'s `a_crack_grows_by_cycles`. `tests/scene.rs` also holds Rice's strip, `G_ss = hσ²/(λ + 2μ)` with `σ = (3λ + 2μ)αΔT`, as a bound: 93.5 J/m² for the thick line, over every length its front crossed, and 46.7 for the thin one, below the toughness. Twice the thin line's `G` is the thick one's, exactly, so every length the thick front crossed is one the thin line could not have grown through. Griffith at the arrest: `G` below the toughness at the front and not a cell back. And what the growth released, against the `½GΔa·b` the front read over the 36 cells it crossed, summed by trapezoids, within `1e-3`, where it measured 5.6e-4. The exact scaling is not a closed form for `G` — a body scaled by two is the same arithmetic scaled, and a wrong prefactor would scale with it — and the prefactor is held to `1e-5` by `a_structure_cracks`, whose long crack in the same bond reads `G_ss` |

**Thickness is the whole of the difference.** The two lines carry the same stress, since the
cooling, the material and the clamps are the same, and their flaws are the same number of depths
long. The energy the stress stores grows with the layer, so `G` does, and the thinner line cannot
gather the energy a crack in it would need. That is the reason a thin bond line outlasts a thick
one of the same adhesive, which a stress check cannot say: the stress is the same in both.

## A cold plate — what the pump buys

Scene `44` without its structure, run at other flows and other depths of channel on 2026-12-25. The
pump power is what the water is given, before the pump's own losses.

| l/min | gap, mm | hottest die, °C | dice apart, K | water out, °C | pressure, Pa | to pump, mW |
| --- | --- | --- | --- | --- | --- | --- |
| 0.1 | 1.0 | 99.5 | 10.2 | 32.9 | 69 | 0.11 |
| 0.2 | 1.0 | 85.6 | 9.4 | 26.5 | 137 | 0.46 |
| 0.5 | 1.0 | 71.5 | 8.3 | 22.6 | 343 | 2.9 |
| 0.95 | 1.0 | 63.9 | 7.5 | 21.4 | 651 | 10 |
| 0.5 | 0.7 | 63.6 | 7.6 | 22.6 | 1000 | 8.3 |
| 0.5 | 0.5 | 57.6 | 6.8 | 22.6 | 2743 | 23 |
| 0.5 | 0.3 | 50.4 | 5.6 | 22.6 | 12698 | 106 |

Nearly twice the flow and a channel seven tenths as deep come to the same die temperature for much
the same power, and the shallower one does it with half the water. At 1 l/min the channel's Reynolds
number is 2376 and the build refuses it: past 2300 there is no closed form for the film.

## A life — what the pump buys

Scene `45` for three cycles instead of two, at other flows, on 2026-12-25. Flow and pump power are
the whole module's, twice what the file states for its half.

| l/min | dice hot, °C | life of each die's solder, cycles | to pump, mW |
| --- | --- | --- | --- |
| 0.3 | 119.0, 127.3, 131.0 | 12 348, 10 704, 10 119 | 2.8 |
| 0.4 | 114.3, 122.4, 125.9 | 13 453, 11 560, 10 910 | 5.0 |
| 0.5 | 110.8, 118.8, 122.2 | 14 406, 12 290, 11 587 | 7.8 |
| 0.7 | 106.0, 113.7, 117.0 | 16 017, 13 513, 12 723 | 15 |
| 0.95 | 102.0, 109.4, 112.5 | 17 682, 14 761, 13 887 | 28 |

The module lasts as long as its last die. Three times the water gives that one 37% more cycles for
ten times the pump power, and the gap between the first die and the last widens with the flow, from
1.22 times the life to 1.27, because the entrance the first die sits over is where the extra flow
does the most. The wall under the last die stays under 90 °C at the slowest of these, so nothing
boils that this does not know about.

**Read these against each other, not as lives.** At 0.5 l/min, halving the window takes 1.9 to 2.1%
off all three lives and leaves their ratios within 0.3%; copper that yields adds 0.4% at most.
Halving the grid to 0.75 mm, over the file's two cycles, adds 0.6, 1.0 and 1.0% and leaves the
ratios within 0.5%; that is one halving, not a limit. And the law's constants were fitted to an
alloy near this solder and not to it.

## Matter — `pantometry-molecular`

| Scene | What it shows |
| --- | --- |
| `08-atoms-crystal` | 108 atoms at `T* = 0.15`: still on their lattice sites, rattling in place |
| `09-atoms-liquid` | The same 108 at `T* = 1.4`: the lattice is gone and they wander |

Same seed, same density, same box — only the temperature differs, so the two pictures side by
side are melting. The periodic cell is drawn as a wireframe, because it is a real boundary
rather than the edge of a picture.

**Both were frozen lattices until 2026-09-04, and the sentences above were describing nothing.**
The domain is built with `LennardJones::reduced()`, where σ = ε = m = 1 in SI and the only time
scale is `τ = σ√(m/ε)` — one second. Both scenes asked for `duration_s: 6.0e-12`, which is 6e-12 τ:
ten orders of magnitude short of the 0.01 τ the domain itself suggests for a *single step*. Six
picoseconds is where argon melts (σ = 3.405 Å, ε/k = 119.8 K, m = 39.948 u give τ = 2.16 ps), and
that is the number that got written down.

Measured: the mean square displacement grew as exactly `t²` — the ratio between the last frame and
the half-way one was **4.000**, which is free flight with not one collision — and the "liquid" sat
on the crystal's own lattice sites to 1e-11 σ. Every check the scenes had passed throughout, because
the *speeds* were right: equipartition gives `⟨v²⟩ = 4.161` against `3T*` = 4.2, the 321/324 of a
box with its centre-of-mass momentum removed. The initialisation was correct and only the clock was
wrong.

At `duration_s: 6.0` the crystal saturates at **0.075** of a neighbour spacing (Lindemann melts near
0.1) with a growth ratio of 0.875, and the liquid reaches **1.174** neighbour spacings with a ratio
of 2.42, which is diffusion. `every_scene_that_ships_runs_and_says_something_true` asserts both, and
that is what the equipartition check could not see.

## Light — `pantometry-optics`

| Scene | What it shows |
| --- | --- |
| `10-lamp-on-a-mirror` | A 100 W tungsten lamp on an aluminium mirror. The mirror is worse in the blue, so the lamp's *colour* decides how much becomes heat |

`pantometry-optics` has no `Domain` in it — spectra and Fresnel coefficients answer questions
rather than march a state — so this one is written in the application, like the heater and the
beam. A flat reflectance would make the colour temperature irrelevant and the whole spectral
apparatus an expensive way to multiply by a constant, which is why the test compares 2800 K
against 6500 K rather than checking one number.

## A molecule — `pantometry-forcefield`

| Scene | What it shows |
| --- | --- |
| `33-aspirin-relaxing-out-of-a-clash` | Aspirin, every one of its 21 atoms, read from the wwPDB Chemical Component Dictionary entry `AIN` sitting beside this file, typed for the Universal Force Field and **minimised**: one L-BFGS iteration a frame, 500 of them, drawn ball-and-stick with the 21 bonds the dictionary states. The dictionary's ideal coordinates put the acetyl oxygen `O4` **1.645 Å** from the ring hydrogen `H1`, a single pair worth 134 of the start's 173 kcal/mol of van der Waals energy; the run takes the whole from **185.67 to 29.58 kcal/mol** and converges in **454** iterations with the largest force on any atom 7.7e-5 kcal/mol/Å. **None of that is what it is checked against**, because no closed form says where this force field's minimum is. It is checked against what minimisation guarantees — the energy never rises, frame to frame, and a frame that moved is strictly lower — and against a published threshold rather than this run's number: the `O4`–`H1` contact opens past Bondi's radii less MolProbity's 0.4 Å serious-clash overlap, 2.32 Å, to 2.666 |

**The second file in `structures/`, and the same rule as the first.** `AIN.cif` is a byte-for-byte
copy of the entry `pantometry-forcefield` is checked against, as RCSB serves it, and a test holds the
two together.

**A step here is not a time.** A molecule's domain is a minimiser: no velocities, no temperature,
and its stability limit is infinite. `duration_s` is 500 and `frames` is 500 so that each frame is
one iteration and the clock reads iterations, which is also what makes "the energy never rises"
checkable frame by frame rather than at whatever spacing a picture was taken. After 454 the
minimiser has converged and does not move; the last 46 frames are the minimum, held.

**It does not open to a contact.** 2.666 Å is still inside the Bondi sum, 2.72 Å, and inside UFF's own
zero crossing for this pair, 2.831 Å: the ester is held planar by its conjugation, and the minimum
is the compromise between that and this contact. Neither is asserted, because the minimum is the
force field's answer and not a property of the method; the clash threshold is the claim.

## A body — `pantometry-pharmacokinetic`

| Scene | What it shows |
| --- | --- |
| `32-a-dose-distributing-and-leaving` | A 500 mg intravenous bolus into 5 L of plasma that clears 3 L/h and exchanges 8 L/h with 20 L of tissue: the classical two-compartment model. The last frame's plasma is the slow exponential alone, and `β` is the slow root of the quadratic the scene's own litres and litres per hour give, `0.09584 /h`; `a_dose_leaves_at_the_rate_the_roots_say` measures the step reaching it at first order |
| `34-a-tablet-that-meets-the-liver-first` | A **400 mg tablet**, its gut depot emptying into the **liver**, and the liver, lean tissue and fat each perfused by blood from one 5.53 L pool — the volumes and flows of a **70 kg reference adult** (Brown et al. 1997, as tabulated in an open-access article, below). The liver eliminates on the blood leaving it — the well-stirred liver, extracting `E = 60/(78.98 + 60)` = 0.432 — so only `F(1 − E)` = **0.511** of the tablet reaches the blood, measured as the ratio of two areas under the blood's curve, oral over intravenous, at **2.0e-15**. **Its partitions are benzene's**, from Rodgers and Rowland's equation and this repository's own simulated log P — octanol 2.14, decane 1.92 — so the fat's `K_p` is **39.38** and the drug stays in the body for days: four of them are run. Blood peaks at 1.07 mg/L an hour and a half in; fat, the slowest to fill and to empty, peaks at 3.71 mg/L at seven hours and by ninety-six holds **123.26 times** the blood, which its own balance in the terminal phase predicts to 1.8e-12 |

**`34`'s body is a reference adult, read from a table; its drug is illustrative, and its partitions are benzene's.** The volumes and
flows are Table 1 of

> Noorlander A, Zhang M, van Ravenzwaay B, Rietjens IMCM. *Use of physiologically based kinetic
> modeling-facilitated reverse dosimetry to predict in vivo acute toxicity of tetrodotoxin in
> rodents.* Toxicol. Sci. **187**(1), 127–138 (2022). doi:[10.1093/toxsci/kfac022](https://doi.org/10.1093/toxsci/kfac022),
> [PMC9041554](https://pmc.ncbi.nlm.nih.gov/articles/PMC9041554/), CC BY 4.0.

whose human column is footnoted to **Brown RP, Delp MD, Lindstedt SL, Rhomberg LR, Beliles RP.
*Physiological parameter values for physiologically based pharmacokinetic models.* Toxicol. Ind.
Health 13, 407–484 (1997)**, doi:10.1177/074823379701300401. The article was read, in PMC's
full-text XML; **Brown 1997 was not**, and nothing here says more about it than that the article
quotes it. The table gives a 70 kg adult, every tissue as a fraction of body weight and every
flow as a fraction of a cardiac output of `15·BW^0.74` L/h — 347.9 L/h, 5.80 L/min:

| the table's row | of body weight | of cardiac output |
| --- | --- | --- |
| fat | 0.214 | 0.052 |
| liver | 0.026 | 0.227 |
| blood | 0.079 | — |
| kidney | 0.004 | 0.175 |
| rapidly perfused tissue | 0.064 | 0.195 |
| slowly perfused tissue | 0.613 | 0.351 |

Both columns sum to exactly 1, so the table is a closed body, and the scene keeps it closed by
lumping rather than leaving anything out:

| organ | rows | volume | blood flow | `K_p` | clearance |
| --- | --- | --- | --- | --- | --- |
| blood | blood | 5.53 L | — | — | 6 L/h, renal |
| liver | liver, portal and arterial together | 1.82 L | 78.98 L/h | 2.040 | 60 L/h intrinsic, on the venous blood |
| lean tissue | the rest of the body: kidney, rapidly and slowly perfused | 47.67 L | 250.84 L/h | 1.426 | — |
| fat | fat | 14.98 L | 18.09 L/h | 39.38 | — |

- **Kilograms are litres at 1 kg/L**, an assumption: the article states no densities.
- **The flows close on the cardiac output.** Tissues hang off one blood pool in parallel, so the
  blood's outflow is the sum of what the tissues are sent: 347.91 L/h, against the table's 347.9075
  — the difference is the file's rounding to 0.01. The volumes sum to 70.00 L.
- **What is not modelled.** "Lean tissue" is a remainder and not muscle: kidney, brain, heart, gut,
  skin, muscle and bone share one `K_p` and one well-stirred volume. The kidney is not an organ
  here, and renal clearance acts on the blood pool. The liver takes the hepatic artery and the
  portal vein as one flow — the table's 0.227 — because a one-pool model has no portal
  circulation; the gut's own flow is inside the lean tissue's. There is no lung, no
  arterio-venous difference in the blood itself, and no protein binding.

**The partitions are benzene's.** `pantometry::pharmacokinetic::partition` is Rodgers and Rowland's
equation for a neutral molecule, with the rat tissue compositions their 2006 paper tabulates, and
scene `34`'s three `K_p` are what it gives a molecule with benzene's partition coefficients as
this repository simulated them: log P(octanol/water) **2.14** for the liver, the lean tissue and
the blood cells, and log P(decane/water) **1.92** for the fat, in the place the equation takes a
vegetable oil. Olive oil:saline's measured 169 would put the fat at about twice this. `fu` is
0.39957, httk's predicted value for benzene in human plasma, and the haematocrit 0.45. Lean tissue
is the volume-weighted mean of rat kidney, for the kidney and the rapidly perfused rows, and rat
muscle, for the slowly perfused — kidney standing in for heart, brain and gut, which is a proxy.
Each coefficient is to blood, the plasma value over `B:P` = 0.7226.
`the_partitions_are_benzenes_by_rodgers_and_rowland` holds the file to the equation. Rat
composition in a human body is the usual practice and is a choice.

At 6 the fat had turned the drug over in a day, and the scene ran twenty-four hours. At 39.38 the
slowest mode is 0.0209/h, a half-life of 33.2 h, and twenty-four hours had cleared only 88% of
what was absorbed and had not reached the terminal phase its checks are about; the scene runs
four days, 97.4% cleared.

**What stays illustrative is the rest of the drug**, and it is nobody's: an intrinsic clearance of 60 L/h, renal clearance of
6 L/h, `kₐ = 1/h` after a half-hour lag, and `F = 0.9` — the other 40 mg are `lost before
absorption`, booked when it is swallowed. The intrinsic clearance was kept at 60 L/h rather than
re-chosen to hold `E` at 0.4, so the reference liver's 78.98 L/h makes `E` 0.432; none of these is
a claim about a molecule.

**What it is checked against**, in `tests/scene.rs` and `tests/a_tablet_meets_the_liver_first.rs`,
each from the scene's own numbers and none against a second implementation:

- **Hepatic first pass.** Integrating every organ's balance over all time leaves algebra in the
  areas: `AUC_b(oral)/AUC_b(IV into the blood) = F(1 − E)` whatever the renal clearance is, every
  tissue that does not eliminate has `AUC_t = K_p·AUC_b`, and the liver `K_p(1 − E)` times the
  blood after the IV dose and `K_p(Q_h + CL_r)/Q_h` after the tablet. Explicit Euler satisfies the
  same algebra **exactly**, because summing its map over every step is `h Σ xₙ = −M⁻¹(x₀ + Σ b)`, so
  all eleven ratios are checked at the shipped 10 s and at 40 s and come out within 2.0e-15 of the
  closed form, under a bound of `16ε` plus the area still to come — which renal clearance alone
  bounds at `A_rem/CL_r`, and which 1 800 hours puts below 1e-15. 240 hours did for the illustrative
  body and not for the reference adult, whose slowest mode is 0.132/h; 360 hours did for that, and
  not once the fat held benzene, at 0.0209/h, where it left 1.2e-3 of the area to come.
- **The steady state an infusion implies.** Started at `C_b = R/(CL_r + Q_h E)`, each tissue at
  `K_p` times it and the liver at `K_p(1 − E)` times it, under the infusion `R` that holds it, the
  body does not move: at most 2.2e-16, one ε, in 8 640 steps, under the library's `(n + 8)ε`. Euler's fixed point
  has no `h` in it.
- **The gut, the books and the readings.** The depot is integrated exactly, so it holds
  `F·D·e^{−kₐ(T − t_lag)}` at the end to 1.6e-12; `lost before absorption` is `(1 − F)·D`; and the
  five book readings sum to the dose at every frame.
- **Each organ's place in the terminal phase.** Once one mode is left, a tissue's balance fixes
  `C_t/C_b = Q/((Q + CL)/K_p − V(1 − ρ)/h)` from the blood's own fall `ρ` per step. At 96 h the
  gut's feed into the liver is 3.1e-39 of its blood supply and the second mode `e^{−61}`, so the
  tolerance is the rounding in `ρ`, carried through the balance: fat departs by 1.8e-12, 0.21 of
  its bound. It was the gut's feed at 24 h, and is not any more because the gut is gone.
- **The body is the table it cites.** Each volume and flow is its rows' fractions of 70 kg and of
  `15·BW^0.74` L/h, to the file's half-hundredth; the tissues' flows sum to the cardiac output and
  the organs to the body weight. `the_body_is_the_reference_adult_it_cites`.

`perfusions`, `depots` and `oral` are the three keys it needed, each optional, so every scene
written before them builds to the same bits — measured on all thirty-three, the frames' JSON byte
for byte against the binary built from the commit before. A depot no dose goes through is refused,
and so is an oral dose through a depot that is not there.

## `frames` was a physics knob and is not any more

A scene says `duration_s` and `frames`, and the run used to advance by `duration_s / frames`. Each
domain then subdivided that into whole substeps no longer than its own stability limit, so the step
was `window / ceil(window / limit)` — **a function of the frame count**. Asking for more pictures
made the answer better, and nothing said so.

Measured on `15-a-hot-spot-in-a-block`, whose peak reads

| frames | 2 | 11 | 51 | 101 | 401 | 1601 |
| --- | --- | --- | --- | --- | --- | --- |
| peak K | 5.177 | 7.027 | 7.940 | 8.065 | 8.161 | 8.186 |

which is 58% between the ends and textbook first order in the step. It shipped at 11, **14% below
its own grid's converged answer**.

**A stability limit is not an accuracy limit**, and that is the whole confusion. `Solid3D`'s limit
here is 2.414e-3 s; at a fifth of it the scene is still 14% out. `max_stable_dt` says what will not
diverge, and nothing said what would be right.

`window_s` is the separation. State it and the run takes `ceil(duration_s / window_s)` whole steps,
with `frames` choosing only which of them are photographed — so the frame count cannot move a
number, and `the_frame_count_is_pictures_and_not_physics` asserts that bit-for-bit. Leave it out and
the old behaviour stands, which is why every scene written before the key is unchanged.

What tells a scene it needs one is `pantometry verify`. Its window sweep has always measured this;
what changed is that it now divides the shift by **what the run actually did** rather than by the
reading's own magnitude — for a celsius temperature that magnitude is dominated by the 273.15 the
scale carries, so a shift worth 0.966% of everything that happened was reported as 0.212% and read
as converged. Above half a percent it is a finding and carries the exit code. Three scenes tripped
it and were corrected: `15` to 88 frames, `05` to 52, and `27` to 1600.

`27` is worth its own sentence. Its shift goes 0.608, 0.000, 0.916 and 0.467% at one, two, four and
eight times its frames — **not monotone**, because what moves in a resonant cavity is the phase the
sampling lands on rather than a convergence error. The finding still means what it says there, and
it is not an error estimate; `--deep`'s measured order is what tells the two apart.

## Every one of them is run by CI

A scene in this repository is a claim, and one that parses and then produces nonsense is worse
than none at all. `tests/scene.rs` runs all forty-eight on every commit and asserts one number each —
chosen to be a property of the physics rather than of the file, so it would change if the
library broke and not merely if the scene were edited. Adding a scene without a claim fails
the test rather than passing quietly. CI also runs the real binary on the real files, which is
what a reader will type.

Running a scene is not a weak check on its own: the conservation audit is live for the whole
run, so one that leaked energy, created it, or left it unclaimed on a channel fails before it
draws anything.

## Three numbers that look wrong and are not

**A room is not quite the size you asked for.** `Room::of_air` quantises the height to a whole
number of cells so they stay square and the stability limit stays isotropic. A 3.1 m room at 81
cells across is 3.08 m tall, and its (1,1) mode is 67.97 Hz rather than the 67.67 Hz the
nominal dimensions predict.

**The bar's peak is not its mean.** In `04`, six joules raise 20 mm of aluminium by 1.240 K on
average, but the peak reads 1.332 K after four seconds. Heat arriving on a plain channel has no
place, so `Bar1D` puts it in the first cell and conduction has not finished levelling it.

**A bar's panel is in kelvin and its readings are in celsius**, and both say which. The field
returns what the cells hold; celsius is a conversion a view chooses. The editor and the viewer
make it, once, after reading the run (`viewer_core::Run::in_celsius`); the run file does not, and
the command line prints the file. So `04` prints `|K| 294.4823` for a bar whose hottest cell is at 21.33 °C. It said `|C| 21.3321` while this
application sampled fields itself and applied the offset in the same expression as the label —
which meant nothing could disagree with anything. `FRICTION.md` 22 is that gap, still open.

**The bouncing ball ends at zero.** `07` prints the last frame, and by one second the ball has
stopped. The bounces are in the middle of the strip, not at its end.

## Three dimensions

The physics always had them: `NBody`, `ContactSystem` and `Fluid` all carry `DVec3`, and
flattening to a plane was the renderer's simplification rather than the simulation's. Bodies
are drawn in an axonometric projection now, sorted back to front, with radius growing toward
the viewer and colour mixed toward the plate for distance. Without all three the picture is
flat however true the coordinates are.

Not isometric, deliberately: a true isometric view puts the axes at 120 degrees and makes a
cube ambiguous, which is a bad way to read a periodic box. Rooms and bars stay as they are —
`Room` is two-dimensional by construction, and the crate says why: a third dimension costs a
factor of √3 in the stability limit as well as the obvious one in cells.
