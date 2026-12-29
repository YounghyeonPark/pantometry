//! The forty-eight shipped scenes, offered as starting points.
//!
//! **A chooser asked "what are you simulating?" and answered with `bar`, `block` and `hall`.**
//! That is the scene format's vocabulary, which is the right vocabulary for a file and the wrong
//! one for somebody deciding what to make: the reader has to already know what a `puck` is to
//! discover that it is an espresso basket.
//!
//! So the first screen offers **what these are simulations of**, and the things it offers are the
//! scenes this repository already ships. Every one of them runs in CI on every commit and checks
//! itself against a closed form, so a starting point that works is guaranteed by tests that exist
//! rather than by a new set of examples somebody would have to keep true.
//!
//! # The areas are an assignment, and the set of scenes is not
//!
//! Which area a scene belongs in is a judgement — `24-a-power-module` is heat in a solid and is
//! filed under power electronics because that is what somebody opening it is doing. What is *not*
//! a judgement is the set: `every_shipped_scene_is_offered` holds these against the directory in
//! both directions, so a new scene has to be placed and a removed one has to go.
//!
//! # Embedded, because a binary does not know where the repository is
//!
//! `include_str!`, for the reason `templates` gives: `editor-core` compiles to `wasm32`, where
//! there is no disk to read a scene off. 52 329 bytes for all forty-eight as committed, measured
//! 2026-12-29 — a working copy can hold more, since
//! git may check a scene out with CRLF, and one here held 35 062 for thirty-seven. It said 35 524
//! for thirty-eight, 34 720 for thirty-seven; 30 318 for thirty-six, where the commit that wrote it holds 29 777; 29 462
//! for thirty-five, 28 758 for thirty-four, and twenty-seven kilobytes for thirty-three, which was
//! 27 318.

/// One scene, offered as a starting point.
pub struct Preset {
    /// The file it came from, which is also how it is held against the directory.
    pub file: &'static str,
    /// Which [`AREAS`] entry it is filed under.
    pub area: &'static str,
    /// The scene's own title, read from the file rather than written again here.
    pub title: &'static str,
    /// The kinds of domain it holds, so a reader can see what physics they are getting.
    pub kinds: &'static [&'static str],
    /// The files it names beside itself, as `(the name the scene writes, the bytes)`.
    ///
    /// **A preset opened as an unsaved project has no "beside".** It is a `scene.json` in
    /// whatever directory the editor was started from, so `structures/1CRN.pdb` was looked for
    /// there and the protein opened as an error and an empty viewport. This field was a flag,
    /// `needs_a_part`, set by searching the scene for `"stl"` — which could not see a `"pdb"`, so
    /// the one warning it existed to give was missing from the scene that needed it. The files
    /// travel with the preset now, and [`WithFiles`](crate::WithFiles) serves them.
    pub files: &'static [(&'static str, &'static [u8])],
    /// The scene, as text.
    pub json: &'static str,
    /// A picture of its last frame, as PNG, or `None` when there is nothing to draw.
    ///
    /// **Five have none.** A `network`, two `winding`s and two compartment models report readings
    /// rather than places, so a run of them carries no panel and there is nothing for the shell to
    /// render. They are offered with their words and no tile, which is what they are. This said
    /// three for as long as the first compartment model had been a scene.
    pub thumb: Option<&'static [u8]>,
}

/// What the areas are called, in the order they are offered.
///
/// `(key, name, what it is)`. The key is what a [`Preset`] files itself under.
pub const AREAS: [(&str, &str, &str); AREA_COUNT] = [
    (
        "heat",
        "Heat in solids",
        "conduction, melting, a coating, a part radiating across a gap",
    ),
    (
        "power",
        "Power electronics",
        "a busbar, a power module, what cold does to its solder, and three chips on water",
    ),
    (
        "mechanics",
        "Stretched and cracked",
        "rubber past where Hooke's law holds, and a bond line its cure cracks",
    ),
    (
        "motors",
        "Motors",
        "a winding, the steel around it, and the housing outside that",
    ),
    (
        "rooms",
        "Rooms and sound",
        "standing modes in two dimensions and in three",
    ),
    (
        "optics",
        "Light on a surface",
        "a beam, a lamp with a real spectrum, and a coating",
    ),
    (
        "flow",
        "Flow",
        "pressure-driven water, and liquid through a packed bed",
    ),
    (
        "matter",
        "Matter",
        "atoms in a lattice and out of one, and a particle in a well",
    ),
    (
        "proteins",
        "Molecules",
        "a fold's collective motions, and a drug relaxed under a force field",
    ),
    (
        "medicine",
        "A dose in a body",
        "compartments, a tablet through the liver, and the curves a dose traces",
    ),
    (
        "radio",
        "Resonant cavities",
        "Maxwell's equations on a Yee grid",
    ),
    ("orbits", "Orbits", "bodies under their own gravity"),
    (
        "contact",
        "Balls and contact",
        "a cradle, a break, a race down a slope, a pile, a column that tips, and a bounce",
    ),
    (
        "everything",
        "All of it at once",
        "five domains, four crates, one clock and one audit",
    ),
];

/// How many areas there are.
pub const AREA_COUNT: usize = 14;

/// Every shipped scene, as a starting point.
pub const PRESETS: [Preset; 48] = [
    Preset {
        file: "01-room-mode.json",
        area: "rooms",
        title: "a small room ringing in its (1,1) mode",
        kinds: &["room"],
        files: &[],
        json: include_str!("../scenes/01-room-mode.json"),
        thumb: Some(include_bytes!("../thumbnails/01-room-mode.png")),
    },
    Preset {
        file: "02-room-higher-mode.json",
        area: "rooms",
        title: "the (3,2) mode: more nodal lines, and a higher note",
        kinds: &["room"],
        files: &[],
        json: include_str!("../scenes/02-room-higher-mode.json"),
        thumb: Some(include_bytes!("../thumbnails/02-room-higher-mode.png")),
    },
    Preset {
        file: "03-room-pulse.json",
        area: "rooms",
        title: "a clap in the corner, spreading and coming back",
        kinds: &["room"],
        files: &[],
        json: include_str!("../scenes/03-room-pulse.json"),
        thumb: Some(include_bytes!("../thumbnails/03-room-pulse.png")),
    },
    Preset {
        file: "04-heater-and-bar.json",
        area: "heat",
        title: "a heater pays joules onto the bus and a bar takes them",
        kinds: &["bar", "heater"],
        files: &[],
        json: include_str!("../scenes/04-heater-and-bar.json"),
        thumb: Some(include_bytes!("../thumbnails/04-heater-and-bar.png")),
    },
    Preset {
        file: "05-beam-on-bar.json",
        area: "optics",
        title: "a beam that heats where it lands, and the heat spreading afterwards",
        kinds: &["bar", "beam"],
        files: &[],
        json: include_str!("../scenes/05-beam-on-bar.json"),
        thumb: Some(include_bytes!("../thumbnails/05-beam-on-bar.png")),
    },
    Preset {
        file: "06-orbits.json",
        area: "orbits",
        title: "four satellites, tilted out of one plane, and Kepler's third law",
        kinds: &["orbit"],
        files: &[],
        json: include_str!("../scenes/06-orbits.json"),
        thumb: Some(include_bytes!("../thumbnails/06-orbits.png")),
    },
    Preset {
        file: "07-bouncing-ball.json",
        area: "contact",
        title: "a ball bouncing on a penalty contact, and the heat its dashpot makes",
        kinds: &["bounce", "lump"],
        files: &[],
        json: include_str!("../scenes/07-bouncing-ball.json"),
        thumb: Some(include_bytes!("../thumbnails/07-bouncing-ball.png")),
    },
    Preset {
        file: "08-atoms-crystal.json",
        area: "matter",
        title: "a Lennard-Jones crystal at T* = 0.15: atoms rattling in place",
        kinds: &["atoms"],
        files: &[],
        json: include_str!("../scenes/08-atoms-crystal.json"),
        thumb: Some(include_bytes!("../thumbnails/08-atoms-crystal.png")),
    },
    Preset {
        file: "09-atoms-liquid.json",
        area: "matter",
        title: "the same atoms at T* = 1.4: the lattice is gone and they wander",
        kinds: &["atoms"],
        files: &[],
        json: include_str!("../scenes/09-atoms-liquid.json"),
        thumb: Some(include_bytes!("../thumbnails/09-atoms-liquid.png")),
    },
    Preset {
        file: "10-lamp-on-a-mirror.json",
        area: "optics",
        title: "a tungsten lamp on an aluminium mirror, and the heat the blue end leaves",
        kinds: &["bar", "light"],
        files: &[],
        json: include_str!("../scenes/10-lamp-on-a-mirror.json"),
        thumb: Some(include_bytes!("../thumbnails/10-lamp-on-a-mirror.png")),
    },
    Preset {
        file: "11-motor-thermal-network.json",
        area: "motors",
        title: "a motor that starts under load, and the winding overshoot a steady run cannot show",
        kinds: &["heater", "network"],
        files: &[],
        json: include_str!("../scenes/11-motor-thermal-network.json"),
        thumb: None,
    },
    Preset {
        file: "12-winding-heats-a-motor.json",
        area: "motors",
        title: "the same motor, with the heat computed instead of stated",
        kinds: &["network", "winding"],
        files: &[],
        json: include_str!("../scenes/12-winding-heats-a-motor.json"),
        thumb: None,
    },
    Preset {
        file: "13-winding-that-heats-itself.json",
        area: "motors",
        title: "a winding whose resistance follows its own temperature",
        kinds: &["network", "winding"],
        files: &[],
        json: include_str!("../scenes/13-winding-that-heats-itself.json"),
        thumb: None,
    },
    Preset {
        file: "14-a-world.json",
        area: "everything",
        title: "a world: five domains, four crates, one clock and one audit",
        kinds: &["bar", "beam", "light", "orbit", "room"],
        files: &[],
        json: include_str!("../scenes/14-a-world.json"),
        thumb: Some(include_bytes!("../thumbnails/14-a-world.png")),
    },
    Preset {
        file: "15-a-hot-spot-in-a-block.json",
        area: "heat",
        title: "a hot spot in a block of aluminium, spreading in three dimensions",
        kinds: &["block"],
        files: &[],
        json: include_str!("../scenes/15-a-hot-spot-in-a-block.json"),
        thumb: Some(include_bytes!("../thumbnails/15-a-hot-spot-in-a-block.png")),
    },
    Preset {
        file: "16-a-room-with-a-ceiling.json",
        area: "rooms",
        title: "the oblique (1,1,1) mode of a room with a ceiling",
        kinds: &["hall"],
        files: &[],
        json: include_str!("../scenes/16-a-room-with-a-ceiling.json"),
        thumb: Some(include_bytes!("../thumbnails/16-a-room-with-a-ceiling.png")),
    },
    Preset {
        file: "17-a-busbar-with-a-notch.json",
        area: "power",
        title: "a busbar with a notch, and the resistance the shape actually has",
        kinds: &["conductor", "lump"],
        files: &[],
        json: include_str!("../scenes/17-a-busbar-with-a-notch.json"),
        thumb: Some(include_bytes!("../thumbnails/17-a-busbar-with-a-notch.png")),
    },
    Preset {
        file: "18-an-espresso-shot.json",
        area: "flow",
        title: "an espresso shot, and the same basket with a gap at its wall",
        kinds: &["puck"],
        files: &[],
        json: include_str!("../scenes/18-an-espresso-shot.json"),
        thumb: Some(include_bytes!("../thumbnails/18-an-espresso-shot.png")),
    },
    Preset {
        file: "19-a-coating-stops-the-heat.json",
        area: "optics",
        title: "a hot face in aluminium, meeting a wall of borosilicate halfway",
        kinds: &["block"],
        files: &[],
        json: include_str!("../scenes/19-a-coating-stops-the-heat.json"),
        thumb: Some(include_bytes!("../thumbnails/19-a-coating-stops-the-heat.png")),
    },
    Preset {
        file: "20-melting-a-block-of-ice.json",
        area: "heat",
        title: "a heater melting a block of ice, and the plateau it holds at while it does",
        kinds: &["block", "heater"],
        files: &[],
        json: include_str!("../scenes/20-melting-a-block-of-ice.json"),
        thumb: Some(include_bytes!("../thumbnails/20-melting-a-block-of-ice.png")),
    },
    Preset {
        file: "21-a-wax-thermal-buffer.json",
        area: "heat",
        title: "a wax thermal buffer holding a plateau, its octadecane named from the material library",
        kinds: &["block", "heater"],
        files: &[],
        json: include_str!("../scenes/21-a-wax-thermal-buffer.json"),
        thumb: Some(include_bytes!("../thumbnails/21-a-wax-thermal-buffer.png")),
    },
    Preset {
        file: "22-wax-in-an-aluminium-matrix.json",
        area: "heat",
        title: "the same wax buffer with an aluminium matrix through it, declared as a composite",
        kinds: &["block", "heater"],
        files: &[],
        json: include_str!("../scenes/22-wax-in-an-aluminium-matrix.json"),
        thumb: Some(include_bytes!("../thumbnails/22-wax-in-an-aluminium-matrix.png")),
    },
    Preset {
        file: "23-a-part-radiating-to-its-lid.json",
        area: "heat",
        title: "a hot part in a housing, radiating and convecting to a cooled lid",
        kinds: &["block"],
        files: &[],
        json: include_str!("../scenes/23-a-part-radiating-to-its-lid.json"),
        thumb: Some(include_bytes!("../thumbnails/23-a-part-radiating-to-its-lid.png")),
    },
    Preset {
        file: "24-a-power-module-junction-to-ambient.json",
        area: "power",
        title: "a power module: 45 W from the die, junction to ambient through the stack",
        kinds: &["block"],
        files: &[],
        json: include_str!("../scenes/24-a-power-module-junction-to-ambient.json"),
        thumb: Some(include_bytes!("../thumbnails/24-a-power-module-junction-to-ambient.png")),
    },
    Preset {
        file: "25-what-140-kelvin-does-to-the-solder.json",
        area: "power",
        title: "the same power module, and what 140 kelvin does to its solder",
        kinds: &["block", "structure"],
        files: &[],
        json: include_str!("../scenes/25-what-140-kelvin-does-to-the-solder.json"),
        thumb: Some(include_bytes!("../thumbnails/25-what-140-kelvin-does-to-the-solder.png")),
    },
    Preset {
        file: "26-poiseuille-in-a-cooling-channel.json",
        area: "flow",
        title: "pressure-driven water in a 2 mm channel, against Poiseuille",
        kinds: &["channel"],
        files: &[],
        json: include_str!("../scenes/26-poiseuille-in-a-cooling-channel.json"),
        thumb: Some(include_bytes!("../thumbnails/26-poiseuille-in-a-cooling-channel.png")),
    },
    Preset {
        file: "27-a-cavity-ringing-at-its-own-frequency.json",
        area: "radio",
        title: "a 120 x 120 mm vacuum cavity ringing in its (1,0,1) mode",
        kinds: &["cavity"],
        files: &[],
        json: include_str!("../scenes/27-a-cavity-ringing-at-its-own-frequency.json"),
        thumb: Some(include_bytes!("../thumbnails/27-a-cavity-ringing-at-its-own-frequency.png")),
    },
    Preset {
        file: "28-an-eigenstate-that-does-not-move.json",
        area: "matter",
        title: "an electron in the third state of a 10 nm well, which does not move",
        kinds: &["well"],
        files: &[],
        json: include_str!("../scenes/28-an-eigenstate-that-does-not-move.json"),
        thumb: Some(include_bytes!("../thumbnails/28-an-eigenstate-that-does-not-move.png")),
    },
    Preset {
        file: "29-a-designed-bracket-becomes-cells.json",
        area: "heat",
        title: "a designed bracket carrying a module's heat along its own shape to its bolts",
        kinds: &["block"],
        files: &[("parts/l-bracket.stl", include_bytes!("../scenes/parts/l-bracket.stl"))],
        json: include_str!("../scenes/29-a-designed-bracket-becomes-cells.json"),
        thumb: Some(include_bytes!("../thumbnails/29-a-designed-bracket-becomes-cells.png")),
    },
    Preset {
        file: "30-two-phases-crossing-at-a-clearance.json",
        area: "power",
        title: "two blackened busbars crossing at a clearance, one at twice the current, in still air",
        kinds: &["block"],
        files: &[],
        json: include_str!("../scenes/30-two-phases-crossing-at-a-clearance.json"),
        thumb: Some(include_bytes!("../thumbnails/30-two-phases-crossing-at-a-clearance.png")),
    },
    Preset {
        file: "31-a-protein-shaking-at-body-temperature.json",
        area: "proteins",
        title: "crambin at body temperature, moving along the collective modes its own fold has",
        kinds: &["protein"],
        files: &[("structures/1CRN.pdb", include_bytes!("../scenes/structures/1CRN.pdb"))],
        json: include_str!("../scenes/31-a-protein-shaking-at-body-temperature.json"),
        thumb: Some(include_bytes!("../thumbnails/31-a-protein-shaking-at-body-temperature.png")),
    },
    Preset {
        file: "32-a-dose-distributing-and-leaving.json",
        area: "medicine",
        title: "a 500 mg bolus distributing into tissue and leaving the body, twelve hours of it",
        kinds: &["compartments"],
        files: &[],
        json: include_str!("../scenes/32-a-dose-distributing-and-leaving.json"),
        thumb: None,
    },
    Preset {
        file: "33-aspirin-relaxing-out-of-a-clash.json",
        area: "proteins",
        title: "aspirin relaxing from the dictionary's ideal coordinates, one minimiser step a frame",
        kinds: &["molecule"],
        files: &[("structures/AIN.cif", include_bytes!("../scenes/structures/AIN.cif"))],
        json: include_str!("../scenes/33-aspirin-relaxing-out-of-a-clash.json"),
        thumb: Some(include_bytes!("../thumbnails/33-aspirin-relaxing-out-of-a-clash.png")),
    },
    Preset {
        file: "34-a-tablet-that-meets-the-liver-first.json",
        area: "medicine",
        title: "a 400 mg tablet absorbed through the liver and carried by blood into lean tissue and fat, four days of it",
        kinds: &["compartments"],
        files: &[],
        json: include_str!("../scenes/34-a-tablet-that-meets-the-liver-first.json"),
        thumb: None,
    },
    Preset {
        file: "35-a-hot-ball-beside-a-bored-hole.json",
        area: "heat",
        title: "a hot copper ball cast into aluminium, beside a hole bored right through",
        kinds: &["block"],
        files: &[],
        json: include_str!("../scenes/35-a-hot-ball-beside-a-bored-hole.json"),
        thumb: Some(include_bytes!("../thumbnails/35-a-hot-ball-beside-a-bored-hole.png")),
    },
    Preset {
        file: "36-the-same-bracket-cut-along-its-surface.json",
        area: "heat",
        title: "the same designed bracket, cut along its own surface rather than filled cell by cell",
        kinds: &["block"],
        files: &[("parts/l-bracket.stl", include_bytes!("../scenes/parts/l-bracket.stl"))],
        json: include_str!("../scenes/36-the-same-bracket-cut-along-its-surface.json"),
        thumb: Some(include_bytes!("../thumbnails/36-the-same-bracket-cut-along-its-surface.png")),
    },
    Preset {
        file: "37-the-same-module-switched-on-and-off.json",
        area: "power",
        title: "the same power module switched on and off, and the life its solder has",
        kinds: &["block", "structure"],
        files: &[],
        json: include_str!("../scenes/37-the-same-module-switched-on-and-off.json"),
        thumb: Some(include_bytes!("../thumbnails/37-the-same-module-switched-on-and-off.png")),
    },
    Preset {
        file: "38-a-rubber-strip-pulled-far.json",
        area: "mechanics",
        title: "a rubber strip pulled to 1.81 times its length, where Hooke's law says 1.5",
        kinds: &["structure"],
        files: &[],
        json: include_str!("../scenes/38-a-rubber-strip-pulled-far.json"),
        thumb: Some(include_bytes!("../thumbnails/38-a-rubber-strip-pulled-far.png")),
    },
    Preset {
        file: "39-a-thick-bond-line-cracks-and-a-thin-one-holds.json",
        area: "mechanics",
        title: "a bond line cooled from its cure cracks 1 to 5.5 mm, and one half its size only by fatigue",
        kinds: &["block", "structure"],
        files: &[],
        json: include_str!("../scenes/39-a-thick-bond-line-cracks-and-a-thin-one-holds.json"),
        thumb: Some(include_bytes!("../thumbnails/39-a-thick-bond-line-cracks-and-a-thin-one-holds.png")),
    },
    Preset {
        file: "40-two-balls-in-two-balls-out.json",
        area: "contact",
        title: "Newton's cradle on a line: two balls arrive, two leave, and the wall sends them back",
        kinds: &["balls"],
        files: &[],
        json: include_str!("../scenes/40-two-balls-in-two-balls-out.json"),
        thumb: Some(include_bytes!("../thumbnails/40-two-balls-in-two-balls-out.png")),
    },
    Preset {
        file: "41-a-break-on-a-pool-table.json",
        area: "contact",
        title: "a break: a cue ball at 8 m/s into fifteen, sliding, rolling and off the cushions",
        kinds: &["balls", "lump"],
        files: &[],
        json: include_str!("../scenes/41-a-break-on-a-pool-table.json"),
        thumb: Some(include_bytes!("../thumbnails/41-a-break-on-a-pool-table.png")),
    },
    Preset {
        file: "42-three-balls-race-down-a-slope.json",
        area: "contact",
        title: "three balls down a slope: solid and hollow roll, and the one with no grip beats both",
        kinds: &["balls", "lump"],
        files: &[],
        json: include_str!("../scenes/42-three-balls-race-down-a-slope.json"),
        thumb: Some(include_bytes!("../thumbnails/42-three-balls-race-down-a-slope.png")),
    },
    Preset {
        file: "43-a-pile-settles-and-weighs-what-it-is.json",
        area: "contact",
        title: "thirty balls dropped into a tray settle to a pile, and the tray holds their weight",
        kinds: &["balls", "lump"],
        files: &[],
        json: include_str!("../scenes/43-a-pile-settles-and-weighs-what-it-is.json"),
        thumb: Some(include_bytes!("../thumbnails/43-a-pile-settles-and-weighs-what-it-is.png")),
    },
    Preset {
        file: "44-three-chips-on-one-cold-plate.json",
        area: "power",
        title: "three chips on one cold plate: each is hotter than the one upstream of it",
        kinds: &["block", "structure"],
        files: &[],
        json: include_str!("../scenes/44-three-chips-on-one-cold-plate.json"),
        thumb: Some(include_bytes!("../thumbnails/44-three-chips-on-one-cold-plate.png")),
    },
    Preset {
        file: "45-three-chips-switched-on-and-off-over-water.json",
        area: "power",
        title: "three chips switched on and off over one cold plate: the last in the water fails first",
        kinds: &["block", "structure"],
        files: &[],
        json: include_str!("../scenes/45-three-chips-switched-on-and-off-over-water.json"),
        thumb: Some(include_bytes!("../thumbnails/45-three-chips-switched-on-and-off-over-water.png")),
    },
    Preset {
        file: "46-a-green-read-uphill-down-and-across.json",
        area: "contact",
        title: "a putting green read uphill, downhill and across a two per cent slope",
        kinds: &["balls", "lump"],
        files: &[],
        json: include_str!("../scenes/46-a-green-read-uphill-down-and-across.json"),
        thumb: Some(include_bytes!("../thumbnails/46-a-green-read-uphill-down-and-across.png")),
    },
    Preset {
        file: "47-three-spinning-balls-stop-in-turn.json",
        area: "contact",
        title: "three balls spinning on the spot stop in turn, each twice as late as the last",
        kinds: &["balls", "lump"],
        files: &[],
        json: include_str!("../scenes/47-three-spinning-balls-stop-in-turn.json"),
        thumb: Some(include_bytes!("../thumbnails/47-three-spinning-balls-stop-in-turn.png")),
    },
    Preset {
        file: "48-three-columns-on-one-slope-and-the-tallest-falls.json",
        area: "contact",
        title: "three columns on one slope: the two that lean over their feet stand, the third falls",
        kinds: &["clumps", "lump"],
        files: &[],
        json: include_str!("../scenes/48-three-columns-on-one-slope-and-the-tallest-falls.json"),
        thumb: Some(include_bytes!("../thumbnails/48-three-columns-on-one-slope-and-the-tallest-falls.png")),
    },
];
