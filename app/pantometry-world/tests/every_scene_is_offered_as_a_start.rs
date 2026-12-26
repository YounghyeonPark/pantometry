//! The chooser's starting points, against the scenes they are.
//!
//! `presets::PRESETS` embeds every shipped scene so the editor can offer it without knowing where
//! the repository is. That list is written by hand, which is a list that goes wrong quietly
//! between a scene being added and somebody remembering — the same failure `every_domain_has_a_
//! template` exists for, and the same answer: compare it with the directory **in both
//! directions**.
//!
//! What is *not* checked here is which area a scene was filed under. That is a judgement — a power
//! module is heat in a solid and is offered under power electronics because that is what somebody
//! opening it is doing — and a test that agreed with the judgement would only be repeating it.
//! What is checked is that every area is named, non-empty, and reached by something.
//!
//! # Not under `wasm32`
//!
//! It reads the scenes directory. The presets themselves are embedded and work anywhere.

#![cfg(not(target_family = "wasm"))]

use pantometry_world::presets::{AREAS, PRESETS};
use pantometry_world::{OnDisk, Scene, World};
use std::collections::BTreeSet;

/// The scene files on disk.
fn shipped() -> BTreeSet<String> {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("scenes");
    let names: BTreeSet<String> = std::fs::read_dir(&dir)
        .expect("the scenes directory reads")
        .filter_map(Result::ok)
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with(".json"))
        .collect();
    assert!(
        names.len() >= 28,
        "only {} scenes in {}",
        names.len(),
        dir.display()
    );
    names
}

/// **Every shipped scene is offered, and every offer is a shipped scene.**
#[test]
fn every_shipped_scene_is_offered() {
    let on_disk = shipped();
    let offered: BTreeSet<String> = PRESETS.iter().map(|p| p.file.to_string()).collect();
    assert_eq!(
        offered.len(),
        PRESETS.len(),
        "a scene is offered twice: {:?}",
        PRESETS.iter().map(|p| p.file).collect::<Vec<_>>()
    );
    let missing: Vec<_> = on_disk.difference(&offered).collect();
    let ghosts: Vec<_> = offered.difference(&on_disk).collect();
    assert!(
        missing.is_empty(),
        "these scenes ship and are not offered: {missing:?}"
    );
    assert!(
        ghosts.is_empty(),
        "these are offered and do not ship: {ghosts:?}"
    );
}

/// **Every preset's title and kinds are the scene's own**, not a second copy of them.
///
/// They are generated from the file, and this is what says they still match it: a scene renamed in
/// its own JSON and not here would offer a title nothing else in the workspace uses.
#[test]
fn a_presets_title_and_kinds_are_the_scenes_own() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("scenes");
    for p in PRESETS {
        let text = std::fs::read_to_string(dir.join(p.file)).expect("the scene reads");
        let value: serde_json::Value = serde_json::from_str(&text).expect("the scene parses");
        assert_eq!(
            value["title"].as_str(),
            Some(p.title),
            "{}: the offered title is not the scene's",
            p.file
        );
        let kinds: BTreeSet<&str> = value["domains"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|d| d["kind"].as_str())
            .collect();
        let offered: BTreeSet<&str> = p.kinds.iter().copied().collect();
        assert_eq!(
            kinds, offered,
            "{}: the offered kinds are not the scene's",
            p.file
        );
        // And the text is the file, which `include_str!` gives by construction — checked anyway,
        // because a path typed one character wrong embeds a different scene and still compiles.
        assert_eq!(
            p.json, text,
            "{}: the embedded text is another file",
            p.file
        );
    }
}

/// The files a build asked for, served from what the preset holds and from nowhere else.
struct OnlyHeld {
    held: &'static [(&'static str, &'static [u8])],
    asked: std::cell::RefCell<std::collections::BTreeSet<String>>,
}

impl pantometry_world::Parts for OnlyHeld {
    fn bytes(&self, name: &str) -> Result<Vec<u8>, String> {
        self.asked.borrow_mut().insert(name.to_string());
        self.held
            .iter()
            .find(|(n, _)| *n == name)
            .map(|(_, b)| b.to_vec())
            .ok_or_else(|| format!("{name} is not held"))
    }
}

/// **`WithFiles` serves a held file by its name, and asks the directory for anything else.**
///
/// Each preset that carries a file carries one, so a `WithFiles` that returned the first held
/// file whatever it was asked for would have passed everything built on the presets. Two held
/// files, asked for by name, and a third that is neither.
#[test]
fn with_files_serves_each_held_file_by_its_name() {
    use pantometry_world::Parts;
    let dir = std::env::temp_dir().join(format!("pantometry-with-files-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a temporary directory");
    std::fs::write(dir.join("c.txt"), b"on disk").expect("a file beside");
    let files = pantometry_world::WithFiles {
        held: &[("a.pdb", b"held a"), ("b.stl", b"held b")],
        beside: pantometry_world::Beside(dir.clone()),
    };
    assert_eq!(files.bytes("b.stl").expect("held"), b"held b");
    assert_eq!(files.bytes("a.pdb").expect("held"), b"held a");
    assert_eq!(files.bytes("c.txt").expect("beside"), b"on disk");
    let missing = files.bytes("d.stl").expect_err("neither held nor beside");
    assert!(missing.contains("d.stl"), "{missing}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// **Every preset builds from what it carries**, which is what makes it a starting point rather
/// than a sample.
///
/// **This built each one beside the scenes directory, which is exactly where an opened preset is
/// not.** A preset opens as an unsaved `scene.json` wherever the editor was started, and the
/// protein opened there as a missing `structures/1CRN.pdb` while this passed. It was also held to
/// a flag set by searching for `"stl"`, which could not see a `"pdb"`. So the build here is given
/// *no directory at all*: the preset's own files, and a record of every name the builder asked
/// for, which has to be exactly the set it holds — a file it needs and does not carry fails the
/// build, and a file it carries and does not need fails the comparison.
#[test]
fn every_preset_builds_from_the_files_it_carries() {
    let mut carrying = Vec::new();
    for p in PRESETS {
        let scene: Scene = serde_json::from_str(p.json)
            .unwrap_or_else(|e| panic!("{}: the preset does not parse: {e}", p.file));
        let files = OnlyHeld {
            held: p.files,
            asked: Default::default(),
        };
        World::build_with(scene, &files)
            .unwrap_or_else(|e| panic!("{}: the preset does not build: {e}", p.file));
        let held: std::collections::BTreeSet<String> =
            p.files.iter().map(|(n, _)| n.to_string()).collect();
        assert_eq!(
            files.asked.into_inner(),
            held,
            "{}: what the build asked for is not what the preset carries",
            p.file
        );
        if !p.files.is_empty() {
            carrying.push(p.file);
        }
    }
    assert_eq!(
        carrying,
        [
            "29-a-designed-bracket-becomes-cells.json",
            "31-a-protein-shaking-at-body-temperature.json",
            // A dictionary entry, which is the third kind of file a scene names: `stl`, `pdb`
            // and now `ccd`. The generator found it by looking for any string that is a file
            // beside the scenes, which is why it needed no change to see it.
            "33-aspirin-relaxing-out-of-a-clash.json",
            // Scene 29's bracket again, cut: the same STL, which a cut block reads to cut rather
            // than to fill cells.
            "36-the-same-bracket-cut-along-its-surface.json"
        ],
        "the set of presets that carry a file has changed"
    );
}

/// **Every area is named, and every area has something in it.**
///
/// An area with nothing under it is a heading a reader can open and find empty, which is the
/// shape of a control that looks like a feature. `OnDisk` is unused here and named so the import
/// stays honest about what this file needs.
#[test]
fn every_area_is_named_and_none_is_empty() {
    let _ = OnDisk;
    let named: BTreeSet<&str> = AREAS.iter().map(|(k, _, _)| *k).collect();
    assert_eq!(named.len(), AREAS.len(), "an area key is used twice");
    for (key, name, about) in AREAS {
        assert!(!name.is_empty() && !about.is_empty(), "{key} has no words");
        let n = PRESETS.iter().filter(|p| p.area == key).count();
        assert!(n > 0, "{key} ({name}) is offered and holds nothing");
    }
    let used: BTreeSet<&str> = PRESETS.iter().map(|p| p.area).collect();
    let unnamed: Vec<_> = used.difference(&named).collect();
    assert!(
        unnamed.is_empty(),
        "presets filed under unnamed areas: {unnamed:?}"
    );
}

/// **A preset has a picture exactly when its scene has something to draw.**
///
/// `thumb: None` is what the chooser turns into "no picture — this one reports readings, not
/// places", which is a *claim about the scene*. Nothing checked it. A generator that failed on
/// one scene — the render refused, the file was not written, the path was typed wrong — would
/// have made that sentence appear under a scene that draws perfectly well, and the screen would
/// have looked deliberate.
///
/// # This is a pin on a generated file, and not corroboration
///
/// It was written as one — "two lists from two different sources, one from the tiles on disk and
/// one from a GPU render" — and that was wrong twice over, which is worth keeping because the
/// sentence was persuasive.
///
/// Both lists trace to one `eprintln!`. `pantometry view` says `this run has no panels at all`
/// (`view.rs`), `make.py` greps for that string to decide `thumb: None`, and
/// `every_shipped_scene_puts_something_on_the_canvas` greps for the same string at test time. The
/// tiles on disk *are* that check, frozen at generation. And the render is not where it comes
/// from: the no-panel branch runs before an adapter is ever requested, so it reports the same
/// five on a machine with no GPU — which is CI's case, stated in `ci.yml`. It said three here
/// after the first compartment model made it four.
///
/// What this test is, then, is a pin: a compile-time constant against five literals. It cannot
/// fail on its own, and it does not have to. It fails when somebody regenerates after a scene
/// lost its geometry, which is exactly when the screen would otherwise start claiming that scene
/// reports readings. The live check is the other file's, and it is live on any runner because of
/// where that branch sits.
#[test]
fn a_preset_has_a_picture_unless_its_scene_has_nothing_to_draw() {
    let without: Vec<&str> = PRESETS
        .iter()
        .filter(|p| p.thumb.is_none())
        .map(|p| p.file)
        .collect();
    assert_eq!(
        without,
        [
            "11-motor-thermal-network.json",
            "12-winding-heats-a-motor.json",
            "13-winding-that-heats-itself.json",
            // A compartment model, for the same reason the three above draw nothing: a graph of
            // volumes has readings and not positions.
            "32-a-dose-distributing-and-leaving.json",
            // The same kind with organs in it, which are still volumes and not places.
            "34-a-tablet-that-meets-the-liver-first.json"
        ],
        "the set of presets offered without a picture has changed"
    );
}

/// **Every tile decodes, is the size the chooser draws it at, and is not empty.**
///
/// The chooser hands the bytes to `image` and asks for a texture at 240x156; a PNG of another size
/// is silently *stretched*, and a PNG of nothing but the background is a grey rectangle that reads
/// as a scene which failed rather than as a scene with little in it.
///
/// # The four sparse ones are pinned by rank, not by a threshold
///
/// "Not background" is counted the way the renderer's own snapshot count is: pixels differing from
/// the corner, out of 37 440. The bottom of the spread is very low — `07-bouncing-ball` lights
/// **7**, `14-a-world` **14** and `06-orbits` **31**, against 10 704 for a room mode. Two are a
/// handful of point bodies, and a point is a cross about 1.2% of the frame across whatever the camera is fitted to,
/// so magnifying the crop does not rescue them: measured at a twentyfold cap, the bouncing ball is
/// a small cross in the middle of a grey field, which is a picture of the *marker*.
/// `crop_to_content` caps at three for that reason and this is the cost of it.
///
/// **`14-a-world` is the third, and it is an honest picture of the scene.** It holds a 20 mm bar, a
/// 4.4 m room and orbits 1.5e11 m across, and the viewer frames every panel at once, so what the
/// scene opens on is three planets' markers and nothing else. Its old tile was the bar alone,
/// drawn when the renderer drew one panel; regenerated, it says what opening the scene shows. The
/// way to see the bar is to frame the bar, which is a change to the viewer and not to this tile.
///
/// **`46-a-green-read-uphill-down-and-across` is the fourth, and it is to scale.** Three golf balls
/// 43 mm across have stopped on 6.5 m of green, so each is a pixel or two, in the darkest colour of
/// a scale of speeds because it is at rest.
///
/// This was a `SPARSE = 90` threshold, and the third-lowest tile lights **94** — four pixels of
/// 37 440 of headroom, so a hair's movement in one scene's render would have fired an assertion
/// saying "the set of nearly-empty tiles has changed", which would have been a lie about which
/// thing moved. Rank has no such edge: the lowest are named with their counts, and the next is
/// required to be clear of them — 170 now, for the two bars.
#[test]
fn every_tile_decodes_to_something() {
    /// What the chooser draws a tile at, and what `pantometry view --thumbnail` writes.
    const TILE: (u32, u32) = (240, 156);
    let mut lit_by: Vec<(u64, &str)> = Vec::new();
    for p in PRESETS {
        let Some(bytes) = p.thumb else { continue };
        let img = image::load_from_memory(bytes)
            .unwrap_or_else(|e| panic!("{}: the tile does not decode: {e}", p.file))
            .to_rgb8();
        assert_eq!(
            (img.width(), img.height()),
            TILE,
            "{}: the tile is {}x{} and the chooser draws it {}x{}",
            p.file,
            img.width(),
            img.height(),
            TILE.0,
            TILE.1
        );
        let bg = *img.get_pixel(0, 0);
        let lit = img.pixels().filter(|px| **px != bg).count() as u64;
        assert!(
            lit > 0,
            "{}: every pixel is the background — the tile is blank",
            p.file
        );
        lit_by.push((lit, p.file));
    }
    // A run in which every preset had `thumb: None` would light nothing and pass the loop above.
    assert_eq!(
        lit_by.len(),
        41,
        "41 presets carry a tile, and this run found {}",
        lit_by.len()
    );
    lit_by.sort_unstable();
    assert_eq!(
        &lit_by[..4],
        &[
            (13, "07-bouncing-ball.json"),
            (17, "46-a-green-read-uphill-down-and-across.json"),
            (40, "14-a-world.json"),
            (48, "06-orbits.json")
        ],
        "the four sparsest tiles are not the four that were measured"
    );
    assert!(
        lit_by[4].0 >= 90,
        "the fifth-sparsest tile is {} at {} pixels, down among the four that are markers",
        lit_by[4].1,
        lit_by[4].0
    );
}

/// **No two tiles are the same picture** — and one pair of them is.
///
/// A chooser whose pictures do not tell two scenes apart is a chooser with no pictures, and the
/// per-tile checks above cannot see it: each of these decodes, is the right size, and is far from
/// blank. Measured over the 41 committed tiles: **40 distinct images**. This said 27 and 25 while
/// the assertion below held 28 and 26, which is the drift a number in a comment has.
///
/// # One of the collisions was a real defect and this is how it was found
///
/// `08-atoms-crystal` and `09-atoms-liquid` drew the identical picture, and the reason was not the
/// renderer: both scenes were **frozen lattices**. They asked for `duration_s: 6.0e-12` against a
/// domain built in reduced units where `τ` is one second, so the run was 6e-12 τ and the mean
/// square displacement grew as exactly `t²` — free flight, not one collision. A liquid sitting on
/// the crystal's own sites draws the crystal's own picture. `scene.rs` now asserts the
/// displacement; the duration is 6.0; and the two tiles differ.
///
/// # The other is explicable, and pinned rather than fixed
///
/// A tile's shade is the sample's value normalised over the run's own range, and the frame is the
/// last one — so two heat scenes in the same block, driven to the same steady state by the same
/// heater, produce the same *normalised* field whatever the material between them is. That one is
/// exact rather than approximate: with no cooling, one material and a uniform source, a uniform
/// field is a fixed point of the update for any conductivity, so all 1331 cells hold one number.
/// `--frame` is not the culprit — `20-melting-a-block-of-ice` at frames 0, 6 and 11 gives three
/// different pictures.
///
/// That scene was the third of them until 2026-12-22. Its run is shown in Celsius, from -10 to 27,
/// and a range with zero inside it takes the diverging scale; the committed tile was older than
/// that and nothing here could say so.
///
/// So this is honest and it is still bad on the screen. What is asserted is the *set* of
/// collisions: a new one is a scene that stopped being distinguishable from another, and the last
/// time that happened it was a units error ten orders of magnitude wide.
#[test]
fn the_tiles_tell_the_scenes_apart_or_say_which_they_do_not() {
    let mut by_bytes: std::collections::BTreeMap<&[u8], Vec<&str>> =
        std::collections::BTreeMap::new();
    for p in PRESETS {
        if let Some(bytes) = p.thumb {
            by_bytes.entry(bytes).or_default().push(p.file);
        }
    }
    let mut same: Vec<Vec<&str>> = by_bytes.values().filter(|v| v.len() > 1).cloned().collect();
    same.sort_unstable();
    assert_eq!(
        same,
        [vec![
            "21-a-wax-thermal-buffer.json",
            "22-wax-in-an-aluminium-matrix.json"
        ],],
        "the set of scenes whose tiles are the same picture has changed"
    );
    assert_eq!(
        by_bytes.len(),
        40,
        "41 tiles, and {} of them are distinct pictures",
        by_bytes.len()
    );
}
