//! **`run scene.json out.pvd` writes what the library writes, at the paths its index names.**
//!
//! The library's `vtk_series` is checked against closed forms, and once against VTK's own reader,
//! in `pantometry-view`. What is left for the binary is the plumbing, and each piece of it fails
//! quietly: a directory named for something other than the stem leaves every path in the index
//! pointing at nothing, a file written beside the working directory instead of beside the index
//! is the same, and a `.vtm` that took the first frame rather than the last looks like a run that
//! did not move. So the binary is run, and every file it wrote is compared, byte for byte, with
//! the library's on the same scene's frames, found where the index says.
//!
//! # Why these two scenes, and not scene 14
//!
//! Scene 14 has a field, bodies and paths at once, and was the first choice. Its room's pulse is
//! the platform's `exp` and its orbits the platform's `sin` and `cos`, and **this binary and this
//! test do not get the same last bit from them**. Measured 2026-12-12: the room's field already
//! differed in the first frame, where nothing but the pulse's `exp` has run, and in the last it
//! differed in 2622 of its 2623 values, by at most `5.0e-15` on values up to `0.50`, while the
//! bar beside it — plain arithmetic — matched to the bit. The binary agreed with itself across
//! two runs. That is the boundary CLAUDE.md draws for determinism, not a
//! defect in either, and a byte comparison cannot be made across it. Scene 07 (bodies, and
//! readings with no shape) and scene 10 (a field) stay inside it, and the byte comparison is what
//! says so: were either to cross it, these tests would fail rather than pass by tolerance.

use pantometry_world::{Beside, Scene, World};

/// Bodies, and two readings that no dataset can carry.
const BODIES: &str = "07-bouncing-ball.json";
/// A field.
const FIELD: &str = "10-lamp-on-a-mirror.json";

fn scene_path(name: &str) -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../pantometry-world/scenes")
        .join(name)
}

/// The scene's frames, built the way the binary builds it.
fn frames(name: &str) -> Vec<pantometry_world::Frame> {
    let path = scene_path(name);
    let text = std::fs::read_to_string(&path).expect("the scene is shipped");
    let scene: Scene = serde_json::from_str(&text).expect("the scene parses");
    let mut world =
        World::build_with_accelerator(scene, &Beside::of(&path), &pantometry_gpu::OnTheGpu)
            .expect("the scene builds");
    world.run().expect("the scene runs")
}

/// Run the binary on a scene into a fresh directory, and return that directory and what it
/// printed.
fn written(name: &str, file: &str) -> (std::path::PathBuf, String) {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("paraview")
        .join(format!("{name}-{file}").replace('.', "_"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_pantometry"))
        .args([
            "run",
            &scene_path(name).to_string_lossy(),
            &dir.join(file).to_string_lossy(),
        ])
        .output()
        .expect("the binary runs");
    let said = String::from_utf8_lossy(&out.stdout).into_owned();
    assert!(
        out.status.success(),
        "{name} {file}: {}\n{said}",
        String::from_utf8_lossy(&out.stderr)
    );
    (dir, said)
}

/// Every file under `dir`, relative to it with `/`, sorted.
fn on_disk(dir: &std::path::Path) -> Vec<String> {
    let mut out = Vec::new();
    let mut todo = vec![dir.to_path_buf()];
    while let Some(d) = todo.pop() {
        for e in std::fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                todo.push(p);
            } else {
                let rel = p
                    .strip_prefix(dir)
                    .unwrap()
                    .to_string_lossy()
                    .replace('\\', "/");
                out.push(rel);
            }
        }
    }
    out.sort();
    out
}

fn read(dir: &std::path::Path, rel: &str) -> String {
    std::fs::read_to_string(dir.join(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"))
}

/// The `file` of every `<DataSet .../>` an index names.
fn named(index: &str) -> Vec<&str> {
    index
        .split(" file=\"")
        .skip(1)
        .map(|rel| &rel[..rel.find('"').unwrap()])
        .collect()
}

#[test]
fn the_binarys_series_is_the_librarys_and_where_its_index_says() {
    for (name, ext) in [(BODIES, ".vtp"), (FIELD, ".vti")] {
        let frames = frames(name);
        assert!(frames.len() > 2, "{name}: a run worth a slider");
        let lib = pantometry::view::vtk_series(&frames, "out");

        let (dir, said) = written(name, "out.pvd");
        assert_eq!(
            read(&dir, "out.pvd"),
            lib.collection,
            "{name}: the collection"
        );
        let mut want: Vec<String> = lib.files.iter().map(|d| d.file.clone()).collect();
        want.push("out.pvd".into());
        want.sort();
        assert_eq!(on_disk(&dir), want, "{name}: the files, and nothing else");
        for d in &lib.files {
            assert_eq!(read(&dir, &d.file), d.document, "{name}: {}", d.file);
        }
        // The collection names each frame's index beside it, and each index names its datasets
        // relative to its own directory, `out/`; every one is a file there.
        let indexes: Vec<&str> = named(&lib.collection);
        assert_eq!(indexes.len(), frames.len(), "{name}: a frame each");
        let mut datasets = 0;
        for index in indexes {
            assert!(
                dir.join(index).is_file(),
                "{name}: the collection names {index}"
            );
            for rel in named(&read(&dir, index)) {
                assert!(rel.ends_with(ext), "{name}: {rel}");
                assert!(
                    dir.join("out").join(rel).is_file(),
                    "{name}: {index} names {rel}"
                );
                datasets += 1;
            }
        }
        assert_eq!(datasets, frames.len(), "{name}: one dataset per frame");
        assert!(
            said.contains(&format!("{datasets} dataset(s)"))
                && said.contains(&format!("{} frames", frames.len())),
            "{said}"
        );
        // A domain that has readings and no shape is said, as the library says it.
        assert!(!lib.notes.is_empty(), "{name} has a domain with no shape");
        for n in &lib.notes {
            assert!(said.contains(&format!("note: {n}")), "{n}\n{said}");
        }
    }
}

#[test]
fn the_binarys_frame_is_the_last_one() {
    let frames = frames(FIELD);
    let last = frames.last().unwrap();
    let lib = pantometry::view::vtk(last, "end");
    let (dir, _) = written(FIELD, "end.vtm");
    assert_eq!(read(&dir, "end.vtm"), lib.index);
    let mut want: Vec<String> = lib.datasets.iter().map(|d| d.file.clone()).collect();
    want.push("end.vtm".into());
    want.sort();
    assert_eq!(on_disk(&dir), want);
    for d in &lib.datasets {
        assert_eq!(read(&dir, &d.file), d.document, "{}", d.file);
    }
    // Not the first frame: the mirror warms, so its first frame writes other bytes.
    let first = pantometry::view::vtk(&frames[0], "end");
    assert_ne!(
        first.datasets[0].document, lib.datasets[0].document,
        "the first and last frames are the same, so this cannot tell them apart"
    );
}

/// **A structure is one dataset ParaView can warp by its displacement and colour by its stress.**
///
/// Its displacement components and its element fields have to land in the structure's own `.vti`
/// — which they do only if each is on the structure's image to the bit — and the three components
/// have to be the vector *Warp By Vector* reads.
///
/// Two scenes. Scene 25's solder flows and creeps, so its structure has every field a structure
/// can have; it is cut to the first two of its twelve frames, since every field is there from the
/// start and the whole run is a hundred seconds of a debug build for nothing more. And scene 38's
/// strip **at five cells of 1.1 mm along its length instead of twelve of 2**: the elements' box
/// and the nodes' can be written two ways, `n · (cell · 1e-3)` and `(n · cell) · 1e-3`, and at
/// every size a shipped structure uses (1.5, 2, 0.0625 and 0.125 mm) the two round alike —
/// measured, so a world that sampled its elements on the body's own size passes on every shipped
/// scene. A width a bit apart is not enough either: twelve cells of 1.1 mm differ in the width and
/// not in the spacing, which is what places the points, and a sabotage passed there. Five cells
/// of 1.1 mm differ in the spacing, and there the stress is a dataset of its own.
///
/// The check that the vector is on the right points is the structure's own `|u|`, which the
/// world samples through the body's one nominated field, independently of the three components
/// the vector is built from: at every node, the vector's length is `|u|` there.
#[test]
fn a_structure_is_one_dataset_with_its_displacement_as_a_vector() {
    let solder = scene_path("25-what-140-kelvin-does-to-the-solder.json");
    let mut short = json(&solder);
    let per_frame =
        short["duration_s"].as_f64().expect("timed") / short["frames"].as_f64().expect("framed");
    short["duration_s"] = (2.0 * per_frame).into();
    short["frames"] = 2.into();
    one_dataset(
        &solder,
        short,
        "stress",
        &["von Mises [Pa]", "plastic strain", "creep strain"],
    );

    let strip = scene_path("38-a-rubber-strip-pulled-far.json");
    let mut odd = json(&strip);
    odd["domains"][0]["cell_mm"] = 1.1.into();
    odd["domains"][0]["cells"][0] = 5.into();
    one_dataset(&strip, odd, "strip", &["von Mises [Pa]"]);
}

fn json(path: &std::path::Path) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(path).expect("the scene is shipped"))
        .expect("the scene parses")
}

/// Run `scene`, and hold its last frame's structure `name` to one dataset with its displacement
/// as the vector and `cells` among its cell data.
fn one_dataset(path: &std::path::Path, scene: serde_json::Value, name: &str, cells: &[&str]) {
    let scene: Scene = serde_json::from_value(scene).expect("the scene parses");
    let frames = World::build_with_accelerator(scene, &Beside::of(path), &pantometry_gpu::OnTheGpu)
        .expect("the scene builds")
        .run()
        .expect("the scene runs");
    let last = frames.last().unwrap();
    let w = pantometry::view::vtk(last, "end");
    assert!(
        !w.notes.iter().any(|n| n.contains("is another field of")),
        "{name}: a field of the structure is a dataset of its own: {:?}",
        w.notes
    );
    let files: Vec<&str> = w.datasets.iter().map(|d| d.file.as_str()).collect();
    let hits: Vec<_> = w
        .datasets
        .iter()
        .filter(|d| d.file.ends_with(&format!("-{name}.vti")))
        .collect();
    assert_eq!(hits.len(), 1, "{name}: {files:?}");
    assert!(
        !files.iter().any(|f| f.contains(&format!("{name}_-_"))),
        "{name}: a field of the structure has a file of its own: {files:?}"
    );
    let doc = &hits[0].document;
    assert!(
        doc.contains(&format!(
            "<PointData Scalars=\"{name} [m]\" Vectors=\"{name} - displacement [m]\">"
        )),
        "{name}: the point data does not name the vector"
    );
    let cell_data = &doc[doc
        .find("<CellData")
        .unwrap_or_else(|| panic!("{name}: no cell data"))..];
    for cell in cells {
        assert!(
            cell_data.contains(&format!("Name=\"{name} - {cell}\"")),
            "{name}: no {cell} in the structure's cell data"
        );
    }

    // The vector, decoded, against the structure's |u| at the same nodes.
    let vector = float_array(doc, &format!("{name} - displacement [m]"));
    let host = last
        .panels
        .iter()
        .find(|p| p.name == name && p.of.is_none())
        .expect("the structure's panel");
    let pantometry::scene::PanelData::Field { values: u, .. } = &host.data else {
        panic!("the structure is a field")
    };
    assert_eq!(vector.len(), 3 * u.len());
    let peak = u.iter().fold(0.0f64, |m, v| m.max(*v));
    assert!(peak > 0.0, "{name} did not move, so this cannot tell");
    let mut worst = 0.0f64;
    for (k, u) in u.iter().enumerate() {
        let c = &vector[3 * k..3 * k + 3];
        let length = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        worst = worst.max((length - u).abs() / peak);
    }
    // Rounding: the components and |u| are interpolated at the same sample from the same nodal
    // values, so they differ by the last bits of a few products on numbers of order `peak`.
    // Measured 2026-12-13: 2.3e-16 of the peak on scene 25, 8.1e-17 on the strip — about an ulp,
    // where a vector on the wrong nodes would be off by the field's change across a cell.
    assert!(
        worst < 1e-14,
        "{name}: |vector| strays from |u| by {worst:e} of the peak"
    );
}

/// The `Float64` array named `name` in a VTK document, decoded from its base64 after the
/// eight-byte length.
fn float_array(doc: &str, name: &str) -> Vec<f64> {
    let at = doc
        .find(&format!("Name=\"{name}\""))
        .unwrap_or_else(|| panic!("no {name}"));
    let body = &doc[at..];
    let body = &body[body.find('>').unwrap() + 1..body.find("</DataArray>").unwrap()];
    let bytes = un_base64(&body[12..]);
    assert_eq!(
        un_base64(&body[..12]),
        (bytes.len() as u64).to_le_bytes(),
        "{name}: the header"
    );
    bytes
        .chunks(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn un_base64(s: &str) -> Vec<u8> {
    let digit = |c: u8| -> u32 {
        match c {
            b'A'..=b'Z' => (c - b'A') as u32,
            b'a'..=b'z' => (c - b'a') as u32 + 26,
            b'0'..=b'9' => (c - b'0') as u32 + 52,
            b'+' => 62,
            b'/' => 63,
            _ => panic!("{c:?} is not base64"),
        }
    };
    let mut out = Vec::new();
    for q in s.as_bytes().chunks(4) {
        let pad = q.iter().filter(|&&c| c == b'=').count();
        let mut n = 0u32;
        for &c in &q[..4 - pad] {
            n = (n << 6) | digit(c);
        }
        n <<= 6 * pad as u32;
        let b = [(n >> 16) as u8, (n >> 8) as u8, n as u8];
        out.extend_from_slice(&b[..3 - pad]);
    }
    out
}

/// A run with nothing ParaView could draw is refused and writes nothing, rather than leaving an
/// index of empty multiblocks that opens as a blank window.
#[test]
fn a_run_with_no_shape_is_refused_and_writes_nothing() {
    let name = "11-motor-thermal-network.json";
    for file in ["none.pvd", "none.vtm"] {
        let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join("paraview")
            .join(format!("{name}-{file}").replace('.', "_"));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_pantometry"))
            .args([
                "run",
                &scene_path(name).to_string_lossy(),
                &dir.join(file).to_string_lossy(),
            ])
            .output()
            .expect("the binary runs");
        assert_eq!(out.status.code(), Some(1), "{file}");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("ParaView would open nothing"), "{file}: {err}");
        assert!(on_disk(&dir).is_empty(), "{file}: {:?}", on_disk(&dir));
    }
}
