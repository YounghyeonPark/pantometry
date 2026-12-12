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
