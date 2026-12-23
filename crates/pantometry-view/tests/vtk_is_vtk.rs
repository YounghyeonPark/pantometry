//! **A VTK file has to put every value where the solver took it**, and the format gives no way
//! to see that it did not.
//!
//! An image a half cell out, two axes swapped or a rotation transposed all open in ParaView and
//! all look like a part. So the field here is one whose value says where it is: `g = 3 + 2X − 5Y
//! + 7Z` of the **world** position, sampled where [`Lattice::along`] puts the samples and posed by
//! [`Placed::apply`]. The test then reads the file the way VTK reads it — point `(i, j, k)` at
//! `Origin + Direction · (i·sx, j·sy, k·sz)`, a cell at the middle of its points — and evaluates
//! `g` there. A value at the wrong place is a value that disagrees with the closed form.
//!
//! The parser and the base64 decoder below are this file's own, not the writer's. What VTK itself
//! makes of these files was checked once, outside: see
//! [`writes_the_probe_an_outside_reader_checked`].

use pantometry_scene::{Frame, Lattice, Panel, PanelData, Placed};
use pantometry_view::{vtk, vtk_series};

/// The field whose value is its own position.
fn g(p: [f64; 3]) -> f64 {
    3.0 + 2.0 * p[0] - 5.0 * p[1] + 7.0 * p[2]
}

/// What `g` can be off by from rounding alone, at `p`: the pose is applied once by the test, as a
/// quaternion on the sample, and once by the reader, as `Origin` plus a matrix on an index, and
/// the two orders of a dozen operations on numbers of order one round differently. Sixty-four
/// ulps of the sum of the magnitudes `g` adds up; the worst measured is in
/// [`a_centred_field_is_its_cells_and_a_nodal_one_its_points`].
fn slack(p: [f64; 3]) -> f64 {
    64.0 * f64::EPSILON * (3.0 + 2.0 * p[0].abs() + 5.0 * p[1].abs() + 7.0 * p[2].abs())
}

/// A turn of `degrees` about `axis`, then a move to `at`.
fn turned(axis: [f64; 3], degrees: f64, at: [f64; 3]) -> Placed {
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let h = degrees.to_radians() / 2.0;
    Placed {
        at_m: at,
        turn: [
            axis[0] / n * h.sin(),
            axis[1] / n * h.sin(),
            axis[2] / n * h.sin(),
            h.cos(),
        ],
    }
}

/// Three placements: none; 60° about z, whose quaternion has no two components equal; and 37°
/// about a skew axis, which turns every axis into every other.
fn places() -> [Placed; 3] {
    [
        Placed::HERE,
        turned([0.0, 0.0, 1.0], 60.0, [0.5, 0.1, -0.2]),
        turned([1.0, 2.0, 3.0], 37.0, [-0.3, 0.2, 0.4]),
    ]
}

/// `g` sampled where a field of this lattice keeps its samples, x fastest.
fn sampled(lattice: Lattice, n: [usize; 3], box_m: [f64; 6], place: Placed) -> Vec<f64> {
    sampled_by(g, lattice, n, box_m, place)
}

/// Any function of the world position, sampled as [`sampled`] samples `g`.
fn sampled_by(
    g: impl Fn([f64; 3]) -> f64,
    lattice: Lattice,
    n: [usize; 3],
    box_m: [f64; 6],
    place: Placed,
) -> Vec<f64> {
    let mut out = Vec::new();
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                let f = [
                    lattice.along(i, n[0]),
                    lattice.along(j, n[1]),
                    lattice.along(k, n[2]),
                ];
                let local = [
                    box_m[0] + f[0] * (box_m[3] - box_m[0]),
                    box_m[1] + f[1] * (box_m[4] - box_m[1]),
                    box_m[2] + f[2] * (box_m[5] - box_m[2]),
                ];
                out.push(g(place.apply(local)));
            }
        }
    }
    out
}

fn field(
    name: &str,
    lattice: Lattice,
    n: [usize; 3],
    box_m: [f64; 6],
    place: Placed,
    values: Vec<f64>,
) -> Panel {
    Panel {
        name: name.into(),
        unit: "K",
        place,
        of: None,
        data: PanelData::Field {
            nx: n[0],
            ny: n[1],
            nz: n[2],
            extent_m: box_m,
            lattice,
            values,
        },
    }
}

fn frame(panels: Vec<Panel>) -> Frame {
    Frame {
        time_s: 0.25,
        panels,
        readings: Vec::new(),
    }
}

/// The one document a single-panel frame writes.
fn only(f: &Frame) -> String {
    let w = vtk(f, "run");
    assert_eq!(w.datasets.len(), 1, "skipped: {:?}", w.skipped);
    w.datasets[0].document.clone()
}

// ---- a reader of this file's own --------------------------------------------------------------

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
    let s = s.as_bytes();
    assert_eq!(s.len() % 4, 0, "base64 comes in fours");
    let mut out = Vec::new();
    for q in s.chunks(4) {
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

/// An attribute of an opening tag.
fn value(tag: &str, key: &str) -> Option<String> {
    let k = format!(" {key}=\"");
    let a = tag.find(&k)? + k.len();
    let b = tag[a..].find('"')?;
    Some(tag[a..a + b].to_string())
}

/// The opening tag of the first `<name ...>` in a document.
fn opening<'a>(doc: &'a str, name: &str) -> &'a str {
    let a = doc
        .find(&format!("<{name} "))
        .unwrap_or_else(|| panic!("no <{name}>"));
    let b = doc[a..].find('>').expect("an unclosed tag") + a;
    &doc[a..=b]
}

fn numbers(s: &str) -> Vec<f64> {
    s.split_whitespace()
        .map(|t| t.parse().expect("a number"))
        .collect()
}

struct Array {
    kind: String,
    name: String,
    components: usize,
    bytes: Vec<u8>,
}

impl Array {
    fn f64s(&self) -> Vec<f64> {
        assert_eq!(self.kind, "Float64", "{}", self.name);
        self.bytes
            .chunks(8)
            .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
            .collect()
    }
    fn i64s(&self) -> Vec<i64> {
        assert_eq!(self.kind, "Int64", "{}", self.name);
        self.bytes
            .chunks(8)
            .map(|c| i64::from_le_bytes(c.try_into().unwrap()))
            .collect()
    }
}

/// Every `DataArray` in a document, its eight-byte length header checked against what follows
/// it. The header is decoded **on its own** — twelve characters, eight bytes — and the data after
/// it, as VTK reads them.
fn arrays(doc: &str) -> Vec<Array> {
    let mut out = Vec::new();
    let mut rest = doc;
    while let Some(at) = rest.find("<DataArray ") {
        let tail = &rest[at..];
        let open_end = tail.find('>').unwrap();
        let open = &tail[..open_end];
        let close = tail.find("</DataArray>").unwrap();
        let body = tail[open_end + 1..close].trim();
        assert_eq!(value(open, "format").as_deref(), Some("binary"), "{open}");
        let header = un_base64(&body[..12]);
        let len = u64::from_le_bytes(header.try_into().unwrap()) as usize;
        let bytes = un_base64(&body[12..]);
        assert_eq!(bytes.len(), len, "{open}: the header says {len} bytes");
        let kind = value(open, "type").unwrap();
        let components = value(open, "NumberOfComponents").map_or(1, |c| c.parse().unwrap());
        // VTK reads a field data array without this as empty -- measured, with its own reader;
        // see `vtk::array`. Checked on every array, so a field data one cannot lose it alone.
        let tuples: usize = value(open, "NumberOfTuples")
            .unwrap_or_else(|| panic!("{open}: no NumberOfTuples"))
            .parse()
            .unwrap();
        let size = if kind == "UInt8" { 1 } else { 8 };
        assert_eq!(
            tuples * components * size,
            len,
            "{open}: tuples against bytes"
        );
        out.push(Array {
            kind,
            name: value(open, "Name").unwrap(),
            components,
            bytes,
        });
        rest = &tail[close..];
    }
    out
}

fn named<'a>(all: &'a [Array], name: &str) -> &'a Array {
    all.iter()
        .find(|a| a.name == name)
        .unwrap_or_else(|| panic!("no array {name:?}"))
}

/// Where VTK puts each value of an image, x fastest: a point at `Origin + D · (i·s)`, a cell at
/// the middle of its points — and along an axis with one point, at that point.
fn image_places(doc: &str) -> Vec<[f64; 3]> {
    places_as(doc, doc.contains("<CellData"))
}

/// [`image_places`] for one attribute of an image that has both: its points, or its cells.
fn places_as(doc: &str, cells: bool) -> Vec<[f64; 3]> {
    let im = opening(doc, "ImageData");
    let whole = numbers(&value(im, "WholeExtent").unwrap());
    let origin = numbers(&value(im, "Origin").unwrap());
    let s = numbers(&value(im, "Spacing").unwrap());
    let d = numbers(&value(im, "Direction").unwrap());
    let mut count = [0usize; 3];
    let mut half = [0.0; 3];
    for a in 0..3 {
        assert_eq!(whole[2 * a], 0.0);
        let points = whole[2 * a + 1] as usize + 1;
        (count[a], half[a]) = match (cells, points) {
            (true, 1) => (1, 0.0),
            (true, p) => (p - 1, 0.5),
            (false, p) => (p, 0.0),
        };
    }
    let mut out = Vec::new();
    for k in 0..count[2] {
        for j in 0..count[1] {
            for i in 0..count[0] {
                let l = [
                    (i as f64 + half[0]) * s[0],
                    (j as f64 + half[1]) * s[1],
                    (k as f64 + half[2]) * s[2],
                ];
                out.push([
                    origin[0] + d[0] * l[0] + d[1] * l[1] + d[2] * l[2],
                    origin[1] + d[3] * l[0] + d[4] * l[1] + d[5] * l[2],
                    origin[2] + d[6] * l[0] + d[7] * l[1] + d[8] * l[2],
                ]);
            }
        }
    }
    out
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

// ---- the tests --------------------------------------------------------------------------------

/// Every lattice, every way an axis can have one sample, and three placements.
///
/// The thick box is `[10, 20, 30]` to `[50, 80, 70]` mm, so no two axes have the same length and
/// no corner is at the origin: a swapped axis or a dropped `Origin` changes the place of every
/// value. The cases with one sample along an axis are the ones `Lattice::along` puts at the
/// middle, which a reader of the file only gets right if the writer moved the origin there.
#[test]
fn a_centred_field_is_its_cells_and_a_nodal_one_its_points() {
    let thick = [0.01, 0.02, 0.03, 0.05, 0.08, 0.07];
    let flat = [0.01, 0.02, 0.03, 0.05, 0.08, 0.03];
    let shapes: [([usize; 3], [f64; 6]); 5] = [
        ([4, 3, 2], thick),
        ([5, 1, 1], thick),
        ([3, 4, 1], flat),
        ([3, 4, 1], thick),
        ([1, 1, 1], thick),
    ];
    let mut worst = 0.0f64;
    let mut seen = 0;
    for lattice in [Lattice::Nodal, Lattice::Centred] {
        for (n, box_m) in shapes {
            for place in places() {
                let values = sampled(lattice, n, box_m, place);
                let doc = only(&frame(vec![field(
                    "part",
                    lattice,
                    n,
                    box_m,
                    place,
                    values.clone(),
                )]));
                let case = format!("{lattice:?} {n:?} {box_m:?} {place:?}");
                let tag = match lattice {
                    Lattice::Nodal => "PointData",
                    Lattice::Centred => "CellData",
                };
                assert!(doc.contains(&format!("<{tag} ")), "{case}: not {tag}");
                let all = arrays(&doc);
                let written = named(&all, "part [K]").f64s();
                assert_eq!(bits(&written), bits(&values), "{case}: the values changed");
                let at = image_places(&doc);
                assert_eq!(
                    at.len(),
                    values.len(),
                    "{case}: the image holds another count"
                );
                for (p, v) in at.iter().zip(&values) {
                    let off = (g(*p) - v).abs();
                    assert!(
                        off <= slack(*p),
                        "{case}: a value of {v} read at {p:?}, where g is {}",
                        g(*p)
                    );
                    worst = worst.max(off / slack(*p));
                    seen += 1;
                }
            }
        }
    }
    assert_eq!(seen, 2 * 3 * (24 + 5 + 12 + 12 + 1));
    // Measured 2026-12-12: the worst value used 0.0112 of its slack, under one ulp of the sum —
    // rounding, and nothing a half cell or a transposed turn could hide inside.
    assert!(worst < 0.1, "the worst value used {worst} of the slack");
}

/// A cell no solid occupies is `NaN` in the field, and the file has to hide it rather than draw
/// it — and has to keep the bits, because the bits are the record.
#[test]
fn absence_is_hidden_not_coloured() {
    let thick = [0.0, 0.0, 0.0, 0.03, 0.02, 0.01];
    for (lattice, hidden) in [(Lattice::Centred, 32u8), (Lattice::Nodal, 2u8)] {
        let mut values: Vec<f64> = (0..12).map(|i| 300.0 + i as f64).collect();
        values[1] = f64::NAN;
        values[7] = f64::INFINITY;
        let doc = only(&frame(vec![field(
            "part",
            lattice,
            [3, 2, 2],
            thick,
            Placed::HERE,
            values.clone(),
        )]));
        let all = arrays(&doc);
        assert_eq!(bits(&named(&all, "part [K]").f64s()), bits(&values));
        let ghost = named(&all, "vtkGhostType");
        assert_eq!(ghost.kind, "UInt8");
        let want: Vec<u8> = values
            .iter()
            .map(|v| if v.is_finite() { 0 } else { hidden })
            .collect();
        assert_eq!(ghost.bytes, want, "{lattice:?}");

        // A solid field gains no array at all.
        let solid: Vec<f64> = (0..12).map(|i| 300.0 + i as f64).collect();
        let doc = only(&frame(vec![field(
            "part",
            lattice,
            [3, 2, 2],
            thick,
            Placed::HERE,
            solid,
        )]));
        assert!(!doc.contains("vtkGhostType"), "{lattice:?}");
    }
}

/// The values that a text format loses: a negative zero, the smallest subnormal, the largest
/// double, both infinities and a NaN with a payload.
#[test]
fn every_bit_of_a_value_arrives() {
    let values = vec![
        -0.0,
        f64::from_bits(1),
        f64::MAX,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::from_bits(0x7ff8_0000_dead_beef),
    ];
    let doc = only(&frame(vec![field(
        "part",
        Lattice::Nodal,
        [6, 1, 1],
        [0.0, 0.0, 0.0, 0.05, 0.0, 0.0],
        Placed::HERE,
        values.clone(),
    )]));
    assert_eq!(
        bits(&named(&arrays(&doc), "part [K]").f64s()),
        bits(&values)
    );
}

/// Bodies, paths and a surface: posed into the world, because poly data has no transform, and
/// each cell joining exactly what the panel joined.
#[test]
fn poly_data_is_posed_and_joins_what_the_panel_joined() {
    let place = places()[2];
    let local = vec![
        [0.0, 0.0, 0.0],
        [0.01, 0.0, 0.0],
        [0.01, 0.02, 0.0],
        [0.0, 0.02, 0.03],
        [0.005, 0.01, 0.015],
    ];
    let world: Vec<f64> = local.iter().flat_map(|p| place.apply(*p)).collect();
    let values = vec![1.0, 2.0, 3.0, 4.0, 5.0];
    let bounds = [0.0, 0.0, 0.0, 0.01, 0.02, 0.03];

    // Bodies: a vertex each, a line per bond, and the value and the size on the points.
    let radii = vec![0.001, 0.002, 0.003, 0.004, 0.005];
    let bodies = Panel {
        name: "atoms".into(),
        unit: "e",
        place,
        of: None,
        data: PanelData::Points {
            positions: local.clone(),
            values: values.clone(),
            bounds,
            boxed: false,
            labels: vec![],
            bonds: vec![[0, 1], [1, 2], [3, 4]],
            radii: radii.clone(),
        },
    };
    let doc = only(&frame(vec![bodies]));
    let all = arrays(&doc);
    let piece = opening(&doc, "Piece");
    assert_eq!(value(piece, "NumberOfPoints").as_deref(), Some("5"));
    assert_eq!(value(piece, "NumberOfVerts").as_deref(), Some("5"));
    assert_eq!(value(piece, "NumberOfLines").as_deref(), Some("3"));
    assert_eq!(value(piece, "NumberOfPolys").as_deref(), Some("0"));
    let points = named(&all, "Points");
    assert_eq!(points.components, 3);
    assert_eq!(
        bits(&points.f64s()),
        bits(&world),
        "the bodies are not where the pose put them"
    );
    assert_eq!(bits(&named(&all, "atoms [e]").f64s()), bits(&values));
    assert_eq!(bits(&named(&all, "radius [m]").f64s()), bits(&radii));
    assert!(doc.contains("<PointData "));
    let cells: Vec<&Array> = all
        .iter()
        .filter(|a| a.name == "connectivity" || a.name == "offsets")
        .collect();
    assert_eq!(cells.len(), 4, "verts and lines, two arrays each");
    assert_eq!(cells[0].i64s(), vec![0, 1, 2, 3, 4], "verts");
    assert_eq!(
        cells[1].i64s(),
        vec![1, 2, 3, 4, 5],
        "verts end where each begins the next"
    );
    assert_eq!(cells[2].i64s(), vec![0, 1, 1, 2, 3, 4], "the bonds");
    assert_eq!(
        cells[3].i64s(),
        vec![2, 4, 6],
        "each bond ends two further on"
    );

    // Paths: a polyline each, the value on the cell.
    let paths = Panel {
        name: "rays".into(),
        unit: "nm",
        place,
        of: None,
        data: PanelData::Paths {
            vertices: local.clone(),
            starts: vec![0, 3],
            values: vec![450.0, 650.0],
            bounds,
        },
    };
    let doc = only(&frame(vec![paths]));
    let all = arrays(&doc);
    let piece = opening(&doc, "Piece");
    assert_eq!(value(piece, "NumberOfLines").as_deref(), Some("2"));
    assert_eq!(value(piece, "NumberOfVerts").as_deref(), Some("0"));
    assert!(doc.contains("<CellData "), "a path's value is the path's");
    assert_eq!(named(&all, "rays [nm]").f64s(), vec![450.0, 650.0]);
    assert_eq!(bits(&named(&all, "Points").f64s()), bits(&world));
    assert_eq!(named(&all, "connectivity").i64s(), vec![0, 1, 2, 3, 4]);
    assert_eq!(
        named(&all, "offsets").i64s(),
        vec![3, 5],
        "three points, then two"
    );

    // A surface: its triangles, the value on the vertices.
    let surface = Panel {
        name: "lens".into(),
        unit: "",
        place,
        of: None,
        data: PanelData::Surface {
            positions: local.clone(),
            triangles: vec![[0, 1, 2], [2, 3, 4]],
            values: values.clone(),
            bounds,
        },
    };
    let doc = only(&frame(vec![surface]));
    let all = arrays(&doc);
    assert_eq!(
        value(opening(&doc, "Piece"), "NumberOfPolys").as_deref(),
        Some("2")
    );
    assert_eq!(
        bits(&named(&all, "lens").f64s()),
        bits(&values),
        "no unit, no brackets"
    );
    assert_eq!(named(&all, "connectivity").i64s(), vec![0, 1, 2, 2, 3, 4]);
    assert_eq!(named(&all, "offsets").i64s(), vec![3, 6]);
}

/// The index names one file per panel, two names that a file system would merge stay two
/// files, a name with markup in it stays well formed, and each dataset carries the frame's time
/// and its own domain's readings.
#[test]
fn the_index_names_each_file_once_and_each_file_its_readings() {
    let n = [2, 2, 2];
    let box_m = [0.0, 0.0, 0.0, 0.01, 0.01, 0.01];
    let a = field(
        "a b",
        Lattice::Centred,
        n,
        box_m,
        Placed::HERE,
        vec![1.0; 8],
    );
    let b = field(
        "a/b",
        Lattice::Centred,
        n,
        box_m,
        Placed::HERE,
        vec![2.0; 8],
    );
    let c = field(
        "<\"x\" & 'y'>",
        Lattice::Nodal,
        n,
        box_m,
        Placed::HERE,
        vec![3.0; 8],
    );
    let mut f = frame(vec![a, b, c]);
    f.readings = vec![
        pantometry_core::Reading::new("a b", "peak", 1.5, "C"),
        pantometry_core::Reading::new("a b", "cells", 8.0, ""),
        pantometry_core::Reading::new("a/b", "peak", 2.5, "C"),
        pantometry_core::Reading::new("heater", "power", 40.0, "W"),
    ];
    let w = vtk(&f, "out");
    let files: Vec<&str> = w.datasets.iter().map(|d| d.file.as_str()).collect();
    assert_eq!(
        files,
        vec!["out/01-a_b.vti", "out/02-a_b.vti", "out/03-__x_____y__.vti"]
    );
    for (i, file) in files.iter().enumerate() {
        assert_eq!(
            w.index.matches(&format!("file=\"{file}\"")).count(),
            1,
            "{file} in\n{}",
            w.index
        );
        assert!(w.index.contains(&format!("index=\"{i}\"")));
    }
    assert!(w
        .index
        .contains("name=\"&lt;&quot;x&quot; &amp; &apos;y&apos;&gt;\""));
    assert!(w.datasets[2]
        .document
        .contains("Name=\"&lt;&quot;x&quot; &amp; &apos;y&apos;&gt; [K]\""));

    let first = arrays(&w.datasets[0].document);
    assert_eq!(named(&first, "TimeValue").f64s(), vec![0.25]);
    assert_eq!(named(&first, "peak [C]").f64s(), vec![1.5]);
    assert_eq!(
        named(&first, "cells").f64s(),
        vec![8.0],
        "no unit, no brackets"
    );
    let second = arrays(&w.datasets[1].document);
    assert_eq!(
        named(&second, "peak [C]").f64s(),
        vec![2.5],
        "its own peak, not the first's"
    );
    assert!(!second.iter().any(|a| a.name == "cells"));
    assert_eq!(
        w.notes
            .iter()
            .filter(|n| n.contains("1 reading(s) belong to domains with no field"))
            .count(),
        1,
        "{:?}",
        w.notes
    );
}

/// A field that cannot be an image is left out **and said**, never written as something else.
#[test]
fn a_field_that_cannot_be_an_image_is_left_out_and_said() {
    let box_m = [0.0, 0.0, 0.0, 0.01, 0.01, 0.01];
    let short = field(
        "short",
        Lattice::Nodal,
        [2, 2, 2],
        box_m,
        Placed::HERE,
        vec![1.0; 7],
    );
    let squashed = field(
        "squashed",
        Lattice::Centred,
        [2, 2, 2],
        [0.0, 0.0, 0.0, 0.01, 0.0, 0.01],
        Placed::HERE,
        vec![1.0; 8],
    );
    let nowhere = field(
        "nowhere",
        Lattice::Nodal,
        [2, 2, 2],
        [0.0, 0.0, f64::NAN, 0.01, 0.01, 0.01],
        Placed::HERE,
        vec![1.0; 8],
    );
    let w = vtk(&frame(vec![short, squashed, nowhere]), "out");
    assert!(w.datasets.is_empty());
    assert_eq!(w.skipped.len(), 3, "{:?}", w.skipped);
    // Each with the reason that is its own. A box with a NaN in it would be refused by the spacing
    // check too, since its width is NaN; the guard ahead of it is there to say *why*, so the why
    // is what is held.
    for (name, why) in [
        ("short", "holding 7 values"),
        ("squashed", "samples across a box 0 m wide"),
        ("nowhere", "is not finite"),
    ] {
        assert!(
            w.skipped
                .iter()
                .any(|s| s.starts_with(name) && s.contains(why)),
            "{name}: {:?}",
            w.skipped
        );
    }
    assert!(!w.index.contains("<DataSet"));
}

/// A linear function of the world position, `c0 + c1·x + c2·y + c3·z`, and what rounding alone can
/// put on it at `p` — [`slack`]'s reasoning, for these coefficients.
fn linear(c: [f64; 4]) -> (impl Fn([f64; 3]) -> f64, impl Fn([f64; 3]) -> f64) {
    (
        move |p: [f64; 3]| c[0] + c[1] * p[0] + c[2] * p[1] + c[3] * p[2],
        move |p: [f64; 3]| {
            64.0 * f64::EPSILON
                * (c[0].abs() + (c[1] * p[0]).abs() + (c[2] * p[1]).abs() + (c[3] * p[2]).abs())
        },
    )
}

/// **Another field of a panel, on its image, is an array of that panel's dataset**, at the places
/// its own lattice puts it; three named `x`, `y` and `z` are also one vector, interleaved, which
/// is what ParaView warps a part by; and a field of the panel on any other image is a file of its
/// own, said.
///
/// Each field is a different linear function of the world position, so an array written on the
/// wrong attribute, a component in the wrong slot of the vector or a rider on another panel's
/// points disagrees with its closed form. The stress is centred on `[3, 2, 1]` cells of the same
/// box, which is the nodal `[4, 3, 2]` image's cells exactly — a structure's elements and its
/// nodes.
#[test]
fn another_field_on_its_image_is_an_array_and_three_are_a_vector() {
    let thick = [0.01, 0.02, 0.03, 0.05, 0.08, 0.07];
    let place = places()[2];
    let nodes = [4, 3, 2];
    let cells = [3, 2, 1];
    let forms = [
        [0.5, 1.0, -2.0, 0.25],
        [-0.1, 0.3, 4.0, -1.0],
        [2.0, -3.0, 0.5, 6.0],
    ];
    let rider = |name: &str, unit: &'static str, lattice: Lattice, n, c: [f64; 4]| {
        let (f, _) = linear(c);
        let mut p = field(
            name,
            lattice,
            n,
            thick,
            place,
            sampled_by(f, lattice, n, thick, place),
        );
        p.unit = unit;
        p.of = Some("part".into());
        p
    };
    let mut ux = rider("part - u x", "m", Lattice::Nodal, nodes, forms[0]);
    let uy = rider("part - u y", "m", Lattice::Nodal, nodes, forms[1]);
    let uz = rider("part - u z", "m", Lattice::Nodal, nodes, forms[2]);
    let mut stress = rider("part - stress", "Pa", Lattice::Centred, cells, forms[1]);
    // Two of a vector are not one.
    let wx = rider("part - w x", "m", Lattice::Nodal, nodes, forms[0]);
    let wy = rider("part - w y", "m", Lattice::Nodal, nodes, forms[1]);
    // Three in two units are not one either.
    let qx = rider("part - q x", "m", Lattice::Nodal, nodes, forms[0]);
    let qy = rider("part - q y", "m", Lattice::Nodal, nodes, forms[1]);
    let qz = rider("part - q z", "Pa", Lattice::Nodal, nodes, forms[2]);
    // A field of a field has no dataset to ride on, since its panel's values are an array of
    // another; it is written on its own rather than lost.
    let mut chain = rider("chain", "m", Lattice::Nodal, nodes, forms[2]);
    chain.of = Some("part - u x".into());
    // On a box a millimetre longer: the same panel, another image.
    let mut off = rider("part - elsewhere", "m", Lattice::Nodal, nodes, forms[0]);
    if let PanelData::Field { extent_m, .. } = &mut off.data {
        extent_m[3] += 0.001;
    }
    // One absent value in each attribute.
    if let PanelData::Field { values, .. } = &mut ux.data {
        values[5] = f64::NAN;
    }
    if let PanelData::Field { values, .. } = &mut stress.data {
        values[2] = f64::NAN;
    }
    let host = field(
        "part",
        Lattice::Nodal,
        nodes,
        thick,
        place,
        sampled(Lattice::Nodal, nodes, thick, place),
    );
    let w = vtk(
        &frame(vec![
            ux.clone(),
            host,
            uy.clone(),
            stress.clone(),
            uz.clone(),
            wx,
            off,
            wy,
            qx,
            qy,
            qz,
            chain,
        ]),
        "run",
    );
    let files: Vec<&str> = w.datasets.iter().map(|d| d.file.as_str()).collect();
    assert_eq!(
        files,
        vec![
            "run/02-part.vti",
            "run/07-part_-_elsewhere.vti",
            "run/12-chain.vti"
        ]
    );
    assert_eq!(
        w.notes,
        vec![
            "part - elsewhere is another field of part but not on the image part is written as, \
             so it is a dataset of its own",
            "chain is another field of part - u x but not on the image part - u x is written as, \
             so it is a dataset of its own"
        ]
    );
    let doc = &w.datasets[0].document;
    assert!(
        doc.contains("<PointData Scalars=\"part [K]\" Vectors=\"part - u [m]\">"),
        "the point data does not name the panel and the vector:\n{doc}"
    );
    assert!(
        doc.contains("<CellData Scalars=\"part - stress [Pa]\">"),
        "the cell data does not name the stress:\n{doc}"
    );
    assert!(
        doc.find("<PointData").unwrap() < doc.find("<CellData").unwrap(),
        "point data first"
    );
    let all = arrays(doc);
    let names: Vec<&str> = all.iter().map(|a| a.name.as_str()).collect();
    assert!(
        !names.iter().any(|n| n.starts_with("part - w [")),
        "two components made a vector"
    );
    assert!(
        !names.iter().any(|n| n.starts_with("part - q [")),
        "three components in two units made a vector"
    );
    assert_eq!(
        all.iter().filter(|a| a.components == 3).count(),
        1,
        "{names:?}"
    );

    // Every scalar at the place its lattice puts it.
    let points = places_as(doc, false);
    let centres = places_as(doc, true);
    assert_eq!((points.len(), centres.len()), (24, 6));
    let mut checked = 0;
    for (name, at, c) in [
        ("part - u x [m]", &points, forms[0]),
        ("part - u y [m]", &points, forms[1]),
        ("part - u z [m]", &points, forms[2]),
        ("part - w y [m]", &points, forms[1]),
        ("part - stress [Pa]", &centres, forms[1]),
    ] {
        let (f, slack) = linear(c);
        let v = named(&all, name).f64s();
        assert_eq!(v.len(), at.len(), "{name}");
        for (k, (p, v)) in at.iter().zip(&v).enumerate() {
            if !v.is_finite() {
                continue;
            }
            assert!((f(*p) - v).abs() <= slack(*p), "{name}[{k}] at {p:?}");
            checked += 1;
        }
    }
    assert_eq!(checked, 24 * 3 - 1 + 24 + 6 - 1);

    // The vector is its components, interleaved, to the bit -- the absent one included.
    let vector = named(&all, "part - u [m]");
    assert_eq!(vector.components, 3);
    let of = |p: &Panel| match &p.data {
        PanelData::Field { values, .. } => values.clone(),
        _ => unreachable!(),
    };
    let want: Vec<f64> = (0..24)
        .flat_map(|k| [of(&ux)[k], of(&uy)[k], of(&uz)[k]])
        .collect();
    assert_eq!(bits(&vector.f64s()), bits(&want));

    // Each attribute hides its own absent value, and only that one.
    let ghosts: Vec<&Array> = all.iter().filter(|a| a.name == "vtkGhostType").collect();
    assert_eq!(
        ghosts.len(),
        2,
        "a ghost array per attribute with an absence"
    );
    let mut hidden_point = vec![0u8; 24];
    hidden_point[5] = 2;
    let mut hidden_cell = vec![0u8; 6];
    hidden_cell[2] = 32;
    assert_eq!(ghosts[0].bytes, hidden_point, "point data's ghost");
    assert_eq!(ghosts[1].bytes, hidden_cell, "cell data's ghost");
}

/// Every `<DataSet .../>` of a `.pvd` collection, as `(timestep, file)` in the order written.
fn entries(collection: &str) -> Vec<(f64, String)> {
    let mut out = Vec::new();
    let mut rest = collection;
    while let Some(at) = rest.find("<DataSet ") {
        let tail = &rest[at..];
        let end = tail.find("/>").expect("an unclosed DataSet") + 2;
        let tag = &tail[..end];
        assert_eq!(value(tag, "part").as_deref(), Some("0"), "{tag}");
        out.push((
            value(tag, "timestep")
                .expect("a timestep")
                .parse()
                .expect("a number"),
            value(tag, "file").expect("a file"),
        ));
        rest = &tail[end..];
    }
    out
}

/// A run of three frames whose times have no short binary form, each carrying a field that
/// writes and one that cannot.
fn three_frames() -> Vec<Frame> {
    let box_m = [0.0, 0.0, 0.0, 0.01, 0.01, 0.01];
    [0.0, 0.1, 1.0 / 3.0]
        .iter()
        .enumerate()
        .map(|(k, &t)| {
            let mut f = frame(vec![
                field(
                    "plate",
                    Lattice::Centred,
                    [2, 2, 2],
                    box_m,
                    Placed::HERE,
                    vec![300.0 + k as f64; 8],
                ),
                field(
                    "short",
                    Lattice::Nodal,
                    [2, 2, 2],
                    box_m,
                    Placed::HERE,
                    vec![1.0; 7],
                ),
            ]);
            f.time_s = t;
            f
        })
        .collect()
}

/// **A series is its frames**: each entry at its frame's time to the bit, naming a `.vtm` that is
/// what [`vtk`] writes for that frame alone, and every file that `.vtm` names present at the path
/// it resolves to from the `.vtm`'s own directory — which is where ParaView looks.
#[test]
fn a_series_is_its_frames_each_at_its_time() {
    let frames = three_frames();
    let s = vtk_series(&frames, "run");
    let listed = entries(&s.collection);
    assert_eq!(listed.len(), 3, "{}", s.collection);
    assert!(s.collection.contains("<VTKFile type=\"Collection\""));
    let file = |path: &str| -> &str {
        let hits: Vec<_> = s.files.iter().filter(|d| d.file == path).collect();
        assert_eq!(hits.len(), 1, "{path} is written {} times", hits.len());
        &hits[0].document
    };
    for (k, (f, (t, index))) in frames.iter().zip(&listed).enumerate() {
        assert_eq!(t.to_bits(), f.time_s.to_bits(), "frame {k}'s time");
        let name = format!("{k:04}");
        assert_eq!(*index, format!("run/{name}.vtm"));
        let alone = vtk(f, &name);
        assert_eq!(
            file(index),
            alone.index,
            "frame {k}'s index is not vtk's own"
        );
        // Every dataset the index names, resolved from `run/` as a reader resolves it.
        let named = blocks(&alone.index);
        assert_eq!(named.len(), alone.datasets.len());
        for (rel, d) in named.iter().zip(&alone.datasets) {
            assert_eq!(file(&format!("run/{rel}")), d.document, "{rel}");
            let all = arrays(&d.document);
            assert_eq!(
                bits(&named_array(&all, "TimeValue")),
                bits(&[f.time_s]),
                "the dataset's own time"
            );
        }
    }
    assert_eq!(
        s.files.len(),
        3 * 2,
        "an index and the one field that writes, per frame"
    );
    // The field that cannot be written fails in every frame and is said once.
    assert_eq!(s.skipped.len(), 1, "{:?}", s.skipped);
    assert!(s.skipped[0].contains("holding 7 values"), "{:?}", s.skipped);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
}

fn named_array(all: &[Array], name: &str) -> Vec<f64> {
    named(all, name).f64s()
}

/// The `file` of every `<DataSet .../>` a `.vtm` names, in order.
fn blocks(index: &str) -> Vec<String> {
    index
        .split("<DataSet ")
        .skip(1)
        .map(|t| value(&format!(" {}", &t[..t.find("/>").unwrap()]), "file").unwrap())
        .collect()
}

/// A time that stands still or goes back is written and said; a time that is not a number has no
/// place on a slider and is left out and said; an index wide enough for the run sorts in order.
#[test]
fn a_series_says_what_its_times_cannot() {
    let mut frames = three_frames();
    frames.truncate(1);
    for t in [0.5, 0.5, 0.25, f64::NAN, 0.75] {
        let mut f = frames[0].clone();
        f.time_s = t;
        frames.push(f);
    }
    let s = vtk_series(&frames, "run");
    let listed = entries(&s.collection);
    let times: Vec<f64> = listed.iter().map(|(t, _)| *t).collect();
    assert_eq!(times, vec![0.0, 0.5, 0.5, 0.25, 0.75]);
    assert!(
        !listed.iter().any(|(_, f)| f == "run/0004.vtm"),
        "{listed:?}"
    );
    assert!(
        s.skipped
            .iter()
            .any(|r| r.starts_with("frame 4:") && r.contains("NaN")),
        "{:?}",
        s.skipped
    );
    assert!(
        s.notes
            .iter()
            .any(|n| n.starts_with("2 frame(s) are no later")),
        "{:?}",
        s.notes
    );

    // Ten thousand and one frames need five digits, and then every index sorts as it runs.
    let empty = Frame {
        time_s: 0.0,
        panels: vec![],
        readings: vec![],
    };
    let many: Vec<Frame> = (0..10_001)
        .map(|k| Frame {
            time_s: k as f64,
            ..empty.clone()
        })
        .collect();
    let s = vtk_series(&many, "run");
    let files: Vec<&str> = s.files.iter().map(|d| d.file.as_str()).collect();
    assert_eq!(files.len(), 10_001);
    assert_eq!(files[0], "run/00000.vtm");
    assert_eq!(files[10_000], "run/10000.vtm");
    assert!(files.windows(2).all(|w| w[0] < w[1]), "not in sorted order");

    // No frames, no entries.
    let s = vtk_series(&[], "run");
    assert!(entries(&s.collection).is_empty() && s.files.is_empty());
}

/// **What VTK itself makes of these files**, which nothing in this workspace can say: write one
/// frame of every shape where an outside reader can open it.
///
/// Run with `--ignored`; it writes to cargo's per-target scratch directory and prints the path.
/// Checked 2026-12-12 with the `vtk` 9.7.2 wheel in a throwaway venv, through
/// `vtkXMLMultiBlockDataReader`: every value of every image equal to `g` at
/// `vtkImageData::GetPoint` or at the mean of its cell's corners, within 1.8e-15; the hidden
/// cell and point reported invisible by `IsCellVisible` and `IsPointVisible`; the poly data's
/// cells, their types (vertex, line, polyline, triangle) and their values as written; and
/// `TimeValue` 0.25 in each. That reader found the one defect these tests could not see — a
/// field data array with no `NumberOfTuples` reads as empty — and [`arrays`] has checked the
/// attribute on every array since.
///
/// It also writes `series.pvd`, checked the same day with the same wheel: VTK has no `.pvd`
/// reader of its own (that one is ParaView's), so the collection was parsed as XML and each
/// `.vtm` it names, resolved from the collection's directory, opened with
/// `vtkXMLMultiBlockDataReader` — every block's `TimeValue` equal to its entry's `timestep` to
/// the bit at `0`, `0.1` and `1/3`, and its eight cells the values written.
///
/// The `body` block — a panel with its displacement and a stress as fields of it — was checked
/// 2026-12-13 with the same wheel: one image, its point data `body [K]`, the three components and
/// `body - u [m]` of three components, its cell data the stress; `GetVectors()` that vector, equal
/// to its components to the bit; every array within 1.8e-15 of its own linear form at the point or
/// cell centre VTK reads; and `vtkWarpVector`, given no array, moving every point by exactly `u`
/// with the stress carried through to the bit.
#[test]
#[ignore = "writes files for an outside reader; see the doc comment"]
fn writes_the_probe_an_outside_reader_checked() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("vtk-probe");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("probe")).unwrap();
    let thick = [0.01, 0.02, 0.03, 0.05, 0.08, 0.07];
    let flat = [0.01, 0.02, 0.03, 0.05, 0.08, 0.03];
    let place = places()[2];
    let mut panels = vec![];
    for (name, lattice, n, box_m) in [
        ("centred", Lattice::Centred, [4, 3, 2], thick),
        ("nodal", Lattice::Nodal, [4, 3, 2], thick),
        ("centred flat", Lattice::Centred, [3, 4, 1], flat),
        ("centred one layer", Lattice::Centred, [3, 4, 1], thick),
        ("nodal line", Lattice::Nodal, [5, 1, 1], thick),
    ] {
        let mut values = sampled(lattice, n, box_m, place);
        if name == "centred" || name == "nodal" {
            values[5] = f64::NAN;
        }
        panels.push(field(name, lattice, n, box_m, place, values));
    }
    // A structure's shape: a nodal panel, its displacement as three fields of it and a centred
    // stress on its cells — one dataset, with the vector *Warp By Vector* takes.
    panels.push(field(
        "body",
        Lattice::Nodal,
        [4, 3, 2],
        thick,
        place,
        sampled(Lattice::Nodal, [4, 3, 2], thick, place),
    ));
    for (name, lattice, n, c) in [
        (
            "body - u x",
            Lattice::Nodal,
            [4, 3, 2],
            [0.5, 1.0, -2.0, 0.25],
        ),
        (
            "body - u y",
            Lattice::Nodal,
            [4, 3, 2],
            [-0.1, 0.3, 4.0, -1.0],
        ),
        (
            "body - u z",
            Lattice::Nodal,
            [4, 3, 2],
            [2.0, -3.0, 0.5, 6.0],
        ),
        (
            "body - stress",
            Lattice::Centred,
            [3, 2, 1],
            [1.0, 2.0, 3.0, 4.0],
        ),
    ] {
        let (f, _) = linear(c);
        let mut p = field(
            name,
            lattice,
            n,
            thick,
            place,
            sampled_by(f, lattice, n, thick, place),
        );
        p.of = Some("body".into());
        p.unit = "m";
        panels.push(p);
    }
    let local = vec![
        [0.0, 0.0, 0.0],
        [0.01, 0.0, 0.0],
        [0.01, 0.02, 0.0],
        [0.0, 0.02, 0.03],
        [0.005, 0.01, 0.015],
    ];
    let bounds = [0.0, 0.0, 0.0, 0.01, 0.02, 0.03];
    panels.push(Panel {
        name: "atoms".into(),
        unit: "e",
        place,
        of: None,
        data: PanelData::Points {
            positions: local.clone(),
            values: vec![1.0, 2.0, 3.0, 4.0, 5.0],
            bounds,
            boxed: false,
            labels: vec![],
            bonds: vec![[0, 1], [1, 2], [3, 4]],
            radii: vec![],
        },
    });
    panels.push(Panel {
        name: "rays".into(),
        unit: "nm",
        place,
        of: None,
        data: PanelData::Paths {
            vertices: local.clone(),
            starts: vec![0, 3],
            values: vec![450.0, 650.0],
            bounds,
        },
    });
    panels.push(Panel {
        name: "lens".into(),
        unit: "",
        place,
        of: None,
        data: PanelData::Surface {
            positions: local,
            triangles: vec![[0, 1, 2], [2, 3, 4]],
            values: vec![1.0, 2.0, 3.0, 4.0, 5.0],
            bounds,
        },
    });
    let w = vtk(&frame(panels), "probe");
    std::fs::write(dir.join("probe.vtm"), &w.index).unwrap();
    for d in &w.datasets {
        std::fs::write(dir.join(&d.file), &d.document).unwrap();
    }
    // And a run, as `.pvd`: the same writer per frame, so what is new is the collection and the
    // paths it and each index resolve to.
    let s = vtk_series(&three_frames(), "series");
    std::fs::write(dir.join("series.pvd"), &s.collection).unwrap();
    for d in &s.files {
        let path = dir.join(&d.file);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, &d.document).unwrap();
    }
    println!("{}", dir.display());
}
