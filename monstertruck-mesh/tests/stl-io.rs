use anyhow::anyhow;
use monstertruck_mesh::*;
use stl::{IntoStlIterator, StlFace, StlReader, StlType};
type Result<T> = std::result::Result<T, errors::Error>;

// A closed tetrahedron with independently authored outward normals.
// Translation and unequal sign coordinates exercise actual file data;
// the three axis-aligned faces and the diagonal face share vertices.
const A: [f32; 3] = [-0.25, 0.5, -1.];
const B: [f32; 3] = [1.75, 0.5, -1.];
const C: [f32; 3] = [-0.25, 2.5, -1.];
const D: [f32; 3] = [-0.25, 0.5, 1.];
const TETRAHEDRON: [StlFace; 4] = [
    StlFace {
        normal: [0., 0., -1.],
        vertices: [A, C, B],
    },
    StlFace {
        normal: [0., -1., 0.],
        vertices: [A, B, D],
    },
    StlFace {
        normal: [-1., 0., 0.],
        vertices: [A, D, C],
    },
    StlFace {
        normal: [0.577_350_26; 3],
        vertices: [B, C, D],
    },
];

const ASCII_TETRAHEDRON: &[u8] = b"solid tetrahedron
facet normal 0 0 -1
  outer loop
    vertex -0.25 0.5 -1
    vertex -0.25 2.5 -1
    vertex 1.75 0.5 -1
  endloop
endfacet
facet normal 0 -1 0
  outer loop
    vertex -0.25 0.5 -1
    vertex 1.75 0.5 -1
    vertex -0.25 0.5 1
  endloop
endfacet
facet normal -1 0 0
  outer loop
    vertex -0.25 0.5 -1
    vertex -0.25 0.5 1
    vertex -0.25 2.5 -1
  endloop
endfacet
facet normal 5.7735026e-1 0.57735026 0.57735026
  outer loop
    vertex 1.75 0.5 -1
    vertex -0.25 2.5 -1
    vertex -0.25 0.5 1
  endloop
endfacet
endsolid tetrahedron
";

// Independent binary fixture: explicit little-endian fields and a named
// header, without calling the production STL encoder.
fn binary_tetrahedron() -> Vec<u8> {
    let mut bytes = vec![0; 80];
    let name = b"authored tetrahedron";
    bytes[..name.len()].copy_from_slice(name);
    bytes.extend_from_slice(&4_u32.to_le_bytes());
    for facet in TETRAHEDRON {
        for value in facet
            .normal
            .into_iter()
            .chain(facet.vertices.into_iter().flatten())
        {
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        bytes.extend_from_slice(&[0, 0]);
    }
    bytes
}

#[test]
fn stl_oi_test() {
    let mesh = vec![
        StlFace {
            normal: [0.0, 0.0, 1.0],
            vertices: [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        },
        StlFace {
            normal: [0.0, 1.0, 1.0],
            vertices: [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
        },
        StlFace {
            normal: [1.0, 0.0, 1.0],
            vertices: [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        },
    ];
    let mut ascii = Vec::new();
    stl::write(mesh.iter().copied(), &mut ascii, StlType::Ascii).unwrap();
    let mut binary = Vec::new();
    stl::write(mesh.iter().copied(), &mut binary, StlType::Binary).unwrap();
    let amesh = StlReader::<&[u8]>::new(&ascii, StlType::Automatic)
        .unwrap()
        .collect::<Result<Vec<_>>>()
        .unwrap();
    let bmesh = StlReader::<&[u8]>::new(&binary, StlType::Automatic)
        .unwrap()
        .collect::<Result<Vec<_>>>()
        .unwrap();
    assert_eq!(mesh, amesh);
    assert_eq!(mesh, bmesh);
}

#[test]
fn authored_ascii_and_binary_stl_preserve_facets() -> anyhow::Result<()> {
    let binary = binary_tetrahedron();
    for (bytes, format) in [
        (ASCII_TETRAHEDRON, StlType::Ascii),
        (binary.as_slice(), StlType::Binary),
    ] {
        let reader = StlReader::new(bytes, StlType::Automatic)?;
        assert_eq!(
            std::mem::discriminant(&reader.stl_type()),
            std::mem::discriminant(&format)
        );
        assert_eq!(reader.collect::<Result<Vec<_>>>()?, TETRAHEDRON);
    }
    let mut bytes = Vec::new();
    stl::write(TETRAHEDRON, &mut bytes, StlType::Binary)?;
    // The binary header is free text. All count and facet bytes must match.
    assert_eq!(&bytes[80..], &binary[80..]);
    Ok(())
}

#[test]
fn ascii_stl_header_includes_trailing_space() -> anyhow::Result<()> {
    let mesh = [StlFace {
        normal: [0.0, 0.0, 1.0],
        vertices: [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
    }];
    let mut bytes = Vec::new();
    stl::write(mesh.iter().copied(), &mut bytes, StlType::Ascii)?;
    let header = bytes
        .split(|byte| *byte == b'\n')
        .next()
        .ok_or_else(|| anyhow!("ASCII STL output is empty."))?;
    assert_eq!(
        header, b"solid ",
        "the ASCII STL header must end with a space so that lenient readers \
         that require `solid <name>` accept it even when the name is empty.",
    );
    Ok(())
}

#[test]
fn stl_to_polymesh_welds_shared_positions_and_preserves_winding() -> anyhow::Result<()> {
    let binary = binary_tetrahedron();
    let mesh = stl::read(binary.as_slice(), StlType::Automatic)?;
    assert_eq!(mesh.positions().len(), 4);
    assert_eq!(mesh.normals().len(), 4);
    assert_eq!(mesh.tri_faces().len(), 4);
    let faces: Vec<StlFace> = mesh.into_iter().collect();
    assert_eq!(faces.len(), TETRAHEDRON.len());
    for (actual, expected) in faces.iter().zip(TETRAHEDRON) {
        // The polygon mesh welds onto a sub-micrometre grid. Unlike the
        // raw facet reader, its round trip is not bit-exact for positions.
        // Compare corresponding vertices in order, preserving winding.
        for (a, b) in actual
            .vertices
            .iter()
            .flatten()
            .zip(expected.vertices.iter().flatten())
        {
            assert!((a - b).abs() <= 1e-6, "weld displaced vertex: {actual:?}");
        }
        for (a, b) in actual.normal.into_iter().zip(expected.normal) {
            assert!((a - b).abs() < 2e-6, "face normal changed: {actual:?}");
        }
    }
    Ok(())
}
