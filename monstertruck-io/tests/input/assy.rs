use monstertruck_io::step::load::*;

const STEP_DIRECTORY: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../resources/step/");

#[test]
fn occt_assy() {
    let step_string = std::fs::read_to_string([STEP_DIRECTORY, "occt-assy.step"].concat()).unwrap();
    let table = Table::from_step(&step_string).unwrap();
    let assy = table.step_assy().unwrap();
    assert_eq!(assy.len(), 3);
    let top = assy.top_nodes().next().unwrap();
    assert_eq!(assy.maximal_paths_iter(top.index()).count(), 5);
}

const BOX: &str =
    include_str!("../../../step-redox/validation/fixtures/native_body_corpus_box.step");

/// Replace the box with one of its planar faces, represented as a sheet.
fn single_sheet() -> String {
    BOX.replace(
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    )
    .replace(
        "MANIFOLD_SOLID_BREP('',#16)",
        "SHELL_BASED_SURFACE_MODEL('',(#16))",
    )
    .replace(
        "CLOSED_SHELL('',(#17,#137,#237,#284,#331,#338))",
        "OPEN_SHELL('',(#17))",
    )
}

#[test]
fn manifold_surface_shape_representation_loads_a_sheet_not_a_solid() -> anyhow::Result<()> {
    use monstertruck_meshing::prelude::RobustMeshableShape;

    let table = Table::from_step(&single_sheet())?;
    let assy = table.step_assy()?;
    assert_eq!(assy.len(), 1);
    let node = assy.top_nodes().next().expect("one sheet product");
    assert_eq!(node.attributes().shape_representation, Some(10));
    assert_eq!(node.shape(), &[11, 15]);
    assert!(table.manifold_solid_brep.is_empty());
    assert!(table.representation_graph().solids(10).0.is_empty());

    let shells = table.to_compressed_trimmed_shells(
        &table.shell_based_surface_model[&15],
        StepModelSpace::AUTHORED,
    )?;
    assert_eq!(shells.len(), 1);
    let shell = &shells[0];
    assert_eq!(shell.faces.len(), 1);
    let mesh = shell.robust_triangulation(shell.relative_tolerance(0.001));
    assert_eq!(mesh.faces.len(), 1);
    assert!(mesh.faces[0].surface.is_some());
    Ok(())
}

#[test]
fn mixed_surface_and_advanced_brep_products_keep_distinct_items() -> anyhow::Result<()> {
    // Two product definition shapes point at two different representation
    // subtypes. Resolving the surface product must not hijack the solid root.
    let mixed = BOX.replace(
        "ENDSEC;\nEND-ISO-10303-21;",
        "#401=SHAPE_DEFINITION_REPRESENTATION(#402,#404);
#402=PRODUCT_DEFINITION_SHAPE('','',#403);
#403=PRODUCT_DEFINITION('sheet','',#406,#9);
#404=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#405),#345);
#405=SHELL_BASED_SURFACE_MODEL('',(#408));
#406=PRODUCT_DEFINITION_FORMATION('','',#407);
#407=PRODUCT('sheet','sheet','',(#8));
#408=OPEN_SHELL('',(#17));
ENDSEC;
END-ISO-10303-21;",
    );
    let table = Table::from_step(&mixed)?;
    let assy = table.step_assy()?;
    let roots = assy
        .top_nodes()
        .map(|node| {
            (
                node.attributes().shape_representation,
                node.shape().as_slice(),
            )
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    assert_eq!(roots.len(), 2);
    assert_eq!(roots[&Some(10)], [11, 15]);
    assert_eq!(roots[&Some(404)], [405]);
    let graph = table.representation_graph();
    assert_eq!(graph.solids(10).0, [15].into());
    assert!(graph.solids(404).0.is_empty());
    Ok(())
}

#[test]
fn unknown_surface_shape_subtype_is_not_accepted_by_name_suffix() -> anyhow::Result<()> {
    let source = single_sheet().replace(
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
        "UNKNOWN_SHAPE_REPRESENTATION",
    );
    let table = Table::from_step(&source)?;
    assert!(!table.shape_representation.contains_key(&10));
    assert!(table.step_assy().is_err());
    Ok(())
}
