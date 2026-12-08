//! Compact product DAG for lazy occurrence navigation.
use super::key;
use anyhow::{Context, Result};
use monstertruck_io::step::load::{LossReason, ResolvedStepDocument, Table};
use serde::Serialize;

#[derive(Debug, Serialize)]
pub struct Product {
    pub key: String,
    pub name: String,
    pub identifier: String,
    pub representation: String,
    pub bodies: Vec<String>,
    pub usages: Vec<Usage>,
}

#[derive(Debug, Serialize)]
pub struct Usage {
    pub key: String,
    pub child: String,
    pub name: String,
    /// Row-major child-to-parent rigid transformation in millimetres.
    pub transform_mm: Option<[[f64; 4]; 4]>,
    pub diagnostic: Option<String>,
}

#[derive(Debug, Serialize)]
pub struct AssemblySection {
    pub section: usize,
    pub roots: Vec<String>,
    pub products: Vec<Product>,
    pub notes: Vec<String>,
}

impl AssemblySection {
    fn product_key(section: usize, source: Option<u64>) -> Result<String> {
        Ok(key(
            section,
            source.context("missing authored assembly identity")?,
        ))
    }

    /// Keep a section's DAG compact, without expanding repeated occurrences.
    fn resolve(document: &ResolvedStepDocument, section: usize, table: &Table) -> Result<Self> {
        let assembly = table.step_assy()?;
        let representations = table.representation_graph();
        let roots = assembly
            .top_nodes()
            .map(|node| Self::product_key(section, node.attributes().source_entity))
            .collect::<Result<Vec<_>>>()?;
        let mut products = Vec::with_capacity(assembly.len());
        let mut notes = Vec::new();
        for node in assembly.all_nodes() {
            let attrs = node.attributes();
            let representation = attrs
                .shape_representation
                .context("missing product representation")?;
            let (bodies, report) = representations.solids(representation);
            let lost = report.lost_for(LossReason::RelatedRepresentationUnresolved);
            if lost != 0 {
                notes.push(format!(
                    "{}: {lost} unresolved representation relationships",
                    key(section, representation)
                ));
            }
            let mut usages = Vec::with_capacity(node.edges().len());
            for edge in node.edges() {
                let child = assembly
                    .node(edge.nodes().1)
                    .context("missing assembly child")?;
                let (transform_mm, diagnostic) =
                    match document.physical_placement(section, edge.matrix()) {
                        Ok(matrix) => (
                            Some(std::array::from_fn(|row| {
                                std::array::from_fn(|column| matrix[column][row])
                            })),
                            None,
                        ),
                        Err(error) => (None, Some(error.to_string())),
                    };
                usages.push(Usage {
                    key: Self::product_key(section, edge.attributes().source_entity)?,
                    child: Self::product_key(section, child.attributes().source_entity)?,
                    name: edge.attributes().name.clone(),
                    transform_mm,
                    diagnostic,
                });
            }
            products.push(Product {
                key: Self::product_key(section, attrs.source_entity)?,
                name: attrs.name.clone(),
                identifier: attrs.id.clone(),
                representation: key(section, representation),
                bodies: bodies.into_iter().map(|id| key(section, id)).collect(),
                usages,
            });
        }
        Ok(Self {
            section,
            roots,
            products,
            notes,
        })
    }

    pub(super) fn all(document: &ResolvedStepDocument) -> Vec<Self> {
        (0..document.exchange().data.len())
            .filter_map(|section| {
                let table = document.table(section)?;
                // A standalone part remains a useful one-node product graph.
                if table.product_definition_shape.is_empty()
                    && table.next_assembly_usage_occurrence.is_empty()
                {
                    return None;
                }
                Some(
                    Self::resolve(document, section, table).unwrap_or_else(|error| Self {
                        section,
                        roots: Vec::new(),
                        products: Vec::new(),
                        notes: vec![format!("Assembly resolution: {error:#}")],
                    }),
                )
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_core::cgmath64::{Matrix4, Point3, Transform as _};
    use monstertruck_io::step::load::{ParsedStepSource, StepCoordinateSpace};

    #[test]
    fn repeated_occurrences_retain_identities_and_physical_frames() -> Result<()> {
        let bytes =
            include_bytes!("../../../validation/fixtures/native_repeated_box_assembly.step");
        let document = ParsedStepSource::parse(bytes)?.resolve(StepCoordinateSpace::Millimetres);
        let [section] = AssemblySection::all(&document)
            .try_into()
            .map_err(|_| anyhow::anyhow!("expected one assembly section"))?;
        assert!(section.notes.is_empty(), "{:?}", section.notes);
        assert_eq!(section.products.len(), 3);
        assert_eq!(section.roots, ["0:#363"]);
        let root = section
            .products
            .iter()
            .find(|p| p.key == "0:#363")
            .context("root")?;
        let carrier = section
            .products
            .iter()
            .find(|p| p.key == "0:#353")
            .context("carrier")?;
        let part = section
            .products
            .iter()
            .find(|p| p.key == "0:#5")
            .context("part")?;
        assert_eq!(part.bodies, ["0:#15"]);
        assert_eq!(root.usages.len(), 2);
        assert_eq!(carrier.usages.len(), 2);
        assert_eq!(root.usages[0].key, "0:#440");
        assert_eq!(carrier.usages[0].key, "0:#420");
        assert_eq!(carrier.usages[1].key, "0:#430");
        let matrix = |usage: &Usage| -> Result<Matrix4> {
            let m = usage
                .transform_mm
                .context("physical placement unavailable")?;
            Ok(Matrix4::from_cols(
                std::array::from_fn::<_, 4, _>(|row| m[row][0]).into(),
                std::array::from_fn::<_, 4, _>(|row| m[row][1]).into(),
                std::array::from_fn::<_, 4, _>(|row| m[row][2]).into(),
                std::array::from_fn::<_, 4, _>(|row| m[row][3]).into(),
            ))
        };
        let cases = [
            (0, 0, [99.0, 220.0, 300.0]),
            (0, 1, [100.0, 241.0, 300.0]),
            (1, 0, [-80.0, 201.0, 300.0]),
            (1, 1, [-59.0, 200.0, 300.0]),
        ];
        for (outer, inner, expected) in cases {
            let transform = matrix(&root.usages[outer])? * matrix(&carrier.usages[inner])?;
            let actual = transform.transform_point(Point3::new(1.0, 0.0, 0.0));
            for axis in 0..3 {
                assert!(
                    (actual[axis] - expected[axis]).abs() < 1e-10,
                    "case {outer},{inner}: {actual:?}"
                );
            }
        }
        Ok(())
    }
    #[test]
    fn representation_graph_follows_only_nontransforming_relationships() -> Result<()> {
        let text = include_str!("../../../validation/fixtures/native_repeated_box_assembly.step")
            .replace("#10 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#15),#345);", "#10 = SHAPE_REPRESENTATION('',(#11),#345);")
            .replace("ENDSEC;\nEND-ISO-10303-21;", "#460 = SHAPE_REPRESENTATION('',(#11),#345);\n#461 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#15),#345);\n#462 = SHAPE_REPRESENTATION_RELATIONSHIP('','',#10,#460);\n#463 = SHAPE_REPRESENTATION_RELATIONSHIP('','',#460,#461);\n#464 = SHAPE_REPRESENTATION_RELATIONSHIP('','',#461,#10);\n#465 = SHAPE_REPRESENTATION_RELATIONSHIP('','',#460,#999999);\nENDSEC;\nEND-ISO-10303-21;");
        let doc =
            ParsedStepSource::parse(text.as_bytes())?.resolve(StepCoordinateSpace::Millimetres);
        let table = doc.table(0).context("data section")?;
        let graph = table.representation_graph();
        let (bodies, report) = graph.solids(10);
        assert_eq!(bodies.into_iter().collect::<Vec<_>>(), [15]);
        assert_eq!(
            report.lost_for(LossReason::RelatedRepresentationUnresolved),
            1
        );
        assert!(graph.solids(366).0.is_empty());
        Ok(())
    }
}
