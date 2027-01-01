use super::*;
use anyhow::Context;
use step_p21::ast::{EntityInstance, Name, Parameter};
use step_p21::graph::build_index;

fn graph(data: &str, center: [f64; 3]) -> anyhow::Result<Option<Graph>> {
    let input = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('x'),'1');\nFILE_NAME('a','b',(''),(''),'x','y','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    let parsed = step_p21::parser::parse(&input)?;
    let section = parsed.data.first().context("missing test DATA")?;
    let index = build_index(&section.entities);
    Ok(Graph::canonical(1, &section.entities, &index, center, 1.0))
}

const A: &str = "#1=LINE('',#2,#3);#2=CARTESIAN_POINT('',(1.,2.,3.));#3=VECTOR('',#4,2.);#4=DIRECTION('',(1.,0.,0.));";
const B: &str = "#1=LINE('',#20,#30);#20=CARTESIAN_POINT('',(8.,13.,8.));#30=VECTOR('',#40,2.);#40=DIRECTION('',(0.,1.,0.));";

#[test]
fn quarter_turn_retains_full_reference_mapping() -> anyhow::Result<()> {
    let a = graph(A, [0., 0., 0.])?.context("source graph")?;
    let b = graph(B, [10., 12., 5.])?.context("rotated graph")?;
    let reuse = a.correspond(&b, 1.).context("quarter-turn match")?;
    assert_eq!(
        reuse.entities,
        HashMap::from([(1, 1), (2, 20), (3, 30), (4, 40)])
    );
    assert_eq!(reuse.transform.matrix[0], [0., -1., 0., 10.]);
    assert_eq!(reuse.transform.matrix[1], [1., 0., 0., 12.]);
    assert_eq!(reuse.transform.matrix[2], [0., 0., 1., 5.]);
    Ok(())
}

#[test]
fn rejects_changed_geometry_even_if_digest_collides() -> anyhow::Result<()> {
    let a = graph(A, [0., 0., 0.])?.context("source graph")?;
    let altered = A.replace("#4,2.", "#4,2.000000003");
    let b = graph(&altered, [0., 0., 0.])?.context("changed graph")?;
    assert_eq!(a.root_digest(), b.root_digest());
    assert!(a.correspond(&b, 1.).is_none());
    Ok(())
}

#[test]
fn exact_values_only_for_bit_equal_atoms() -> anyhow::Result<()> {
    let a = graph(A, [0., 0., 0.])?.context("source graph")?;
    let same = graph(A, [0., 0., 0.])?.context("same graph")?;
    let near = A.replace("#4,2.", "#4,2.0000000001");
    let near = graph(&near, [0., 0., 0.])?.context("near graph")?;
    assert!(a.correspond(&same, 1.).context("exact match")?.exact_values);
    assert!(!a.correspond(&near, 1.).context("near match")?.exact_values);
    Ok(())
}

#[test]
fn ambiguous_members_and_unsupported_geometry_are_not_reused() -> anyhow::Result<()> {
    let duplicated = "#1=EDGE_LOOP('',(#2,#3));#2=CARTESIAN_POINT('',(1.,2.,3.));#3=CARTESIAN_POINT('',(1.,2.,3.));";
    assert!(graph(duplicated, [0., 0., 0.])?.is_none());
    assert!(
        graph(
            "#1=BREP_WITH_VOIDS('',#2,());#2=CLOSED_SHELL('',());",
            [0., 0., 0.]
        )?
        .is_none()
    );
    let mirrored = B.replace("(8.,13.,8.)", "(12.,13.,8.)");
    let a = graph(A, [0., 0., 0.])?.context("source graph")?;
    let b = graph(&mirrored, [10., 12., 5.])?.context("mirrored graph")?;
    assert!(a.correspond(&b, 1.).is_none());
    Ok(())
}
fn prism_occurrence_fixture()
-> anyhow::Result<(step_p21::ast::Exchange, std::collections::HashSet<u64>)> {
    use step_p21::graph::{entity_id, rewrite_entity_refs, simple_record_mut};
    let mut parsed = monstertruck_io::step::load::ParsedStepSource::parse(include_bytes!(
        "../../validation/fixtures/synthetic_asymmetric_prism.step"
    ))?
    .exchange;
    let mut entities = parsed
        .data
        .first()
        .context("missing prism DATA")?
        .entities
        .clone();
    let source_root = 15;
    let index = build_index(&entities);
    let closure = crate::step_entities::closure_from(source_root, &entities, &index);
    let seed = entities
        .iter()
        .filter(|entity| closure.contains(&entity_id(entity)))
        .cloned()
        .collect::<Vec<_>>();
    let translation = [21., -12., 7.];
    for offset in [10_000, 20_000, 30_000] {
        let aliases = closure
            .iter()
            .copied()
            .map(|id| (id, id + offset))
            .collect::<HashMap<_, _>>();
        for source in &seed {
            let mut copy = source.clone();
            rewrite_entity_refs(&mut copy, &aliases);
            if let Some(record) = simple_record_mut(&mut copy)
                && matches!(record.name.as_str(), "CARTESIAN_POINT" | "DIRECTION")
                && let Parameter::List(params) = &mut record.parameter
                && let Some(Parameter::List(coords)) = params.get_mut(1)
            {
                if let [Parameter::Real(x), Parameter::Real(y), Parameter::Real(z)] =
                    coords.as_mut_slice()
                {
                    if offset == 20_000 {
                        let (old_x, old_y) = (*x, *y);
                        *x = -old_y;
                        *y = old_x;
                    }
                    if record.name == "CARTESIAN_POINT" {
                        *x += translation[0];
                        *y += translation[1];
                        *z += translation[2];
                    }
                } else if offset == 30_000
                    && entity_id(source) == 39
                    && let [Parameter::Real(x), Parameter::Real(_)] = coords.as_mut_slice()
                {
                    *x += 0.0001;
                }
            }
            match &mut copy {
                EntityInstance::Simple { id, .. } | EntityInstance::Complex { id, .. } => {
                    *id += offset;
                }
            }
            entities.push(copy);
        }
    }
    let root_rep = entities
        .get_mut(*index.get(&10).context("missing shape representation")?)
        .context("stale shape representation")?;
    let record = simple_record_mut(root_rep).context("missing shape representation record")?;
    let Parameter::List(parameters) = &mut record.parameter else {
        anyhow::bail!("invalid representation")
    };
    let Some(Parameter::List(items)) = parameters.get_mut(1) else {
        anyhow::bail!("invalid representation items")
    };
    items.extend([10_015, 20_015, 30_015].map(|id| Parameter::Ref(Name::Entity(id))));
    parsed
        .data
        .first_mut()
        .context("missing prism DATA")?
        .entities = entities;
    Ok((parsed, closure))
}

#[test]
fn full_prism_uv_correspondence_preserves_trim_and_all_authored_ids() -> anyhow::Result<()> {
    let (parsed, closure) = prism_occurrence_fixture()?;
    let source_root = 15;
    let entities = &parsed.data.first().context("missing prism DATA")?.entities;
    let index = build_index(entities);
    let units = SourceLengthUnits::new(entities, &index);
    let plan = BodyReusePlan::new(
        entities,
        &index,
        &units,
        &[30_015, 20_015, 10_015, source_root],
    );
    assert_eq!(plan.representatives(), &[source_root, 30_015]);
    for offset in [10_000, 20_000] {
        let occurrence = plan
            .reuse_for(source_root + offset)
            .context("unrecognized rigid prism")?;
        assert_eq!(occurrence.representative, source_root);
        assert_eq!(occurrence.entities.len(), closure.len());
        assert!(
            closure
                .iter()
                .all(|id| occurrence.entities.get(id) == Some(&(id + offset)))
        );
        for (row, wanted) in occurrence.transform.matrix.iter().zip(if offset == 10_000 {
            [
                [1., 0., 0., 21.],
                [0., 1., 0., -12.],
                [0., 0., 1., 7.],
                [0., 0., 0., 1.],
            ]
        } else {
            [
                [0., -1., 0., 21.],
                [1., 0., 0., -12.],
                [0., 0., 1., 7.],
                [0., 0., 0., 1.],
            ]
        }) {
            assert!(row.iter().zip(wanted).all(|(a, b)| (a - b).abs() < 1.0e-9));
        }
    }
    assert!(plan.reuse_for(30_015).is_none());
    #[cfg(feature = "cad-kernel-monstertruck")]
    certify_native_prism_occurrences(parsed, &plan)?;
    Ok(())
}

#[cfg(feature = "cad-kernel-monstertruck")]
fn certify_native_prism_occurrences(
    placed_exchange: step_p21::ast::Exchange,
    plan: &BodyReusePlan,
) -> anyhow::Result<()> {
    use crate::cad_ir::CadNode;
    use crate::cad_kernel::monstertruck::MonstertruckKernel;
    use crate::kernel_source_load::{SourceScope, SourceStepLoadInspector};
    use std::collections::BTreeSet;
    let source_root = 15;
    let entities = &placed_exchange
        .data
        .first()
        .context("missing native prism DATA")?
        .entities;
    let index = build_index(entities);
    let section = step_p21::source::StepSection::new(0, entities, &index);
    let sources = [source_root, 10_015, 20_015]
        .into_iter()
        .map(|id| {
            section
                .entity(id)
                .map(step_p21::source::StepEntity::source)
                .context("missing occurrence")
        })
        .collect::<anyhow::Result<BTreeSet<_>>>()?;
    let kernel = MonstertruckKernel::project_standard();
    let document = kernel.resolve_source_exchange(placed_exchange)?;
    let report = crate::complete_ir::recover_complete_ir_with_kernel_document(
        &document,
        &kernel,
        SourceScope::Solids(&sources),
    )?;
    assert_eq!(report.body_count, 3);
    assert_eq!(report.constructively_recovered_solid_count, 3);
    assert_eq!(
        report
            .source_boundary_verified_solids
            .iter()
            .copied()
            .collect::<BTreeSet<_>>(),
        sources
    );
    for selected in report
        .selected_fragments()
        .filter(|item| item.source_solid.id != source_root)
    {
        let expected = plan
            .reuse_for(selected.source_solid.id)
            .context("missing plan")?;
        let CadNode::Transform { transform, .. } =
            selected.fragment.model.node(selected.fragment.root)?
        else {
            anyhow::bail!("placed representative was not reused")
        };
        assert!(
            transform
                .matrix
                .iter()
                .flatten()
                .zip(expected.transform.matrix.iter().flatten())
                .all(|(a, b)| (a - b).abs() < 1.0e-9)
        );
        let root_evidence = selected
            .fragment
            .model
            .provenance
            .get(&selected.fragment.root)
            .context("missing occurrence provenance")?;
        assert_eq!(root_evidence.source_entity_ids, [selected.source_solid.id]);
    }
    Ok(())
}

#[test]
fn equal_raw_prisms_with_incompatible_physical_context_stay_separate() -> anyhow::Result<()> {
    use step_p21::graph::simple_record_mut;
    for (prefix, uncertainty) in [("CENTI", "1.E-07"), ("MILLI", "5.E-02")] {
        let (mut parsed, _) = prism_occurrence_fixture()?;
        let entities = &mut parsed
            .data
            .first_mut()
            .context("missing prism DATA")?
            .entities;
        let index = build_index(entities);
        let original = entities
            .get_mut(*index.get(&10).context("missing representation")?)
            .context("stale representation")?;
        let record = simple_record_mut(original).context("missing representation record")?;
        let Parameter::List(parameters) = &mut record.parameter else {
            anyhow::bail!("invalid representation");
        };
        let Some(Parameter::List(items)) = parameters.get_mut(1) else {
            anyhow::bail!("missing representation items");
        };
        items.retain(|p| !matches!(p, Parameter::Ref(Name::Entity(10_015))));
        let added = format!(
            "ISO-10303-21; HEADER; FILE_DESCRIPTION(('x'),'1'); FILE_NAME('a','b',(''),(''),'x','y',''); FILE_SCHEMA(('AUTOMOTIVE_DESIGN')); ENDSEC; DATA; #50001=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#10015),#50002); #50002=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#50004)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#50003,#1439,#1440)) REPRESENTATION_CONTEXT('Other','3D')); #50003=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.{prefix}.,.METRE.)); #50004=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({uncertainty}),#50003,'distance_accuracy_value','other'); ENDSEC; END-ISO-10303-21;"
        );
        let context = step_p21::parser::parse(&added)?;
        entities.extend(
            context
                .data
                .first()
                .context("missing added context")?
                .entities
                .iter()
                .cloned(),
        );
        let index = build_index(entities);
        let units = SourceLengthUnits::new(entities, &index);
        let own = units.model_space(15)?;
        let distinct = units.model_space(10_015)?;
        assert!(
            own.scale().to_bits() != distinct.scale().to_bits()
                || units
                    .declared_uncertainties_mm()
                    .get(&15)
                    .map(|value| value.to_bits())
                    != units
                        .declared_uncertainties_mm()
                        .get(&10_015)
                        .map(|value| value.to_bits())
        );
        let plan = BodyReusePlan::new(entities, &index, &units, &[15, 10_015]);
        assert_eq!(plan.representatives(), &[15, 10_015]);
    }
    Ok(())
}
#[test]
fn shared_authored_shell_has_one_search_even_without_unique_rotation() -> anyhow::Result<()> {
    use step_p21::graph::simple_record_mut;
    let mut parsed = monstertruck_io::step::load::ParsedStepSource::parse(include_bytes!(
        "../../validation/fixtures/native_body_corpus_box.step"
    ))?
    .exchange;
    let entities = &mut parsed
        .data
        .first_mut()
        .context("missing box DATA")?
        .entities;
    let index = build_index(entities);
    let original = entities
        .get_mut(*index.get(&10).context("missing shape representation")?)
        .context("stale representation")?;
    let record = simple_record_mut(original).context("missing representation record")?;
    let Parameter::List(parameters) = &mut record.parameter else {
        anyhow::bail!("invalid representation");
    };
    let Some(Parameter::List(items)) = parameters.get_mut(1) else {
        anyhow::bail!("missing items");
    };
    items.push(Parameter::Ref(Name::Entity(50000)));
    let mut copy = entities
        .get(*index.get(&15).context("missing box solid")?)
        .context("stale solid")?
        .clone();
    match &mut copy {
        EntityInstance::Simple { id, .. } | EntityInstance::Complex { id, .. } => *id = 50000,
    }
    entities.push(copy);
    let index = build_index(entities);
    let units = SourceLengthUnits::new(entities, &index);
    let plan = BodyReusePlan::new(entities, &index, &units, &[50000, 15, 15]);
    assert_eq!(plan.representatives(), &[15]);
    let alias = plan
        .reuse_for(50000)
        .context("missing shared authored shell")?;
    assert_eq!(alias.representative, 15);
    assert_eq!(alias.transform, RigidTransform::identity());
    assert!(alias.exact_values);
    assert_eq!(alias.entities.get(&15), Some(&50000));
    let closure = crate::step_entities::closure_from(15, entities, &index);
    assert_eq!(alias.entities.len(), closure.len());
    assert!(
        closure
            .iter()
            .filter(|&&id| id != 15)
            .all(|id| alias.entities.get(id) == Some(id))
    );
    Ok(())
}
