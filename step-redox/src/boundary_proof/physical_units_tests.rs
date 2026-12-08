use super::*;
use crate::{
    cad_ir::{CadModel, CadNode, Primitive, RigidTransform},
    cad_kernel::{CadKernel, monstertruck::MonstertruckKernel},
};
use anyhow::{Context, Result};
use monstertruck_io::step::load::ParsedStepSource;

#[derive(Clone, Copy)]
enum Unit {
    Si { scale_mm: f64, prefix: &'static str },
    Inch,
}

impl Unit {
    const fn scale_mm(self) -> f64 {
        match self {
            Self::Si { scale_mm, .. } => scale_mm,
            Self::Inch => 25.4,
        }
    }

    fn declare(self, source: String) -> Result<String> {
        const OLD: &str = "SI_UNIT(.MILLI.,.METRE.)";
        anyhow::ensure!(source.contains(OLD), "missing millimetre context in export");
        match self {
            Self::Si { prefix, .. } => {
                Ok(source.replacen(OLD, &format!("SI_UNIT({prefix},.METRE.)"), 1))
            }
            Self::Inch => {
                let exchange = ParsedStepSource::parse(source.as_bytes())?.exchange;
                let [section] = exchange.data.as_slice() else {
                    anyhow::bail!("one source section required")
                };
                let base_unit = section
                    .entities
                    .iter()
                    .map(crate::step_graph::entity_id)
                    .max()
                    .context("missing entities")?
                    .checked_add(1)
                    .context("entity id overflow")?;
                let factor = base_unit.checked_add(1).context("entity id overflow")?;
                let old = format!("LENGTH_UNIT() NAMED_UNIT(*) {OLD}");
                anyhow::ensure!(source.contains(&old), "missing conversion target");
                let source = source.replacen(
                    &old,
                    &format!("CONVERSION_BASED_UNIT('INCH',#{factor}) LENGTH_UNIT() NAMED_UNIT(*)"),
                    1,
                );
                Ok(source.replacen("ENDSEC;\nEND-ISO-10303-21;", &format!("#{base_unit}=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n#{factor}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{base_unit});\nENDSEC;\nEND-ISO-10303-21;"), 1))
            }
        }
    }
}

fn cylinder(unit: Unit, physical_shift_mm: f64) -> Result<(u64, Vec<EntityInstance>)> {
    let scale = unit.scale_mm();
    let kernel = MonstertruckKernel::equivalent();
    let mut model = CadModel::new();
    let cylinder = model.add_node(CadNode::Primitive(Primitive::Cylinder {
        radius_mm: 4.0 / scale,
        height_mm: 8.0 / scale,
    }));
    let root = model.add_node(CadNode::Transform {
        transform: RigidTransform::translation_mm([0., 0., physical_shift_mm / scale]),
        child: cylinder,
    });
    model.add_root(root)?;
    let source = unit.declare(kernel.to_step(&kernel.evaluate(&model, root)?)?)?;
    let parsed = ParsedStepSource::parse(source.as_bytes())?.exchange;
    let [section] = parsed.data.as_slice() else {
        anyhow::bail!("one source section required")
    };
    let ids = brep::manifold_solid_ids(&section.entities);
    let [id] = ids.as_slice() else {
        anyhow::bail!("one source solid required")
    };
    let index = build_index(&section.entities);
    let declared =
        monstertruck_io::step::load::units::SourceLengthUnits::new(&section.entities, &index)
            .scale_mm(*id)?;
    assert!((declared - scale).abs() <= scale * 1.0e-14);
    Ok((*id, section.entities.clone()))
}

#[test]
fn complete_boundary_comparison_normalizes_units_before_fitting_and_quantizing() -> Result<()> {
    let (id, original) = cylinder(
        Unit::Si {
            scale_mm: 1.0,
            prefix: ".MILLI.",
        },
        0.0,
    )?;
    for unit in [
        Unit::Si {
            scale_mm: 0.001,
            prefix: ".MICRO.",
        },
        Unit::Si {
            scale_mm: 10.0,
            prefix: ".CENTI.",
        },
        Unit::Si {
            scale_mm: 1000.0,
            prefix: "$",
        },
        Unit::Inch,
    ] {
        for (shift, equivalent) in [(0.0, true), (0.008, true), (0.012, false)] {
            let (candidate_id, candidate) = cylinder(unit, shift)?;
            let comparison = compare_analytic_boundaries(id, &original, candidate_id, &candidate);
            assert!(comparison.first.supported, "{:?}", comparison.first.reason);
            assert!(
                comparison.second.supported,
                "{:?}",
                comparison.second.reason
            );
            assert_eq!(
                comparison.equivalent,
                equivalent,
                "scale={} shift={shift}",
                unit.scale_mm()
            );
        }
    }
    Ok(())
}

#[test]
fn missing_or_conflicting_physical_units_do_not_admit_geometry() -> Result<()> {
    let (id, entities) = cylinder(
        Unit::Si {
            scale_mm: 1.,
            prefix: ".MILLI.",
        },
        0.,
    )?;
    let mut missing = entities.clone();
    missing.retain(|entity| {
        !crate::step_graph::simple_record(entity)
            .is_some_and(|record| record.name.ends_with("_REPRESENTATION"))
    });
    let result = compare_analytic_boundaries(id, &entities, id, &missing);
    assert!(!result.equivalent);
    assert!(!result.second.supported);
    assert!(
        result
            .second
            .reason
            .as_deref()
            .is_some_and(|reason| reason.contains("context"))
    );
    assert_no_physical_recognizers(&missing);
    let mut conflicting = entities.clone();
    let unit = entities
        .iter()
        .map(crate::step_graph::entity_id)
        .max()
        .context("missing entities")?
        .checked_add(1)
        .context("entity id overflow")?;
    let context = unit.checked_add(1).context("entity id overflow")?;
    let representation = context.checked_add(1).context("entity id overflow")?;
    let addition = format!(
        "ISO-10303-21;HEADER;FILE_DESCRIPTION(('test'),'2;1');FILE_NAME('test','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;#{unit}=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.));#{context}=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit})) REPRESENTATION_CONTEXT('',''));#{representation}=SHAPE_REPRESENTATION('',(#{id}),#{context});ENDSEC;END-ISO-10303-21;"
    );
    let parsed = ParsedStepSource::parse(addition.as_bytes())?.exchange;
    let [section] = parsed.data.as_slice() else {
        anyhow::bail!("one source section required")
    };
    conflicting.extend(section.entities.iter().cloned());
    assert_no_physical_recognizers(&conflicting);
    for (first, second) in [(&entities, &conflicting), (&conflicting, &entities)] {
        let comparison = compare_analytic_boundaries(id, first, id, second);
        assert!(!comparison.equivalent);
        assert!(
            [comparison.first, comparison.second]
                .iter()
                .any(|diagnostic| !diagnostic.supported
                    && diagnostic
                        .reason
                        .as_deref()
                        .is_some_and(|reason| reason.contains("conflicting")))
        );
    }
    Ok(())
}

fn assert_no_physical_recognizers(entities: &[EntityInstance]) {
    assert_eq!(
        crate::solid_revolutions::detect_solid_surface_signatures(entities).len(),
        0
    );
    assert_eq!(
        crate::solid_extrusions::detect_solid_extrusions(entities).len(),
        0
    );
    assert_eq!(
        crate::solid_revolutions::detect_solid_revolutions(entities).len(),
        0
    );
}

#[test]
fn metric_recognizers_reject_partial_or_repeated_shell_members() -> Result<()> {
    use step_p21::ast::Name;

    let (id, original) = cylinder(
        Unit::Si {
            scale_mm: 1.0,
            prefix: ".MILLI.",
        },
        0.0,
    )?;
    let index = build_index(&original);
    let shell_id = brep::manifold_shell(id, &original, &index).context("source shell")?;
    let faces =
        brep::strict_closed_shell_faces(id, &original, &index).map_err(anyhow::Error::msg)?;
    let &face = faces.first().context("source face")?;
    let direction = original
        .iter()
        .find(|entity| simple_record(entity).is_some_and(|record| record.name == "DIRECTION"))
        .map(crate::step_graph::entity_id)
        .context("source direction")?;
    for extra in [face, direction] {
        let mut malformed = original.clone();
        let shell = crate::step_graph::simple_record_mut(&mut malformed[index[&shell_id]])
            .context("shell record")?;
        let Parameter::List(params) = &mut shell.parameter else {
            anyhow::bail!("shell parameters");
        };
        let Some(Parameter::List(members)) = params.get_mut(1) else {
            anyhow::bail!("shell members");
        };
        members.push(Parameter::Ref(Name::Entity(extra)));
        assert_no_physical_recognizers(&malformed);
        assert!(!compare_analytic_boundaries(id, &original, id, &malformed).equivalent);
    }
    Ok(())
}

#[test]
fn shared_typed_solid_proposals_replay_in_physical_units() -> Result<()> {
    use crate::complete_ir::recover_typed_solid_fragments;
    use crate::reduced_brep::physical_step_solids;
    use monstertruck_io::step::load::units::SourceLengthUnits;

    let kernel = MonstertruckKernel::project_standard();
    for unit in [
        Unit::Si {
            scale_mm: 0.001,
            prefix: ".MICRO.",
        },
        Unit::Si {
            scale_mm: 10.0,
            prefix: ".CENTI.",
        },
        Unit::Si {
            scale_mm: 1000.0,
            prefix: "$",
        },
        Unit::Inch,
    ] {
        let (id, entities) = cylinder(unit, 0.)?;
        let index = build_index(&entities);
        let units = SourceLengthUnits::new(&entities, &index);
        let solid = physical_step_solids(&entities, &index, &units, &[id])
            .next()
            .context("typed physical solid")?;
        solid
            .validate_closed_topology()
            .context("closed source solid")?;
        let mut fragments = recover_typed_solid_fragments(&solid)?;
        assert!(!fragments.is_empty(), "scale {}", unit.scale_mm());
        let direct_count = fragments.len();
        let extrusions = crate::solid_extrusions::detect_solid_extrusions(&entities);
        let revolutions = crate::solid_revolutions::detect_solid_revolutions(&entities);
        assert!(
            !extrusions.is_empty(),
            "physical extrusion at scale {}",
            unit.scale_mm()
        );
        assert!(
            !revolutions.is_empty(),
            "physical revolution at scale {}",
            unit.scale_mm()
        );
        for extrusion in extrusions {
            assert!((extrusion.height_mm - 8.0).abs() <= NATIVE_STEP_RECOVERY_MM);
            fragments.push(crate::cad_recovery::recover_solid_extrusion_fragment(
                &extrusion,
            )?);
        }
        for revolution in revolutions {
            fragments.push(crate::cad_recovery::recover_solid_revolution_fragment(
                &revolution,
            )?);
        }
        let census = crate::solid_revolutions::detect_solid_surface_signatures(&entities);
        let [signature] = census.as_slice() else {
            anyhow::bail!("one physical signature");
        };
        assert!(signature.faces.iter().any(|face| match face.geometry {
            crate::solid_revolutions::SolidSurfaceGeometrySignature::Cylinder {
                radius_mm, ..
            } => (radius_mm - 4.0).abs() <= NATIVE_STEP_RECOVERY_MM,
            crate::solid_revolutions::SolidSurfaceGeometrySignature::SplineExtrusion {
                extrusion_mm,
                ..
            } => (crate::math3::norm(extrusion_mm) - 8.0).abs() <= NATIVE_STEP_RECOVERY_MM,
            _ => false,
        }));
        let mut proven = false;
        for (i, fragment) in fragments.into_iter().enumerate() {
            let evaluated = kernel.evaluate(&fragment.model, fragment.root)?;
            let rebuilt = ParsedStepSource::parse(kernel.to_step(&evaluated)?.as_bytes())?.exchange;
            let [section] = rebuilt.data.as_slice() else {
                anyhow::bail!("one rebuilt section")
            };
            let ids = brep::manifold_solid_ids(&section.entities);
            let [rebuilt_id] = ids.as_slice() else {
                anyhow::bail!("one rebuilt solid")
            };
            let equivalent =
                compare_analytic_boundaries(id, &entities, *rebuilt_id, &section.entities)
                    .equivalent;
            if i >= direct_count {
                assert!(
                    equivalent,
                    "standalone detector geometry at scale {}",
                    unit.scale_mm()
                );
            } else {
                proven |= equivalent;
            }
        }
        assert!(
            proven,
            "no physical reconstruction for scale {}",
            unit.scale_mm()
        );
    }
    Ok(())
}
