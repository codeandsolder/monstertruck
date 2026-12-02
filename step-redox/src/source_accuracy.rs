//! Source-declared STEP length uncertainty and the effective recovery budget.
//! Do not use a candidate export's metadata to relax its source comparison.
use monstertruck_core::tolerance::{NATIVE_STEP_RECOVERY_MM, native_step_recovery_mm};
use monstertruck_io::step::load::units::SourceLengthUnits;
use std::collections::HashMap;
use step_p21::ast::EntityInstance;

/// Effective native recovery budgets for representations declaring uncertainty.
/// A missing entry uses the project default; author uncertainty is a lower bound.
pub fn source_tolerance_by_representation_item(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> HashMap<u64, f64> {
    declared_source_uncertainty_by_representation_item(entities, index)
        .into_iter()
        .map(|(item, uncertainty)| (item, native_step_recovery_mm(Some(uncertainty))))
        .collect()
}

/// Effective source accuracy using an already resolved representation context.
pub fn recovery_tolerance_for_units(units: &SourceLengthUnits, solid_id: u64) -> f64 {
    native_step_recovery_mm(units.declared_uncertainties_mm().get(&solid_id).copied())
}

/// Effective tolerance for one source body (never below its declared precision).
#[cfg(any(test, feature = "cad-kernel-monstertruck"))]
pub fn source_recovery_tolerance_mm(
    solid_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> f64 {
    recovery_tolerance_for_units(&SourceLengthUnits::new(entities, index), solid_id)
}

/// The effective recovery allowance of a face whose caller has no body ID.
/// A shared face receives the largest applicable original-body allowance.
pub fn source_face_recovery_tolerance_mm(
    face_id: u64,
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> f64 {
    let source_tolerances = source_tolerance_by_representation_item(entities, index);
    source_tolerances
        .into_iter()
        .filter(|(solid, _)| {
            crate::brep::solid_face_ids(*solid, entities, index)
                .is_some_and(|faces| faces.contains(&face_id))
        })
        .map(|(_, tolerance)| tolerance)
        .fold(NATIVE_STEP_RECOVERY_MM, f64::max)
}

/// Literal author-declared length uncertainty (including unit conversion),
/// without any fallback to the kernel's own recovery geometry tolerance.
pub fn declared_source_uncertainty_by_representation_item(
    entities: &[EntityInstance],
    index: &HashMap<u64, usize>,
) -> HashMap<u64, f64> {
    SourceLengthUnits::new(entities, index).into_declared_uncertainties_mm()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::step_graph::{build_index, entity_id, simple_record};
    #[test]
    fn reads_representation_length_uncertainty_without_an_upper_cap() -> anyhow::Result<()> {
        fn tolerance_from(text: &str) -> anyhow::Result<(Option<f64>, f64)> {
            let exchange = step_p21::parser::parse(text)?;
            let entities = &exchange
                .data
                .first()
                .ok_or_else(|| anyhow::anyhow!("parsed exchange has no DATA section"))?
                .entities;
            let index = build_index(entities);
            let solid_id = entities
                .iter()
                .find(|entity| {
                    simple_record(entity).is_some_and(|record| record.name == "MANIFOLD_SOLID_BREP")
                })
                .map(entity_id)
                .ok_or_else(|| anyhow::anyhow!("fixture has no MANIFOLD_SOLID_BREP"))?;
            Ok((
                declared_source_uncertainty_by_representation_item(entities, &index)
                    .get(&solid_id)
                    .copied(),
                source_recovery_tolerance_mm(solid_id, entities, &index),
            ))
        }
        let source = std::str::from_utf8(include_bytes!(
            "../validation/fixtures/native_conical_frustum.step"
        ))?;
        assert_eq!(tolerance_from(source)?, (Some(1.0e-7), 0.01));
        let widened = source.replacen("LENGTH_MEASURE(1.E-07)", "LENGTH_MEASURE(5.E-02)", 1);
        assert_eq!(tolerance_from(&widened)?, (Some(0.05), 0.05));
        let centimetres = widened.replacen(
            "LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.)",
            "LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.)",
            1,
        );
        assert_eq!(tolerance_from(&centimetres)?, (Some(0.5), 0.5));
        let duplicate = widened.replacen(
            "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#117))",
            "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#117,#117))",
            1,
        );
        assert_eq!(tolerance_from(&duplicate)?, (Some(0.05), 0.05));
        let absent = source.replace(
            "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#117))",
            "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(())",
        );
        assert_eq!(tolerance_from(&absent)?, (None, 0.01));
        Ok(())
    }
}
