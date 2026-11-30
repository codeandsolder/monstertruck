//! Shared source representation length-unit resolution.
use super::{
    LoadError,
    source::{
        StepRecord, StepSectionView, StepValue, build_index, representation_items_and_context,
        simple_record,
    },
};
use std::collections::{HashMap, HashSet};
use step_p21::ast::EntityInstance;

/// Resolve a STEP length unit to millimetres per source unit.
///
/// Supports direct SI length units and `CONVERSION_BASED_UNIT` chains whose
/// conversion factor is a `LENGTH_MEASURE_WITH_UNIT` / `MEASURE_WITH_UNIT`.
#[must_use = "Inspect the resolved physical length scale."]
pub fn length_unit_scale_mm(mut unit_id: u64, section: &StepSectionView<'_>) -> Option<f64> {
    let mut visited = HashSet::new();
    let mut factors = Vec::new();
    let base = loop {
        if !visited.insert(unit_id) {
            return None;
        }
        let entity = section.entity(unit_id)?;
        entity.record_named("LENGTH_UNIT")?;
        if let Some(record) = entity.record_named("SI_UNIT") {
            break si_length_unit_scale_mm(record)?;
        }
        let params = entity
            .record_named("CONVERSION_BASED_UNIT")?
            .value()
            .list()?;
        if params.len() != 2 || params.get(0)?.string().is_none() {
            return None;
        }
        let factor_id = params.get(1)?.entity_ref()?;
        let (factor, next_unit) = conversion_factor(factor_id, section)?;
        factors.push(factor);
        unit_id = next_unit;
    };
    // Each intermediate unit must itself denote a positive finite length.
    factors.into_iter().rev().try_fold(base, |scale, factor| {
        let scale = scale * factor;
        (scale.is_finite() && scale > 0.0).then_some(scale)
    })
}

fn conversion_factor(factor_id: u64, section: &StepSectionView<'_>) -> Option<(f64, u64)> {
    let entity = section.entity(factor_id)?;
    let params = entity
        .record_named("LENGTH_MEASURE_WITH_UNIT")
        .or_else(|| entity.record_named("MEASURE_WITH_UNIT"))?
        .value()
        .list()?;
    if params.len() != 2 {
        return None;
    }
    let factor = length_measure_value(params.get(0)?)?;
    (factor.is_finite() && factor > 0.0).then_some((factor, params.get(1)?.entity_ref()?))
}

fn length_measure_value(parameter: StepValue<'_>) -> Option<f64> {
    let (keyword, parameter) = parameter.typed()?;
    if keyword != "LENGTH_MEASURE" {
        return None;
    }
    parameter.number()
}

fn si_length_unit_scale_mm(record: StepRecord<'_>) -> Option<f64> {
    let params = record.value().list()?;
    if params.len() != 2 {
        return None;
    }
    let prefix = params.get(0)?;
    let unit_name = params.get(1)?.enumeration()?;
    if unit_name != "METRE" {
        return None;
    }

    let metres = if prefix.is_not_provided() {
        1.0
    } else {
        match prefix.enumeration()? {
            "EXA" => 1.0e18,
            "PETA" => 1.0e15,
            "TERA" => 1.0e12,
            "GIGA" => 1.0e9,
            "MEGA" => 1.0e6,
            "KILO" => 1.0e3,
            "HECTO" => 1.0e2,
            "DECA" => 1.0e1,
            "DECI" => 1.0e-1,
            "CENTI" => 1.0e-2,
            "MILLI" => 1.0e-3,
            "MICRO" => 1.0e-6,
            "NANO" => 1.0e-9,
            "PICO" => 1.0e-12,
            "FEMTO" => 1.0e-15,
            "ATTO" => 1.0e-18,
            _ => return None,
        }
    };
    Some(metres * 1000.0)
}

/// Resolve one representation's unique declared length unit. Missing,
/// invalid and ambiguous unit contexts are errors, never a millimetre default.
///
/// # Errors
/// Returns an error when the context or its length-unit chain is invalid.
pub fn representation_length_scale_mm(
    context_id: u64,
    section: &StepSectionView<'_>,
) -> Result<f64, LoadError> {
    let params = section
        .entity(context_id)
        .and_then(|entry| entry.record_named("GLOBAL_UNIT_ASSIGNED_CONTEXT"))
        .and_then(|record| record.value().list())
        .ok_or_else(|| {
            LoadError::Conversion(format!(
                "representation context #{context_id} has no unit context"
            ))
        })?;
    let unit_refs = params
        .get(0)
        .and_then(StepValue::list)
        .filter(|_| params.len() == 1)
        .ok_or("malformed assigned unit entries")?;
    let mut scale = None;
    for unit in unit_refs.iter() {
        let unit_id = unit
            .entity_ref()
            .ok_or("malformed assigned unit reference")?;
        let entity = section.entity(unit_id).ok_or("unresolved assigned unit")?;
        if entity.record_named("LENGTH_UNIT").is_none() {
            continue;
        }
        let value = length_unit_scale_mm(unit_id, section)
            .ok_or_else(|| LoadError::Conversion(format!("unresolvable length unit #{unit_id}")))?;
        if scale.replace(value).is_some() {
            return Err(
                format!("representation context #{context_id} has multiple length units").into(),
            );
        }
    }
    scale.ok_or_else(|| {
        format!("representation context #{context_id} has no declared length unit").into()
    })
}

fn context_uncertainty_mm(context_id: u64, section: &StepSectionView<'_>) -> Option<f64> {
    let params = section
        .entity(context_id)?
        .record_named("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT")?
        .value()
        .list()?;
    if params.len() != 1 {
        return None;
    }
    params
        .get(0)?
        .list()?
        .iter()
        .filter_map(StepValue::entity_ref)
        .filter_map(|id| uncertainty_measure_mm(id, section))
        .reduce(f64::max)
}

fn uncertainty_measure_mm(id: u64, section: &StepSectionView<'_>) -> Option<f64> {
    let params = section
        .entity(id)?
        .record_named("UNCERTAINTY_MEASURE_WITH_UNIT")?
        .value()
        .list()?;
    if params.len() != 4 || params.get(2)?.string().is_none() {
        return None;
    }
    let value = length_measure_value(params.get(0)?)?;
    let scale = length_unit_scale_mm(params.get(1)?.entity_ref()?, section)?;
    let result = value * scale;
    (result.is_finite() && result > 0.0).then_some(result)
}

/// Resolve the authored scale and declared uncertainty together. A valid
/// uncertainty measure can still be inspected when the representation lacks
/// a usable geometric unit; physical imports separately reject that case.
struct RepresentationLengthContext {
    scale_mm: Result<f64, String>,
    uncertainty_mm: Option<f64>,
}

/// Unit contexts of all directly represented items in one DATA section.
/// Invalid or conflicting declarations are retained as errors, not dropped.
#[derive(Debug)]
pub struct SourceLengthUnits {
    items: HashMap<u64, Result<f64, String>>,
    uncertainties: HashMap<u64, f64>,
}

impl SourceLengthUnits {
    /// Resolve every distinct representation context once and assign its
    /// physical scale to the directly owned representation items.
    #[must_use = "Use this unit context to resolve authored geometry lengths."]
    pub fn new(entities: &[EntityInstance], index: &HashMap<u64, usize>) -> Self {
        let section = StepSectionView::new(entities, index);
        let mut contexts = HashMap::<u64, RepresentationLengthContext>::new();
        let mut uncertainties = HashMap::<u64, f64>::new();
        let mut items = HashMap::<u64, Result<f64, String>>::new();
        for entity in entities {
            let Some(record) = simple_record(entity) else {
                continue;
            };
            if record.name != "REPRESENTATION" && !record.name.ends_with("_REPRESENTATION") {
                continue;
            }
            let Some((owned, context)) = representation_items_and_context(entity) else {
                continue;
            };
            let context = contexts
                .entry(context)
                .or_insert_with(|| RepresentationLengthContext {
                    scale_mm: representation_length_scale_mm(context, &section)
                        .map_err(|error| error.to_string()),
                    uncertainty_mm: context_uncertainty_mm(context, &section),
                });
            let scale = &context.scale_mm;
            for id in owned {
                if let Some(uncertainty) = context.uncertainty_mm {
                    uncertainties
                        .entry(id)
                        .and_modify(|previous| *previous = previous.max(uncertainty))
                        .or_insert(uncertainty);
                }
                items
                    .entry(id)
                    .and_modify(|previous| {
                        if let (Ok(a), Ok(b)) = (&*previous, scale) {
                            if a.total_cmp(b).is_ne() {
                                *previous =
                                    Err(format!("item #{id} has conflicting length unit contexts"));
                            }
                        } else if let Err(detail) = scale {
                            *previous = Err(detail.clone());
                        }
                    })
                    .or_insert_with(|| scale.clone());
            }
        }
        Self {
            items,
            uncertainties,
        }
    }

    /// Largest valid author-declared length uncertainty, in millimetres,
    /// for each representation item. Missing uncertainty stays absent.
    #[must_use = "Use the declared physical precision independently of the recovery budget."]
    pub const fn declared_uncertainties_mm(&self) -> &HashMap<u64, f64> { &self.uncertainties }

    /// Consume the context and take its declared uncertainty map.
    #[must_use = "Use the declared physical precision independently of the recovery budget."]
    pub fn into_declared_uncertainties_mm(self) -> HashMap<u64, f64> { self.uncertainties }

    /// Largest valid scale across the directly represented items. A shared
    /// authored geometry alias at this scale respects the same physical
    /// length bound in every resolved representation. No metric bound is
    /// available when any represented item has an invalid or ambiguous unit.
    #[must_use = "The maximum scale bounds physical error for shared geometry."]
    pub fn maximum_scale_mm(&self) -> Option<f64> {
        let scale = self
            .items
            .values()
            .try_fold(0.0_f64, |scale, item| Some(scale.max(*item.as_ref().ok()?)))?;
        (scale > 0.0).then_some(scale)
    }

    /// The unique length scale of an item, in millimetres per authored unit.
    ///
    /// # Errors
    /// Missing, invalid or conflicting direct representation contexts are errors.
    pub fn scale_mm(&self, item: u64) -> Result<f64, LoadError> {
        match self.items.get(&item) {
            Some(Ok(scale)) => Ok(*scale),
            Some(Err(detail)) => Err(detail.clone().into()),
            None => Err(format!("item #{item} has no direct representation length context").into()),
        }
    }
}

/// Resolve the length scale of an individual source solid for a source audit.
/// Batch consumers should reuse [`SourceLengthUnits`].
///
/// # Errors
/// Returns an error if no direct representation supplies a valid length
/// context, or if two direct representations disagree.
pub fn source_solid_length_scale_mm(
    solid_id: u64,
    entities: &[EntityInstance],
) -> Result<f64, LoadError> {
    SourceLengthUnits::new(entities, &build_index(entities)).scale_mm(solid_id)
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::{Context, Result};

    fn parse_units(data: &str) -> anyhow::Result<step_p21::ast::Exchange> {
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('x'),'1');\nFILE_NAME('a','b',(''),(''),'x','y','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
        );
        Ok(step_p21::parser::parse(&text)?)
    }

    #[test]
    fn resolves_consistent_direct_representation_units_and_rejects_conflicts() -> Result<()> {
        let data = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
\
                    #2=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.));
\
                    #3=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
\
                    #4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#3)) REPRESENTATION_CONTEXT('',''));
\
                    #5=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3)) REPRESENTATION_CONTEXT('',''));
\
                    #6=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));
\
                    #7=MANIFOLD_SOLID_BREP('',#20);
\
                    #8=SHAPE_REPRESENTATION('',(#7),#4);
\
                    #9=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#7),#4);";
        let exchange = parse_units(data)?;
        let section = exchange.data.first().context("missing DATA section")?;
        let index = build_index(&section.entities);
        let view = StepSectionView::new(&section.entities, &index);
        assert_eq!(representation_length_scale_mm(4, &view)?, 1.0);
        assert_eq!(representation_length_scale_mm(5, &view)?, 10.0);
        assert!(representation_length_scale_mm(6, &view).is_err());
        assert_eq!(source_solid_length_scale_mm(7, &section.entities)?, 1.0);
        let conflict = parse_units(&format!("{data} #10=SHAPE_REPRESENTATION('',(#7),#5);"))?;
        assert!(
            source_solid_length_scale_mm(7, &conflict.data.first().context("DATA")?.entities)
                .is_err()
        );
        Ok(())
    }

    #[test]
    fn conversion_chains_use_cycle_detection_not_an_arbitrary_depth_limit() -> Result<()> {
        use std::fmt::Write as _;
        let mut data = String::from("#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));");
        let mut previous = 1;
        for i in 0..24 {
            let unit = 2 + i * 2;
            let measure = unit + 1;
            write!(
                data,
                "#{unit}=(CONVERSION_BASED_UNIT('U',#{measure}) LENGTH_UNIT() NAMED_UNIT(*));#{measure}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#{previous});"
            )?;
            previous = unit;
        }
        // Self-loop and a negative factor are separately invalid.
        data.push_str("#100=(CONVERSION_BASED_UNIT('loop',#101) LENGTH_UNIT() NAMED_UNIT(*));#101=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#100);#102=(CONVERSION_BASED_UNIT('negative',#103) LENGTH_UNIT() NAMED_UNIT(*));#103=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-1.),#1);");
        let exchange = parse_units(&data)?;
        let section = exchange.data.first().context("missing DATA section")?;
        let index = build_index(&section.entities);
        let view = StepSectionView::new(&section.entities, &index);
        assert_eq!(
            length_unit_scale_mm(previous, &view),
            Some(2.0_f64.powi(24))
        );
        assert_eq!(length_unit_scale_mm(100, &view), None);
        assert_eq!(length_unit_scale_mm(102, &view), None);
        Ok(())
    }

    #[test]
    fn resolves_direct_and_conversion_based_length_units() -> anyhow::Result<()> {
        let exchange = parse_units(
            "#1=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
             #2=(NAMED_UNIT(#1)LENGTH_UNIT()SI_UNIT(.MILLI.,.METRE.));\n\
             #3=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.0),#2);\n\
             #4=(CONVERSION_BASED_UNIT('MILLIMETRE',#3)LENGTH_UNIT()NAMED_UNIT(#1));\n\
             #5=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#2);\n\
             #6=(CONVERSION_BASED_UNIT('INCH',#5)LENGTH_UNIT()NAMED_UNIT(#1));",
        )?;
        let data = exchange
            .data
            .first()
            .ok_or_else(|| anyhow::anyhow!("parsed exchange contains no DATA section"))?;
        let index = build_index(&data.entities);
        let section = StepSectionView::new(&data.entities, &index);

        assert_eq!(length_unit_scale_mm(2, &section), Some(1.0));
        assert_eq!(length_unit_scale_mm(4, &section), Some(1.0));
        assert_eq!(length_unit_scale_mm(6, &section), Some(25.4));
        Ok(())
    }
}
