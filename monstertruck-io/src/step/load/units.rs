//! Shared source representation length and plane-angle unit resolution.
use super::{LoadError, StepModelSpace, source::representation_items_and_context_iter};
use std::collections::{HashMap, HashSet};
use step_p21::{
    ast::EntityInstance,
    graph::{EntityRecords, build_index},
    source::{StepEntityView, StepSectionView, StepValue},
};
use step_schema_cad::{
    CAD_WIRE,
    ap214e3::automotive_design::attributes::{
        conversion_based_unit, global_uncertainty_assigned_context, global_unit_assigned_context,
        measure_with_unit, si_unit, uncertainty_measure_with_unit,
    },
};

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum MeasureKind {
    Length,
    PlaneAngle,
}

impl MeasureKind {
    const fn unit_record(self) -> &'static str {
        match self {
            Self::Length => "LENGTH_UNIT",
            Self::PlaneAngle => "PLANE_ANGLE_UNIT",
        }
    }
    const fn measure_record(self) -> &'static str {
        match self {
            Self::Length => "LENGTH_MEASURE",
            Self::PlaneAngle => "PLANE_ANGLE_MEASURE",
        }
    }
    const fn with_unit_record(self) -> &'static str {
        match self {
            Self::Length => "LENGTH_MEASURE_WITH_UNIT",
            Self::PlaneAngle => "PLANE_ANGLE_MEASURE_WITH_UNIT",
        }
    }
    const fn si(self) -> (&'static str, f64) {
        match self {
            Self::Length => ("METRE", 1000.),
            Self::PlaneAngle => ("RADIAN", 1.),
        }
    }
}

/// Resolve a STEP length unit to millimetres per source unit.
#[must_use = "Inspect the resolved physical length scale."]
pub fn length_unit_scale_mm(
    unit_id: u64,
    section: &StepSectionView<'_, impl EntityRecords + ?Sized>,
) -> Option<f64> {
    UnitResolver::new(*section).scale(unit_id, MeasureKind::Length)
}

/// Resolve a STEP plane-angle unit to radians per source unit. Conversion
/// names are labels, not evidence: the typed measure and unit chain decide.
#[must_use = "Inspect the resolved physical angular scale."]
pub fn plane_angle_unit_scale_rad(
    unit_id: u64,
    section: &StepSectionView<'_, impl EntityRecords + ?Sized>,
) -> Option<f64> {
    UnitResolver::new(*section).scale(unit_id, MeasureKind::PlaneAngle)
}

// A single DATA section can use the same physical unit or conversion
// chain in many contexts and uncertainty declarations. Cache the resolved
// scale (including invalid chains) per measure domain for this snapshot.
struct UnitResolver<'a, E: EntityRecords + ?Sized> {
    section: StepSectionView<'a, E>,
    scales: HashMap<(u64, MeasureKind), Option<f64>>,
}

enum UnitStep {
    Base(f64),
    Convert { factor: f64, next: u64 },
}

impl<'a, E: EntityRecords + ?Sized> UnitResolver<'a, E> {
    fn new(section: StepSectionView<'a, E>) -> Self {
        Self {
            section,
            scales: HashMap::new(),
        }
    }

    fn scale(&mut self, unit_id: u64, kind: MeasureKind) -> Option<f64> {
        let mut current = unit_id;
        let mut visited = HashSet::new();
        let mut chain = Vec::new();
        let mut scale = loop {
            if let Some(cached) = self.scales.get(&(current, kind)) {
                break *cached;
            }
            if visited.contains(&current) {
                break None;
            }
            match self.unit_step(current, kind) {
                Some(UnitStep::Base(scale)) => {
                    self.scales.insert((current, kind), Some(scale));
                    break Some(scale);
                }
                Some(UnitStep::Convert { factor, next }) => {
                    visited.insert(current);
                    chain.push((current, factor));
                    current = next;
                }
                None => {
                    self.scales.insert((current, kind), None);
                    break None;
                }
            }
        };
        // Apply factors from the base outward, preserving the original
        // floating point multiplication order and rejecting invalid products.
        for (id, factor) in chain.into_iter().rev() {
            scale = scale.and_then(|base| {
                let value = base * factor;
                (value.is_finite() && value > 0.0).then_some(value)
            });
            self.scales.insert((id, kind), scale);
        }
        scale
    }

    fn unit_step(&self, unit_id: u64, kind: MeasureKind) -> Option<UnitStep> {
        let entity = self.section.entity(unit_id)?;
        entity.component(&CAD_WIRE, kind.unit_record())?;
        // Never reinterpret a malformed SI facet as a different unit type.
        // A unit authored with both defining facets is ambiguous.
        if declares_unit_facet(entity, "SI_UNIT") {
            if declares_unit_facet(entity, "CONVERSION_BASED_UNIT") {
                return None;
            }
            return si_unit_scale(entity, kind).map(UnitStep::Base);
        }
        entity
            .attribute(&CAD_WIRE, conversion_based_unit::NAME)?
            .string()?;
        let factor_id = entity
            .attribute(&CAD_WIRE, conversion_based_unit::CONVERSION_FACTOR)?
            .entity_ref()?;
        let (factor, next) = conversion_factor(factor_id, &self.section, kind)?;
        Some(UnitStep::Convert { factor, next })
    }
}

// Explicitly authored malformed components remain distinguishable from
// unrelated assigned unit types. Valid internally mapped subtypes are
// recognized through their inherited declaration.
fn declares_unit_facet(entity: StepEntityView<'_>, name: &str) -> bool {
    entity.record_named(name).is_some() || entity.component(&CAD_WIRE, name).is_some()
}

fn conversion_factor(
    factor_id: u64,
    section: &StepSectionView<'_, impl EntityRecords + ?Sized>,
    kind: MeasureKind,
) -> Option<(f64, u64)> {
    let entity = section.entity(factor_id)?;
    if entity
        .component(&CAD_WIRE, kind.with_unit_record())
        .is_none()
        && (entity.record_named(kind.with_unit_record()).is_some()
            || entity.record_named("MEASURE_WITH_UNIT").is_none())
    {
        return None;
    }
    let factor = measure_value(
        entity.attribute(&CAD_WIRE, measure_with_unit::VALUE_COMPONENT)?,
        kind,
    )?;
    (factor.is_finite() && factor > 0.0).then_some((
        factor,
        entity
            .attribute(&CAD_WIRE, measure_with_unit::UNIT_COMPONENT)?
            .entity_ref()?,
    ))
}

fn measure_value(parameter: StepValue<'_>, kind: MeasureKind) -> Option<f64> {
    let (keyword, parameter) = parameter.typed()?;
    if keyword != kind.measure_record() {
        return None;
    }
    parameter.number()
}

fn si_unit_scale(entity: StepEntityView<'_>, kind: MeasureKind) -> Option<f64> {
    let prefix = entity.attribute(&CAD_WIRE, si_unit::PREFIX)?;
    let (unit_name, multiplier) = kind.si();
    if entity.attribute(&CAD_WIRE, si_unit::NAME)?.enumeration()? != unit_name {
        return None;
    }
    let scale = if prefix.is_not_provided() {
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
    Some(scale * multiplier)
}

/// Resolve one representation's unique declared length unit. Missing,
/// invalid and ambiguous unit contexts are errors, never a millimetre default.
///
/// # Errors
/// Returns an error when the context or its length-unit chain is invalid.
pub fn representation_length_scale_mm(
    context_id: u64,
    section: &StepSectionView<'_, impl EntityRecords + ?Sized>,
) -> Result<f64, LoadError> {
    required_length_scale(context_id, &mut UnitResolver::new(*section))
}

/// Resolve an explicitly assigned plane-angle unit, preserving missing units.
///
/// # Errors
/// Invalid or conflicting assigned units are rejected.
pub fn representation_plane_angle_scale_rad(
    context_id: u64,
    section: &StepSectionView<'_, impl EntityRecords + ?Sized>,
) -> Result<Option<f64>, LoadError> {
    representation_unit_scale(
        context_id,
        &mut UnitResolver::new(*section),
        MeasureKind::PlaneAngle,
    )
}

fn required_length_scale(
    context_id: u64,
    resolver: &mut UnitResolver<'_, impl EntityRecords + ?Sized>,
) -> Result<f64, LoadError> {
    representation_unit_scale(context_id, resolver, MeasureKind::Length)?.ok_or_else(|| {
        format!("representation context #{context_id} has no declared length unit").into()
    })
}

fn representation_unit_scale(
    context_id: u64,
    resolver: &mut UnitResolver<'_, impl EntityRecords + ?Sized>,
    kind: MeasureKind,
) -> Result<Option<f64>, LoadError> {
    let unit_refs = resolver
        .section
        .entity(context_id)
        .and_then(|entry| entry.attribute(&CAD_WIRE, global_unit_assigned_context::UNITS))
        .and_then(StepValue::list)
        .ok_or_else(|| {
            LoadError::Conversion(format!(
                "representation context #{context_id} has no valid unit context"
            ))
        })?;
    let mut scale = None;
    for unit in unit_refs.iter() {
        let unit_id = unit
            .entity_ref()
            .ok_or("malformed assigned unit reference")?;
        let entity = resolver
            .section
            .entity(unit_id)
            .ok_or("unresolved assigned unit")?;
        if !declares_unit_facet(entity, kind.unit_record()) {
            continue;
        }
        let value = resolver.scale(unit_id, kind).ok_or_else(|| {
            LoadError::Conversion(format!("unresolvable {} #{unit_id}", kind.unit_record()))
        })?;
        if scale.replace(value).is_some() {
            return Err(format!(
                "representation context #{context_id} has multiple {} declarations",
                kind.unit_record()
            )
            .into());
        }
    }
    Ok(scale)
}

fn context_uncertainty_mm(
    context_id: u64,
    resolver: &mut UnitResolver<'_, impl EntityRecords + ?Sized>,
) -> Option<f64> {
    resolver
        .section
        .entity(context_id)?
        .attribute(&CAD_WIRE, global_uncertainty_assigned_context::UNCERTAINTY)?
        .list()?
        .iter()
        .filter_map(StepValue::entity_ref)
        .filter_map(|id| uncertainty_measure_mm(id, resolver))
        .reduce(f64::max)
}

fn uncertainty_measure_mm(
    id: u64,
    resolver: &mut UnitResolver<'_, impl EntityRecords + ?Sized>,
) -> Option<f64> {
    let entity = resolver.section.entity(id)?;
    entity
        .attribute(&CAD_WIRE, uncertainty_measure_with_unit::NAME)?
        .string()?;
    let value = measure_value(
        entity.attribute(&CAD_WIRE, measure_with_unit::VALUE_COMPONENT)?,
        MeasureKind::Length,
    )?;
    let scale = resolver.scale(
        entity
            .attribute(&CAD_WIRE, measure_with_unit::UNIT_COMPONENT)?
            .entity_ref()?,
        MeasureKind::Length,
    )?;
    let result = value * scale;
    (result.is_finite() && result > 0.0).then_some(result)
}

/// Resolve the authored scale and declared uncertainty together. A valid
/// uncertainty measure can still be inspected when the representation lacks
/// a usable geometric unit; physical imports separately reject that case.
#[derive(Debug)]
struct RepresentationLengthContext {
    scale_mm: Result<f64, String>,
    uncertainty_mm: Option<f64>,
    angle_rad: Result<Option<f64>, String>,
}

/// Length, plane-angle and uncertainty contexts of all directly represented items in one DATA section.
/// Invalid or conflicting declarations are retained as errors, not dropped.
#[derive(Debug)]
pub struct SourceLengthUnits {
    contexts: HashMap<u64, RepresentationLengthContext>,
    items: HashMap<u64, Result<f64, String>>,
    uncertainties: HashMap<u64, f64>,
    angles: HashMap<u64, Result<Option<f64>, String>>,
}

impl SourceLengthUnits {
    /// Resolve every distinct representation context once and assign its
    /// physical scale to the directly owned representation items.
    #[must_use = "Use this unit context to resolve authored geometry lengths."]
    pub fn new(entities: &(impl EntityRecords + ?Sized), index: &HashMap<u64, usize>) -> Self {
        let mut resolver = UnitResolver::new(StepSectionView::new(entities, index));
        let mut contexts = HashMap::<u64, RepresentationLengthContext>::new();
        let mut uncertainties = HashMap::<u64, f64>::new();
        let mut items = HashMap::<u64, Result<f64, String>>::new();
        let mut angles = HashMap::<u64, Result<Option<f64>, String>>::new();
        for entity in entities.iter() {
            let Some((represented_items, context)) = representation_items_and_context_iter(entity)
            else {
                continue;
            };
            let context = contexts
                .entry(context)
                .or_insert_with(|| RepresentationLengthContext {
                    scale_mm: required_length_scale(context, &mut resolver)
                        .map_err(|error| error.to_string()),
                    uncertainty_mm: context_uncertainty_mm(context, &mut resolver),
                    angle_rad: representation_unit_scale(
                        context,
                        &mut resolver,
                        MeasureKind::PlaneAngle,
                    )
                    .map_err(|error| error.to_string()),
                });
            let scale = &context.scale_mm;
            for id in represented_items {
                angles
                    .entry(id)
                    .and_modify(|previous| match (&*previous, &context.angle_rad) {
                        (Ok(a), Ok(b)) if a.map(f64::to_bits) != b.map(f64::to_bits) => {
                            *previous = Err(format!(
                                "item #{id} has conflicting plane angle unit contexts"
                            ));
                        }
                        (_, Err(detail)) => *previous = Err(detail.clone()),
                        _ => {}
                    })
                    .or_insert_with(|| context.angle_rad.clone());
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
            contexts,
            items,
            uncertainties,
            angles,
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

    /// Resolve a source representation's geometric units. Angular measures
    /// are always converted to radians; authored-coordinate audits retain
    /// the original Cartesian length scale only.
    ///
    /// # Errors
    /// Invalid or conflicting length/plane-angle declarations are errors.
    pub fn model_space(&self, item: u64) -> Result<StepModelSpace, LoadError> {
        let scale = self.scale_mm(item)?;
        let space = StepModelSpace::new(scale).ok_or("invalid source length conversion")?;
        self.angular_context(item, space)
    }

    /// Apply only the source angular context to an explicit length policy.
    ///
    /// # Errors
    /// Invalid or conflicting angular declarations are errors.
    pub(super) fn angular_context(
        &self,
        item: u64,
        space: StepModelSpace,
    ) -> Result<StepModelSpace, LoadError> {
        let angle = match self.angles.get(&item) {
            Some(Ok(angle)) => *angle,
            Some(Err(detail)) => return Err(detail.clone().into()),
            None => None,
        };
        Ok(space.with_plane_angle_scale(angle))
    }

    /// Return the already-resolved scale of a representation context.
    ///
    /// # Errors
    /// The representation context is absent or has invalid units.
    pub fn context_scale_mm(&self, context: u64) -> Result<f64, LoadError> {
        match self.contexts.get(&context).map(|entry| &entry.scale_mm) {
            Some(Ok(scale)) => Ok(*scale),
            Some(Err(detail)) => Err(detail.clone().into()),
            None => Err(format!("context #{context} has no resolved length unit").into()),
        }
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
    fn resolves_angular_conversion_chains_without_guessing_from_magnitude() -> Result<()> {
        let data = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
\
                    #2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
\
                    #3=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#2);
\
                    #4=(CONVERSION_BASED_UNIT('not a semantic name',#3) NAMED_UNIT(*) PLANE_ANGLE_UNIT());
\
                    #5=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT(.MILLI.,.RADIAN.));
\
                    #6=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#4)) REPRESENTATION_CONTEXT('',''));
\
                    #7=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) REPRESENTATION_CONTEXT('',''));
\
                    #8=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));
\
                    #9=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#4)) REPRESENTATION_CONTEXT('',''));
\
                    #10=MANIFOLD_SOLID_BREP('',#20);
\
                    #11=SHAPE_REPRESENTATION('',(#10),#6);
\
                    #12=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(2.),#13);
\
                    #13=(CONVERSION_BASED_UNIT('cycle',#12) NAMED_UNIT(*) PLANE_ANGLE_UNIT());";
        let exchange = parse_units(data)?;
        let section = exchange.data.first().context("missing DATA section")?;
        let index = build_index(&section.entities);
        let view = StepSectionView::new(&section.entities, &index);
        let units = SourceLengthUnits::new(&section.entities, &index);
        let space = units.model_space(10)?;
        assert!(
            (space.angle_rad(0.5).context("degree measure")? - 0.5_f64.to_radians()).abs() < 1e-14
        );
        assert!(
            (space.angle_rad(45.).context("degree measure")? - std::f64::consts::FRAC_PI_4).abs()
                < 1e-14
        );
        assert_eq!(representation_plane_angle_scale_rad(7, &view)?, Some(1.));
        assert_eq!(representation_plane_angle_scale_rad(8, &view)?, None);
        assert!(representation_plane_angle_scale_rad(9, &view).is_err());
        assert_eq!(plane_angle_unit_scale_rad(5, &view), Some(0.001));
        assert_eq!(plane_angle_unit_scale_rad(13, &view), None);
        let conflict = parse_units(&format!("{data} #14=SHAPE_REPRESENTATION('',(#10),#7);"))?;
        let section = conflict.data.first().context("DATA")?;
        let units = SourceLengthUnits::new(&section.entities, &build_index(&section.entities));
        assert!(units.model_space(10).is_err());
        Ok(())
    }

    #[test]
    fn external_measure_facets_and_representation_units_share_inherited_slots() -> Result<()> {
        let data = "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\
                    #2=(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1));\
                    #3=(CONVERSION_BASED_UNIT('inch',#2) LENGTH_UNIT() NAMED_UNIT(*));\
                    #4=(GLOBAL_UNIT_ASSIGNED_CONTEXT((#3)) REPRESENTATION_CONTEXT('',''));\
                    #5=(REPRESENTATION('',(#6),#4) SHAPE_REPRESENTATION());\
                    #6=MANIFOLD_SOLID_BREP('',#20);";
        let exchange = parse_units(data)?;
        let section = exchange.data.first().context("missing DATA section")?;
        let index = build_index(&section.entities);
        let view = StepSectionView::new(&section.entities, &index);
        assert_eq!(length_unit_scale_mm(3, &view), Some(25.4));
        assert_eq!(
            SourceLengthUnits::new(&section.entities, &index).scale_mm(6)?,
            25.4
        );
        Ok(())
    }

    #[test]
    fn shared_conversion_suffixes_and_uncertainty_keep_their_physical_meaning() -> Result<()> {
        let exchange = parse_units(
            "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\
             #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\
             #3=(CONVERSION_BASED_UNIT('inch',#2) LENGTH_UNIT() NAMED_UNIT(*));\
             #4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(12.),#3);\
             #5=(CONVERSION_BASED_UNIT('foot',#4) LENGTH_UNIT() NAMED_UNIT(*));\
             #6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.01),#3,'distance_accuracy','');\
             #7=(GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#3)) REPRESENTATION_CONTEXT('',''));\
             #8=(GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#5)) REPRESENTATION_CONTEXT('',''));\
             #9=SHAPE_REPRESENTATION('',(#11),#7);\
             #10=SHAPE_REPRESENTATION('',(#12),#8);",
        )?;
        let section = exchange.data.first().context("missing DATA section")?;
        let units = SourceLengthUnits::new(&section.entities, &build_index(&section.entities));
        assert_eq!(units.scale_mm(11)?, 25.4);
        assert_eq!(units.scale_mm(12)?, 12. * 25.4);
        assert_eq!(
            units.declared_uncertainties_mm().get(&11),
            Some(&(0.01 * 25.4))
        );
        assert_eq!(
            units.declared_uncertainties_mm().get(&12),
            Some(&(0.01 * 25.4))
        );
        Ok(())
    }

    #[test]
    fn malformed_or_ambiguous_unit_facets_cannot_hide_behind_valid_units() -> Result<()> {
        let exchange = parse_units(
            "#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\
             #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\
             #3=(CONVERSION_BASED_UNIT('inch',#2) LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($));\
             #4=(CONVERSION_BASED_UNIT('inch',#2) LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\
             #5=(LENGTH_UNIT(42) NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\
             #6=(LENGTH_UNIT() LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\
             #7=(GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#5)) REPRESENTATION_CONTEXT('',''));\
             #8=(GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#6)) REPRESENTATION_CONTEXT('',''));",
        )?;
        let section = exchange.data.first().context("missing DATA section")?;
        let index = build_index(&section.entities);
        let view = StepSectionView::new(&section.entities, &index);
        for id in [3, 4, 5, 6] {
            assert_eq!(length_unit_scale_mm(id, &view), None, "unit #{id}");
        }
        for id in [7, 8] {
            assert!(
                representation_length_scale_mm(id, &view).is_err(),
                "context #{id}"
            );
        }
        Ok(())
    }

    #[test]
    fn typed_cone_uses_context_even_for_small_degree_angles() -> Result<()> {
        use crate::step::load::Table;
        use monstertruck_geometry::prelude::ParametricSurface;
        use step_p21::tables::IntoOwned;
        let exchange = parse_units(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));
\
             #2=DIRECTION('',(0.,0.,1.));
\
             #3=DIRECTION('',(1.,0.,0.));
\
             #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
\
             #5=CONICAL_SURFACE('',#4,2.,0.5);
\
             #6=ADVANCED_FACE('',(),#5,.T.);",
        )?;
        let section = exchange.data.first().context("missing DATA section")?;
        let table = Table::from_data_section(section);
        let face = table.face_surface.get(&6).context("face")?;
        let source = face.face_geometry.clone().into_owned(&table)?;
        let degrees = StepModelSpace::AUTHORED.with_plane_angle_scale(Some(1_f64.to_radians()));
        let surface = source
            .to_surface(degrees)
            .map_err(|error| anyhow::anyhow!("{error}"))?;
        let p = surface.evaluate(0., 1.);
        assert!((p.x.hypot(p.y) - (2. + 0.5_f64.to_radians().tan())).abs() < 1e-12);
        let radians = source
            .to_surface(StepModelSpace::AUTHORED)
            .map_err(|error| anyhow::anyhow!("{error}"))?;
        let p = radians.evaluate(0., 1.);
        assert!((p.x.hypot(p.y) - (2. + 0.5_f64.tan())).abs() < 1e-12);
        assert!(
            source
                .to_surface(StepModelSpace::AUTHORED.with_plane_angle_scale(None))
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
