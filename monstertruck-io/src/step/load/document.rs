//! One parsed STEP exchange with a single typed resolver per DATA section.
//!
//! Import conversion is cached by source-solid ID: topology inspection and
//! editing use the same stable-ID-bearing import, but edits operate on a clone.
//! Neither the original entity graph nor the original imported solid is mutated.

use super::{
    LoadError, StepModelSpace, StepSolidImport, Table, convert::StepCompressedTrimmedSolid,
    units::SourceLengthUnits,
};
use std::collections::HashMap;
use std::sync::OnceLock;
use step_p21::{
    ast::{EntityInstance, Exchange},
    source::{IndexedExchange, StepSection},
};

type CachedImport = OnceLock<Result<StepSolidImport<StepCompressedTrimmedSolid>, String>>;

/// One decoded STEP source with its parsed Part 21 exchange and encoding label.
///
/// All CAD consumers use this byte-decoding entry point. Valid UTF-8 is
/// borrowed; raw GBK exported by East Asian CAD tools is decoded exactly; other
/// eight-bit inputs retain their bytes via ISO-8859-1 rather than rejecting
/// otherwise valid ASCII geometry because of presentation metadata.
#[derive(Debug)]
pub struct ParsedStepSource {
    /// The original STEP exchange (unresolved until explicitly requested).
    pub exchange: Exchange,
    /// Encoding used for the original bytes.
    pub input_encoding: &'static str,
}

impl ParsedStepSource {
    /// Decode and parse a STEP source once, retaining all DATA sections.
    ///
    /// # Errors
    /// Returns a Part 21 parser error for a structurally invalid exchange.
    pub fn parse(input: &[u8]) -> Result<Self, LoadError> {
        let (text, input_encoding) = step_p21::encoding::decode_legacy_cad_input(input);
        let exchange = step_p21::parser::parse(&text)?;
        Ok(Self {
            exchange,
            input_encoding,
        })
    }

    /// Consume the parsed exchange and build a typed CAD source document.
    #[must_use = "The resolved typed STEP document is returned; the parsed exchange is consumed."]
    pub fn resolve(self, coordinates: StepCoordinateSpace) -> ResolvedStepDocument {
        ResolvedStepDocument::from_exchange(self.exchange, coordinates)
    }
}

/// Coordinate policy of one immutable resolved source document.
/// Imports cached under different policies cannot be mixed accidentally.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepCoordinateSpace {
    /// Preserve the source lengths for explicitly authored-coordinate audits.
    Authored,
    /// Resolve each solid's representation unit and import in millimetres.
    Millimetres,
}

/// Parsed STEP records, lazily resolved typed entities and lazily imported
/// B-reps, scoped independently to each DATA section.
#[derive(Debug)]
pub struct ResolvedStepDocument {
    source: IndexedExchange,
    coordinates: StepCoordinateSpace,
    sections: Vec<CadSectionCache>,
}

#[derive(Debug, Default)]
struct CadSectionCache {
    units: OnceLock<SourceLengthUnits>,
    table: OnceLock<Table>,
    imports: OnceLock<HashMap<u64, CachedImport>>,
}

/// Borrowed CAD evidence for a DATA section. Physical units are resolved only
/// by consumers that request them; the source index belongs to the parser.
pub struct IndexedCadSection<'a> {
    /// Authored entity records in original order.
    pub entities: &'a [EntityInstance],
    /// Local entity ID to original record ordinal.
    pub index: &'a HashMap<u64, usize>,
    cache: &'a CadSectionCache,
}

impl<'a> IndexedCadSection<'a> {
    /// Resolve and reuse the section's representation length and angle units.
    #[must_use = "The source unit context is borrowed for geometric analysis."]
    pub fn units(&self) -> &'a SourceLengthUnits {
        self.cache
            .units
            .get_or_init(|| SourceLengthUnits::new(self.entities, self.index))
    }
}

impl ResolvedStepDocument {
    /// Take ownership of the exchange without constructing any typed tables,
    /// indexes, unit contexts or native solid caches.
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn from_exchange(exchange: Exchange, coordinates: StepCoordinateSpace) -> Self {
        let sections = (0..exchange.data.len())
            .map(|_| CadSectionCache::default())
            .collect();
        Self {
            source: IndexedExchange::new(exchange),
            coordinates,
            sections,
        }
    }

    /// The original STEP AST, including its DATA-section namespaces.
    #[must_use = "The exchange accessor exposes its value only through the returned reference."]
    pub const fn exchange(&self) -> &Exchange { self.source.exchange() }

    /// Borrow an indexed source section without rebuilding the record lookup.
    #[must_use = "The source section retains authored entity identities."]
    pub fn source_section(&self, data_section: usize) -> Option<StepSection<'_>> {
        self.source.section(data_section)
    }

    /// Borrow the common indexed CAD source evidence for one DATA section.
    #[must_use = "The section evidence retains authored identities and physical units."]
    pub fn indexed_section(&self, section: usize) -> Option<IndexedCadSection<'_>> {
        Some(IndexedCadSection {
            entities: &self.exchange().data.get(section)?.entities,
            index: self.source.index(section)?,
            cache: self.sections.get(section)?,
        })
    }

    /// Iterate indexed CAD sections in authored order without constructing tables.
    pub fn indexed_sections(&self) -> impl Iterator<Item = IndexedCadSection<'_>> {
        self.source
            .indexed_sections()
            .zip(&self.sections)
            .map(|((data, index), cache)| IndexedCadSection {
                entities: &data.entities,
                index,
                cache,
            })
    }

    /// Resolve and reuse the typed table only for the requested DATA section.
    #[must_use = "The optional table outcome must be inspected to distinguish a value from absence."]
    pub fn table(&self, data_section: usize) -> Option<&Table> {
        let data = self.exchange().data.get(data_section)?;
        let cache = self.sections.get(data_section)?;
        Some(cache.table.get_or_init(|| Table::from_data_section(data)))
    }

    /// Resolve a representation's declared physical length scale.
    ///
    /// # Errors
    /// The representation, its context, or its length unit is unresolved.
    pub fn representation_scale_mm(
        &self,
        section: usize,
        representation: u64,
    ) -> Result<f64, LoadError> {
        let source = self
            .indexed_section(section)
            .ok_or("missing assembly DATA section")?;
        let representation =
            step_p21::graph::indexed_entity(representation, source.entities, source.index)
                .ok_or("missing assembly representation")?;
        let (_, context) = super::source::representation_items_and_context_iter(representation)
            .ok_or("assembly representation lacks a valid referenced context")?;
        source.units().context_scale_mm(context)
    }

    /// Convert a loaded child-to-parent assembly placement to millimetres.
    ///
    /// # Errors
    /// Missing units or invalid placement frames.
    pub fn physical_placement(
        &self,
        section: usize,
        matrix: &super::convert::NodeMatrix,
    ) -> Result<super::Matrix4, LoadError> {
        use super::convert::NodeMatrix;
        match matrix {
            NodeMatrix::Identity => Ok(super::Matrix4::identity()),
            NodeMatrix::Transform(placement) => {
                let [first, second] = placement.representations;
                let space = |id| {
                    StepModelSpace::new(self.representation_scale_mm(section, id)?)
                        .ok_or_else(|| LoadError::from("invalid representation scale"))
                };
                Ok(placement.matrix_in_spaces([space(first)?, space(second)?])?)
            }
        }
    }

    /// The physical scale of the authored solid, in millimetres per source unit.
    ///
    /// # Errors
    /// The DATA section or the solid's length context is missing or ambiguous.
    pub fn source_length_scale_mm(
        &self,
        data_section: usize,
        solid_id: u64,
    ) -> Result<f64, LoadError> {
        self.indexed_section(data_section)
            .map(|section| section.units())
            .ok_or_else(|| LoadError::Conversion(format!("missing DATA section {data_section}")))?
            .scale_mm(solid_id)
    }

    /// Author-declared length uncertainty in millimetres, independent of
    /// the selected model-space policy or any application fitting allowance.
    #[must_use = "Use the physical source precision when choosing a recovery budget."]
    pub fn source_uncertainty_mm(&self, data_section: usize, solid_id: u64) -> Option<f64> {
        self.indexed_section(data_section)
            .map(|section| section.units())?
            .declared_uncertainties_mm()
            .get(&solid_id)
            .copied()
    }

    /// The model-space conversion used for this solid by the immutable import cache.
    ///
    /// # Errors
    /// Physical import requires a valid, unambiguous representation length scale.
    pub fn model_space(
        &self,
        data_section: usize,
        solid_id: u64,
    ) -> Result<StepModelSpace, LoadError> {
        let units = self
            .indexed_section(data_section)
            .map(|section| section.units())
            .ok_or_else(|| LoadError::Conversion(format!("missing DATA section {data_section}")))?;
        match self.coordinates {
            StepCoordinateSpace::Authored => {
                units.angular_context(solid_id, StepModelSpace::AUTHORED)
            }
            StepCoordinateSpace::Millimetres => units.model_space(solid_id),
        }
    }

    /// Import a source solid at most once, keeping its retained stable IDs and
    /// load-loss report available to all later read-only or editing operations.
    ///
    /// The import is immutable; callers that apply topology patches must clone
    /// its solid and never edit the cached original.
    ///
    /// # Errors
    /// Returns an error if the source solid is unavailable or its exact trimmed
    /// topology cannot be constructed. Conversion failures are cached as well.
    pub fn import_solid(
        &self,
        data_section: usize,
        solid_id: u64,
    ) -> Result<&StepSolidImport<StepCompressedTrimmedSolid>, LoadError> {
        let table = self
            .table(data_section)
            .ok_or_else(|| LoadError::Conversion(format!("missing DATA section {data_section}")))?;
        let solid = table.manifold_solid_brep.get(&solid_id).ok_or_else(|| {
            LoadError::Conversion(format!(
                "missing solid #{solid_id} in DATA section {data_section}"
            ))
        })?;
        let cache = self
            .sections
            .get(data_section)
            .ok_or_else(|| LoadError::Conversion(format!("missing DATA section {data_section}")))?;
        let slots = cache.imports.get_or_init(|| {
            table
                .manifold_solid_brep
                .keys()
                .map(|&id| (id, OnceLock::new()))
                .collect()
        });
        let slot = slots.get(&solid_id).ok_or_else(|| {
            LoadError::Conversion(format!(
                "missing import cache for solid #{solid_id} in DATA section {data_section}"
            ))
        })?;
        match slot.get_or_init(|| {
            let space = self
                .model_space(data_section, solid_id)
                .map_err(|error| error.to_string())?;
            table
                .to_compressed_trimmed_solid_import(solid, space)
                .map_err(|error| error.to_string())
        }) {
            Ok(import) => Ok(import),
            Err(detail) => Err(LoadError::Conversion(detail.clone())),
        }
    }

    /// Number of resolved STEP DATA sections.
    #[must_use = "The computed len quantity is reported through this return value."]
    pub const fn len(&self) -> usize { self.sections.len() }

    /// Whether the document contains no DATA sections.
    #[must_use = "The boolean result of `is_empty` must be observed to use the predicate."]
    pub const fn is_empty(&self) -> bool { self.sections.is_empty() }
}

impl AsRef<Exchange> for ResolvedStepDocument {
    fn as_ref(&self) -> &Exchange { self.exchange() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use step_p21::parser::parse;

    #[test]
    fn source_only_queries_do_not_hydrate_typed_tables() -> anyhow::Result<()> {
        let text = "ISO-10303-21;HEADER;FILE_SCHEMA(('X'));ENDSEC;DATA;#1=CARTESIAN_POINT('',(1.,2.,3.));ENDSEC;DATA;#1=CARTESIAN_POINT('',(4.,5.,6.));ENDSEC;END-ISO-10303-21;";
        let document =
            ResolvedStepDocument::from_exchange(parse(text)?, StepCoordinateSpace::Authored);
        let source = document
            .source_section(1)
            .ok_or_else(|| anyhow::anyhow!("source section missing"))?;
        assert_eq!(
            source.entity(1).map(|entity| entity.source().data_section),
            Some(1)
        );
        assert!(
            document
                .sections
                .iter()
                .all(|section| section.table.get().is_none())
        );
        let table = document
            .table(1)
            .ok_or_else(|| anyhow::anyhow!("typed section missing"))?;
        assert!(table.cartesian_point.contains_key(&1));
        assert!(document.sections[0].table.get().is_none());
        assert!(std::ptr::eq(
            table,
            document
                .table(1)
                .ok_or_else(|| anyhow::anyhow!("cached table missing"))?
        ));
        Ok(())
    }

    #[test]
    fn representation_scale_is_resolved_without_hydrating_geometry() -> anyhow::Result<()> {
        let text = "ISO-10303-21;HEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;\
            #1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.));\
            #2=(GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));\
            #3=SHAPE_REPRESENTATION('',(#4),#2);\
            #4=CARTESIAN_POINT('malformed geometry');\
            #5=(REPRESENTATION('',(#4),#2) SHAPE_REPRESENTATION());\
            #6=UNKNOWN_REPRESENTATION('',(#4),#2);\
            #7=SHAPE_REPRESENTATION('',(42),#2);\
            ENDSEC;END-ISO-10303-21;";
        let document =
            ResolvedStepDocument::from_exchange(parse(text)?, StepCoordinateSpace::Millimetres);
        for id in [3, 5] {
            assert_eq!(document.representation_scale_mm(0, id)?, 10.);
        }
        for id in [4, 6, 7] {
            assert!(document.representation_scale_mm(0, id).is_err());
        }
        assert!(document.sections[0].table.get().is_none());
        Ok(())
    }

    #[test]
    fn section_local_namespaces_are_independent() {
        let text = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('x'),'1');\nFILE_NAME('a','b',(''),(''),'x','y','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(1.,2.,3.));\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(4.,5.,6.));\nENDSEC;\nEND-ISO-10303-21;";
        let document = ResolvedStepDocument::from_exchange(
            parse(text).unwrap(),
            StepCoordinateSpace::Authored,
        );
        assert_eq!(document.len(), 2);
        assert_eq!(document.exchange().data.len(), 2);
        assert!(document.table(0).unwrap().cartesian_point.contains_key(&1));
        assert!(document.table(1).unwrap().cartesian_point.contains_key(&1));
        assert!(document.table(2).is_none());
    }

    #[test]
    fn physical_document_import_uses_declared_scale_and_caches_provenance() -> anyhow::Result<()> {
        use step_p21::ast::{EntityInstance, Parameter};
        let source = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../resources/step/occt-cube.step"
        ));
        let mut exchange = parse(source)?;
        let section = exchange
            .data
            .first_mut()
            .ok_or_else(|| anyhow::anyhow!("source section"))?;
        let mut changed = 0;
        for entity in &mut section.entities {
            let EntityInstance::Complex { subsuper, .. } = entity else {
                continue;
            };
            if !subsuper.0.iter().any(|record| record.name == "LENGTH_UNIT") {
                continue;
            }
            for record in &mut subsuper.0 {
                if record.name != "SI_UNIT" {
                    continue;
                }
                let Parameter::List(params) = &mut record.parameter else {
                    continue;
                };
                if let [prefix, Parameter::Enumeration(name)] = params.as_mut_slice()
                    && name.as_str() == "METRE"
                {
                    *prefix = Parameter::Enumeration("CENTI".into());
                    changed += 1;
                }
            }
        }
        assert!(changed > 0);
        let authored =
            ResolvedStepDocument::from_exchange(exchange.clone(), StepCoordinateSpace::Authored);
        let physical =
            ResolvedStepDocument::from_exchange(exchange, StepCoordinateSpace::Millimetres);
        let id = *physical
            .table(0)
            .and_then(|table| table.manifold_solid_brep.keys().next())
            .ok_or_else(|| anyhow::anyhow!("source solid"))?;
        assert_eq!(physical.source_length_scale_mm(0, id)?, 10.0);
        assert_eq!(physical.source_uncertainty_mm(0, id), Some(1.0e-6));
        assert_eq!(physical.model_space(0, id)?.scale(), 10.0);
        let original = authored.import_solid(0, id)?;
        let normalized = physical.import_solid(0, id)?;
        assert!(std::ptr::eq(normalized, physical.import_solid(0, id)?));
        assert_eq!(original.provenance, normalized.provenance);
        for (a, b) in original
            .solid
            .boundaries
            .iter()
            .zip(&normalized.solid.boundaries)
        {
            assert_eq!(a.vertices.len(), b.vertices.len());
            for (&p, &q) in a.vertices.iter().zip(&b.vertices) {
                use crate::step::load::step_geometry::MetricSpace;
                assert!(physical.model_space(0, id)?.point(p).distance(q) <= 1e-8);
            }
        }
        assert!(physical.model_space(0, u64::MAX).is_err());
        Ok(())
    }

    #[test]
    fn one_import_is_reused_without_changing_stable_identity() {
        let source = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../resources/step/occt-cube.step",
        ));
        let document = ResolvedStepDocument::from_exchange(
            parse(source).unwrap(),
            StepCoordinateSpace::Millimetres,
        );
        let solid_id = *document
            .table(0)
            .unwrap()
            .manifold_solid_brep
            .keys()
            .next()
            .unwrap();
        let first = document.import_solid(0, solid_id).unwrap();
        let second = document.import_solid(0, solid_id).unwrap();
        assert!(std::ptr::eq(first, second));
        assert_eq!(first.provenance, second.provenance);
        assert!(document.import_solid(1, solid_id).is_err());
    }
}
