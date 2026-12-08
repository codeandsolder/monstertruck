//! One parsed STEP exchange with a single typed resolver per DATA section.
//!
//! Import conversion is cached by source-solid ID: topology inspection and
//! editing use the same stable-ID-bearing import, but edits operate on a clone.
//! Neither the original entity graph nor the original imported solid is mutated.

use super::{
    LoadError, StepModelSpace, StepSolidImport, Table,
    convert::StepCompressedTrimmedSolid,
    source::{StepSection, build_index},
    units::SourceLengthUnits,
};
use std::borrow::Cow;
use std::collections::HashMap;
use std::sync::OnceLock;
use step_p21::ast::Exchange;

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
        let (text, input_encoding) = decode_step_input(input);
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

/// Decode STEP input without rewriting geometric coordinates.
///
/// Part 21 geometry is ASCII; byte-encoding differences occur in metadata.
/// A non-UTF8/GBK byte sequence is preserved as ISO-8859-1 so loading does
/// not fail solely because the exporter emitted legacy name strings.
#[must_use = "The decoded STEP text and its encoding are returned together for parsing."]
pub fn decode_step_input(input: &[u8]) -> (Cow<'_, str>, &'static str) {
    if let Ok(text) = std::str::from_utf8(input) {
        return (Cow::Borrowed(text), "utf-8");
    }
    let (decoded, _, had_errors) = encoding_rs::GBK.decode(input);
    if !had_errors {
        return (decoded, "gbk");
    }
    (
        Cow::Owned(input.iter().map(|&byte| char::from(byte)).collect()),
        "iso-8859-1",
    )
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

/// Parsed STEP records, typed entity references and lazily imported B-reps,
/// scoped independently to each DATA section.
#[derive(Debug)]
pub struct ResolvedStepDocument {
    exchange: Exchange,
    coordinates: StepCoordinateSpace,
    units: Vec<SourceLengthUnits>,
    indexes: Vec<HashMap<u64, usize>>,
    tables: Vec<Table>,
    imports: Vec<HashMap<u64, CachedImport>>,
}

impl ResolvedStepDocument {
    /// Resolve every DATA section exactly once.
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub fn from_exchange(exchange: Exchange, coordinates: StepCoordinateSpace) -> Self {
        let indexes: Vec<_> = exchange
            .data
            .iter()
            .map(|section| build_index(&section.entities))
            .collect();
        let units = exchange
            .data
            .iter()
            .zip(&indexes)
            .map(|(section, index)| SourceLengthUnits::new(&section.entities, index))
            .collect();
        let tables: Vec<Table> = exchange.data.iter().map(Table::from_data_section).collect();
        let imports = tables
            .iter()
            .map(|table| {
                table
                    .manifold_solid_brep
                    .keys()
                    .map(|&id| (id, OnceLock::new()))
                    .collect()
            })
            .collect();
        Self {
            exchange,
            coordinates,
            units,
            indexes,
            tables,
            imports,
        }
    }

    /// The original STEP AST, including its DATA-section namespaces.
    #[must_use = "The exchange accessor exposes its value only through the returned reference."]
    pub const fn exchange(&self) -> &Exchange { &self.exchange }

    /// Borrow an indexed source section without rebuilding the record lookup.
    #[must_use = "The source section retains authored entity identities."]
    pub fn source_section(&self, data_section: usize) -> Option<StepSection<'_>> {
        Some(StepSection::new(
            data_section,
            &self.exchange.data.get(data_section)?.entities,
            self.indexes.get(data_section)?,
        ))
    }

    /// The typed resolver for one DATA section, if present.
    #[must_use = "The optional table outcome must be inspected to distinguish a value from absence."]
    pub fn table(&self, data_section: usize) -> Option<&Table> { self.tables.get(data_section) }

    /// Resolve a representation's declared physical length scale.
    ///
    /// # Errors
    /// The representation, its context, or its length unit is unresolved.
    pub fn representation_scale_mm(
        &self,
        section: usize,
        representation: u64,
    ) -> Result<f64, LoadError> {
        use super::{Name, PlaceHolder};
        let table = self.table(section).ok_or("missing assembly DATA section")?;
        let representation = table
            .shape_representation
            .get(&representation)
            .ok_or("missing assembly representation")?;
        let PlaceHolder::Ref(Name::Entity(context)) = &representation.context_of_items else {
            return Err("assembly representation lacks a referenced context".into());
        };
        self.units
            .get(section)
            .ok_or("missing assembly unit index")?
            .context_scale_mm(*context)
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
        use super::{SquareMatrix, convert::NodeMatrix};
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
        self.units
            .get(data_section)
            .ok_or_else(|| LoadError::Conversion(format!("missing DATA section {data_section}")))?
            .scale_mm(solid_id)
    }

    /// Author-declared length uncertainty in millimetres, independent of
    /// the selected model-space policy or any application fitting allowance.
    #[must_use = "Use the physical source precision when choosing a recovery budget."]
    pub fn source_uncertainty_mm(&self, data_section: usize, solid_id: u64) -> Option<f64> {
        self.units
            .get(data_section)?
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
            .units
            .get(data_section)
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
            .tables
            .get(data_section)
            .ok_or_else(|| LoadError::Conversion(format!("missing DATA section {data_section}")))?;
        let solid = table.manifold_solid_brep.get(&solid_id).ok_or_else(|| {
            LoadError::Conversion(format!(
                "missing solid #{solid_id} in DATA section {data_section}"
            ))
        })?;
        let slot = self.imports[data_section].get(&solid_id).ok_or_else(|| {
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
    pub const fn len(&self) -> usize { self.tables.len() }

    /// Whether the document contains no DATA sections.
    #[must_use = "The boolean result of `is_empty` must be observed to use the predicate."]
    pub const fn is_empty(&self) -> bool { self.tables.is_empty() }
}

impl AsRef<Exchange> for ResolvedStepDocument {
    fn as_ref(&self) -> &Exchange { self.exchange() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use step_p21::parser::parse;

    #[test]
    fn shared_input_decoding_retains_utf8_and_gbk_labels() {
        let (utf8, label) = decode_step_input("STEP ü".as_bytes());
        assert_eq!(label, "utf-8");
        assert_eq!(utf8, "STEP ü");
        let (gbk, label) = decode_step_input(&[b'S', b'T', b'E', b'P', b' ', 0xD6, 0xD0]);
        assert_eq!(label, "gbk");
        assert_eq!(gbk, "STEP 中");
    }

    #[test]
    fn invalid_gbk_does_not_refuse_valid_ascii_geometry() {
        let (decoded, label) = decode_step_input(&[b'A', b' ', 0x81]);
        assert_eq!(label, "iso-8859-1");
        assert_eq!(decoded, "A \u{0081}");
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
