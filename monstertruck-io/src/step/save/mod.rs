use std::fmt::{Debug, Display, Formatter, Result};

use jiff::{Timestamp, tz::TimeZone};

use monstertruck_core::{cgmath64::Matrix3, tolerance::DEFAULT_NUMERICAL_TOLERANCES};
use monstertruck_topology::compress::{
    CompressedEdge, CompressedEdgeIndex, CompressedEdgeUse, CompressedShell, CompressedSolid,
    CompressedTrimmedShell, CompressedTrimmedSolid,
};

use self::topology::PreStepModel;

const ERR: Result = Err(std::fmt::Error);

pub use monstertruck_derive::{StepFormat, StepLength};

/// Serialization of authored Part 21 records.
pub mod source_text;

/// display boolean number to step file
#[derive(Clone, Copy, Debug)]
pub struct BooleanDisplay(pub bool);

impl Display for BooleanDisplay {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        if self.0 {
            f.write_str(".T.")
        } else {
            f.write_str(".F.")
        }
    }
}

/// A STEP REAL literal that round-trips every finite binary64 value.
///
/// Scientific notation is a presentation choice only: it never reduces the
/// number of significant digits. STEP requires an uppercase exponent and
/// a decimal point even when a mantissa is integral.
#[derive(Clone, Copy, Debug)]
pub struct FloatDisplay(pub f64);

impl Display for FloatDisplay {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        const SCIENTIFIC_NOTATION_BELOW: f64 = 0.01;
        let Self(x) = *self;
        let text = if x != 0.0 && x.abs() < SCIENTIFIC_NOTATION_BELOW {
            format!("{x:E}")
        } else {
            format!("{x:?}")
        };
        let Some((mantissa, exponent)) = text.split_once(['E', 'e']) else {
            return f.write_str(&text);
        };
        f.write_str(mantissa)?;
        if !mantissa.contains('.') {
            f.write_str(".0")?;
        }
        f.write_fmt(format_args!("E{exponent}"))
    }
}

#[cfg(test)]
mod real_format_tests {
    use super::FloatDisplay;

    #[test]
    fn step_real_roundtrips_binary64_without_losing_small_coordinates() {
        let test = |value: f64| {
            let text = FloatDisplay(value).to_string();
            assert!(text.contains('.') && !text.contains('e'), "{text}");
            assert_eq!(
                text.parse::<f64>().expect("STEP REAL").to_bits(),
                value.to_bits(),
                "{value:?} -> {text}"
            );
        };
        for value in [
            0.,
            -0.,
            1.,
            -1.,
            0.009_876_543_210_987_654,
            -0.001_234_567_890_123_456_7,
            1e-6,
            5e-4,
            f64::MIN_POSITIVE,
            f64::from_bits(1),
            f64::MAX,
            f64::MIN,
        ] {
            test(value);
        }
        // Deterministic bit-pattern coverage spans subnormals, tiny/huge
        // exponents, both signs, and arbitrary significands.
        let mut bits = 0x1234_5678_9abc_def0_u64;
        for _ in 0..10_000 {
            bits = bits.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let value = f64::from_bits(bits);
            if value.is_finite() {
                test(value);
            }
        }
    }
}

/// display step slice
/// # Examples
/// ```
/// use monstertruck_io::step::save::SliceDisplay;
/// let slice = &[1.0, 2.0, 3.0, 4.0];
/// let display = SliceDisplay(slice);
/// let step_string = display.to_string();
/// assert_eq!(step_string, "(1.0, 2.0, 3.0, 4.0)");
/// ```
#[derive(Clone, Debug)]
pub struct SliceDisplay<'a, T>(pub &'a [T]);

impl Display for SliceDisplay<'_, f64> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_str("(")?;
        self.0.iter().enumerate().try_for_each(|(i, x)| {
            if i != 0 {
                f.write_str(", ")?;
            }
            Display::fmt(&FloatDisplay(*x), f)
        })?;
        f.write_str(")")
    }
}

impl Display for SliceDisplay<'_, usize> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_str("(")?;
        self.0.iter().enumerate().try_for_each(|(i, x)| {
            if i != 0 {
                f.write_str(", ")?;
            }
            Display::fmt(x, f)
        })?;
        f.write_str(")")
    }
}

impl Display for SliceDisplay<'_, String> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_str("(")?;
        self.0.iter().enumerate().try_for_each(|(i, x)| {
            if i != 0 {
                f.write_str(", ")?;
            }
            f.write_fmt(format_args!("'{x}'"))
        })?;
        f.write_str(")")
    }
}

impl<'a> Display for SliceDisplay<'a, SliceDisplay<'a, f64>> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_str("(")?;
        self.0.iter().enumerate().try_for_each(|(i, x)| {
            if i != 0 {
                f.write_str(", ")?;
            }
            Display::fmt(x, f)
        })?;
        f.write_str(")")
    }
}

/// display index slice
/// # Examples
/// ```
/// use monstertruck_io::step::save::*;
/// let indices = [1, 10, 100, 1000, 10000];
/// let display = IndexSliceDisplay(indices.into_iter());
/// let step_string = display.to_string();
/// assert_eq!(step_string, "(#1, #10, #100, #1000, #10000)");
/// ```
#[derive(Clone, Debug)]
pub struct IndexSliceDisplay<I>(pub I);

impl<I: Clone + IntoIterator<Item = usize>> Display for IndexSliceDisplay<I> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_str("(")?;
        self.0
            .clone()
            .into_iter()
            .enumerate()
            .try_for_each(|(i, idx)| {
                if i != 0 {
                    f.write_fmt(format_args!(", #{idx}"))
                } else {
                    f.write_fmt(format_args!("#{idx}"))
                }
            })?;
        f.write_str(")")
    }
}

impl<I: Clone + IntoIterator<Item = usize>> Display for SliceDisplay<'_, IndexSliceDisplay<I>> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_str("(")?;
        self.0.iter().enumerate().try_for_each(|(i, x)| {
            if i != 0 {
                f.write_str(", ")?;
            }
            Display::fmt(x, f)
        })?;
        f.write_str(")")
    }
}

/// STEP-exchange-format counterpart to [`std::fmt::Display`].
///
/// Implementors emit their textual STEP encoding into `f` using `idx` as
/// the entity number (`#idx = ...;`). Sub-entities the impl introduces
/// take subsequent indices; their count is reported via [`StepLength`].
pub trait StepFormat {
    /// Write the STEP encoding of `self` rooted at entity index `idx`.
    ///
    /// # Errors
    /// Returns an error if writing the STEP representation fails.
    fn fmt(&self, idx: usize, f: &mut Formatter<'_>) -> Result;

    /// Affine map from this surface's native UV coordinates into the
    /// emitted STEP surface's parameter chart, when they differ.
    fn parameter_space_transform(&self) -> Option<Matrix3> { None }
}

impl<T: StepFormat> StepFormat for &T {
    fn fmt(&self, idx: usize, f: &mut Formatter<'_>) -> Result { StepFormat::fmt(*self, idx, f) }
    fn parameter_space_transform(&self) -> Option<Matrix3> { (*self).parameter_space_transform() }
}

impl<T: StepFormat> StepFormat for Box<T> {
    fn fmt(&self, idx: usize, f: &mut Formatter<'_>) -> Result {
        StepFormat::fmt(self.as_ref(), idx, f)
    }
    fn parameter_space_transform(&self) -> Option<Matrix3> {
        self.as_ref().parameter_space_transform()
    }
}

/// Display struct for outputting some objects to STEP file format.
#[derive(Clone, Debug)]
pub struct StepDisplay<T> {
    entity: T,
    idx: usize,
}

impl<T> Display for SliceDisplay<'_, StepDisplay<T>>
where StepDisplay<T>: Display
{
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        self.0.iter().try_for_each(|x| Display::fmt(x, f))
    }
}

impl<T> StepDisplay<T> {
    /// constructor
    #[inline]
    pub const fn new(entity: T, idx: usize) -> Self { Self { entity, idx } }
    /// return entity
    #[inline]
    pub const fn entity(&self) -> &T { &self.entity }
    /// return index
    #[inline]
    pub const fn index(&self) -> usize { self.idx }
}

impl<T: StepFormat> Display for StepDisplay<T> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result { StepFormat::fmt(&self.entity, self.idx, f) }
}

/// Calculate how many lines are used in outputting an object to a STEP file
pub trait StepLength {
    /// Calculate how many lines are used in outputting an object to a STEP file
    fn step_length(&self) -> usize;
}

impl<T: StepLength> StepLength for &T {
    fn step_length(&self) -> usize { StepLength::step_length(*self) }
}

impl<T: StepLength> StepLength for Box<T> {
    fn step_length(&self) -> usize { self.as_ref().step_length() }
}

/// Constant numbers of lines for outputting an object to a STEP file.
/// `x.step_length() == X::LENGTH` must always hold.
pub trait ConstStepLength: StepLength {
    /// the number of line
    const LENGTH: usize;
}

impl<T: ConstStepLength> ConstStepLength for &T {
    const LENGTH: usize = T::LENGTH;
}

impl<T: ConstStepLength> ConstStepLength for Box<T> {
    const LENGTH: usize = T::LENGTH;
}

macro_rules! impl_const_step_length {
    ($type: ty, $len: expr $(,<$($gen: ident),*>)?) => {
        impl$(<$($gen),*>)? ConstStepLength for $type {
            const LENGTH: usize = $len;
        }
        impl$(<$($gen),*>)? StepLength for $type {
                    fn step_length(&self) -> usize { <Self as ConstStepLength>::LENGTH }
        }
    };
}

/// An exact face-local STEP parameter curve. The support surface may be
/// referenced instead of emitted again when its complete STEP encoding
/// is identical to the adjacent face's carrier.
pub trait StepPcurve: StepFormat + StepLength {
    /// True only when the complete encoded support (including all dependent
    /// entities and its parameterization) matches the supplied encoding.
    fn matches_surface_encoding(&self, encoding: &str) -> bool;

    /// Number of newly emitted entities when referencing a shared parameter
    /// context. A matching support surface can also be referenced.
    fn step_length_with_shared_context(&self, shared_surface: bool) -> usize;

    /// Write this pcurve using the shared parameter-space context and,
    /// if supplied, the existing identically encoded support surface.
    ///
    /// # Errors
    /// Returns an error if writing the STEP representation fails.
    fn fmt_with_shared_context(
        &self,
        idx: usize,
        surface_idx: Option<usize>,
        context_idx: usize,
        formatter: &mut Formatter<'_>,
    ) -> Result;
}

// STEP encoders use consecutive indices relative to their root. Comparing
// complete encodings at the same root proves emitted chart identity, not
// merely spatial support equality or sampled geometric coincidence.
fn canonical_step_encoding(entity: &impl StepFormat) -> Option<String> {
    let mut encoding = String::new();
    std::fmt::write(
        &mut encoding,
        format_args!("{}", StepDisplay::new(entity, 1)),
    )
    .ok()?;
    Some(encoding)
}

/// Additional information for output to `edge_curve`.
pub trait StepCurve {
    /// the parameter `same_sense`.
    fn same_sense(&self) -> bool { true }
}

impl<T: StepCurve> StepCurve for &T {
    fn same_sense(&self) -> bool { (*self).same_sense() }
}

impl<T: StepCurve> StepCurve for Box<T> {
    fn same_sense(&self) -> bool { self.as_ref().same_sense() }
}

/// Additional information for output to `face_surface`.
pub trait StepSurface {
    /// the parameter `same_sense`.
    fn same_sense(&self) -> bool { true }
}

impl<T: StepSurface> StepSurface for &T {
    fn same_sense(&self) -> bool { (*self).same_sense() }
}

impl<T: StepSurface> StepSurface for Box<T> {
    fn same_sense(&self) -> bool { self.as_ref().same_sense() }
}

/// Describe STEP file header
#[derive(Clone, Debug)]
pub struct StepHeaderDescriptor {
    /// file name
    pub file_name: String,
    /// time stamp
    pub time_stamp: String,
    /// authors
    pub authors: Vec<String>,
    /// organization
    pub organization: Vec<String>,
    /// organization system
    pub organization_system: String,
    /// authorization
    pub authorization: String,
}

#[derive(Clone, Debug)]
struct StepHeader {
    file_name: String,
    time_stamp: String,
    authors: Vec<String>,
    organization: Vec<String>,
    origination_system: String,
    authorization: String,
    schema: String,
}

impl Default for StepHeaderDescriptor {
    fn default() -> Self {
        Self {
            file_name: String::default(),
            time_stamp: TimeZone::UTC
                .to_datetime(Timestamp::now())
                .strftime("%Y-%m-%d %H:%M:%S%.f")
                .to_string(),
            authors: Vec::default(),
            organization: Vec::default(),
            organization_system: String::default(),
            authorization: String::default(),
        }
    }
}

impl Display for StepHeader {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        let empty_string = [String::new()];
        f.write_fmt(format_args!(
            "HEADER;
FILE_DESCRIPTION(('Shape Data from monstertruck'), '2;1');
FILE_NAME('{file_name}', '{time_stamp}', {authors}, {organization}, 'monstertruck', '{origination_system}', '{authorization}');
FILE_SCHEMA(('{schema}'));
ENDSEC;\n",
            file_name = self.file_name,
            time_stamp = self.time_stamp,
            authors = if self.authors.is_empty() {
                SliceDisplay(&empty_string)
            } else {
                SliceDisplay(&self.authors)
            },
            organization = if self.organization.is_empty() {
                SliceDisplay(&empty_string)
            } else {
                SliceDisplay(&self.organization)
            },
            origination_system = self.origination_system,
            authorization = self.authorization,
            schema = self.schema,
        ))
    }
}

/// SI prefix applied to the base metre length unit in a STEP `SI_UNIT`.
///
/// [`Display`]ing a prefix yields the STEP enumeration token, e.g.
/// [`SiPrefix::Milli`] -> `.MILLI.`. [`SiPrefix::None`] yields `$`, the STEP
/// "unset optional" marker used when the unit is the unscaled metre.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SiPrefix {
    /// `10^18`.
    Exa,
    /// `10^15`.
    Peta,
    /// `10^12`.
    Tera,
    /// `10^9`.
    Giga,
    /// `10^6`.
    Mega,
    /// `10^3`.
    Kilo,
    /// `10^2`.
    Hecto,
    /// `10^1`.
    Deca,
    /// No prefix -- the unscaled base unit.
    None,
    /// `10^-1`.
    Deci,
    /// `10^-2`.
    Centi,
    /// `10^-3`.
    Milli,
    /// `10^-6`.
    Micro,
    /// `10^-9`.
    Nano,
    /// `10^-12`.
    Pico,
    /// `10^-15`.
    Femto,
    /// `10^-18`.
    Atto,
}

impl Display for SiPrefix {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_str(match self {
            Self::Exa => ".EXA.",
            Self::Peta => ".PETA.",
            Self::Tera => ".TERA.",
            Self::Giga => ".GIGA.",
            Self::Mega => ".MEGA.",
            Self::Kilo => ".KILO.",
            Self::Hecto => ".HECTO.",
            Self::Deca => ".DECA.",
            Self::None => "$",
            Self::Deci => ".DECI.",
            Self::Centi => ".CENTI.",
            Self::Milli => ".MILLI.",
            Self::Micro => ".MICRO.",
            Self::Nano => ".NANO.",
            Self::Pico => ".PICO.",
            Self::Femto => ".FEMTO.",
            Self::Atto => ".ATTO.",
        })
    }
}

/// Length unit and distance accuracy written into the
/// `GEOMETRIC_REPRESENTATION_CONTEXT` preamble of a saved model.
///
/// The default preserves the historical output: millimetre lengths and a
/// `distance_accuracy_value` of `1.0E-6`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepMeasurementContext {
    /// SI prefix of the base metre length unit.
    pub length_prefix: SiPrefix,
    /// `distance_accuracy_value` written into the `UNCERTAINTY_MEASURE_WITH_UNIT`.
    pub distance_accuracy_value: f64,
}

impl Default for StepMeasurementContext {
    fn default() -> Self {
        Self {
            length_prefix: SiPrefix::Milli,
            distance_accuracy_value: DEFAULT_NUMERICAL_TOLERANCES.step_output_distance_accuracy,
        }
    }
}

impl StepMeasurementContext {
    /// STEP `REAL` literal for the distance accuracy value.
    pub(super) const fn accuracy(&self) -> FloatDisplay {
        FloatDisplay(self.distance_accuracy_value)
    }
}

/// STEP entity numbers assigned to the elements of a compressed shell,
/// in the same order as its vertex, edge and face arrays.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepShellEntityIds {
    pub shell: usize,
    pub vertices: std::ops::Range<usize>,
    pub edges: std::ops::Range<usize>,
    pub faces: Vec<usize>,
}

/// Exact export layout. Entity numbers belong to this emitted model only;
/// they can be joined to external topology identity journals by array index.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepModelEntityIds {
    pub root: usize,
    pub shells: Vec<StepShellEntityIds>,
}

/// Display model with configurations
pub struct StepModel<'a, P, C, S>(PreStepModel<'a, P, C, S>, StepMeasurementContext);

/// Display models with configurations
pub struct StepModels<'a, P, C, S> {
    models: Vec<PreStepModel<'a, P, C, S>>,
    next_idx: usize,
    measurement_context: StepMeasurementContext,
}

impl<P, C, S> Debug for StepModel<'_, P, C, S> {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> Result {
        formatter.debug_tuple("StepModel").finish_non_exhaustive()
    }
}

impl<P, C, S> Debug for StepModels<'_, P, C, S> {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> Result {
        formatter
            .debug_struct("StepModels")
            .field("count", &self.models.len())
            .field("next_idx", &self.next_idx)
            .finish()
    }
}

/// Display struct for outputting STEP file format with header.
#[derive(Clone, Debug)]
pub struct CompleteStepDisplay<T> {
    display: T,
    header: StepHeader,
}

impl<T: Display> Display for CompleteStepDisplay<T> {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        f.write_fmt(format_args!(
            "ISO-10303-21;\n{}DATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.header, self.display,
        ))
    }
}

impl<T> CompleteStepDisplay<T> {
    /// constructor
    #[inline]
    pub fn new(display: T, header: StepHeaderDescriptor) -> Self {
        Self {
            display,
            header: StepHeader {
                file_name: header.file_name,
                time_stamp: header.time_stamp,
                authors: header.authors,
                organization: header.organization,
                origination_system: header.organization_system,
                authorization: header.authorization,
                // The schema identifier must name the EXPRESS schema the file
                // populates, not an ISO 10303 part number. The data section
                // declares the `automotive_design` (AP214) application
                // protocol, whose schema is `AUTOMOTIVE_DESIGN`.
                schema: "AUTOMOTIVE_DESIGN".to_string(),
            },
        }
    }
}

mod assembly;
mod geometry;
mod topology;
pub use assembly::StepDesign;
pub(crate) use geometry::LinearRevolutionFrame;
pub use geometry::{MatrixAsAxis, VectorAsDirection};
