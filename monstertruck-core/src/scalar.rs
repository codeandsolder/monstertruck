//! Scalar trait hierarchy for the geometry kernel.
//!
//! Phase 0 scaffolding: defines marker traits that future scalar-generic code
//! will bound on. The default (and currently only) scalar is `f64`.
//!
//! - [`NumericScalar`](crate::scalar::NumericScalar) -- minimal marker for analytic evaluation.
//! - [`ToleranceScalar`](crate::scalar::ToleranceScalar) -- approximate equality and epsilon-based comparisons.
//! - [`ToleranceV2`](crate::scalar::ToleranceV2) -- scalar-generic replacement for [`crate::tolerance::Tolerance`].
//!
//! `PredicateScalar` is intentionally deferred until the predicate lane's
//! requirements are known.

use crate::tolerance::{KERNEL_EPSILON, KERNEL_EPSILON_F32, KERNEL_EPSILON_SQUARED};
use approx::AbsDiffEq;
use std::fmt::Debug;

/// Core numeric marker for analytic evaluation, Newton steps, and normalization.
///
/// Intentionally kept minimal in Phase 0. Stronger numeric bounds (e.g. `Float`)
/// will be added when algorithm migration actually needs them.
pub trait NumericScalar: Copy + Debug + Default + PartialEq + Send + Sync + 'static {}

impl NumericScalar for f32 {}
impl NumericScalar for f64 {}

/// Approximate equality and epsilon-based comparisons.
///
/// Mirrors the constants from [`crate::tolerance::Tolerance`] but as associated
/// functions on the scalar type rather than a global trait.
pub trait ToleranceScalar: NumericScalar {
    /// The primary tolerance threshold (corresponds to `KERNEL_EPSILON`).
    fn tolerance() -> Self;
    /// The squared tolerance threshold (corresponds to `KERNEL_EPSILON_SQUARED`).
    fn tolerance2() -> Self;
}

impl ToleranceScalar for f32 {
    #[inline]
    fn tolerance() -> Self { KERNEL_EPSILON_F32 }
    #[inline]
    fn tolerance2() -> Self { KERNEL_EPSILON_F32 * KERNEL_EPSILON_F32 }
}

impl ToleranceScalar for f64 {
    #[inline]
    fn tolerance() -> Self { KERNEL_EPSILON }
    #[inline]
    fn tolerance2() -> Self { KERNEL_EPSILON_SQUARED }
}

/// Scalar-generic tolerance trait.
///
/// Replacement for [`crate::tolerance::Tolerance`] that works with any scalar
/// whose `AbsDiffEq::Epsilon` implements [`ToleranceScalar`], rather than
/// requiring `Epsilon = f64`.
pub trait ToleranceV2: AbsDiffEq + Debug
where Self::Epsilon: ToleranceScalar {
    /// The "distance" is less than the scalar's tolerance.
    #[inline]
    fn near_v2(&self, other: &Self) -> bool { self.abs_diff_eq(other, Self::Epsilon::tolerance()) }

    /// The "distance" is less than the scalar's squared tolerance.
    #[inline]
    fn near2_v2(&self, other: &Self) -> bool {
        self.abs_diff_eq(other, Self::Epsilon::tolerance2())
    }
}

impl<T: AbsDiffEq + Debug> ToleranceV2 for T where T::Epsilon: ToleranceScalar {}

/// Scalar-generic origin test.
///
/// Replacement for [`crate::tolerance::Origin`] that works with any scalar
/// whose `AbsDiffEq::Epsilon` implements [`ToleranceScalar`].
pub trait OriginV2: ToleranceV2 + num_traits::Zero
where Self::Epsilon: ToleranceScalar {
    /// Near origin.
    #[inline]
    fn so_small_v2(&self) -> bool { self.near_v2(&Self::zero()) }

    /// Near origin in square order.
    #[inline]
    fn so_small2_v2(&self) -> bool { self.near2_v2(&Self::zero()) }
}

impl<T: ToleranceV2 + num_traits::Zero> OriginV2 for T where T::Epsilon: ToleranceScalar {}

/// Extracts the natural scalar type from a geometric point or vector.
///
/// This trait bridges the gap between nalgebra's generic types (e.g.
/// `Point3<S>`) and the v2 trait layer's `Scalar` associated type.
/// It allows geometry types like `Line<P>` to derive their scalar from
/// `P` without carrying an extra type parameter.
pub trait HasScalar {
    /// The scalar type this geometric type naturally operates with.
    type Scalar: NumericScalar + crate::math::KernelScalar;
}

macro_rules! impl_has_scalar {
    ($ty:ident) => {
        impl<S: crate::math::KernelScalar + NumericScalar> HasScalar for nalgebra::$ty<S> {
            type Scalar = S;
        }
    };
}

impl_has_scalar!(Point1);
impl_has_scalar!(Point2);
impl_has_scalar!(Point3);
impl_has_scalar!(Vector1);
impl_has_scalar!(Vector2);
impl_has_scalar!(Vector3);
impl_has_scalar!(Vector4);

/// Euclidean length of a three-dimensional vector without squaring its components.
#[must_use = "Use the computed Euclidean length."]
pub fn norm3(vector: [f64; 3]) -> f64 { vector[0].hypot(vector[1]).hypot(vector[2]) }

/// Normalize a finite direction only if its length exceeds the explicit minimum.
#[must_use = "Reject directions that cannot be normalized."]
pub fn normalize3(vector: [f64; 3], min_norm: f64) -> Option<[f64; 3]> {
    let length = norm3(vector);
    if !length.is_finite() || !min_norm.is_finite() || min_norm < 0.0 || length <= min_norm {
        return None;
    }
    Some(vector.map(|coordinate| coordinate / length))
}

/// Choose a sign for an unoriented finite direction, without changing its length.
///
/// The largest-magnitude component is positive; exact ties favor the later
/// coordinate. Signed zero is cleared. This is not a quantized identity
/// certificate, and must not be used to change the orientation of a chart.
#[must_use = "Use the canonical unoriented representative."]
pub fn canonical_direction(mut direction: [f64; 3]) -> [f64; 3] {
    let dominant = (0..3)
        .max_by(|&a, &b| direction[a].abs().total_cmp(&direction[b].abs()))
        .unwrap_or(0);
    if direction[dominant] < 0.0 {
        direction = direction.map(|value| -value);
    }
    direction.map(|value| if value == 0.0 { 0.0 } else { value })
}

/// Normalize a finite vector and choose a deterministic unoriented sign.
#[must_use = "Use only a valid canonical unit direction."]
pub fn canonical_unit_direction(direction: [f64; 3], min_norm: f64) -> Option<[f64; 3]> {
    Some(canonical_direction(normalize3(direction, min_norm)?))
}

const MAX_EXACT_F64_INTEGER: u64 = 1_u64 << 53;
const TWO_POW_32: f64 = 4_294_967_296.0;

/// Convert an `i64` to `f64` only when the integer is exactly representable.
///
/// STEP permits integer-valued numeric parameters wider than the exact integer
/// range of IEEE-754 binary64. Geometry recovery must not silently round them.
#[must_use = "An unrepresentable integer has no exact floating-point value."]
pub fn exact_i64_to_f64(value: i64) -> Option<f64> {
    let magnitude = value.unsigned_abs();
    if magnitude > MAX_EXACT_F64_INTEGER {
        return None;
    }

    let high = u32::try_from(magnitude >> 32).ok()?;
    let low = u32::try_from(magnitude & u64::from(u32::MAX)).ok()?;
    let magnitude_f64 = f64::from(high).mul_add(TWO_POW_32, f64::from(low));
    Some(if value.is_negative() {
        -magnitude_f64
    } else {
        magnitude_f64
    })
}

/// Convert a `usize` to `f64` only when the integer is exactly representable.
#[must_use = "An unrepresentable integer has no exact floating-point value."]
pub fn exact_usize_to_f64(value: usize) -> Option<f64> {
    let value = u64::try_from(value).ok()?;
    if value > MAX_EXACT_F64_INTEGER {
        return None;
    }

    let high = u32::try_from(value >> 32).ok()?;
    let low = u32::try_from(value & u64::from(u32::MAX)).ok()?;
    Some(f64::from(high).mul_add(TWO_POW_32, f64::from(low)))
}

/// Return the periodic representative of `value` nearest `reference`.
///
/// `period` must be positive and finite. Half-period ties follow `f64::round`
/// (away from zero in the number of turns); callers that retain an existing
/// representative at a tie should check that policy before calling. Non-finite
/// inputs or an unrepresentable lift can produce a non-finite result.
#[inline]
#[must_use = "use the lifted parameter rather than the original branch"]
pub fn lift_periodic_parameter(value: f64, reference: f64, period: f64) -> f64 {
    ((reference - value) / period)
        .round()
        .mul_add(period, value)
}

/// Shortest signed displacement from one periodic coordinate to another.
///
/// The result lies in the half-open interval `[-period/2, period/2)`;
/// exact half-period ties choose the negative displacement. Unlike a
/// lift followed by subtraction, this retains small residuals at the seam.
/// Invalid inputs or an overflowing difference produce NaN.
#[must_use = "Use the signed periodic displacement."]
pub fn signed_periodic_delta(from: f64, to: f64, period: f64) -> f64 {
    if !period.is_finite() || period <= 0.0 {
        return f64::NAN;
    }
    let delta = (to - from) % period;
    if delta > 0.0 && delta >= period - delta {
        delta - period
    } else if delta < 0.0 && -delta > period + delta {
        delta + period
    } else {
        delta
    }
}

/// Positive angular travel from one direction to another, in radians.
///
/// Coincident directions give zero; a full revolution must be specified
/// separately using the topology of the curve. Floating-point rounding
/// can produce a value equal to one period immediately below the seam.
#[must_use = "Use the positive angular displacement."]
pub fn positive_angle_delta(from: f64, to: f64) -> f64 {
    (to - from).rem_euclid(std::f64::consts::TAU)
}

/// Signed circular sweep determined by orientation and explicit closure.
///
/// A closed edge traverses a complete revolution, not a zero-length arc.
/// Nonfinite angles produce NaN.
#[must_use = "Use the directed angular sweep."]
pub fn directional_sweep(start: f64, end: f64, increasing: bool, closed: bool) -> f64 {
    use std::f64::consts::TAU;
    if !start.is_finite() || !end.is_finite() {
        return f64::NAN;
    }
    if closed {
        return if increasing { TAU } else { -TAU };
    }
    if increasing {
        positive_angle_delta(start, end)
    } else {
        -positive_angle_delta(end, start)
    }
}

/// Test membership of an angle in a directed, unwrapped circular interval.
///
/// Tolerance is angular and extends *both* endpoints equally, including
/// across the periodic seam. A zero sweep is a single direction, while
/// any interval of at least one full revolution covers all directions.
/// Invalid inputs are not members.
#[must_use = "Observe the angular interval membership result."]
pub fn angle_on_arc(angle: f64, start: f64, end: f64, tolerance: f64) -> bool {
    use std::f64::consts::TAU;
    let sweep = end - start;
    if !angle.is_finite() || !sweep.is_finite() || !tolerance.is_finite() || tolerance < 0.0 {
        return false;
    }
    let extent = sweep.abs();
    if extent >= TAU {
        return true;
    }
    let (from, to) = if sweep >= 0.0 {
        (start, angle)
    } else {
        (angle, start)
    };
    positive_angle_delta(from, to) <= extent + tolerance
        || (tolerance > 0.0 && positive_angle_delta(to, from) <= tolerance)
}

#[cfg(test)]
mod periodic_lift_tests {
    use super::lift_periodic_parameter;

    #[test]
    fn periodic_lift_handles_many_turns_and_half_period_ties() {
        for (reference, expected) in [
            (1001.0, 1001.0_f64),
            (-999.0, -999.0),
            (6.0, 11.0),
            (-4.0, -9.0),
        ] {
            assert_eq!(
                lift_periodic_parameter(1.0, reference, 10.0).to_bits(),
                expected.to_bits()
            );
        }
    }
}

#[cfg(test)]
mod angular_interval_tests {
    use super::*;
    use std::f64::consts::{PI, TAU};

    #[test]
    fn directed_arc_membership_covers_both_ends_and_periodic_images() {
        for (start, end) in [(0.2, 1.2), (1.2, 0.2), (TAU + 0.2, TAU + 1.2)] {
            assert!(angle_on_arc(0.7, start, end, 0.0));
            assert!(angle_on_arc(0.199, start, end, 0.002));
            assert!(angle_on_arc(1.201, start, end, 0.002));
            assert!(!angle_on_arc(0.19, start, end, 0.002));
            assert!(!angle_on_arc(1.21, start, end, 0.002));
            assert!(!angle_on_arc(PI, start, end, 0.002));
        }
        assert!(angle_on_arc(0.0, -0.5, 0.5, 0.0));
        assert!(angle_on_arc(TAU - 0.001, 0.0, 0.5, 0.002));
        assert!(!angle_on_arc(-1.0e-20, 0.0, 0.5, 0.0));
    }

    #[test]
    fn closure_and_zero_sweep_are_distinct() {
        assert!(angle_on_arc(PI, 0.0, TAU, 0.0));
        assert!(angle_on_arc(PI, 0.0, -TAU, 0.0));
        assert!(!angle_on_arc(PI, 0.0, 0.0, 0.0));
        assert!(angle_on_arc(TAU, 0.0, 0.0, 0.0));
        assert_eq!(
            directional_sweep(0.0, 0.0, true, true).to_bits(),
            TAU.to_bits()
        );
        assert_eq!(
            directional_sweep(0.0, 0.0, false, true).to_bits(),
            (-TAU).to_bits()
        );
        assert_eq!(
            directional_sweep(0.0, 0.0, true, false).to_bits(),
            0.0_f64.to_bits()
        );
        assert!(!angle_on_arc(f64::NAN, 0.0, TAU, 0.0));
        assert!(!angle_on_arc(0.0, 0.0, TAU, -1.0));
        assert!(!angle_on_arc(0.0, f64::INFINITY, 0.0, 0.0));
    }

    #[test]
    fn signed_periodic_displacement_preserves_small_residuals_and_tie_policy() {
        for (from, to, expected) in [
            (1.0, 31.0, 0.0),
            (1.0, 6.0, -5.0),
            (6.0, 1.0, -5.0),
            (1.0, -10.0, -1.0),
            (9.0, 1.0, 2.0),
        ] {
            assert!((signed_periodic_delta(from, to, 10.0) - expected).abs() < 1.0e-14);
        }
        assert_eq!(
            signed_periodic_delta(0.0, -1.0e-20, TAU).to_bits(),
            (-1.0e-20_f64).to_bits()
        );
        assert!(signed_periodic_delta(0.0, 1.0, 0.0).is_nan());
    }
}
