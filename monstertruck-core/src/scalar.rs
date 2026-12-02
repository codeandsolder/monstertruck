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
use cgmath::AbsDiffEq;
use std::fmt::Debug;

/// Core numeric marker for analytic evaluation, Newton steps, and normalization.
///
/// Intentionally kept minimal in Phase 0. Stronger numeric bounds (e.g. `Float`)
/// will be added when algorithm migration actually needs them.
pub trait NumericScalar: Copy + Debug + Default + Send + Sync + 'static {}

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
pub trait OriginV2: ToleranceV2 + cgmath::Zero
where Self::Epsilon: ToleranceScalar {
    /// Near origin.
    #[inline]
    fn so_small_v2(&self) -> bool { self.near_v2(&Self::zero()) }

    /// Near origin in square order.
    #[inline]
    fn so_small2_v2(&self) -> bool { self.near2_v2(&Self::zero()) }
}

impl<T: ToleranceV2 + cgmath::Zero> OriginV2 for T where T::Epsilon: ToleranceScalar {}

/// Extracts the natural scalar type from a geometric point or vector.
///
/// This trait bridges the gap between cgmath's generic types (e.g.
/// `Point3<S>`) and the v2 trait layer's `Scalar` associated type.
/// It allows geometry types like `Line<P>` to derive their scalar from
/// `P` without carrying an extra type parameter.
pub trait HasScalar {
    /// The scalar type this geometric type naturally operates with.
    type Scalar: NumericScalar + cgmath::BaseFloat;
}

macro_rules! impl_has_scalar {
    ($ty:ident) => {
        impl<S: cgmath::BaseFloat + NumericScalar> HasScalar for cgmath::$ty<S> {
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

#[cfg(test)]
mod periodic_lift_tests {
    use super::lift_periodic_parameter;

    #[test]
    fn periodic_lift_handles_many_turns_and_half_period_ties() {
        assert_eq!(
            lift_periodic_parameter(1.0, 1001.0, 10.0).to_bits(),
            1001.0_f64.to_bits()
        );
        assert_eq!(
            lift_periodic_parameter(1.0, -999.0, 10.0).to_bits(),
            (-999.0_f64).to_bits()
        );
        assert_eq!(
            lift_periodic_parameter(1.0, 6.0, 10.0).to_bits(),
            11.0_f64.to_bits()
        );
        assert_eq!(
            lift_periodic_parameter(1.0, -4.0, 10.0).to_bits(),
            (-9.0_f64).to_bits()
        );
    }
}
