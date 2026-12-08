//! Nonnegative sums and products for knot stencils. Separate the binary
//! exponent from the significand so products and relative weights remain
//! meaningful even when the two parameter axes have very different scales.

use monstertruck_core::tolerance::Origin;
use std::ops::{Add, Mul};

#[derive(Clone, Copy, Default, Debug)]
pub(super) struct Weight {
    significand: f64,
    exponent: i32,
}

impl Weight {
    pub(super) const ZERO: Self = Self {
        significand: 0.0,
        exponent: 0,
    };

    pub(super) fn from_interval(value: f64) -> Self {
        debug_assert!(value.is_finite() && value >= 0.0);
        if value == 0.0 {
            return Self::ZERO;
        }
        let (normal, adjustment) = if value < f64::MIN_POSITIVE {
            // Multiplying a positive binary64 subnormal by 2^52 is exact.
            (value * 4_503_599_627_370_496.0, -52)
        } else {
            (value, 0)
        };
        let bits = normal.to_bits();
        let [high, low, ..] = bits.to_be_bytes();
        let exponent = i32::from(u16::from_be_bytes([high, low]) >> 4) - 1023 + adjustment;
        let significand = f64::from_bits((bits & ((1_u64 << 52) - 1)) | 1.0_f64.to_bits());
        Self {
            significand,
            exponent,
        }
    }

    pub(super) const fn is_zero(self) -> bool { self.significand == 0.0 }

    pub(super) const fn half(self) -> Self {
        if self.is_zero() {
            self
        } else {
            Self {
                exponent: self.exponent - 1,
                ..self
            }
        }
    }

    fn normalized(significand: f64, exponent: i32) -> Self {
        if significand >= 2.0 {
            Self {
                significand: significand * 0.5,
                exponent: exponent + 1,
            }
        } else {
            Self {
                significand,
                exponent,
            }
        }
    }

    /// Relative interval agreement, independent of the authored parameter scale.
    /// A positive interval must never be treated as a zero-length crease.
    pub(super) fn same_interval(self, other: Self) -> bool {
        if self.is_zero() || other.is_zero() {
            return self.is_zero() && other.is_zero();
        }
        let (small, large) = if self
            .exponent
            .cmp(&other.exponent)
            .then_with(|| self.significand.total_cmp(&other.significand))
            .is_le()
        {
            (self, other)
        } else {
            (other, self)
        };
        (1.0 - small.fraction_of(large)).so_small()
    }

    /// Return the rounded binary64 interval without collapsing a positive
    /// knot interval into the distinct zero-interval crease representation.
    pub(super) fn to_interval(self) -> Option<f64> {
        if self.is_zero() {
            return Some(0.0);
        }
        let value = match self.exponent {
            -1022..=1023 => self.significand * normal_power_of_two(self.exponent),
            -1075..=-1023 => {
                (self.significand * normal_power_of_two(self.exponent + 1022)) * f64::MIN_POSITIVE
            }
            _ => return None,
        };
        (value.is_finite() && value > 0.0).then_some(value)
    }

    /// Convert a nonnegative ratio, after all exponent-range-sensitive
    /// arithmetic has completed. Preserve representable subnormal results.
    pub(super) fn fraction_of(self, total: Self) -> f64 {
        debug_assert!(!total.is_zero() && (self.is_zero() || self.exponent <= total.exponent));
        if self.is_zero() {
            return 0.0;
        }
        let exponent = self.exponent - total.exponent;
        let ratio = self.significand / total.significand;
        if exponent >= -1022 {
            ratio * normal_power_of_two(exponent)
        } else if exponent >= -1075 {
            (ratio * normal_power_of_two(exponent + 1022)) * f64::MIN_POSITIVE
        } else {
            0.0
        }
    }
}

/// Construct an exact normal binary64 power of two. All callers bound the
/// exponent before constructing its positive biased representation.
fn normal_power_of_two(exponent: i32) -> f64 {
    debug_assert!((-1022..=1023).contains(&exponent));
    f64::from_bits(u64::from((exponent + 1023).unsigned_abs()) << 52)
}

impl Add for Weight {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        if self.is_zero() {
            return other;
        }
        if other.is_zero() {
            return self;
        }
        let (large, small) = if self.exponent >= other.exponent {
            (self, other)
        } else {
            (other, self)
        };
        let shift = small.exponent - large.exponent;
        if shift < -54 {
            // The smaller term is strictly below half an ulp of the larger.
            return large;
        }
        Self::normalized(
            small
                .significand
                .mul_add(normal_power_of_two(shift), large.significand),
            large.exponent,
        )
    }
}

impl Mul for Weight {
    type Output = Self;

    fn mul(self, other: Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::ZERO;
        }
        Self::normalized(
            self.significand * other.significand,
            self.exponent + other.exponent,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prelude::assert_near;

    #[test]
    fn sums_and_products_preserve_extreme_interval_ratios() {
        let smallest = Weight::from_interval(f64::from_bits(1));
        let largest = Weight::from_interval(f64::MAX);
        let mixed = smallest * largest;
        let squared_small = smallest * smallest;
        let squared_large = largest * largest;
        for value in [mixed, squared_small, squared_large] {
            assert_near!(value.fraction_of(value + value), 0.5);
            assert_near!(value.half().fraction_of(value), 0.5);
        }
        assert_eq!(Weight::ZERO.fraction_of(mixed).to_bits(), 0.0_f64.to_bits());
        assert_eq!(
            smallest.fraction_of(Weight::from_interval(1.0)).to_bits(),
            1
        );
    }
}
