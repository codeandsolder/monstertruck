//! Outward-rounded interval arithmetic shared by geometric proof stages.
/// Closed interval enclosing a real-valued computation.
#[derive(Clone, Copy, Debug)]
pub struct Interval {
    /// Lower endpoint.
    pub lo: f64,
    /// Upper endpoint.
    pub hi: f64,
}

impl Interval {
    /// Represent an exact floating-point operand.
    #[must_use = "Use the result of the interval computation"]
    pub const fn point(x: f64) -> Self { Self { lo: x, hi: x } }
    /// Enclose both supplied endpoints.
    #[must_use = "Use the result of the interval computation"]
    pub const fn range(a: f64, b: f64) -> Self {
        Self {
            lo: a.min(b),
            hi: a.max(b),
        }
    }
    /// Test whether the endpoints define a finite ordered interval.
    #[must_use = "Use the result of the interval computation"]
    pub fn finite(self) -> bool { self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi }
    /// Enclose both intervals.
    #[must_use = "Use the result of the interval computation"]
    pub const fn union(self, other: Self) -> Self {
        Self {
            lo: self.lo.min(other.lo),
            hi: self.hi.max(other.hi),
        }
    }
    /// Intersect the intervals, rejecting an empty or nonfinite result.
    #[must_use = "Use the result of the interval computation"]
    pub fn intersection(self, other: Self) -> Option<Self> {
        let result = Self {
            lo: self.lo.max(other.lo),
            hi: self.hi.min(other.hi),
        };
        result.finite().then_some(result)
    }
    /// Add with outward rounding.
    #[must_use = "Use the result of the interval computation"]
    pub fn add_outward(self, other: Self) -> Self {
        Self {
            lo: (self.lo + other.lo).next_down(),
            hi: (self.hi + other.hi).next_up(),
        }
    }
    /// Subtract with outward rounding.
    #[must_use = "Use the result of the interval computation"]
    pub fn sub_outward(self, other: Self) -> Self {
        Self {
            lo: (self.lo - other.hi).next_down(),
            hi: (self.hi - other.lo).next_up(),
        }
    }
    /// Multiply with outward rounding.
    #[must_use = "Use the result of the interval computation"]
    pub fn mul_outward(self, other: Self) -> Self {
        let products = [
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        ];
        if products.iter().any(|x| !x.is_finite()) {
            return Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            };
        }
        Self {
            lo: products
                .into_iter()
                .fold(f64::INFINITY, f64::min)
                .next_down(),
            hi: products
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max)
                .next_up(),
        }
    }
    /// Multiply by an exact scalar.
    #[must_use = "Use the result of the interval computation"]
    pub fn scale(self, x: f64) -> Self { self.mul_outward(Self::point(x)) }
    /// Enlarge a finite enclosure by a nonnegative absolute uncertainty.
    /// The uncertainty is an input/model bound, independent of arithmetic
    /// rounding. Reject unrepresentable or invalid enclosures.
    #[must_use = "Use only a finite expanded interval."]
    pub fn expanded(self, margin: f64) -> Option<Self> {
        if !self.finite() || !margin.is_finite() || margin < 0.0 {
            return None;
        }
        let result = Self {
            lo: (self.lo - margin).next_down(),
            hi: (self.hi + margin).next_up(),
        };
        result.finite().then_some(result)
    }
    /// Negate both endpoints exactly, reversing their order.
    #[must_use = "Use the negated interval."]
    pub const fn negated(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    /// Enclose the reciprocal, rejecting zero-containing intervals.
    #[must_use = "Use only a finite reciprocal interval."]
    pub fn checked_reciprocal(self) -> Option<Self> {
        if !self.finite() || self.contains(0.0) {
            return None;
        }
        let result = Self {
            lo: self.hi.recip().next_down(),
            hi: self.lo.recip().next_up(),
        };
        result.finite().then_some(result)
    }
    /// Divide with outward rounding, rejecting a divisor containing zero.
    #[must_use = "Use the result of the interval computation"]
    pub fn checked_div(self, other: Self) -> Option<Self> {
        if !self.finite() {
            return None;
        }
        let result = self.mul_outward(other.checked_reciprocal()?);
        result.finite().then_some(result)
    }
    /// Enclose the square of every value in the interval.
    #[must_use = "Use the result of the interval computation"]
    pub fn square(self) -> Self {
        let [a, b] = [self.lo * self.lo, self.hi * self.hi];
        let lo = if self.lo <= 0.0 && self.hi >= 0.0 {
            0.0
        } else {
            a.min(b).next_down().max(0.0)
        };
        Self {
            lo,
            hi: a.max(b).next_up(),
        }
    }
    /// Enclose the square root of the nonnegative part.
    #[must_use = "Use the result of the interval computation"]
    pub fn sqrt(self) -> Option<Self> {
        if !self.finite() || self.hi < 0.0 {
            return None;
        }
        Some(Self {
            lo: self.lo.max(0.0).sqrt().next_down().max(0.0),
            hi: self.hi.sqrt().next_up(),
        })
    }
    /// Return the floating-point midpoint.
    #[must_use = "Use the result of the interval computation"]
    pub const fn mid(self) -> f64 { self.lo.midpoint(self.hi) }
    /// Return the largest absolute endpoint.
    #[must_use = "Use the result of the interval computation"]
    pub const fn magnitude(self) -> f64 { self.lo.abs().max(self.hi.abs()) }
    /// Bound the endpoint difference from above.
    #[must_use = "Use the result of the interval computation"]
    pub fn width(self) -> f64 { (self.hi - self.lo).next_up() }
    /// Test whether zero is excluded.
    #[must_use = "Use the result of the interval computation"]
    pub fn directed(self) -> bool { self.lo > 0.0 || self.hi < 0.0 }
    /// Test membership in the closed interval.
    #[must_use = "Use the result of the interval computation"]
    pub fn contains(self, x: f64) -> bool { self.lo <= x && x <= self.hi }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_expansion_and_reciprocal_enclose_both_directions() {
        let expanded = Interval::point(1.0).expanded(f64::EPSILON * 0.25).unwrap();
        assert!(expanded.lo < 1.0 && expanded.hi > 1.0);
        let source = Interval::range(2.0, 4.0);
        let reciprocal = source.checked_reciprocal().unwrap();
        assert!(reciprocal.contains(0.25) && reciprocal.contains(0.5));
        let negative = source.negated().checked_reciprocal().unwrap();
        assert!(negative.contains(-0.5) && negative.contains(-0.25));
        assert_eq!(negative.lo.to_bits(), (-reciprocal.hi).to_bits());
        assert_eq!(negative.hi.to_bits(), (-reciprocal.lo).to_bits());
        assert!(Interval::range(-1.0, 1.0).checked_reciprocal().is_none());
        assert!(
            Interval::point(f64::from_bits(1))
                .checked_reciprocal()
                .is_none()
        );
        for margin in [-1.0, f64::NAN, f64::INFINITY] {
            assert!(source.expanded(margin).is_none());
        }
        assert!(Interval::point(f64::MAX).expanded(f64::MAX).is_none());
    }
}
