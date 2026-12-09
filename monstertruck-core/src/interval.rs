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
    /// Divide with outward rounding, rejecting a divisor containing zero.
    #[must_use = "Use the result of the interval computation"]
    pub fn checked_div(self, other: Self) -> Option<Self> {
        if !self.finite() || !other.finite() || other.lo <= 0.0 && other.hi >= 0.0 {
            return None;
        }
        let result = self.mul_outward(Self {
            lo: (1.0 / other.hi).next_down(),
            hi: (1.0 / other.lo).next_up(),
        });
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
