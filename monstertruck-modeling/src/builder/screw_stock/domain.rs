//! Finite analytic arrangement of an external rational screw cut on a
//! continuous, concave piecewise-linear rotational envelope.

use monstertruck_geometry::{
    prelude::*,
    rational_screw::{RationalScrewMotion, ScrewMeridianCarrier, intersect_screw_meridian_carrier},
};
use monstertruck_planar::predicates::polygon_sign;
use num_traits::ToPrimitive;
use robust::Coord;
use std::f64::consts::TAU;

#[derive(Clone, Copy, Debug)]
pub(super) struct Band {
    pub ends: [[f64; 2]; 2],
    pub slope: f64,
    pub intercept: f64,
}

impl Band {
    fn new(ends: [[f64; 2]; 2]) -> Option<Self> {
        let [[r0, z0], [r1, z1]] = ends;
        if z1 - z0 <= KERNEL_EPSILON {
            return None;
        }
        let slope = (r1 - r0) / (z1 - z0);
        let intercept = slope.mul_add(-z0, r0);
        (slope.is_finite() && intercept.is_finite()).then_some(Self {
            ends,
            slope,
            intercept,
        })
    }

    pub const fn radius(self, z: f64) -> f64 { self.slope.mul_add(z, self.intercept) }
}

pub(super) struct Rail {
    pub curve: NurbsCurve<Vector4>,
    pub range: [f64; 2],
}

pub(super) struct Cut {
    pub band: usize,
    pub wall: usize,
    pub rail: Rail,
    /// Increasing motion direction in the positive (section,motion) chart.
    pub forward: bool,
}

pub(super) struct Generator {
    pub band: usize,
    pub wall: usize,
    pub parameter: f64,
    pub stations: [f64; 2],
    /// Increasing axial station in the positive (section,motion) chart.
    pub forward: bool,
}

pub(super) struct Domain {
    pub motion: RationalScrewMotion,
    pub radial: Vector3,
    pub stock: Vec<[f64; 2]>,
    pub section: Vec<[f64; 2]>,
    pub bands: Vec<Band>,
    pub rails: Vec<Option<Rail>>,
    pub cuts: Vec<Cut>,
    pub generators: Vec<Generator>,
    /// Native screw wall normal points into the removed material when true.
    pub positive_wall: bool,
    pub phases: Vec<f64>,
    pub turns: usize,
    pub angular_roundoff: f64,
}

/// Intersect a scalar interval with an affine nonnegative halfspace.
fn clip(range: &mut [f64; 2], constant: f64, slope: f64) -> Option<bool> {
    if !constant.is_finite() || !slope.is_finite() {
        return None;
    }
    if slope == 0.0 {
        return Some(constant >= 0.0);
    }
    let bound = -constant / slope;
    if slope > 0.0 {
        range[0] = range[0].max(bound);
    } else {
        range[1] = range[1].min(bound);
    }
    Some(range[0] < range[1])
}

fn clip_stations(range: &mut [f64; 2], z0: f64, dz: f64, ends: [[f64; 2]; 2]) -> Option<bool> {
    Some(clip(range, z0 - ends[0][1], dz)? && clip(range, ends[1][1] - z0, -dz)?)
}

fn clip_stock(
    range: &mut [f64; 2],
    point: [f64; 2],
    direction: [f64; 2],
    bands: &[Band],
) -> Option<bool> {
    let [r, z] = point;
    let [dr, dz] = direction;
    let first = bands.first()?.ends[0][1];
    let last = bands.last()?.ends[1][1];
    if !clip(range, z - first, dz)? || !clip(range, last - z, -dz)? {
        return Some(false);
    }
    for band in bands {
        if !clip(range, band.radius(z) - r, band.slope.mul_add(dz, -dr))? {
            return Some(false);
        }
    }
    Some(true)
}

impl Domain {
    #[expect(
        clippy::too_many_lines,
        reason = "Validate the complete screw and stock arrangement before constructing any native topology."
    )]
    #[expect(
        clippy::float_cmp,
        reason = "Only identical slopes are eligible for removal of a redundant stock subdivision."
    )]
    pub fn new(
        motion: RationalScrewMotion,
        radial: Vector3,
        section: &[[f64; 2]],
        stock: &[[f64; 2]],
    ) -> Option<Self> {
        if section.len() < 3
            || stock.len() < 2
            || section
                .iter()
                .chain(stock)
                .flatten()
                .any(|v| !v.is_finite())
            || section.iter().chain(stock).any(|p| p[0] <= KERNEL_EPSILON)
            || !radial.norm().near(&1.0)
            || radial.dot(&motion.axis()).abs()
                > monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.angular
        {
            return None;
        }
        let radial = (radial - motion.axis() * radial.dot(&motion.axis())).normalize();
        let mouth = stock.iter().map(|p| p[0]).fold(0.0_f64, f64::max);
        if (section[0][0] - mouth).abs() > KERNEL_EPSILON
            || (section.last()?[0] - mouth).abs() > KERNEL_EPSILON
            || section[1..section.len() - 1]
                .iter()
                .any(|p| p[0] >= mouth - KERNEL_EPSILON)
        {
            return None;
        }
        let mut section = section.to_vec();
        // Recover the common mouth carrier at kernel precision. This is the
        // only coordinate canonicalization, and it cannot move an endpoint
        // by more than the native geometry consistency tolerance.
        section[0][0] = mouth;
        section.last_mut()?[0] = mouth;
        let positive = polygon_sign(&section, |[x, y]| Coord { x, y })?;
        let minimum = section.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min);
        if minimum <= stock[0][0] + KERNEL_EPSILON || minimum <= stock.last()?[0] + KERNEL_EPSILON {
            return None;
        }
        let z_min = section.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min);
        let z_max = section
            .iter()
            .map(|p| p[1])
            .fold(f64::NEG_INFINITY, f64::max);
        if motion.angle_rad().abs() >= TAU
            && z_max - z_min + KERNEL_EPSILON
                >= 2.0f64.mul_add(-motion.max_axial_deviation_mm(), motion.pitch_mm().abs())
        {
            return None;
        }
        // Remove only redundant collinear meridian subdivisions; the
        // physical stock envelope and the end caps are unchanged.
        let mut stock = stock.to_vec();
        let mut i = 1;
        while i + 1 < stock.len() {
            let a = Band::new([stock[i - 1], stock[i]])?;
            let b = Band::new([stock[i], stock[i + 1]])?;
            if a.slope == b.slope {
                stock.remove(i);
            } else {
                i += 1;
            }
        }
        let bands = stock
            .windows(2)
            .map(|p| Band::new([p[0], p[1]]))
            .collect::<Option<Vec<_>>>()?;
        if bands.windows(2).any(|p| p[0].slope < p[1].slope) {
            return None;
        }
        let travel = motion.axial_travel_mm();
        let travel_range = [travel.min(0.0), travel.max(0.0)];
        // The entire moving cutter caps must miss the envelope. The
        // closure is at the maximum stock radius and contributes no
        // material intersection.
        for pair in section.windows(2) {
            let [r0, z0] = pair[0];
            let [r1, z1] = pair[1];
            for h in travel_range {
                if clip_stock(&mut [0.0, 1.0], [r0, z0 + h], [r1 - r0, z1 - z0], &bands)? {
                    return None;
                }
            }
        }
        let turns = (motion.angle_rad().abs() / TAU).ceil();
        if turns > 4096.0 {
            return None;
        }
        let turns = turns.to_usize()?;
        let angular_roundoff = 256.0 * f64::EPSILON * motion.angle_rad().abs().max(TAU);
        let mut domain = Self {
            motion,
            radial,
            section,
            stock,
            bands,
            rails: Vec::new(),
            cuts: Vec::new(),
            generators: Vec::new(),
            positive_wall: positive == (motion.angle_rad() > 0.0),
            phases: Vec::new(),
            turns,
            angular_roundoff,
        };
        domain.build_rails(travel_range)?;
        domain.build_cuts(travel_range)?;
        domain.build_phases()?;
        // Bound the actual finite arrangement size, not merely the number
        // of turns. Long but geometrically simple screws remain admissible.
        if domain
            .turns
            .checked_mul(domain.sectors())?
            .checked_mul(domain.cuts.len().max(domain.bands.len()))?
            > 2_000_000
        {
            return None;
        }
        Some(domain)
    }

    fn build_rails(&mut self, travel: [f64; 2]) -> Option<()> {
        self.rails.push(None);
        for &point in &self.section[1..self.section.len() - 1] {
            let mut range = travel;
            if !clip_stock(&mut range, point, [0.0, 1.0], &self.bands)? {
                self.rails.push(None);
                continue;
            }
            let a = self.motion.parameter_at_axial_shift(range[0])?;
            let b = self.motion.parameter_at_axial_shift(range[1])?;
            let curve = self.motion.curve(self.point(point, 0.0))?;
            self.rails.push(Some(Rail {
                curve,
                range: [a.min(b), a.max(b)],
            }));
        }
        self.rails.push(None);
        Some(())
    }

    fn build_cuts(&mut self, travel: [f64; 2]) -> Option<()> {
        for (wall, pair) in self.section.windows(2).enumerate() {
            let [[r0, z0], [r1, z1]] = [pair[0], pair[1]];
            let dr = r1 - r0;
            let dz = z1 - z0;
            for (index, band) in self.bands.iter().enumerate() {
                let denominator = band.slope.mul_add(-dz, dr);
                if denominator == 0.0 {
                    if band.slope == 0.0 {
                        // Coincident wall and stock carriers do not have a
                        // unique regular subtractive interface.
                        if (r0 - band.intercept).abs() <= KERNEL_EPSILON {
                            return None;
                        }
                        continue;
                    }
                    // Parallel meridians cross at one motion station.
                    // Their intersection is an exact stock generator.
                    let h = (r0 - band.radius(z0)) / band.slope;
                    if h < travel[0] || h > travel[1] {
                        continue;
                    }
                    let mut range = [0.0, 1.0];
                    if !clip_stations(&mut range, z0 + h, dz, band.ends)? {
                        continue;
                    }
                    let a = dz.mul_add(range[0], z0 + h);
                    let b = dz.mul_add(range[1], z0 + h);
                    if (a - b).abs() <= KERNEL_EPSILON {
                        return None;
                    }
                    self.generators.push(Generator {
                        band: index,
                        wall,
                        parameter: self.motion.parameter_at_axial_shift(h)?,
                        stations: [a.min(b), a.max(b)],
                        forward: (band.slope * self.motion.axial_travel_mm() > 0.0) == (dz > 0.0),
                    });
                    continue;
                }
                let s0 = (band.radius(z0) - r0) / denominator;
                let ds = band.slope / denominator;
                let mut range = travel;
                if !clip(&mut range, s0, ds)? || !clip(&mut range, 1.0 - s0, -ds)? {
                    continue;
                }
                if !clip_stations(
                    &mut range,
                    dz.mul_add(s0, z0),
                    dz.mul_add(ds, 1.0),
                    band.ends,
                )? {
                    continue;
                }
                // Refuse an unrepresentable finite interface rather than
                // quietly omit it. The independent analytic curve builder
                // uses the same finite carrier and signed motion.
                let intersection = intersect_screw_meridian_carrier(
                    self.motion,
                    self.radial,
                    [pair[0], pair[1]],
                    ScrewMeridianCarrier {
                        start: band.ends[0],
                        end: band.ends[1],
                    },
                )?;
                self.cuts.push(Cut {
                    band: index,
                    wall,
                    rail: Rail {
                        curve: intersection.curve,
                        range: intersection.motion_range,
                    },
                    forward: denominator > 0.0,
                });
            }
        }
        (!self.cuts.is_empty() || !self.generators.is_empty()).then_some(())
    }

    fn build_phases(&mut self) -> Option<()> {
        let mut phases = vec![0.0, TAU * 0.25, TAU * 0.5, TAU * 0.75];
        for t in self
            .cuts
            .iter()
            .flat_map(|cut| cut.rail.range)
            .chain(self.rails.iter().flatten().flat_map(|rail| rail.range))
            .chain(self.generators.iter().map(|g| g.parameter))
        {
            let phi = self.motion.azimuth_at_parameter(t)?.rem_euclid(TAU);
            if phi > self.angular_roundoff && TAU - phi > self.angular_roundoff {
                phases.push(phi);
            }
        }
        phases.sort_by(f64::total_cmp);
        phases.dedup_by(|a, b| (*a - *b).abs() <= self.angular_roundoff);
        phases.push(TAU);
        if phases.len() > 16384 {
            return None;
        }
        self.phases = phases;
        Some(())
    }

    pub fn phase_index(&self, parameter: f64) -> Option<usize> {
        self.phase_index_for_angle(self.motion.azimuth_at_parameter(parameter)?)
    }

    pub fn phase_index_for_angle(&self, angle: f64) -> Option<usize> {
        let phi = angle.rem_euclid(TAU);
        if phi <= self.angular_roundoff || TAU - phi <= self.angular_roundoff {
            return Some(0);
        }
        self.phases
            .iter()
            .position(|&p| (p - phi).abs() <= self.angular_roundoff)
    }

    /// Insert native interface chart cuts before constructing either side of
    /// a shared rim. Keep every genuine angular event.
    pub fn add_phases(&mut self, phases: impl IntoIterator<Item = f64>) -> Option<()> {
        for phase in phases {
            let phase = phase.rem_euclid(TAU);
            if !phase.is_finite() {
                return None;
            }
            if phase > self.angular_roundoff && TAU - phase > self.angular_roundoff {
                self.phases.push(phase);
            }
        }
        self.phases.sort_by(f64::total_cmp);
        self.phases
            .dedup_by(|a, b| (*a - *b).abs() <= self.angular_roundoff);
        (self.phases.len() <= 16384
            && self
                .turns
                .checked_mul(self.sectors())?
                .checked_mul(self.cuts.len().max(self.bands.len()))?
                <= 2_000_000)
            .then_some(())
    }

    pub fn phase_of(&self, point: Point3) -> f64 {
        let delta = point - self.motion.origin();
        let y = self.motion.axis().cross(&self.radial) * self.motion.angle_rad().signum();
        delta.dot(&y).atan2(delta.dot(&self.radial)).rem_euclid(TAU)
    }

    pub const fn sectors(&self) -> usize { self.phases.len() - 1 }

    pub fn point(&self, [radius, z]: [f64; 2], phase: f64) -> Point3 {
        let (sin, cos) = (phase * self.motion.angle_rad().signum()).sin_cos();
        self.motion.origin()
            + self.motion.axis() * z
            + (self.radial * cos + self.motion.axis().cross(&self.radial) * sin) * radius
    }

    pub fn station(&self, p: Point3) -> f64 { (p - self.motion.origin()).dot(&self.motion.axis()) }

    /// Classify one connected open arrangement cell. All possible boundary
    /// crossings have already been included as exact curves or generators;
    /// a representative point determines the material of the whole cell.
    pub fn removed(&self, radius: f64, z: f64, phase: f64) -> Option<bool> {
        let mut count = 0;
        for turn in 0..self.turns {
            let azimuth = turn.to_f64()?.mul_add(TAU, phase);
            if azimuth >= self.motion.angle_rad().abs() {
                continue;
            }
            let t = self.motion.parameter_at_azimuth(azimuth)?;
            let h = self.motion.axial_shift_at_parameter(t)?;
            let point = [radius, z - h];
            let mut inside = false;
            for (a, b) in self.section.iter().zip(self.section.iter().cycle().skip(1)) {
                if (a[1] > point[1]) != (b[1] > point[1]) {
                    let x = (b[0] - a[0]).mul_add((point[1] - a[1]) / (b[1] - a[1]), a[0]);
                    if point[0] < x {
                        inside = !inside;
                    }
                }
            }
            // The unobserved closing segment is on the maximum stock
            // radius. It represents the interior of a radially extended
            // cutter, not a retained surface on the stock mouth.
            let first = self.section.first()?;
            let last = self.section.last()?;
            if (point[0] - first[0]).abs() <= 64.0 * f64::EPSILON * first[0]
                && point[1] > first[1].min(last[1])
                && point[1] < first[1].max(last[1])
            {
                inside = true;
            }
            if inside {
                count += 1;
            }
        }
        (count <= 1).then_some(count == 1)
    }
}
