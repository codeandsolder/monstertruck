//! Exact source-lattice recognition and constrained tensor construction.
use super::super::coupled_seams::{
    NativeShell, common_chart, deviation_options, line_points, linear_axis,
};
use super::{EdgeControls, FaceCertificate, GraphOptions, Station};
use crate::{BsplineSurface, KnotVector, NurbsSurface, Point3, Surface, Vector3, Vector4};
use monstertruck_core::interval::Interval;
use monstertruck_geometry::analytic_tensor_deviation::{
    certify_tensor_deviation, certify_tensor_rim_deviation,
};
use std::collections::BTreeSet;

#[derive(Clone, Copy, Debug)]
pub(super) struct RimEdge {
    pub edge: usize,
    pub forward: bool,
}

#[derive(Debug)]
pub(super) struct Lattice {
    pub stations: [Vec<f64>; 2],
    pub parameter_stations: [Vec<f64>; 2],
    // Per-axis pair of sides, in increasing axis parameter order.
    pub rims: [[Vec<RimEdge>; 2]; 2],
}

impl Lattice {
    pub fn from_face(shell: &NativeShell, face: usize, max_segments: usize) -> Option<Self> {
        let f = shell.faces.get(face)?;
        let Surface::BsplineSurface(surface) = &f.surface else {
            return None;
        };
        let net = surface.control_points();
        let size = [net.len(), net.first()?.len()];
        if net.iter().any(|r| r.len() != size[1])
            || size.iter().any(|&n| n < 2 || n - 1 > max_segments)
        {
            return None;
        }
        let stations = [
            linear_axis(surface.knot_vector_u(), size[0])?,
            linear_axis(surface.knot_vector_v(), size[1])?,
        ];
        let [wire] = f.boundaries.as_slice() else {
            return None;
        };
        if wire.len() != 2 * (size[0] + size[1] - 2) {
            return None;
        }
        let rows = [
            [
                net.iter().map(|r| r[0]).collect::<Vec<_>>(),
                net.iter().map(|r| r[size[1] - 1]).collect(),
            ],
            [net[0].clone(), net[size[0] - 1].clone()],
        ];
        let mut rim = rows[0][0].clone();
        rim.extend(rows[1][1].iter().skip(1).copied());
        rim.extend(rows[0][1].iter().rev().skip(1).copied());
        rim.extend(rows[1][0].iter().rev().skip(1).take(size[1] - 2).copied());
        let actual = wire
            .iter()
            .map(|e| Some(line_points(shell, e.index)?[usize::from(!e.orientation)]))
            .collect::<Option<Vec<_>>>()?;
        let cyclic = |r: &[Point3]| {
            (0..r.len()).any(|start| {
                r.iter()
                    .enumerate()
                    .all(|(i, p)| *p == actual[(i + start) % r.len()])
            })
        };
        if !cyclic(&rim) {
            rim.reverse();
            if !cyclic(&rim) {
                return None;
            }
        }
        let mut used = BTreeSet::new();
        let mut rims: [[Vec<RimEdge>; 2]; 2] =
            std::array::from_fn(|_| std::array::from_fn(|_| Vec::new()));
        for (pair, output) in rows.iter().zip(&mut rims) {
            for (row, edges) in pair.iter().zip(output) {
                for p in row.windows(2) {
                    let mut matches = wire.iter().filter_map(|e| {
                        let ends = line_points(shell, e.index)?;
                        if ends == [p[0], p[1]] {
                            Some(RimEdge {
                                edge: e.index,
                                forward: true,
                            })
                        } else if ends == [p[1], p[0]] {
                            Some(RimEdge {
                                edge: e.index,
                                forward: false,
                            })
                        } else {
                            None
                        }
                    });
                    let item = matches.next()?;
                    if matches.next().is_some() || !used.insert(item.edge) {
                        return None;
                    }
                    edges.push(item);
                }
            }
        }
        (used.len() == wire.len()).then_some(Self {
            parameter_stations: stations.clone(),
            stations,
            rims,
        })
    }

    pub fn events(&self, face: usize) -> Vec<Station> {
        self.stations
            .iter()
            .enumerate()
            .flat_map(|(axis, k)| (1..k.len() - 1).map(move |index| Station { face, axis, index }))
            .collect()
    }
}

pub(super) fn affine_controls([a, b]: [Point3; 2]) -> [Point3; 4] {
    [a, a + (b - a) / 3.0, b - (b - a) / 3.0, b]
}

type DifferenceControl = [Interval; 3];
type DifferenceArc = [DifferenceControl; 4];

fn difference_norm(p: DifferenceControl) -> Option<Interval> {
    p.into_iter()
        .fold(Interval::point(0.0), |acc, x| acc.add_outward(x.square()))
        .sqrt()
}

fn bisect_difference(arc: DifferenceArc) -> [DifferenceArc; 2] {
    let mut work = arc;
    let mut first = [arc[0]; 4];
    let mut last = [arc[3]; 4];
    for level in 1..4 {
        for i in 0..4 - level {
            work[i] = std::array::from_fn(|k| work[i][k].add_outward(work[i + 1][k]).scale(0.5));
        }
        first[level] = work[0];
        last[3 - level] = work[3 - level];
    }
    [first, last]
}

fn certify_difference(arc: DifferenceArc, cap: f64) -> Option<f64> {
    let mut work = vec![(arc, 0usize)];
    let mut upper = 0.0_f64;
    let mut remaining = 4096usize;
    while let Some((arc, depth)) = work.pop() {
        remaining = remaining.checked_sub(1)?;
        let norms = arc.map(difference_norm);
        let norms = norms.into_iter().collect::<Option<Vec<_>>>()?;
        let bound = norms.iter().map(|x| x.hi).fold(0.0, f64::max);
        if bound <= cap {
            upper = upper.max(bound);
            continue;
        }
        if norms[0].lo > cap || norms[3].lo > cap || depth >= 24 {
            return None;
        }
        work.extend(bisect_difference(arc).map(|child| (child, depth + 1)));
    }
    Some(upper)
}

// Compare actual binary64 cubic controls to exact degree-elevated affine
// geometry. This includes the rounding of the degree elevation itself.
// The endpoints are fixed, so the two nonzero Bernstein weights sum to
// at most 3/4. Subdivide only if that sharper initial bound is insufficient.
pub(super) fn line_motion_bound(ends: [Point3; 2], controls: [Point3; 4], cap: f64) -> Option<f64> {
    if controls[0] != ends[0] || controls[3] != ends[1] || !cap.is_finite() || cap < 0.0 {
        return None;
    }
    let mut diff = [[Interval::point(0.0); 3]; 4];
    for (i, p) in controls.iter().enumerate().skip(1).take(2) {
        let n = f64::from(u32::try_from(i).ok()?);
        for k in 0..3 {
            let a = Interval::point(ends[0][k]);
            let b = Interval::point(ends[1][k]);
            let ideal = b
                .sub_outward(a)
                .scale(n)
                .checked_div(Interval::point(3.0))?;
            diff[i][k] = Interval::point(p[k]).sub_outward(a).sub_outward(ideal);
        }
    }
    let peak = difference_norm(diff[1])?
        .hi
        .max(difference_norm(diff[2])?.hi);
    let initial = Interval::point(peak).scale(0.75).hi;
    if initial <= cap {
        return Some(initial);
    }
    certify_difference(diff, cap)
}

#[derive(Clone)]
struct Axis {
    stations: Vec<f64>,
    mask: Vec<bool>,
    cubic: bool,
}

impl Axis {
    fn count(&self) -> usize {
        if self.cubic {
            3 * (self.stations.len() - 1) + 1 - self.mask.iter().filter(|&&m| m).count()
        } else {
            self.stations.len()
        }
    }
    fn knots(&self) -> KnotVector {
        let degree = if self.cubic { 3 } else { 1 };
        KnotVector::from(
            std::iter::repeat_n(self.stations[0], degree + 1)
                .chain(
                    self.stations[1..self.stations.len() - 1]
                        .iter()
                        .zip(&self.mask[1..self.mask.len() - 1])
                        .flat_map(|(&k, &m)| std::iter::repeat_n(k, if m { 2 } else { degree })),
                )
                .chain(std::iter::repeat_n(
                    self.stations[self.stations.len() - 1],
                    degree + 1,
                ))
                .collect::<Vec<_>>(),
        )
    }
    fn compress(&self, segments: impl IntoIterator<Item = [Point3; 4]>) -> Option<Vec<Point3>> {
        let mut controls = Vec::with_capacity(self.count());
        for (i, p) in segments.into_iter().enumerate() {
            if i == 0 {
                controls.push(p[0]);
            }
            if self.cubic {
                controls.extend([p[1], p[2]]);
            }
            if !self.mask[i + 1] {
                controls.push(p[3]);
            }
        }
        (controls.len() == self.count()).then_some(controls)
    }
    fn row(&self, points: &[Point3]) -> Option<Vec<Point3>> {
        if points.len() != self.stations.len() {
            return None;
        }
        if !self.cubic {
            return Some(points.to_vec());
        }
        let mut tangents = vec![Vector3::new(0., 0., 0.); points.len()];
        for (i, t) in tangents
            .iter_mut()
            .enumerate()
            .skip(1)
            .take(points.len() - 2)
        {
            if self.mask[i] {
                let left = (points[i] - points[i - 1]) / (self.stations[i] - self.stations[i - 1]);
                let right = (points[i + 1] - points[i]) / (self.stations[i + 1] - self.stations[i]);
                *t = (left + right) * 0.5;
            }
        }
        self.compress(points.windows(2).enumerate().map(|(i, p)| {
            let mut c = affine_controls([p[0], p[1]]);
            let h = (self.stations[i + 1] - self.stations[i]) / 3.0;
            if self.mask[i] {
                c[1] = p[0] + tangents[i] * h;
            }
            if self.mask[i + 1] {
                c[2] = p[1] - tangents[i + 1] * h;
            }
            c
        }))
    }
}

fn transpose<T: Clone>(net: &[Vec<T>]) -> Option<Vec<Vec<T>>> {
    let n = net.first()?.len();
    (0..n)
        .map(|j| net.iter().map(|r| r.get(j).cloned()).collect())
        .collect()
}

fn axis_rows(net: &[Vec<Point3>], axis: &Axis) -> Option<Vec<Vec<Point3>>> {
    net.iter().map(|row| axis.row(row)).collect()
}

struct Boundary {
    // All four sides use the canonical shared-edge controls.
    curves: [[Vec<[Point3; 4]>; 2]; 2],
    line_error: f64,
    cubic: [bool; 2],
}

impl Boundary {
    fn from_lattice(shell: &NativeShell, lattice: &Lattice, edges: &EdgeControls) -> Option<Self> {
        let mut curves: [[Vec<[Point3; 4]>; 2]; 2] =
            std::array::from_fn(|_| std::array::from_fn(|_| Vec::new()));
        let mut line_error = 0.0_f64;
        let mut cubic = [false; 2];
        for (axis, (pair, output)) in lattice.rims.iter().zip(&mut curves).enumerate() {
            for (rim, dest) in pair.iter().zip(output) {
                for item in rim {
                    let ends = line_points(shell, item.edge)?;
                    let mut points = if let Some(c) = edges.get(&item.edge) {
                        cubic[axis] = true;
                        *c
                    } else {
                        let c = affine_controls(ends);
                        line_error = line_error.max(line_motion_bound(ends, c, f64::MAX)?);
                        c
                    };
                    if !item.forward {
                        points.reverse();
                    }
                    dest.push(points);
                }
            }
        }
        Some(Self {
            curves,
            line_error,
            cubic,
        })
    }

    fn install(&self, net: &mut [Vec<Point3>], axes: &[Axis; 2]) -> Option<()> {
        let nu = net.len();
        let nv = net.first()?.len();
        for (side, curves) in self.curves[0].iter().enumerate() {
            let row = axes[0].compress(curves.iter().copied())?;
            let j = if side == 0 { 0 } else { nv - 1 };
            for (dest, p) in net.iter_mut().zip(row) {
                dest[j] = p;
            }
        }
        for (side, curves) in self.curves[1].iter().enumerate() {
            let row = axes[1].compress(curves.iter().copied())?;
            let i = if side == 0 { 0 } else { nu - 1 };
            if net[i].first() != row.first() || net[i].last() != row.last() {
                return None;
            }
            net[i] = row;
        }
        Some(())
    }
}

fn tensor(
    source: &BsplineSurface<Point3>,
    axes: &[Axis; 2],
    boundary: &Boundary,
    max_controls: usize,
) -> Option<BsplineSurface<Point3>> {
    if axes[0].count().checked_mul(axes[1].count())? > max_controls {
        return None;
    }
    let u_rows = axis_rows(&transpose(source.control_points())?, &axes[0])?;
    let mut net = axis_rows(&transpose(&u_rows)?, &axes[1])?;
    boundary.install(&mut net, axes)?;
    BsplineSurface::new((axes[0].knots(), axes[1].knots()), net).ok()
}

pub(super) fn recover_face(
    shell: &NativeShell,
    face: usize,
    lattice: &Lattice,
    selected: &BTreeSet<Station>,
    edges: &EdgeControls,
    options: GraphOptions,
) -> Result<(BsplineSurface<Point3>, FaceCertificate), &'static str> {
    let Surface::BsplineSurface(source) = &shell.faces[face].surface else {
        return Err("source");
    };
    let boundary = Boundary::from_lattice(shell, lattice, edges).ok_or("boundary")?;
    let axes: [Axis; 2] = std::array::from_fn(|axis| {
        let mask = (0..lattice.stations[axis].len())
            .map(|index| selected.contains(&Station { face, axis, index }))
            .collect::<Vec<_>>();
        let smooth = mask.iter().any(|&m| m);
        let stations = if smooth {
            lattice.parameter_stations[axis].clone()
        } else {
            lattice.stations[axis].clone()
        };
        let cubic = boundary.cubic[axis] || smooth;
        Axis {
            stations,
            mask,
            cubic,
        }
    });
    let candidate =
        tensor(source, &axes, &boundary, options.max_control_points).ok_or("control_net")?;
    // Reference tensor contains the actual complete common edge curves,
    // with triple knots between canonical cubic spans. Its interior is
    // irrelevant to the complete rim certificate.
    let reference_axes = axes.clone().map(|mut axis| {
        axis.mask.fill(false);
        axis
    });
    let reference = tensor(
        source,
        &reference_axes,
        &boundary,
        options.max_control_points,
    )
    .ok_or("reference_net")?;
    // The source is degree-one on every cell. Replacing the station knots
    // with an ordered sequence induces exactly a cell-wise affine parameter
    // bijection, not a geometric approximation.
    let linear_axes = axes.clone().map(|mut axis| {
        axis.mask.fill(false);
        axis.cubic = false;
        axis
    });
    let reparameterized = BsplineSurface::new(
        (linear_axes[0].knots(), linear_axes[1].knots()),
        source.control_points().clone(),
    )
    .map_err(|_| "source_parameterization")?;
    let a = NurbsSurface::<Vector4>::from(reparameterized);
    let b = NurbsSurface::<Vector4>::from(candidate.clone());
    let c = NurbsSurface::<Vector4>::from(reference);
    let g = options.geometry;
    let deviation = certify_tensor_deviation(
        a.non_rationalized(),
        b.non_rationalized(),
        deviation_options(g, g.max_deviation),
    )
    .ok_or("deviation")?
    .upper_bound;
    let (projection_axis, positive) = common_chart(&a, &b, g).ok_or("chart")?;
    let rim = certify_tensor_rim_deviation(
        c.non_rationalized(),
        b.non_rationalized(),
        deviation_options(g, g.max_seam_residual * 0.5),
    )
    .ok_or("rim")?;
    let seam_residual =
        (rim.side_upper_bounds.into_iter().fold(0.0, f64::max) + boundary.line_error).next_up();
    if seam_residual > g.max_seam_residual {
        return Err("line_elevation_residual");
    }
    Ok((
        candidate,
        FaceCertificate {
            face,
            projection_axis,
            positive,
            deviation,
            seam_residual,
            reparameterized_axes: std::array::from_fn(|axis| {
                axes[axis]
                    .stations
                    .iter()
                    .zip(&lattice.stations[axis])
                    .any(|(a, b)| a.to_bits() != b.to_bits())
            }),
            smooth_stations: std::array::from_fn(|axis| {
                axes[axis]
                    .mask
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &m)| m.then_some(i))
                    .collect()
            }),
        },
    ))
}
