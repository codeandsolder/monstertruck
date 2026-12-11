//! Separate reverse-coincident triangulated sheets using surviving thickness evidence.
//!
//! The original boundary vertices are retained. The two sides get distinct
//! interior edge samples and triangle centers, with all contact uses split
//! consistently. Every replacement triangle has an affine source witness.
use super::{
    AnalyticRecoveryError, EdgeKey, NativeRecoveryOptions, candidate_mesh::assemble,
    component_partition::vertex_groups, edge_key, source_boundary_completion::manifold_links,
    source_edge_incidence, welded_source_polygons,
};
use crate::Point3;
use monstertruck_core::interval::Interval;
use monstertruck_mesh::PolygonMesh;
use monstertruck_planar::{domain, predicates::triangle_interiors_overlap};
use robust::Coord;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::{BTreeMap, BTreeSet};

/// Physical and work limits for a source separation hypothesis.
#[derive(Clone, Copy, Debug)]
pub struct CoincidentSheetOptions {
    /// Maximum transverse distance between scaffold witness vertices.
    pub positional_uncertainty: f64,
    /// Maximum bidirectional change to the original source.
    pub max_deviation: f64,
    /// Maximum polygon count of a vertex-connected group considered for repair.
    pub max_group_polygons: usize,
}

/// Source correspondence of a candidate polygon.
#[derive(Clone, Copy, Debug)]
pub enum SheetPolygonOrigin {
    /// Original polygon, unchanged.
    Source(usize),
    /// Original triangle and exact barycentric numerators (denominator six).
    Subdivision {
        /// Original polygon ID.
        source: usize,
        /// One barycentric triple per candidate vertex, in winding order.
        weights: [[u8; 3]; 3],
    },
}

/// Evidence for a separated source group.
#[derive(Clone, Debug)]
pub struct SheetSeparation {
    /// Original reverse-coincident polygon pairs.
    pub pairs: Vec<[usize; 2]>,
    /// Original polygons in the surviving scaffold.
    pub scaffold: Vec<usize>,
    /// Original coordinates of each shared sheet/scaffold contact edge.
    pub contacts: Vec<[Point3; 2]>,
    /// Cartesian coordinate axis along which the sheet is separated.
    pub axis: usize,
    /// Two scaffold vertices witnessing thickness along the separation axis.
    pub thickness_witness: [Point3; 2],
    /// Outward-rounded bound on the candidate-to-source affine displacement.
    pub deviation_upper_bound: f64,
}

/// Source-only recovery candidate with complete polygon provenance.
#[derive(Debug)]
pub struct CoincidentSheetCandidate {
    /// Replacement mesh, with no original polygon omitted.
    pub mesh: PolygonMesh,
    /// Original polygon and subdivision witness per output polygon.
    pub polygon_origins: Vec<SheetPolygonOrigin>,
    /// Disjoint repaired groups.
    pub separations: Vec<SheetSeparation>,
    /// Maximum geometric change across the disjoint groups.
    pub deviation_upper_bound: f64,
}

impl CoincidentSheetCandidate {
    /// Reserve the displacement allowance before native recovery.
    ///
    /// # Errors
    /// Invalid or insufficient source budget.
    pub fn remaining_recovery_options(
        &self,
        options: &NativeRecoveryOptions,
    ) -> Result<NativeRecoveryOptions, AnalyticRecoveryError> {
        options.reserve_repair_allowance(self.deviation_upper_bound)
    }
}

type Face = (Vec<usize>, SheetPolygonOrigin);
type Weights = [u8; 3];
const CORNERS: [Weights; 3] = [[6, 0, 0], [0, 6, 0], [0, 0, 6]];

fn triangle(ring: &[usize]) -> Option<[usize; 3]> {
    let ids: [usize; 3] = ring.try_into().ok()?;
    (ids[0] != ids[1] && ids[1] != ids[2] && ids[0] != ids[2]).then_some(ids)
}

fn cycle(ids: [usize; 3]) -> [usize; 3] {
    let i = ids
        .iter()
        .enumerate()
        .min_by_key(|(_, v)| *v)
        .map_or(0, |(i, _)| i);
    [ids[i], ids[(i + 1) % 3], ids[(i + 2) % 3]]
}

fn project(p: Point3, axis: usize) -> [f64; 2] { [p[(axis + 1) % 3], p[(axis + 2) % 3]] }

fn sign(points: &[Point3], ids: [usize; 3], axis: usize) -> Option<bool> {
    let [a, b, c] = ids.map(|id| project(points[id], axis));
    let turn = domain::turn(a, b, c);
    (turn.is_finite() && turn != 0.0).then_some(turn > 0.0)
}

fn overlaps(points: &[Point3], a: [usize; 3], b: [usize; 3], axis: usize) -> bool {
    let projected = |ids: [usize; 3]| {
        ids.map(|id| {
            let [x, y] = project(points[id], axis);
            Coord { x, y }
        })
    };
    triangle_interiors_overlap(projected(a), projected(b))
}

struct Group<'a> {
    points: &'a [Point3],
    polygons: &'a [Vec<usize>],
    ids: &'a [usize],
    pairs: Vec<[usize; 2]>,
    scaffold: Vec<usize>,
    splits: BTreeSet<EdgeKey>,
    contacts: BTreeSet<EdgeKey>,
    contact_uses: BTreeMap<(usize, EdgeKey), usize>,
}

impl<'a> Group<'a> {
    fn discover(
        points: &'a [Point3],
        polygons: &'a [Vec<usize>],
        ids: &'a [usize],
    ) -> Option<Self> {
        let mut owners = BTreeMap::<[usize; 3], Vec<usize>>::new();
        for &id in ids {
            owners
                .entry(cycle(triangle(&polygons[id])?))
                .or_default()
                .push(id);
        }
        let mut pairs = Vec::new();
        for (tri, owners_here) in &owners {
            if let Some(other) = owners.get(&cycle([tri[0], tri[2], tri[1]])) {
                if owners_here.len() != 1 || other.len() != 1 {
                    return None;
                }
                if owners_here[0] < other[0] {
                    pairs.push([owners_here[0], other[0]]);
                }
            }
        }
        if pairs.is_empty() {
            return None;
        }
        pairs.sort_unstable();
        let paired: BTreeSet<_> = pairs.iter().flatten().copied().collect();
        let scaffold: Vec<_> = ids
            .iter()
            .copied()
            .filter(|id| !paired.contains(id))
            .collect();
        if scaffold.is_empty() {
            return None;
        }
        let local = |which: &[usize]| {
            source_edge_incidence(which.iter().map(|&id| polygons[id].as_slice()))
        };
        let all = local(ids);
        let sheet = local(&paired.iter().copied().collect::<Vec<_>>());
        let support = local(&scaffold);
        if support
            .values()
            .any(|u| !matches!(u.as_slice(),[a,b] if a.0!=b.0 && a.1!=b.1))
        {
            return None;
        }
        let mut splits = BTreeSet::new();
        let mut contacts = BTreeSet::new();
        let mut contact_uses = BTreeMap::new();
        for (edge, uses) in &sheet {
            let count = uses.len();
            let total = all.get(edge)?.len();
            match (count, total) {
                (4, 4) => {
                    splits.insert(*edge);
                }
                (2, 2) => {}
                (2, 4) => {
                    splits.insert(*edge);
                    contacts.insert(*edge);
                    let all_uses = all.get(edge)?;
                    for &(local_id, forward) in all_uses {
                        let id = ids[local_id];
                        if !paired.contains(&id) {
                            let opposite: Vec<_> = all_uses
                                .iter()
                                .filter_map(|&(j, d)| {
                                    (d != forward && paired.contains(&ids[j])).then_some(ids[j])
                                })
                                .collect();
                            let [side] = opposite.as_slice() else {
                                return None;
                            };
                            contact_uses.insert((id, *edge), *side);
                        }
                    }
                }
                _ => return None,
            }
        }
        if contacts.is_empty()
            || all
                .iter()
                .any(|(e, u)| !sheet.contains_key(e) && u.len() != 2)
        {
            return None;
        }
        Some(Self {
            points,
            polygons,
            ids,
            pairs,
            scaffold,
            splits,
            contacts,
            contact_uses,
        })
    }

    fn chart(&self, axis: usize) -> Option<()> {
        // Select the positive side independently of input polygon order.
        let positive: Vec<_> = self
            .pairs
            .iter()
            .map(|p| {
                let a = triangle(&self.polygons[p[0]])?;
                let b = triangle(&self.polygons[p[1]])?;
                match (sign(self.points, a, axis)?, sign(self.points, b, axis)?) {
                    (true, false) => Some(a),
                    (false, true) => Some(b),
                    _ => None,
                }
            })
            .collect::<Option<_>>()?;
        let projected: Vec<_> = self.points.iter().map(|&p| project(p, axis)).collect();
        // Distinct chart vertices may not collapse to the same 2-D point.
        // This excludes point-pinched charts even when triangle interiors
        // do not overlap.
        let vertices: BTreeSet<_> = positive.iter().flatten().copied().collect();
        let mut keys = FxHashSet::default();
        for id in vertices {
            if !keys.insert(projected[id].map(coordinate_key)) {
                return None;
            }
        }
        // A single scaffold may carry several disjoint coincident sheets.
        // Certify each connected chart, then check all triangle pairs across
        // the complete collection, not merely those within one sheet.
        let rings: Vec<_> = positive.iter().map(|p| p.to_vec()).collect();
        for ids in vertex_groups(self.points.len(), &rings) {
            let loops = domain::boundary(ids.iter().map(|&id| rings[id].as_slice()))?;
            if !domain::valid_domain(&projected, &loops) {
                return None;
            }
        }
        for (i, &tri) in positive.iter().enumerate() {
            if positive[i + 1..]
                .iter()
                .any(|&b| overlaps(self.points, tri, b, axis))
                || self.scaffold.iter().any(|&id| {
                    triangle(&self.polygons[id]).is_none_or(|b| overlaps(self.points, tri, b, axis))
                })
            {
                return None;
            }
        }
        Some(())
    }

    fn witness(&self, axis: usize, options: CoincidentSheetOptions) -> Option<([Point3; 2], f64)> {
        let ids: BTreeSet<_> = self
            .scaffold
            .iter()
            .flat_map(|&id| self.polygons[id].iter().copied())
            .collect();
        let mut found = None::<([Point3; 2], f64)>;
        let mut range = None::<Interval>;
        for (i, &first_id) in ids.iter().enumerate() {
            for &second_id in ids.iter().skip(i + 1) {
                let first = self.points[first_id];
                let second = self.points[second_id];
                let first_projection = project(first, axis);
                let second_projection = project(second, axis);
                let transverse = first_projection
                    .into_iter()
                    .zip(second_projection)
                    .fold(Interval::point(0.0), |sum, (left, right)| {
                        sum.add_outward(
                            Interval::point(left)
                                .sub_outward(Interval::point(right))
                                .square(),
                        )
                    })
                    .sqrt()?
                    .hi;
                if transverse > options.positional_uncertainty {
                    continue;
                }
                let height =
                    Interval::point(first[axis]).sub_outward(Interval::point(second[axis]));
                if !height.directed() {
                    continue;
                }
                let gap_range = Interval::range(height.lo.abs(), height.hi.abs());
                if gap_range.lo <= options.positional_uncertainty {
                    continue;
                }
                let gap = gap_range.hi;
                // A larger conflicting observation must not disappear just
                // because it exceeds the allowed displacement.
                if !gap.is_finite() || gap * 0.5 > options.max_deviation {
                    return None;
                }
                range = Some(range.map_or(gap_range, |r| r.union(gap_range)));
                if found.as_ref().is_none_or(|(_, old)| gap < *old) {
                    found = Some(([first, second], gap));
                }
            }
        }
        // Do not arbitrarily choose between incompatible thickness observations.
        if range?.width() > options.positional_uncertainty {
            return None;
        }
        found
    }
}

#[derive(Clone, Copy)]
struct Sample {
    id: usize,
    weights: Weights,
}

struct Construction<'a> {
    group: &'a Group<'a>,
    axis: usize,
    height: f64,
    points: Vec<Point3>,
    midpoints: FxHashMap<(EdgeKey, bool), usize>,
    bound: f64,
}

impl Construction<'_> {
    fn sample(&mut self, tri: [usize; 3], weights: Weights, side: Option<bool>) -> Option<Sample> {
        let mut p = Point3::new(0.0, 0.0, 0.0);
        let mut reference = [Interval::point(0.0); 3];
        for (axis, coordinate) in reference.iter_mut().enumerate() {
            *coordinate = tri
                .iter()
                .zip(weights)
                .fold(Interval::point(0.0), |s, (&id, w)| {
                    s.add_outward(Interval::point(self.group.points[id][axis]).scale(f64::from(w)))
                })
                .checked_div(Interval::point(6.0))?;
            p[axis] = coordinate.mid();
        }
        if let Some(positive) = side {
            p[self.axis] += if positive { self.height } else { -self.height };
        }
        let error = reference
            .iter()
            .enumerate()
            .fold(Interval::point(0.0), |s, (axis, r)| {
                s.add_outward(Interval::point(p[axis]).sub_outward(*r).square())
            })
            .sqrt()?
            .hi;
        self.bound = self.bound.max(error);
        let id = self.points.len();
        self.points.push(p);
        Some(Sample { id, weights })
    }

    fn midpoint(&mut self, tri: [usize; 3], i: usize, side: bool) -> Option<Sample> {
        let mut weights = [3; 3];
        weights[(i + 2) % 3] = 0;
        let key = (edge_key(tri[i], tri[(i + 1) % 3]).0, side);
        if let Some(&id) = self.midpoints.get(&key) {
            return Some(Sample { id, weights });
        }
        let sample = self.sample(tri, weights, Some(side))?;
        self.midpoints.insert(key, sample.id);
        Some(sample)
    }

    fn polygon(&mut self, id: usize, paired: bool) -> Option<Vec<Face>> {
        let tri = triangle(&self.group.polygons[id])?;
        let side = if paired {
            Some(sign(self.group.points, tri, self.axis)?)
        } else {
            None
        };
        let mut ring = Vec::new();
        for i in 0..3 {
            ring.push(Sample {
                id: tri[i],
                weights: CORNERS[i],
            });
            let key = edge_key(tri[i], tri[(i + 1) % 3]).0;
            let split = if paired && self.group.splits.contains(&key) {
                side
            } else if let Some(&neighbor) = self.group.contact_uses.get(&(id, key)) {
                Some(sign(
                    self.group.points,
                    triangle(&self.group.polygons[neighbor])?,
                    self.axis,
                )?)
            } else {
                None
            };
            if let Some(s) = split {
                ring.push(self.midpoint(tri, i, s)?);
            }
        }
        if !paired && ring.len() == 3 {
            return Some(vec![(tri.to_vec(), SheetPolygonOrigin::Source(id))]);
        }
        let triangles = if !paired && ring.len() == 4 {
            let i = ring.iter().position(|v| !tri.contains(&v.id))?;
            ring.rotate_left(i);
            vec![[ring[0], ring[1], ring[2]], [ring[0], ring[2], ring[3]]]
        } else {
            let center = self.sample(tri, [2, 2, 2], side)?;
            ring.iter()
                .zip(ring.iter().cycle().skip(1))
                .map(|(&a, &b)| [a, b, center])
                .collect()
        };
        triangles
            .into_iter()
            .map(|t| {
                let ids = t.map(|s| s.id);
                if paired && sign(&self.points, ids, self.axis) != side {
                    return None;
                }
                // Reject degenerate generated scaffold facets as well.
                if !(0..3).any(|axis| sign(&self.points, ids, axis).is_some()) {
                    return None;
                }
                Some((
                    ids.to_vec(),
                    SheetPolygonOrigin::Subdivision {
                        source: id,
                        weights: t.map(|s| s.weights),
                    },
                ))
            })
            .collect()
    }
}

fn coordinate_key(x: f64) -> u64 { if x == 0.0 { 0 } else { x.to_bits() } }

fn point_key(p: Point3) -> [u64; 3] { [p.x, p.y, p.z].map(coordinate_key) }

fn separate_group(
    group: &Group<'_>,
    options: CoincidentSheetOptions,
) -> Option<(Vec<Point3>, Vec<Face>, SheetSeparation)> {
    let mut charts = (0..3).filter_map(|axis| {
        group.chart(axis)?;
        let (witness, gap) = group.witness(axis, options)?;
        Some((axis, witness, gap))
    });
    let (axis, witness, gap) = charts.next()?;
    if charts.next().is_some() {
        return None;
    }
    let mut c = Construction {
        group,
        axis,
        height: gap * 0.5,
        points: group.points.to_vec(),
        midpoints: FxHashMap::default(),
        bound: 0.0,
    };
    let paired: BTreeSet<_> = group.pairs.iter().flatten().copied().collect();
    let mut faces = Vec::new();
    for &id in group.ids {
        faces.extend(c.polygon(id, paired.contains(&id))?);
    }
    if !c.bound.is_finite() || c.bound > options.max_deviation {
        return None;
    }
    let mut keys: FxHashSet<_> = group.points.iter().copied().map(point_key).collect();
    let added = &c.points[group.points.len()..];
    if added
        .iter()
        .any(|&p| ![p.x, p.y, p.z].into_iter().all(f64::is_finite) || !keys.insert(point_key(p)))
    {
        return None;
    }
    let incidence = source_edge_incidence(faces.iter().map(|(f, _)| f.as_slice()));
    if incidence
        .values()
        .any(|u| !matches!(u.as_slice(),[a,b] if a.0!=b.0 && a.1!=b.1))
    {
        return None;
    }
    let affected = faces.iter().flat_map(|(f, _)| f.iter().copied()).collect();
    if !manifold_links(&faces, &affected) {
        return None;
    }
    let evidence = SheetSeparation {
        pairs: group.pairs.clone(),
        scaffold: group.scaffold.clone(),
        contacts: group
            .contacts
            .iter()
            .map(|e| e.map(|id| group.points[id]))
            .collect(),
        axis,
        thickness_witness: witness,
        deviation_upper_bound: c.bound,
    };
    Some((c.points, faces, evidence))
}

/// Generate a bounded hypothesis for reverse-coincident source sheets.
///
/// Requires a coherent, nonoverlapping axial chart and a surviving,
/// independently closed scaffold with unambiguous thickness evidence.
/// Unrelated or unprovable groups are preserved unchanged.
///
/// # Errors
/// Invalid input coordinates, indices or physical limits.
pub fn separate_coincident_source_sheets(
    mesh: &PolygonMesh,
    options: CoincidentSheetOptions,
) -> Result<Option<CoincidentSheetCandidate>, AnalyticRecoveryError> {
    if !options.positional_uncertainty.is_finite()
        || options.positional_uncertainty <= 0.0
        || !options.max_deviation.is_finite()
        || options.max_deviation <= 0.0
        || options.max_group_polygons == 0
    {
        return Err(AnalyticRecoveryError::InvalidOptions);
    }
    let (mut points, polygons) = welded_source_polygons(mesh)?;
    let mut faces = Vec::new();
    let mut separations = Vec::new();
    let mut bound = 0.0_f64;
    for ids in vertex_groups(points.len(), &polygons) {
        if ids.len() <= options.max_group_polygons
            && let Some((new_points, replacement, evidence)) =
                Group::discover(&points, &polygons, &ids).and_then(|g| separate_group(&g, options))
        {
            points = new_points;
            faces.extend(replacement);
            bound = bound.max(evidence.deviation_upper_bound);
            separations.push(evidence);
            continue;
        }
        faces.extend(
            ids.into_iter()
                .map(|id| (polygons[id].clone(), SheetPolygonOrigin::Source(id))),
        );
    }
    if separations.is_empty() {
        return Ok(None);
    }
    faces.sort_by_key(|(_, origin)| match origin {
        SheetPolygonOrigin::Source(id) | SheetPolygonOrigin::Subdivision { source: id, .. } => *id,
    });
    let (mesh, polygon_origins) = assemble(&points, faces);
    Ok(Some(CoincidentSheetCandidate {
        mesh,
        polygon_origins,
        separations,
        deviation_upper_bound: bound,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_mesh::{Faces, StandardAttributes};

    fn fixture(thickness: f64) -> PolygonMesh {
        let points = vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., -1., 0.),
            Point3::new(0., -1., thickness),
        ];
        let faces = [
            [0, 1, 2],
            [0, 2, 1],
            [0, 3, 1],
            [0, 1, 4],
            [0, 4, 3],
            [1, 3, 4],
        ];
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: points,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )
    }

    fn options() -> CoincidentSheetOptions {
        CoincidentSheetOptions {
            positional_uncertainty: 1e-6,
            max_deviation: 0.02,
            max_group_polygons: 64,
        }
    }

    #[test]
    fn attached_sheet_becomes_closed_manifold_without_dropping_source() {
        let mesh = fixture(0.02);
        let result = separate_coincident_source_sheets(&mesh, options())
            .unwrap()
            .unwrap();
        assert_eq!(result.separations.len(), 1);
        assert_eq!(result.separations[0].axis, 2);
        assert!((0.01..0.010_001).contains(&result.deviation_upper_bound));
        let sources: BTreeSet<_> = result
            .polygon_origins
            .iter()
            .map(|o| match o {
                SheetPolygonOrigin::Source(id)
                | SheetPolygonOrigin::Subdivision { source: id, .. } => *id,
            })
            .collect();
        assert_eq!(sources, (0..6).collect());
        let (_, polys) = welded_source_polygons(&result.mesh).unwrap();
        assert!(
            source_edge_incidence(polys.iter().map(Vec::as_slice))
                .values()
                .all(|u| matches!(u.as_slice(),[a,b] if a.1!=b.1))
        );
    }

    fn multiple_sheets_fixture(other_thickness: f64) -> PolygonMesh {
        let mut points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, -1.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
        ];
        points.extend([
            Point3::new(0.0, 0.0, -0.02),
            Point3::new(1.0, 0.0, -0.02),
            Point3::new(1.0, -1.0, -other_thickness),
            Point3::new(0.0, -1.0, -0.02),
            Point3::new(0.5, 1.0, 0.0),
            Point3::new(0.5, -2.0, 0.0),
        ]);
        let mut faces = vec![
            [0, 3, 2],
            [0, 2, 1],
            [4, 6, 7],
            [4, 5, 6],
            [0, 1, 8],
            [0, 8, 1],
            [2, 3, 9],
            [2, 9, 3],
        ];
        let ring = [0, 3, 2, 1];
        for (a, b) in domain::edges(&ring) {
            faces.extend([[b, a, a + 4], [b, a + 4, b + 4]]);
        }
        PolygonMesh::new_unchecked(
            StandardAttributes {
                positions: points,
                ..Default::default()
            },
            Faces::from_iter(faces),
        )
    }

    #[test]
    fn disjoint_sheet_domains_on_one_scaffold_are_both_recovered() {
        let mesh = multiple_sheets_fixture(0.02);
        let result = separate_coincident_source_sheets(&mesh, options())
            .unwrap()
            .unwrap();
        assert_eq!(result.separations.len(), 1);
        assert_eq!(result.separations[0].pairs.len(), 2);
        assert_eq!(result.separations[0].contacts.len(), 2);
        let (_, polys) = welded_source_polygons(&result.mesh).unwrap();
        assert!(
            source_edge_incidence(polys.iter().map(Vec::as_slice))
                .values()
                .all(|u| matches!(u.as_slice(), [a,b] if a.1 != b.1))
        );
        assert!(
            mesh.positions()
                .iter()
                .all(|p| result.mesh.positions().contains(p))
        );
    }

    #[test]
    fn conflicting_thickness_is_not_discarded_by_the_budget() {
        let mut limits = options();
        limits.max_deviation = 0.015;
        assert!(
            separate_coincident_source_sheets(&multiple_sheets_fixture(0.04), limits)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn insufficient_geometry_allowance_or_missing_thickness_declines_repair() {
        let mut limits = options();
        limits.max_deviation = 0.005;
        assert!(
            separate_coincident_source_sheets(&fixture(0.02), limits)
                .unwrap()
                .is_none()
        );
        assert!(
            separate_coincident_source_sheets(&fixture(0.0), options())
                .unwrap()
                .is_none()
        );
    }
}
