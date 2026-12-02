//! Resolution-aware filtering of complete competing shell partitions.
//! A witnessed common slab is a sufficient certificate that a shell's
//! thickness is not resolvable under the declared position uncertainty.
//! It is not a volume cutoff, a geometry edit, or a claim of exact overlap.
use super::{InputPolygon, SourcePlanarCollapse};
use crate::Point3;
use monstertruck_planar::interval::Interval;
use std::collections::BTreeMap;

pub(super) struct Filter<'a> {
    positions: &'a [Point3],
    polygons: &'a [InputPolygon],
    classes: &'a [usize],
    representatives: BTreeMap<usize, &'a [usize]>,
    uncertainty: f64,
    tested: BTreeMap<Vec<usize>, Option<SourcePlanarCollapse>>,
}

impl<'a> Filter<'a> {
    pub(super) fn new(
        positions: &'a [Point3],
        polygons: &'a [InputPolygon],
        fragments: &[&'a [usize]],
        classes: &'a [usize],
        uncertainty: f64,
    ) -> Self {
        let mut representatives = BTreeMap::new();
        for (&class, &fragment) in classes.iter().zip(fragments) {
            representatives.entry(class).or_insert(fragment);
        }
        Self {
            positions,
            polygons,
            classes,
            representatives,
            uncertainty,
            tested: BTreeMap::new(),
        }
    }

    pub(super) fn accept(&mut self, roots: &[usize], remaining: &mut usize) -> Option<bool> {
        let mut groups = BTreeMap::<usize, Vec<usize>>::new();
        for (&root, &class) in roots.iter().zip(self.classes) {
            groups.entry(root).or_default().push(class);
        }
        for mut group in groups.into_values() {
            group.sort_unstable();
            // The quotient classes have identical oriented geometric
            // coverage, hence identical extrema along any plane normal.
            if let Some(witness) = self.tested.get(&group) {
                if witness.is_some() {
                    return Some(false);
                }
                continue;
            }
            let ids = group
                .iter()
                .flat_map(|class| self.representatives[class].iter().copied())
                .collect::<Vec<_>>();
            let cost = ids.iter().try_fold(0usize, |cost, &id| {
                cost.checked_add(self.polygons[id].vertices.len())
            })?;
            *remaining = remaining.checked_sub(cost)?;
            let witness = collapse(self.positions, self.polygons, &ids, self.uncertainty).map(
                |displacement| SourcePlanarCollapse {
                    polygons: ids,
                    displacement,
                    uncertainty: self.uncertainty,
                },
            );
            let rejected = witness.is_some();
            self.tested.insert(group, witness);
            if rejected {
                return Some(false);
            }
        }
        Some(true)
    }

    pub(super) fn witnesses(self) -> Vec<SourcePlanarCollapse> {
        self.tested.into_values().flatten().collect()
    }
}

fn collapse(
    positions: &[Point3],
    polygons: &[InputPolygon],
    ids: &[usize],
    uncertainty: f64,
) -> Option<f64> {
    // Any nonzero plane normal supplies a possible slab witness. Failure
    // using the representative source normal is inconclusive, never an
    // assertion that the shell has a minimum positive thickness.
    let first = &polygons[*ids.first()?];
    let origin = positions[*first.vertices.first()?];
    let normal = [first.normal.x, first.normal.y, first.normal.z].map(Interval::point);
    let norm = normal
        .iter()
        .fold(Interval::point(0.0), |sum, n| sum.add_outward(n.square()))
        .sqrt()?;
    if norm.lo <= 0.0 {
        return None;
    }
    let mut slab = Interval::point(0.0);
    for &id in ids {
        for &vertex in &polygons[id].vertices {
            let p = positions[vertex];
            let delta = [p.x, p.y, p.z].map(Interval::point);
            let anchor = [origin.x, origin.y, origin.z].map(Interval::point);
            let projection = delta
                .into_iter()
                .zip(anchor)
                .zip(normal)
                .fold(Interval::point(0.0), |sum, ((value, base), n)| {
                    sum.add_outward(value.sub_outward(base).mul_outward(n))
                });
            if !projection.finite() {
                return None;
            }
            slab = slab.union(projection);
        }
    }
    let bound = Interval::point(slab.width())
        .scale(0.5)
        .checked_div(norm)?
        .hi;
    (bound <= uncertainty).then_some(bound)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{KERNEL_EPSILON, mesh_recovery::input_polygon_from_ids};

    #[test]
    fn slab_witness_depends_on_declared_resolution_not_volume()
    -> Result<(), Box<dyn std::error::Error>> {
        let positions = [
            Point3::new(1e6, 0.0, 0.0),
            Point3::new(1e6 + 1.0, 0.0, 0.0),
            Point3::new(1e6, 1.0, 0.0),
            Point3::new(1e6 + 1.0, 1.0, 1e-8),
        ];
        let faces = [[0, 1, 2], [1, 3, 2], [0, 3, 1], [0, 2, 3]];
        let polygons = faces
            .into_iter()
            .enumerate()
            .map(|(i, f)| input_polygon_from_ids(&positions, f.to_vec(), i, KERNEL_EPSILON))
            .collect::<Result<Vec<_>, _>>()?;
        assert!(collapse(&positions, &polygons, &[0, 1, 2, 3], 1e-9).is_none());
        let bound = collapse(&positions, &polygons, &[0, 1, 2, 3], 1e-6).ok_or("slab witness")?;
        assert!((5e-9..5.001e-9).contains(&bound));
        Ok(())
    }
}
