//! Shared source curves must satisfy all structurally known incident carriers
//! before individual faces are refined. Never introduce face-local trim samples.

use super::{
    HashMap, KERNEL_EPSILON, PolylineCurve, PolylineableCurve, sample_curve_with_min_points,
};
use monstertruck_core::analytic_support::AnalyticFacetModel;
use monstertruck_geometry::meridian_carrier::measure_analytic_facet;
use std::hash::Hash;

enum ChainAccuracy {
    Qualified,
    Refine,
    Unqualified,
}

fn check_chain(
    samples: &PolylineCurve,
    carriers: &[&AnalyticFacetModel],
    tolerance: f64,
) -> ChainAccuracy {
    let mut needs_refinement = false;
    for model in carriers {
        let within = |points| {
            measure_analytic_facet(model, points, tolerance).is_some_and(|bound| bound <= tolerance)
        };
        for pair in samples.windows(2) {
            if within([pair[0], pair[1], pair[1]]) {
                continue;
            }
            if !within([pair[0]; 3]) || !within([pair[1]; 3]) {
                // A denser sample chain cannot reconcile an off-carrier
                // source endpoint. Keep this separate from tessellation.
                return ChainAccuracy::Unqualified;
            }
            needs_refinement = true;
        }
    }
    if needs_refinement {
        ChainAccuracy::Refine
    } else {
        ChainAccuracy::Qualified
    }
}

/// Refine only a shared chord which fails a continuous incident-carrier
/// bound, and retain a replacement only if every known incident carrier
/// can qualify the new chain. The source curve itself is unchanged.
pub(super) fn refined_chain(
    original: &impl PolylineableCurve,
    samples: &PolylineCurve,
    carriers: &[&AnalyticFacetModel],
    tolerance: f64,
) -> Option<PolylineCurve> {
    if !matches!(
        check_chain(samples, carriers, tolerance),
        ChainAccuracy::Refine
    ) {
        return None;
    }
    let mut chord = tolerance;
    loop {
        if chord <= KERNEL_EPSILON || !chord.is_finite() {
            break;
        }
        chord = (chord * 0.5).max(KERNEL_EPSILON);
        let candidate = sample_curve_with_min_points(original, chord, samples.len());
        if candidate == *samples {
            continue;
        }
        match check_chain(&candidate, carriers, tolerance) {
            ChainAccuracy::Qualified => return Some(candidate),
            ChainAccuracy::Unqualified => return None,
            ChainAccuracy::Refine => {}
        }
    }
    None
}

/// Collect incident models once per face, then refine each common edge
/// exactly once. Return the replaced chains for projection rollback.
pub(super) fn refine_incident_chains<F, K: Clone + Eq + Hash>(
    faces: &[F],
    incidence: &[Vec<K>],
    model: impl Fn(&F) -> Option<AnalyticFacetModel>,
    mut refine: impl FnMut(&K, &[&AnalyticFacetModel]) -> Option<PolylineCurve>,
) -> HashMap<K, PolylineCurve> {
    let models = faces.iter().map(model).collect::<Vec<_>>();
    let mut carriers = HashMap::<K, Vec<&AnalyticFacetModel>>::default();
    for (model, edges) in models.iter().zip(incidence) {
        let Some(model) = model else {
            continue;
        };
        for edge in edges {
            let incident = carriers.entry(edge.clone()).or_default();
            if !incident.iter().any(|other| std::ptr::eq(*other, model)) {
                incident.push(model);
            }
        }
    }
    carriers
        .into_iter()
        .filter_map(|(edge, models)| {
            let previous = refine(&edge, &models)?;
            Some((edge, previous))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use monstertruck_core::analytic_support::AnalyticSupport;
    use monstertruck_geometry::prelude::{
        EuclideanSpace, MetricSpace, ParametricCurve, Point3, UnitCircle, Vector3,
    };
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn common_rim_refines_on_source_curve_for_every_incident_carrier() {
        let curve = UnitCircle::<Point3>::new();
        let coarse = (0..=4)
            .map(|i| curve.evaluate(f64::from(i) * FRAC_PI_2))
            .collect::<PolylineCurve>();
        let sphere = AnalyticFacetModel::new(AnalyticSupport::Sphere {
            center: Point3::origin(),
            radius: 1.0,
        });
        let plane = AnalyticFacetModel::new(AnalyticSupport::Plane {
            origin: Point3::origin(),
            normal: Vector3::unit_z(),
        });
        let tolerance = 0.05;
        let refined = refined_chain(&curve, &coarse, &[&sphere, &plane], tolerance)
            .expect("coarse rim chords exceed the spherical sagitta budget");
        assert!(refined.len() > coarse.len());
        assert_eq!(refined.first(), coarse.first());
        assert_eq!(refined.last(), coarse.last());
        for pair in refined.windows(2) {
            for point in pair {
                assert!((point.distance(Point3::origin()) - 1.0).abs() <= 1.0e-12);
                assert!(point.z.abs() <= 1.0e-12);
            }
            // For equal-radius endpoints, the chord midpoint is the
            // maximum inward radial error along the entire chord.
            let midpoint = pair[0].midpoint(pair[1]);
            assert!(1.0 - midpoint.distance(Point3::origin()) <= tolerance);
        }
        // Inconsistent source geometry cannot be repaired by denser samples.
        let incompatible = AnalyticFacetModel::new(AnalyticSupport::Sphere {
            center: Point3::origin(),
            radius: 0.9,
        });
        assert!(refined_chain(&curve, &coarse, &[&sphere, &incompatible], tolerance).is_none());
    }
}
