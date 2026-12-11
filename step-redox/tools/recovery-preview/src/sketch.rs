use anyhow::{Result, ensure};
use monstertruck_core::tolerance::KERNEL_EPSILON;
use monstertruck_modeling::{
    BoundedCurve, BsplineCurve, Curve, KnotVector, NurbsCurve, Point3, algo,
};
use serde::Serialize;
use step_redox::cad_ir::{Axis3, CadNode, Curve2d, Profile2d};

/// Display-only samples of the recovered profile in its own millimetre plane.
/// Each curve stays separate, including curves on interior loops.
#[derive(Debug, Serialize)]
pub struct ProfileSketch {
    pub label: String,
    pub loops: Vec<Vec<Vec<[f64; 2]>>>,
    pub axis: Option<Axis3>,
    pub error: Option<String>,
}

impl ProfileSketch {
    fn new(label: String, profile: &Profile2d, axis: Option<Axis3>) -> Self {
        let loops = profile
            .loops
            .iter()
            .map(|wire| wire.curves.iter().map(curve_points).collect())
            .collect::<Result<Vec<_>>>();
        match loops {
            Ok(loops) => Self {
                label,
                loops,
                axis,
                error: None,
            },
            Err(error) => Self {
                label,
                loops: Vec::new(),
                axis,
                error: Some(error.to_string()),
            },
        }
    }
}

pub fn sketches(node: &CadNode) -> Vec<ProfileSketch> {
    let base = |profile, axis| vec![ProfileSketch::new("Base sketch".into(), profile, axis)];
    match node {
        CadNode::Extrude { profile, .. } | CadNode::Sweep { profile, .. } => base(profile, None),
        CadNode::Revolve { profile, axis, .. } => base(profile, Some(*axis)),
        CadNode::Loft { sections } => sections
            .iter()
            .enumerate()
            .map(|(index, section)| {
                ProfileSketch::new(format!("Section {}", index + 1), &section.profile, None)
            })
            .collect(),
        _ => Vec::new(),
    }
}

fn control_points(points: &[[f64; 2]]) -> Vec<Point3> {
    points
        .iter()
        .map(|&[x, y]| Point3::new(x, y, 0.0))
        .collect()
}

fn spline_points(curve: &Curve, controls: &[[f64; 2]], knots: Option<&[f64]>) -> Vec<[f64; 2]> {
    let (min, max) = controls.iter().fold(
        ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
        |(min, max), p| {
            (
                std::array::from_fn(|i| min[i].min(p[i])),
                std::array::from_fn(|i| max[i].max(p[i])),
            )
        },
    );
    let span = (max[0] - min[0]).max(max[1] - min[1]);
    // The local sketch, not the finished solid, determines display detail.
    let chord = (span * 0.0001).max(KERNEL_EPSILON);
    let (start, end) = curve.range_tuple();
    // Never approximate across an internal knot without sampling it. A very
    // short spline span can contain a feature missed by a whole-range chord
    // test, including a piecewise-linear corner.
    let mut points = Vec::new();
    let mut first = start;
    for last in knots
        .into_iter()
        .flatten()
        .copied()
        .filter(|&knot| knot > start && knot < end)
        .chain(std::iter::once(end))
    {
        if last <= first {
            continue;
        }
        let (_, span_points) = algo::curve::parameter_division(curve, (first, last), chord);
        points.extend(
            span_points
                .into_iter()
                .skip(usize::from(!points.is_empty()))
                .map(|p| [p.x, p.y]),
        );
        first = last;
    }
    points
}

fn curve_points(curve: &Curve2d) -> Result<Vec<[f64; 2]>> {
    let points = match curve {
        Curve2d::Line { start_mm, end_mm } => vec![*start_mm, *end_mm],
        Curve2d::CircleArc {
            center_mm: [x, y],
            radius_mm,
            start_angle_rad,
            end_angle_rad,
        } => {
            let sweep = end_angle_rad - start_angle_rad;
            ensure!(
                radius_mm.is_finite() && *radius_mm > 0.0 && sweep.is_finite(),
                "invalid sketch arc"
            );
            // At least 128 segments per full turn, including directed full circles.
            #[expect(
                clippy::cast_possible_truncation,
                reason = "finite segment count is rounded up and clamped to 1..=128"
            )]
            #[expect(
                clippy::cast_sign_loss,
                reason = "the segment count is clamped to a positive range"
            )]
            let segments = (sweep.abs() * 128.0 / std::f64::consts::TAU)
                .ceil()
                .clamp(1.0, 128.0) as u32;
            (0..=segments)
                .map(|i| {
                    let angle = sweep.mul_add(f64::from(i) / f64::from(segments), *start_angle_rad);
                    [
                        radius_mm.mul_add(angle.cos(), *x),
                        radius_mm.mul_add(angle.sin(), *y),
                    ]
                })
                .collect()
        }
        Curve2d::Bezier { control_points_mm } => {
            ensure!(control_points_mm.len() >= 2, "invalid sketch Bezier curve");
            let curve = BsplineCurve::new(
                KnotVector::bezier_knot(control_points_mm.len() - 1),
                control_points(control_points_mm),
            )?;
            spline_points(&Curve::BsplineCurve(curve), control_points_mm, None)
        }
        Curve2d::BSpline {
            degree,
            control_points_mm,
            knots,
            weights,
        } => {
            ensure!(
                control_points_mm
                    .len()
                    .checked_add(*degree)
                    .and_then(|n| n.checked_add(1))
                    == Some(knots.len()),
                "invalid sketch spline dimensions"
            );
            let curve = BsplineCurve::new(
                KnotVector::from(knots.clone()),
                control_points(control_points_mm),
            )?;
            let curve = if let Some(weights) = weights {
                Curve::NurbsCurve(NurbsCurve::try_from_bspline_and_weights(
                    curve,
                    weights.clone(),
                )?)
            } else {
                Curve::BsplineCurve(curve)
            };
            spline_points(&curve, control_points_mm, Some(knots))
        }
    };
    ensure!(
        points.len() >= 2 && points.iter().flatten().all(|p| p.is_finite()),
        "invalid sketch curve samples"
    );
    Ok(points)
}

#[cfg(test)]
mod tests {
    use super::*;
    use step_redox::cad_ir::{LoftSection, ProfileLoop, RigidTransform, SweepPath3d};

    #[test]
    fn sketches_preserve_holes_curves_and_revolution_axis() -> Result<()> {
        let circle = |radius| ProfileLoop {
            curves: vec![Curve2d::CircleArc {
                center_mm: [4.0, -2.0],
                radius_mm: radius,
                start_angle_rad: 0.0,
                end_angle_rad: -std::f64::consts::TAU,
            }],
        };
        let axis = Axis3 {
            origin_mm: [0.0, 0.0, 0.0],
            direction: [0.0, 1.0, 0.0],
        };
        let node = CadNode::Revolve {
            profile: Profile2d {
                loops: vec![circle(3.0), circle(1.0)],
            },
            axis,
            angle_rad: std::f64::consts::PI,
        };
        let result = sketches(&node);
        let sketch = result
            .first()
            .ok_or_else(|| anyhow::anyhow!("missing profile"))?;
        assert!(sketch.error.is_none());
        assert_eq!(sketch.axis, Some(axis));
        assert_eq!(sketch.loops.len(), 2);
        for (wire, radius) in sketch.loops.iter().zip([3.0, 1.0]) {
            assert!(wire[0].len() > 100);
            for &[x, y] in &wire[0] {
                assert!(((x - 4.0).hypot(y + 2.0) - radius).abs() < 1e-8);
            }
            assert!(wire[0][1][1] < -2.0, "arc direction was reversed");
        }
        Ok(())
    }

    #[test]
    fn rational_spline_is_not_a_control_polygon() -> Result<()> {
        let points = curve_points(&Curve2d::BSpline {
            degree: 2,
            control_points_mm: vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            weights: Some(vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0]),
        })?;
        assert!(points.len() > 3);
        assert!(points.iter().all(|p| (p[0].hypot(p[1]) - 1.0).abs() < 1e-8));
        assert!(points.iter().any(|p| (p[0] - p[1]).abs() < 1e-8));
        Ok(())
    }

    #[test]
    fn short_internal_spline_span_is_visible() -> Result<()> {
        // The large, narrow peak disappears when a single chord test is
        // performed over the complete domain.
        let points = curve_points(&Curve2d::BSpline {
            degree: 1,
            control_points_mm: vec![[0.0, 0.0], [0.01, 10.0], [0.02, 0.0], [1.0, 0.0]],
            knots: vec![0.0, 0.0, 0.01, 0.02, 1.0, 1.0],
            weights: None,
        })?;
        assert!(points.iter().any(|p| p[1] > 9.99));
        assert!(
            points
                .iter()
                .any(|p| (p[0] - 0.02).abs() < 1e-8 && p[1].abs() < 1e-8)
        );
        Ok(())
    }

    #[test]
    fn every_loft_section_and_sweep_base_is_available() -> Result<()> {
        let profile = Profile2d::polygon(vec![[0.0, 0.0], [2.0, 0.0], [0.0, 1.0]])?;
        let section = |profile| LoftSection {
            profile,
            transform: RigidTransform::identity(),
        };
        let second = Profile2d::polygon(vec![[0.0, 0.0], [5.0, 0.0], [0.0, 1.0]])?;
        let loft = CadNode::Loft {
            sections: vec![section(profile.clone()), section(second)],
        };
        let sections = sketches(&loft);
        assert_eq!(sections.len(), 2);
        assert_eq!(sections[1].loops[0][0][1], [5.0, 0.0]);
        let sweep = CadNode::Sweep {
            profile,
            path: SweepPath3d {
                initial_transform: RigidTransform::identity(),
                segments: Vec::new(),
                closed: false,
            },
        };
        assert_eq!(sketches(&sweep)[0].loops[0][0][1], [2.0, 0.0]);
        Ok(())
    }
}
