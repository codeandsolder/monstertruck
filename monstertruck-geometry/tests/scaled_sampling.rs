//! Chord sampling must retain the requested accuracy after changing units.

use anyhow::Context;
use monstertruck_geometry::prelude::*;

#[test]
fn scaled_circle_respects_world_space_chord() -> anyhow::Result<()> {
    let curve =
        Processor::with_transform(UnitCircle::<Point3>::new(), Matrix4::new_scaling(1000.0));
    let tolerance = 0.0001;
    let range = (0.0, 0.1);
    let divisions = [
        curve.parameter_division(range, tolerance),
        curve
            .try_parameter_division(range, tolerance)
            .context("valid world-space chord")?,
    ];
    for (parameters, points) in divisions {
        assert_eq!(parameters.len(), points.len());
        assert_eq!(parameters.first().copied(), Some(range.0));
        assert_eq!(parameters.last().copied(), Some(range.1));
        assert!(parameters.windows(2).zip(points.windows(2)).all(|(t, p)| {
            curve
                .evaluate(f64::midpoint(t[0], t[1]))
                .distance(p[0].midpoint(p[1]))
                <= tolerance
        }));
    }
    Ok(())
}

#[test]
fn scaled_sphere_respects_world_space_chord() {
    let surface = Processor::with_transform(
        Sphere::new(Point3::origin(), 1.0),
        Matrix4::new_scaling(1000.0),
    );
    let tolerance = 0.0001;
    let range = ((1.5, 1.52), (0.0, 0.02));
    let (latitudes, longitudes) = surface.parameter_division(range, tolerance);
    assert!(latitudes.len() > 2 && longitudes.len() > 2);
    assert!(latitudes.windows(2).all(|u| longitudes.iter().all(|&v| {
        let chord = surface
            .evaluate(u[0], v)
            .midpoint(surface.evaluate(u[1], v));
        surface
            .evaluate(f64::midpoint(u[0], u[1]), v)
            .distance(chord)
            <= tolerance
    })));
    assert!(longitudes.windows(2).all(|v| latitudes.iter().all(|&u| {
        let chord = surface
            .evaluate(u, v[0])
            .midpoint(surface.evaluate(u, v[1]));
        surface
            .evaluate(u, f64::midpoint(v[0], v[1]))
            .distance(chord)
            <= tolerance
    })));
}
