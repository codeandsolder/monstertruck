//! Geometric recognition of the complete STEP/native IO surface carrier.

use super::{Curve3D, ElementarySurface, Surface, SweepSurface};
use monstertruck_geometry::analytic_carrier::AnalyticCarrier;

/// Certify an exact oriented analytic carrier independently of trim and
/// STEP entity spelling.
///
/// Line-generated revolutions can be cylinders or
/// cones, even when represented as a generic sweep. This does not certify
/// a bounded face or admit a declared elementary type for same-domain
/// topology normalization.
#[must_use = "inspect whether the full analytic carrier was certified"]
pub fn analytic_surface_carrier(surface: &Surface) -> Option<AnalyticCarrier> {
    match surface {
        Surface::Elementary(ElementarySurface::Plane(plane)) => AnalyticCarrier::plane(plane),
        Surface::Elementary(ElementarySurface::Sphere(sphere)) => AnalyticCarrier::sphere_pose(
            sphere.entity().0.center(),
            sphere.entity().0.radius(),
            *sphere.transform(),
            sphere.orientation(),
        ),
        Surface::Elementary(
            ElementarySurface::CylindricalSurface(revolution)
            | ElementarySurface::ConicalSurface(revolution),
        ) => AnalyticCarrier::linear_revolution(
            *revolution.entity().entity_curve(),
            revolution.entity().origin(),
            revolution.entity().axis(),
            *revolution.transform(),
            revolution.orientation(),
        ),
        Surface::Elementary(ElementarySurface::ToroidalSurface(torus)) => {
            AnalyticCarrier::torus(torus)
        }
        Surface::Sweep(SweepSurface::RevolutionSurface(revolution)) => {
            let Curve3D::Line(line) = revolution.entity().entity_curve() else {
                return None;
            };
            AnalyticCarrier::linear_revolution(
                *line,
                revolution.entity().origin(),
                revolution.entity().axis(),
                *revolution.transform(),
                revolution.orientation(),
            )
        }
        Surface::Bspline(_)
        | Surface::Nurbs(_)
        | Surface::Sweep(SweepSurface::ExtrusionSurface(_)) => None,
    }
}
