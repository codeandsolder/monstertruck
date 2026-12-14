//! Native tensor-product screw sweep with shared exact section and rail topology.

use crate::{
    Curve, Edge, Face, Result, Shell, Solid, Surface, Vertex, VertexId, Wire, errors::Error,
};
use monstertruck_geometry::{prelude::*, rational_screw::RationalScrewMotion};
use rustc_hash::FxHashMap as Map;

fn section_curves(face: &Face, motion: RationalScrewMotion) -> Result<Vec<BsplineCurve<Vector4>>> {
    let Surface::Plane(plane) = face.oriented_surface() else {
        return Err(Error::InvalidRationalScrewProfile);
    };
    let normal = plane.normal();
    let axis = motion.axis();
    let origin = motion.origin();
    if normal.dot(&axis).abs() > monstertruck_core::tolerance::DEFAULT_NUMERICAL_TOLERANCES.angular
        || normal.dot(&(origin - plane.origin())).abs() > KERNEL_EPSILON
    {
        return Err(Error::InvalidRationalScrewProfile);
    }
    // Orient the radial half-plane from the cap's outward normal and
    // direction of motion. A positive-radius meridian section then has
    // positive oriented sweep Jacobian throughout each circular span.
    let radial = normal.cross(&axis) * motion.angle_rad().signum();
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let curves = face
        .edge_iter()
        .map(|edge| {
            let curve = edge
                .oriented_curve()
                .try_into_homogeneous_bspline_curve()
                .ok_or(Error::InvalidRationalScrewProfile)?;
            for pole in curve.control_points() {
                if !pole.w.is_finite() || pole.w <= 0.0 {
                    return Err(Error::InvalidRationalScrewProfile);
                }
                let point = Point3::new(pole.x / pole.w, pole.y / pole.w, pole.z / pole.w);
                let local = point - origin;
                let rho = local.dot(&radial);
                let z = local.dot(&axis);
                if !rho.is_finite()
                    || rho <= KERNEL_EPSILON
                    || !z.is_finite()
                    || local.dot(&normal).abs() > KERNEL_EPSILON
                {
                    return Err(Error::InvalidRationalScrewProfile);
                }
                low = low.min(z);
                high = high.max(z);
            }
            Ok(curve)
        })
        .collect::<Result<Vec<_>>>()?;
    if curves.is_empty() {
        return Err(Error::InvalidRationalScrewProfile);
    }
    // Equal azimuths on successive turns have at least this axial
    // separation. A positive-weight control hull bounds the full section,
    // not just its vertices, so this excludes overlap between turns.
    if motion.angle_rad().abs() >= std::f64::consts::TAU
        && high - low + KERNEL_EPSILON
            >= 2.0f64.mul_add(-motion.max_axial_deviation_mm(), motion.pitch_mm().abs())
    {
        return Err(Error::OverlappingRationalScrewTurns);
    }
    Ok(curves)
}

fn shared_rail(
    rails: &mut Map<VertexId, Edge>,
    start: &Vertex,
    end: &Vertex,
    motion: RationalScrewMotion,
) -> Result<Edge> {
    if let Some(rail) = rails.get(&start.id()) {
        if rail.back() != end {
            return Err(Error::UnexpectedCompositeSweepTopology);
        }
        return Ok(rail.clone());
    }
    let curve = motion
        .curve(start.point())
        .ok_or(Error::InvalidRationalScrewProfile)?;
    let edge = Edge::new(start, end, Curve::NurbsCurve(curve))?;
    if !edge.is_geometric_consistent() {
        return Err(Error::UnexpectedCompositeSweepTopology);
    }
    rails.insert(start.id(), edge.clone());
    Ok(edge)
}

pub(super) fn side_faces(
    start: &Face,
    end: &Face,
    motion: RationalScrewMotion,
) -> Result<Vec<Face>> {
    let profiles = section_curves(start, motion)?;
    let start_edges = start.edge_iter().collect::<Vec<_>>();
    let end_edges = end.edge_iter().collect::<Vec<_>>();
    if start_edges.len() != end_edges.len() {
        return Err(Error::UnexpectedCompositeSweepTopology);
    }
    let mut rails = Map::default();
    let transform = motion.end_transform();
    start_edges
        .into_iter()
        .zip(end_edges)
        .zip(profiles)
        .map(|((from, to), profile)| {
            if transform
                .transform_point(&from.front().point())
                .distance(to.front().point())
                > KERNEL_EPSILON
                || transform
                    .transform_point(&from.back().point())
                    .distance(to.back().point())
                    > KERNEL_EPSILON
            {
                return Err(Error::UnexpectedCompositeSweepTopology);
            }
            let front = shared_rail(&mut rails, from.front(), to.front(), motion)?;
            let back = shared_rail(&mut rails, from.back(), to.back(), motion)?;
            let surface = motion
                .surface(&profile)
                .ok_or(Error::InvalidRationalScrewProfile)?;
            // The oriented profile curve is U, motion is V. Its boundary is
            // the positive parameter rectangle, with both rails shared by
            // their neighboring faces through the original vertex identity.
            let wire = Wire::from(vec![from, back, to.inverse(), front.inverse()]);
            let face = Face::new(vec![wire], Surface::NurbsSurface(surface))?;
            Ok(face)
        })
        .collect()
}

/// Sweep an oriented planar meridian section through the authored rational
/// screw motion, preserving its exact profile curves and shared rail edges.
///
/// # Errors
/// Returns an error for an invalid meridian profile, possible overlapping
/// turns, invalid generated topology, or a degenerate motion boundary.
pub fn rational_screw_sweep(face: &Face, motion: RationalScrewMotion) -> Result<Solid> {
    let end = super::transformed(face, motion.end_transform());
    let sides = side_faces(face, &end, motion)?;
    let mut shell = Shell::from(vec![face.inverse()]);
    shell.extend(sides);
    shell.push(end);
    Ok(Solid::new(vec![shell])?)
}
