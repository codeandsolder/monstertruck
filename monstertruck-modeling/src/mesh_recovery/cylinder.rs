//! Reconstruct likely circular cylinders from the two cap rings of an STL.
//!
//! An STL faceted cylinder is not geometrically identical to its continuous
//! precursor. The recovered analytic candidate carries radial and chord errors.

use super::sample_fit::fit_circle;
use super::{
    InputPolygon, MeshRecoveryError, PlanarPatch, PlanarRecoveryOptions, PreparedPlanarMesh,
    RecoveredPlanarMesh, positive_source_volume, prepare_planar_mesh,
};
use crate::{Face, InnerSpace, Point3, Shell, Solid, Vector3, builder};
use monstertruck_geometry::meridian_carrier::LinearMeridian;
use monstertruck_mesh::PolygonMesh;
use monstertruck_topology::shell::ShellCondition;
use std::collections::HashSet;
use std::f64::consts::{FRAC_PI_2, TAU};

/// Limits for recognizing a closed two-ring sampled cylindrical solid.
#[derive(Clone, Copy, Debug)]
pub struct CylinderRecoveryOptions {
    /// Planar recovery options for locating both cap boundaries.
    pub planar: PlanarRecoveryOptions,
    /// Maximum radius deviation of resolved feature-boundary samples.
    pub max_radial_residual: f64,
    /// Upper bound on facet-to-cylinder deviation including chord sagitta.
    pub max_surface_deviation: f64,
    /// Minimum circumference samples per end cap.
    pub min_ring_vertices: usize,
}

impl Default for CylinderRecoveryOptions {
    fn default() -> Self {
        Self {
            planar: PlanarRecoveryOptions::default(),
            max_radial_residual: 1.0e-5,
            max_surface_deviation: 0.05,
            min_ring_vertices: 12,
        }
    }
}

impl CylinderRecoveryOptions {
    fn prepare(self, mesh: &PolygonMesh) -> Result<Option<PreparedPlanarMesh>, MeshRecoveryError> {
        if !self.max_radial_residual.is_finite()
            || self.max_radial_residual < 0.0
            || !self.max_surface_deviation.is_finite()
            || self.max_surface_deviation < 0.0
            || self.min_ring_vertices < 6
        {
            return Err(MeshRecoveryError::InvalidCylinderOptions);
        }
        let source = prepare_planar_mesh(mesh, self.planar)?;
        Ok(
            (source.planar.shell.shell_condition() == ShellCondition::Closed
                && source.planar.shell.is_connected())
            .then_some(source),
        )
    }
}

/// Topological role of a two-cap cylindrical feature.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CylinderFeature {
    /// The entire solid consists of a cylindrical wall and two disk caps.
    Solid,
    /// An inward cylindrical wall connects two annular cap faces.
    ThroughHole,
}

impl CylinderFeature {
    const fn ring(self) -> usize {
        match self {
            Self::Solid => 0,
            Self::ThroughHole => 1,
        }
    }
}

/// Common two-ring carrier evidence, independent of solid/void topology.
pub(super) struct CylinderFit {
    pub(super) patch_indices: [usize; 2],
    pub(super) centers: [Point3; 2],
    pub(super) axis: Vector3,
    pub(super) radius: f64,
    pub(super) height: f64,
    pub(super) max_ring_residual: f64,
    pub(super) max_ring_step: f64,
    pub(super) radial_start: Vector3,
}

impl CylinderFit {
    fn fit(
        mesh: &RecoveredPlanarMesh,
        feature: CylinderFeature,
        options: CylinderRecoveryOptions,
    ) -> Option<Self> {
        let ring = feature.ring();
        let mut caps = mesh.patches.iter().enumerate().filter(|(_, patch)| {
            patch.boundary_loops.len() == ring + 1
                && patch.boundary_loops[ring].len() >= options.min_ring_vertices
        });
        let (first, a) = caps.next()?;
        let (second, b) = caps.next()?;
        if caps.next().is_some() {
            return None;
        }
        let axis = -a.normal;
        let angle = axis.cross(b.normal).magnitude().atan2(axis.dot(b.normal));
        if !angle.is_finite() || angle > options.planar.angular_tolerance_radians {
            return None;
        }
        let positions = &mesh.canonical_positions;
        let cycles = [&a.boundary_loops[ring], &b.boundary_loops[ring]];
        let (lower_center, radius0) = fit_circle(positions, cycles[0], axis)?;
        let (upper_center, radius1) = fit_circle(positions, cycles[1], axis)?;
        let span = upper_center - lower_center;
        let height = span.dot(axis);
        let offset = (span - axis * height).magnitude();
        if !height.is_finite()
            || height <= 0.0
            || !offset.is_finite()
            || offset > options.max_radial_residual
        {
            return None;
        }
        let radius = f64::midpoint(radius0, radius1);
        let mut max_ring_residual = 0.0_f64;
        let mut max_ring_step = 0.0_f64;
        let cap_centers = [lower_center, upper_center];
        for (cycle, center) in cycles.into_iter().zip(cap_centers) {
            max_ring_step = max_ring_step.max(ring_max_step(positions, cycle, center, axis)?);
            for &id in cycle {
                let delta = positions[id] - lower_center;
                let radial = delta - axis * delta.dot(axis);
                let residual = (radial.magnitude() - radius).abs();
                if !residual.is_finite() || residual > options.max_radial_residual {
                    return None;
                }
                max_ring_residual = max_ring_residual.max(residual);
            }
        }
        let delta = positions[cycles[0][0]] - lower_center;
        let radial = delta - axis * delta.dot(axis);
        let length = radial.magnitude();
        if !length.is_finite() || length <= 0.0 {
            return None;
        }
        Some(Self {
            patch_indices: [first, second],
            centers: cap_centers,
            axis,
            radius,
            height,
            max_ring_residual,
            max_ring_step,
            radial_start: radial / length,
        })
    }

    pub(super) fn cap_offset(&self) -> f64 {
        (self.centers[1] - self.centers[0] - self.axis * self.height).magnitude()
    }

    /// Bound missing circular cap arcs separately from filled wall facets.
    pub(super) fn ring_deviation(&self) -> f64 {
        // Stable even for small angular steps. Both cap rings contribute.
        self.radius.mul_add(
            2.0 * (self.max_ring_step * 0.25).sin().powi(2),
            self.max_ring_residual,
        )
    }

    const fn meridian(&self) -> LinearMeridian {
        LinearMeridian {
            origin: self.centers[0],
            axis: self.axis,
            radius: self.radius,
            slope: 0.0,
        }
    }

    /// Certify every point in a filled source facet, including subdivisions
    /// that lie inside the faceted wall rather than on the fitted cylinder.
    fn facet_deviation(
        &self,
        positions: &[Point3],
        polygon: &InputPolygon,
        axial_tolerance: f64,
        outward: bool,
    ) -> Option<f64> {
        let profile = self.meridian();
        let mut centroid = Vector3::new(0.0, 0.0, 0.0);
        let mut axial_excess = 0.0_f64;
        let mut points = Vec::with_capacity(polygon.vertices.len());
        for &id in &polygon.vertices {
            let point = *positions.get(id)?;
            let (axial, radial) = profile.sample(point);
            if !axial.is_finite() {
                return None;
            }
            let excess = (-axial).max(axial - self.height).max(0.0);
            if excess > axial_tolerance {
                return None;
            }
            axial_excess = axial_excess.max(excess);
            centroid += radial;
            points.push(point);
        }
        let facing = polygon.normal.dot(centroid);
        if !facing.is_finite() || facing == 0.0 || facing.is_sign_positive() != outward {
            return None;
        }
        Some(profile.absolute_polygon_bound(&points)?.hypot(axial_excess))
    }

    /// The simplified boundary describes the resolved feature geometry;
    /// arbitrary interior triangulation points are not independent samples
    /// of the cylinder. All original filled facets still need a certificate.
    fn patch_evidence(
        &self,
        source: &PreparedPlanarMesh,
        patch: &PlanarPatch,
        options: CylinderRecoveryOptions,
        outward: bool,
    ) -> Option<(f64, f64)> {
        let positions = &source.planar.canonical_positions;
        let profile = self.meridian();
        let mut max_radial = 0.0_f64;
        for &id in patch.boundary_loops.iter().flatten() {
            let (_, radial) = profile.sample(*positions.get(id)?);
            let residual = (radial.magnitude() - self.radius).abs();
            if !residual.is_finite() || residual > options.max_radial_residual {
                return None;
            }
            max_radial = max_radial.max(residual);
        }
        let mut max_deviation = 0.0_f64;
        for &id in &patch.source_face_indices {
            let deviation = self.facet_deviation(
                positions,
                source.polygons.get(id)?,
                options.max_radial_residual,
                outward,
            )?;
            if !deviation.is_finite() || deviation > options.max_surface_deviation {
                return None;
            }
            max_deviation = max_deviation.max(deviation);
        }
        Some((max_radial, max_deviation))
    }

    pub(super) fn select_wall(
        &self,
        source: &PreparedPlanarMesh,
        options: CylinderRecoveryOptions,
        feature: CylinderFeature,
    ) -> Option<WallSelection> {
        let outward = feature == CylinderFeature::Solid;
        let mut wall = WallSelection {
            faces: Vec::new(),
            patches: HashSet::new(),
            max_radial_residual: self.max_ring_residual,
            max_deviation: 0.0,
        };
        for (index, patch) in source.planar.patches.iter().enumerate() {
            if self.patch_indices.contains(&index) {
                continue;
            }
            let Some((radial, deviation)) = self.patch_evidence(source, patch, options, outward)
            else {
                if outward {
                    return None;
                }
                continue;
            };
            wall.faces.extend_from_slice(&patch.source_face_indices);
            wall.patches.insert(index);
            wall.max_radial_residual = wall.max_radial_residual.max(radial);
            wall.max_deviation = wall.max_deviation.max(deviation);
        }
        if wall.faces.is_empty() {
            return None;
        }
        wall.faces.sort_unstable();
        Some(wall)
    }
}

/// Native cylindrical feature and quantitative source evidence.
#[derive(Debug)]
pub struct RecoveredCylinder {
    /// Closed solid containing the reconstructed cylindrical feature.
    pub solid: Solid,
    /// Whether the feature is material or a void.
    pub feature: CylinderFeature,
    /// Fitted end cap centers in axial order.
    pub cap_centers: [Point3; 2],
    /// Unit axis running from the first cap to the second.
    pub axis: Vector3,
    /// Radius of the fitted continuous cylinder.
    pub radius: f64,
    /// Axial distance between fitted cap centers.
    pub height: f64,
    /// Source polyhedral signed material volume before analytical fitting.
    /// Positive sign is checked, but does not prove source self-intersection-free.
    pub source_signed_volume: f64,
    /// Maximum radial fit error at resolved feature-boundary samples.
    pub max_radial_residual: f64,
    /// Bound on deviation from original faceted source surface.
    pub max_surface_deviation: f64,
    /// Original polygon indices for the two end caps.
    pub cap_source_face_indices: [Vec<usize>; 2],
    /// Original polygon indices for the faceted cylindrical wall.
    pub wall_source_face_indices: Vec<usize>,
}

/// Require a one-turn ordered circumference with no angular reversal.
fn ring_max_step(
    positions: &[Point3],
    ids: &[usize],
    center: Point3,
    axis: Vector3,
) -> Option<f64> {
    let mut total = 0.0;
    let mut max_step: f64 = 0.0;
    let mut sense = false;
    for i in 0..ids.len() {
        let a = positions[ids[i]] - center;
        let b = positions[ids[(i + 1) % ids.len()]] - center;
        let ra = a - axis * a.dot(axis);
        let rb = b - axis * b.dot(axis);
        let step = axis.dot(ra.cross(rb)).atan2(ra.dot(rb));
        if !step.is_finite() || step == 0.0 || step.abs() >= FRAC_PI_2 {
            return None;
        }
        if i == 0 {
            sense = step.is_sign_positive();
        } else if step.is_sign_positive() != sense {
            return None;
        }
        total += step;
        max_step = max_step.max(step.abs());
    }
    ((total.abs() - TAU).abs() <= 1.0e-6).then_some(max_step)
}

/// Revolve a generatrix into two exact analytic cylindrical faces, sharing
/// their circular and longitudinal edges. Flip the generatrix for a hole
/// carrier so its normals point inward toward the void, not outside material.
pub(super) fn build_cylinder_side(
    cap_center: Point3,
    axis: Vector3,
    radial_start: Vector3,
    radius: f64,
    height: f64,
    outward: bool,
) -> Result<Shell, MeshRecoveryError> {
    let bottom = builder::vertex(cap_center + radial_start * radius);
    let top = builder::vertex(bottom.point() + axis * height);
    let profile = if outward {
        builder::line(&top, &bottom)
    } else {
        builder::line(&bottom, &top)
    };
    builder::revolve(&profile, cap_center, axis, builder::SweepAngle::Closed, 2)
        .map_err(|_| MeshRecoveryError::CylinderConstruction)
}

/// Construct a true analytical cylinder without retaining polygon seams.
fn build_cylinder_solid(
    cap_center: Point3,
    axis: Vector3,
    radial_start: Vector3,
    radius: f64,
    height: f64,
) -> Result<Solid, MeshRecoveryError> {
    let mut shell = build_cylinder_side(cap_center, axis, radial_start, radius, height, true)?;
    let boundaries = shell.extract_boundaries();
    if boundaries.len() != 2 {
        return Err(MeshRecoveryError::CylinderConstruction);
    }
    for boundary in boundaries {
        let cap: Face = builder::try_attach_plane([boundary.inverse()])
            .map_err(|_| MeshRecoveryError::CylinderConstruction)?;
        shell.push(cap);
    }
    Solid::new(vec![shell]).map_err(MeshRecoveryError::Topology)
}

/// Complete planar patch ownership with original face provenance and
/// independently measured feature and filled-facet error budgets.
pub(super) struct WallSelection {
    pub(super) faces: Vec<usize>,
    pub(super) patches: HashSet<usize>,
    pub(super) max_radial_residual: f64,
    pub(super) max_deviation: f64,
}

/// Disk caps must cover the whole circular cross section without protrusions.
fn disk_cap_deviation(
    source: &PreparedPlanarMesh,
    fit: &CylinderFit,
    options: CylinderRecoveryOptions,
) -> Option<f64> {
    let [bottom, upper] = fit
        .patch_indices
        .map(|i| &source.planar.patches[i].boundary_loops[0]);
    let lower_set: HashSet<usize> = bottom.iter().copied().collect();
    if upper.iter().any(|id| lower_set.contains(id)) {
        return None;
    }
    let mut cap_deviation = 0.0_f64;
    for (index, center) in fit.patch_indices.into_iter().zip(fit.centers) {
        for &face_id in &source.planar.patches[index].source_face_indices {
            for &vertex in &source.polygons[face_id].vertices {
                let delta = source.planar.canonical_positions[vertex] - center;
                let axial = delta.dot(fit.axis).abs();
                let transverse = (delta - fit.axis * delta.dot(fit.axis)).magnitude();
                let overhang = (transverse - fit.radius).max(0.0);
                if !axial.is_finite()
                    || !overhang.is_finite()
                    || axial > options.planar.distance_tolerance
                    || overhang > options.max_radial_residual
                {
                    return None;
                }
                cap_deviation = cap_deviation.max(axial + overhang);
            }
        }
    }
    Some(cap_deviation + fit.ring_deviation() + fit.cap_offset())
}

// A topology-specific reconstruction, after the common carrier fit.
pub(super) struct CylinderWallRecovery {
    pub(super) solid: Solid,
    pub(super) source_faces: Vec<usize>,
    pub(super) max_radial_residual: f64,
    pub(super) max_surface_deviation: f64,
}

fn recover_solid(
    source: &PreparedPlanarMesh,
    fit: &CylinderFit,
    options: CylinderRecoveryOptions,
) -> Result<Option<CylinderWallRecovery>, MeshRecoveryError> {
    let Some(wall) = fit.select_wall(source, options, CylinderFeature::Solid) else {
        return Ok(None);
    };
    let Some(cap_deviation) = disk_cap_deviation(source, fit, options) else {
        return Ok(None);
    };
    let max_surface_deviation = wall.max_deviation.max(cap_deviation);
    if !max_surface_deviation.is_finite() || max_surface_deviation > options.max_surface_deviation {
        return Ok(None);
    }
    let solid = build_cylinder_solid(
        fit.centers[0],
        fit.axis,
        fit.radial_start,
        fit.radius,
        fit.height,
    )?;
    Ok(Some(CylinderWallRecovery {
        solid,
        source_faces: wall.faces,
        max_radial_residual: wall.max_radial_residual,
        max_surface_deviation,
    }))
}

/// Recover a two-cap cylindrical material or void feature from a polygon mesh.
///
/// The source must be closed, connected and positively oriented. Disk caps
/// require all remaining facets to fit the cylinder; an annular through-hole
/// instead requires a connected inward wall with exactly the two cap-ring
/// boundaries, preserving all other planar patches. Intermediate axial rings
/// are supported. The fitted native geometry is a bounded approximation, not
/// proof of the original author's intended surface or global solid embedding.
///
/// Returns `Ok(None)` for a valid mesh that does not fit the requested feature.
///
/// # Errors
/// Invalid recovery policy, invalid mesh geometry, or failed native topology
/// construction.
pub fn recover_cylindrical_feature(
    mesh: &PolygonMesh,
    options: CylinderRecoveryOptions,
    feature: CylinderFeature,
) -> Result<Option<RecoveredCylinder>, MeshRecoveryError> {
    let Some(source) = options.prepare(mesh)? else {
        return Ok(None);
    };
    let Some(fit) = CylinderFit::fit(&source.planar, feature, options) else {
        return Ok(None);
    };
    let Some(source_signed_volume) =
        positive_source_volume(&source.planar.canonical_positions, &source.polygons)
    else {
        return Ok(None);
    };
    let recovered = match feature {
        CylinderFeature::Solid => recover_solid(&source, &fit, options)?,
        CylinderFeature::ThroughHole => super::through_hole::recover_hole(&source, &fit, options)?,
    };
    let Some(recovered) = recovered else {
        return Ok(None);
    };
    Ok(Some(RecoveredCylinder {
        solid: recovered.solid,
        feature,
        cap_centers: fit.centers,
        axis: fit.axis,
        radius: fit.radius,
        height: fit.height,
        source_signed_volume,
        max_radial_residual: recovered.max_radial_residual,
        max_surface_deviation: recovered.max_surface_deviation,
        cap_source_face_indices: fit
            .patch_indices
            .map(|i| source.planar.patches[i].source_face_indices.clone()),
        wall_source_face_indices: recovered.source_faces,
    }))
}

#[cfg(test)]
mod tests;
