//! Filled-facet accuracy is independent of strict shell closure. Only
//! structurally recognized carriers have a continuous residual certificate;
//! unknown surfaces and inconclusive bounds remain explicitly unqualified.

use anyhow::{Result, ensure};
use monstertruck_core::analytic_support::AnalyticFacetModel;
use monstertruck_geometry::meridian_carrier::SurfaceCarrier;
use monstertruck_io::step::load::{
    StepFaceProvenance, convert::StepCompressedTrimmedShell, step_geometry::Surface,
};
use monstertruck_meshing::prelude::*;
use serde_json::{Value, json};

#[derive(Clone, Copy)]
struct FaceLocation {
    shell: usize,
    face: usize,
    source: Option<u64>,
}

#[derive(Default)]
struct Counts {
    certified: usize,
    witnessed_violation: usize,
    inconclusive: usize,
    unmeasured: usize,
    degenerate: usize,
}

impl Counts {
    fn add(&mut self, other: &Self) {
        self.certified += other.certified;
        self.witnessed_violation += other.witnessed_violation;
        self.inconclusive += other.inconclusive;
        self.unmeasured += other.unmeasured;
        self.degenerate += other.degenerate;
    }

    fn json(&self) -> Value {
        json!({
            "certified": self.certified,
            "witnessed_violation": self.witnessed_violation,
            "inconclusive": self.inconclusive,
            "unmeasured": self.unmeasured,
            "degenerate": self.degenerate,
        })
    }
}

/// A numerical analytic upper bound and a directly evaluated lower witness.
/// A bound above the tolerance is not itself proof of a violation.
#[derive(Clone, Copy)]
struct Measurement {
    upper: f64,
    witness: f64,
}

fn measure(carrier: SurfaceCarrier, triangle: [Point3; 3], tolerance: f64) -> Option<Measurement> {
    if matches!(carrier, SurfaceCarrier::CircularRevolution { .. }) {
        let residual = carrier.measure_circular_polygon(&triangle, tolerance)?;
        return Some(Measurement {
            upper: residual.upper_bound,
            witness: residual.witnessed_max,
        });
    }
    let upper = carrier.measure_filled_polygon(&triangle, tolerance)?;
    // These are actual points of the filled triangle, not samples of
    // the source surface. Signed linear residuals are normalized in
    // physical units and are lower bounds even beyond a cone's apex.
    let [a, b, c] = triangle;
    let witnesses = [
        a,
        b,
        c,
        a.midpoint(b),
        b.midpoint(c),
        c.midpoint(a),
        a + ((b - a) + (c - a)) / 3.0,
    ];
    let witness = witnesses
        .into_iter()
        .filter_map(|point| carrier.signed_constraint(point).map(|(_, r)| r.abs()))
        .fold(0.0_f64, f64::max);
    Some(Measurement {
        upper: upper.max(witness),
        witness,
    })
}

struct AuditCarrier {
    model: AnalyticFacetModel,
    local: SurfaceCarrier,
    lower_scale: f64,
}

impl AuditCarrier {
    fn new(model: AnalyticFacetModel) -> Self {
        Self {
            local: SurfaceCarrier::from(model.support()),
            lower_scale: model.distance_lower_scale(),
            model,
        }
    }

    fn measure(&self, triangle: [Point3; 3], tolerance: f64) -> Option<Measurement> {
        let scale = self.model.distance_scale();
        let local = triangle.map(|point| self.model.local_point(point));
        let residual = measure(self.local, local, tolerance / scale)?;
        let upper = residual.upper * scale;
        let witness = residual.witness * self.lower_scale;
        (upper.is_finite() && witness.is_finite()).then_some(Measurement { upper, witness })
    }
}

#[derive(Default)]
struct FaceAudit {
    counts: Counts,
    max_upper: Option<f64>,
    max_witness: Option<f64>,
    first_violation: Option<usize>,
}

impl FaceAudit {
    fn observe(
        &mut self,
        carrier: Option<&AuditCarrier>,
        triangle: [Point3; 3],
        tolerance: f64,
        index: usize,
    ) {
        let [a, b, c] = triangle;
        let area2 = (b - a).cross(c - a).magnitude2();
        if !area2.is_finite() {
            self.counts.unmeasured += 1;
            return;
        }
        if area2 == 0.0 {
            self.counts.degenerate += 1;
            return;
        }
        let Some(measured) = carrier.and_then(|carrier| carrier.measure(triangle, tolerance))
        else {
            self.counts.unmeasured += 1;
            return;
        };
        self.max_upper = Some(
            self.max_upper
                .map_or(measured.upper, |m| m.max(measured.upper)),
        );
        self.max_witness = Some(
            self.max_witness
                .map_or(measured.witness, |m| m.max(measured.witness)),
        );
        if measured.witness > tolerance {
            self.counts.witnessed_violation += 1;
            self.first_violation.get_or_insert(index);
        } else if measured.upper <= tolerance {
            self.counts.certified += 1;
        } else {
            self.counts.inconclusive += 1;
        }
    }

    fn from_mesh(carrier: Option<&AuditCarrier>, mesh: &PolygonMesh, tolerance: f64) -> Self {
        let mut audit = Self::default();
        for (index, triangle) in mesh.faces().triangle_iter().enumerate() {
            let [Some(a), Some(b), Some(c)] =
                triangle.map(|v| mesh.positions().get(v.pos).copied())
            else {
                audit.counts.unmeasured += 1;
                continue;
            };
            audit.observe(carrier, [a, b, c], tolerance, index);
        }
        audit
    }
}

#[derive(Default)]
pub(super) struct Audit {
    counts: Counts,
    unsupported_faces: usize,
    missing_meshes: usize,
    faces: Vec<Value>,
}

impl Audit {
    pub(super) fn observe_shell(
        &mut self,
        source: &StepCompressedTrimmedShell,
        meshed: &TriangulatedCompressedShell,
        provenance: &[StepFaceProvenance],
        shell: usize,
        tolerance: f64,
    ) -> Result<()> {
        ensure!(
            source.faces.len() == meshed.faces.len() && meshed.faces.len() == provenance.len(),
            "deflection audit: native face provenance is not aligned"
        );
        for (face, ((source, meshed), provenance)) in source
            .faces
            .iter()
            .zip(&meshed.faces)
            .zip(provenance)
            .enumerate()
        {
            self.observe(
                &source.surface,
                meshed.surface.as_ref(),
                FaceLocation {
                    shell,
                    face,
                    source: provenance.source.face_surface_id,
                },
                tolerance,
            );
        }
        Ok(())
    }

    fn observe(
        &mut self,
        surface: &Surface,
        mesh: Option<&PolygonMesh>,
        location: FaceLocation,
        tolerance: f64,
    ) {
        let carrier = surface.analytic_facet_model().map(AuditCarrier::new);
        let audit = mesh.map(|mesh| FaceAudit::from_mesh(carrier.as_ref(), mesh, tolerance));
        self.unsupported_faces += usize::from(carrier.is_none());
        self.missing_meshes += usize::from(mesh.is_none());
        if let Some(audit) = &audit {
            self.counts.add(&audit.counts);
        }
        self.faces.push(json!({
            "shell":location.shell,
            "face":location.face,
            "source":location.source,
            "analytic_carrier":carrier.is_some(),
            "mesh_present":mesh.is_some(),
            "facets":audit.as_ref().map(|a| a.counts.json()),
            "max_upper_mm":audit.as_ref().and_then(|a| a.max_upper),
            "max_witness_mm":audit.as_ref().and_then(|a| a.max_witness),
            "first_violation_triangle":audit.as_ref().and_then(|a| a.first_violation),
        }));
    }

    pub(super) fn finish(self) -> Value {
        json!({
            "scope":"filled triangles to infinite analytic carrier; numerical analytic bounds, not finite-trim or reverse-distance proof",
            "facets":self.counts.json(),
            "unsupported_faces":self.unsupported_faces,
            "missing_meshes":self.missing_meshes,
            "faces":self.faces,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cospherical_vertices_do_not_certify_the_filled_facet() {
        let carrier = AuditCarrier::new(AnalyticFacetModel::new(
            monstertruck_core::analytic_support::AnalyticSupport::Sphere {
                center: Point3::origin(),
                radius: 1.0,
            },
        ));
        // All three vertices are on a unit sphere, but the centroid
        // of this equilateral triangle is 0.2 inside it.
        let triangle = [
            0.0,
            std::f64::consts::TAU / 3.0,
            2.0 * std::f64::consts::TAU / 3.0,
        ]
        .map(|angle| Point3::new(0.6 * angle.cos(), 0.6 * angle.sin(), 0.8));
        let mut audit = FaceAudit::default();
        audit.observe(Some(&carrier), triangle, 0.19, 0);
        assert_eq!(audit.counts.witnessed_violation, 1);
        assert!(audit.max_witness.is_some_and(|r| (r - 0.2).abs() < 1e-12));
        let mut audit = FaceAudit::default();
        audit.observe(Some(&carrier), triangle, 0.21, 0);
        assert_eq!(audit.counts.certified, 1);
    }

    #[test]
    fn affine_distance_bounds_are_in_physical_units() {
        use monstertruck_core::analytic_support::AnalyticSupport;
        let model = AnalyticFacetModel::new(AnalyticSupport::Sphere {
            center: Point3::origin(),
            radius: 1.0,
        })
        .transformed(Matrix4::from_nonuniform_scale(2.0, 3.0, 4.0))
        .expect("invertible embedding");
        let carrier = AuditCarrier::new(model);
        // The first point has local radius 0.8. The inverse norm
        // certifies a physical distance of at least 0.4.
        let triangle = [
            Point3::new(0.0, 0.0, 3.2),
            Point3::new(0.1, 0.0, 3.2),
            Point3::new(0.0, 0.1, 3.2),
        ];
        let measured = carrier.measure(triangle, 0.3).expect("continuous bound");
        assert!(measured.witness > 0.3);
        assert!(measured.witness <= measured.upper);
        assert!(measured.upper >= 0.4);
    }

    #[test]
    fn unsupported_carrier_and_degenerate_facet_are_not_certified() {
        let a = Point3::origin();
        let b = Point3::new(1.0, 0.0, 0.0);
        let c = Point3::new(0.0, 1.0, 0.0);
        let mut audit = FaceAudit::default();
        audit.observe(None, [a, b, c], 0.01, 0);
        audit.observe(None, [a, a, b], 0.01, 1);
        assert_eq!(audit.counts.certified, 0);
        assert_eq!(audit.counts.unmeasured, 1);
        assert_eq!(audit.counts.degenerate, 1);
    }
}
