//! Restore the original rotational stock by one native topology transaction.
//! Only the two external circular rims survive; internal stock interfaces
//! and chart seams are reconstructed as shared exact circles and generators.

use super::{RationalScrewGroove, ScrewStockBand};
use crate::{
    brep::{CircleSupport, CurveSupport, OrientedEdgeUse},
    circular_edges::{circle_edge_sweep, normalize_circular_edge},
    kernel_source_load::{KernelTopologyId, KernelTopologyProvenance},
    kernel_topology::{
        KernelFaceBoundaryReplacement, KernelFaceSplice, KernelNewEdge, KernelPatchCurve,
        KernelPatchEdgeRef as EdgeRef, KernelPatchEdgeUse as Use,
        KernelPatchVertexRef as VertexRef, KernelRetainedEdge, KernelTopologyPatch,
    },
    reduced_brep::ReducedSolid,
};
use anyhow::{Context, Result, ensure};
use monstertruck_geometry::prelude::*;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

const TOL: f64 = KERNEL_EPSILON;

#[derive(Clone, Copy)]
struct Frame {
    origin: Point3,
    axis: Vector3,
    x: Vector3,
    y: Vector3,
}

impl Frame {
    fn new(groove: &RationalScrewGroove) -> Self {
        let axis = groove.motion.axis();
        let x = groove.radial_direction;
        Self {
            origin: groove.motion.origin(),
            axis,
            x,
            y: axis.cross(&(x)),
        }
    }

    fn rotated(self, angle: f64) -> Self {
        let x = self.x * angle.cos() + self.y * angle.sin();
        Self {
            x,
            y: self.axis.cross(&(x)),
            ..self
        }
    }

    fn center(self, station: f64) -> Point3 { self.origin + self.axis * station }

    fn point(self, meridian: [f64; 2], angle: f64) -> Point3 {
        self.center(meridian[1]) + (self.x * angle.cos() + self.y * angle.sin()) * meridian[0]
    }

    fn angle(self, point: [f64; 3]) -> f64 {
        let p = Point3::from(point) - self.origin;
        p.dot(&(self.y)).atan2(p.dot(&(self.x))).rem_euclid(TAU)
    }

    fn circle(self, meridian: [f64; 2]) -> CircleSupport {
        CircleSupport {
            center_mm: self.center(meridian[1]).into(),
            normal: self.axis.into(),
            x_direction: self.x.into(),
            radius_mm: meridian[0],
        }
    }
}

#[derive(Clone, Copy)]
struct RimUse<'a> {
    edge: &'a OrientedEdgeUse,
    outside_face: u64,
    outside_forward: bool,
    shell_forward: bool,
}

struct Ids<'a> {
    section: usize,
    provenance: &'a KernelTopologyProvenance,
}

impl Ids<'_> {
    fn face(&self, id: u64) -> Result<KernelTopologyId> {
        self.provenance
            .face_for_source_id(self.section, id)
            .context("stock face has no unique native identity")
    }
    fn edge(&self, id: u64) -> Result<KernelTopologyId> {
        self.provenance
            .edge_for_source_id(self.section, id)
            .context("stock edge has no unique native identity")
    }
    fn vertex(&self, id: u64) -> Result<VertexRef> {
        Ok(VertexRef::Existing(
            self.provenance
                .vertex_for_source_id(self.section, id)
                .context("stock rim vertex has no unique native identity")?,
        ))
    }
}

fn external_uses<'a>(
    solid: &'a ReducedSolid,
    edges: &[u64],
    replaced: &BTreeSet<u64>,
) -> Result<Vec<RimUse<'a>>> {
    let ids = edges.iter().copied().collect::<BTreeSet<_>>();
    let mut uses = BTreeMap::<u64, RimUse<'_>>::new();
    let mut inside = BTreeSet::new();
    for face in solid.faces() {
        for wire in &face.loops {
            for edge in &wire.edges {
                if !ids.contains(&edge.edge_id) {
                    continue;
                }
                if replaced.contains(&face.id) {
                    ensure!(inside.insert(edge.edge_id), "repeated stock-side rim use");
                } else {
                    ensure!(
                        uses.insert(
                            edge.edge_id,
                            RimUse {
                                edge,
                                outside_face: face.id,
                                outside_forward: wire.orientation == face.surface_forward,
                                shell_forward: wire.orientation,
                            }
                        )
                        .is_none(),
                        "multiple outside stock rim owners"
                    );
                }
            }
        }
    }
    ensure!(
        inside == ids && uses.len() == ids.len(),
        "stock rim lacks two-sided incidence"
    );
    Ok(uses.into_values().collect())
}

fn choose_seam(frame: Frame, rims: [&[RimUse<'_>]; 2]) -> Result<Frame> {
    // Choose two antipodal cuts well away from every authored rim vertex.
    // Avoid tiny edge fragments and do not assume common source seam angles.
    let mut angles = rims
        .into_iter()
        .flatten()
        .flat_map(|rim| [rim.edge.start_mm, rim.edge.end_mm].map(|p| frame.angle(p).rem_euclid(PI)))
        .collect::<Vec<_>>();
    ensure!(
        !angles.is_empty() && angles.iter().all(|a| a.is_finite()),
        "empty or invalid stock rim"
    );
    angles.sort_by(f64::total_cmp);
    let mut best = (0.0, angles[0]);
    for (a, b) in angles.iter().copied().zip(
        angles
            .iter()
            .copied()
            .skip(1)
            .chain(std::iter::once(angles[0] + PI)),
    ) {
        if b - a > best.0 {
            best = (b - a, f64::midpoint(a, b));
        }
    }
    Ok(frame.rotated(best.1))
}

#[derive(Clone, Copy)]
struct Segment {
    angle: f64,
    end_angle: f64,
    start: VertexRef,
    end: VertexRef,
    use_: Use,
}

#[derive(Clone, Copy)]
struct Endpoint {
    vertex: VertexRef,
    point: Point3,
}

struct Ring {
    halves: [Vec<Use>; 2],
    seams: [Endpoint; 2],
}

fn new_vertex(patch: &mut KernelTopologyPatch, point: Point3) -> Endpoint {
    let vertex = VertexRef::New(patch.new_vertices.len());
    patch.new_vertices.push(point.into());
    Endpoint { vertex, point }
}

fn new_edge(
    patch: &mut KernelTopologyPatch,
    a: VertexRef,
    b: VertexRef,
    curve: KernelPatchCurve,
) -> Use {
    let edge = EdgeRef::New(patch.new_edges.len());
    patch.new_edges.push(KernelNewEdge {
        vertices: (a, b),
        curve,
    });
    Use {
        edge,
        orientation: true,
    }
}

fn circle_arc_curve(circle: CircleSupport, start: f64, end: f64) -> KernelPatchCurve {
    // Preserve the actual edge direction without introducing a decreasing
    // parameter range on the kernel's trimmed conic.
    let (normal, start, end) = if end < start {
        (circle.normal.map(|x| -x), -start, -end)
    } else {
        (circle.normal, start, end)
    };
    KernelPatchCurve::CircleArc {
        center_mm: circle.center_mm,
        normal,
        x_direction: circle.x_direction,
        radius_mm: circle.radius_mm,
        start_angle_rad: start,
        end_angle_rad: end,
    }
}

fn arc(
    patch: &mut KernelTopologyPatch,
    circle: CircleSupport,
    a: VertexRef,
    b: VertexRef,
    start: f64,
    end: f64,
) -> Use {
    new_edge(patch, a, b, circle_arc_curve(circle, start, end))
}

fn reverse(uses: &[Use]) -> Vec<Use> {
    uses.iter()
        .rev()
        .map(|edge| Use {
            edge: edge.edge,
            orientation: !edge.orientation,
        })
        .collect()
}

fn internal_ring(patch: &mut KernelTopologyPatch, frame: Frame, meridian: [f64; 2]) -> Ring {
    let seams = [0.0, PI].map(|angle| new_vertex(patch, frame.point(meridian, angle)));
    let circle = frame.circle(meridian);
    let halves = [
        vec![arc(
            patch,
            circle,
            seams[0].vertex,
            seams[1].vertex,
            0.0,
            PI,
        )],
        vec![arc(
            patch,
            circle,
            seams[1].vertex,
            seams[0].vertex,
            PI,
            TAU,
        )],
    ];
    Ring { halves, seams }
}

#[expect(
    clippy::too_many_lines,
    reason = "Preserve original coedge identities and generate all split rim replacements in the same topology transaction."
)]
fn external_ring(
    patch: &mut KernelTopologyPatch,
    frame: Frame,
    meridian: [f64; 2],
    rims: &[RimUse<'_>],
    ids: &Ids<'_>,
    lower: bool,
) -> Result<Ring> {
    let circle = frame.circle(meridian);
    let angular_tol = TOL / meridian[0];
    let mut segments = Vec::new();
    let mut seams = [None; 2];
    for rim in rims {
        let e = rim.edge;
        // The stock carrier fixes the target circle independently. Accept
        // rational rims only after proving their complete bounded traversal,
        // not merely fitting their endpoints or control polygon.
        let normalized = normalize_circular_edge(e, Some(circle), TOL)
            .context("noncircular external stock rim")?;
        let CurveSupport::Circle(source_circle) = normalized.support else {
            anyhow::bail!("noncircular external stock rim");
        };
        ensure!(
            Point3::from(source_circle.center_mm).distance(Point3::from(circle.center_mm)) <= TOL
                && (source_circle.radius_mm - circle.radius_mm).abs() <= TOL
                && Vector3::from(source_circle.normal)
                    .cross(&(frame.axis))
                    .norm()
                    <= TOL,
            "external rim is not on the restored exact circle"
        );
        let sweep = circle_edge_sweep(&normalized, source_circle, TOL)
            .context("invalid bounded stock rim")?
            * Vector3::from(source_circle.normal)
                .dot(&(frame.axis))
                .signum();
        ensure!(
            sweep.is_finite() && sweep.abs() > angular_tol && sweep.abs() <= TAU + angular_tol,
            "invalid stock rim sweep"
        );
        let positive = sweep > 0.0;
        ensure!(
            (positive == rim.shell_forward) != lower,
            "outside stock rim has incorrect shell orientation"
        );
        let (start_id, end_id, start_point, end_point) = if positive {
            (e.start_vertex, e.end_vertex, e.start_mm, e.end_mm)
        } else {
            (e.end_vertex, e.start_vertex, e.end_mm, e.start_mm)
        };
        let start = frame.angle(start_point);
        let end = start + sweep.abs();
        ensure!(
            frame
                .point(meridian, start)
                .distance(Point3::from(start_point))
                <= TOL
                && frame.point(meridian, end).distance(Point3::from(end_point)) <= TOL,
            "stock rim endpoints cannot be preserved exactly"
        );
        let cuts = [PI, TAU, 3.0 * PI]
            .into_iter()
            .filter(|a| *a > start + angular_tol && *a < end - angular_tol)
            .collect::<Vec<_>>();
        let mut previous_angle = start;
        let mut previous = ids.vertex(start_id)?;
        let mut replacement = Vec::new();
        for next_angle in cuts.iter().copied().chain(std::iter::once(end)) {
            let next = if next_angle.to_bits() == end.to_bits() {
                ids.vertex(end_id)?
            } else {
                let seam = usize::from((next_angle - TAU).abs() >= angular_tol);
                ensure!(seams[seam].is_none(), "overlapping stock rim cuts");
                let split_vertex = new_vertex(patch, frame.point(meridian, next_angle));
                seams[seam] = Some(split_vertex);
                split_vertex.vertex
            };
            let use_ = if cuts.is_empty() {
                let edge = ids.edge(e.edge_id)?;
                let orientation = positive == (e.parameter_forward == e.curve_same_sense);
                // The restored stock must expose analytic circular rims to
                // subsequent inverse treatment. Keep the identity and the
                // existing endpoints when the certified rational arc does
                // not cross a new seam.
                if matches!(e.support, CurveSupport::BSpline(_)) {
                    let (vertices, a, b) = if orientation {
                        ((previous, next), previous_angle, next_angle)
                    } else {
                        ((next, previous), next_angle, previous_angle)
                    };
                    patch.rewrite_edges.push(KernelRetainedEdge {
                        edge,
                        vertices,
                        curve: circle_arc_curve(circle, a, b),
                    });
                }
                Use {
                    edge: EdgeRef::Existing(edge),
                    orientation,
                }
            } else {
                arc(patch, circle, previous, next, previous_angle, next_angle)
            };
            let angle = previous_angle.rem_euclid(TAU);
            segments.push(Segment {
                angle,
                end_angle: angle + next_angle - previous_angle,
                start: previous,
                end: next,
                use_,
            });
            replacement.push(use_);
            previous_angle = next_angle;
            previous = next;
        }
        if !cuts.is_empty() {
            if positive != rim.outside_forward {
                replacement = reverse(&replacement);
            }
            let edge = ids.edge(e.edge_id)?;
            patch.face_splices.push(KernelFaceSplice {
                face: ids.face(rim.outside_face)?,
                remove_edges: vec![edge],
                replacement,
            });
            patch.require_unused_edges.push(edge);
        }
    }
    let [Some(a), Some(b)] = seams else {
        anyhow::bail!("external stock rim does not cross both chart cuts");
    };
    let seams = [a, b];
    segments.sort_by(|a, b| a.angle.total_cmp(&b.angle));
    let mut halves = [Vec::new(), Vec::new()];
    let mut previous = seams[0].vertex;
    let mut angle = 0.0;
    for segment in segments {
        ensure!(
            segment.start == previous && (segment.angle - angle).abs() <= angular_tol,
            "stock rim does not form one ordered full circular cycle"
        );
        let half = usize::from(segment.angle >= PI - angular_tol);
        ensure!(
            segment.end_angle <= (if half == 0 { PI } else { TAU }) + angular_tol,
            "stock rim crosses an uncut chart seam"
        );
        halves[half].push(segment.use_);
        previous = segment.end;
        angle = segment.end_angle;
    }
    ensure!(
        previous == seams[0].vertex
            && (angle - TAU).abs() <= angular_tol
            && halves.iter().all(|half| !half.is_empty()),
        "stock rim has incomplete angular coverage"
    );
    Ok(Ring { halves, seams })
}

fn restore_band(
    patch: &mut KernelTopologyPatch,
    band: &ScrewStockBand,
    lower: &Ring,
    upper: &Ring,
    ids: &Ids<'_>,
) -> Result<()> {
    let [first, second, ..] = band.face_ids.as_slice() else {
        anyhow::bail!("stock band needs two existing faces for its two regular chart patches");
    };
    let seams = std::array::from_fn::<_, 2, _>(|i| {
        let a = lower.seams[i];
        let b = upper.seams[i];
        new_edge(
            patch,
            a.vertex,
            b.vertex,
            KernelPatchCurve::Line {
                start_mm: a.point.into(),
                end_mm: b.point.into(),
            },
        )
    });
    for (half, face) in [*first, *second].into_iter().enumerate() {
        let mut boundary = lower.halves[half].clone();
        boundary.push(seams[1 - half]);
        boundary.extend(reverse(&upper.halves[half]));
        boundary.extend(reverse(&[seams[half]]));
        patch
            .face_boundary_replacements
            .push(KernelFaceBoundaryReplacement {
                face: ids.face(face)?,
                boundaries: vec![boundary],
            });
    }
    for &face in &band.face_ids[2..] {
        patch.remove_faces.push(ids.face(face)?);
    }
    Ok(())
}

pub(super) fn plan(
    solid: &ReducedSolid,
    groove: &RationalScrewGroove,
    section: usize,
    provenance: &KernelTopologyProvenance,
) -> Result<KernelTopologyPatch> {
    ensure!(
        solid.solid_id() == groove.solid_id,
        "stock restore body identity mismatch"
    );
    let stock = groove
        .stock
        .as_ref()
        .context("missing local stock evidence")?;
    let first = stock.bands.first().context("missing first stock band")?;
    let last = stock.bands.last().context("missing last stock band")?;
    let replaced = groove
        .strip_face_ids
        .iter()
        .copied()
        .chain(stock.bands.iter().flat_map(|b| b.face_ids.iter().copied()))
        .collect::<BTreeSet<_>>();
    let lower = external_uses(solid, &first.lower_interface_edges, &replaced)?;
    let upper = external_uses(solid, &last.upper_interface_edges, &replaced)?;
    let frame = choose_seam(Frame::new(groove), [&lower, &upper])?;
    let ids = Ids {
        section,
        provenance,
    };
    let mut patch = KernelTopologyPatch {
        remove_faces: groove
            .strip_face_ids
            .iter()
            .map(|id| ids.face(*id))
            .collect::<Result<_>>()?,
        new_vertices: Vec::new(),
        new_edges: Vec::new(),
        rewrite_edges: Vec::new(),
        face_splices: Vec::new(),
        face_boundary_replacements: Vec::new(),
        require_unused_edges: Vec::new(),
    };
    let mut lower_ring =
        external_ring(&mut patch, frame, first.endpoints_mm[0], &lower, &ids, true)?;
    for (i, band) in stock.bands.iter().enumerate() {
        let upper_ring = if i + 1 == stock.bands.len() {
            external_ring(&mut patch, frame, last.endpoints_mm[1], &upper, &ids, false)?
        } else {
            internal_ring(&mut patch, frame, band.endpoints_mm[1])
        };
        restore_band(&mut patch, band, &lower_ring, &upper_ring, &ids)?;
        lower_ring = upper_ring;
    }
    // Every non-interface edge of the replaced neighborhood must disappear;
    // a missed outside owner would otherwise make the patch silently incomplete.
    let exterior = first
        .lower_interface_edges
        .iter()
        .chain(&last.upper_interface_edges)
        .copied()
        .collect::<BTreeSet<_>>();
    let internal = solid
        .faces()
        .filter(|face| replaced.contains(&face.id))
        .flat_map(crate::reduced_brep::ReducedFace::loop_edges)
        .map(|e| e.edge_id)
        .filter(|id| !exterior.contains(id))
        .collect::<BTreeSet<_>>();
    patch.require_unused_edges.extend(
        internal
            .into_iter()
            .map(|id| ids.edge(id))
            .collect::<Result<Vec<_>>>()?,
    );
    patch.require_unused_edges.sort_unstable();
    patch.require_unused_edges.dedup();
    Ok(patch)
}
