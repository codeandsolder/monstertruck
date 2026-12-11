use algo::curve::search_closest_parameter;
use monstertruck_geometry::prelude::*;

use super::error::FilletError;
use super::geometry::{RelaySampling, fillet_surface};
use super::params::{FilletOptions, FilletProfile, RadiusSpec, RuntimeRadiusValidation};
use super::topology::{
    BoundaryLocation, concat_fillet_surface, create_free_edge, create_new_side, create_pcurve_edge,
    cut_face_by_bezier, cut_face_by_last_bezier, enumerate_adjacent_faces,
    fillet_surfaces_along_wire, find_adjacent_edge, find_shared_face_with_front_edge,
    wire_edge_starts_and_spans,
};
use super::types::{Edge, EdgeId, Face, NotStrictlyCut, ParameterCurveLinear, Shell, Vertex, Wire};

mod closed_wire;

type Result<T> = std::result::Result<T, FilletError>;

type SideFilletResult = Result<(Face, Face, Face, Option<Face>, Option<Face>)>;

/// Fillets a single shared edge between two faces.
///
/// Returns `(new_face0, new_face1, fillet_face)`.
///
/// # Errors
///
/// Returns [`FilletError`] when the selected edge/profile is invalid or the required fillet
/// surface and trimmed carrier faces cannot be constructed.
pub fn fillet(
    face0: &Face,
    face1: &Face,
    filleted_edge_id: EdgeId,
    options: &FilletOptions,
) -> Result<(Face, Face, Face)> {
    options.validated_radius_upper_bound()?;
    if options.profile.uses_radius()
        && let RadiusSpec::PerEdge(radii) = &options.radius
        && radii.len() != 1
    {
        return Err(FilletError::PerEdgeRadiusMismatch {
            given: radii.len(),
            expected: 1,
        });
    }
    // The relay-sphere construction picks its cutting side from the seam
    // direction relative to the two surface normals. Boolean output reaches
    // both boundary-winding conventions, so when the natural-side attempt
    // fails geometrically, retry with the sphere side flipped.
    match fillet_on_side(face0, face1, filleted_edge_id, options, false, None) {
        Ok(result) => Ok(result),
        Err(FilletError::InvalidRadius) => Err(FilletError::InvalidRadius),
        Err(_) => fillet_on_side(face0, face1, filleted_edge_id, options, true, None),
    }
}

fn fillet_on_side(
    face0: &Face,
    face1: &Face,
    filleted_edge_id: EdgeId,
    options: &FilletOptions,
    flip_side: bool,
    radius_override: Option<&dyn Fn(f64) -> f64>,
) -> Result<(Face, Face, Face)> {
    let is_filleted_edge = move |edge: &Edge| edge.id() == filleted_edge_id;
    let filleted_edge =
        face0
            .edge_iter()
            .find(is_filleted_edge)
            .ok_or(FilletError::GeometryFailed {
                context: "filleted edge not found in face0",
            })?;

    let fillet_surface = build_fillet_surface(
        face0,
        face1,
        &filleted_edge,
        options,
        flip_side,
        radius_override,
    )?;

    let (new_face0, fillet_edge0) = {
        let bezier = fillet_surface.curve_v(0);
        cut_face_by_bezier(face0, bezier, filleted_edge_id).ok_or(FilletError::GeometryFailed {
            context: "cut face0 by bezier",
        })?
    };
    let (new_face1, fillet_edge1) = {
        let bezier = fillet_surface.curve_v(fillet_surface.control_points().len() - 1);
        cut_face_by_bezier(face1, bezier.inverse(), filleted_edge_id).ok_or(
            FilletError::GeometryFailed {
                context: "cut face1 by bezier",
            },
        )?
    };

    let ((v0, v1), (v2, v3)) = (fillet_edge0.ends(), fillet_edge1.ends());
    let edge0 = create_pcurve_edge((v0, (0.0, 0.0)), (v3, (1.0, 0.0)), &fillet_surface).ok_or(
        FilletError::GeometryFailed {
            context: "create pcurve edge0",
        },
    )?;
    let edge1 = create_pcurve_edge((v2, (1.0, 1.0)), (v1, (0.0, 1.0)), &fillet_surface).ok_or(
        FilletError::GeometryFailed {
            context: "create pcurve edge1",
        },
    )?;
    let fillet = {
        let fillet_boundary = [fillet_edge0.inverse(), edge0, fillet_edge1.inverse(), edge1];
        Face::new_unchecked(vec![fillet_boundary.into()], fillet_surface)
    };

    Ok((new_face0, new_face1, fillet))
}

/// Validate the profile and all actual radius evaluations before trimming
/// either carrier. An extended seam is preferred; a bounded seam is tried
/// only if the extended construction fails.
fn build_fillet_surface(
    face0: &Face,
    face1: &Face,
    edge: &Edge,
    options: &FilletOptions,
    flip_side: bool,
    radius_override: Option<&dyn Fn(f64) -> f64>,
) -> Result<NurbsSurface<Vector4>> {
    if let FilletProfile::AsymmetricChamfer {
        first_setback_mm,
        second_setback_mm,
    } = &options.profile
        && (!first_setback_mm.is_finite()
            || *first_setback_mm <= 0.0
            || !second_setback_mm.is_finite()
            || *second_setback_mm <= 0.0)
    {
        return Err(FilletError::InvalidAsymmetricChamferSetback);
    }

    let checked_radius = RuntimeRadiusValidation::default();
    let surface0 = face0.oriented_surface();
    let surface1 = face1.oriented_surface();
    let curve = edge.oriented_curve();
    let make = |radius: Option<&dyn Fn(f64) -> f64>| {
        let build = |extend| {
            fillet_surface(
                [&surface0, &surface1],
                &curve,
                RelaySampling {
                    divisions: options.divisions.get(),
                    extend,
                    flip_side,
                },
                &options.profile,
                radius,
            )
        };
        build(true).or_else(|| build(false))
    };
    let surface = if !options.profile.uses_radius() {
        make(None)
    } else if let Some(radius) = radius_override {
        make(Some(&|t| checked_radius.observe(radius(t))))
    } else {
        match &options.radius {
            RadiusSpec::Constant(radius) => make(Some(&|_| checked_radius.observe(*radius))),
            RadiusSpec::Variable(function) => make(Some(&|t| checked_radius.observe(function(t)))),
            RadiusSpec::PerEdge(radii) => radii
                .first()
                .and_then(|&radius| make(Some(&|_| checked_radius.observe(radius)))),
        }
    };
    checked_radius.ensure_valid()?;
    surface.ok_or(FilletError::GeometryFailed {
        context: "fillet surface computation",
    })
}

/// Fillets a shared edge between two faces, optionally updating adjacent side faces.
///
/// Returns `(new_face0, new_face1, fillet_face, new_side0, new_side1)`.
///
/// # Errors
///
/// Returns [`FilletError`] when the core fillet geometry cannot be built or its adjacent
/// carrier-edge reconstruction fails.
pub fn fillet_with_side(
    face0: &Face,
    face1: &Face,
    filleted_edge_id: EdgeId,
    side0: Option<&Face>,
    side1: Option<&Face>,
    options: &FilletOptions,
) -> SideFilletResult {
    fillet_with_side_radius(face0, face1, filleted_edge_id, side0, side1, options, None)
}

/// Like [`fillet_with_side`], with a borrowed radius function supplied by a
/// selected-edge fragment's original wire parameterization. This avoids
/// boxing or restarting a variable radius at each fallback segment.
///
/// # Errors
///
/// Returns [`FilletError`] when fillet geometry or carrier reconstruction fails.
pub fn fillet_with_side_radius(
    face0: &Face,
    face1: &Face,
    filleted_edge_id: EdgeId,
    side0: Option<&Face>,
    side1: Option<&Face>,
    options: &FilletOptions,
    radius_override: Option<&dyn Fn(f64) -> f64>,
) -> SideFilletResult {
    let (new_face0, new_face1, fillet) = if radius_override.is_some() {
        match fillet_on_side(
            face0,
            face1,
            filleted_edge_id,
            options,
            false,
            radius_override,
        ) {
            Ok(result) => Ok(result),
            Err(FilletError::InvalidRadius) => Err(FilletError::InvalidRadius),
            Err(_) => fillet_on_side(
                face0,
                face1,
                filleted_edge_id,
                options,
                true,
                radius_override,
            ),
        }?
    } else {
        fillet(face0, face1, filleted_edge_id, options)?
    };

    let (front_edge0, back_edge0) = {
        let fillet_edge_id = fillet.absolute_boundaries()[0][0].id();
        find_adjacent_edge(&new_face0, fillet_edge_id).ok_or(FilletError::GeometryFailed {
            context: "find adjacent edge in new_face0",
        })?
    };
    let (front_edge1, back_edge1) = {
        let fillet_edge_id = fillet.absolute_boundaries()[0][2].id();
        find_adjacent_edge(&new_face1, fillet_edge_id).ok_or(FilletError::GeometryFailed {
            context: "find adjacent edge in new_face1",
        })?
    };

    let is_filleted_edge = |edge: &Edge| edge.id() == filleted_edge_id;
    let filleted_edge =
        face0
            .edge_iter()
            .find(is_filleted_edge)
            .ok_or(FilletError::GeometryFailed {
                context: "filleted edge not found in face0",
            })?;
    let (v0, v1) = filleted_edge.ends();

    let new_side0 = side0.and_then(|side0| {
        let fillet_edge = &fillet.absolute_boundaries()[0][1];
        create_new_side(side0, fillet_edge, v0.id(), &front_edge0, &back_edge1)
    });
    let new_side1 = side1.and_then(|side1| {
        let fillet_edge = &fillet.absolute_boundaries()[0][3];
        create_new_side(side1, fillet_edge, v1.id(), &front_edge1, &back_edge0)
    });
    Ok((new_face0, new_face1, fillet, new_side0, new_side1))
}

/// Applies a topology edit to a detached shell and commits only on success.
///
/// Shell cloning preserves edge identities, which the fillet wire and adjacency
/// indices need. Edits must replace topology rather than mutate the geometry
/// stored behind shared edge/face handles.
pub fn edit_shell_transactionally(
    shell: &mut Shell,
    edit: impl FnOnce(&mut Shell) -> Result<()>,
) -> Result<()> {
    let mut candidate = shell.clone();
    edit(&mut candidate)?;
    *shell = candidate;
    Ok(())
}

/// Fillets along a wire of edges sharing a common face in the shell.
///
/// Supports both open and closed wires. Modifies `shell` in place by replacing
/// filleted faces and adding new fillet faces.
///
/// # Errors
///
/// Returns [`FilletError`] for discontinuous/unsupported wires, missing shared or adjacent
/// faces, invalid per-edge radii, or failed surface/topology construction.
pub fn fillet_along_wire(shell: &mut Shell, wire: &Wire, options: &FilletOptions) -> Result<()> {
    fillet_along_wire_with_radius(shell, wire, options, None)
}

/// The optional radius callback uses each surviving edge's own parameter,
/// already mapped back to the original selection by the caller.
pub fn fillet_along_wire_with_radius(
    shell: &mut Shell,
    wire: &Wire,
    options: &FilletOptions,
    radius_override: Option<&dyn Fn(usize, f64) -> f64>,
) -> Result<()> {
    if !options.profile.uses_radius() {
        return Err(FilletError::AsymmetricChamferWireUnsupported);
    }
    options.validated_radius_upper_bound()?;
    if wire.len() < 2 || !wire.is_continuous() {
        return Err(FilletError::DiscontinuousWire);
    }
    let closed = wire.is_cyclic();
    // Closed wires require continuous radius at the actual closing seam.
    if closed && let RadiusSpec::Variable(function) = &options.radius {
        validate_closed_radius(function(0.0), function(1.0))?;
        if let Some(radius) = radius_override {
            validate_closed_radius(radius(0, 0.0), radius(wire.len() - 1, 1.0))?;
        }
    }

    let shared_face_index =
        find_shared_face_with_front_edge(shell, wire).ok_or(FilletError::SharedFaceNotFound)?;
    let adjacent_faces = enumerate_adjacent_faces(shell, wire, shared_face_index)
        .ok_or(FilletError::AdjacentFacesNotFound)?;
    let mut fillet_surfaces = build_wire_surfaces(
        shell,
        wire,
        shared_face_index,
        &adjacent_faces,
        options,
        radius_override,
    )?;
    reconcile_wire_seams(&mut fillet_surfaces, closed)?;

    // Both wire constructors can replace adjacent faces before a later cut
    // fails. Never expose these partial edits to the caller or its per-edge
    // fallback: only commit the fully reconstructed shell.
    edit_shell_transactionally(shell, |candidate| {
        if closed {
            fillet_along_wire_closed(
                candidate,
                wire,
                shared_face_index,
                &adjacent_faces,
                &fillet_surfaces,
            )
        } else {
            fillet_along_wire_open(
                candidate,
                wire,
                shared_face_index,
                &adjacent_faces,
                &fillet_surfaces,
            )
        }
    })
}

fn validate_closed_radius(start: f64, end: f64) -> Result<()> {
    let validation = RuntimeRadiusValidation::default();
    validation.observe(start);
    validation.observe(end);
    validation.ensure_valid()?;
    if start.near2(&end) {
        Ok(())
    } else {
        Err(FilletError::VariableRadiusUnsupported)
    }
}

/// Build all surfaces using one checked, edge-local radius interface. Only
/// global variable/per-edge radius specifications need wire-length sampling.
fn build_wire_surfaces(
    shell: &Shell,
    wire: &Wire,
    shared_face: BoundaryLocation,
    adjacent_faces: &[BoundaryLocation],
    options: &FilletOptions,
    radius_override: Option<&dyn Fn(usize, f64) -> f64>,
) -> Result<Vec<NurbsSurface<Vector4>>> {
    let checked = RuntimeRadiusValidation::default();
    let make = |radius: &dyn Fn(usize, f64) -> f64| {
        fillet_surfaces_along_wire(
            shell,
            wire,
            shared_face,
            adjacent_faces,
            |index, parameter| checked.observe(radius(index, parameter)),
            options.divisions.get(),
            &options.profile,
        )
    };
    let surfaces = match (&options.radius, radius_override) {
        (RadiusSpec::Variable(_), Some(radius)) => make(radius),
        (RadiusSpec::Constant(radius), _) => make(&|_, _| *radius),
        (RadiusSpec::Variable(function), None) => {
            let (starts, spans) = wire_edge_starts_and_spans(wire)
                .ok_or(FilletError::FilletSurfaceComputationFailed)?;
            make(&|index, t| function(spans[index].mul_add(t, starts[index]).clamp(0.0, 1.0)))
        }
        (RadiusSpec::PerEdge(radii), _) => {
            if radii.len() != wire.len() {
                return Err(FilletError::PerEdgeRadiusMismatch {
                    given: radii.len(),
                    expected: wire.len(),
                });
            }
            let (starts, spans) = wire_edge_starts_and_spans(wire)
                .ok_or(FilletError::FilletSurfaceComputationFailed)?;
            let ends: Vec<_> = starts
                .iter()
                .zip(&spans)
                .map(|(start, span)| start + span)
                .collect();
            make(&|index, t| {
                let global_t = spans[index].mul_add(t, starts[index]).clamp(0.0, 1.0);
                // Preserve the original left-inclusive boundary convention.
                let radius_index = ends
                    .partition_point(|&end| end < global_t)
                    .min(radii.len() - 1);
                radii[radius_index]
            })
        }
    };
    checked.ensure_valid()?;
    surfaces.ok_or(FilletError::FilletSurfaceComputationFailed)
}

/// Match the complementary homogeneous control points of two successive
/// surfaces. Different cross-section layouts cannot be joined safely.
fn average_wire_seam(
    previous: &mut NurbsSurface<Vector4>,
    next: &mut NurbsSurface<Vector4>,
) -> Result<()> {
    let rows = previous.control_points().len();
    if rows == 0 || rows != next.control_points().len() {
        return Err(FilletError::FilletSurfaceComputationFailed);
    }
    for row in 0..rows {
        let last = previous.control_points()[row]
            .len()
            .checked_sub(1)
            .ok_or(FilletError::FilletSurfaceComputationFailed)?;
        if next.control_points()[row].is_empty() {
            return Err(FilletError::FilletSurfaceComputationFailed);
        }
        let midpoint = (*previous.control_point(row, last) + *next.control_point(row, 0)) / 2.0;
        *previous.control_point_mut(row, last) = midpoint;
        *next.control_point_mut(row, 0) = midpoint;
    }
    Ok(())
}

fn reconcile_wire_seams(surfaces: &mut [NurbsSurface<Vector4>], closed: bool) -> Result<()> {
    if surfaces.len() < 2 {
        return Err(FilletError::FilletSurfaceComputationFailed);
    }
    for index in 1..surfaces.len() {
        let (before, after) = surfaces.split_at_mut(index);
        average_wire_seam(&mut before[index - 1], &mut after[0])?;
    }
    if closed {
        let last = surfaces.len() - 1;
        let (before, after) = surfaces.split_at_mut(last);
        average_wire_seam(&mut after[0], &mut before[0])?;
    }
    Ok(())
}

/// Construct a linear parameter-curve edge between two vertices on the
/// same fillet surface. Search hints and starting parameters are supplied
/// separately because open-wire endpoints and closed-wire seams differ.
fn create_fillet_pcurve_edge(
    surface: &NurbsSurface<Vector4>,
    front: &Vertex,
    back: &Vertex,
    start_uv: (f64, f64),
    end_hint: (f64, f64),
) -> Option<Edge> {
    let end_uv = surface.search_parameter(back.point(), end_hint, 100)?;
    let param_line = Line(
        Point2::new(start_uv.0, start_uv.1),
        Point2::new(end_uv.0, end_uv.1),
    );
    let pcurve = ParameterCurveLinear::new(param_line, surface.clone());
    Some(Edge::new_unchecked(front, back, pcurve.into()))
}

/// Surface parameters for the transverse seam at each rail end.
/// The first coordinate is the shared carrier's parameter, the second is
/// the adjacent carrier's search hint.
const INTERIOR_SEAMS: [(f64, f64); 2] = [(1.0, 1.0), (2.0, 2.0)];

fn assemble_wire_fillet_face(
    surface: NurbsSurface<Vector4>,
    shared_rail: &Edge,
    adjacent_rail: &Edge,
    seams: [(f64, f64); 2],
) -> Result<Face> {
    let [(front_start, front_hint), (back_start, back_hint)] = seams;
    let front = create_fillet_pcurve_edge(
        &surface,
        shared_rail.front(),
        adjacent_rail.back(),
        (0.0, front_start),
        (1.0, front_hint),
    )
    .ok_or(FilletError::GeometryFailed {
        context: "construct front fillet seam",
    })?;
    let back = create_fillet_pcurve_edge(
        &surface,
        shared_rail.back(),
        adjacent_rail.front(),
        (0.0, back_start),
        (1.0, back_hint),
    )
    .ok_or(FilletError::GeometryFailed {
        context: "construct back fillet seam",
    })?;
    let boundary = [
        shared_rail.inverse(),
        front,
        adjacent_rail.inverse(),
        back.inverse(),
    ]
    .into();
    Ok(Face::new_unchecked(vec![boundary], surface))
}

/// The same three-surface interior construction applies to both an open
/// chain's interior and a closed chain's extended-rail junction.
fn create_interior_fillet_face(
    shell: &mut Shell,
    adjacent: BoundaryLocation,
    surfaces: [&NurbsSurface<Vector4>; 3],
) -> Result<Face> {
    let surface = concat_fillet_surface(&surfaces).ok_or(FilletError::GeometryFailed {
        context: "concat interior fillet surface",
    })?;
    let shared_rail = create_free_edge(surfaces[1].curve_v(0).into());
    let adjacent_rail =
        cut_face_by_last_bezier(shell, adjacent, &surface).ok_or(FilletError::GeometryFailed {
            context: "cut adjacent interior fillet carrier",
        })?;
    assemble_wire_fillet_face(surface, &shared_rail, &adjacent_rail, INTERIOR_SEAMS)
}

#[derive(Clone, Copy)]
enum OpenWireEnd {
    First,
    Last,
}

/// The endpoint rail uses one extended segment and its single neighboring
/// segment, with the exposed end trimmed against the original carrier edge.
fn create_open_end_fillet(
    shell: &mut Shell,
    selected: EdgeId,
    shared: BoundaryLocation,
    adjacent: BoundaryLocation,
    surfaces: [&NurbsSurface<Vector4>; 2],
    end: OpenWireEnd,
) -> Result<Face> {
    let (front, back) =
        find_adjacent_edge(&shell[shared.face], selected).ok_or(FilletError::GeometryFailed {
            context: "find adjacent carrier edge at wire end",
        })?;
    let (mut rail, neighbor, hint) = match end {
        OpenWireEnd::First => (surfaces[0].curve_v(0), front, (0.0, 1.0)),
        OpenWireEnd::Last => (surfaces[1].curve_v(0), back, (1.0, 2.0)),
    };
    let (parameter, _) = search_closest_parameter(&rail, &neighbor.oriented_curve(), hint, 100)
        .ok_or(FilletError::GeometryFailed {
            context: "trim exposed fillet rail",
        })?;
    let tail = rail.cut(parameter);
    if matches!(end, OpenWireEnd::First) {
        rail = tail;
    }
    let shared_rail = create_free_edge(rail.into());
    let surface = concat_fillet_surface(&surfaces).ok_or(FilletError::GeometryFailed {
        context: "concat wire-end fillet surface",
    })?;
    let adjacent_rail =
        cut_face_by_last_bezier(shell, adjacent, &surface).ok_or(FilletError::GeometryFailed {
            context: "cut adjacent wire-end fillet carrier",
        })?;
    let (start, finish) = shared_rail.curve().range_tuple();
    let seams = match end {
        OpenWireEnd::First => [(start, 0.0), (1.0, 1.0)],
        OpenWireEnd::Last => [(1.0, 1.0), (finish + 1.0, 2.0)],
    };
    assemble_wire_fillet_face(surface, &shared_rail, &adjacent_rail, seams)
}

/// Replace the shared carrier's selected run and trim the two remaining
/// boundary neighbors. A single neighbor can span both open ends.
fn rebuild_open_carrier(
    shell: &mut Shell,
    wire: &Wire,
    shared_face_index: BoundaryLocation,
    fillet_faces: &Shell,
) -> Result<()> {
    let mut previous_vertex = None;
    let mut new_wire = fillet_faces
        .face_iter()
        .map(|face| {
            let edge = &face.boundaries()[0][0];
            let v0 = Vertex::new(edge.front().point());
            let v1 = previous_vertex
                .as_ref()
                .map_or_else(|| Vertex::new(edge.back().point()), Vertex::clone);
            let new_edge = Edge::new_unchecked(&v0, &v1, edge.oriented_curve());
            previous_vertex = Some(v0);
            new_edge.inverse()
        })
        .collect::<Wire>();

    let shared_face = &mut shell[shared_face_index.face];
    let (front_edge, _) =
        find_adjacent_edge(shared_face, wire[0].id()).ok_or(FilletError::GeometryFailed {
            context: "find front edge on shared face",
        })?;
    let (_, back_edge) = find_adjacent_edge(shared_face, wire[wire.len() - 1].id()).ok_or(
        FilletError::GeometryFailed {
            context: "find back edge on shared face",
        },
    )?;

    let mut boundaries = shared_face.boundaries();
    let front_vertex = new_wire.front_vertex().ok_or(FilletError::GeometryFailed {
        context: "front vertex of reconstructed wire",
    })?;
    let back_vertex = new_wire.back_vertex().ok_or(FilletError::GeometryFailed {
        context: "back vertex of reconstructed wire",
    })?;

    if front_edge == back_edge {
        let pre_new_edge = front_edge
            .not_strictly_cut(front_vertex)
            .ok_or(FilletError::GeometryFailed {
                context: "cut front edge (same as back)",
            })?
            .0;
        let new_edge = pre_new_edge
            .not_strictly_cut(back_vertex)
            .ok_or(FilletError::GeometryFailed {
                context: "cut back edge (same as front)",
            })?
            .1;
        new_wire.push_front(new_edge);
    } else {
        let new_front_edge = front_edge
            .not_strictly_cut(front_vertex)
            .ok_or(FilletError::GeometryFailed {
                context: "cut front edge",
            })?
            .0;
        let new_back_edge = back_edge
            .not_strictly_cut(back_vertex)
            .ok_or(FilletError::GeometryFailed {
                context: "cut back edge",
            })?
            .1;
        new_wire.push_front(new_front_edge);
        new_wire.push_back(new_back_edge);

        let boundary = &boundaries[shared_face_index.boundary];
        let len =
            boundary
                .len()
                .checked_sub(new_wire.len())
                .ok_or(FilletError::GeometryFailed {
                    context: "reconstructed wire exceeds carrier boundary",
                })?;
        let top_index = shared_face_index.edge + new_wire.len() - 1;
        (0..len).for_each(|i| {
            new_wire.push_back(boundary[(top_index + i) % boundary.len()].clone());
        });
    }
    boundaries[shared_face_index.boundary] = new_wire;
    *shared_face = Face::new_unchecked(boundaries, shared_face.oriented_surface());

    Ok(())
}

fn fillet_along_wire_open(
    shell: &mut Shell,
    wire: &Wire,
    shared_face_index: BoundaryLocation,
    adjacent_faces: &[BoundaryLocation],
    fillet_surfaces: &[NurbsSurface<Vector4>],
) -> Result<()> {
    let len = wire.len();
    let mut fillet_faces = Shell::new();
    for (index, adjacent) in adjacent_faces
        .iter()
        .copied()
        .enumerate()
        .take(len - 1)
        .skip(1)
    {
        fillet_faces.push(create_interior_fillet_face(
            shell,
            adjacent,
            [
                &fillet_surfaces[index - 1],
                &fillet_surfaces[index],
                &fillet_surfaces[index + 1],
            ],
        )?);
    }
    // Preserve the topology-edit order: interior carriers first, then the
    // exposed start and end carriers, then reconstruct the shared boundary.
    let first = create_open_end_fillet(
        shell,
        wire[0].id(),
        shared_face_index,
        adjacent_faces[0],
        [&fillet_surfaces[0], &fillet_surfaces[1]],
        OpenWireEnd::First,
    )?;
    fillet_faces.insert(0, first);
    let last = create_open_end_fillet(
        shell,
        wire[len - 1].id(),
        shared_face_index,
        adjacent_faces[len - 1],
        [&fillet_surfaces[len - 2], &fillet_surfaces[len - 1]],
        OpenWireEnd::Last,
    )?;
    fillet_faces.push(last);
    rebuild_open_carrier(shell, wire, shared_face_index, &fillet_faces)?;
    shell.extend(fillet_faces);
    Ok(())
}

/// Closed-wire fillet face construction.
///
/// All faces are created uniformly using circular indexing -- no special
/// "first" or "last" face since the wire wraps around.
fn fillet_along_wire_closed(
    shell: &mut Shell,
    wire: &Wire,
    shared_face_index: BoundaryLocation,
    adjacent_faces: &[BoundaryLocation],
    fillet_surfaces: &[NurbsSurface<Vector4>],
) -> Result<()> {
    if let Some(reconstructed) = closed_wire::reconstruct(
        shell,
        wire,
        shared_face_index.face,
        adjacent_faces,
        fillet_surfaces,
    ) {
        *shell = reconstructed;
        return Ok(());
    }
    // Non-coincident junctions require a miter/corner intersection; the
    // existing extended-rail construction is kept for that distinct case.
    let n = fillet_surfaces.len();

    // Build fillet faces with circular [prev, curr, next] windowing.
    let mut fillet_faces = Shell::new();
    for i in 0..n {
        let prev = (i + n - 1) % n;
        let next = (i + 1) % n;
        fillet_faces.push(create_interior_fillet_face(
            shell,
            adjacent_faces[i],
            [
                &fillet_surfaces[prev],
                &fillet_surfaces[i],
                &fillet_surfaces[next],
            ],
        )?);
    }

    // Rebuild the shared face boundary: replace the entire boundary with
    // a closed wire built from the fillet face edges.
    {
        let face_edges: Vec<_> = fillet_faces
            .face_iter()
            .map(|face| face.boundaries()[0][0].clone())
            .collect();

        let first_vertex = Vertex::new(face_edges[0].back().point());
        let mut previous_vertex = first_vertex.clone();
        let mut wire_edges = Vec::with_capacity(n);
        for (i, edge) in face_edges.iter().enumerate() {
            let v1 = previous_vertex.clone();
            let v0 = if i == n - 1 {
                first_vertex.clone()
            } else {
                Vertex::new(edge.front().point())
            };
            let new_edge = Edge::new_unchecked(&v0, &v1, edge.oriented_curve());
            wire_edges.push(new_edge.inverse());
            previous_vertex = v0;
        }

        let new_wire: Wire = wire_edges.into();

        let shared_face = &mut shell[shared_face_index.face];
        let mut boundaries = shared_face.boundaries();
        boundaries[shared_face_index.boundary] = new_wire;
        *shared_face = Face::new_unchecked(boundaries, shared_face.oriented_surface());
    }

    shell.extend(fillet_faces);

    Ok(())
}

#[cfg(test)]
mod fillet_pcurve_edge_tests {
    use super::*;

    fn seam_test_surface(offset: f64) -> NurbsSurface<Vector4> {
        let knots = KnotVector::bezier_knot(1);
        let points = [0.0, 1.0]
            .into_iter()
            .map(|x| {
                [0.0, 1.0]
                    .into_iter()
                    .map(|y| Point3::new(x, offset + y, 0.0).to_homogeneous())
                    .collect()
            })
            .collect();
        NurbsSurface::new(BsplineSurface::new_unchecked(
            (knots.clone(), knots),
            points,
        ))
    }

    #[test]
    fn wire_seam_averaging_preserves_open_endpoints_and_closes_loop() {
        let original = [
            seam_test_surface(0.0),
            seam_test_surface(3.0),
            seam_test_surface(6.0),
        ];
        for closed in [false, true] {
            let mut surfaces = original.clone();
            reconcile_wire_seams(&mut surfaces, closed).unwrap();
            for row in 0..2 {
                for index in 1..surfaces.len() {
                    let expected = (*original[index - 1].control_point(row, 1)
                        + *original[index].control_point(row, 0))
                        / 2.0;
                    assert!(surfaces[index - 1].control_point(row, 1).near(&expected));
                    assert!(surfaces[index].control_point(row, 0).near(&expected));
                }
                let first = *original[0].control_point(row, 0);
                let last = *original[2].control_point(row, 1);
                if closed {
                    let expected = (first + last) / 2.0;
                    assert!(surfaces[0].control_point(row, 0).near(&expected));
                    assert!(surfaces[2].control_point(row, 1).near(&expected));
                } else {
                    assert!(surfaces[0].control_point(row, 0).near(&first));
                    assert!(surfaces[2].control_point(row, 1).near(&last));
                }
            }
        }
    }

    #[test]
    fn wire_reconstruction_rejects_empty_and_single_edge_wires() {
        let mut shell = Shell::default();
        let options = FilletOptions::default();
        let first = Vertex::new(Point3::origin());
        let last = Vertex::new(Point3::new(1.0, 0.0, 0.0));
        let curve = NurbsCurve::from(BsplineCurve::new_unchecked(
            KnotVector::bezier_knot(1),
            vec![first.point(), last.point()],
        ));
        let edge = Edge::new_unchecked(&first, &last, curve.into());
        for wire in [Wire::new(), Wire::from(vec![edge])] {
            assert!(matches!(
                fillet_along_wire(&mut shell, &wire, &options),
                Err(FilletError::DiscontinuousWire)
            ));
            assert!(shell.is_empty());
        }
    }

    #[test]
    fn seam_edge_evaluates_on_the_original_carrier() {
        let knots = KnotVector::bezier_knot(1);
        let homogeneous_points = [0.0, 1.0]
            .into_iter()
            .map(|x| {
                [0.0, 1.0]
                    .into_iter()
                    .map(|y| Point3::new(x, y, 0.0).to_homogeneous())
                    .collect()
            })
            .collect();
        let plane = NurbsSurface::new(BsplineSurface::new_unchecked(
            (knots.clone(), knots),
            homogeneous_points,
        ));
        let front = Vertex::new(plane.evaluate(0.0, 0.2));
        let back = Vertex::new(plane.evaluate(1.0, 0.8));
        let edge = create_fillet_pcurve_edge(&plane, &front, &back, (0.0, 0.2), (1.0, 0.8))
            .expect("the second endpoint lies on the parameterized carrier");
        let curve = edge.oriented_curve();
        for t in [0.0, 0.2, 0.5, 0.8, 1.0] {
            let expected = Point3::new(t, 0.6f64.mul_add(t, 0.2), 0.0);
            let actual = curve.evaluate(t);
            assert!(
                (actual - expected).norm() < 1.0e-9,
                "t={t}: expected {expected:?}, got {actual:?}",
            );
        }
    }
}
