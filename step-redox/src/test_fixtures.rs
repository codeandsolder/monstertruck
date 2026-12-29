//! Shared authored specimens and explicit source corruptions for regression tests.
use anyhow::{Context, Result, ensure};
use monstertruck_io::step::load::ParsedStepSource;
use step_p21::ast::{Exchange, Parameter};

pub const BATCHED_SPLINE_RELIEFS: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_batched_spline_reliefs.step");

pub const DRAFTED_ROUND_RELIEFS: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_drafted_round_reliefs.step");

pub const SPHERICAL_RELIEFS: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_split_spherical_reliefs.step");

pub const SCREW_GROOVE: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_screw_groove.step");

/// The independently authored groove consists of three rational screw
/// strips. Derive their source identities from the authored surface kind,
/// not from STEP entity ordering or the screw recognizer's candidate list.
pub fn authored_screw_strip_faces(entities: &[step_p21::ast::EntityInstance]) -> Result<Vec<u64>> {
    use step_p21::ast::EntityInstance;
    let solid_id = authored_solid_id(entities)?;
    let index = step_p21::graph::build_index(entities);
    let faces = crate::brep::strict_closed_shell_faces(solid_id, entities, &index)
        .map_err(anyhow::Error::msg)?;
    let mut strips = faces
        .into_iter()
        .filter(|&face| {
            crate::brep::face_surface(face, entities, &index)
                .and_then(|surface| index.get(&surface))
                .is_some_and(|&ordinal| {
                    matches!(&entities[ordinal], EntityInstance::Complex { subsuper, .. }
                        if subsuper.0.iter().any(|record| record.name == "RATIONAL_B_SPLINE_SURFACE"))
                })
        })
        .collect::<Vec<_>>();
    strips.sort_unstable();
    ensure!(
        strips.len() == 3,
        "authored screw has three rational strips"
    );
    Ok(strips)
}

pub fn authored_solid_id(entities: &[step_p21::ast::EntityInstance]) -> Result<u64> {
    let ids = crate::brep::manifold_solid_ids(entities);
    let &[solid_id] = ids.as_slice() else {
        anyhow::bail!("expected one authored solid");
    };
    Ok(solid_id)
}

pub const MIXED_CARRIER_CHAMFERS: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_mixed_carrier_chamfers.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const PARTIAL_BORED_CAP: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_partial_bored_cap.step");

/// The four independently authored sharp box corners, not arbitrary
/// detector candidates on the neighboring planar walls.
pub fn authored_corner_chamfers() -> Result<Vec<crate::edge_treatments::EdgeTreatmentEvidence>> {
    use crate::edge_treatments::{EdgeTreatmentKind, EdgeTreatmentVirtualEdge};
    let evidence = crate::detect_edge_treatment_evidence_bytes(MIXED_CARRIER_CHAMFERS)?;
    let close = |a, b| crate::math3::distance(a, b) <= crate::numeric::NUMERICAL_GEOMETRY_TOL_MM;
    [[0., 0.], [6., 0.], [6., 4.], [0., 4.]]
        .into_iter()
        .map(|[x, y]| {
            let start = [x, y, 0.];
            let end = [x, y, 3.];
            let matching = evidence
                .iter()
                .filter(|item| {
                    let EdgeTreatmentVirtualEdge::Segment { start_mm, end_mm } = item.virtual_edge
                    else {
                        return false;
                    };
                    item.kind == EdgeTreatmentKind::PlanarChamfer
                        && ((close(start_mm, start) && close(end_mm, end))
                            || (close(start_mm, end) && close(end_mm, start)))
                })
                .collect::<Vec<_>>();
            let [item] = matching.as_slice() else {
                anyhow::bail!(
                    "expected one chamfer at authored corner ({x}, {y}), got {}",
                    matching.len()
                );
            };
            Ok((*item).clone())
        })
        .collect()
}

/// Rigidly place an authored, unmapped, single-solid specimen. Transform
/// positions and directions in the 3-D carrier graph; leave chart coordinates,
/// vector magnitudes, knot parameters and physical units unchanged.
pub fn place_authored_fixture(
    bytes: &[u8],
    rotate: impl Fn([f64; 3]) -> [f64; 3],
    translation: [f64; 3],
) -> Result<Exchange> {
    let mut exchange = ParsedStepSource::parse(bytes)?.exchange;
    let [section] = exchange.data.as_mut_slice() else {
        anyhow::bail!("expected one authored DATA section");
    };
    authored_solid_id(&section.entities)?;
    for entity in &mut section.entities {
        let Some(record) = step_p21::graph::simple_record_mut(entity) else {
            continue;
        };
        ensure!(
            !matches!(
                record.name.as_str(),
                "MAPPED_ITEM" | "ITEM_DEFINED_TRANSFORMATION"
            ),
            "fixture must have no mapped component placement"
        );
        let position = record.name == "CARTESIAN_POINT";
        if !position && record.name != "DIRECTION" {
            continue;
        }
        let Parameter::List(params) = &mut record.parameter else {
            anyhow::bail!("malformed authored coordinate record");
        };
        let Some(Parameter::List(coords)) = params.get_mut(1) else {
            anyhow::bail!("missing authored coordinate tuple");
        };
        let [x, y, z] = coords.as_slice() else {
            ensure!(coords.len() == 2, "expected a 2-D or 3-D coordinate");
            continue;
        };
        let [Some(x), Some(y), Some(z)] = [x, y, z].map(crate::step_entities::number) else {
            anyhow::bail!("nonnumeric authored coordinate");
        };
        let mut xyz = rotate([x, y, z]);
        if position {
            xyz = crate::math3::add(xyz, translation);
        }
        ensure!(
            xyz.iter().all(|coordinate| coordinate.is_finite()),
            "nonfinite transformed coordinate"
        );
        *coords = xyz.map(Parameter::Real).to_vec();
    }
    Ok(exchange)
}

/// A translated, obliquely inclined authored solid.
/// Use a rational orthonormal rotation so the two cap and carrier bases
/// are not independently rounded by an exporter.
#[cfg(feature = "cad-kernel-monstertruck")]
pub fn incline_authored_fixture(bytes: &[u8]) -> Result<String> {
    let exchange = place_authored_fixture(
        bytes,
        |[x, y, z]| {
            [
                crate::math3::dot([0.6, 0., 0.8], [x, y, z]),
                y,
                crate::math3::dot([-0.8, 0., 0.6], [x, y, z]),
            ]
        },
        [13., -7., 4.],
    )?;
    crate::write_exchange(&exchange)
}

#[cfg(feature = "cad-kernel-monstertruck")]
pub const TAPERED_RELIEF_ARRAY: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_tapered_relief_array.step");

/// Flip only the selected strip's face sense, leaving its complete oriented
/// trim, carrier geometry and topology unchanged.
pub fn contradictory_strip_senses(
    bytes: &[u8],
    strip_count: usize,
    count: usize,
) -> Result<(Exchange, Vec<u64>)> {
    let mut source = ParsedStepSource::parse(bytes)?.exchange;
    let [section] = source.data.as_mut_slice() else {
        anyhow::bail!("expected one authored DATA section");
    };
    let entities = &mut section.entities;
    let ids = crate::brep::manifold_solid_ids(entities);
    let &[solid] = ids.as_slice() else {
        anyhow::bail!("expected one authored solid");
    };
    let index = step_p21::graph::build_index(entities);
    let mut strips = crate::brep::strict_closed_shell_faces(solid, entities, &index)
        .map_err(anyhow::Error::msg)?
        .into_iter()
        .filter(|&face| {
            crate::brep::face_surface(face, entities, &index)
                .and_then(|surface| step_p21::graph::simple_record(&entities[index[&surface]]))
                .is_some_and(|record| record.name == "B_SPLINE_SURFACE_WITH_KNOTS")
        })
        .collect::<Vec<_>>();
    strips.sort_unstable();
    ensure!(
        count > 0 && strips.len() == strip_count && count <= strips.len(),
        "invalid strip corruption count"
    );
    strips.truncate(count);
    for &face in &strips {
        let record = step_p21::graph::simple_record_mut(&mut entities[index[&face]])
            .context("authored strip face")?;
        let Parameter::List(params) = &mut record.parameter else {
            anyhow::bail!("face parameter list");
        };
        let Some(Parameter::Enumeration(sense)) = params.get_mut(3) else {
            anyhow::bail!("face sense");
        };
        ensure!(
            sense == "T",
            "authored strip starts with positive face sense"
        );
        "F".clone_into(sense);
    }
    Ok((source, strips))
}

fn authored_spline_edge_curves(
    entities: &[step_p21::ast::EntityInstance],
    index: &std::collections::HashMap<u64, usize>,
) -> Vec<(u64, u64)> {
    use step_p21::graph::{entity_id, entity_ref_value, simple_record};
    entities
        .iter()
        .filter_map(|entity| {
            let edge = simple_record(entity)?;
            if edge.name != "EDGE_CURVE" {
                return None;
            }
            let Parameter::List(params) = &edge.parameter else {
                return None;
            };
            let curve = entity_ref_value(params.get(3)?)?;
            let geometry = simple_record(&entities[*index.get(&curve)?])?;
            (geometry.name == "B_SPLINE_CURVE_WITH_KNOTS").then_some((entity_id(entity), curve))
        })
        .collect()
}

/// Deliberately inconsistent authored cap loci: only a private interior
/// control point of each selected cap curve changes. The strip carriers,
/// endpoints, source topology and all other coordinates stay exact.
#[cfg(feature = "cad-kernel-monstertruck")]
pub struct AuthoredCapDisagreement {
    pub source: String,
    pub solid_id: u64,
    pub perturbed_edges: Vec<u64>,
    pub flipped_faces: Vec<u64>,
}

#[cfg(feature = "cad-kernel-monstertruck")]
pub fn authored_cap_disagreement(precision_mm: f64) -> Result<AuthoredCapDisagreement> {
    use crate::step_entities::{cartesian_point, entity_ref, named_entity_parameters, push_point};
    use step_p21::graph::{build_index, entity_id, entity_ref_value, simple_record_mut};
    let exact = std::str::from_utf8(BATCHED_SPLINE_RELIEFS)?;
    ensure!(
        exact.contains("LENGTH_MEASURE(1.E-07)"),
        "expected authored source precision"
    );
    let authored = exact.replace(
        "LENGTH_MEASURE(1.E-07)",
        &format!("LENGTH_MEASURE({precision_mm:.12})"),
    );
    let (mut exchange, flipped_faces) = contradictory_strip_senses(authored.as_bytes(), 13, 10)?;
    let entities = &mut exchange.data[0].entities;
    let solid_id = authored_solid_id(entities)?;
    let index = build_index(entities);
    // The recipe authors thirteen cubic strips, each with two cap
    // curves. The remaining edges are lines. Locate the authored caps
    // from their literal records rather than the precision auditor.
    let mut caps = authored_spline_edge_curves(entities, &index);
    caps.sort_unstable();
    ensure!(
        caps.len() == 26,
        "expected exactly 26 authored spline cap edges"
    );
    ensure!(
        caps.iter()
            .map(|(_, curve)| *curve)
            .collect::<std::collections::BTreeSet<_>>()
            .len()
            == 26,
        "authored cap curves must be distinct"
    );
    caps.truncate(10);
    let mut next = entities
        .iter()
        .map(entity_id)
        .max()
        .context("missing source entities")?
        + 1;
    for &(_, curve) in &caps {
        let params = named_entity_parameters(curve, "B_SPLINE_CURVE_WITH_KNOTS", entities, &index)
            .context("authored cap curve")?;
        let Parameter::List(poles) = &params[2] else {
            anyhow::bail!("missing authored cap poles");
        };
        ensure!(poles.len() == 4, "expected an independently authored cubic");
        let pole = entity_ref_value(&poles[1]).context("authored cap interior pole")?;
        let mut point = cartesian_point(pole, entities, &index).context("authored cap point")?;
        // 20 picometres: far below the strict geometric proof quantum,
        // but distinctly larger than the picometre audit target.
        point[1] += 2e-8;
        let new_pole = push_point(entities, &mut next, point);
        let record =
            simple_record_mut(&mut entities[index[&curve]]).context("authored cap curve")?;
        let Parameter::List(params) = &mut record.parameter else {
            anyhow::bail!("cap params");
        };
        let Parameter::List(poles) = &mut params[2] else {
            anyhow::bail!("cap poles");
        };
        poles[1] = entity_ref(new_pole);
    }
    Ok(AuthoredCapDisagreement {
        source: crate::write_exchange(&exchange)?,
        solid_id,
        perturbed_edges: caps.into_iter().map(|(edge, _)| edge).collect(),
        flipped_faces,
    })
}

pub const ANNULAR_CHANNEL_END: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_annular_channel_end.step");

/// A private copy of the two authored cylinder intersection splines,
/// with a smooth radial displacement in both cylinder charts. All
/// original end vertices, directed edges, faces and carriers survive.
pub struct AuthoredCylinderDisagreement {
    pub source: String,
    pub solid_id: u64,
    pub edges: [u64; 2],
}

pub fn authored_cylinder_disagreement() -> Result<AuthoredCylinderDisagreement> {
    perturb_authored_cylinder_edges(ANNULAR_CHANNEL_END, 0.)
}

pub fn perturb_authored_cylinder_edges(
    bytes: &[u8],
    center_y: f64,
) -> Result<AuthoredCylinderDisagreement> {
    perturb_cylinder_intersections(bytes, center_y, 0.0004, 0.00024)
}

/// At the maximum angular displacement the cutter radius .6 grows
/// by approximately .00956 mm, while both endpoints are fixed. This
/// fits the 0.01 mm recovery budget but not a 0.009 mm budget.
pub fn authored_near_budget_cylinder_intersections() -> Result<AuthoredCylinderDisagreement> {
    perturb_cylinder_intersections(ANNULAR_CHANNEL_END, 0., 0.016, 0.)
}

fn perturb_cylinder_intersections(
    bytes: &[u8],
    center_y: f64,
    radial_amplitude: f64,
    axial_amplitude: f64,
) -> Result<AuthoredCylinderDisagreement> {
    use crate::step_entities::{cartesian_point, entity_ref, named_entity_parameters, push_point};
    use step_p21::graph::{build_index, entity_id, entity_ref_value, simple_record_mut};
    let exact = std::str::from_utf8(bytes)?;
    ensure!(
        exact.contains("LENGTH_MEASURE(1.E-07)"),
        "expected OCCT authored precision"
    );
    let declared = exact.replace("LENGTH_MEASURE(1.E-07)", "LENGTH_MEASURE(0.00001)");
    let mut exchange = ParsedStepSource::parse(declared.as_bytes())?.exchange;
    let entities = &mut exchange.data[0].entities;
    let solid_id = authored_solid_id(entities)?;
    let index = build_index(entities);
    let edges = authored_spline_edge_curves(entities, &index);
    let [first, second]: [(u64, u64); 2] = edges
        .try_into()
        .map_err(|_| anyhow::anyhow!("expected the two annular intersection splines"))?;
    let mut next = entities
        .iter()
        .map(entity_id)
        .max()
        .context("missing authored entities")?
        + 1;
    for (_, curve) in [first, second] {
        let params = named_entity_parameters(curve, "B_SPLINE_CURVE_WITH_KNOTS", entities, &index)
            .context("authored crossing curve")?;
        let Parameter::List(poles) = &params[2] else {
            anyhow::bail!("missing authored crossing poles");
        };
        let count = poles.len();
        ensure!(count > 2, "expected interior spline poles");
        let mut private = poles.clone();
        let denominator = f64::from(u32::try_from(count - 1)?);
        for (i, pole) in private.iter_mut().enumerate().skip(1).take(count - 2) {
            let id = entity_ref_value(pole).context("crossing pole reference")?;
            let [x, y, z] = cartesian_point(id, entities, &index).context("crossing pole")?;
            // Preserve each polar control ray about the cutter's z axis.
            // Endpoints do not move; both carriers have a
            // deliberately nonzero physical residual in the interior.
            let weight = (std::f64::consts::PI * f64::from(u32::try_from(i)?) / denominator)
                .sin()
                .powi(2);
            let scale = radial_amplitude.mul_add(weight, 1.);
            *pole = entity_ref(push_point(
                entities,
                &mut next,
                [
                    (x - 3.).mul_add(scale, 3.),
                    (y - center_y).mul_add(scale, center_y),
                    axial_amplitude.mul_add(weight, z),
                ],
            ));
        }
        let record = simple_record_mut(&mut entities[index[&curve]]).context("crossing curve")?;
        let Parameter::List(params) = &mut record.parameter else {
            anyhow::bail!("curve params");
        };
        params[2] = Parameter::List(private);
    }
    Ok(AuthoredCylinderDisagreement {
        source: crate::write_exchange(&exchange)?,
        solid_id,
        edges: [first.0, second.0],
    })
}

pub const MULTI_SPLIT_RINGS: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_multi_split_rings.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const MULTI_OPEN_RINGS: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_multi_open_rings.step");

/// The independent meridian has exactly three treatment families:
/// two unequal chamfers at its ends and a circular shoulder fillet.
pub fn authored_ring_families(
    bytes: &[u8],
    pieces: usize,
) -> Result<[Vec<crate::edge_treatments::EdgeTreatmentEvidence>; 3]> {
    use crate::edge_treatments::{EdgeTreatmentKind, EdgeTreatmentVirtualEdge};
    let evidence = crate::detect_edge_treatment_evidence_bytes(bytes)?;
    let close = |a: f64, b: f64| (a - b).abs() < 1e-8;
    let select = |station, radius, kind, setback| -> Result<Vec<_>> {
        let selected = evidence
            .iter()
            .filter(|item| {
                let EdgeTreatmentVirtualEdge::Circle {
                    center_mm,
                    radius_mm,
                    normal,
                } = item.virtual_edge
                else {
                    return false;
                };
                item.kind == kind
                    && close(center_mm[0], 0.)
                    && close(center_mm[1], 0.)
                    && close(center_mm[2], station)
                    && close(radius_mm, radius)
                    && close(normal[2].abs(), 1.)
            })
            .cloned()
            .collect::<Vec<_>>();
        ensure!(
            selected.len() == pieces,
            "authored ring at z={station}: {selected:?}"
        );
        for item in &selected {
            ensure!(item.carrier_pair_unique, "ambiguous authored ring");
            if kind == EdgeTreatmentKind::ConicalChamfer {
                let actual = item
                    .inferred_setbacks_mm
                    .context("physical chamfer setbacks")?;
                ensure!(
                    actual.into_iter().all(|value| close(value, setback)),
                    "incorrect authored setbacks {actual:?}"
                );
            } else {
                ensure!(
                    item.inferred_radius_mm
                        .is_some_and(|value| close(value, setback)),
                    "incorrect authored round radius"
                );
            }
        }
        Ok(selected)
    };
    Ok([
        select(0., 4., EdgeTreatmentKind::ConicalChamfer, 0.25)?,
        select(2., 4., EdgeTreatmentKind::ToroidalFillet, 0.25)?,
        select(5., 3.2, EdgeTreatmentKind::ConicalChamfer, 0.35)?,
    ])
}

pub const RADIAL_SLOT: &[u8] = include_bytes!("../validation/fixtures/synthetic_radial_slot.step");

/// Two deliberately off-carrier cubic arcs on opposite slot planes.
/// The locations are defined by the independent meridian and slot sketch,
/// not by exporter numbering or the precision auditor.
#[derive(Clone, Copy)]
pub struct AuthoredHyperbolaCase {
    pub edge_id: u64,
    pub curve_id: u64,
    pub plane_face_id: u64,
    pub cone_face_id: u64,
    pub plane_coedge: u64,
    pub cone_coedge: u64,
    pub retained_curve_id: u64,
}

pub struct AuthoredRadialDisagreement {
    pub source: String,
    pub solid_id: u64,
    pub cases: [AuthoredHyperbolaCase; 2],
}

fn authored_hyperbola_cases(
    entities: &[step_p21::ast::EntityInstance],
    solid_id: u64,
    index: &std::collections::HashMap<u64, usize>,
) -> Result<[AuthoredHyperbolaCase; 2]> {
    use crate::brep::{self, CurveSupport, SurfaceSupport};
    use monstertruck_io::step::load::StepModelSpace;
    let faces = brep::solid_face_ids(solid_id, entities, index).context("authored radial shell")?;
    let boundary = |face| {
        brep::face_loops(face, entities, index, StepModelSpace::AUTHORED)
            .context("authored radial face loops")
    };
    let surface = |face| -> Result<SurfaceSupport> {
        let id = brep::face_surface(face, entities, index).context("authored radial carrier")?;
        Ok(brep::surface_support(
            id,
            entities,
            index,
            1e-8,
            StepModelSpace::AUTHORED,
        ))
    };
    let locate = |side: f64, bottom: f64, top: f64| -> Result<AuthoredHyperbolaCase> {
        let close = |a: f64, b: f64| (a - b).abs() < 1e-10;
        let mut found = None;
        for &plane_face_id in &faces {
            let SurfaceSupport::Plane(plane) = surface(plane_face_id)? else {
                continue;
            };
            if !close(plane.normal[1].abs(), 1.) || !close(plane.origin_mm[1], side) {
                continue;
            }
            let loops = boundary(plane_face_id)?;
            let edges = loops
                .iter()
                .flat_map(|wire| &wire.edges)
                .collect::<Vec<_>>();
            let selected = edges.iter().filter(|edge| {
                matches!(&edge.support, CurveSupport::BSpline(spline) if spline.degree==3 && spline.control_points_mm.len()==4)
                && close(edge.start_mm[2].min(edge.end_mm[2]),bottom)
                && close(edge.start_mm[2].max(edge.end_mm[2]),top)
                && edge.start_mm[0]>1.5 && edge.end_mm[0]>1.5
            }).collect::<Vec<_>>();
            let [edge] = selected.as_slice() else {
                anyhow::bail!("expected one authored taper arc");
            };
            let retained = edges.iter().find(|other| other.edge_id!=edge.edge_id && matches!(&other.support, CurveSupport::BSpline(spline) if spline.degree==3)).context("retained exact cubic")?;
            for &cone_face_id in &faces {
                if !matches!(surface(cone_face_id)?, SurfaceSupport::Cone(_)) {
                    continue;
                }
                let loops = boundary(cone_face_id)?;
                for incident in loops
                    .iter()
                    .flat_map(|wire| &wire.edges)
                    .filter(|e| e.edge_id == edge.edge_id)
                {
                    ensure!(found.is_none(), "multiple authored cone incidences");
                    found = Some(AuthoredHyperbolaCase {
                        edge_id: edge.edge_id,
                        curve_id: edge.curve_id,
                        plane_face_id,
                        cone_face_id,
                        plane_coedge: edge.oriented_edge_id,
                        cone_coedge: incident.oriented_edge_id,
                        retained_curve_id: retained.curve_id,
                    });
                }
            }
        }
        found.context("authored slot taper edge")
    };
    Ok([locate(0.35, 2., 3.)?, locate(-0.35, 5., 6.)?])
}

/// Move only the two interior poles of an exact degree-elevated conic,
/// cloning them so other edges and the endpoint vertices cannot change.
pub fn perturb_radial_cubic(
    entities: &mut Vec<step_p21::ast::EntityInstance>,
    curve_id: u64,
    displacement: [f64; 3],
) -> Result<()> {
    use crate::step_entities::{cartesian_point, entity_ref, push_point};
    use step_p21::graph::{build_index, entity_id, entity_ref_value};
    let index = build_index(entities);
    let curve_position = index[&curve_id];
    let poles = |entity: &step_p21::ast::EntityInstance| -> Result<Vec<Parameter>> {
        let step_p21::ast::EntityInstance::Complex { subsuper, .. } = entity else {
            anyhow::bail!("expected authored rational cubic");
        };
        let record = subsuper
            .0
            .iter()
            .find(|r| r.name == "B_SPLINE_CURVE")
            .context("authored cubic record")?;
        let Parameter::List(params) = &record.parameter else {
            anyhow::bail!("cubic params");
        };
        let Parameter::List(poles) = &params[1] else {
            anyhow::bail!("cubic poles");
        };
        ensure!(poles.len() == 4, "authored four-pole cubic");
        Ok(poles.clone())
    };
    let mut private = poles(&entities[curve_position])?;
    let mut next = entities
        .iter()
        .map(entity_id)
        .max()
        .context("missing authored entities")?
        + 1;
    for pole in &mut private[1..3] {
        let id = entity_ref_value(pole).context("authored cubic pole reference")?;
        let point = cartesian_point(id, entities, &index).context("authored cubic pole")?;
        *pole = entity_ref(push_point(
            entities,
            &mut next,
            crate::math3::add(point, displacement),
        ));
    }
    let step_p21::ast::EntityInstance::Complex { subsuper, .. } = &mut entities[curve_position]
    else {
        anyhow::bail!("authored rational cubic");
    };
    let record = subsuper
        .0
        .iter_mut()
        .find(|r| r.name == "B_SPLINE_CURVE")
        .context("authored cubic record")?;
    let Parameter::List(params) = &mut record.parameter else {
        anyhow::bail!("cubic params");
    };
    params[1] = Parameter::List(private);
    Ok(())
}

pub fn authored_radial_disagreement() -> Result<AuthoredRadialDisagreement> {
    authored_radial_disagreement_at(1e-5)
}

pub fn authored_radial_disagreement_at(precision_mm: f64) -> Result<AuthoredRadialDisagreement> {
    radial_disagreement_with_displacement(precision_mm, [0.0003, 0.0004])
}

/// A separate authored control for the 300 nm full-document repair budget.
/// Both inner poles move 250 nm total; positive rational weights make their
/// normalized aggregate at most one everywhere, without moving either endpoint.
#[cfg(feature = "cad-kernel-monstertruck")]
pub fn authored_radial_repair_control() -> Result<AuthoredRadialDisagreement> {
    radial_disagreement_with_displacement(1.0e-5, [0.00015, 0.0002])
}

fn radial_disagreement_with_displacement(
    precision_mm: f64,
    displacement: [f64; 2],
) -> Result<AuthoredRadialDisagreement> {
    let exact = std::str::from_utf8(RADIAL_SLOT)?;
    ensure!(
        exact.contains("LENGTH_MEASURE(1.E-07)"),
        "authored STEP precision"
    );
    let declared = exact.replace(
        "LENGTH_MEASURE(1.E-07)",
        &format!("LENGTH_MEASURE({precision_mm})"),
    );
    let mut exchange = ParsedStepSource::parse(declared.as_bytes())?.exchange;
    let entities = &mut exchange.data[0].entities;
    let solid_id = authored_solid_id(entities)?;
    let cases =
        authored_hyperbola_cases(entities, solid_id, &step_p21::graph::build_index(entities))?;
    for (case, side) in cases.into_iter().zip([1., -1.]) {
        perturb_radial_cubic(
            entities,
            case.curve_id,
            [displacement[0], side * displacement[1], 0.],
        )?;
    }
    Ok(AuthoredRadialDisagreement {
        source: crate::write_exchange(&exchange)?,
        solid_id,
        cases,
    })
}

#[cfg(feature = "cad-kernel-monstertruck")]
impl AuthoredHyperbolaCase {
    pub fn request(
        self,
        solid_id: u64,
        entities: &[step_p21::ast::EntityInstance],
    ) -> crate::source_edge_healing::HyperbolaHealingRequest<'_> {
        crate::source_edge_healing::HyperbolaHealingRequest {
            solid_id,
            source: crate::source_edge_locus::StepEdge {
                id: self.edge_id,
                entities,
            },
            source_plane_face_id: self.plane_face_id,
            source_cone_face_id: self.cone_face_id,
            source_coordinate_scale_mm: 1.,
            endpoint_tolerance_mm: 1e-8,
            target_gap_mm: 1e-9,
        }
    }

    pub fn repair(
        self,
        solid_id: u64,
    ) -> crate::full_source_hyperbola_healing::FullSourceHyperbolaRepair {
        crate::full_source_hyperbola_healing::FullSourceHyperbolaRepair {
            data_section: 0,
            solid_id,
            edge_id: self.edge_id,
            plane_face_id: self.plane_face_id,
            cone_face_id: self.cone_face_id,
            endpoint_tolerance_mm: 1e-8,
            target_gap_mm: 1e-9,
            // The original authored disagreement moved both internal controls
            // by (300, ±400) nm. Its convex 500 nm bound is independent of
            // all reconstruction; the separate tighter control overrides it.
            max_source_displacement_mm: 0.0005,
        }
    }
}

/// Plane identity of the authored bent strip and its perpendicular tips.
pub const RULED_BEND: &[u8] = include_bytes!("../validation/fixtures/synthetic_ruled_bend.step");

pub const HOOKED_TUBE: &[u8] = include_bytes!("../validation/fixtures/synthetic_hooked_tube.step");

/// Resolve independently authored cap planes without relying on STEP numbering.
fn authored_plane_stations(bytes: &[u8], planes: &[([f64; 3], f64)]) -> Result<(u64, Vec<u64>)> {
    let source = ParsedStepSource::parse(bytes)?.exchange;
    let entities = &source.data[0].entities;
    let solid_id = authored_solid_id(entities)?;
    let index = step_p21::graph::build_index(entities);
    let reduced = crate::reduced_brep::ReducedSolid::from_step(
        solid_id,
        entities,
        &index,
        monstertruck_io::step::load::StepModelSpace::AUTHORED,
        crate::source_accuracy::source_recovery_tolerance_mm(solid_id, entities, &index),
    )
    .context("authored solid boundary")?;
    let ids = planes
        .iter()
        .map(|&(normal, station)| {
            let faces = reduced
                .faces()
                .filter_map(|face| {
                    let crate::brep::SurfaceSupport::Plane(plane) = &face.surface else {
                        return None;
                    };
                    ((crate::math3::dot(plane.normal, normal).abs() - 1.).abs() < 1e-10
                        && (crate::math3::dot(plane.origin_mm, normal) - station).abs() < 1e-10)
                        .then_some(face.id)
                })
                .collect::<Vec<_>>();
            let &[id] = faces.as_slice() else {
                anyhow::bail!(
                    "expected one authored face with normal {normal:?} at {station}, found {faces:?}"
                );
            };
            Ok(id)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((solid_id, ids))
}

fn authored_plane_faces(bytes: &[u8], planes: &[(usize, f64)]) -> Result<(u64, Vec<u64>)> {
    let planes = planes
        .iter()
        .map(|&(axis, station)| {
            let mut normal = [0.; 3];
            normal[axis] = 1.;
            (normal, station)
        })
        .collect::<Vec<_>>();
    authored_plane_stations(bytes, &planes)
}

pub const PARTITIONED_ROUNDED_CHANNEL: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_partitioned_rounded_channel.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const ROUNDED_CHANNEL: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_rounded_channel.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const FOUR_STATION_LOBE: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_four_station_lobe.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const ROUNDED_CHANNEL_LOBE: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_rounded_channel_lobe.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const COAXIAL_ROUND_CUTTER: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_coaxial_round_cutter.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const PLANAR_ROUND_CUTTER: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_planar_round_cutter.step");

/// Resolve the four authored planes normal to the 6 mm host width:
/// the two outer material caps and the two 1.2 mm void caps.
pub fn authored_rounded_channel_caps(bytes: &[u8]) -> Result<(u64, [u64; 2], [u64; 2])> {
    let (solid, caps) = authored_plane_faces(bytes, &[(0, 0.), (0, 6.), (0, 2.4), (0, 3.6)])?;
    let [host_lower, host_upper, void_lower, void_upper] = caps.as_slice() else {
        anyhow::bail!("expected four authored channel cap planes");
    };
    let mut host = [*host_lower, *host_upper];
    let mut void = [*void_lower, *void_upper];
    host.sort_unstable();
    void.sort_unstable();
    Ok((solid, host, void))
}

pub const TAPERED_LIP_HOST: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_tapered_lip_host.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const TAPERED_LIP: &[u8] = include_bytes!("../validation/fixtures/synthetic_tapered_lip.step");
#[cfg(feature = "cad-kernel-monstertruck")]
pub const LOBE_LIP_HOST: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_lobe_lip_host.step");

pub fn authored_channel_host_caps(bytes: &[u8]) -> Result<(u64, [u64; 2])> {
    let (solid, caps) = authored_plane_faces(bytes, &[(0, 0.), (0, 6.)])?;
    let [lower, upper] = caps.as_slice() else {
        anyhow::bail!("expected two authored host cap planes");
    };
    Ok((solid, [*lower, *upper]))
}

#[cfg(feature = "cad-kernel-monstertruck")]
pub fn authored_lobe_host_caps() -> Result<(u64, [u64; 2])> {
    authored_channel_host_caps(FOUR_STATION_LOBE)
}

#[cfg(feature = "cad-kernel-monstertruck")]
pub const OFFSET_STRAP_TIP: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_offset_strap_tip.step");

#[cfg(feature = "cad-kernel-monstertruck")]
pub fn authored_offset_strap_caps() -> Result<(u64, [[u64; 2]; 4])> {
    let (solid, caps) = authored_plane_stations(
        OFFSET_STRAP_TIP,
        &[
            ([0., 1., 0.], 1.8),
            ([0., 1., 0.], 2.3),
            ([-0.6, 0.8, 0.], -2.47),
            ([-0.6, 0.8, 0.], -1.97),
            ([0., 1., 0.], -0.25),
            ([0., 1., 0.], 0.25),
            ([0., 0., 1.], 0.),
            ([0., 0., 1.], 0.9),
        ],
    )?;
    let [
        out_lower,
        out_upper,
        slope_lower,
        slope_upper,
        in_lower,
        in_upper,
        width_lower,
        width_upper,
    ] = caps.as_slice()
    else {
        anyhow::bail!("expected eight independent S-bend cap planes");
    };
    Ok((
        solid,
        [
            [*out_lower, *out_upper],
            [*slope_lower, *slope_upper],
            [*in_lower, *in_upper],
            [*width_lower, *width_upper],
        ],
    ))
}

pub fn authored_ruled_bend_faces() -> Result<(u64, [u64; 2], Vec<u64>)> {
    let (solid_id, faces) =
        authored_plane_faces(RULED_BEND, &[(2, 0.), (2, 0.6), (0, 4.7), (1, -0.5)])?;
    let [a, b, c, d] = faces.as_slice() else {
        anyhow::bail!("expected two authored core and two terminal caps");
    };
    let mut caps = [*a, *b];
    caps.sort_unstable();
    let mut tips = vec![*c, *d];
    tips.sort_unstable();
    Ok((solid_id, caps, tips))
}

pub fn authored_mixed_chamfer_caps() -> Result<(u64, Vec<u64>)> {
    authored_plane_faces(MIXED_CARRIER_CHAMFERS, &[(2, 0.), (2, 3.)])
}

#[cfg(feature = "cad-kernel-monstertruck")]
pub fn authored_partial_bored_cap_faces() -> Result<(u64, u64, Vec<u64>)> {
    let (solid, faces) = authored_plane_faces(PARTIAL_BORED_CAP, &[(2, 0.), (2, 5.), (2, 5.2)])?;
    let [base, a, b] = faces.as_slice() else {
        anyhow::bail!("expected intact base cap and two terminal shoulders");
    };
    let mut tips = vec![*a, *b];
    tips.sort_unstable();
    Ok((solid, *base, tips))
}

pub fn authored_hooked_tube_faces() -> Result<(u64, [[u64; 2]; 2], u64)> {
    let (solid_id, faces) =
        authored_plane_faces(HOOKED_TUBE, &[(2, 2.5), (2, 0.), (0, 0.6), (0, 1.25)])?;
    let [top, bottom, left, right] = faces.as_slice() else {
        anyhow::bail!("expected two tube and two hook caps");
    };
    let mut caps = [[*top, *bottom], [*left, *right]];
    for pair in &mut caps {
        pair.sort_unstable();
    }
    Ok((solid_id, caps, *top))
}

#[cfg(feature = "cad-kernel-monstertruck")]
fn authored_prism_caps(
    section: &[step_p21::ast::EntityInstance],
    solid_id: u64,
    height: f64,
) -> Result<std::collections::BTreeSet<u64>> {
    let index = step_p21::graph::build_index(section);
    let reduced = crate::reduced_brep::ReducedSolid::from_step(
        solid_id,
        section,
        &index,
        monstertruck_io::step::load::StepModelSpace::AUTHORED,
        crate::source_accuracy::source_recovery_tolerance_mm(solid_id, section, &index),
    )
    .context("synthetic prism lacks a reduced source")?;
    // Identify the authored cap planes geometrically rather than
    // assuming particular STEP serialization entity numbers.
    let expected_caps = reduced
        .faces()
        .filter_map(|face| {
            let crate::brep::SurfaceSupport::Plane(plane) = &face.surface else {
                return None;
            };
            ((plane.normal[2].abs() - 1.).abs() < 1e-10
                && (plane.origin_mm[2].abs() < 1e-10
                    || (plane.origin_mm[2] - height).abs() < 1e-10))
                .then_some(face.id)
        })
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(expected_caps.len(), 2, "authored prism caps");
    Ok(expected_caps)
}

/// Check authored geometry rather than STEP serialization order or a
/// particular recovery algorithm's internal node layout.
#[cfg(feature = "cad-kernel-monstertruck")]
pub fn assert_authored_prism(
    fragment: &crate::cad_recovery::CadFragment,
    entities: &[step_p21::ast::EntityInstance],
    solid_id: u64,
    height: f64,
    side_count: usize,
    arc_count: usize,
) -> Result<()> {
    use crate::cad_ir::{CadNode, Curve2d};
    use crate::cad_recovery::CadFragmentSource;
    let expected_caps = authored_prism_caps(entities, solid_id, height)?;
    let CadFragmentSource::SolidExtrusion {
        solid_id: actual_id,
        cap_face_ids,
        ..
    } = &fragment.source
    else {
        anyhow::bail!("expected an editable extrusion, got {:?}", fragment.source);
    };
    assert_eq!(*actual_id, solid_id);
    assert_eq!(
        cap_face_ids
            .iter()
            .copied()
            .collect::<std::collections::BTreeSet<_>>(),
        expected_caps
    );
    let extrusions = fragment
        .model
        .nodes
        .iter()
        .filter_map(|node| {
            if let CadNode::Extrude { profile, vector_mm } = node {
                Some((profile, vector_mm))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let [(profile, vector_mm)] = extrusions.as_slice() else {
        anyhow::bail!("expected one editable extrusion");
    };
    assert_eq!(profile.loops.len(), 1);
    assert_eq!(profile.loops[0].curves.len(), side_count);
    assert_eq!(
        profile.loops[0]
            .curves
            .iter()
            .filter(|curve| matches!(curve, Curve2d::CircleArc { .. }))
            .count(),
        arc_count
    );
    assert!((crate::math3::norm(**vector_mm) - height).abs() <= 1e-8);
    fragment.model.validate()
}
