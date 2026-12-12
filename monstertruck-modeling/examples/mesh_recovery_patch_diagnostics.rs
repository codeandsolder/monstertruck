//! Label-blind feasibility census of bounded hybrid region replacements.
//! Strict recovery remains unchanged; the global trial can export a complete hybrid shell.
//! Each attempted patch retains all other regions as analytic constraints.

use anyhow::{Context, Result};
use monstertruck_mesh::obj;
use monstertruck_modeling::Shell;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryOptions, BoundaryFacetInput, BoundaryPatchError, HybridConnectorOptions,
    HybridPlanarSimplification, HybridRecovery, HybridRecoveryError, HybridRefinementOptions,
    HybridRefinementSeed, NativeComponentReport, NativeHybridOptions, NativeRecoveryOptions,
    NativeTrimOptions, RecoveredAnalyticMesh, RegionBoundaryIndex, RegionPatchError,
    RegionPatchOptions, SurfaceCarrier, SurfaceRegionBudget, SurfaceRegionPartition,
    recover_analytic_mesh, recover_native_mesh,
};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufReader, BufWriter, Write},
    path::{Path, PathBuf},
    time::Instant,
};

fn connected_groups(
    partition: &SurfaceRegionPartition,
    candidates: BTreeSet<usize>,
) -> Result<Vec<Vec<usize>>> {
    let mut touches_curved = BTreeSet::new();
    for path in &partition.contacts.paths {
        let (a, Some(b)) = path.regions else {
            continue;
        };
        for (inside, outside) in [(a, b), (b, a)] {
            if candidates.contains(&inside)
                && !candidates.contains(&outside)
                && !matches!(
                    partition.carriers[outside],
                    Some(SurfaceCarrier::Plane { .. })
                )
            {
                touches_curved.insert(inside);
            }
        }
    }
    Ok(partition
        .connected_region_groups(&candidates.into_iter().collect::<Vec<_>>())?
        .into_iter()
        .filter(|group| group.iter().any(|id| touches_curved.contains(id)))
        .collect())
}

struct CandidateSelection {
    groups: Vec<Vec<usize>>,
    initial_groups: Vec<Vec<usize>>,
    required: BTreeSet<usize>,
    polygons_by_region: BTreeMap<usize, usize>,
}

// A singleton source facet is the minimal interpolation data for a plane.
fn region_polygon_counts(partition: &SurfaceRegionPartition) -> BTreeMap<usize, usize> {
    let mut counts = BTreeMap::new();
    for &region in partition.region_by_polygon.iter() {
        *counts.entry(region).or_default() += 1;
    }
    counts
}

fn singleton_planar_connectors(
    partition: &SurfaceRegionPartition,
    counts: &BTreeMap<usize, usize>,
) -> Vec<usize> {
    counts
        .iter()
        .filter_map(|(&region, &count)| {
            (count == 1
                && matches!(
                    partition.carriers[region],
                    Some(SurfaceCarrier::Plane { .. })
                ))
            .then_some(region)
        })
        .collect()
}

fn candidate_groups(
    recovery: &RecoveredAnalyticMesh,
    index: &RegionBoundaryIndex<'_>,
) -> Result<CandidateSelection> {
    let partition = &recovery.reconciled.partition;
    let failed = recovery
        .native
        .regions
        .iter()
        .filter(|r| {
            r.faces.is_err()
                && matches!(
                    partition.carriers[r.region],
                    Some(SurfaceCarrier::Plane { .. })
                )
        })
        .map(|r| r.region)
        .collect::<BTreeSet<_>>();
    let initial = connected_groups(partition, failed)?;
    let required = initial.iter().flatten().copied().collect::<BTreeSet<_>>();
    let polygons_by_region = region_polygon_counts(partition);
    let connectors = singleton_planar_connectors(partition, &polygons_by_region);
    let selected = index.complete_patch_fans(
        partition,
        &required.iter().copied().collect::<Vec<_>>(),
        &connectors,
    )?;
    let groups = connected_groups(partition, selected.into_iter().collect())?;
    Ok(CandidateSelection {
        groups,
        initial_groups: initial,
        required,
        polygons_by_region,
    })
}

const fn failure_class(error: &RegionPatchError) -> &'static str {
    match error {
        RegionPatchError::InvalidRegion => "region",
        RegionPatchError::Junction(_) => "junction",
        RegionPatchError::Edge(_) => "edge",
        RegionPatchError::Assembly(_) => "assembly",
    }
}

fn failed_facet(error: &BoundaryPatchError) -> Value {
    match error {
        BoundaryPatchError::Facet {
            polygon,
            error,
            source_vertex_ids,
            input,
        } => json!({
            "polygon": polygon, "source_vertex_ids": source_vertex_ids, "reason": error.to_string(),
            "input": input,
        }),
        _ => Value::Null,
    }
}

fn hybrid_failed_facet(error: &HybridRecoveryError) -> Value {
    match error {
        HybridRecoveryError::Patch {
            source_polygon,
            error,
            ..
        } => {
            let mut report = failed_facet(error);
            if let Some(fields) = report.as_object_mut() {
                fields.insert("source_polygon".into(), json!(source_polygon));
            }
            report
        }
        HybridRecoveryError::ConnectorSearch { last, .. }
        | HybridRecoveryError::SupportSearch { last, .. } => hybrid_failed_facet(last),
        HybridRecoveryError::OwnershipAlternatives {
            alternative,
            primary,
        } => json!({
            "alternative":hybrid_failed_facet(alternative),"primary":hybrid_failed_facet(primary)
        }),
        _ => Value::Null,
    }
}

#[derive(Default)]
struct Census {
    groups: Vec<Value>,
    failures: BTreeMap<&'static str, usize>,
    selected: BTreeSet<usize>,
    attempted_polygons: usize,
    connector_polygons: usize,
    accepted_polygons: usize,
    accepted_required_polygons: usize,
    accepted_groups: usize,
}

struct PatchAttempt<'a> {
    index: &'a RegionBoundaryIndex<'a>,
    partition: &'a SurfaceRegionPartition,
    selection: &'a CandidateSelection,
    options: RegionPatchOptions,
}
impl PatchAttempt<'_> {
    fn attempt(&self, group: &[usize], census: &mut Census) -> bool {
        let polygons = group
            .iter()
            .map(|id| self.selection.polygons_by_region[id])
            .sum::<usize>();
        let required = group
            .iter()
            .filter(|id| self.selection.required.contains(id))
            .map(|id| self.selection.polygons_by_region[id])
            .sum::<usize>();
        census.attempted_polygons += polygons;
        census.connector_polygons += polygons - required;
        let result = match self
            .index
            .approximate_region_patch(self.partition, group, self.options)
        {
            Ok(patch) => {
                census.accepted_groups += 1;
                census.accepted_polygons += patch.source_polygons.len();
                census.accepted_required_polygons += required;
                census.selected.extend(group.iter().copied());
                json!({"regions":group,"source_polygons":polygons,"required_polygons":required,
                    "native_faces":patch.approximation.shell.len(),"coalesced_cells":patch.approximation.coalesced_cells,"boundary_edges":patch.boundary_edges.len(),
                    "vertex_displacement":patch.approximation.vertex_displacement,
                    "deviation_bound":patch.approximation.deviation_upper_bound,
                    "seam_deviation_bound":patch.approximation.seam_deviation_upper_bound})
            }
            Err(error) => {
                *census.failures.entry(failure_class(&error)).or_default() += 1;
                let facet = match &error {
                    RegionPatchError::Assembly(error) => failed_facet(error),
                    _ => Value::Null,
                };
                json!({"regions":group,"source_polygons":polygons,"required_polygons":required,"error":error.to_string(),"failed_facet":facet})
            }
        };
        let accepted = result.get("error").is_none();
        census.groups.push(result);
        accepted
    }
}
impl Census {
    fn report(&self) -> Value {
        json!({"attempted_groups":self.groups.len(),"attempted_polygons":self.attempted_polygons,
            "connector_polygons":self.connector_polygons,"accepted_groups":self.accepted_groups,
            "accepted_polygons":self.accepted_polygons,"accepted_required_polygons":self.accepted_required_polygons,
            "failures":self.failures,"groups":self.groups})
    }
}

fn retained_trim_diagnostic(
    recovery: &RecoveredAnalyticMesh,
    error: &HybridRecoveryError,
) -> Value {
    if let HybridRecoveryError::ConnectorSearch { last, .. }
    | HybridRecoveryError::SupportSearch { last, .. } = error
    {
        return retained_trim_diagnostic(recovery, last);
    }
    if let HybridRecoveryError::OwnershipAlternatives {
        alternative,
        primary,
    } = error
    {
        return json!({"alternative":retained_trim_diagnostic(recovery, alternative),"primary":retained_trim_diagnostic(recovery, primary)});
    }
    if let HybridRecoveryError::RevolutionCrossings(witnesses) = error {
        return json!({"crossings": witnesses.iter().map(|witness| json!({"trims":witness.trims,"source_edges":witness.source_edges.iter().map(|edges| edges.iter().map(|edge|json!({"vertices":edge.vertices,"polygons":[Some(edge.interior_polygon),edge.exterior_polygon]})).collect::<Vec<_>>()).collect::<Vec<_>>() })).collect::<Vec<_>>()});
    }
    if let HybridRecoveryError::RetainedRegion {
        region,
        supports,
        error,
        requires_chart_cut,
        source_paths,
        vertices,
    } = error
    {
        return json!({"region":region,"supports":supports,"face_error":error.map(|e|e.to_string()),
            "requires_chart_cut":requires_chart_cut,"paths":source_paths.iter().map(|path|path.iter().map(|edge|json!({
                "vertices":edge.vertices,"polygons":[Some(edge.interior_polygon),edge.exterior_polygon]
            })).collect::<Vec<_>>()).collect::<Vec<_>>(),"pinched_vertices":vertices});
    }
    let HybridRecoveryError::RetainedTrim {
        trim: id,
        source_edges,
        ..
    } = error
    else {
        return Value::Null;
    };
    let endpoints = source_edges
        .iter()
        .flat_map(|edge| edge.vertices)
        .collect::<BTreeSet<_>>();
    let partition = &recovery.reconciled.partition;
    let parents = source_edges
        .iter()
        .flat_map(|edge| std::iter::once(edge.interior_polygon).chain(edge.exterior_polygon))
        .map(|polygon| partition.region_by_polygon[polygon])
        .collect::<BTreeSet<_>>();
    json!({"id":id,"original_parent_regions":parents,
      "carriers":parents.iter().map(|&r|format!("{:?}",partition.carriers[r])).collect::<Vec<_>>(),
      "edges":source_edges.iter().map(|e|json!({"vertices":e.vertices,"polygons":[Some(e.interior_polygon),e.exterior_polygon]})).collect::<Vec<_>>(),
      "vertices":endpoints.into_iter().map(|id|json!({"id":id,"source":recovery.evidence.source.positions[id],"reconciled":recovery.reconciled.positions[id],"native":recovery.native.vertices[id].as_ref().map(monstertruck_modeling::Vertex::point)})).collect::<Vec<_>>()})
}

fn simplification_report(report: Option<&HybridPlanarSimplification>, enabled: bool) -> Value {
    if !enabled {
        return Value::Null;
    }
    report.map_or_else(
        || json!({"status":"rejected"}),
        |report| json!({"status":"ok","faces_before":report.faces_before,"faces_after":report.faces_after,
            "merged_groups":report.merged_groups,"rejected_groups":report.rejected_groups,
            "rejected_patches":report.rejected_patches,"added_deviation_bound":report.added_deviation_upper_bound}),
    )
}

fn simplify_report(result: &mut HybridRecovery, enabled: bool) -> Value {
    let report = enabled.then(|| result.simplify_planar_fans()).flatten();
    simplification_report(report.as_ref(), enabled)
}

fn global_trial(
    recovery: &RecoveredAnalyticMesh,
    options: RegionPatchOptions,
    selected: &BTreeSet<usize>,
    shell_output: Option<&Path>,
    crossing_limit: Option<usize>,
    simplify: bool,
) -> Result<Value> {
    if selected.is_empty() {
        return Ok(json!({"status":"no_candidates"}));
    }
    let start = Instant::now();
    let analytic = AnalyticRecoveryOptions::default();
    let strict = NativeTrimOptions {
        max_vertex_displacement: analytic.trim_options(&recovery.evidence).absolute_tolerance,
        intersection_tolerance: monstertruck_modeling::KERNEL_EPSILON * 0.1,
        angular_resolution: analytic.axis_relative_resolution,
    };
    let required = selected.iter().copied().collect::<Vec<_>>();
    let attempt = crossing_limit.map_or_else(
        || {
            recovery
                .construct_hybrid(&required, options, strict)
                .map(|result| (result, required.len(), 0, 1, Vec::new()))
        },
        |limit| {
            let partition = &recovery.reconciled.partition;
            let allowed = singleton_planar_connectors(partition, &region_polygon_counts(partition));
            recovery
                .construct_hybrid_with_connectors(
                    &required,
                    &allowed,
                    HybridConnectorOptions {
                        patch: options,
                        strict,
                        max_added_polygons: limit,
                        max_trials: limit.saturating_mul(4).max(1),
                    },
                )
                .map(|result| {
                    (
                        result.recovery,
                        result.selected_regions.len(),
                        result.added_polygons,
                        result.trials,
                        result
                            .releases
                            .iter()
                            .map(|r| json!({"region":r.region,"triggering_trim":r.triggering_trim}))
                            .collect::<Vec<_>>(),
                    )
                })
        },
    );
    Ok(match attempt {
        Ok((mut result, selected_count, added_polygons, trials, releases)) => {
            let planar_simplification = simplify_report(&mut result, simplify);
            let before = recovery
                .native
                .regions
                .iter()
                .filter(|r| r.faces.is_err())
                .count();
            let after = result
                .native
                .regions
                .iter()
                .filter(|r| r.faces.is_err())
                .count();
            let old_trims = recovery.native.trims.iter().filter(|r| r.is_err()).count();
            let new_trims = result.native.trims.iter().filter(|r| r.is_err()).count();
            let shell = result.complete_shell();
            let shell_exported = if let (Some(path), Some(shell)) = (shell_output, &shell) {
                let mut writer = BufWriter::new(
                    File::create_new(path)
                        .with_context(|| format!("creating {}", path.display()))?,
                );
                serde_json::to_writer(&mut writer, &shell.compress())?;
                writer.flush()?;
                true
            } else {
                false
            };
            json!({"status":"ok","selected_regions":selected_count,"connector_added_polygons":added_polygons,"connector_trials":trials,"connector_releases":releases,
                "planar_simplification":planar_simplification,"patches":result.patches.len(),"coalesced_cells":result.patches.iter().map(|p|p.coalesced_cells).sum::<usize>(),"lifted_trims":result.lifted_trims.len(),
                "before_failed_regions":before,"failed_regions":after,
                "before_failed_trims":old_trims,"failed_trims":new_trims,
                "chart_cuts":result.native.regions.iter().filter(|r|r.requires_chart_cut).count(),
                "approximate_polygons":result.patches.iter().map(|p|p.polygons.len()).sum::<usize>(),
                "max_deviation":result.patches.iter().map(|p|p.deviation_upper_bound).fold(0.0_f64,f64::max),
                "max_seam_deviation":result.patches.iter().map(|p|p.seam_deviation_upper_bound).fold(0.0_f64,f64::max),
                "shell_condition":shell.as_ref().map(|s|format!("{:?}",s.shell_condition())),
                "native_faces":shell.as_ref().map(|s|s.len()),"shell_exported":shell_exported,
                "seconds":start.elapsed().as_secs_f64()})
        }
        Err(error) => json!({"status":"rejected","selected_regions":selected.len(),
            "error":error.to_string(),"retained_trim":retained_trim_diagnostic(recovery,&error),"failed_facet":hybrid_failed_facet(&error),"seconds":start.elapsed().as_secs_f64()}),
    })
}

fn census(
    recovery: &RecoveredAnalyticMesh,
    budget: SurfaceRegionBudget,
    shell_output: Option<&Path>,
    crossing_limit: Option<usize>,
    simplify: bool,
) -> Result<Value> {
    let index = RegionBoundaryIndex::new(&recovery.evidence)?;
    let partition = &recovery.reconciled.partition;
    let options = RegionPatchOptions {
        budget,
        intersection_tolerance: monstertruck_modeling::KERNEL_EPSILON * 0.1,
        angular_resolution: 1.0e-8,
    };
    let start = Instant::now();
    let selection = candidate_groups(recovery, &index)?;
    let attempt = PatchAttempt {
        index: &index,
        partition,
        selection: &selection,
        options,
    };
    let mut expanded = Census::default();
    let mut fallback = Census::default();
    let original_by_region = selection
        .initial_groups
        .iter()
        .enumerate()
        .flat_map(|(id, group)| group.iter().map(move |&r| (r, id)))
        .collect::<BTreeMap<_, _>>();
    for group in &selection.groups {
        if attempt.attempt(group, &mut expanded) {
            continue;
        }
        let original = group
            .iter()
            .filter_map(|r| original_by_region.get(r))
            .copied()
            .collect::<BTreeSet<_>>();
        for id in original {
            let subset = &selection.initial_groups[id];
            if subset != group {
                attempt.attempt(subset, &mut fallback);
            }
        }
    }
    let seconds = start.elapsed().as_secs_f64();
    let selected = expanded
        .selected
        .union(&fallback.selected)
        .copied()
        .collect::<BTreeSet<_>>();
    let mut report = expanded.report();
    let fields = report.as_object_mut().context("census object")?;
    fields.extend([
        ("vertex_budget".to_string(), json!(budget.vertex)),
        ("chord_budget".to_string(), json!(budget.chord)),
        ("seconds".to_string(), json!(seconds)),
        ("fallback".to_string(), fallback.report()),
        (
            "combined_accepted_polygons".to_string(),
            json!(expanded.accepted_polygons + fallback.accepted_polygons),
        ),
        (
            "combined_accepted_required_polygons".to_string(),
            json!(expanded.accepted_required_polygons + fallback.accepted_required_polygons),
        ),
        (
            "global_hybrid".to_string(),
            global_trial(
                recovery,
                options,
                &selected,
                shell_output,
                crossing_limit,
                simplify,
            )?,
        ),
    ]);
    Ok(report)
}

fn refinement_options(
    recovery: &RecoveredAnalyticMesh,
    budget: SurfaceRegionBudget,
    limit: usize,
) -> HybridRefinementOptions {
    let analytic = AnalyticRecoveryOptions::default();
    let trim = analytic.trim_options(&recovery.evidence);
    HybridRefinementOptions {
        patch: RegionPatchOptions {
            budget,
            intersection_tolerance: monstertruck_modeling::KERNEL_EPSILON * 0.1,
            angular_resolution: analytic.axis_relative_resolution,
        },
        strict: NativeTrimOptions {
            max_vertex_displacement: trim.absolute_tolerance,
            intersection_tolerance: monstertruck_modeling::KERNEL_EPSILON * 0.1,
            angular_resolution: analytic.axis_relative_resolution,
        },
        trim,
        max_added_polygons: limit,
    }
}

fn pending_chart_diagnostics(
    refined: &monstertruck_modeling::mesh_recovery::RefinedHybridRecovery,
) -> Vec<Value> {
    refined.recovery.native.regions.iter().filter(|r| r.requires_chart_cut).map(|r| {
        let boundary = refined.trims.regions.iter().find(|b| b.region == r.region);
        let loops = boundary.and_then(|b| b.boundary.as_ref().ok()).map(|b| {
            b.loops.iter().map(|cycle| {
                cycle.iter().map(|reference| {
                    let trim = &refined.trims.trims[reference.trim];
                    let native = refined.recovery.native.trims[reference.trim].as_ref().ok().map(|edges| {
                        edges.iter().map(|edge| json!({"front":edge.front().point(),"back":edge.back().point(),"curve":format!("{:?}",edge.curve())})).collect::<Vec<_>>()
                    });
                    json!({"trim":reference.trim,"reversed":reference.reversed,
                        "source_edges":trim.source_edges.iter().map(|e|e.vertices).collect::<Vec<_>>(),
                        "regions":trim.regions,"geometry":format!("{:?}",trim.geometry),"native_edges":native})
                }).collect::<Vec<_>>()
            }).collect::<Vec<_>>()
        });
        json!({"region":r.region,"parent":refined.parent_by_region[r.region],
            "carrier":format!("{:?}",refined.partition.carriers[r.region]),
            "supports":refined.partition.region_by_support.iter().enumerate().filter_map(|(id,&region)|(region==r.region).then_some(id)).collect::<Vec<_>>(),
            "loops":loops})
    }).collect()
}

fn export_shell(shell: Option<&Shell>, output: Option<&Path>) -> Result<bool> {
    let (Some(shell), Some(path)) = (shell, output) else {
        return Ok(false);
    };
    let mut writer = BufWriter::new(File::create_new(path)?);
    serde_json::to_writer(&mut writer, &shell.compress())?;
    writer.flush()?;
    Ok(true)
}

fn failed_face_diagnostics(
    refined: &monstertruck_modeling::mesh_recovery::RefinedHybridRecovery,
) -> Vec<Value> {
    use monstertruck_modeling::mesh_recovery::NativeFaceObstacle;
    refined.recovery.native.regions.iter().filter(|r|r.faces.is_err()).map(|r| {
        let obstacles=r.face_obstacles.iter().map(|o|match *o {
            NativeFaceObstacle::PinchedVertex(vertex)=>json!({"pinched_vertex":vertex}),
            NativeFaceObstacle::MissingSourceVertex(vertex)=>json!({"missing_source_vertex":vertex}),
            NativeFaceObstacle::SharedEdge{trim,ordinal,endpoints_consistent,on_carrier}=>{
                let contact=&refined.trims.trims[trim];
                let edge=refined.recovery.native.trims[trim].as_ref().ok().and_then(|edges|edges.get(ordinal));
                json!({"trim":trim,"ordinal":ordinal,"endpoints_consistent":endpoints_consistent,"on_carrier":on_carrier,
                    "source_edges":contact.source_edges.iter().map(|edge|json!({"vertices":edge.vertices,"polygons":[Some(edge.interior_polygon),edge.exterior_polygon]})).collect::<Vec<_>>(),
                    "geometry":format!("{:?}",contact.geometry),"native_curve":edge.map(|e|format!("{:?}",e.curve()))})
            }
        }).collect::<Vec<_>>();
        json!({"region":r.region,"parent":refined.parent_by_region[r.region],"carrier":format!("{:?}",refined.partition.carriers[r.region]),
            "supports":refined.partition.region_by_support.iter().enumerate().filter_map(|(id,&owner)|(owner==r.region).then_some(id)).collect::<Vec<_>>(),
            "error":r.faces.as_ref().err().map(ToString::to_string),"obstacles":obstacles})
    }).collect()
}

fn refined_report(
    refined: &monstertruck_modeling::mesh_recovery::RefinedHybridRecovery,
    shell: Option<&Shell>,
    planar_simplification: &Value,
) -> Value {
    let pending_charts = pending_chart_diagnostics(refined);
    let result = &refined.recovery;
    json!({"status":"ok","recovery_kind":"hybrid","max_native_vertex_displacement":result.native.max_vertex_displacement,"selected_regions":refined.selected_regions,
        "added_polygons":refined.added_polygons,"conflicts":refined.conflicts.iter().map(|c|json!({
            "support":c.support,"parent_region":c.parent_region,"locus":match c.locus { monstertruck_modeling::mesh_recovery::PatchSupportLocus::Chord(edge)=>json!({"edge":edge}),monstertruck_modeling::mesh_recovery::PatchSupportLocus::Vertex(vertex)=>json!({"vertex":vertex}) },"distance_lower_witness":c.distance_lower_witness
        })).collect::<Vec<_>>(),
        "planar_simplification":planar_simplification,"patches":result.patches.len(),"coalesced_cells":result.patches.iter().map(|p|p.coalesced_cells).sum::<usize>(),"lifted_trims":result.lifted_trims.len(),
        "failed_regions":failed_face_diagnostics(refined),
        "failed_trims":result.native.trims.iter().filter(|r|r.is_err()).count(),
        "chart_cuts":pending_charts.len(),"pending_charts":pending_charts,
        "approximate_polygons":result.patches.iter().map(|p|p.polygons.len()).sum::<usize>(),
        "max_deviation":result.patches.iter().map(|p|p.deviation_upper_bound).fold(0.0_f64,f64::max),
        "max_seam_deviation":result.patches.iter().map(|p|p.seam_deviation_upper_bound).fold(0.0_f64,f64::max),
        "shell_condition":shell.map(|s|format!("{:?}",s.shell_condition())),
        "native_faces":shell.map(|s|s.len()),"shell_exported":false})
}

fn refined_result(
    mut refined: monstertruck_modeling::mesh_recovery::RefinedHybridRecovery,
    simplify: bool,
) -> (Value, Option<Shell>) {
    let simplification = simplify_report(&mut refined.recovery, simplify);
    let shell = refined.recovery.complete_shell();
    (
        refined_report(&refined, shell.as_ref(), &simplification),
        shell,
    )
}

fn refined_result_report(
    refined: monstertruck_modeling::mesh_recovery::RefinedHybridRecovery,
    shell_output: Option<&Path>,
    simplify: bool,
) -> Result<Value> {
    let (mut report, shell) = refined_result(refined, simplify);
    report["shell_exported"] = json!(export_shell(shell.as_ref(), shell_output)?);
    Ok(report)
}

fn refined_trial(
    recovery: &RecoveredAnalyticMesh,
    budget: SurfaceRegionBudget,
    limit: usize,
    shell_output: Option<&Path>,
    simplify: bool,
) -> Result<Value> {
    let index = RegionBoundaryIndex::new(&recovery.evidence)?;
    let selection = candidate_groups(recovery, &index)?;
    let required = selection
        .groups
        .iter()
        .flatten()
        .copied()
        .collect::<BTreeSet<_>>();
    let partition = &recovery.reconciled.partition;
    // This opt-in diagnostic permits only support-local releases from
    // originally fitted curved regions, not removal of established planes.
    let permitted = partition
        .region_by_support
        .iter()
        .enumerate()
        .filter_map(|(support, &region)| {
            (!matches!(
                partition.carriers[region],
                Some(SurfaceCarrier::Plane { .. })
            ))
            .then_some(support)
        })
        .collect::<Vec<_>>();
    let options = refinement_options(recovery, budget, limit);
    let start = Instant::now();
    let result = match recovery.construct_refined_hybrid(
        HybridRefinementSeed::Regions(&required.iter().copied().collect::<Vec<_>>()),
        &permitted,
        options,
    ) {
        Ok(refined) => {
            let mut report = refined_result_report(refined, shell_output, simplify)?;
            report["required_regions"] = json!(required.len());
            report["seconds"] = json!(start.elapsed().as_secs_f64());
            report
        }
        Err(error) => {
            json!({"status":"rejected","error":error.to_string(),"failed_facet":hybrid_failed_facet(&error),"seconds":start.elapsed().as_secs_f64()})
        }
    };
    Ok(result)
}

#[derive(Clone, Copy)]
struct SearchBudget {
    states: usize,
    trials: usize,
}

impl Default for SearchBudget {
    fn default() -> Self {
        Self {
            states: 4096,
            trials: 4,
        }
    }
}

fn search_failure_report(error: &HybridRecoveryError) -> Value {
    match error {
        HybridRecoveryError::SupportSearch {
            states,
            queued_states,
            trials,
            seed_supports,
            last,
        } => json!({
            "states":states,"queued_states":queued_states,"trials":trials,
            "seed_supports":seed_supports,"last_error":last.to_string(),
        }),
        HybridRecoveryError::OwnershipAlternatives {
            alternative,
            primary,
        } => json!({
            "alternative":search_failure_report(alternative),"primary":search_failure_report(primary),
        }),
        HybridRecoveryError::SupportLimit { required, limit } => json!({
            "required_polygons":required,"limit_polygons":limit,
        }),
        _ => Value::Null,
    }
}

fn component_report(part: &NativeComponentReport<'_>, simplify: bool) -> Value {
    let Ok(recovery) = part.analytic else {
        return json!({"status":"rejected","error":part.analytic.err().map(ToString::to_string)});
    };
    let mut report = match part.hybrid {
        Some(Ok(search)) => {
            let mut report = refined_report(
                &search.refined,
                part.shell,
                &simplification_report(part.simplification, simplify),
            );
            report["seed_supports"] = json!(search.seed_supports);
            report["released_polygons"] = json!(search.released_polygons);
            report["states"] = json!(search.states);
            report["trials"] = json!(search.trials);
            report["ownership_alternative"] = json!(search.ownership_alternative);
            report
        }
        Some(Err(error)) => json!({"status":"rejected","error":error.to_string(),
            "failed_facet":hybrid_failed_facet(error),"retained_trim":retained_trim_diagnostic(recovery,error),
            "search_failure":search_failure_report(error)}),
        None => json!({"status":"ok","recovery_kind":"analytic",
            "native_faces":part.shell.map(|s|s.len()),"shell_condition":part.shell.map(|s|format!("{:?}",s.shell_condition())),
            "shell_exported":false,"failed_regions":recovery.native.regions.iter().filter(|r|r.faces.is_err()).map(|r|json!({"region":r.region,"error":r.faces.as_ref().err().map(ToString::to_string)})).collect::<Vec<_>>(),
            "failed_trims":recovery.native.trims.iter().filter(|r|r.is_err()).count(),
            "chart_cuts":recovery.native.regions.iter().filter(|r|r.requires_chart_cut).count(),"released_polygons":0,
            "max_native_vertex_displacement":recovery.native.max_vertex_displacement,
            "max_deviation":null,"max_seam_deviation":null,"states":0,"trials":0}),
    };
    if part.shell.is_none() {
        report["status"] = json!("rejected");
        if report["error"].is_null() {
            report["error"] = json!("component did not produce a closed, nonsingular native shell");
        }
        report["baseline_failures"] = json!({
            "regions":recovery.native.regions.iter().filter_map(|r| r.faces.as_ref().err().map(|e|json!({"region":r.region,"error":e.to_string()}))).collect::<Vec<_>>(),
            "chart_cuts":recovery.native.regions.iter().filter(|r|r.requires_chart_cut).map(|r|r.region).collect::<Vec<_>>(),
            "trims":recovery.trims.trims.iter().zip(&recovery.native.trims).enumerate().filter_map(|(id,(trim,native))|native.as_ref().err().map(|e|json!({"trim":id,"error":e.to_string(),"source_edges":trim.source_edges.iter().map(|edge|json!({"vertices":edge.vertices,"polygons":[Some(edge.interior_polygon),edge.exterior_polygon]})).collect::<Vec<_>>()}))).collect::<Vec<_>>(),
        });
        report["support_source_polygons"] = json!(
            recovery
                .evidence
                .planar_supports
                .iter()
                .map(|support| support
                    .source_face_indices
                    .iter()
                    .filter_map(|&id| recovery
                        .evidence
                        .source
                        .provenance
                        .original_polygon_ids
                        .get(id)
                        .copied())
                    .collect::<Vec<_>>())
                .collect::<Vec<_>>()
        );
    }
    report
}

#[derive(Default)]
struct ComponentTotals {
    recovery_seconds: f64,
    hybrid_seconds: f64,
    carrier_trials: usize,
    carrier_acceptances: usize,
    states: usize,
    trials: usize,
    hybrid: bool,
    max_deviation: Option<f64>,
    max_seam_deviation: Option<f64>,
    max_displacement: f64,
}

impl ComponentTotals {
    fn accumulate(&mut self, part: &NativeComponentReport<'_>, report: &Value) {
        self.recovery_seconds += part.analytic_duration.as_secs_f64();
        self.hybrid_seconds += part.hybrid_duration.as_secs_f64();
        if let Ok(recovery) = part.analytic {
            self.carrier_trials += recovery.discovery.carrier_alternative_trials;
            self.carrier_acceptances += recovery.discovery.carrier_alternative_acceptances;
        }
        if let Some(Ok(search)) = part.hybrid {
            self.states += search.states;
            self.trials += search.trials;
            self.hybrid = true;
        }
        for (maximum, key) in [
            (&mut self.max_deviation, "max_deviation"),
            (&mut self.max_seam_deviation, "max_seam_deviation"),
        ] {
            if let Some(value) = report[key].as_f64() {
                *maximum = Some(maximum.map_or(value, |m| m.max(value)));
            }
        }
        self.max_displacement = self.max_displacement.max(
            report["max_native_vertex_displacement"]
                .as_f64()
                .unwrap_or_default(),
        );
    }
}

#[derive(Clone, Copy)]
struct ComponentPolicy<'a> {
    analytic: &'a AnalyticRecoveryOptions,
    budget: SurfaceRegionBudget,
    limit: usize,
    search: SearchBudget,
    simplify: bool,
}

fn component_unresolved_trial(
    mesh: &monstertruck_mesh::PolygonMesh,
    policy: ComponentPolicy<'_>,
    shell_output: Option<&Path>,
) -> Result<(Value, ComponentTotals)> {
    let options = NativeRecoveryOptions {
        analytic: policy.analytic.clone(),
        hybrid: Some(NativeHybridOptions {
            budget: policy.budget,
            max_released_polygons: policy.limit,
            max_states_per_component: policy.search.states,
            max_trials_per_component: policy.search.trials,
            simplify_planar_fans: policy.simplify,
        }),
    };
    let mut totals = ComponentTotals::default();
    let mut reports = Vec::new();
    let result = recover_native_mesh(mesh, &options, |part| {
        let mut report = component_report(&part, policy.simplify);
        totals.accumulate(&part, &report);
        report["independently_closed_source"] = json!(part.independently_closed_source);
        report["source_polygons"] = json!(part.original_polygons.len());
        report["original_polygon_ids"] = json!(part.original_polygons);
        report["recovery_seconds"] = json!(part.analytic_duration.as_secs_f64());
        report["seconds"] = json!(part.hybrid_duration.as_secs_f64());
        reports.push(report);
    })?;
    let count = result.component_count;
    let exported = export_shell(result.shell.as_ref(), shell_output)?;
    if count == 1 {
        let mut report = reports.pop().context("missing component report")?;
        report["shell_exported"] = json!(exported);
        if result.shell.is_none() {
            report["status"] = json!("rejected");
            report["shell_condition"] = Value::Null;
            if report["error"].is_null() {
                report["error"] = json!("assembled native shell is not closed and nonsingular");
            }
        }
        report["component_count"] = json!(count);
        report["reversed_source_polygons"] = json!(result.reversed_source_polygons);
        report["unresolved_source_winding"] = json!(result.unresolved_source_winding);
        return Ok((report, totals));
    }
    let report = json!({
        "status": if result.shell.is_some() {"ok"} else {"rejected"},
        "recovery_kind": if totals.hybrid {"hybrid"} else {"analytic"},
        "native_faces": result.shell.as_ref().map(|s|s.len()),
        "shell_condition": result.shell.as_ref().map(|_|"Closed"),
        "shell_exported": exported,
        "component_count": count,
        "reversed_source_polygons": result.reversed_source_polygons,
        "unresolved_source_winding": result.unresolved_source_winding,
        "component_reports": reports,
        "released_polygons": result.released_polygons,
        "max_native_vertex_displacement": totals.max_displacement,
        "max_deviation": totals.max_deviation,
        "max_seam_deviation": totals.max_seam_deviation,
        "states": totals.states,
        "trials": totals.trials,
        "seconds": totals.hybrid_seconds,
        "search_budget_scope": "per_component",
    });
    Ok((report, totals))
}

fn replay_support_trial(
    recovery: &RecoveredAnalyticMesh,
    budget: SurfaceRegionBudget,
    limit: usize,
    seeds: &[usize],
    shell_output: Option<&Path>,
    simplify: bool,
) -> Result<Value> {
    let seeds = seeds
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    anyhow::ensure!(!seeds.is_empty(), "expected nonempty seed set");
    let seed_cost = seeds.iter().try_fold(0_usize, |total, &id| {
        let support = recovery
            .evidence
            .planar_supports
            .get(id)
            .context("invalid support ID")?;
        total
            .checked_add(support.source_face_indices.len())
            .context("seed cost overflow")
    })?;
    anyhow::ensure!(
        seed_cost <= limit,
        "seed cost exceeds authorized polygon limit"
    );
    let permitted = (0..recovery.evidence.planar_supports.len()).collect::<Vec<_>>();
    let options = refinement_options(recovery, budget, limit - seed_cost);
    let start = Instant::now();
    let mut report = match recovery.construct_refined_hybrid(
        HybridRefinementSeed::Supports(&seeds),
        &permitted,
        options,
    ) {
        Ok(refined) => {
            let released = seed_cost + refined.added_polygons;
            let mut report = refined_result_report(refined, shell_output, simplify)?;
            report["released_polygons"] = json!(released);
            report
        }
        Err(error) => {
            json!({"status":"rejected","error":error.to_string(),"failed_facet":hybrid_failed_facet(&error),"retained_trim":retained_trim_diagnostic(recovery, &error)})
        }
    };
    report["seed_supports"] = json!(seeds);
    report["seconds"] = json!(start.elapsed().as_secs_f64());
    Ok(report)
}

fn replay_facet(path: &Path) -> Result<()> {
    let input: BoundaryFacetInput = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    let start = Instant::now();
    let report = match input.approximate() {
        Ok(result) => json!({"status":"ok", "native_faces":result.faces.len(),
            "max_deviation":result.deviation_upper_bound,"max_seam_deviation":result.seam_deviation_upper_bound}),
        Err(error) => json!({"status":"rejected","error":error.to_string()}),
    };
    println!(
        "{}",
        json!({"source":path,"seconds":start.elapsed().as_secs_f64(),"facet":report})
    );
    Ok(())
}

type TrialMode = (std::ffi::OsString, usize, Vec<usize>);

fn read_trial_mode(
    args: &mut impl Iterator<Item = std::ffi::OsString>,
) -> Result<Option<TrialMode>> {
    args.next()
        .map(|flag| -> Result<_> {
            anyhow::ensure!(
                flag == "--release-conflicts"
                    || flag == "--resolve-crossings"
                    || flag == "--release-unresolved"
                    || flag == "--replay-supports",
                "unknown trial mode"
            );
            let limit = args
                .next()
                .context("expected additional polygon limit")?
                .to_str()
                .context("non-UTF8 limit")?
                .parse::<usize>()
                .context("numeric polygon limit")?;
            let seeds = if flag == "--replay-supports" {
                args.next()
                    .context("expected comma-separated support IDs")?
                    .to_str()
                    .context("non-UTF8 support IDs")?
                    .split(',')
                    .map(str::parse::<usize>)
                    .collect::<std::result::Result<Vec<_>, _>>()?
            } else {
                Vec::new()
            };
            Ok((flag, limit, seeds))
        })
        .transpose()
}

fn read_search_budget(arguments: &mut Vec<std::ffi::OsString>) -> Result<SearchBudget> {
    let mut search_budget = SearchBudget::default();
    if let Some(position) = arguments.iter().position(|arg| arg == "--search-budget") {
        let raw = arguments
            .get(position + 1)
            .context("expected STATES,TRIALS")?;
        let (states, trials) = raw
            .to_str()
            .context("non-UTF8 search budget")?
            .split_once(',')
            .context("expected STATES,TRIALS")?;
        search_budget = SearchBudget {
            states: states.parse()?,
            trials: trials.parse()?,
        };
        anyhow::ensure!(
            search_budget.states > 0 && search_budget.trials > 0,
            "search work budgets must be positive"
        );
        arguments.drain(position..=position + 1);
    }
    Ok(search_budget)
}

fn run_component_mode(
    mesh: &monstertruck_mesh::PolygonMesh,
    path: &Path,
    policy: ComponentPolicy<'_>,
    output: Option<&Path>,
    start: Instant,
) -> Result<()> {
    let (report, totals) = component_unresolved_trial(mesh, policy, output)?;
    println!(
        "{}",
        json!({"source":path,"recovery_seconds":totals.recovery_seconds,
        "wall_seconds":start.elapsed().as_secs_f64(),
        "carrier_alternative_trials":totals.carrier_trials,"carrier_alternative_acceptances":totals.carrier_acceptances,
        "vertex_budget":policy.budget.vertex,"chord_budget":policy.budget.chord,"source_max_normal_span":policy.analytic.source_max_normal_span,
        "search_budget":{"states":policy.search.states,"trials":policy.search.trials,"scope":"per_component"},
        "hybrid":report})
    );
    Ok(())
}

fn read_normal_span(arguments: &mut Vec<std::ffi::OsString>) -> Result<Option<f64>> {
    if let Some(position) = arguments
        .iter()
        .position(|arg| arg == "--source-max-normal-span")
    {
        let span = arguments
            .get(position + 1)
            .context("expected normal span in radians")?
            .to_str()
            .context("non-UTF8 normal span")?
            .parse::<f64>()?;
        arguments.drain(position..=position + 1);
        Ok(Some(span))
    } else {
        Ok(None)
    }
}

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let path = PathBuf::from(args.next().context("expected OBJ path or --replay-facet")?);
    if path.as_os_str() == "--replay-facet" {
        let input = PathBuf::from(args.next().context("expected facet input JSON")?);
        anyhow::ensure!(args.next().is_none(), "usage: --replay-facet INPUT_JSON");
        return replay_facet(&input);
    }
    let mut arguments = args.collect::<Vec<_>>();
    let simplify = arguments.iter().any(|arg| arg == "--simplify-planar-fans");
    let carrier_trials = !arguments.iter().any(|arg| arg == "--no-carrier-trials");
    arguments.retain(|arg| arg != "--simplify-planar-fans" && arg != "--no-carrier-trials");
    let search_budget = read_search_budget(&mut arguments)?;
    let source_max_normal_span = read_normal_span(&mut arguments)?;
    let mut args = arguments.into_iter();
    let read_budget = |arg: Option<std::ffi::OsString>| -> Result<f64> {
        arg.context("expected explicit approximation budget")?
            .to_str()
            .context("non-UTF8 budget")?
            .parse()
            .context("numeric budget")
    };
    let vertex = read_budget(args.next())?;
    let chord = read_budget(args.next())?;
    let mut args = args.peekable();
    let shell_output = args
        .peek()
        .is_some_and(|arg| {
            arg != "--release-conflicts"
                && arg != "--resolve-crossings"
                && arg != "--release-unresolved"
                && arg != "--replay-supports"
        })
        .then(|| args.next().map(PathBuf::from))
        .flatten();
    let mode = read_trial_mode(&mut args)?;
    anyhow::ensure!(
        args.next().is_none()
            && vertex.is_finite()
            && vertex >= 0.0
            && chord.is_finite()
            && chord > 0.0,
        "usage: mesh_recovery_patch_diagnostics OBJ VERTEX_BUDGET CHORD_BUDGET [SHELL_JSON] [--release-conflicts|--resolve-crossings|--release-unresolved MAX_POLYGONS] [--simplify-planar-fans] [--no-carrier-trials] [--search-budget STATES,TRIALS] [--source-max-normal-span RADIANS]; replay: --replay-supports MAX_POLYGONS ID,ID,..."
    );
    let start = Instant::now();
    let mesh = obj::read(BufReader::new(File::open(&path)?))?;
    let mut options = AnalyticRecoveryOptions {
        source_chord_budget: Some(chord),
        source_max_normal_span,
        ..AnalyticRecoveryOptions::default()
    };
    if !carrier_trials {
        options.max_carrier_trials = 0;
    }
    let budget = SurfaceRegionBudget { vertex, chord };
    if let Some((flag, limit, _)) = &mode
        && flag == "--release-unresolved"
    {
        return run_component_mode(
            &mesh,
            &path,
            ComponentPolicy {
                analytic: &options,
                budget,
                limit: *limit,
                search: search_budget,
                simplify,
            },
            shell_output.as_deref(),
            start,
        );
    }
    let recovery = recover_analytic_mesh(&mesh, &options)?;
    let recovery_seconds = start.elapsed().as_secs_f64();
    let report = match mode {
        Some((flag, limit, _)) if flag == "--release-conflicts" => {
            refined_trial(&recovery, budget, limit, shell_output.as_deref(), simplify)?
        }
        Some((flag, limit, seeds)) if flag == "--replay-supports" => replay_support_trial(
            &recovery,
            budget,
            limit,
            &seeds,
            shell_output.as_deref(),
            simplify,
        )?,
        Some((_, limit, _)) => census(
            &recovery,
            budget,
            shell_output.as_deref(),
            Some(limit),
            simplify,
        )?,
        None => census(&recovery, budget, shell_output.as_deref(), None, simplify)?,
    };
    println!(
        "{}",
        json!({"source":path,"recovery_seconds":recovery_seconds,"carrier_alternative_trials":recovery.discovery.carrier_alternative_trials,"carrier_alternative_acceptances":recovery.discovery.carrier_alternative_acceptances,"vertex_budget":budget.vertex,"chord_budget":budget.chord,"source_max_normal_span":options.source_max_normal_span,"search_budget":{"states":search_budget.states,"trials":search_budget.trials},"hybrid":report})
    );
    Ok(())
}
