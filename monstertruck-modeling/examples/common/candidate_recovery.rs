//! Shared diagnostic reporting for explicit source topology hypotheses.
use anyhow::Result;
use monstertruck_modeling::mesh_recovery::{
    AnalyticRecoveryError, NativeComponentReport, NativeMeshRecovery, NativeRecoveryOptions,
};
use serde_json::{Value, json};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

#[derive(Default)]
struct RecoveryBounds {
    components: Vec<Value>,
    hybrid: bool,
    deviation: f64,
    displacement: f64,
    seam_deviation: f64,
}

impl RecoveryBounds {
    fn observe(&mut self, part: &NativeComponentReport<'_>) {
        let native = match part.hybrid {
            Some(Ok(search)) => {
                self.hybrid = true;
                for patch in &search.refined.recovery.patches {
                    self.deviation = self.deviation.max(patch.deviation_upper_bound);
                    self.displacement = self.displacement.max(patch.vertex_displacement);
                    self.seam_deviation = self.seam_deviation.max(patch.seam_deviation_upper_bound);
                }
                Some(&search.refined.recovery.native)
            }
            _ => part.analytic.ok().map(|recovery| &recovery.native),
        };
        if let Some(native) = native {
            self.displacement = self.displacement.max(native.max_vertex_displacement);
        }
        self.components.push(json!({
            "candidate_polygon_ids": part.original_polygons,
            "independently_closed_source": part.independently_closed_source,
            "native_faces": part.shell.map(|shell| shell.len()),
            "analytic_error": part.analytic.err().map(ToString::to_string),
            "hybrid_error": part.hybrid.and_then(Result::err).map(ToString::to_string),
            "analytic_seconds": part.analytic_duration.as_secs_f64(),
            "hybrid_seconds": part.hybrid_duration.as_secs_f64(),
        }));
    }
}

pub fn recover_candidate(
    remaining: &NativeRecoveryOptions,
    recover: impl FnOnce(
        &mut dyn FnMut(NativeComponentReport<'_>),
    ) -> Result<NativeMeshRecovery, AnalyticRecoveryError>,
    shell_path: &Path,
    report: &mut Value,
) -> Result<()> {
    report["remaining_chord_budget"] = json!(remaining.analytic.source_chord_budget);
    report["remaining_vertex_budget"] = json!(remaining.hybrid.map(|h| h.budget.vertex));
    let mut bounds = RecoveryBounds::default();
    let start = std::time::Instant::now();
    let native = recover(&mut |part| bounds.observe(&part))?;
    report["native_seconds"] = json!(start.elapsed().as_secs_f64());
    report["native_faces"] = json!(native.shell.as_ref().map(|s| s.len()));
    report["native_components"] = json!(native.component_count);
    report["reversed_source_polygons"] = json!(native.reversed_source_polygons);
    report["unresolved_source_winding"] = json!(native.unresolved_source_winding);
    let condition = native
        .shell
        .as_ref()
        .map(|s| format!("{:?}", s.shell_condition()));
    let exported = if let Some(shell) = native.shell {
        let mut writer = BufWriter::new(File::create_new(shell_path)?);
        serde_json::to_writer(&mut writer, &shell.compress())?;
        writer.flush()?;
        true
    } else {
        false
    };
    report["hybrid"] = json!({
        "recovery_kind": if bounds.hybrid { "hybrid" } else { "analytic" },
        "native_faces": report["native_faces"],
        "shell_condition": condition,
        "shell_exported": exported,
        "component_count": native.component_count,
        "released_polygons": native.released_polygons,
        "max_deviation": bounds.deviation,
        "max_native_vertex_displacement": bounds.displacement,
        "max_seam_deviation": bounds.seam_deviation,
        "component_reports": bounds.components,
    });
    if exported {
        report["native_shell"] = json!(shell_path);
    }
    Ok(())
}
