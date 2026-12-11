//! Shared computation outcomes, empty-panel notices and diagnostic evidence.
//! GPU upload failure is independent of the actual recovery result.

use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use serde_json::Value;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum StageStatus {
    Complete,
    Partial,
    Unrecovered,
    Error,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum RunPhase {
    #[default]
    Idle,
    Running,
    Finished,
    Cancelled,
    Failed,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Outcome {
    Idle,
    Queued,
    Running,
    Complete,
    Partial,
    Unrecovered,
    Error,
    Cancelled,
    #[serde(rename = "not run")]
    NotRun,
}

impl From<StageStatus> for Outcome {
    fn from(status: StageStatus) -> Self {
        match status {
            StageStatus::Complete => Self::Complete,
            StageStatus::Partial => Self::Partial,
            StageStatus::Unrecovered => Self::Unrecovered,
            StageStatus::Error => Self::Error,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RegionDiagnostic {
    pub id: u32,
    pub label: String,
    pub sources: Vec<String>,
    pub message: String,
    pub input_polygons: Option<usize>,
}

/// Measured carrier evidence, not admitted native geometry.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ScrewCandidateReport {
    pub sources: Vec<String>,
    pub input_polygons: usize,
    pub parameters: Value,
}

/// Compact metadata retained by the UI. Native recovery projects this directly
/// from the authoritative stage, without transferring geometry or graph nodes.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct StageDiagnostics {
    pub status: StageStatus,
    pub triangles: usize,
    pub notes: Vec<String>,
    pub regions: Vec<RegionDiagnostic>,
    pub screw_candidates: Vec<ScrewCandidateReport>,
}

impl StageDiagnostics {
    #[must_use = "Use the computed model result"]
    pub fn failed(message: String) -> Self {
        Self {
            status: StageStatus::Error,
            triangles: 0,
            notes: vec![message],
            regions: Vec::new(),
            screw_candidates: Vec::new(),
        }
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct RunContext {
    pub phase: RunPhase,
    pub active_panel: Option<usize>,
    pub render_errors: [Option<String>; 3],
    pub error: Option<String>,
    pub replay_issue: Option<String>,
    pub viewport_failure: Option<String>,
}

#[derive(Debug, PartialEq, Eq, Serialize)]
pub struct ExecutionSummary {
    pub phase: RunPhase,
    pub stages: [Outcome; 3],
    pub error: Option<String>,
    pub replay_issue: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Kind {
    #[serde(rename = "Stage note")]
    StageNote,
    #[serde(rename = "Screw hypothesis")]
    ScrewHypothesis,
    Region,
    #[serde(rename = "GPU upload")]
    GpuUpload,
    #[serde(rename = "Replay note")]
    ReplayNote,
    Replay,
    Worker,
    #[serde(rename = "GPU device")]
    GpuDevice,
}

impl Kind {
    #[must_use = "Use the computed model result"]
    pub const fn label(self) -> &'static str {
        match self {
            Self::StageNote => "Stage note",
            Self::ScrewHypothesis => "Screw hypothesis",
            Self::Region => "Region",
            Self::GpuUpload => "GPU upload",
            Self::ReplayNote => "Replay note",
            Self::Replay => "Replay",
            Self::Worker => "Worker",
            Self::GpuDevice => "GPU device",
        }
    }
}

pub const PANEL_TITLES: [&str; 6] = [
    "Original tessellation",
    "Native recovery",
    "Mesh recovery",
    "Intermediate replay",
    "Worker",
    "Viewport",
];

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct DiagnosticRow {
    pub panel: usize,
    pub kind: Kind,
    pub message: String,
    pub label: Option<String>,
    pub sources: Vec<String>,
    pub group: Option<u32>,
    pub input_polygons: Option<usize>,
    pub parameters: Option<Value>,
}

impl DiagnosticRow {
    fn message(panel: usize, kind: Kind, message: impl Into<String>) -> Self {
        Self {
            panel,
            kind,
            message: message.into(),
            label: None,
            sources: Vec::new(),
            group: None,
            input_polygons: None,
            parameters: None,
        }
    }

    fn region(panel: usize, region: &RegionDiagnostic, replay: bool) -> Self {
        Self {
            panel,
            kind: Kind::Region,
            message: region.message.clone(),
            label: Some(region.label.clone()),
            sources: region.sources.clone(),
            group: Some(region.id),
            input_polygons: if replay { None } else { region.input_polygons },
            parameters: None,
        }
    }

    fn screw(panel: usize, candidate: &ScrewCandidateReport) -> Self {
        Self {
            panel,
            kind: Kind::ScrewHypothesis,
            message: "Bounded carrier fit; shared native trim construction pending".to_owned(),
            label: Some("Measured screw carrier".to_owned()),
            sources: candidate.sources.clone(),
            group: None,
            input_polygons: Some(candidate.input_polygons),
            parameters: Some(candidate.parameters.clone()),
        }
    }

    fn matches(&self, panel: Option<usize>, needle: &str) -> bool {
        panel.is_none_or(|panel| self.panel == panel)
            && (needle.is_empty()
                || [
                    self.kind.label(),
                    self.message.as_str(),
                    self.label.as_deref().unwrap_or_default(),
                ]
                .into_iter()
                .chain(self.sources.iter().map(String::as_str))
                .any(|value| value.to_lowercase().contains(needle)))
    }

    fn copy_text(&self) -> String {
        let title = PANEL_TITLES.get(self.panel).copied().unwrap_or("Unknown");
        let label = self
            .label
            .as_ref()
            .map_or_else(String::new, |label| format!("{label}: "));
        let refs = if self.sources.is_empty() {
            String::new()
        } else {
            format!(
                "
References: {}",
                self.sources.join(", ")
            )
        };
        format!(
            "{title} · {}
{label}{}{refs}",
            self.kind.label(),
            self.message
        )
    }
}

#[derive(Debug, PartialEq, Eq, Serialize)]
pub struct Notice {
    pub title: &'static str,
    pub message: String,
}

impl Notice {
    fn new(title: &'static str, message: impl Into<String>) -> Self {
        Self {
            title,
            message: message.into(),
        }
    }
}

fn notice(
    stage: Option<&StageDiagnostics>,
    outcome: Outcome,
    replay: bool,
    render_error: Option<&str>,
) -> Option<Notice> {
    if let Some(error) = render_error {
        return Some(Notice::new("GPU upload failed", error));
    }
    if let Some(stage) = stage {
        if stage.triangles > 0 {
            return None;
        }
        let title = match stage.status {
            StageStatus::Error => "Computation error",
            _ if replay => "No replay geometry",
            StageStatus::Unrecovered => "No admitted recovery",
            StageStatus::Partial => "No recovered geometry",
            StageStatus::Complete => "No emitted geometry",
        };
        return Some(Notice::new(
            title,
            stage
                .notes
                .first()
                .map_or("See run diagnostics for details.", String::as_str),
        ));
    }
    match outcome {
        Outcome::Queued => Some(Notice::new("Queued", "Waiting for earlier computation.")),
        Outcome::Running => Some(Notice::new(
            "Computing",
            "Geometry will appear when this stage completes.",
        )),
        Outcome::Cancelled => Some(Notice::new(
            "Cancelled",
            "Run comparison to compute this stage.",
        )),
        Outcome::NotRun => Some(Notice::new(
            "Not executed",
            "See run diagnostics for the run outcome.",
        )),
        _ => None,
    }
}

#[derive(Debug, Serialize)]
pub struct Snapshot {
    pub execution: ExecutionSummary,
    pub notices: [Option<Notice>; 3],
    pub rows: Vec<DiagnosticRow>,
}

impl Snapshot {
    #[must_use = "Use the computed model result"]
    pub fn filtered_indices(&self, panel: Option<usize>, query: &str) -> Vec<usize> {
        let needle = query.trim().to_lowercase();
        self.rows
            .iter()
            .enumerate()
            .filter_map(|(index, row)| row.matches(panel, &needle).then_some(index))
            .collect()
    }

    #[must_use = "Use the computed model result"]
    pub fn find_row(&self, row: &DiagnosticRow) -> Option<usize> {
        self.rows.iter().position(|candidate| candidate == row)
    }

    #[must_use = "Use the computed model result"]
    pub fn copy_filtered(&self, panel: Option<usize>, query: &str) -> String {
        let needle = query.trim().to_lowercase();
        self.rows
            .iter()
            .filter(|row| row.matches(panel, &needle))
            .map(DiagnosticRow::copy_text)
            .collect::<Vec<_>>()
            .join(
                "

",
            )
    }
}

/// Retained diagnostic data per computation. Re-rendering a modal or changing
/// a filter need not serialize the complete recovery stage again.
#[derive(Debug, Default)]
pub struct Diagnostics {
    stages: [Option<StageDiagnostics>; 3],
    replay: Option<StageDiagnostics>,
}

impl Diagnostics {
    pub fn clear(&mut self) { *self = Self::default(); }

    /// # Errors
    /// The panel must name one of the three computation stages.
    pub fn set_stage(&mut self, panel: usize, stage: StageDiagnostics) -> Result<()> {
        *self
            .stages
            .get_mut(panel)
            .context("invalid diagnostic panel")? = Some(stage);
        if panel == 1 {
            self.replay = None;
        }
        Ok(())
    }

    pub fn set_replay(&mut self, replay: StageDiagnostics) { self.replay = Some(replay); }

    #[must_use = "Use the computed model result"]
    pub fn execution(&self, context: &RunContext) -> ExecutionSummary {
        let stages = std::array::from_fn(|panel| {
            self.stages[panel].as_ref().map_or_else(
                || match context.phase {
                    RunPhase::Idle => Outcome::Idle,
                    RunPhase::Running if context.active_panel == Some(panel) => Outcome::Running,
                    RunPhase::Running => Outcome::Queued,
                    RunPhase::Cancelled => Outcome::Cancelled,
                    RunPhase::Finished | RunPhase::Failed => Outcome::NotRun,
                },
                |stage| stage.status.into(),
            )
        });
        ExecutionSummary {
            phase: context.phase,
            stages,
            error: context.error.clone(),
            replay_issue: context.replay_issue.clone(),
        }
    }

    #[must_use = "Use the computed model result"]
    pub fn snapshot(&self, context: &RunContext) -> Snapshot {
        let execution = self.execution(context);
        let notices = std::array::from_fn(|panel| {
            let replay = (panel == 1).then_some(self.replay.as_ref()).flatten();
            notice(
                replay.or(self.stages[panel].as_ref()),
                execution.stages[panel],
                replay.is_some(),
                context.render_errors[panel].as_deref(),
            )
        });
        let mut rows = Vec::new();
        for (panel, stage) in self.stages.iter().enumerate() {
            if let Some(stage) = stage {
                rows.extend(
                    stage
                        .notes
                        .iter()
                        .map(|message| DiagnosticRow::message(panel, Kind::StageNote, message)),
                );
                rows.extend(
                    stage
                        .screw_candidates
                        .iter()
                        .map(|candidate| DiagnosticRow::screw(panel, candidate)),
                );
                if panel == 2 {
                    let mut regions = stage.regions.iter().collect::<Vec<_>>();
                    // Stable sort preserves authored order among equally sized regions.
                    regions.sort_by_key(|region| {
                        std::cmp::Reverse(region.input_polygons.unwrap_or(0))
                    });
                    rows.extend(
                        regions
                            .into_iter()
                            .map(|region| DiagnosticRow::region(panel, region, false)),
                    );
                } else {
                    rows.extend(
                        stage
                            .regions
                            .iter()
                            .map(|region| DiagnosticRow::region(panel, region, false)),
                    );
                }
            }
            if let Some(message) = &context.render_errors[panel] {
                rows.push(DiagnosticRow::message(panel, Kind::GpuUpload, message));
            }
        }
        if let Some(replay) = &self.replay {
            rows.extend(
                replay
                    .notes
                    .iter()
                    .map(|message| DiagnosticRow::message(3, Kind::ReplayNote, message)),
            );
            rows.extend(
                replay
                    .regions
                    .iter()
                    .map(|region| DiagnosticRow::region(3, region, true)),
            );
        }
        for (panel, kind, message) in [
            (3, Kind::Replay, context.replay_issue.as_ref()),
            (4, Kind::Worker, context.error.as_ref()),
            (5, Kind::GpuDevice, context.viewport_failure.as_ref()),
        ] {
            if let Some(message) = message {
                rows.push(DiagnosticRow::message(panel, kind, message));
            }
        }
        Snapshot {
            execution,
            notices,
            rows,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn stage(status: StageStatus, triangles: usize, note: &str) -> StageDiagnostics {
        StageDiagnostics {
            status,
            triangles,
            notes: vec![note.to_owned()],
            regions: Vec::new(),
            screw_candidates: Vec::new(),
        }
    }

    fn region(
        id: u32,
        label: &str,
        message: &str,
        input_polygons: Option<usize>,
    ) -> RegionDiagnostic {
        RegionDiagnostic {
            id,
            label: label.to_owned(),
            sources: vec![format!("0:#{id}")],
            message: message.to_owned(),
            input_polygons,
        }
    }

    #[test]
    fn run_cancellation_and_failure_preserve_completed_computation() -> Result<()> {
        let mut model = Diagnostics::default();
        let mut context = RunContext {
            phase: RunPhase::Running,
            active_panel: Some(1),
            ..RunContext::default()
        };
        let snapshot = model.snapshot(&context);
        assert_eq!(
            snapshot.execution.stages,
            [Outcome::Queued, Outcome::Running, Outcome::Queued],
            "running identifies actual active stage"
        );
        assert_eq!(
            snapshot.notices[1].as_ref().map(|notice| notice.title),
            Some("Computing"),
            "active empty panel explained"
        );
        model.set_stage(
            0,
            stage(StageStatus::Complete, 63446, "Skipped invalid trim"),
        )?;
        model.set_stage(1, stage(StageStatus::Partial, 0, "Unresolved union"))?;
        context.phase = RunPhase::Cancelled;
        context.active_panel = None;
        let snapshot = model.snapshot(&context);
        assert_eq!(
            snapshot.execution.stages,
            [Outcome::Complete, Outcome::Partial, Outcome::Cancelled],
            "cancellation cannot erase completed evidence"
        );
        assert!(
            snapshot.notices[0].is_none(),
            "emitted geometry not obscured"
        );
        assert_eq!(
            snapshot.notices[1].as_ref().map(|notice| notice.title),
            Some("No recovered geometry"),
            "partial empty stage keeps failure reason"
        );
        assert_eq!(
            snapshot.notices[2].as_ref().map(|notice| notice.title),
            Some("Cancelled"),
            "uncomputed panel cancelled"
        );
        model.clear();
        model.set_stage(0, stage(StageStatus::Complete, 1, "original"))?;
        context.phase = RunPhase::Failed;
        context.error = Some("Worker crashed".to_owned());
        let snapshot = model.snapshot(&context);
        assert_eq!(
            snapshot.execution.stages,
            [Outcome::Complete, Outcome::NotRun, Outcome::NotRun],
            "worker failure does not fabricate later results"
        );
        assert_eq!(
            snapshot.execution.error.as_deref(),
            Some("Worker crashed"),
            "worker failure exported"
        );
        Ok(())
    }

    #[test]
    fn diagnostic_evidence_rank_filter_and_copy_are_independent_of_geometry() -> Result<()> {
        let mut model = Diagnostics::default();
        model.set_stage(0, stage(StageStatus::Complete, 10, "Skipped invalid trim"))?;
        let mut native = stage(StageStatus::Partial, 0, "Unresolved union");
        native
            .regions
            .push(region(123, "Cylinder", "Open boundary", None));
        model.set_stage(1, native)?;
        let mut replay = stage(StageStatus::Partial, 1, "Intermediate only");
        replay
            .regions
            .push(region(333, "Cone", "Missing cap", None));
        model.set_replay(replay);
        let context = RunContext {
            phase: RunPhase::Finished,
            render_errors: [None, Some("GPU upload failed".to_owned()), None],
            replay_issue: Some("Replay cancelled".to_owned()),
            error: Some("Worker crashed".to_owned()),
            viewport_failure: Some("Device destroyed".to_owned()),
            ..RunContext::default()
        };
        let snapshot = model.snapshot(&context);
        let identity = snapshot
            .rows
            .iter()
            .map(|row| (row.panel, row.kind))
            .collect::<Vec<_>>();
        assert_eq!(
            identity,
            [
                (0, Kind::StageNote),
                (1, Kind::StageNote),
                (1, Kind::Region),
                (1, Kind::GpuUpload),
                (3, Kind::ReplayNote),
                (3, Kind::Region),
                (3, Kind::Replay),
                (4, Kind::Worker),
                (5, Kind::GpuDevice)
            ],
            "diagnostic provenance and ordering"
        );
        assert_eq!(
            snapshot.filtered_indices(None, "  INVALID TRIM "),
            [0],
            "case insensitive trim"
        );
        assert_eq!(
            snapshot.filtered_indices(None, "0:#123"),
            [2],
            "authored source reference matches"
        );
        assert_eq!(
            snapshot.filtered_indices(Some(3), "cap"),
            [5],
            "replay stage filter"
        );
        assert!(
            snapshot.filtered_indices(Some(1), "cap").is_empty(),
            "stage scope isolates native and replay"
        );
        assert_eq!(
            snapshot.filtered_indices(Some(5), "destroyed"),
            [8],
            "device failure remains visible"
        );
        let text = snapshot.copy_filtered(Some(3), "cap");
        assert!(
            text.contains("Cone: Missing cap")
                && text.contains("References: 0:#333")
                && !text.contains("Native recovery"),
            "copy honors visible filter: {text}"
        );
        assert_eq!(
            snapshot.notices[1].as_ref().map(|notice| notice.title),
            Some("GPU upload failed"),
            "GPU failure wins over computation result for presentation"
        );
        let selected = snapshot.rows[5].clone();
        assert_eq!(
            snapshot.find_row(&selected),
            Some(5),
            "same diagnostic retains selection across snapshots"
        );
        model.set_stage(1, stage(StageStatus::Complete, 1, "restored"))?;
        assert!(
            model.snapshot(&context).find_row(&selected).is_none(),
            "restoring final body discards stale replay diagnostic"
        );
        Ok(())
    }

    #[test]
    fn mesh_failures_rank_by_coverage_without_renumbering_authored_groups() -> Result<()> {
        let mut model = Diagnostics::default();
        let mut mesh = stage(
            StageStatus::Unrecovered,
            0,
            "No admitted constructive recovery",
        );
        mesh.regions = vec![
            region(1, "Tiny", "Unresolved trim", Some(1)),
            region(2, "Largest", "Unresolved trim", Some(1000)),
            region(4, "Medium", "Invalid vertex", Some(20)),
            region(5, "Tied", "Other", Some(20)),
        ];
        mesh.screw_candidates.push(ScrewCandidateReport {
            sources: vec!["0:#123".to_owned()],
            input_polygons: 1500,
            parameters: json!({"pitch_per_turn_mm":0.8,"filled_facet_bound_mm":0.009}),
        });
        model.set_stage(2, mesh)?;
        let snapshot = model.snapshot(&RunContext::default());
        let groups = snapshot
            .rows
            .iter()
            .filter_map(|row| row.group)
            .collect::<Vec<_>>();
        assert_eq!(
            groups,
            [2, 4, 5, 1],
            "rank by coverage, stable tie order, original group IDs"
        );
        let screw = snapshot
            .rows
            .iter()
            .find(|row| row.kind == Kind::ScrewHypothesis)
            .context("measured hypothesis")?;
        assert_eq!(
            screw.input_polygons,
            Some(1500),
            "affected input polygons retained"
        );
        assert_eq!(
            screw.parameters.as_ref(),
            Some(&json!({"pitch_per_turn_mm":0.8,"filled_facet_bound_mm":0.009})),
            "measured parameters retained"
        );
        assert_eq!(
            snapshot.filtered_indices(Some(2), "#123"),
            [1],
            "screw provenance searchable"
        );
        assert_eq!(
            snapshot.notices[2].as_ref().map(|notice| notice.title),
            Some("No admitted recovery"),
            "hypothesis never becomes emitted geometry"
        );
        Ok(())
    }
}
