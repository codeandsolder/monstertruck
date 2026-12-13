use anyhow::{Context, Result, ensure};
use serde::Serialize;
use std::collections::BTreeSet;
use step_redox::{
    CleanOutput, CountEditOutput, CountResizeStats, Options, OutputProfile, PatternEditOutput,
    Stats,
    compatibility::CompatibilityAudit,
    parameters::RecoveredCountParameter,
    patterns::{InstancePattern, PatternAnchor, PatternResizeStats, linear_pattern_sites},
    periodic_bodies::PeriodicBodyPattern,
};

#[derive(Serialize)]
#[serde(untagged)]
pub(crate) enum Resize {
    Pattern(PatternResizeStats),
    Count(CountResizeStats),
}

#[derive(Serialize)]
pub(crate) struct Report {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stats: Option<Stats>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub resize: Option<Resize>,
    pub compatibility: CompatibilityAudit,
    pub patterns: Vec<InstancePattern>,
    pub periodic_bodies: Vec<PeriodicBodyPattern>,
    pub count_parameters: Vec<RecoveredCountParameter>,
}

impl Report {
    pub fn coupled_patterns(&self) -> BTreeSet<usize> {
        self.count_parameters
            .iter()
            .filter(|parameter| parameter.body_grammar_proven)
            .flat_map(|parameter| parameter.instance_patterns.iter().copied())
            .collect()
    }

    pub fn editable_pattern_sites(&self, index: usize) -> Option<usize> {
        if self.coupled_patterns().contains(&index) {
            return None;
        }
        linear_pattern_sites(self.patterns.get(index)?)
    }

    pub fn recovery_summary(&self) -> String {
        let Some(stats) = &self.stats else {
            return "Semantic edit".to_owned();
        };
        let details = [
            (
                stats.straight_bspline_lines_recovered,
                "straight splines → lines",
            ),
            (stats.exact_bezier_curves_recovered, "exact Beziers"),
            (stats.v_extrusion_surfaces_recovered, "extrusion surfaces"),
            (
                stats.partition_components_recovered,
                "partitioned bodies recovered",
            ),
            (stats.face_coalesce_faces_removed, "redundant faces removed"),
            (stats.instanced_solids, "solids instanced"),
        ]
        .into_iter()
        .filter(|(count, _)| *count != 0)
        .map(|(count, description)| format!("{count} {description}"))
        .collect::<Vec<_>>();
        if details.is_empty() {
            "Canonicalized STEP structure".to_owned()
        } else {
            details.join(" · ")
        }
    }
}

pub(crate) struct Document {
    pub name: String,
    pub bytes: Vec<u8>,
    pub input_size: usize,
    pub report: Report,
}

impl Document {
    pub fn optimize(input: &[u8], name: &str, profile: OutputProfile) -> Result<Self> {
        let mut options = Options::for_profile(profile);
        // Keep the emitted graph editable from the outset. Re-normalizing after
        // a row has been selected can renumber or reorder its proof identity.
        // Translated spline replicas obscure the periodic body evidence.
        options.experimental_instance_translated_bspline_curves = false;
        let CleanOutput {
            bytes,
            stats,
            patterns,
            periodic_bodies,
            count_parameters,
            compatibility,
        } = step_redox::clean_bytes(input, &options)?;
        let stem = name
            .rsplit_once('.')
            .filter(|(_, suffix)| {
                suffix.eq_ignore_ascii_case("step") || suffix.eq_ignore_ascii_case("stp")
            })
            .map_or(name, |(stem, _)| stem);
        let suffix = match profile {
            OutputProfile::Compat => "compat",
            OutputProfile::Compact => "compact",
        };
        Ok(Self {
            name: format!("{stem}.{suffix}.step"),
            bytes,
            input_size: input.len(),
            report: Report {
                stats: Some(stats),
                resize: None,
                compatibility,
                patterns,
                periodic_bodies,
                count_parameters,
            },
        })
    }

    pub fn edit_pattern(
        &mut self,
        index: usize,
        count: usize,
        anchor: PatternAnchor,
    ) -> Result<()> {
        self.report
            .editable_pattern_sites(index)
            .context("Pattern is not a standalone proven linear lattice")?;
        ensure!(count > 0, "Pattern count must be at least one");
        let PatternEditOutput {
            bytes,
            resize,
            patterns,
            periodic_bodies,
            count_parameters,
            compatibility,
        } = step_redox::resize_linear_pattern_bytes(&self.bytes, index, count, anchor)?;
        let report = Report {
            stats: None,
            resize: Some(Resize::Pattern(resize)),
            compatibility,
            patterns,
            periodic_bodies,
            count_parameters,
        };
        self.input_size = self.bytes.len();
        self.bytes = bytes;
        self.report = report;
        Ok(())
    }

    pub fn edit_count(&mut self, index: usize, sites: usize) -> Result<()> {
        let parameter = self
            .report
            .count_parameters
            .get(index)
            .context("Count parameter not found")?;
        ensure!(
            parameter.body_grammar_proven && !parameter.periodic_bodies.is_empty(),
            "Count parameter has no proven periodic body grammar"
        );
        ensure!(sites >= 4, "Count must be at least four sites");
        let CountEditOutput {
            bytes,
            resize,
            patterns,
            periodic_bodies,
            count_parameters,
            compatibility,
        } = step_redox::resize_count_parameter_bytes(&self.bytes, index, sites)?;
        let report = Report {
            stats: None,
            resize: Some(Resize::Count(resize)),
            compatibility,
            patterns,
            periodic_bodies,
            count_parameters,
        };
        self.input_size = self.bytes.len();
        self.bytes = bytes;
        self.report = report;
        Ok(())
    }

    pub fn report_json(&self) -> Result<String> { Ok(serde_json::to_string_pretty(&self.report)?) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compatible_output_keeps_a_downloadable_step_and_full_report() -> Result<()> {
        let source = include_bytes!("../../../validation/fixtures/native_body_corpus_box.step");
        let output = Document::optimize(source, "Box.STP", OutputProfile::Compat)?;
        assert_eq!(output.name, "Box.compat.step");
        assert_eq!(output.input_size, source.len());
        assert!(output.bytes.starts_with(b"ISO-10303-21;"));
        assert!(output.report.compatibility.conservative_structure);
        let json: serde_json::Value = serde_json::from_str(&output.report_json()?)?;
        assert_eq!(json["stats"]["output_bytes"], output.bytes.len());
        assert!(!output.report.recovery_summary().is_empty());
        Ok(())
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn manufacturer_count_edit_uses_exact_displayed_graph_and_preserves_coupled_rows() -> Result<()>
    {
        use std::io::Read;
        let mut bytes = Vec::new();
        flate2::read::GzDecoder::new(
            &include_bytes!("../../../validation/fixtures/bundled/jlc-header-2x24-2mm.step.gz")[..],
        )
        .read_to_end(&mut bytes)?;
        let mut document = Document::optimize(&bytes, "header.step", OutputProfile::Compact)?;
        let (index, parameter) = document
            .report
            .count_parameters
            .iter()
            .enumerate()
            .find(|(_, p)| p.body_grammar_proven && p.sites == 24 && p.instances_per_site == 2)
            .context("24-site housing grammar not recovered")?;
        let row = *parameter
            .instance_patterns
            .first()
            .context("missing coupled row")?;
        assert_eq!(document.report.editable_pattern_sites(row), None);
        let before = document.bytes.clone();
        assert!(
            document
                .edit_pattern(row, 30, PatternAnchor::Start)
                .is_err()
        );
        assert_eq!(document.bytes, before);
        assert!(document.edit_count(index, 3).is_err());
        assert_eq!(document.bytes, before);
        document.edit_count(index, 30)?;
        let parameter = document
            .report
            .count_parameters
            .iter()
            .find(|p| p.body_grammar_proven && p.sites == 30 && p.instances_per_site == 2)
            .context("resized housing grammar not recovered")?;
        assert_eq!(parameter.total_instances, 60);
        assert_eq!(document.input_size, before.len());
        assert_ne!(document.bytes, before);
        assert_eq!(document.report.recovery_summary(), "Semantic edit");
        let json: serde_json::Value = serde_json::from_str(&document.report_json()?)?;
        assert_eq!(json["resize"]["new_sites"], 30);
        assert!(json.get("stats").is_none());
        Ok(())
    }
}
