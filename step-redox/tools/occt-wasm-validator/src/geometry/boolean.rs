//! Per-solid Boolean residual diagnostics. Pairing follows the release
//! inventory matcher, rather than silently truncating a sorted zip.
use super::{Solid, compare::match_solids};
use anyhow::{Context, Result, ensure};
use clap::Args;
use occt_wasm::{
    AlertSeverity, AlertShapeKind, BooleanOpRequest, OcctKernel, OperationAlert, ShapeHandle,
};
use serde::Serialize;
use std::{path::PathBuf, process::ExitCode};

#[derive(Debug, Args)]
pub struct BooleanArgs {
    reference: PathBuf,
    candidate: PathBuf,
    /// Absolute tolerance in cubic millimetres; no relative tolerance fallback.
    #[arg(long)]
    absolute_tolerance: f64,
}

struct Inventory {
    handles: Vec<ShapeHandle>,
    solids: Vec<Solid>,
}

impl Inventory {
    fn measure(kernel: &mut OcctKernel, input: ShapeHandle) -> Result<Self> {
        let handles = kernel.get_sub_shape_occurrences(input, "solid")?;
        let solids = handles
            .iter()
            .map(|&solid| {
                ensure!(kernel.is_valid(solid)?, "invalid BRep solid");
                let metrics = Solid::measure(kernel, solid)?;
                ensure!(
                    metrics.volume.is_finite() && metrics.volume > 0.0,
                    "nonpositive or nonfinite input solid volume"
                );
                Ok(metrics)
            })
            .collect::<Result<_>>()?;
        Ok(Self { handles, solids })
    }
}

/// An exact reference into the input topology, without an extra arena handle.
#[derive(Debug, Serialize)]
struct AlertInput {
    input: u32,
    kind: &'static str,
    position: u32,
}

#[derive(Debug, Serialize)]
struct AlertReport {
    severity: &'static str,
    code: String,
    affected_inputs: Vec<AlertInput>,
}

impl From<OperationAlert> for AlertReport {
    fn from(alert: OperationAlert) -> Self {
        Self {
            severity: match alert.severity {
                AlertSeverity::Trace => "trace",
                AlertSeverity::Info => "info",
                AlertSeverity::Warning => "warning",
                AlertSeverity::Alarm => "alarm",
                AlertSeverity::Failure => "failure",
            },
            code: alert.code,
            affected_inputs: alert
                .affected_inputs
                .into_iter()
                .map(|reference| AlertInput {
                    input: reference.input,
                    kind: match reference.kind {
                        AlertShapeKind::Compound => "compound",
                        AlertShapeKind::CompSolid => "compsolid",
                        AlertShapeKind::Solid => "solid",
                        AlertShapeKind::Shell => "shell",
                        AlertShapeKind::Face => "face",
                        AlertShapeKind::Wire => "wire",
                        AlertShapeKind::Edge => "edge",
                        AlertShapeKind::Vertex => "vertex",
                    },
                    position: reference.position,
                })
                .collect(),
        }
    }
}

/// An unavailable operation is not a measured zero-volume result.
#[derive(Debug, Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
enum VolumeOutcome {
    Measured { volume: f64 },
    Unavailable { error: String },
}

#[derive(Debug, Serialize)]
pub(super) struct VolumeMeasurement {
    #[serde(flatten)]
    outcome: VolumeOutcome,
    alerts: Vec<AlertReport>,
}

impl VolumeMeasurement {
    fn new(result: Result<f64>, alerts: Vec<OperationAlert>) -> Self {
        let outcome = match result {
            Ok(volume) => VolumeOutcome::Measured { volume },
            Err(error) => VolumeOutcome::Unavailable {
                error: format!("{error:#}"),
            },
        };
        Self {
            outcome,
            alerts: alerts.into_iter().map(AlertReport::from).collect(),
        }
    }

    fn unavailable(reason: &str) -> Self {
        Self {
            outcome: VolumeOutcome::Unavailable {
                error: reason.to_owned(),
            },
            alerts: Vec::new(),
        }
    }

    pub(super) const fn value(&self) -> Option<f64> {
        match self.outcome {
            VolumeOutcome::Measured { volume } => Some(volume),
            VolumeOutcome::Unavailable { .. } => None,
        }
    }
}

#[derive(Clone, Copy)]
enum BooleanKind {
    Cut = 1,
    Common = 2,
}

#[derive(Debug, Serialize)]
pub(super) struct Partition {
    common: VolumeMeasurement,
    pub(super) reference_minus_candidate: VolumeMeasurement,
    candidate_minus_reference: VolumeMeasurement,
}

impl Partition {
    fn unavailable(reason: &str) -> Self {
        Self {
            common: VolumeMeasurement::unavailable(reason),
            reference_minus_candidate: VolumeMeasurement::unavailable(reason),
            candidate_minus_reference: VolumeMeasurement::unavailable(reason),
        }
    }

    fn measure(kernel: &mut OcctKernel, a: ShapeHandle, b: ShapeHandle) -> Self {
        Self {
            common: boolean_volume(kernel, a, b, BooleanKind::Common),
            reference_minus_candidate: boolean_volume(kernel, a, b, BooleanKind::Cut),
            candidate_minus_reference: boolean_volume(kernel, b, a, BooleanKind::Cut),
        }
    }

    /// The common and directed differences partition each operand's material.
    /// A valid shape with inconsistent integral volumes is inconclusive, not
    /// evidence of either a material difference or equality.
    fn conservation_error(&self, reference: f64, candidate: f64) -> Option<f64> {
        let common = self.common.value()?;
        let a = self.reference_minus_candidate.value()?;
        let b = self.candidate_minus_reference.value()?;
        let error = ((reference - common) - a)
            .abs()
            .max(((candidate - common) - b).abs());
        error.is_finite().then_some(error)
    }
}

#[derive(Debug, Serialize)]
pub(super) struct MaterialResidual {
    reference_volume: f64,
    candidate_volume: f64,
    #[serde(flatten)]
    pub(super) partition: Partition,
    partition_volume_error: Option<f64>,
    partition_consistent: bool,
    common_missing_volume: Option<f64>,
    pub(super) pass: bool,
}

impl MaterialResidual {
    /// A failed or inconsistent measurement does not establish a difference.
    pub(super) fn exit_code(&self) -> ExitCode {
        if self.pass {
            ExitCode::SUCCESS
        } else if self.partition_consistent {
            ExitCode::FAILURE
        } else {
            ExitCode::from(2)
        }
    }

    pub(super) fn measure(
        kernel: &mut OcctKernel,
        a: ShapeHandle,
        b: ShapeHandle,
        volumes: [f64; 2],
        inputs_valid: bool,
        tolerance: f64,
    ) -> Self {
        let partition = if !inputs_valid {
            Partition::unavailable("invalid input BRep")
        } else if !volumes.into_iter().all(|v| v.is_finite() && v > 0.0) {
            Partition::unavailable("nonpositive or nonfinite input solid volume")
        } else {
            Partition::measure(kernel, a, b)
        };
        Self::new(volumes, partition, tolerance)
    }

    fn new([va, vb]: [f64; 2], partition: Partition, tolerance: f64) -> Self {
        let partition_volume_error = partition.conservation_error(va, vb);
        let partition_consistent = va.is_finite()
            && va > 0.0
            && vb.is_finite()
            && vb > 0.0
            && tolerance.is_finite()
            && tolerance > 0.0
            && partition_volume_error.is_some_and(|error| error <= tolerance);
        let common_missing_volume = partition
            .common
            .value()
            .filter(|_| partition_consistent)
            .map(|common| (va - common).abs().max((vb - common).abs()));
        let pass = common_missing_volume.is_some_and(|v| v <= tolerance)
            && partition
                .reference_minus_candidate
                .value()
                .is_some_and(|v| v <= tolerance)
            && partition
                .candidate_minus_reference
                .value()
                .is_some_and(|v| v <= tolerance);
        Self {
            reference_volume: va,
            candidate_volume: vb,
            partition,
            partition_volume_error,
            partition_consistent,
            common_missing_volume,
            pass,
        }
    }
}

#[derive(Debug, Serialize)]
struct Residual {
    reference_index: usize,
    candidate_index: usize,
    #[serde(flatten)]
    material: MaterialResidual,
}

#[derive(Debug, Serialize)]
struct Report {
    absolute_tolerance: f64,
    reference_solids: usize,
    candidate_solids: usize,
    /// Matching is deterministic metric matching, not optimal material matching.
    pairs: Vec<Residual>,
    #[serde(skip_serializing_if = "Option::is_none")]
    unmatched_reason: Option<&'static str>,
    pass: bool,
}

impl Report {
    fn exit_code(&self) -> ExitCode {
        if self.pass {
            ExitCode::SUCCESS
        } else if self
            .pairs
            .iter()
            .any(|pair| pair.material.exit_code() == ExitCode::FAILURE)
        {
            ExitCode::FAILURE
        } else {
            ExitCode::from(2)
        }
    }
}

/// Keep temporary OCCT topology handles scoped to a diagnostic, including
/// the operand occurrence inventory and any failed Boolean operation.
fn with_temporary_shapes<T>(
    kernel: &mut OcctKernel,
    operation: impl FnOnce(&mut OcctKernel) -> Result<T>,
) -> Result<T> {
    let mark = kernel.checkpoint()?;
    let result = operation(kernel);
    let released = kernel
        .release_since(mark)
        .context("release diagnostic shapes");
    let result = result?;
    released?;
    Ok(result)
}

/// Measure the regularized material of a qualified Boolean result. Empty and
/// lower-dimensional intersections have zero material. A valid BRep alone is
/// insufficient: OCCT may report an interference or an incomplete solid
/// partition even when the returned result is a valid empty compound.
fn material_volume(
    kernel: &mut OcctKernel,
    result: ShapeHandle,
    alerts: &[OperationAlert],
) -> Result<f64> {
    ensure!(
        kernel.is_valid(result)?,
        "Boolean operation produced an invalid BRep"
    );
    // This is a material comparison of positive, valid solids, not a general
    // modelling operation. Ordinary disjoint and touching operands do not
    // require warnings. No warning class has established harmlessness for
    // this proof, so preserve all reports and qualify only trace/info.
    ensure!(
        alerts
            .iter()
            .all(|alert| matches!(alert.severity, AlertSeverity::Trace | AlertSeverity::Info)),
        "OCCT reported warnings or errors; material partition is unqualified"
    );
    let solids = kernel.get_sub_shape_occurrences(result, "solid")?;
    let volume = solids
        .into_iter()
        .try_fold(0.0, |sum, solid| -> Result<f64> {
            let volume = kernel.get_b_rep_properties(solid)?.volume;
            ensure!(
                volume.is_finite() && volume > 0.0,
                "Boolean result contains a nonpositive or nonfinite solid volume"
            );
            Ok(sum + volume)
        })?;
    ensure!(volume.is_finite(), "nonfinite total Boolean volume");
    Ok(volume)
}

/// Keep the actual operation report even when its shape or volume cannot be
/// qualified. The report is owned and remains useful after releasing the
/// result and every temporary topology occurrence.
fn boolean_volume(
    kernel: &mut OcctKernel,
    a: ShapeHandle,
    b: ShapeHandle,
    kind: BooleanKind,
) -> VolumeMeasurement {
    let mut alerts = Vec::new();
    let result = with_temporary_shapes(kernel, |kernel| {
        let operation = kernel.boolean_op(BooleanOpRequest {
            op_code: kind as i32,
            arg_ids: &[a],
            tool_ids: &[b],
            glue: 0,
            fuzzy_value: 0.0,
            simplify_angular_tolerance: 0.0,
            input_face_hashes: &[],
            hash_upper_bound: 0,
        })?;
        let result = operation.result();
        alerts = operation.alerts;
        material_volume(kernel, result, &alerts)
    });
    VolumeMeasurement::new(result, alerts)
}

fn compare(
    kernel: &mut OcctKernel,
    a: ShapeHandle,
    b: ShapeHandle,
    tolerance: f64,
) -> Result<Report> {
    ensure!(
        tolerance.is_finite() && tolerance > 0.0,
        "volume tolerance must be finite and positive"
    );
    with_temporary_shapes(kernel, |kernel| {
        let reference = Inventory::measure(kernel, a)?;
        let candidate = Inventory::measure(kernel, b)?;
        let mut report = Report {
            absolute_tolerance: tolerance,
            reference_solids: reference.solids.len(),
            candidate_solids: candidate.solids.len(),
            pairs: Vec::new(),
            unmatched_reason: None,
            pass: false,
        };
        if report.reference_solids != report.candidate_solids || reference.solids.is_empty() {
            report.unmatched_reason = Some(
                "nonempty equal-size solid inventories are required for per-solid diagnostics",
            );
            return Ok(report);
        }
        for (i, m) in match_solids(&reference.solids, &candidate.solids, [0.0; 3])? {
            let j = m.index;
            let a = reference.handles[i];
            let b = candidate.handles[j];
            let va = reference.solids[i].volume;
            let vb = candidate.solids[j].volume;
            report.pairs.push(Residual {
                reference_index: i,
                candidate_index: j,
                material: MaterialResidual::measure(kernel, a, b, [va, vb], true, tolerance),
            });
        }
        report.pairs.sort_by_key(|pair| pair.reference_index);
        report.pass = report.pairs.iter().all(|pair| pair.material.pass);
        Ok(report)
    })
}

pub fn run(args: &BooleanArgs) -> Result<ExitCode> {
    let mut kernel = OcctKernel::new()?;
    let (a, _) = crate::load(&mut kernel, &args.reference)?;
    let (b, _) = crate::load(&mut kernel, &args.candidate)?;
    let report = compare(&mut kernel, a.shape, b.shape, args.absolute_tolerance)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(report.exit_code())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn disjoint_and_touching_solids_have_valid_zero_material_common() -> Result<()> {
        let mut kernel = crate::test_kernel()?;
        let a = kernel.make_box(2.0, 3.0, 4.0)?;
        for offset in [2.0, 3.0] {
            let b = kernel.translate(a, offset, 0.0, 0.0)?;
            let report = compare(&mut kernel, a, b, 1e-9)?;
            let pair = report.pairs.first().context("missing solid pair")?;
            assert!(pair.material.partition_consistent);
            assert!(!pair.material.pass);
            assert_eq!(report.exit_code(), ExitCode::FAILURE);
            assert_eq!(pair.material.partition.common.value(), Some(0.0));
            assert!(
                (pair
                    .material
                    .common_missing_volume
                    .context("missing material difference")?
                    - 24.0)
                    .abs()
                    < 1e-9
            );
        }
        Ok(())
    }

    #[test]
    fn invalid_or_inverted_result_is_not_a_volume_and_releases_handles() -> Result<()> {
        let mut kernel = crate::test_kernel()?;
        let a = kernel.make_box(2.0, 3.0, 4.0)?;
        let before = kernel.get_shape_count()?;
        let reversed = with_temporary_shapes(&mut kernel, |k| {
            let reversed = k.reverse_shape(a)?;
            material_volume(k, reversed, &[])
        });
        assert!(
            reversed.is_err(),
            "inverted material must not cancel positive volume"
        );
        assert_eq!(kernel.get_shape_count()?, before);
        let empty = boolean_volume(&mut kernel, a, a, BooleanKind::Cut);
        let empty = empty
            .value()
            .context("identical cut must measure zero material")?;
        assert!(empty.abs() < 1e-9);
        assert_eq!(kernel.get_shape_count()?, before);
        Ok(())
    }

    #[test]
    fn open_shell_solid_cannot_be_integrated_as_boolean_material() -> Result<()> {
        let mut kernel = crate::test_kernel()?;
        let a = kernel.make_box(2.0, 3.0, 4.0)?;
        let before = kernel.get_shape_count()?;
        let result = with_temporary_shapes(&mut kernel, |k| {
            let faces = k.get_sub_shape_occurrences(a, "face")?;
            ensure!(faces.len() == 6, "expected box faces");
            let shell = k.sew(&faces[..5], 1e-9)?;
            let solid = k.make_solid(shell)?;
            ensure!(
                !k.is_valid(solid)?,
                "test must construct an open-shell invalid solid"
            );
            material_volume(k, solid, &[])
        });
        let error = result.err().context("open-shell result must be rejected")?;
        assert!(
            format!("{error:#}").contains("Boolean operation produced an invalid BRep"),
            "{error:#}"
        );
        assert_eq!(kernel.get_shape_count()?, before);
        Ok(())
    }

    #[test]
    fn warning_bearing_valid_empty_result_is_not_a_measured_zero() -> Result<()> {
        let mut kernel = crate::test_kernel()?;
        let a = kernel.make_box(2., 3., 4.)?;
        let empty = kernel.make_compound(&[])?;
        let disjoint = kernel.translate(a, 3., 0., 0.)?;
        let before = kernel.get_shape_count()?;
        let warned = boolean_volume(&mut kernel, a, empty, BooleanKind::Common);
        assert!(warned.value().is_none(), "{warned:?}");
        let json = serde_json::to_value(&warned)?;
        assert_eq!(json["status"], "unavailable");
        assert!(warned.alerts.iter().any(|alert| {
            alert.code == "BOPAlgo_AlertEmptyShape"
                && alert.severity == "warning"
                && alert.affected_inputs.iter().any(|reference| {
                    reference.input == 1 && reference.kind == "compound" && reference.position == 0
                })
        }));
        assert_eq!(kernel.get_shape_count()?, before);
        let clean = boolean_volume(&mut kernel, a, disjoint, BooleanKind::Common);
        assert_eq!(clean.value(), Some(0.));
        assert!(clean.alerts.is_empty());
        assert_eq!(kernel.get_shape_count()?, before);
        Ok(())
    }

    #[test]
    fn inconsistent_or_unavailable_operations_cannot_claim_material_equality() {
        let measure = |volume| VolumeMeasurement::new(Ok(volume), Vec::new());
        let incomplete = MaterialResidual::new(
            [24., 24.],
            Partition {
                common: measure(24.),
                reference_minus_candidate: VolumeMeasurement::unavailable("invalid BRep"),
                candidate_minus_reference: measure(0.),
            },
            1e-9,
        );
        assert!(!incomplete.pass);
        assert_eq!(incomplete.exit_code(), ExitCode::from(2));
        assert!(!incomplete.partition_consistent);
        assert!(incomplete.common_missing_volume.is_none());
        let missing_common = MaterialResidual::new(
            [24., 24.],
            Partition {
                common: VolumeMeasurement::unavailable("common unavailable"),
                reference_minus_candidate: measure(0.),
                candidate_minus_reference: measure(0.),
            },
            1e-9,
        );
        assert!(!missing_common.pass);
        assert_eq!(missing_common.exit_code(), ExitCode::from(2));
        assert!(missing_common.common_missing_volume.is_none());
        let inconsistent = MaterialResidual::new(
            [24., 24.],
            Partition {
                common: measure(24.),
                reference_minus_candidate: measure(1.),
                candidate_minus_reference: measure(0.),
            },
            1e-9,
        );
        assert!(!inconsistent.pass);
        assert_eq!(inconsistent.exit_code(), ExitCode::from(2));
        assert!(!inconsistent.partition_consistent);
        assert!(inconsistent.common_missing_volume.is_none());
    }

    #[test]
    fn directed_cuts_common_and_reordered_inventory() -> Result<()> {
        let mut kernel = crate::test_kernel()?;
        let small = kernel.make_box(1.0, 2.0, 3.0)?;
        let large = kernel.make_box_from_corners(5.0, 0.0, 0.0, 7.0, 2.0, 3.0)?;
        let a = kernel.make_compound(&[small, large])?;
        let b = kernel.make_compound(&[large, small])?;
        let before = kernel.get_shape_count()?;
        let report = compare(&mut kernel, a, b, 1e-9)?;
        assert_eq!(kernel.get_shape_count()?, before);
        assert!(report.pass);
        assert_eq!(report.exit_code(), ExitCode::SUCCESS);
        assert_eq!(report.pairs.len(), 2);
        assert_eq!(report.pairs[0].candidate_index, 1);
        assert_eq!(report.pairs[1].candidate_index, 0);
        let moved = kernel.translate(small, 0.5, 0.0, 0.0)?;
        let report = compare(&mut kernel, small, moved, 1e-9)?;
        assert!(!report.pass);
        let pair = report.pairs.first().context("no paired solid")?;
        for value in [
            pair.material
                .partition
                .common
                .value()
                .context("missing common volume")?,
            pair.material
                .partition
                .reference_minus_candidate
                .value()
                .context("missing forward cut")?,
            pair.material
                .partition
                .candidate_minus_reference
                .value()
                .context("missing reverse cut")?,
            pair.material
                .common_missing_volume
                .context("inconsistent partition")?,
        ] {
            assert!((value - 3.0).abs() < 1e-9);
        }
        let different_count = compare(&mut kernel, small, a, 1e-9)?;
        assert!(!different_count.pass);
        assert!(different_count.unmatched_reason.is_some());
        assert_eq!(different_count.exit_code(), ExitCode::from(2));
        assert!(compare(&mut kernel, small, small, f64::NAN).is_err());
        Ok(())
    }
}
