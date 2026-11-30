//! Full control-net proof of affine tensor-product sweeps.

fn difference(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|axis| a[axis] - b[axis])
}

fn magnitude(v: [f64; 3]) -> f64 { v[0].hypot(v[1]).hypot(v[2]) }

/// The normalized Greville abscissae are the coefficients of the affine
/// sweep parameter on a clamped, nondegenerate knot vector. No evaluation
/// or tessellation of the represented surface is needed.
#[must_use = "The coefficient coordinates certify the affine sweep parameter."]
pub fn affine_sweep_coordinates(degree: usize, count: usize, knots: &[f64]) -> Option<Vec<f64>> {
    let order = degree.checked_add(1)?;
    if degree == 0
        || count < order
        || knots.len() != count.checked_add(order)?
        || knots.iter().any(|knot| !knot.is_finite())
        || knots.windows(2).any(|pair| pair[0] > pair[1])
    {
        return None;
    }
    let start = knots[0];
    let end = knots[count];
    let span = end - start;
    if !span.is_finite()
        || span <= 0.0
        || knots[..order]
            .iter()
            .any(|knot| knot.to_bits() != start.to_bits())
        || knots[count..]
            .iter()
            .any(|knot| knot.to_bits() != end.to_bits())
        || knots[order..count]
            .iter()
            .any(|knot| *knot <= start || *knot >= end)
        || knots[order..count]
            .windows(order.checked_add(1)?)
            .any(|run| run[0].to_bits() == run[order].to_bits())
    {
        return None;
    }
    let degree_f64 = f64::from(u32::try_from(degree).ok()?);
    Some(
        (0..count)
            .map(|i| {
                knots[i + 1..=i + degree]
                    .iter()
                    .map(|knot| (knot - start) / span)
                    .sum::<f64>()
                    / degree_f64
            })
            .collect(),
    )
}

/// Certify the complete affine sweep control net for both parsed STEP and
/// imported native surfaces. Positive weights constant along the sweep
/// cancel its basis in the rational denominator. By partition of unity,
/// the largest Euclidean control residual bounds the entire surface error.
#[must_use = "The measured sweep residual bounds the entire surface."]
pub fn certify_affine_sweep(
    rows: usize,
    coordinates: &[f64],
    pole: impl Fn(usize, usize) -> Option<([f64; 3], f64)>,
    tolerance: f64,
) -> Option<([f64; 3], f64)> {
    if rows < 2
        || coordinates.len() < 2
        || !tolerance.is_finite()
        || tolerance < 0.0
        || coordinates.iter().any(|coordinate| !coordinate.is_finite())
        || coordinates.windows(2).any(|pair| pair[0] > pair[1])
    {
        return None;
    }
    let last = coordinates.len() - 1;
    let (first_point, _) = pole(0, 0)?;
    let (last_point, _) = pole(0, last)?;
    let extrusion = difference(last_point, first_point);
    let length = magnitude(extrusion);
    if !length.is_finite() || length <= 0.0 {
        return None;
    }
    let mut max_residual = 0.0_f64;
    for row in 0..rows {
        let (origin, weight) = pole(row, 0)?;
        if !weight.is_finite() || weight <= 0.0 {
            return None;
        }
        let mut previous = origin;
        for (column, &coordinate) in coordinates.iter().enumerate() {
            let (point, current_weight) = pole(row, column)?;
            if current_weight.to_bits() != weight.to_bits() {
                return None;
            }
            // A full-multiplicity knot may be an exactly continuous split.
            // Its two boundary poles must agree; a positional fit alone is
            // not evidence of chart continuity.
            if column > 0
                && coordinate.to_bits() == coordinates[column - 1].to_bits()
                && magnitude(difference(point, previous)) > 0.0
            {
                return None;
            }
            previous = point;
            let delta = difference(point, origin);
            let residual = magnitude(std::array::from_fn(|axis| {
                extrusion[axis].mul_add(-coordinate, delta[axis])
            }));
            if !residual.is_finite() || residual > tolerance {
                return None;
            }
            max_residual = max_residual.max(residual);
        }
    }
    Some((extrusion, max_residual))
}
