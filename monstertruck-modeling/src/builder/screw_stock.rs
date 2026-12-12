//! Direct analytic stock/screw Boolean construction. The topology follows
//! the arrangement of exact finite stock intersections in angular order;
//! there is no numerical surface-intersection marching or mesh conversion.

use crate::Solid;
use monstertruck_geometry::{prelude::Vector3, rational_screw::RationalScrewMotion};

mod curves;
mod domain;
mod host;
mod topology;

/// Select one of the two regularized material partitions of the stock.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ScrewStockPartition {
    /// The rotational envelope with the external screw groove removed.
    RemainingStock,
    /// The part of the swept groove cutter inside the rotational envelope.
    RemovedMaterial,
}

/// A regular analytic partition was either outside the supported
/// arrangement family, or failed one of its native construction checks.
#[derive(Clone, Debug, Eq, PartialEq, thiserror::Error)]
pub enum ScrewStockError {
    /// The finite profiles, motion, or their intersection are not regular
    /// members of the supported external screw/rotational stock family.
    #[error("unsupported or nonregular screw/stock meridian domain")]
    UnsupportedDomain,
    /// A valid local screw arrangement did not match the host's finite boundary.
    #[error("screw stock host mismatch: {0}")]
    HostMismatch(String),
    /// Exact geometry or shared topology could not be constructed.
    #[error("screw stock arrangement failed at {0}")]
    Arrangement(&'static str),
}

/// Construct a complete native boundary of a bounded external screw cut.
///
/// The stock is a concave piecewise-linear coaxial envelope. Both the stock
/// and the cutter are supplied as editable meridian geometry, with the
/// latter open at the common maximum stock radius. The missing closure is
/// outside the stock. Supports either sweep direction and arbitrary
/// signed finite travel, independently of the world frame.
///
/// The complete finite cutter must miss the axial end caps, its turns
/// must be disjoint, and the stock arrangement must be regular. No source
/// B-rep, sampled trim, or inherited source topology is used.
///
/// # Errors
/// Returns an error for an unsupported/nonregular arrangement or if the
/// generated native topology does not form a closed solid.
pub fn rational_screw_stock_partition(
    motion: RationalScrewMotion,
    radial_direction: Vector3,
    groove_meridian: &[[f64; 2]],
    stock_meridian: &[[f64; 2]],
    partition: ScrewStockPartition,
) -> Result<Solid, ScrewStockError> {
    let domain = domain::Domain::new(motion, radial_direction, groove_meridian, stock_meridian)
        .ok_or(ScrewStockError::UnsupportedDomain)?;
    topology::construct(&domain, partition == ScrewStockPartition::RemovedMaterial)
}

/// Construct a regularized screw/stock intersection or difference.
///
/// Clip the actual closed cutter meridian at the stock's maximum radius. The
/// discarded outer portion must be one connected exterior path. This
/// accepts arbitrary linear cutter closures, not a particular recovery
/// tool representation.
///
/// # Errors
/// Invalid or unsupported closed profiles and failed native construction
/// are returned separately.
pub fn rational_screw_stock_boolean(
    motion: RationalScrewMotion,
    radial_direction: Vector3,
    cutter_meridian: &[[f64; 2]],
    stock_meridian: &[[f64; 2]],
    partition: ScrewStockPartition,
) -> Result<Solid, ScrewStockError> {
    let domain = clipped_domain(motion, radial_direction, cutter_meridian, stock_meridian)?;
    topology::construct(&domain, partition == ScrewStockPartition::RemovedMaterial)
}

/// Apply a clipped screw cutter to an existing native body.
///
/// Replace only its complete matching outer rotational bands. The remainder of the
/// boundary is retained, including any bore, end features, or other material
/// proved disjoint from the cutter. No source-specific topology is required.
/// # Errors
/// Refuses a nonregular arrangement, incomplete stock coverage, or another
/// host boundary that cannot be separated from the cut volume.
pub fn rational_screw_stock_cut_host(
    solid: &Solid,
    motion: RationalScrewMotion,
    radial_direction: Vector3,
    cutter_meridian: &[[f64; 2]],
    stock_meridian: &[[f64; 2]],
) -> Result<Solid, ScrewStockError> {
    let mut domain = clipped_domain(motion, radial_direction, cutter_meridian, stock_meridian)?;
    host::apply(solid, &mut domain)
}

fn clipped_domain(
    motion: RationalScrewMotion,
    radial_direction: Vector3,
    cutter_meridian: &[[f64; 2]],
    stock_meridian: &[[f64; 2]],
) -> Result<domain::Domain, ScrewStockError> {
    use monstertruck_geometry::prelude::KERNEL_EPSILON;
    use monstertruck_planar::predicates::polygon_sign;
    use robust::Coord;

    polygon_sign(cutter_meridian, |[x, y]| Coord { x, y })
        .ok_or(ScrewStockError::UnsupportedDomain)?;
    if cutter_meridian.iter().any(|p| p[0] <= KERNEL_EPSILON) {
        return Err(ScrewStockError::UnsupportedDomain);
    }
    let low = cutter_meridian
        .iter()
        .map(|p| p[1])
        .fold(f64::INFINITY, f64::min);
    let high = cutter_meridian
        .iter()
        .map(|p| p[1])
        .fold(f64::NEG_INFINITY, f64::max);
    if motion.angle_rad().abs() >= std::f64::consts::TAU
        && high - low + KERNEL_EPSILON
            >= 2.0f64.mul_add(-motion.max_axial_deviation_mm(), motion.pitch_mm().abs())
    {
        return Err(ScrewStockError::UnsupportedDomain);
    }
    let mouth = stock_meridian
        .iter()
        .map(|p| p[0])
        .reduce(f64::max)
        .ok_or(ScrewStockError::UnsupportedDomain)?;
    let inside = |p: [f64; 2]| p[0] < mouth - KERNEL_EPSILON;
    let n = cutter_meridian.len();
    let starts = (0..n)
        .filter(|&i| inside(cutter_meridian[i]) && !inside(cutter_meridian[(i + n - 1) % n]))
        .collect::<Vec<_>>();
    let [start] = starts.as_slice() else {
        return Err(ScrewStockError::UnsupportedDomain);
    };
    let boundary = |outer: [f64; 2], inner: [f64; 2]| {
        if (outer[0] - mouth).abs() <= KERNEL_EPSILON {
            [mouth, outer[1]]
        } else {
            let t = (mouth - outer[0]) / (inner[0] - outer[0]);
            [mouth, (inner[1] - outer[1]).mul_add(t, outer[1])]
        }
    };
    let mut section = vec![boundary(
        cutter_meridian[(start + n - 1) % n],
        cutter_meridian[*start],
    )];
    let mut i = *start;
    while inside(cutter_meridian[i]) {
        section.push(cutter_meridian[i]);
        i = (i + 1) % n;
    }
    section.push(boundary(
        cutter_meridian[i],
        cutter_meridian[(i + n - 1) % n],
    ));
    domain::Domain::new(motion, radial_direction, &section, stock_meridian)
        .ok_or(ScrewStockError::UnsupportedDomain)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Surface;
    use monstertruck_geometry::prelude::*;

    #[test]
    fn exact_screw_stock_partitions_conical_terminations_and_cylinder() -> anyhow::Result<()> {
        let section = [
            [3.1, 8.454_748_58],
            [2.666_987_3, 8.704_748_58],
            [2.666_987_3, 8.904_748_58],
            [3.1, 9.154_748_58],
        ];
        let stock = [
            [2.65, 4.4],
            [3.1, 4.85],
            [3.1, 8.154_748_58],
            [2.65, 8.604_748_58],
        ];
        for angle in [-6.25 * std::f64::consts::TAU, 6.25 * std::f64::consts::TAU] {
            let motion =
                RationalScrewMotion::new(Point3::origin(), Vector3::unit_z(), angle, -5.0, 50)
                    .ok_or_else(|| anyhow::anyhow!("screw"))?;
            let radial = Vector3::unit_x();
            let domain = domain::Domain::new(motion, radial, &section, &stock)
                .ok_or_else(|| anyhow::anyhow!("finite regular screw domain"))?;
            assert_eq!(domain.rails.iter().flatten().count(), 2);
            assert!(domain.cuts.iter().any(|c| c.band == 0));
            assert!(domain.cuts.iter().any(|c| c.band == 1));
            assert!(domain.cuts.iter().any(|c| c.band == 2));
            for partition in [
                ScrewStockPartition::RemainingStock,
                ScrewStockPartition::RemovedMaterial,
            ] {
                let result =
                    rational_screw_stock_partition(motion, radial, &section, &stock, partition)
                        .map_err(|error| {
                            anyhow::anyhow!("closed exact {partition:?} for {angle}: {error}")
                        })?;
                let [shell] = result.boundaries().as_slice() else {
                    anyhow::bail!("one shell required");
                };
                shell.check_solid_boundary()?;
                let expected_faces = if partition == ScrewStockPartition::RemainingStock {
                    84
                } else {
                    83
                };
                assert_eq!(
                    shell.len(),
                    expected_faces,
                    "independently predicted polar arrangement"
                );

                assert_eq!(
                    shell
                        .iter()
                        .filter(|face| matches!(face.surface(), Surface::NurbsSurface(_)))
                        .count(),
                    3
                );
                let caps = shell
                    .iter()
                    .filter(|face| matches!(face.surface(), Surface::Plane(_)))
                    .count();
                assert_eq!(
                    caps,
                    if partition == ScrewStockPartition::RemainingStock {
                        2
                    } else {
                        0
                    }
                );
                assert!(shell.edge_iter().all(|edge| edge.is_geometric_consistent()));
            }
        }
        Ok(())
    }

    #[test]
    fn screw_stock_refuses_overlapping_turns_and_caps() {
        let stock = [[1.5, 0.0], [3.0, 1.0], [3.0, 4.0], [1.5, 5.0]];
        let motion = RationalScrewMotion::new(
            Point3::origin(),
            Vector3::unit_z(),
            4.0 * std::f64::consts::TAU,
            4.0,
            16,
        )
        .unwrap();
        let overlapping = [[3.0, -0.5], [2.0, -0.25], [2.0, 0.75], [3.0, 1.0]];
        assert!(
            rational_screw_stock_partition(
                motion,
                Vector3::unit_x(),
                &overlapping,
                &stock,
                ScrewStockPartition::RemainingStock
            )
            .is_err()
        );
        let cap_intersection = [[3.0, 1.0], [2.5, 1.2], [3.0, 1.4]];
        assert!(
            rational_screw_stock_partition(
                motion,
                Vector3::unit_x(),
                &cap_intersection,
                &stock,
                ScrewStockPartition::RemainingStock
            )
            .is_err()
        );
    }
}
