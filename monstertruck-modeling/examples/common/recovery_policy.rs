//! Shared explicit work policy for source-candidate recovery entrypoints.
use anyhow::{Context, Result, ensure};
use monstertruck_modeling::mesh_recovery::{NativeHybridOptions, SurfaceRegionBudget};
use std::ffi::OsString;

fn positive_limit(arg: Option<OsString>) -> Result<usize> {
    let value = arg
        .context("expected positive work limit")?
        .to_str()
        .context("non-UTF8 work limit")?
        .parse::<usize>()?;
    ensure!(value > 0, "work limits must be positive");
    Ok(value)
}

pub fn hybrid_options(
    budget: f64,
    args: &mut impl Iterator<Item = OsString>,
) -> Result<NativeHybridOptions> {
    ensure!(
        budget.is_finite() && budget > 0.0,
        "positive finite source budget required"
    );
    let options = NativeHybridOptions {
        budget: SurfaceRegionBudget {
            vertex: budget,
            chord: budget,
        },
        max_released_polygons: positive_limit(args.next())?,
        max_states_per_component: positive_limit(args.next())?,
        max_trials_per_component: positive_limit(args.next())?,
        simplify_planar_fans: true,
    };
    ensure!(
        args.next().is_none(),
        "unexpected recovery work policy arguments"
    );
    Ok(options)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hybrid_policy_keeps_geometric_budget_independent_of_work_limits() -> Result<()> {
        let options = hybrid_options(
            0.125,
            &mut ["4096", "32768", "64"].map(OsString::from).into_iter(),
        )?;
        assert_eq!(options.budget.vertex, 0.125);
        assert_eq!(options.budget.chord, 0.125);
        assert_eq!(options.max_released_polygons, 4096);
        assert_eq!(options.max_states_per_component, 32768);
        assert_eq!(options.max_trials_per_component, 64);
        for values in [
            ["0", "32768", "64"],
            ["4096", "0", "64"],
            ["4096", "32768", "0"],
        ] {
            assert!(hybrid_options(0.125, &mut values.map(OsString::from).into_iter()).is_err());
        }
        assert!(
            hybrid_options(
                0.125,
                &mut ["4096", "32768"].map(OsString::from).into_iter()
            )
            .is_err()
        );
        assert!(
            hybrid_options(
                0.125,
                &mut ["4096", "32768", "64", "1"].map(OsString::from).into_iter()
            )
            .is_err()
        );
        assert!(
            hybrid_options(
                f64::NAN,
                &mut ["4096", "32768", "64"].map(OsString::from).into_iter()
            )
            .is_err()
        );
        Ok(())
    }
}
