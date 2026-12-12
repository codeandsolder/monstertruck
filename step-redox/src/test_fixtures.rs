//! Shared authored specimens and explicit source corruptions for regression tests.
use anyhow::{Context, Result, ensure};
use monstertruck_io::step::load::ParsedStepSource;
use step_p21::ast::{Exchange, Parameter};

pub const BATCHED_SPLINE_RELIEFS: &[u8] =
    include_bytes!("../validation/fixtures/synthetic_batched_spline_reliefs.step");

/// Flip only the selected strip's face sense, leaving its complete oriented
/// trim, carrier geometry and topology unchanged.
pub fn contradictory_strip_senses(count: usize) -> Result<(Exchange, Vec<u64>)> {
    let mut source = ParsedStepSource::parse(BATCHED_SPLINE_RELIEFS)?.exchange;
    let [section] = source.data.as_mut_slice() else {
        anyhow::bail!("expected one authored DATA section");
    };
    let entities = &mut section.entities;
    let ids = crate::brep::manifold_solid_ids(entities);
    let &[solid] = ids.as_slice() else {
        anyhow::bail!("expected one authored solid");
    };
    let index = crate::step_graph::build_index(entities);
    let mut strips = crate::brep::strict_closed_shell_faces(solid, entities, &index)
        .map_err(anyhow::Error::msg)?
        .into_iter()
        .filter(|&face| {
            crate::brep::face_surface(face, entities, &index)
                .and_then(|surface| crate::step_graph::simple_record(&entities[index[&surface]]))
                .is_some_and(|record| record.name == "B_SPLINE_SURFACE_WITH_KNOTS")
        })
        .collect::<Vec<_>>();
    strips.sort_unstable();
    ensure!(
        count > 0 && strips.len() == 13 && count <= strips.len(),
        "invalid strip corruption count"
    );
    strips.truncate(count);
    for &face in &strips {
        let record = crate::step_graph::simple_record_mut(&mut entities[index[&face]])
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
