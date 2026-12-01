use anyhow::{Result, bail};
use monstertruck_io::step::save::source_text::{write_entity, write_param, write_record};
use step_p21::ast::Exchange;

pub fn require_supported_sections(exchange: &Exchange) -> Result<()> {
    if !exchange.anchor.is_empty()
        || !exchange.reference.is_empty()
        || !exchange.signature.is_empty()
    {
        bail!("ANCHOR/REFERENCE/SIGNATURE sections are not yet supported");
    }
    Ok(())
}

///
/// # Errors
/// Returns an error if the exchange structure contains data that cannot be serialized as supported STEP text.
pub fn write_exchange(exchange: &Exchange) -> Result<String> {
    require_supported_sections(exchange)?;

    let mut out = String::with_capacity(
        exchange
            .data
            .iter()
            .map(|d| d.entities.len())
            .sum::<usize>()
            * 48,
    );
    out.push_str("ISO-10303-21;\nHEADER;\n");
    for record in &exchange.header {
        write_record(record, &mut out);
        out.push_str(";\n");
    }
    out.push_str("ENDSEC;\n");

    for section in &exchange.data {
        if section.meta.is_empty() {
            out.push_str("DATA;\n");
        } else {
            out.push_str("DATA(");
            for (i, param) in section.meta.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                write_param(param, &mut out);
            }
            out.push_str(");\n");
        }
        for entity in &section.entities {
            write_entity(entity, &mut out);
            out.push('\n');
        }
        out.push_str("ENDSEC;\n");
    }
    out.push_str("END-ISO-10303-21;\n");
    Ok(out)
}
