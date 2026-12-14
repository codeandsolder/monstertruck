use anyhow::{Result, bail};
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

    Ok(step_p21::text::write_exchange(exchange)?)
}
