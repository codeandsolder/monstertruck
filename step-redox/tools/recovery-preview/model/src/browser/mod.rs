//! Retained browser presentation shared by both inspection applications.
mod file_drop;
mod handoff;
pub mod listener;
mod sketch;
mod viewport;
mod virtual_rows;
mod wire;
pub mod worker;

pub use file_drop::install_file_drop;
pub use sketch::{profile_sketches_for_node, render_profile_sketches};
pub use viewport::InspectionView;
pub use virtual_rows::VirtualRows;

use wasm_bindgen::JsValue;
use web_sys::{Document, Element};

fn error(message: impl std::fmt::Display) -> JsValue { JsValue::from_str(&message.to_string()) }

fn document() -> Result<Document, JsValue> {
    web_sys::window()
        .and_then(|window| window.document())
        .ok_or_else(|| error("Document unavailable"))
}

pub fn element(
    doc: &Document,
    tag: &str,
    class: &str,
    text: Option<&str>,
) -> Result<Element, JsValue> {
    let node = doc.create_element(tag)?;
    node.set_class_name(class);
    node.set_text_content(text);
    Ok(node)
}

pub fn svg(doc: &Document, tag: &str, attributes: &[(&str, &str)]) -> Result<Element, JsValue> {
    let node = doc.create_element_ns(Some("http://www.w3.org/2000/svg"), tag)?;
    for (name, value) in attributes {
        node.set_attribute(name, value)?;
    }
    Ok(node)
}
