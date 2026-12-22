use super::error;
use js_sys::Reflect;
use serde::{Serialize, de::DeserializeOwned};
use wasm_bindgen::JsValue;

pub fn encode(value: &impl Serialize) -> Result<JsValue, JsValue> {
    js_sys::JSON::parse(&serde_json::to_string(value).map_err(error)?)
}

pub fn decode<T: DeserializeOwned>(value: &JsValue) -> Result<T, JsValue> {
    let json = js_sys::JSON::stringify(value)?
        .as_string()
        .ok_or_else(|| error("Expected worker metadata"))?;
    serde_json::from_str(&json).map_err(error)
}

pub fn field(value: &JsValue, key: &str) -> Result<JsValue, JsValue> {
    Reflect::get(value, &JsValue::from_str(key))
}

pub(super) fn set(value: &JsValue, key: &str, data: &JsValue) -> Result<(), JsValue> {
    if Reflect::set(value, &JsValue::from_str(key), data)? {
        Ok(())
    } else {
        Err(error("Cannot set worker message field"))
    }
}

pub(super) fn error_text(value: &JsValue) -> String {
    value
        .as_string()
        .or_else(|| field(value, "message").ok()?.as_string())
        .unwrap_or_else(|| format!("{value:?}"))
}
