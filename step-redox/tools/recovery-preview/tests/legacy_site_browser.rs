//! Run the remaining application-level assertions in the generated browser runner.
//! The script is a test-only static module during migration, not a second runner.
#![cfg(target_arch = "wasm32")]

use js_sys::{Date, Promise};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use wasm_bindgen_futures::JsFuture;
use wasm_bindgen_test::{wasm_bindgen_test, wasm_bindgen_test_configure};
use web_sys::{HtmlScriptElement, Window};

wasm_bindgen_test_configure!(run_in_browser);

fn error(message: &str) -> JsValue { JsValue::from_str(message) }

async fn delay(window: &Window) -> Result<(), JsValue> {
    let promise = Promise::new(&mut |resolve, reject| {
        let callback = Closure::once_into_js(move || {
            let _ = resolve.call0(&JsValue::UNDEFINED);
        });
        if let Err(cause) = window
            .set_timeout_with_callback_and_timeout_and_arguments_0(callback.unchecked_ref(), 50)
        {
            let _ = reject.call1(&JsValue::UNDEFINED, &cause);
        }
    });
    JsFuture::from(promise).await?;
    Ok(())
}

#[wasm_bindgen_test]
async fn remaining_website_contract() -> Result<(), JsValue> {
    let window = web_sys::window().ok_or_else(|| error("missing window"))?;
    let document = window.document().ok_or_else(|| error("missing document"))?;
    let root = document
        .document_element()
        .ok_or_else(|| error("missing document root"))?;
    let script: HtmlScriptElement = document.create_element("script")?.unchecked_into();
    script.set_type("module");
    script.set_src("/test-browser.mjs");
    document
        .body()
        .ok_or_else(|| error("missing document body"))?
        .append_child(&script)?;
    let deadline = Date::now() + 240_000.;
    loop {
        match root.get_attribute("data-legacy-site-result").as_deref() {
            Some("passed") => return Ok(()),
            Some("failed") => {
                return Err(error(
                    &root
                        .get_attribute("data-legacy-site-error")
                        .unwrap_or_else(|| "website test failed".to_owned()),
                ));
            }
            _ if Date::now() > deadline => {
                return Err(error("website module failed to finish before its deadline"));
            }
            _ => delay(&window).await?,
        }
    }
}
