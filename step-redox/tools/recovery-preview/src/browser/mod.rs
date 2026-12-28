//! Shared browser application primitives. No embedded or handwritten JS.
mod report;
use js_sys::{Array, Function, Object, Reflect};
use monstertruck_inspection_model::browser::listener::Listener;
use monstertruck_inspection_model::browser::{InspectionView, element};
pub use report::VisualReports;
use serde::Serialize;
use serde_json::Value;
use std::rc::Rc;
use wasm_bindgen::{JsCast, JsValue, closure::Closure, prelude::wasm_bindgen};
use web_sys::Event;
use web_sys::{
    Blob, BlobPropertyBag, Document, Element, File, HtmlAnchorElement, HtmlElement,
    HtmlInputElement, HtmlSelectElement, Url, Window,
};

pub type Result<T = ()> = std::result::Result<T, JsValue>;

#[wasm_bindgen(raw_module = "./pkg/viewport/yarugc_inspection_web.js")]
extern "C" {
    #[wasm_bindgen(thread_local_v2, js_name = default)]
    static RENDERER_INIT: Function;
    #[wasm_bindgen(thread_local_v2, js_name = InspectionHost)]
    static RENDERER_HOST: Function;
}

pub fn error(cause: impl std::fmt::Display) -> JsValue { JsValue::from_str(&cause.to_string()) }
pub fn error_text(cause: &JsValue) -> String {
    cause
        .as_string()
        .or_else(|| {
            Reflect::get(cause, &JsValue::from_str("message"))
                .ok()?
                .as_string()
        })
        .unwrap_or_else(|| format!("{cause:?}"))
}
pub fn log(cause: JsValue) { web_sys::console::error_1(&cause); }
pub fn encode(value: &impl Serialize) -> Result<JsValue> {
    js_sys::JSON::parse(&serde_json::to_string(value).map_err(error)?)
}
pub fn decode(value: &JsValue) -> Result<Value> {
    serde_json::from_str(
        &js_sys::JSON::stringify(value)?
            .as_string()
            .ok_or_else(|| error("Expected JSON"))?,
    )
    .map_err(error)
}
pub fn set(object: &JsValue, key: &str, value: &JsValue) -> Result {
    if Reflect::set(object, &JsValue::from_str(key), value)? {
        Ok(())
    } else {
        Err(error(format!("Cannot set {key}")))
    }
}
pub fn get(object: &JsValue, key: &str) -> Result<JsValue> {
    Reflect::get(object, &JsValue::from_str(key))
}
pub fn callback(f: impl FnMut(JsValue) + 'static) -> Function {
    Closure::wrap(Box::new(f) as Box<dyn FnMut(JsValue)>)
        .into_js_value()
        .unchecked_into()
}
pub fn callback2(f: impl FnMut(JsValue, JsValue) + 'static) -> Function {
    Closure::wrap(Box::new(f) as Box<dyn FnMut(JsValue, JsValue)>)
        .into_js_value()
        .unchecked_into()
}

#[derive(Clone)]
pub struct Dom {
    pub window: Window,
    pub doc: Document,
}
impl Dom {
    pub fn new() -> Result<Self> {
        let window = web_sys::window().ok_or_else(|| error("Missing browser window"))?;
        let doc = window
            .document()
            .ok_or_else(|| error("Missing browser document"))?;
        Ok(Self { window, doc })
    }
    pub fn node(&self, id: &str) -> Result<Element> {
        self.doc
            .get_element_by_id(id)
            .ok_or_else(|| error(format!("Missing element {id}")))
    }
    pub fn typed<T: JsCast>(&self, id: &str) -> Result<T> {
        self.node(id)?
            .dyn_into()
            .map_err(|_| error(format!("Wrong element type: {id}")))
    }
    pub fn text(&self, id: &str, text: &str) -> Result {
        self.node(id)?.set_text_content(Some(text));
        Ok(())
    }
    pub fn clear(&self, id: &str) -> Result {
        self.node(id)?.set_text_content(None);
        Ok(())
    }
    pub fn hide(&self, id: &str, hidden: bool) -> Result {
        self.typed::<HtmlElement>(id)?.set_hidden(hidden);
        Ok(())
    }
    pub fn disable(&self, id: &str, disabled: bool) -> Result {
        self.node(id)?
            .toggle_attribute_with_force("disabled", disabled)?;
        Ok(())
    }
    pub fn value(&self, id: &str) -> Result<String> {
        let node = self.node(id)?;
        if let Some(input) = node.dyn_ref::<HtmlInputElement>() {
            Ok(input.value())
        } else if let Some(select) = node.dyn_ref::<HtmlSelectElement>() {
            Ok(select.value())
        } else {
            Err(error(format!("Not a value control: {id}")))
        }
    }
    pub fn set_value(&self, id: &str, value: &str) -> Result {
        let node = self.node(id)?;
        if let Some(input) = node.dyn_ref::<HtmlInputElement>() {
            input.set_value(value);
        } else if let Some(select) = node.dyn_ref::<HtmlSelectElement>() {
            select.set_value(value);
        } else {
            return Err(error(format!("Not a value control: {id}")));
        }
        Ok(())
    }
    pub fn number(&self, id: &str) -> Result<f64> {
        Ok(self.value(id)?.parse().unwrap_or(f64::NAN))
    }
    pub fn checked(&self, id: &str) -> Result<bool> {
        Ok(self.typed::<HtmlInputElement>(id)?.checked())
    }
    pub fn el(&self, tag: &str, class: &str, text: Option<&str>) -> Result<Element> {
        element(&self.doc, tag, class, text)
    }
    pub fn append(&self, parent: &Element, tag: &str, class: &str, text: &str) -> Result<Element> {
        let node = self.el(tag, class, Some(text))?;
        parent.append_child(&node)?;
        Ok(node)
    }
    pub fn metric(&self, parent: &Element, label: &str, value: &str) -> Result {
        let row = self.append(parent, "div", "metric", "")?;
        self.append(&row, "small", "", label)?;
        self.append(&row, "strong", "", value)?;
        Ok(())
    }
    pub fn status(&self, panel: u32, state: &str, label: &str) -> Result {
        let node = self.node(&format!("status{panel}"))?;
        node.set_attribute("data-state", state)?;
        node.set_text_content(Some(label));
        Ok(())
    }
    pub fn download(&self, filename: &str, report: &Value) -> Result {
        let parts = Array::of1(&JsValue::from_str(
            &(serde_json::to_string_pretty(report).map_err(error)? + "\n"),
        ));
        let options = BlobPropertyBag::new();
        options.set_type("application/json");
        let blob = Blob::new_with_str_sequence_and_options(&parts, &options)?;
        self.download_blob(filename, &blob)
    }

    fn download_blob(&self, filename: &str, blob: &Blob) -> Result {
        let link: HtmlAnchorElement = self.doc.create_element("a")?.dyn_into()?;
        let body = self.doc.body().ok_or_else(|| error("Missing body"))?;
        let url = Url::create_object_url_with_blob(blob)?;
        link.set_href(&url);
        link.set_download(filename);
        if let Err(cause) = body.append_child(&link) {
            let _ = Url::revoke_object_url(&url);
            return Err(cause);
        }
        link.click();
        link.remove();
        let revoke_url = url.clone();
        let revoke = Closure::once_into_js(move || {
            let _ = Url::revoke_object_url(&revoke_url);
        });
        if let Err(cause) = self
            .window
            .set_timeout_with_callback_and_timeout_and_arguments_0(revoke.unchecked_ref(), 1000)
        {
            let _ = Url::revoke_object_url(&url);
            log(cause);
        }
        Ok(())
    }
    pub fn view(&self, panels: Value, callbacks: &[(&str, Function)]) -> Result<InspectionView> {
        let config: JsValue = Object::new().into();
        for (key, id) in [
            ("canvas", "canvas"),
            ("viewport", "viewport"),
            ("viewTabs", "viewTabs"),
            ("paneHeads", "paneHeads"),
            ("paneOverlay", "paneOverlay"),
            ("stats", "stats"),
            ("wire", "wire"),
            ("fit", "fit"),
            ("settingsButton", "graphicsSettings"),
            ("clear", "clear"),
            ("zoomIn", "zoomIn"),
            ("zoomOut", "zoomOut"),
        ] {
            if let Some(node) = self.doc.get_element_by_id(id) {
                set(&config, key, node.as_ref())?;
            }
        }
        set(&config, "panels", &encode(&panels)?)?;
        for (key, cb) in callbacks {
            set(&config, key, cb.as_ref())?;
        }
        InspectionView::new(
            config,
            RENDERER_INIT.with(Clone::clone),
            RENDERER_HOST.with(Clone::clone),
        )
    }
}
fn host_call(host: &JsValue, name: &str, args: &[JsValue]) -> Result<JsValue> {
    let method: Function = get(host, name)?.dyn_into()?;
    let params = Array::new();
    for arg in args {
        params.push(arg);
    }
    method.apply(host, &params)
}

pub fn renderer_call(view: &InspectionView, name: &str, args: &[JsValue]) -> Result {
    let renderer = view.renderer()?;
    if !renderer.is_null() && !renderer.is_undefined() {
        host_call(&renderer, name, args)?;
    }
    Ok(())
}
pub fn strval(value: &Value) -> String {
    match value {
        Value::Null => "—".into(),
        Value::String(s) => s.clone(),
        _ => value.to_string(),
    }
}
pub fn num(value: &Value) -> String {
    value.as_f64().map_or_else(
        || "—".into(),
        |n| {
            format!("{n:.2}")
                .trim_end_matches('0')
                .trim_end_matches('.')
                .to_owned()
        },
    )
}
pub fn precise(value: &Value) -> String {
    value
        .as_f64()
        .map_or_else(|| "—".into(), |n| precise_number(n))
}
pub fn precise_number(n: f64) -> String {
    if n == 0.0 {
        return "0.000".into();
    }
    let exponent = n.abs().log10().floor();
    if !exponent.is_finite() || !(-6.0..4.0).contains(&exponent) {
        format!("{n:.3e}")
    } else {
        let digits = (3.0 - exponent) as usize;
        format!("{n:.digits$}")
    }
}
pub fn text_file(name: &str, text: &str) -> Result<File> {
    File::new_with_str_sequence(&Array::of1(&JsValue::from_str(text)), name)
}

/// Common lifecycle, event subscription, and error handling for both inspection pages.
pub trait BrowserApp: Sized + 'static {
    fn dom(&self) -> &Dom;
    fn view_slot(&self) -> &std::cell::OnceCell<InspectionView>;
    fn listeners(
        &self,
    ) -> &std::cell::RefCell<Vec<monstertruck_inspection_model::browser::listener::Listener>>;
    fn view(&self) -> Result<&InspectionView> {
        self.view_slot()
            .get()
            .ok_or_else(|| error("Viewport not initialized"))
    }
    fn activity(&self, message: &str) {
        if let Err(cause) = self.dom().text("activity", message) {
            log(cause);
        }
    }
    fn fail(&self, cause: JsValue) {
        self.activity(&error_text(&cause));
        log(cause);
    }
    fn action(self: &Rc<Self>, f: impl Fn(&Rc<Self>, JsValue) -> Result + 'static) -> Function {
        let weak = Rc::downgrade(self);
        callback(move |value| {
            if let Some(app) = weak.upgrade()
                && let Err(cause) = f(&app, value)
            {
                app.fail(cause);
            }
        })
    }
    fn bind_file_drop(
        self: &Rc<Self>,
        mode: &str,
        open: impl Fn(&Rc<Self>, File) -> Result + 'static,
    ) -> Result {
        let owner = Rc::downgrade(self);
        let feedback = Rc::downgrade(self);
        monstertruck_inspection_model::browser::install_file_drop(
            mode,
            self.dom().typed("file")?,
            move |file| {
                let app = owner
                    .upgrade()
                    .ok_or_else(|| error("Retired application"))?;
                open(&app, file)
            },
            move |message| {
                if let Some(app) = feedback.upgrade() {
                    app.activity(message);
                }
            },
        )
    }
    fn listen(
        self: &Rc<Self>,
        id: &str,
        name: &'static str,
        f: impl Fn(&Rc<Self>, Event) -> Result + 'static,
    ) -> Result {
        let weak = Rc::downgrade(self);
        let listener = Listener::bind(self.dom().node(id)?.as_ref(), name, move |event| {
            if let Some(app) = weak.upgrade()
                && let Err(cause) = f(&app, event)
            {
                app.fail(cause);
            }
        })?;
        self.listeners().borrow_mut().push(listener);
        Ok(())
    }
}
