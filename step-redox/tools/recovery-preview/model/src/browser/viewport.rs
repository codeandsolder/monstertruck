//! Shared chrome for the retained Yarugc inspection canvas. All rendering,
//! GPU lifetime, navigation and settings remain owned by InspectionHost.
use js_sys::{Array, Float32Array, Function, Promise, Reflect};
use serde::Deserialize;
use serde_json::json;
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};
use wasm_bindgen::{JsCast, JsValue, closure::Closure, prelude::wasm_bindgen};
use wasm_bindgen_futures::{JsFuture, spawn_local};
use web_sys::{
    Document, Element, Event, EventTarget, FocusOptions, HtmlButtonElement, HtmlElement, Window,
};

use super::{
    element, error,
    listener::Listener,
    wire::{decode, encode, error_text, field},
};

const SETTINGS_KEY: &str = "monstertruck.viewport.settings.v1";

fn call(target: &JsValue, name: &str, args: &[JsValue]) -> Result<JsValue, JsValue> {
    let method: Function = field(target, name)?.dyn_into()?;
    let array = Array::new();
    for arg in args {
        array.push(arg);
    }
    method.apply(target, &array)
}

fn required<T: JsCast>(config: &JsValue, key: &str) -> Result<T, JsValue> {
    field(config, key)?
        .dyn_into()
        .map_err(|_| error(format!("Missing or invalid viewport {key}")))
}

fn optional<T: JsCast>(config: &JsValue, key: &str) -> Result<Option<T>, JsValue> {
    let value = field(config, key)?;
    if value.is_null() || value.is_undefined() {
        Ok(None)
    } else {
        value
            .dyn_into()
            .map(Some)
            .map_err(|_| error(format!("Invalid viewport {key}")))
    }
}

#[derive(Deserialize)]
struct Panel {
    title: String,
    subtitle: String,
    #[serde(rename = "subtitleId")]
    subtitle_id: Option<String>,
}

struct Chrome {
    canvas: HtmlElement,
    viewport: Element,
    view_tabs: Element,
    heads: Element,
    overlay: Element,
    stats: Element,
    wire: HtmlElement,
    fit: HtmlElement,
    settings: HtmlButtonElement,
    clear: HtmlElement,
    zoom_in: Option<HtmlElement>,
    zoom_out: Option<HtmlElement>,
}

struct State {
    browser: Window,
    chrome: Chrome,
    callbacks: JsValue,
    host: RefCell<Option<JsValue>>,
    active: Cell<i32>,
    last_extent: Cell<Option<f64>>,
    failure: RefCell<Option<String>>,
    resolve: RefCell<Option<Function>>,
    host_events: RefCell<Option<Closure<dyn FnMut(String, JsValue)>>>,
    listeners: RefCell<Vec<Listener>>,
}

fn children(element: &Element) -> impl Iterator<Item = Element> + use<> {
    let children = element.children();
    (0..children.length()).filter_map(move |index| children.item(index))
}

fn render_heads(doc: &Document, root: &Element, panels: &[Panel]) -> Result<(), JsValue> {
    root.set_text_content(None);
    for (index, panel) in panels.iter().enumerate() {
        let row = element(doc, "div", "", None)?;
        row.set_attribute("data-panel", &index.to_string())?;
        let color = ["source", "native", "mesh"]
            .get(index)
            .copied()
            .unwrap_or("source");
        row.append_child(element(doc, "i", &format!("swatch {color}"), None)?.as_ref())?;
        let label = element(doc, "div", "", None)?;
        label.append_child(element(doc, "strong", "", Some(&panel.title))?.as_ref())?;
        let description = element(doc, "small", "", Some(&panel.subtitle))?;
        if let Some(id) = &panel.subtitle_id {
            description.set_id(id);
        }
        label.append_child(&description)?;
        row.append_child(&label)?;
        let status = element(doc, "span", "status", Some("Idle"))?;
        status.set_id(&format!("status{index}"));
        row.append_child(&status)?;
        root.append_child(&row)?;
    }
    Ok(())
}

impl State {
    fn host(&self) -> Option<JsValue> { self.host.borrow().clone() }

    fn renderer(&self) -> Result<Option<JsValue>, JsValue> {
        let Some(host) = self.host() else {
            return Ok(None);
        };
        Ok((call(&host, "gpu_ready", &[])?.as_bool() == Some(true)).then_some(host))
    }

    fn invoke(&self, name: &str, args: &[JsValue]) -> Result<Option<JsValue>, JsValue> {
        self.host().map(|host| call(&host, name, args)).transpose()
    }

    fn callback(&self, name: &str, args: &[JsValue]) -> Result<(), JsValue> {
        if let Some(callback) = optional::<Function>(&self.callbacks, name)? {
            let array = Array::new();
            for value in args {
                array.push(value);
            }
            callback.apply(&JsValue::UNDEFINED, &array)?;
        }
        Ok(())
    }

    fn set_view(&self, active: i32) -> Result<(), JsValue> {
        self.invoke("set_view", &[JsValue::from(active)])?;
        self.active.set(active);
        for container in [&self.chrome.heads, &self.chrome.overlay, &self.chrome.stats] {
            container
                .class_list()
                .toggle_with_force("single", active >= 0)?;
            for node in children(container) {
                let panel = node
                    .get_attribute("data-panel")
                    .and_then(|value| value.parse::<i32>().ok());
                if let Some(html) = node.dyn_ref::<HtmlElement>() {
                    html.set_hidden(active >= 0 && panel != Some(active));
                }
            }
        }
        for button in children(&self.chrome.view_tabs) {
            let selected = button
                .get_attribute("data-view")
                .and_then(|value| value.parse::<i32>().ok())
                == Some(active);
            button.class_list().toggle_with_force("active", selected)?;
        }
        Ok(())
    }

    fn modal(&self, open: bool) -> Result<(), JsValue> {
        self.chrome
            .viewport
            .class_list()
            .toggle_with_force("graphics-settings-open", open)?;
        self.chrome
            .settings
            .set_attribute("aria-pressed", if open { "true" } else { "false" })?;
        if !open {
            let options = FocusOptions::new();
            options.set_prevent_scroll(true);
            self.chrome.settings.focus_with_options(&options)?;
        }
        Ok(())
    }

    fn finish_ready(&self) {
        let resolver = self.resolve.take();
        if let Some(resolve) = resolver
            && let Err(cause) = resolve.call0(&JsValue::UNDEFINED)
        {
            web_sys::console::error_1(&cause);
        }
    }

    fn unavailable(&self, message: &str) -> Result<(), JsValue> {
        {
            let mut failure = self.failure.borrow_mut();
            if failure.is_some() {
                return Ok(());
            }
            *failure = Some(message.to_owned());
        }
        self.chrome.settings.set_disabled(true);
        self.callback("onUnavailable", &[JsValue::from_str(message)])
    }

    fn action(&self, action: &str) -> Result<(), JsValue> {
        match action {
            "fit" => self.chrome.fit.click(),
            "wire" => self.chrome.wire.click(),
            "clear" => self.chrome.clear.click(),
            "compare" => self.set_view(-1)?,
            "source" => self.set_view(0)?,
            "native" => self.set_view(1)?,
            "mesh" => self.set_view(2)?,
            _ => {}
        }
        Ok(())
    }

    fn event(&self, kind: &str, value: JsValue) -> Result<(), JsValue> {
        match kind {
            "ready" => {
                self.chrome.settings.set_disabled(false);
                let result = self.callback("onReady", &[self.host().unwrap_or(JsValue::NULL)]);
                self.finish_ready();
                result?;
            }
            "unavailable" => {
                let result = self.unavailable(&error_text(&value));
                self.finish_ready();
                result?;
            }
            "error" => self.callback("onError", &[value])?,
            "restored" => self.callback("onRestored", &[])?,
            "pick" => {
                let args = Array::from(&value);
                self.callback("onPick", &[args.get(0), args.get(1)])?;
            }
            "projection" => {
                let next = value.as_f64();
                if next.is_some() && self.last_extent.replace(next) != next {
                    self.callback("onProjection", &[value])?;
                }
            }
            "settings" => {
                if let Ok(Some(storage)) = self.browser.local_storage()
                    && let Some(value) = value.as_string()
                {
                    let _ = storage.set_item(SETTINGS_KEY, &value);
                }
            }
            "modal" => self.modal(value.as_bool() == Some(true))?,
            "dragging" => {
                self.chrome
                    .canvas
                    .class_list()
                    .toggle_with_force("dragging", value.as_bool() == Some(true))?;
            }
            "action" => self.action(&value.as_string().unwrap_or_default())?,
            _ => {}
        }
        Ok(())
    }

    fn listen(
        self: &Rc<Self>,
        target: &EventTarget,
        name: &'static str,
        mut callback: impl FnMut(&Self, Event) -> Result<(), JsValue> + 'static,
    ) -> Result<(), JsValue> {
        let weak = Rc::downgrade(self);
        let listener = Listener::bind(target, name, move |event| {
            if let Some(state) = weak.upgrade()
                && let Err(cause) = callback(&state, event)
            {
                if let Err(cause) =
                    state.callback("onError", &[JsValue::from_str(&error_text(&cause))])
                {
                    web_sys::console::error_1(&cause);
                }
            }
        })?;
        self.listeners.borrow_mut().push(listener);
        Ok(())
    }

    fn bind(self: &Rc<Self>) -> Result<(), JsValue> {
        self.listen(&self.chrome.view_tabs, "click", |state, event| {
            if let Some(target) = event
                .target()
                .and_then(|target| target.dyn_into::<Element>().ok())
                && let Some(button) = target.closest("[data-view]")?
                && let Some(view) = button
                    .get_attribute("data-view")
                    .and_then(|value| value.parse().ok())
            {
                state.set_view(view)?;
            }
            Ok(())
        })?;
        self.listen(&self.chrome.fit, "click", |state, _| {
            state.invoke("fit", &[])?;
            Ok(())
        })?;
        self.listen(&self.chrome.wire, "click", |state, _| {
            if let Some(host) = state.host() {
                let next = call(&host, "wireframe", &[])?.as_bool() != Some(true);
                call(&host, "set_wireframe", &[JsValue::from(next)])?;
                state
                    .chrome
                    .wire
                    .set_attribute("aria-pressed", if next { "true" } else { "false" })?;
            }
            Ok(())
        })?;
        self.listen(&self.chrome.settings, "click", |state, _| {
            if let Some(host) = state.renderer()? {
                let next = call(&host, "settings_open", &[])?.as_bool() != Some(true);
                call(&host, "set_settings_open", &[JsValue::from(next)])?;
            }
            Ok(())
        })?;
        for (button, factor) in [
            (&self.chrome.zoom_in, 1.5),
            (&self.chrome.zoom_out, 1.0 / 1.5),
        ] {
            if let Some(button) = button {
                self.listen(button, "click", move |state, _| {
                    state.invoke("zoom", &[JsValue::from_f64(factor)])?;
                    Ok(())
                })?;
            }
        }
        Ok(())
    }

    async fn initialize(self: Rc<Self>, init: Function, constructor: Function, count: usize) {
        let result = async {
            JsFuture::from(Promise::resolve(&init.call0(&JsValue::UNDEFINED)?)).await?;
            let saved = self
                .browser
                .local_storage()
                .ok()
                .flatten()
                .and_then(|storage| storage.get_item(SETTINGS_KEY).ok().flatten())
                .map_or(JsValue::UNDEFINED, |value| JsValue::from_str(&value));
            let weak = Rc::downgrade(&self);
            let events = Closure::wrap(Box::new(move |kind: String, value: JsValue| {
                if let Some(state) = weak.upgrade()
                    && let Err(cause) = state.event(&kind, value)
                {
                    web_sys::console::error_1(&cause);
                }
            }) as Box<dyn FnMut(String, JsValue)>);
            let args = Array::new();
            args.push(self.chrome.canvas.as_ref());
            args.push(&JsValue::from(u32::try_from(count).map_err(error)?));
            args.push(&saved);
            args.push(events.as_ref());
            let host = Reflect::construct(&constructor, &args)?;
            self.host_events.replace(Some(events));
            self.host.replace(Some(host.into()));
            self.set_view(self.active.get())
        }
        .await;
        if let Err(cause) = result {
            if let Err(cause) = self.unavailable(&error_text(&cause)) {
                web_sys::console::error_1(&cause);
            }
            self.finish_ready();
        }
    }
}

impl Drop for State {
    fn drop(&mut self) {
        self.listeners.get_mut().clear();
        if let Some(host) = self.host.get_mut().take() {
            let _ = call(&host, "free", &[]);
        }
    }
}

/// Retained application chrome shared by both inspectors.
#[wasm_bindgen]
pub struct InspectionView {
    state: Rc<State>,
    ready: Promise,
}

#[wasm_bindgen]
impl InspectionView {
    #[wasm_bindgen(constructor)]
    pub fn new(config: JsValue, init: Function, constructor: Function) -> Result<Self, JsValue> {
        let panels: Vec<Panel> = decode(&field(&config, "panels")?)?;
        let chrome = Chrome {
            canvas: required(&config, "canvas")?,
            viewport: required(&config, "viewport")?,
            view_tabs: required(&config, "viewTabs")?,
            heads: required(&config, "paneHeads")?,
            overlay: required(&config, "paneOverlay")?,
            stats: required(&config, "stats")?,
            wire: required(&config, "wire")?,
            fit: required(&config, "fit")?,
            settings: required(&config, "settingsButton")?,
            clear: required(&config, "clear")?,
            zoom_in: optional(&config, "zoomIn")?,
            zoom_out: optional(&config, "zoomOut")?,
        };
        let doc = chrome
            .canvas
            .owner_document()
            .ok_or_else(|| error("Missing viewport document"))?;
        let browser = doc
            .default_view()
            .ok_or_else(|| error("Missing viewport window"))?;
        render_heads(&doc, &chrome.heads, &panels)?;
        let active = if browser
            .match_media("(max-width:720px)")?
            .is_some_and(|query| query.matches())
        {
            0
        } else {
            -1
        };
        let state = Rc::new(State {
            browser,
            chrome,
            callbacks: config,
            host: RefCell::new(None),
            active: Cell::new(active),
            last_extent: Cell::new(None),
            failure: RefCell::new(None),
            resolve: RefCell::new(None),
            host_events: RefCell::new(None),
            listeners: RefCell::new(Vec::new()),
        });
        let ready = Promise::new(&mut |resolve, _| {
            state.resolve.replace(Some(resolve));
        });
        state.bind()?;
        state.set_view(active)?;
        spawn_local(Rc::clone(&state).initialize(init, constructor, panels.len()));
        Ok(Self { state, ready })
    }

    #[wasm_bindgen(getter)]
    pub fn ready(&self) -> Promise { self.ready.clone() }

    pub fn invalidate(&self) -> Result<(), JsValue> {
        self.state.invoke("invalidate", &[])?;
        Ok(())
    }

    #[wasm_bindgen(js_name = setView)]
    pub fn set_view(&self, panel: i32) -> Result<(), JsValue> { self.state.set_view(panel) }

    #[wasm_bindgen(js_name = setOrientation)]
    pub fn set_orientation(&self, rows: Float32Array) -> Result<bool, JsValue> {
        Ok(self
            .state
            .invoke("set_orientation", &[rows.into()])?
            .is_some())
    }

    #[wasm_bindgen(getter, js_name = controlsReady)]
    pub fn controls_ready(&self) -> bool { self.state.host().is_some() }

    #[wasm_bindgen(getter, js_name = projectedExtent)]
    pub fn projected_extent(&self) -> Result<JsValue, JsValue> {
        let extent = self
            .state
            .invoke("projected_extent", &[])?
            .and_then(|value| value.as_f64())
            .or(self.state.last_extent.get());
        Ok(extent.map_or(JsValue::NULL, JsValue::from_f64))
    }

    #[wasm_bindgen(getter)]
    pub fn camera(&self) -> Result<JsValue, JsValue> {
        let Some(host) = self.state.host() else {
            return Ok(JsValue::NULL);
        };
        let camera = Float32Array::new(&call(&host, "camera_state", &[])?).to_vec();
        let [yaw, pitch, zoom, pan_x, pan_y] = camera.as_slice() else {
            return Err(error("Invalid camera state"));
        };
        encode(
            &json!({"yaw":yaw, "pitch":pitch, "zoom":zoom, "pan":[pan_x,pan_y], "view":self.state.active.get(), "wireframe":call(&host, "wireframe", &[])?.as_bool().unwrap_or_default()}),
        )
    }

    #[wasm_bindgen(getter)]
    pub fn renderer(&self) -> Result<JsValue, JsValue> {
        Ok(self.state.renderer()?.unwrap_or(JsValue::NULL))
    }

    #[wasm_bindgen(getter)]
    pub fn failure(&self) -> JsValue {
        self.state
            .failure
            .borrow()
            .as_ref()
            .map_or(JsValue::NULL, |message| JsValue::from_str(message))
    }
}
