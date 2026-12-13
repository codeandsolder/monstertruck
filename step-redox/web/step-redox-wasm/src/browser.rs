use crate::document::Document as StepDocument;
use js_sys::{Array, Uint8Array};
use std::{
    cell::RefCell,
    rc::{Rc, Weak},
};
use step_redox::{OutputProfile, patterns::PatternAnchor};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use wasm_bindgen_futures::{JsFuture, spawn_local};
use web_sys::{
    Blob, BlobPropertyBag, Document, DragEvent, Element, Event, EventTarget, File,
    HtmlAnchorElement, HtmlButtonElement, HtmlElement, HtmlInputElement, HtmlSelectElement, Url,
    Window,
};

mod report;

type Result<T> = std::result::Result<T, JsValue>;
type Handler = Closure<dyn FnMut(Event)>;

fn error(message: impl std::fmt::Display) -> JsValue { JsValue::from_str(&message.to_string()) }

fn window() -> Result<Window> { web_sys::window().ok_or_else(|| error("Window unavailable")) }

fn get<T: JsCast>(document: &Document, id: &str) -> Result<T> {
    document
        .get_element_by_id(id)
        .ok_or_else(|| error(format!("Missing #{id}")))?
        .dyn_into()
        .map_err(|_| error(format!("Unexpected element type for #{id}")))
}

fn error_text(value: &JsValue) -> String {
    value
        .as_string()
        .or_else(|| {
            js_sys::Reflect::get(value, &JsValue::from_str("message"))
                .ok()?
                .as_string()
        })
        .unwrap_or_else(|| format!("{value:?}"))
}

struct Listener {
    target: EventTarget,
    name: &'static str,
    handler: Handler,
}

impl Drop for Listener {
    fn drop(&mut self) {
        let _ = self
            .target
            .remove_event_listener_with_callback(self.name, self.handler.as_ref().unchecked_ref());
    }
}

#[derive(Default)]
struct State {
    generation: u64,
    busy: bool,
    source: Option<File>,
    output: Option<StepDocument>,
}

struct Host {
    document: Document,
    drop_zone: HtmlElement,
    input: HtmlInputElement,
    run: HtmlButtonElement,
    status: HtmlElement,
    result: HtmlElement,
    state: RefCell<State>,
    listeners: RefCell<Vec<Listener>>,
}

thread_local! {
    static APP: RefCell<Option<Rc<Host>>> = const { RefCell::new(None) };
}

pub(super) fn start() -> Result<()> {
    let document = window()?
        .document()
        .ok_or_else(|| error("Document unavailable"))?;
    let host = Host::mount(document)?;
    APP.with(|app| app.replace(Some(host)));
    Ok(())
}

impl Host {
    fn mount(document: Document) -> Result<Rc<Self>> {
        let host = Rc::new(Self {
            drop_zone: get(&document, "drop")?,
            input: get(&document, "file")?,
            run: get(&document, "run")?,
            status: get(&document, "status")?,
            result: get(&document, "result")?,
            document,
            state: RefCell::new(State::default()),
            listeners: RefCell::new(Vec::new()),
        });
        host.bind()?;
        host.update_run();
        Ok(host)
    }

    fn listen(
        self: &Rc<Self>,
        target: &EventTarget,
        name: &'static str,
        callback: impl Fn(&Rc<Self>, Event) -> Result<()> + 'static,
    ) -> Result<()> {
        let weak: Weak<Self> = Rc::downgrade(self);
        let handler = Closure::wrap(Box::new(move |event| {
            if let Some(host) = weak.upgrade()
                && let Err(failure) = callback(&host, event)
            {
                host.set_status(&error_text(&failure), true);
            }
        }) as Box<dyn FnMut(Event)>);
        target.add_event_listener_with_callback(name, handler.as_ref().unchecked_ref())?;
        self.listeners.borrow_mut().push(Listener {
            target: target.clone(),
            name,
            handler,
        });
        Ok(())
    }

    fn bind(self: &Rc<Self>) -> Result<()> {
        self.listen(&self.input, "change", |host, _| {
            host.set_file(host.input.files().and_then(|files| files.get(0)))
        })?;
        for name in ["dragenter", "dragover", "dragleave", "drop"] {
            self.listen(&self.drop_zone, name, move |host, event| {
                event.prevent_default();
                if matches!(name, "dragenter" | "dragover") {
                    host.drop_zone.class_list().add_1("drag")?;
                } else {
                    host.drop_zone.class_list().remove_1("drag")?;
                }
                if name == "drop" {
                    let event = event.dyn_into::<DragEvent>()?;
                    host.set_file(
                        event
                            .data_transfer()
                            .and_then(|data| data.files())
                            .and_then(|files| files.get(0)),
                    )?;
                }
                Ok(())
            })?;
        }
        self.listen(&self.run, "click", |host, _| host.run())?;
        let download: HtmlButtonElement = get(&self.document, "download")?;
        self.listen(&download, "click", |host, _| host.download())?;
        // Delegation keeps callbacks stable while report rows are rebuilt after an edit.
        self.listen(&self.result, "click", |host, event| host.edit_click(event))?;
        Ok(())
    }

    fn set_file(&self, file: Option<File>) -> Result<()> {
        let metadata = file.as_ref().map_or_else(
            || "No file selected".to_owned(),
            |file| format!("{} · {}", file.name(), report::human_bytes(file.size())),
        );
        let mut state = self.state.borrow_mut();
        state.generation = state.generation.wrapping_add(1);
        state.busy = false;
        state.source = file;
        state.output = None;
        drop(state);
        self.result.set_hidden(true);
        self.set_status("", false);
        report::text(&self.document, "fileMeta", &metadata)?;
        self.update_run();
        Ok(())
    }

    fn set_status(&self, text: &str, failure: bool) {
        self.status.set_hidden(text.is_empty());
        self.status.set_text_content(Some(text));
        self.status
            .set_class_name(if failure { "status error" } else { "status" });
    }

    fn update_run(&self) {
        let state = self.state.borrow();
        self.run.set_disabled(state.busy || state.source.is_none());
    }

    fn profile(&self) -> Result<OutputProfile> {
        let input = self
            .document
            .query_selector("input[name=profile]:checked")?
            .ok_or_else(|| error("Select an output profile"))?
            .dyn_into::<HtmlInputElement>()?;
        match input.value().as_str() {
            "compat" => Ok(OutputProfile::Compat),
            "compact" => Ok(OutputProfile::Compact),
            other => Err(error(format!("Unknown profile {other}"))),
        }
    }

    fn run(self: &Rc<Self>) -> Result<()> {
        let profile = self.profile()?;
        let (file, generation) = {
            let mut state = self.state.borrow_mut();
            if state.busy {
                return Ok(());
            }
            let Some(file) = state.source.clone() else {
                return Ok(());
            };
            state.busy = true;
            (file, state.generation)
        };
        self.update_run();
        self.set_status("Reading STEP and recovering CAD structure locally…", false);
        let host = Rc::clone(self);
        spawn_local(async move {
            let input = JsFuture::from(file.array_buffer()).await;
            // A new file selection invalidates the outstanding read even if its
            // result arrives after a newer run has begun.
            if host.state.borrow().generation != generation {
                return;
            }
            let result = input.and_then(|buffer| {
                let bytes = Uint8Array::new(&buffer).to_vec();
                StepDocument::optimize(&bytes, &file.name(), profile).map_err(error)
            });
            host.complete(generation, result);
        });
        Ok(())
    }

    fn complete(&self, generation: u64, result: Result<StepDocument>) {
        {
            let mut state = self.state.borrow_mut();
            if state.generation != generation {
                return;
            }
            state.busy = false;
            match result {
                Ok(output) => state.output = Some(output),
                Err(failure) => {
                    drop(state);
                    self.update_run();
                    self.set_status(&error_text(&failure), true);
                    return;
                }
            }
        }
        self.update_run();
        match self.render() {
            Ok(()) => self.set_status("", false),
            Err(failure) => self.set_status(&error_text(&failure), true),
        }
    }

    fn render(&self) -> Result<()> {
        if let Some(output) = self.state.borrow().output.as_ref() {
            report::render(&self.document, output)?;
            self.result.set_hidden(false);
        }
        Ok(())
    }

    fn edit_click(&self, event: Event) -> Result<()> {
        let Some(target) = event
            .target()
            .and_then(|target| target.dyn_into::<Element>().ok())
        else {
            return Ok(());
        };
        let Some(button) = target.closest("button[data-edit]")? else {
            return Ok(());
        };
        let row = button
            .closest(".pattern")?
            .ok_or_else(|| error("Missing pattern row"))?;
        let index = button
            .get_attribute("data-index")
            .ok_or_else(|| error("Missing pattern index"))?
            .parse::<usize>()
            .map_err(error)?;
        let count = row
            .query_selector("input[type=number]")?
            .ok_or_else(|| error("Missing count"))?
            .dyn_into::<HtmlInputElement>()?
            .value()
            .parse::<usize>()
            .map_err(|_| error("Enter an integer count"))?;
        let kind = button
            .get_attribute("data-edit")
            .ok_or_else(|| error("Missing edit kind"))?;
        let mut state = self.state.borrow_mut();
        if state.busy {
            return Ok(());
        }
        let Some(output) = state.output.as_mut() else {
            return Ok(());
        };
        let message = match kind.as_str() {
            "count" => {
                output.edit_count(index, count).map_err(error)?;
                format!("Count updated atomically to {count} sites, including the coupled body.")
            }
            "pattern" => {
                let anchor = row
                    .query_selector("select")?
                    .ok_or_else(|| error("Missing anchor"))?
                    .dyn_into::<HtmlSelectElement>()?
                    .value();
                let anchor = match anchor.as_str() {
                    "start" => PatternAnchor::Start,
                    "center" => PatternAnchor::Center,
                    "end" => PatternAnchor::End,
                    _ => return Err(error("Unknown pattern anchor")),
                };
                output.edit_pattern(index, count, anchor).map_err(error)?;
                "Pattern updated. Surrounding non-pattern bodies are unchanged.".to_owned()
            }
            _ => return Err(error("Unknown edit kind")),
        };
        drop(state);
        self.render()?;
        self.set_status(&message, false);
        Ok(())
    }

    fn download(&self) -> Result<()> {
        let state = self.state.borrow();
        let Some(output) = &state.output else {
            return Ok(());
        };
        let data = Uint8Array::from(output.bytes.as_slice());
        let properties = BlobPropertyBag::new();
        properties.set_type("model/step");
        let blob = Blob::new_with_u8_array_sequence_and_options(&Array::of1(&data), &properties)?;
        let url = Url::create_object_url_with_blob(&blob)?;
        let result = (|| {
            let anchor = self
                .document
                .create_element("a")?
                .dyn_into::<HtmlAnchorElement>()?;
            anchor.set_href(&url);
            anchor.set_download(&output.name);
            let body = self
                .document
                .body()
                .ok_or_else(|| error("Document body unavailable"))?;
            body.append_child(&anchor)?;
            anchor.click();
            anchor.remove();
            Ok(())
        })();
        if result.is_err() {
            Url::revoke_object_url(&url)?;
            return result;
        }
        let revoke_url = url.clone();
        let revoke = Closure::once_into_js(move || {
            let _ = Url::revoke_object_url(&revoke_url);
        });
        if window()?
            .set_timeout_with_callback_and_timeout_and_arguments_0(revoke.unchecked_ref(), 1000)
            .is_err()
        {
            Url::revoke_object_url(&url)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wasm_bindgen_test::{wasm_bindgen_test, wasm_bindgen_test_configure};
    use web_sys::DataTransfer;

    wasm_bindgen_test_configure!(run_in_browser);

    fn select_file(host: &Host, name: &str, bytes: &[u8]) -> Result<()> {
        let data = DataTransfer::new()?;
        let file = File::new_with_u8_array_sequence(&Array::of1(&Uint8Array::from(bytes)), name)?;
        data.items().add_with_file(&file)?;
        let files = data.files();
        host.input.set_files(files.as_ref());
        host.input.dispatch_event(&Event::new("change")?)?;
        Ok(())
    }

    async fn wait_until(mut condition: impl FnMut() -> bool) -> Result<()> {
        for _ in 0..250 {
            if condition() {
                return Ok(());
            }
            let delay = js_sys::Promise::new(&mut |resolve, reject| {
                if let Err(failure) = window().and_then(|window| {
                    window.set_timeout_with_callback_and_timeout_and_arguments_0(&resolve, 20)
                }) {
                    let _ = reject.call1(&JsValue::UNDEFINED, &failure);
                }
            });
            JsFuture::from(delay).await?;
        }
        Err(error("Timed out waiting for browser state"))
    }

    #[wasm_bindgen_test]
    async fn selected_file_recovers_and_reselection_invalidates_pending_reads() -> Result<()> {
        let document = window()?
            .document()
            .ok_or_else(|| error("Document unavailable"))?;
        let root = document.create_element("div")?;
        let html = include_str!("../../unscrew-step/index.html");
        let body = html
            .split_once("<body>")
            .and_then(|(_, tail)| tail.split_once("</body>"))
            .map(|(body, _)| body)
            .ok_or_else(|| error("Missing application body"))?;
        root.set_inner_html(body);
        document
            .body()
            .ok_or_else(|| error("Document body unavailable"))?
            .append_child(&root)?;
        // Mount the actual page markup. All interaction below goes through its
        // controls and event listeners rather than calling optimizer internals.
        let host = Host::mount(document.clone())?;
        let source = include_bytes!("../../../validation/fixtures/native_body_corpus_box.step");
        assert!(host.run.disabled());
        select_file(&host, "first.stp", source)?;
        assert!(!host.run.disabled());
        host.run.click();
        assert!(host.run.disabled());
        select_file(&host, "second.STEP", source)?;
        assert!(host.result.hidden());
        assert!(!host.run.disabled());
        host.run.click();
        wait_until(|| !host.run.disabled()).await?;
        assert!(
            !host.result.hidden(),
            "{}",
            host.status.text_content().unwrap_or_default()
        );
        let state = host.state.borrow();
        let output = state
            .output
            .as_ref()
            .ok_or_else(|| error("Missing output"))?;
        assert_eq!(output.name, "second.compat.step");
        assert!(output.bytes.starts_with(b"ISO-10303-21;"));
        let displayed = get::<Element>(&document, "report")?
            .text_content()
            .unwrap_or_default();
        let report: serde_json::Value = serde_json::from_str(&displayed).map_err(error)?;
        assert_eq!(report["stats"]["output_bytes"], output.bytes.len());
        drop(state);
        select_file(&host, "invalid.step", b"not STEP")?;
        host.run.click();
        wait_until(|| !host.run.disabled()).await?;
        assert!(host.result.hidden());
        assert!(host.status.class_list().contains("error"));
        root.remove();
        Ok(())
    }
}
