use js_sys::{Function, Promise};
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};
use wasm_bindgen::{JsCast, JsValue, closure::Closure, prelude::wasm_bindgen};
use wasm_bindgen_futures::{JsFuture, spawn_local};
use web_sys::{
    DragEvent, Element, Event, EventTarget, File, FileList, HtmlElement, HtmlInputElement, Url,
    Window,
};

use super::{
    element, error,
    handoff::{self, Mode},
    wire::error_text,
};

const SUPPORTED: &str = ".step,.stp,.p21,.json,.lod";

struct Listener {
    target: EventTarget,
    name: &'static str,
    callback: Closure<dyn FnMut(Event)>,
}
impl Drop for Listener {
    fn drop(&mut self) {
        let _ = self
            .target
            .remove_event_listener_with_callback(self.name, self.callback.as_ref().unchecked_ref());
    }
}

struct FileDrop {
    browser: Window,
    mode: Mode,
    input: HtmlInputElement,
    overlay: HtmlElement,
    feedback: HtmlElement,
    feedback_text: Element,
    open: Function,
    on_error: Function,
    depth: Cell<u32>,
    transferring: Cell<bool>,
    listeners: RefCell<Vec<Listener>>,
}

thread_local! {
    static FILE_DROP: RefCell<Option<Rc<FileDrop>>> = const { RefCell::new(None) };
}

fn files(list: Option<FileList>) -> Vec<File> {
    list.map_or_else(Vec::new, |list| {
        (0..list.length())
            .filter_map(|index| list.get(index))
            .collect()
    })
}

fn is_file_drag(event: &DragEvent) -> bool {
    event
        .data_transfer()
        .is_some_and(|transfer| transfer.types().includes(&JsValue::from_str("Files"), 0))
}

impl FileDrop {
    fn listen(
        self: &Rc<Self>,
        target: &EventTarget,
        name: &'static str,
        mut handler: impl FnMut(&Self, Event) -> Result<(), JsValue> + 'static,
    ) -> Result<(), JsValue> {
        let weak = Rc::downgrade(self);
        let callback = Closure::wrap(Box::new(move |event: Event| {
            if let Some(state) = weak.upgrade()
                && let Err(cause) = handler(&state, event)
            {
                state.fail(&error_text(&cause));
            }
        }) as Box<dyn FnMut(Event)>);
        target.add_event_listener_with_callback(name, callback.as_ref().unchecked_ref())?;
        self.listeners.borrow_mut().push(Listener {
            target: target.clone(),
            name,
            callback,
        });
        Ok(())
    }

    fn fail(&self, message: &str) {
        self.feedback_text.set_text_content(Some(message));
        self.feedback.set_hidden(false);
        if let Err(cause) = self
            .on_error
            .call1(&JsValue::UNDEFINED, &JsValue::from_str(message))
        {
            web_sys::console::error_1(&cause);
        }
    }

    fn reset(&self) {
        self.depth.set(0);
        self.overlay.set_hidden(true);
    }

    fn accept(self: &Rc<Self>, files: Vec<File>) {
        if self.transferring.get() {
            return;
        }
        let [file] = files.as_slice() else {
            self.fail(if files.is_empty() {
                "Drop a file, not a folder."
            } else {
                "Open one model at a time."
            });
            return;
        };
        let Some(target) = Mode::from_name(&file.name()) else {
            self.fail("Unsupported file. Choose a STEP (.step, .stp, .p21) model or KSP LOD (.lod.json, .lod) bundle.");
            return;
        };
        self.feedback.set_hidden(true);
        if target == self.mode {
            match self.open.call1(&JsValue::UNDEFINED, file.as_ref()) {
                Ok(value) => {
                    if let Ok(promise) = value.dyn_into::<Promise>() {
                        let weak = Rc::downgrade(self);
                        spawn_local(async move {
                            if let Err(cause) = JsFuture::from(promise).await
                                && let Some(state) = weak.upgrade()
                            {
                                state.fail(&error_text(&cause));
                            }
                        });
                    }
                }
                Err(cause) => self.fail(&error_text(&cause)),
            }
            return;
        }
        self.transferring.set(true);
        let file = file.clone();
        let state = Rc::clone(self);
        spawn_local(async move {
            let result = async {
                let id = handoff::save(&state.browser, &file, target).await?;
                let location = state.browser.location();
                let url = Url::new_with_base(target.page(), &location.href()?)?;
                url.set_hash(&format!("open={id}"));
                location.assign(&url.href())
            }
            .await;
            if let Err(cause) = result {
                state.transferring.set(false);
                state.fail(&format!(
                    "Could not switch inspectors: {}. Open the other tab and drop the file there.",
                    error_text(&cause)
                ));
            }
        });
    }

    fn consume_hash(self: &Rc<Self>) -> Result<(), JsValue> {
        let location = self.browser.location();
        let hash = location.hash()?;
        let Some(id) = hash.strip_prefix("#open=").filter(|id| {
            id.len() == 32
                && id
                    .bytes()
                    .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
        }) else {
            return Ok(());
        };
        let id = id.to_owned();
        let url = format!("{}{}", location.pathname()?, location.search()?);
        self.browser
            .history()?
            .replace_state_with_url(&JsValue::NULL, "", Some(&url))?;
        let state = Rc::clone(self);
        spawn_local(async move {
            match handoff::take(&state.browser, &id, state.mode).await {
                Ok(Some(file)) => state.accept(vec![file]),
                Ok(None) => {
                    state.fail("The transferred file is no longer available. Drop it again.")
                }
                Err(cause) => state.fail(&format!(
                    "Could not read the transferred file: {}",
                    error_text(&cause)
                )),
            }
        });
        Ok(())
    }

    fn mount(
        mode: Mode,
        input: HtmlInputElement,
        open: Function,
        on_error: Function,
    ) -> Result<Rc<Self>, JsValue> {
        let doc = input
            .owner_document()
            .ok_or_else(|| error("Missing document"))?;
        let browser = doc
            .default_view()
            .ok_or_else(|| error("Missing browser window"))?;
        let body = doc.body().ok_or_else(|| error("Missing document body"))?;
        input.set_accept(SUPPORTED);
        let overlay: HtmlElement = element(&doc, "div", "file-drop-overlay", None)?.dyn_into()?;
        overlay.set_id("fileDropOverlay");
        overlay.set_hidden(true);
        overlay.set_attribute("aria-hidden", "true")?;
        let message = element(&doc, "div", "", None)?;
        message.append_child(element(&doc, "strong", "", Some("Drop to inspect"))?.as_ref())?;
        message.append_child(
            element(&doc, "span", "", Some("STEP model or KSP LOD asset"))?.as_ref(),
        )?;
        overlay.append_child(&message)?;
        let feedback: HtmlElement = element(&doc, "div", "file-drop-error", None)?.dyn_into()?;
        feedback.set_id("fileDropError");
        feedback.set_hidden(true);
        feedback.set_attribute("role", "alert")?;
        let feedback_text = element(&doc, "span", "", None)?;
        let dismiss = element(&doc, "button", "", Some("Dismiss"))?;
        dismiss.set_attribute("type", "button")?;
        feedback.append_child(&feedback_text)?;
        feedback.append_child(&dismiss)?;
        body.append_child(&overlay)?;
        body.append_child(&feedback)?;
        let state = Rc::new(Self {
            browser,
            mode,
            input,
            overlay,
            feedback,
            feedback_text,
            open,
            on_error,
            depth: Cell::new(0),
            transferring: Cell::new(false),
            listeners: RefCell::new(Vec::new()),
        });
        state.listen(&dismiss, "click", |state, _| {
            state.feedback.set_hidden(true);
            Ok(())
        })?;
        let weak = Rc::downgrade(&state);
        state.listen(&state.input, "change", move |state, _| {
            let selected = files(state.input.files());
            state.input.set_value("");
            if !selected.is_empty()
                && let Some(state) = weak.upgrade()
            {
                state.accept(selected);
            }
            Ok(())
        })?;
        for name in ["dragenter", "dragover", "dragleave", "drop"] {
            let weak = Rc::downgrade(&state);
            state.listen(&doc, name, move |state, event| {
                let event: DragEvent = event.dyn_into()?;
                if !is_file_drag(&event) {
                    return Ok(());
                }
                match name {
                    "dragenter" => {
                        event.prevent_default();
                        state.depth.set(state.depth.get().saturating_add(1));
                        state.overlay.set_hidden(false);
                    }
                    "dragover" => {
                        event.prevent_default();
                        if let Some(transfer) = event.data_transfer() {
                            transfer.set_drop_effect("copy");
                        }
                        state.overlay.set_hidden(false);
                    }
                    "dragleave" => {
                        state.depth.set(state.depth.get().saturating_sub(1));
                        if state.depth.get() == 0 {
                            state.reset();
                        }
                    }
                    "drop" => {
                        event.prevent_default();
                        state.reset();
                        // Capture the file handles while the drop store is readable.
                        let selected =
                            files(event.data_transfer().and_then(|transfer| transfer.files()));
                        if let Some(state) = weak.upgrade() {
                            state.accept(selected);
                        }
                    }
                    _ => {}
                }
                Ok(())
            })?;
        }
        for (target, name) in [
            (doc.as_ref(), "dragend"),
            (state.browser.as_ref(), "pagehide"),
            (state.browser.as_ref(), "blur"),
        ] {
            state.listen(target, name, |state, _| {
                state.reset();
                Ok(())
            })?;
        }
        state.consume_hash()?;
        Ok(state)
    }
}

impl Drop for FileDrop {
    fn drop(&mut self) {
        self.listeners.get_mut().clear();
        self.overlay.remove();
        self.feedback.remove();
    }
}

#[wasm_bindgen(js_name = installFileDrop)]
pub fn install_file_drop(
    mode: &str,
    input: HtmlInputElement,
    open: Function,
    on_error: Function,
) -> Result<(), JsValue> {
    let mode = Mode::parse(mode)?;
    FILE_DROP.with(|owner| owner.borrow_mut().take());
    let state = FileDrop::mount(mode, input, open, on_error)?;
    FILE_DROP.with(|owner| owner.replace(Some(state)));
    Ok(())
}
