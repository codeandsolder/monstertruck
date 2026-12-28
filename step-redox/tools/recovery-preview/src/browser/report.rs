//! User-triggered visual issue reporting shared by Recovery and LOD Lab.
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};

use js_sys::{Array, Date, Promise, Uint8Array};
use monstertruck_inspection_model::browser::{InspectionView, listener::Listener};
use serde_json::{Value, json};
use wasm_bindgen::{JsCast, JsValue};
use wasm_bindgen_futures::{JsFuture, spawn_local};
use web_sys::{
    Blob, BlobPropertyBag, EventTarget, HtmlCanvasElement, HtmlDialogElement, HtmlImageElement,
    HtmlTextAreaElement, Response, Url,
};

use super::{Dom, RENDERER_HOST, Result, decode, error, error_text, host_call, log};

struct Draft {
    png: Uint8Array,
    metadata: String,
    application: &'static str,
    preview_url: String,
}

impl Drop for Draft {
    fn drop(&mut self) { let _ = Url::revoke_object_url(&self.preview_url); }
}

/// Local issue draft UI. The host captures a frame synchronously before the
/// comment dialog opens; cancellation drops the immutable draft without saving.
pub struct VisualReports {
    dom: Dom,
    pending: Cell<bool>,
    build: RefCell<Value>,
    draft: RefCell<Option<Draft>>,
    listeners: RefCell<Vec<Listener>>,
}

impl VisualReports {
    /// Bind the common report controls in the current page.
    /// # Errors
    /// Missing or invalid DOM controls or listener registration failure.
    pub fn new(dom: Dom) -> Result<Rc<Self>> {
        let dialog: HtmlDialogElement = dom.doc.create_element("dialog")?.dyn_into()?;
        dialog.set_id("issueDialog");
        dialog.set_attribute("class", "issue-dialog")?;
        dialog.set_attribute("aria-labelledby", "issueTitle")?;
        let title = dom.append(dialog.as_ref(), "h2", "", "Report a visual issue")?;
        title.set_id("issueTitle");
        dom.append(dialog.as_ref(), "p", "muted small", "The captured viewport and its reproduction context will be downloaded locally as a TAR. Nothing is uploaded.")?;
        let image: HtmlImageElement = dom.doc.create_element("img")?.dyn_into()?;
        image.set_id("issuePreview");
        image.set_alt("Captured inspection viewport");
        dialog.append_child(&image)?;
        let label = dom.append(dialog.as_ref(), "label", "", "What went wrong?")?;
        label.set_attribute("for", "issueComment")?;
        let comment: HtmlTextAreaElement = dom.doc.create_element("textarea")?.dyn_into()?;
        comment.set_id("issueComment");
        comment.set_rows(5);
        comment.set_max_length(16_384);
        comment.set_placeholder("What did you expect? What steps reproduce it?");
        dialog.append_child(&comment)?;
        let status = dom.append(dialog.as_ref(), "p", "muted small", "")?;
        status.set_id("issueDialogStatus");
        status.set_attribute("role", "status")?;
        let actions = dom.append(dialog.as_ref(), "div", "issue-actions", "")?;
        for (id, label) in [("issueCancel", "Cancel"), ("issueSave", "Download report")] {
            let button = dom.append(&actions, "button", "", label)?;
            button.set_id(id);
            button.set_attribute("type", "button")?;
        }
        dom.doc
            .body()
            .ok_or_else(|| error("Missing body"))?
            .append_child(&dialog)?;
        let controller = Rc::new(Self {
            dom,
            pending: Cell::new(false),
            build: RefCell::new(
                json!({"monstertruck":null,"yarugc":null,"status":"build manifest pending"}),
            ),
            draft: RefCell::new(None),
            listeners: RefCell::new(Vec::new()),
        });
        controller.bind("issueSave", "click", |this| this.save())?;
        controller.bind("issueCancel", "click", |this| {
            this.dialog()?.close();
            Ok(())
        })?;
        controller.bind("issueDialog", "close", |this| this.closed())?;
        // Obtain the static manifest once at startup. Saving a bug should
        // never wait for another network request to the site.
        let dom = controller.dom.clone();
        let weak = Rc::downgrade(&controller);
        spawn_local(async move {
            let build = build_revisions(&dom).await;
            if let Some(controller) = weak.upgrade() {
                controller.build.replace(build);
            }
        });
        Ok(controller)
    }

    fn bind(
        self: &Rc<Self>,
        id: &str,
        event: &'static str,
        action: impl Fn(&Self) -> Result + 'static,
    ) -> Result {
        let weak = Rc::downgrade(self);
        let target: EventTarget = self.dom.node(id)?.into();
        self.listeners
            .borrow_mut()
            .push(Listener::bind(&target, event, move |_| {
                if let Some(this) = weak.upgrade()
                    && let Err(cause) = action(&this)
                {
                    if let Err(status_error) =
                        this.dom.text("issueDialogStatus", &error_text(&cause))
                    {
                        log(status_error);
                    }
                }
            })?);
        Ok(())
    }

    fn dialog(&self) -> Result<HtmlDialogElement> { self.dom.typed("issueDialog") }

    fn finished(&self, status: &str) -> Result {
        self.pending.set(false);
        self.dom.disable("reportIssue", false)?;
        self.dom.text("issueStatus", status)
    }

    fn closed(&self) -> Result {
        self.dom
            .typed::<HtmlImageElement>("issuePreview")?
            .remove_attribute("src")?;
        if self.draft.borrow_mut().take().is_some() {
            self.finished("Cancelled; nothing saved.")?;
        } else {
            self.pending.set(false);
            self.dom.disable("reportIssue", false)?;
        }
        Ok(())
    }

    /// Begin capturing a visual issue with the caller's frozen, safe context.
    /// # Errors
    /// Returns an error if the renderer or required controls are unavailable.
    pub fn capture(
        self: &Rc<Self>,
        view: &InspectionView,
        application: &'static str,
        context: Value,
    ) -> Result {
        if self.pending.get() {
            return Ok(());
        }
        let result = self.capture_snapshot(view, application, context);
        let (shot, metadata) = match result {
            Ok(snapshot) => snapshot,
            Err(cause) => {
                self.finished(&format!("Screenshot failed: {}", error_text(&cause)))?;
                return Ok(());
            }
        };
        self.pending.set(true);
        self.dom.disable("reportIssue", true)?;
        self.dom.text("issueStatus", "Capturing viewport…")?;
        let this = Rc::clone(self);
        spawn_local(async move {
            if let Err(cause) = this.prepare(shot, application, metadata).await {
                this.draft.borrow_mut().take();
                if let Err(status_error) =
                    this.finished(&format!("Screenshot failed: {}", error_text(&cause)))
                {
                    log(status_error);
                }
            }
        });
        Ok(())
    }

    fn capture_snapshot(
        &self,
        view: &InspectionView,
        application: &'static str,
        context: Value,
    ) -> Result<(Promise, Value)> {
        let host = view.renderer()?;
        if host.is_null() || host.is_undefined() {
            return Err(error("No live inspection renderer"));
        }
        let camera = decode(&view.camera()?)?;
        let captured = Date::new_0()
            .to_iso_string()
            .as_string()
            .ok_or_else(|| error("Cannot record capture timestamp"))?;
        let shot: Promise = host_call(&host, "capture_frame", &[])?.dyn_into()?;
        let settings = host_call(&host, "settings_snapshot", &[])?;
        let settings = settings
            .as_string()
            .map(|value| serde_json::from_str::<Value>(&value).map_err(error))
            .transpose()?;
        let canvas: HtmlCanvasElement = self.dom.typed("canvas")?;
        let metadata = json!({
            "schema": "monstertruck-visual-issue-v1",
            "application": application,
            "captured_at_utc": captured,
            "build":self.build.borrow().clone(),
            "viewport": {
                "camera": camera,
                "settings": settings,
                "width_px": canvas.width(),
                "height_px": canvas.height(),
                "device_pixel_ratio": self.dom.window.device_pixel_ratio(),
                "encoding":"image/png",
                "color_space":"srgb",
                "alpha_mode":"opaque",
                "scope": "inspection canvas (not other browser tabs or desktop)",
            },
            "context": context,
        });
        Ok((shot, metadata))
    }

    async fn prepare(&self, shot: Promise, application: &'static str, metadata: Value) -> Result {
        let blob: Blob = JsFuture::from(shot).await?.dyn_into()?;
        let png = Uint8Array::new(&JsFuture::from(blob.array_buffer()).await?);
        let metadata = serde_json::to_string_pretty(&metadata).map_err(error)?;
        let preview_url = Url::create_object_url_with_blob(&blob)?;
        let draft = Draft {
            png,
            metadata,
            application,
            preview_url,
        };
        self.dom
            .typed::<HtmlImageElement>("issuePreview")?
            .set_src(&draft.preview_url);
        self.dom
            .typed::<HtmlTextAreaElement>("issueComment")?
            .set_value("");
        self.dom.text("issueDialogStatus", "")?;
        self.draft.replace(Some(draft));
        self.dialog()?.show_modal()?;
        self.dom
            .text("issueStatus", "Captured; add a comment before downloading.")
    }

    fn save(&self) -> Result {
        let retained = self.draft.borrow();
        let draft = retained
            .as_ref()
            .ok_or_else(|| error("No captured visual report"))?;
        let comments = self
            .dom
            .typed::<HtmlTextAreaElement>("issueComment")?
            .value();
        let archive = Uint8Array::new(&host_call(
            RENDERER_HOST.with(Clone::clone).as_ref(),
            "visual_report_archive",
            &[
                JsValue::from_str(draft.application),
                JsValue::from_str("Inspection viewport visual issue"),
                JsValue::from_str(&comments),
                JsValue::from_str(&draft.metadata),
                draft.png.clone().into(),
            ],
        )?);
        let filename = format!("monstertruck-visual-{}.tar", Date::new_0().get_time());
        let options = BlobPropertyBag::new();
        options.set_type("application/x-tar");
        let blob = Blob::new_with_u8_array_sequence_and_options(&Array::of1(&archive), &options)?;
        self.dom.download_blob(&filename, &blob)?;
        drop(retained);
        self.draft.borrow_mut().take();
        self.dom.text(
            "issueStatus",
            "Report download requested. Check your browser downloads.",
        )?;
        self.dialog()?.close();
        Ok(())
    }
}

async fn build_revisions(dom: &Dom) -> Value {
    // The local static build manifest is already part of each site artifact.
    // Fetching it never includes report bytes, comments or source identities.
    let result = async {
        let response: Response = JsFuture::from(dom.window.fetch_with_str("./build.json"))
            .await?
            .dyn_into()?;
        if !response.ok() {
            return Err(error("build manifest unavailable"));
        }
        let body = JsFuture::from(response.text()?)
            .await?
            .as_string()
            .ok_or_else(|| error("build manifest is not text"))?;
        let value: Value = serde_json::from_str(&body).map_err(error)?;
        for key in ["monstertruck", "yarugc"] {
            if !value[key].as_str().is_some_and(|sha| {
                sha.len() == 40 && sha.bytes().all(|byte| byte.is_ascii_hexdigit())
            }) {
                return Err(error("build manifest has no exact revision"));
            }
        }
        Ok::<_, JsValue>(json!({"monstertruck":value["monstertruck"], "yarugc":value["yarugc"]}))
    }
    .await;
    result.unwrap_or_else(
        |_| json!({"monstertruck":null,"yarugc":null,"status":"build manifest unavailable"}),
    )
}
