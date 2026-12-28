//! End-to-end tests of the actual published application, not a mock DOM.
//! Invoke wasm-bindgen-test-runner from the built site's directory.
#![cfg(target_arch = "wasm32")]

use js_sys::{Date, Promise, Uint8Array};
use serde_json::{Value, json};
use std::{cell::RefCell, rc::Rc};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use wasm_bindgen_futures::JsFuture;
use wasm_bindgen_test::{wasm_bindgen_test, wasm_bindgen_test_configure};
use web_sys::{
    Document, Element, Event, EventInit, HtmlAnchorElement, HtmlDetailsElement, HtmlElement,
    HtmlIFrameElement, HtmlInputElement, HtmlSelectElement, HtmlTextAreaElement, KeyboardEvent,
    KeyboardEventInit, PointerEvent, PointerEventInit, Response, WheelEvent, WheelEventInit,
    Window,
};

wasm_bindgen_test_configure!(run_in_browser);

type Result<T> = std::result::Result<T, JsValue>;

fn error(message: impl AsRef<str>) -> JsValue { JsValue::from_str(message.as_ref()) }

fn window() -> Result<Window> {
    web_sys::window().ok_or_else(|| error("browser window is missing"))
}

async fn sleep(milliseconds: i32) -> Result<()> {
    let promise = Promise::new(&mut |resolve, reject| {
        let callback = Closure::once_into_js(move || {
            let _ = resolve.call0(&JsValue::UNDEFINED);
        });
        if let Err(cause) = window().and_then(|win| {
            win.set_timeout_with_callback_and_timeout_and_arguments_0(
                callback.unchecked_ref(),
                milliseconds,
            )
        }) {
            let _ = reject.call1(&JsValue::UNDEFINED, &cause);
        }
    });
    JsFuture::from(promise).await?;
    Ok(())
}

// Read the fixed four-entry USTAR fixture emitted by the shared reporter,
// checking each exact entry rather than looking for byte substrings.
fn issue_tar_entries(bytes: &[u8]) -> Result<std::collections::BTreeMap<&str, &[u8]>> {
    let mut entries = std::collections::BTreeMap::new();
    let mut remaining = bytes;
    while let Some(header) = remaining.get(..512) {
        if header.iter().all(|byte| *byte == 0) {
            break;
        }
        let name_end = header[..100]
            .iter()
            .position(|byte| *byte == 0)
            .ok_or_else(|| error("tar entry name missing terminator"))?;
        let name =
            std::str::from_utf8(&header[..name_end]).map_err(|cause| error(cause.to_string()))?;
        let size =
            std::str::from_utf8(&header[124..136]).map_err(|cause| error(cause.to_string()))?;
        let size = usize::from_str_radix(size.trim_matches(['\0', ' ']), 8)
            .map_err(|cause| error(cause.to_string()))?;
        remaining = remaining
            .get(512..)
            .ok_or_else(|| error("truncated tar header"))?;
        let content = remaining
            .get(..size)
            .ok_or_else(|| error("truncated tar entry"))?;
        if entries.insert(name, content).is_some() {
            return Err(error("duplicate tar entry"));
        }
        remaining = remaining
            .get(size.div_ceil(512) * 512..)
            .ok_or_else(|| error("truncated tar padding"))?;
    }
    Ok(entries)
}

fn verify_visual_archive<'a>(
    bytes: &'a [u8],
    inspector: &str,
    comment: &str,
) -> Result<(Value, &'a [u8])> {
    let entries = issue_tar_entries(bytes)?;
    assert_eq!(entries.len(), 4);
    assert_eq!(
        entries.get("comments.txt").copied(),
        Some(comment.as_bytes())
    );
    assert!(
        entries
            .get("report.txt")
            .is_some_and(|text| text.starts_with(b"Monstertruck"))
    );
    let png = entries
        .get("screenshot.png")
        .copied()
        .ok_or_else(|| error("report has no screenshot"))?;
    assert!(
        png.starts_with(b"\x89PNG\r\n\x1a\n") && png.len() > 64,
        "captured PNG retained"
    );
    let metadata: Value = serde_json::from_slice(
        entries
            .get("metadata.json")
            .ok_or_else(|| error("report has no metadata"))?,
    )
    .map_err(|cause| error(cause.to_string()))?;
    assert_eq!(metadata["schema"], "monstertruck-visual-issue-v1");
    assert_eq!(metadata["context"]["inspector"], inspector);
    for key in ["monstertruck", "yarugc"] {
        assert_eq!(
            metadata["build"][key].as_str().map(str::len),
            Some(40),
            "exact build revision"
        );
    }
    let dimensions = |offset: usize| -> Result<u32> {
        let bytes: [u8; 4] = png
            .get(offset..offset + 4)
            .ok_or_else(|| error("PNG header truncated"))?
            .try_into()
            .map_err(|_| error("PNG header length"))?;
        Ok(u32::from_be_bytes(bytes))
    };
    assert_eq!(metadata["viewport"]["width_px"], dimensions(16)?);
    assert_eq!(metadata["viewport"]["height_px"], dimensions(20)?);
    assert_eq!(metadata["viewport"]["color_space"], "srgb");
    assert_eq!(metadata["viewport"]["alpha_mode"], "opaque");
    assert!(
        metadata["viewport"]["camera"]["zoom"]
            .as_f64()
            .is_some_and(|v| v > 0.0)
    );
    assert!(
        metadata["viewport"]["settings"].is_object(),
        "accepted graphics settings included"
    );
    assert!(
        metadata["captured_at_utc"]
            .as_str()
            .is_some_and(|v| v.ends_with('Z'))
    );
    Ok((metadata, png))
}

// Observe generated download anchors without starting a browser download.
// The guard remains installed across asynchronous cancellation handling.
struct DownloadProbe {
    doc: Document,
    callback: Closure<dyn FnMut(Event)>,
    url: Rc<RefCell<Option<String>>>,
}

impl DownloadProbe {
    fn new(doc: Document) -> Result<Self> {
        let url = Rc::new(RefCell::new(None));
        let captured = Rc::clone(&url);
        let callback = Closure::<dyn FnMut(Event)>::new(move |event: Event| {
            if let Some(target) = event.target() {
                // These elements belong to the same-origin iframe's realm.
                // Tag checks are valid here; parent-window instanceof is not.
                let element: Element = target.unchecked_into();
                if element.tag_name() == "A" {
                    let anchor: HtmlAnchorElement = element.unchecked_into();
                    if !anchor.download().is_empty() {
                        event.prevent_default();
                        *captured.borrow_mut() = Some(anchor.href());
                    }
                }
            }
        });
        doc.add_event_listener_with_callback_and_bool(
            "click",
            callback.as_ref().unchecked_ref(),
            true,
        )?;
        Ok(Self { doc, callback, url })
    }

    fn take(&self) -> Option<String> { self.url.borrow_mut().take() }
}

impl Drop for DownloadProbe {
    fn drop(&mut self) {
        let _ = self.doc.remove_event_listener_with_callback_and_bool(
            "click",
            self.callback.as_ref().unchecked_ref(),
            true,
        );
    }
}

struct Frame(HtmlIFrameElement);

impl Drop for Frame {
    fn drop(&mut self) { self.0.remove(); }
}

impl Frame {
    async fn open(path: &str, reconstruction: &str, scale: u32) -> Result<Self> {
        let win = window()?;
        let storage = win
            .local_storage()?
            .ok_or_else(|| error("localStorage unavailable"))?;
        storage.set_item("monstertruck.viewport.settings.v1", &json!({
            "graphics": {"reconstruction": reconstruction, "scale_percent": scale, "samples": 1, "vsync": true},
            "bindings": []
        }).to_string())?;
        let doc = win
            .document()
            .ok_or_else(|| error("document unavailable"))?;
        let frame: HtmlIFrameElement = doc.create_element("iframe")?.unchecked_into();
        frame.set_attribute("style", "width:1440px;height:950px;border:0")?;
        frame.set_src(path);
        let body = doc
            .body()
            .ok_or_else(|| error("document body unavailable"))?;
        let frame = Self(frame);
        body.append_child(&frame.0)?;
        frame
            .wait("real app initialized", || {
                Ok(frame
                    .doc()
                    .is_ok_and(|doc| doc.get_element_by_id("activity").is_some()))
            })
            .await?;
        Ok(frame)
    }

    fn doc(&self) -> Result<Document> {
        self.0
            .content_document()
            .ok_or_else(|| error("same-origin app document unavailable"))
    }

    fn element(&self, id: &str) -> Result<Element> {
        self.doc()?
            .get_element_by_id(id)
            .ok_or_else(|| error(format!("missing element #{id}")))
    }

    fn html(&self, id: &str) -> Result<HtmlElement> { Ok(self.element(id)?.unchecked_into()) }

    fn text(&self, id: &str) -> Result<String> {
        Ok(self.element(id)?.text_content().unwrap_or_default())
    }

    fn query(&self, selector: &str) -> Result<Element> {
        self.doc()?
            .query_selector(selector)?
            .ok_or_else(|| error(format!("missing {selector}")))
    }

    fn query_text(&self, selector: &str) -> Result<String> {
        Ok(self.query(selector)?.text_content().unwrap_or_default())
    }

    fn click_query(&self, selector: &str) -> Result<()> {
        self.query(selector)?
            .unchecked_into::<HtmlElement>()
            .click();
        Ok(())
    }

    fn attribute(&self, selector: &str, name: &str) -> Result<String> {
        self.query(selector)?
            .get_attribute(name)
            .ok_or_else(|| error(format!("missing {name} on {selector}")))
    }

    fn named(&self, selector: &str, text: &str) -> Result<Element> {
        let nodes = self.doc()?.query_selector_all(selector)?;
        for index in 0..nodes.length() {
            if let Some(node) = nodes.item(index)
                && node.text_content().is_some_and(|content| content == text)
            {
                return Ok(node.unchecked_into());
            }
        }
        Err(error(format!("missing {selector} with text {text}")))
    }

    async fn report(&self) -> Result<Value> {
        let bytes = self.download_bytes("exportReport").await?;
        serde_json::from_slice(&bytes).map_err(|cause| error(cause.to_string()))
    }

    async fn download_bytes(&self, button: &str) -> Result<Vec<u8>> {
        let url = {
            let probe = DownloadProbe::new(self.doc()?)?;
            self.click(button)?;
            probe
                .take()
                .ok_or_else(|| error("report did not generate a download"))?
        };
        let win = self
            .0
            .content_window()
            .ok_or_else(|| error("application window unavailable"))?;
        let response: Response = JsFuture::from(win.fetch_with_str(&url))
            .await?
            .unchecked_into();
        assert!(
            response.ok(),
            "report blob fetch failed: {}",
            response.status()
        );
        Ok(Uint8Array::new(&JsFuture::from(response.array_buffer()?).await?).to_vec())
    }

    async fn open_visual_dialog(&self) -> Result<()> {
        self.click("reportIssue")?;
        self.wait("visual report dialog after capture", || {
            Ok(self.element("issueDialog")?.has_attribute("open"))
        })
        .await?;
        assert!(
            self.element("issuePreview")?
                .get_attribute("src")
                .is_some_and(|url| url.starts_with("blob:")),
            "actual captured preview"
        );
        Ok(())
    }

    async fn verify_visual_cancel(&self) -> Result<()> {
        self.open_visual_dialog().await?;
        let probe = DownloadProbe::new(self.doc()?)?;
        self.click("issueCancel")?;
        self.wait("cancelled report", || {
            Ok(self.text("issueStatus")?.contains("Cancelled"))
        })
        .await?;
        assert!(probe.take().is_none(), "cancel writes nothing");
        Ok(())
    }

    async fn visual_report(&self, inspector: &str) -> Result<Value> {
        self.verify_visual_cancel().await?;
        self.open_visual_dialog().await?;
        let comment = "A visible interpolation issue\nReproduce at this zoom";
        let input = self.element("issueComment")?;
        assert_eq!(input.tag_name(), "TEXTAREA");
        let input: HtmlTextAreaElement = input.unchecked_into();
        input.set_value(comment);
        let bytes = self.download_bytes("issueSave").await?;
        let (metadata, png) = verify_visual_archive(&bytes, inspector, comment)?;
        self.verify_visual_colors(png).await?;
        self.wait("download status", || {
            Ok(self
                .text("issueStatus")?
                .starts_with("Report download requested"))
        })
        .await?;
        assert!(!self.element("issueDialog")?.has_attribute("open"));
        Ok(metadata)
    }

    async fn verify_visual_colors(&self, png: &[u8]) -> Result<()> {
        // Inspect the actual downloaded PNG. The comparison's dark blue
        // clear color is R<G<B; swapping red and blue would invert it.
        let parts = js_sys::Array::of1(&Uint8Array::from(png));
        let blob = web_sys::Blob::new_with_u8_array_sequence(&parts)?;
        let win = self
            .0
            .content_window()
            .ok_or_else(|| error("report window unavailable"))?;
        let bitmap: web_sys::ImageBitmap =
            JsFuture::from(win.create_image_bitmap_with_blob(&blob)?)
                .await?
                .unchecked_into();
        let canvas: web_sys::HtmlCanvasElement =
            self.doc()?.create_element("canvas")?.unchecked_into();
        canvas.set_width(bitmap.width());
        canvas.set_height(bitmap.height());
        let ctx: web_sys::CanvasRenderingContext2d = canvas
            .get_context("2d")?
            .ok_or_else(|| error("PNG decode context unavailable"))?
            .unchecked_into();
        ctx.draw_image_with_image_bitmap(&bitmap, 0.0, 0.0)?;
        let pixels = ctx
            .get_image_data(
                0.,
                0.,
                f64::from(bitmap.width()),
                f64::from(bitmap.height()),
            )?
            .data()
            .0;
        let (pixels, remainder) = pixels.as_chunks::<4>();
        assert!(remainder.is_empty());
        assert!(
            pixels.iter().all(|px| px[3] == 255),
            "opaque presentation retained"
        );
        assert!(
            pixels.iter().any(|px| px[0] < px[1] && px[1] < px[2]),
            "blue-ordered scene color retained"
        );
        let corner = pixels
            .first()
            .ok_or_else(|| error("empty decoded screenshot"))?;
        assert!(
            pixels.iter().any(|px| px != corner),
            "downloaded screenshot is not blank"
        );
        bitmap.close();
        Ok(())
    }

    fn count(&self, selector: &str) -> Result<u32> {
        Ok(self.doc()?.query_selector_all(selector)?.length())
    }

    fn click(&self, id: &str) -> Result<()> {
        self.html(id)?.click();
        Ok(())
    }

    fn disabled(&self, id: &str) -> Result<bool> { Ok(self.element(id)?.has_attribute("disabled")) }

    fn hidden(&self, id: &str) -> Result<bool> { Ok(self.html(id)?.hidden()) }

    fn value(&self, id: &str) -> Result<String> {
        let element = self.element(id)?;
        Ok(if element.tag_name() == "SELECT" {
            element.unchecked_into::<HtmlSelectElement>().value()
        } else {
            element.unchecked_into::<HtmlInputElement>().value()
        })
    }

    fn set_value(&self, id: &str, value: &str, events: &[&str]) -> Result<()> {
        Self::set_element_value(self.element(id)?, value, events)
    }

    fn set_element_value(element: Element, value: &str, events: &[&str]) -> Result<()> {
        if element.tag_name() == "SELECT" {
            element
                .clone()
                .unchecked_into::<HtmlSelectElement>()
                .set_value(value);
        } else {
            element
                .clone()
                .unchecked_into::<HtmlInputElement>()
                .set_value(value);
        }
        let init = EventInit::new();
        init.set_bubbles(true);
        for event in events {
            element.dispatch_event(&Event::new_with_event_init_dict(event, &init)?)?;
        }
        Ok(())
    }

    fn policy_label(&self, text: &str) -> Result<Element> {
        self.named("#policyEditor label", text)?
            .query_selector("input")?
            .ok_or_else(|| error(format!("missing input for {text}")))
    }

    fn policy_value(&self, label: &str, value: &str) -> Result<()> {
        Self::set_element_value(self.policy_label(label)?, value, &["input"])
    }

    fn policy_button(&self, text: &str) -> Result<()> {
        self.named("#policyEditor button", text)?
            .unchecked_into::<HtmlElement>()
            .click();
        Ok(())
    }

    fn generation_open(&self, open: bool) -> Result<()> {
        self.element("generation")?
            .unchecked_into::<HtmlDetailsElement>()
            .set_open(open);
        Ok(())
    }

    async fn ready(&self, description: &str) -> Result<()> {
        self.wait(description, || Ok(!self.disabled("run")?)).await
    }

    async fn wait(&self, description: &str, predicate: impl Fn() -> Result<bool>) -> Result<()> {
        let deadline = Date::now() + 90_000.0;
        loop {
            if predicate()? {
                return Ok(());
            }
            let activity = self.text("activity").unwrap_or_default();
            if Date::now() > deadline || activity.starts_with("Error:") {
                return Err(error(format!("{description}: {activity}")));
            }
            sleep(50).await?;
        }
    }

    async fn presented_frames(&self) -> Result<()> {
        let win = self
            .0
            .content_window()
            .ok_or_else(|| error("application window unavailable"))?;
        for _ in 0..2 {
            let frame = Promise::new(&mut |resolve, reject| {
                let callback = Closure::once_into_js(move |_: f64| {
                    let _ = resolve.call0(&JsValue::UNDEFINED);
                });
                if let Err(cause) = win.request_animation_frame(callback.unchecked_ref()) {
                    let _ = reject.call1(&JsValue::UNDEFINED, &cause);
                }
            });
            JsFuture::from(frame).await?;
        }
        Ok(())
    }

    async fn comparison_finished(&self, description: &str) -> Result<()> {
        self.wait(description, || {
            Ok(self.text("activity")?.starts_with("Comparison finished"))
        })
        .await
    }

    fn assert_gpu(&self) -> Result<()> {
        assert!(
            self.hidden("viewportError")?,
            "GPU error: {}",
            self.text("viewportError")?
        );
        Ok(())
    }

    fn press_key(&self, code: &str, repeat: bool, composing: bool) -> Result<()> {
        let init = KeyboardEventInit::new();
        init.set_code(code);
        init.set_key(if code == "Escape" { "Escape" } else { "w" });
        init.set_bubbles(true);
        init.set_cancelable(true);
        init.set_repeat(repeat);
        init.set_is_composing(composing);
        self.element("canvas")?.dispatch_event(
            &KeyboardEvent::new_with_keyboard_event_init_dict("keydown", &init)?.into(),
        )?;
        Ok(())
    }

    async fn settings(&self, reconstruction: &str, scale: u32) -> Result<()> {
        self.wait("graphics settings available", || {
            Ok(!self.disabled("graphicsSettings")?)
        })
        .await?;
        let storage = window()?
            .local_storage()?
            .ok_or_else(|| error("localStorage unavailable"))?;
        // Availability means the renderer exists; its first frame publishes
        // normalized settings and restored default shortcuts asynchronously.
        self.wait("normalized persisted graphics settings", || {
            let Some(raw) = storage.get_item("monstertruck.viewport.settings.v1")? else {
                return Ok(false);
            };
            let restored: Value =
                serde_json::from_str(&raw).map_err(|cause| error(cause.to_string()))?;
            self.assert_gpu()?;
            Ok(restored["graphics"]["reconstruction"] == reconstruction
                && restored["graphics"]["scale_percent"] == scale
                && restored["bindings"].as_array().is_some_and(|bindings| {
                    bindings
                        .iter()
                        .any(|binding| binding["id"] == "wire" && !binding["shortcut"].is_null())
                }))
        })
        .await?;
        let button = self.element("graphicsSettings")?;
        let wire = self.element("wire")?;
        let before = wire.get_attribute("aria-pressed");
        self.click("graphicsSettings")?;
        assert_eq!(
            button.get_attribute("aria-pressed").as_deref(),
            Some("true"),
            "settings modal opened"
        );
        sleep(500).await?;
        self.assert_gpu()?;
        self.press_key("KeyW", false, false)?;
        assert_eq!(
            wire.get_attribute("aria-pressed"),
            before,
            "modal suppresses gameplay shortcuts"
        );
        self.press_key("Escape", true, false)?;
        self.press_key("Escape", false, true)?;
        assert_eq!(
            button.get_attribute("aria-pressed").as_deref(),
            Some("true"),
            "repeat and composition do not close modal"
        );
        self.modal_pointer_cancellation()?;
        assert_eq!(
            button.get_attribute("aria-pressed").as_deref(),
            Some("true"),
            "pointer cancellation did not dismiss modal"
        );
        let win = self
            .0
            .content_window()
            .ok_or_else(|| error("missing application window"))?;
        win.dispatch_event(&Event::new("blur")?)?;
        win.dispatch_event(&Event::new("focus")?)?;
        self.press_key("Escape", false, false)?;
        assert_eq!(
            button.get_attribute("aria-pressed").as_deref(),
            Some("false"),
            "Escape closes modal"
        );
        assert_eq!(
            self.doc()?.active_element(),
            Some(button),
            "focus restored to settings button"
        );
        self.html("canvas")?.focus()?;
        assert_eq!(
            self.doc()?.active_element(),
            Some(self.element("canvas")?),
            "viewport keyboard focus"
        );
        self.press_key("KeyW", false, false)?;
        assert_ne!(
            wire.get_attribute("aria-pressed"),
            before,
            "wire shortcut routes to viewport"
        );
        self.press_key("KeyW", false, false)?;
        assert_eq!(
            wire.get_attribute("aria-pressed"),
            before,
            "wire shortcut restores original state"
        );
        Ok(())
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "DOM coordinates are bounded CSS pixels"
    )]
    fn modal_pointer_cancellation(&self) -> Result<()> {
        let canvas = self.element("canvas")?;
        Self::with_synthetic_capture(&canvas, || {
            let rect = canvas.get_bounding_client_rect();
            let x = (rect.left() + 2.) as i32;
            let y = (rect.top() + 2.) as i32;
            for (kind, id, pointer_type, buttons) in [
                ("pointerdown", 12, "touch", 1),
                ("pointerdown", 13, "pen", 1),
                ("pointercancel", 13, "pen", 0),
                ("pointerup", 12, "touch", 0),
            ] {
                let init = PointerEventInit::new();
                init.set_client_x(x);
                init.set_client_y(y);
                init.set_pointer_id(id);
                init.set_pointer_type(pointer_type);
                init.set_bubbles(true);
                init.set_buttons(buttons);
                init.set_button(0);
                canvas
                    .dispatch_event(&PointerEvent::new_with_event_init_dict(kind, &init)?.into())?;
            }
            let wheel = WheelEventInit::new();
            wheel.set_client_x(x);
            wheel.set_client_y(y);
            wheel.set_delta_y(1.);
            wheel.set_delta_mode(1);
            wheel.set_bubbles(true);
            wheel.set_cancelable(true);
            canvas
                .dispatch_event(&WheelEvent::new_with_event_init_dict("wheel", &wheel)?.into())?;
            Ok(())
        })
    }

    fn with_synthetic_capture(canvas: &Element, action: impl FnOnce() -> Result<()>) -> Result<()> {
        // Synthetic contacts have no hardware pointer to capture. All
        // application pointer events and actual GPU selection still execute.
        let key = JsValue::from_str("setPointerCapture");
        let original = js_sys::Reflect::get(canvas, &key)?;
        let capture = Closure::<dyn FnMut(i32)>::new(|_| {});
        js_sys::Reflect::set(canvas, &key, capture.as_ref())?;
        let result = action();
        js_sys::Reflect::set(canvas, &key, &original)?;
        result
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "DOM pointer events use integral CSS coordinates"
    )]
    fn click_viewport(&self, x: f64, y: f64, jitter: i32) -> Result<()> {
        let canvas = self.element("canvas")?;
        Self::with_synthetic_capture(&canvas, || {
            let rect = canvas.get_bounding_client_rect();
            let x = (rect.left() + x * rect.width()).round() as i32;
            let y = (rect.top() + y * rect.height()).round() as i32;
            let dispatch = |kind, x, button, buttons| -> Result<()> {
                let init = PointerEventInit::new();
                init.set_client_x(x);
                init.set_client_y(y);
                init.set_pointer_id(1);
                init.set_pointer_type("mouse");
                init.set_is_primary(true);
                init.set_bubbles(true);
                init.set_button(button);
                init.set_buttons(buttons);
                canvas
                    .dispatch_event(&PointerEvent::new_with_event_init_dict(kind, &init)?.into())?;
                Ok(())
            };
            dispatch("pointerdown", x, 0, 1)?;
            if jitter != 0 {
                dispatch("pointermove", x + jitter, -1, 1)?;
            }
            dispatch("pointerup", x + jitter, 0, 0)
        })
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "DOM mouse coordinates are integral CSS pixels within the test iframe"
    )]
    fn wheel(&self, delta: f64) -> Result<()> {
        let canvas = self.element("canvas")?;
        let rect = canvas.get_bounding_client_rect();
        let init = WheelEventInit::new();
        init.set_bubbles(true);
        init.set_cancelable(true);
        init.set_client_x((rect.left() + rect.width() * 0.5).round() as i32);
        init.set_client_y((rect.top() + rect.height() * 0.5).round() as i32);
        init.set_delta_y(delta);
        canvas.dispatch_event(&WheelEvent::new_with_event_init_dict("wheel", &init)?.into())?;
        Ok(())
    }

    async fn responsive(&self, sizes: &[(u32, u32)], controls: &[&str]) -> Result<()> {
        for &(width, height) in sizes {
            self.0.set_attribute(
                "style",
                &format!("width:{width}px;height:{height}px;border:0"),
            )?;
            sleep(250).await?;
            let doc = self.doc()?;
            let root = doc
                .document_element()
                .ok_or_else(|| error("missing document root"))?;
            if root.scroll_width() > root.client_width() + 1 {
                let nodes = doc.query_selector_all("body *")?;
                let right = f64::from(root.client_width()) + 1.;
                let overflowing = (0..nodes.length())
                    .filter_map(|index| nodes.item(index))
                    .map(|node| node.unchecked_into::<Element>())
                    .filter_map(|element| {
                        let edge = element.get_bounding_client_rect().right();
                        (edge > right).then(|| {
                            let parent = element.parent_element().map_or_else(String::new, |p| {
                                format!(
                                    "{}#{}.{}",
                                    p.tag_name(),
                                    p.id(),
                                    p.get_attribute("class").unwrap_or_default()
                                )
                            });
                            format!(
                                "{}#{}.{} within {} {:.1}",
                                element.tag_name(),
                                element.id(),
                                element.get_attribute("class").unwrap_or_default(),
                                parent,
                                edge
                            )
                        })
                    })
                    .take(12)
                    .collect::<Vec<_>>();
                return Err(error(format!(
                    "horizontal overflow at {width}x{height}: {} > {}; {}",
                    root.scroll_width(),
                    root.client_width(),
                    overflowing.join(", ")
                )));
            }
            for id in controls {
                let control = self.element(id)?;
                let options = web_sys::ScrollIntoViewOptions::new();
                options.set_block(web_sys::ScrollLogicalPosition::Center);
                control.scroll_into_view_with_scroll_into_view_options(&options);
                sleep(50).await?;
                let rect = control.get_bounding_client_rect();
                #[expect(
                    clippy::cast_possible_truncation,
                    reason = "browser hit testing accepts CSS coordinates as f32"
                )]
                let hit = doc.element_from_point(
                    (rect.left() + rect.width() * 0.5) as f32,
                    (rect.top() + rect.height() * 0.5) as f32,
                );
                assert!(
                    hit.is_some_and(|hit| control.contains(Some(&hit))),
                    "unreachable {id} at {width}x{height}"
                );
            }
            self.assert_gpu()?;
        }
        Ok(())
    }

    fn live_extent(&self) -> Result<f64> {
        parse_number(&self.text("extentLabel")?.replace(" px", ""))
    }

    fn ready_live(&self) -> Result<bool> {
        Ok(!self.disabled("run")? && !self.disabled("budgetSlider")?)
    }

    fn triangles(&self, panel: u32) -> Result<u64> {
        let text = self
            .query(&format!(
                "#stats > :nth-child({}) .metric strong",
                panel + 1
            ))?
            .text_content()
            .unwrap_or_default();
        text.replace(',', "")
            .parse()
            .map_err(|cause: std::num::ParseIntError| error(cause.to_string()))
    }

    fn cuts(&self) -> Result<[u64; 2]> { Ok([self.triangles(1)?, self.triangles(2)?]) }
}

fn parse_number(value: &str) -> Result<f64> {
    value
        .replace(',', "")
        .parse()
        .map_err(|cause: std::num::ParseFloatError| error(cause.to_string()))
}

#[path = "site_browser/lod.rs"]
mod lod;
#[path = "site_browser/recovery.rs"]
mod recovery;

#[path = "site_browser/handoff.rs"]
mod handoff;

#[path = "site_browser/device_loss.rs"]
mod device_loss;

#[path = "site_browser/virtual_rows.rs"]
mod virtual_rows;
