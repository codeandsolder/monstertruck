//! End-to-end tests of the actual published application, not a mock DOM.
//! Invoke wasm-bindgen-test-runner from the built site's directory.
#![cfg(target_arch = "wasm32")]

use js_sys::{Date, Promise};
use serde_json::{Value, json};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use wasm_bindgen_futures::JsFuture;
use wasm_bindgen_test::{wasm_bindgen_test, wasm_bindgen_test_configure};
use web_sys::{
    Document, Element, Event, EventInit, HtmlElement, HtmlIFrameElement, HtmlInputElement,
    HtmlSelectElement, KeyboardEvent, KeyboardEventInit, WheelEvent, WheelEventInit, Window,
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
        let frame: HtmlIFrameElement = doc.create_element("iframe")?.dyn_into()?;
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
        let element = self.element(id)?;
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
        let raw = storage
            .get_item("monstertruck.viewport.settings.v1")?
            .ok_or_else(|| error("restored settings missing"))?;
        let restored: Value =
            serde_json::from_str(&raw).map_err(|cause| error(cause.to_string()))?;
        assert_eq!(
            restored["graphics"]["reconstruction"], reconstruction,
            "restored reconstruction"
        );
        assert_eq!(
            restored["graphics"]["scale_percent"], scale,
            "restored scale"
        );
        assert!(
            restored["bindings"]
                .as_array()
                .is_some_and(|bindings| bindings
                    .iter()
                    .any(|binding| binding["id"] == "wire" && !binding["shortcut"].is_null())),
            "default wire binding restored"
        );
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

#[wasm_bindgen_test]
async fn recovery_cancellation_and_rerun() -> Result<()> {
    let app = Frame::open("/index.html", "TemporalUpscale", 59).await?;
    app.wait("WebGPU initialized", || {
        Ok(app.text("activity")?.starts_with("WebGPU ready") || !app.hidden("viewportError")?)
    })
    .await?;
    app.assert_gpu()?;
    app.settings("TemporalUpscale", 59).await?;
    app.click("deviation")?;
    app.wait("curated example manifest", || Ok(!app.disabled("sample")?))
        .await?;
    assert!(app.count("#sample option")? >= 5, "curated examples loaded");
    app.set_value("sample", "native_body_corpus_box.step", &["change"])?;
    app.comparison_finished("recover box in real worker")
        .await?;
    for panel in 0..3 {
        assert_eq!(
            app.element(&format!("status{panel}"))?
                .get_attribute("data-state")
                .as_deref(),
            Some("complete"),
            "panel {panel} completed"
        );
        assert!(app.triangles(panel)? > 0, "panel {panel} has geometry");
    }
    app.click("diagnosticsTab")?;
    assert!(
        !app.hidden("diagnosticsView")? && app.hidden("evidenceView")?,
        "diagnostics replaces evidence"
    );
    assert_eq!(
        app.count("#runSummary [data-outcome=complete]")?,
        3,
        "all stages recorded"
    );
    assert!(
        app.text("runSummary")?
            .replace(',', "")
            .contains("2048 samples/direction"),
        "executed sampling budget retained"
    );
    app.click("evidenceTab")?;
    app.click("run")?;
    app.click("cancel")?;
    app.wait("cancelled worker reopened source", || {
        Ok(app
            .text("activity")?
            .starts_with("Cancelled · Run comparison"))
    })
    .await?;
    app.click("diagnosticsTab")?;
    assert_eq!(
        app.count("#runSummary [data-phase=cancelled]")?,
        1,
        "cancellation recorded"
    );
    assert_eq!(
        app.count("#runSummary [data-outcome=cancelled]")?,
        3,
        "uncomputed stages marked cancelled"
    );
    assert!(
        app.disabled("exportReport")?,
        "cancelled run cannot export stale results"
    );
    assert_eq!(
        app.count("#paneOverlay .pane-notice:not([hidden])")?,
        3,
        "empty panels have explanatory notices"
    );
    app.click("run")?;
    app.comparison_finished("rerun after cancellation").await?;
    assert_eq!(
        app.count("#runSummary [data-outcome=complete]")?,
        3,
        "rerun replaces cancelled outcomes"
    );
    assert_eq!(
        app.count("#paneOverlay .pane-notice:not([hidden])")?,
        0,
        "no obsolete empty-panel notice"
    );
    app.assert_gpu()
}

#[wasm_bindgen_test]
async fn lod_live_projection_coalesces_without_rebaking() -> Result<()> {
    let app = Frame::open("/lod.html", "Supersample", 125).await?;
    app.wait("LOD demo ready", || Ok(!app.disabled("welcomeSample")?))
        .await?;
    app.click("welcomeSample")?;
    app.comparison_finished("LOD demo").await?;
    app.assert_gpu()?;
    app.settings("Supersample", 125).await?;
    assert_eq!(app.text("meshCount")?, "2", "unique mesh count");
    assert_eq!(app.text("instanceCount")?, "3", "shared instance count");
    assert_eq!(app.value("mode")?, "live", "live camera is the default");
    assert!(app.hidden("extent")?, "manual extent hidden in live mode");
    let fitted = app.live_extent()?;
    let bake_identity = app.text("filemeta")?;
    let source = app.triangles(0)?;
    assert!(fitted > 0.0, "fitted extent initialized");
    let slider: HtmlInputElement = app.element("budgetSlider")?.unchecked_into();
    let max: u32 = slider
        .max()
        .parse()
        .map_err(|cause: std::num::ParseIntError| error(cause.to_string()))?;
    app.set_value(
        "budgetSlider",
        &(max / 2).max(1).to_string(),
        &["input", "change"],
    )?;
    app.wait("apply actual projected error budget", || app.ready_live())
        .await?;
    let budget = parse_number(&app.value("budget")?)?;
    assert!(budget > 0.0, "positive error threshold");
    app.wheel(10_000.0)?;
    app.wait("live zoom out", || {
        Ok(app.ready_live()? && app.live_extent()? < fitted * 0.2)
    })
    .await?;
    let coarse = app.cuts()?;
    app.wheel(-6_000.0)?;
    sleep(16).await?;
    app.wheel(500.0)?;
    app.wheel(-10_000.0)?;
    app.wait("rapid live zoom in and latest projection", || {
        Ok(app.ready_live()? && app.live_extent()? > fitted * 10.0)
    })
    .await?;
    let fine = app.cuts()?;
    assert!(
        fine.iter().zip(coarse).all(|(&f, c)| f >= c) && fine != coarse,
        "zoom changes both real cut comparisons monotonically"
    );
    assert_eq!(app.triangles(0)?, source, "source geometry retained");
    assert_eq!(
        app.text("filemeta")?,
        bake_identity,
        "camera movement must not rebake"
    );
    assert_eq!(
        app.value("budget")?.parse::<f64>().map(f64::to_bits).ok(),
        Some(budget.to_bits()),
        "budget unchanged by zoom"
    );
    app.set_value("budget", "0", &["change"])?;
    app.wait("zero-error cut", || app.ready_live()).await?;
    let zero = app.cuts()?;
    let retained_before = unchanged_projections(&app)?;
    app.click("fit")?;
    app.wait("live fit", || {
        Ok(app.ready_live()? && (app.live_extent()? - fitted).abs() < 1.0)
    })
    .await?;
    assert_eq!(app.cuts()?, zero, "zero-error projection retains cut");
    assert!(
        unchanged_projections(&app)? > retained_before,
        "unchanged geometry reused instead of uploaded again"
    );
    app.click("zoomIn")?;
    app.wait("zoom button updates live projection", || {
        Ok(app.ready_live()? && app.live_extent()? > fitted * 1.4)
    })
    .await?;
    app.click("zoomOut")?;
    app.wait("zoom out button restores fitted extent", || {
        Ok(app.ready_live()? && (app.live_extent()? - fitted).abs() < 1.0)
    })
    .await?;
    app.set_value("budget", "1", &["change"])?;
    app.wait("restore live budget", || app.ready_live()).await?;
    app.set_value("tier", "0", &[])?;
    app.set_value("mode", "tier", &["change"])?;
    app.wait("source ordinal", || Ok(!app.disabled("run")?))
        .await?;
    assert_eq!(app.cuts()?, [source; 2], "ordinal zero is exact source");
    app.wheel(8000.0)?;
    sleep(150).await?;
    assert_eq!(
        app.cuts()?,
        [source; 2],
        "manual ordinal stays fixed while zooming"
    );
    assert!(
        !app.disabled("run")?,
        "manual zoom does not schedule another cut"
    );

    app.assert_gpu()
}

fn unchanged_projections(app: &Frame) -> Result<u64> {
    let status = app.text("liveStatus")?;
    let prefix = status
        .split_once(" unchanged projections")
        .ok_or_else(|| error(format!("missing retained projection counter: {status}")))?
        .0;
    let count = prefix
        .split_whitespace()
        .last()
        .ok_or_else(|| error("missing retained projection count"))?;
    count
        .replace(',', "")
        .parse()
        .map_err(|cause: std::num::ParseIntError| error(cause.to_string()))
}
