use super::*;
use js_sys::{Function, Reflect};
use wasm_bindgen_futures::future_to_promise;
use web_sys::HtmlScriptElement;

fn method(object: &JsValue, name: &str) -> Result<Function> {
    let value = Reflect::get(object, &JsValue::from_str(name))?;
    if !value.is_function() {
        return Err(error(format!("missing method {name}")));
    }
    Ok(value.unchecked_into())
}

/// Record the actual GPUDevice allocated by the application, using a hook on
/// the iframe's own navigator.gpu instance before its module starts.
fn observe_device(win: &Window) -> Result<Rc<RefCell<Option<JsValue>>>> {
    let gpu = Reflect::get(&win.navigator(), &JsValue::from_str("gpu"))?;
    let request_adapter = method(&gpu, "requestAdapter")?;
    let captured = Rc::new(RefCell::new(None));
    let observed = Rc::clone(&captured);
    let receiver = gpu.clone();
    let adapter_hook = Closure::<dyn FnMut(JsValue) -> Promise>::new(move |options| {
        let pending = request_adapter.call1(&receiver, &options);
        let observed = Rc::clone(&observed);
        future_to_promise(async move {
            let adapter = JsFuture::from(pending?.unchecked_into::<Promise>()).await?;
            if adapter.is_null() || adapter.is_undefined() {
                return Ok(adapter);
            }
            let request_device = method(&adapter, "requestDevice")?;
            let receiver = adapter.clone();
            let hook = Closure::<dyn FnMut(JsValue) -> Promise>::new(move |descriptor| {
                let pending = request_device.call1(&receiver, &descriptor);
                let observed = Rc::clone(&observed);
                future_to_promise(async move {
                    let device = JsFuture::from(pending?.unchecked_into::<Promise>()).await?;
                    *observed.borrow_mut() = Some(device.clone());
                    Ok(device)
                })
            });
            Reflect::set(
                &adapter,
                &JsValue::from_str("requestDevice"),
                &hook.into_js_value(),
            )?;
            Ok(adapter)
        })
    });
    Reflect::set(
        &gpu,
        &JsValue::from_str("requestAdapter"),
        &adapter_hook.into_js_value(),
    )?;
    Ok(captured)
}

async fn fault_frame(page: &str, module: &str) -> Result<(Frame, Rc<RefCell<Option<JsValue>>>)> {
    let win = window()?;
    let response: Response = JsFuture::from(win.fetch_with_str(page))
        .await?
        .unchecked_into();
    let source = JsFuture::from(response.text()?)
        .await?
        .as_string()
        .ok_or_else(|| error("missing HTML"))?;
    let script_tag = format!("<script type=\"module\" src=\"{module}\"></script>");
    assert!(source.contains(&script_tag), "application module not found");
    let source = source.replace(&script_tag, "");
    let doc = win.document().ok_or_else(|| error("missing document"))?;
    let frame: HtmlIFrameElement = doc.create_element("iframe")?.unchecked_into();
    frame.set_attribute("style", "width:1440px;height:950px;border:0")?;
    frame.set_srcdoc(&source);
    let app = Frame(frame);
    doc.body()
        .ok_or_else(|| error("missing body"))?
        .append_child(&app.0)?;
    app.wait("fault fixture document", || {
        Ok(app
            .doc()
            .is_ok_and(|doc| doc.get_element_by_id("graphicsSettings").is_some()))
    })
    .await?;
    let win = app
        .0
        .content_window()
        .ok_or_else(|| error("missing fault window"))?;
    let device = observe_device(&win)?;
    let doc = app.doc()?;
    let script: HtmlScriptElement = doc.create_element("script")?.unchecked_into();
    script.set_type("module");
    script.set_src(&format!("/{module}"));
    doc.body()
        .ok_or_else(|| error("missing fault body"))?
        .append_child(&script)?;
    app.wait("real WebGPU allocation", || {
        Ok(device.borrow().is_some() && !app.disabled("graphicsSettings")?)
    })
    .await?;
    Ok((app, device))
}

#[wasm_bindgen_test]
async fn device_loss_preserves_cpu_recovery_and_projection() -> Result<()> {
    for (page, module, lod) in [
        ("/index.html", "recovery-app_loader.js", false),
        ("/lod.html", "lod-app_loader.js", true),
    ] {
        let (app, device) = fault_frame(page, module).await?;
        app.click("graphicsSettings")?;
        assert_eq!(
            app.attribute("#graphicsSettings", "aria-pressed")?,
            "true",
            "{page} settings did not open"
        );
        let device = device
            .borrow_mut()
            .take()
            .ok_or_else(|| error("GPU device missing"))?;
        method(&device, "destroy")?.call0(&device)?;
        app.wait("actual device destruction", || {
            Ok(!app.hidden("viewportError")?
                && app.text("viewportError")?.contains("WebGPU device lost"))
        })
        .await?;
        assert!(
            app.disabled("graphicsSettings")?
                && app.attribute("#graphicsSettings", "aria-pressed")? == "false",
            "{page} destroyed GPU left modal open"
        );
        app.click("reportIssue")?;
        assert!(
            app.text("issueStatus")?.starts_with("Screenshot failed:"),
            "failed capture reports an error"
        );
        assert!(
            !app.element("issueDialog")?.has_attribute("open"),
            "failure creates no report draft"
        );
        app.click("welcomeSample")?;
        app.comparison_finished("CPU work after GPU loss").await?;
        assert!(
            !app.hidden("viewportError")?
                && app.text("viewportError")?.contains("WebGPU device lost"),
            "{page} lost persistent failure"
        );
        assert!(
            app.triangles(0)? > 0 && !app.disabled("exportReport")?,
            "{page} lost CPU results"
        );
        if lod {
            assert_eq!(app.value("mode")?, "live", "loss disabled CPU projection");
            let before = app.live_extent()?;
            app.click("zoomIn")?;
            app.wait("CPU live projection after GPU loss", || {
                Ok(!app.disabled("run")? && app.live_extent()? > before * 1.4)
            })
            .await?;
            assert!(
                !app.disabled("exportReport")?,
                "CPU live projection disabled report"
            );
        }
        let report = app.report().await?;
        assert!(
            report["viewport_failure"]
                .as_str()
                .is_some_and(|text| text.contains("WebGPU device lost")),
            "{page} report omitted GPU failure"
        );
    }
    Ok(())
}
