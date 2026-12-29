use super::*;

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
    app.click("evidenceTab")?;
    verify_pixel_selection(&app).await?;
    verify_box_evidence(&app)?;
    verify_replay_diagnostics(&app).await?;
    verify_box_report(&app).await?;
    let visual = app.visual_report("recovery").await?;
    assert!(
        visual["context"]["body"]["id"]
            .as_str()
            .is_some_and(|id| !id.is_empty()),
        "source identity retained"
    );
    verify_constructive_examples(&app).await?;
    verify_assembly(&app).await?;
    app.responsive(
        &[(390, 844), (844, 390), (320, 568)],
        &["body", "tol", "run", "exportReport"],
    )
    .await?;
    app.assert_gpu()
}

async fn verify_pixel_selection(app: &Frame) -> Result<()> {
    app.click_query("#viewTabs [data-view='0']")?;
    app.click("fit")?;
    app.click("clear")?;
    app.presented_frames().await?;
    let before = app.report().await?["viewport_camera"].clone();
    assert!(
        before["zoom"].as_f64().is_some_and(|zoom| zoom > 0.),
        "report retains the actual navigation camera"
    );
    app.presented_frames().await?;
    app.click_viewport(0.5, 0.5, 2)?;
    app.wait("real GPU selection with two-pixel jitter", || {
        Ok(app.text("selectionCount")? != "No selection")
    })
    .await?;
    let picked = app.text("selectionCount")?;
    assert!(
        picked.starts_with("3 "),
        "Pixel pick must cross-select exactly one group per panel: {picked}"
    );
    let after = app.report().await?["viewport_camera"].clone();
    assert_eq!(
        before, after,
        "click jitter must not rotate, pan or zoom the camera"
    );
    app.click_viewport(-0.01, 0.5, 0)?;
    sleep(100).await?;
    assert_eq!(
        app.text("selectionCount")?,
        picked,
        "outside-frame query cannot clear a valid selection"
    );
    app.click_query("#viewTabs [data-view='-1']")?;
    app.click("clear")
}

fn verify_box_evidence(app: &Frame) -> Result<()> {
    for panel in [2, 3] {
        let deviation = app.query_text(&format!(
            "#stats > :nth-child({panel}) [data-metric='Sampled max'] strong"
        ))?;
        assert!(
            deviation.contains("mm")
                && parse_number(deviation.trim_end_matches("mm").trim())? < 1e-8,
            "box deviation: {deviation}"
        );
    }
    assert_eq!(
        app.count("#constructive [data-group-id]")?,
        6,
        "six certified carrier groups"
    );
    app.click_query("#constructive [data-group-id]")?;
    assert!(
        app.text("selection")?
            .contains("Certified native carrier group"),
        "native carrier evidence visible"
    );
    assert!(
        app.text("selectionCount")?.starts_with("3 "),
        "native group cross-selects all three panels"
    );
    assert_eq!(
        app.query_text("#stats > :nth-child(2) [data-metric='Matched faces'] strong")?,
        "6 / 6",
        "all faces matched"
    );
    app.click("nativeLinked")?;
    app.click("meshLinked")?;
    assert_eq!(
        app.count("#constructive [data-group-id]")?,
        1,
        "native linked filter"
    );
    assert_eq!(
        app.count("#regions [data-group-id]")?,
        1,
        "mesh linked filter"
    );
    let authored = app.query_text("#selection .ref")?;
    app.set_value("nativeSearch", &authored, &["input"])?;
    assert_eq!(
        app.count("#constructive [data-group-id]")?,
        1,
        "reference filter"
    );
    app.set_value("nativeSearch", "", &["input"])?;
    app.click("nativeLinked")?;
    app.click("meshLinked")?;
    Ok(())
}

async fn verify_replay_diagnostics(app: &Frame) -> Result<()> {
    app.click_query("#constructive button")?;
    app.named("#selection button", "Isolate this node")?
        .unchecked_into::<HtmlElement>()
        .click();
    app.wait("isolated node replay", || {
        Ok(app.text("activity")?.starts_with("Intermediate replay")
            && !app.disabled("nativeReset")?)
    })
    .await?;
    assert!(
        app.text("nativeMode")?.contains("Intermediate"),
        "intermediate labelled"
    );
    assert!(
        app.query_text("#stats > :nth-child(2)")?
            .contains("Not applicable"),
        "intermediate does not claim final proof"
    );
    app.click("diagnosticsTab")?;
    app.set_value("diagnosticStage", "3", &["change"])?;
    app.set_value("diagnosticSearch", "final-body boundary proof", &["input"])?;
    assert!(
        app.query_text("#diagnosticList button")?
            .contains("Intermediate replay"),
        "replay filter retains actual recovery diagnostic"
    );
    app.click_query("#diagnosticList button")?;
    assert!(
        app.text("diagnosticDetail")?
            .contains("final-body boundary proof does not apply"),
        "diagnostic detail retains full message"
    );
    verify_clipboard(app).await?;
    app.set_value("diagnosticSearch", "no-such-diagnostic", &["input"])?;
    assert!(
        app.disabled("copyDiagnostics")?
            && !app
                .text("diagnosticDetail")?
                .contains("boundary proof does not apply"),
        "filtered diagnostic selection cleared"
    );
    app.set_value("diagnosticSearch", "", &["input"])?;
    app.click("evidenceTab")?;
    app.click("nativeReset")?;
    app.wait("restore recovered solid", || {
        Ok(app
            .text("activity")?
            .starts_with("Full recovered solid restored"))
    })
    .await?;
    assert!(app.hidden("nativeReset")?, "isolation reset");
    app.click("diagnosticsTab")?;
    assert!(
        app.disabled("copyDiagnostics")? && app.count("#diagnosticList button")? == 0,
        "restored solid discards stale replay diagnostics"
    );
    app.set_value("diagnosticStage", "all", &["change"])?;
    app.click("evidenceTab")
}

fn selected_faces(app: &Frame) -> Result<u32> {
    app.text("selectionCount")?
        .split_whitespace()
        .next()
        .unwrap_or_default()
        .parse()
        .map_err(|cause: std::num::ParseIntError| error(cause.to_string()))
}

async fn verify_box_report(app: &Frame) -> Result<()> {
    app.click_query("#regions button")?;
    assert!(selected_faces(app)? >= 2, "mesh-to-source correspondence");
    assert!(
        app.count("#selection .ref")? > 0 && app.count("#selection .parameters")? > 0,
        "mesh region has authored evidence and primitive parameters"
    );
    app.set_value("search", "ADVANCED_FACE", &["input"])?;
    app.click_query("#tree .tree-row")?;
    assert!(selected_faces(app)? >= 2, "source-to-mesh correspondence");
    app.wait("canonical authored record", || {
        Ok(app.count("#selection .source-record")? > 0)
    })
    .await?;
    assert!(
        app.query_text("#selection .source-record")?
            .contains("ADVANCED_FACE("),
        "canonical record is the actual source face"
    );
    app.set_value("tol", "0.123", &[])?;
    let report = app.report().await?;
    assert_eq!(
        report["settings"]["tessellation_mm"], 0.01,
        "export records executed rather than edited settings"
    );
    assert_eq!(
        report["settings"]["deviation_samples_per_direction"], 2048,
        "measurement settings preserved"
    );
    assert_eq!(
        report["schema"], "monstertruck-recovery-comparison-v3",
        "report schema"
    );
    assert!(
        report["viewport_failure"].is_null(),
        "healthy report has no viewport failure"
    );
    assert_eq!(
        report["execution"]["phase"], "finished",
        "finished execution recorded"
    );
    assert_eq!(
        report["execution"]["stages"],
        json!(["complete", "complete", "complete"]),
        "all stage outcomes"
    );
    assert!(
        report["stages"][1]["info"]["nodes"]
            .as_array()
            .is_some_and(|nodes| !nodes.is_empty())
            && !report["stages"][2]["info"]["surface_deviation"].is_null(),
        "constructive and sampled evidence exported"
    );
    assert!(
        report["stages"]
            .as_array()
            .is_some_and(|stages| stages.len() == 3
                && stages
                    .iter()
                    .all(|stage| stage["info"]["status"] == "complete")),
        "all report stages completed"
    );
    app.set_value("tol", "0.01", &[])?;
    app.click("wire")?;
    assert_eq!(
        app.attribute("#wire", "aria-pressed")?,
        "true",
        "wireframe control"
    );
    app.click("wire")?;
    app.click_query("#viewTabs [data-view='1']")?;
    assert_eq!(
        app.count("#paneHeads > :not([hidden])")?,
        1,
        "single view exposes one panel"
    );
    app.click("fit")?;
    app.click("clear")?;
    assert_eq!(
        app.text("selectionCount")?,
        "No selection",
        "clear removes selection"
    );
    app.click_query("#viewTabs [data-view='-1']")
}

async fn open_example(app: &Frame, file: &str, label: &str) -> Result<()> {
    app.set_value("sample", file, &["change"])?;
    app.wait(label, || Ok(app.text("filename")?.contains(label)))
        .await?;
    app.comparison_finished(label).await
}

async fn verify_constructive_examples(app: &Frame) -> Result<()> {
    app.click("deviation")?;
    open_example(app, "boundary_boss_nested.step", "Nested boss").await?;
    for panel in [0, 1] {
        assert_eq!(
            app.attribute(&format!("#status{panel}"), "data-state")?,
            "complete",
            "nested recovery panel {panel}"
        );
    }
    assert!(
        app.count("#constructive button[data-node-id]")? > 1,
        "nested graph has multiple operations"
    );
    let root = app.attribute("#constructive button[data-node-id]", "data-node-id")?;
    let nodes = app
        .doc()?
        .query_selector_all("#constructive button[data-node-id]")?;
    let child: HtmlElement = nodes
        .item(1)
        .ok_or_else(|| error("missing child operation"))?
        .unchecked_into();
    let child_id = child
        .get_attribute("data-node-id")
        .ok_or_else(|| error("missing child ID"))?;
    child.click();
    app.wait("nested intermediate", || {
        Ok(app.text("activity")?.starts_with("Intermediate replay")
            && !app.disabled("nativeReset")?)
    })
    .await?;
    assert!(
        app.text("nativeMode")?
            .contains(&format!("Isolated node {child_id} ·")),
        "correct child replayed"
    );
    let selected = format!("#constructive [data-node-id='{child_id}'].selected");
    assert!(
        app.count(&selected)? > 0
            && app.count(&selected)? == app.count("#constructive [data-node-id].selected")?,
        "selection must stay on the selected child"
    );
    assert_eq!(
        app.attribute(
            &format!("#constructive [data-node-id='{child_id}']"),
            "aria-pressed"
        )?,
        "true"
    );
    assert!(
        app.query_text("#stats > :nth-child(2)")?
            .contains("Not applicable"),
        "intermediate must not claim final proof"
    );
    let root_selector = format!("#constructive [data-node-id='{root}']");
    app.click_query(&root_selector)?;
    app.wait("root restores solid", || {
        Ok(app
            .text("activity")?
            .starts_with("Full recovered solid restored"))
    })
    .await?;
    app.click_query(&format!("#constructive [data-node-id='{child_id}']"))?;
    app.click_query(&root_selector)?;
    app.wait("latest replay wins", || {
        Ok(app.hidden("nativeReset")? && !app.disabled("run")?)
    })
    .await?;
    assert_eq!(
        app.attribute(&root_selector, "aria-pressed")?,
        "true",
        "root selection retained after superseded replay"
    );
    verify_profile(
        app,
        "native_conical_frustum.step",
        "Conical frustum",
        "Revolution",
        true,
    )
    .await?;
    verify_profile(
        app,
        "synthetic_rational_prism.step",
        "Rational prism",
        "Extrusion",
        false,
    )
    .await
}

async fn verify_profile(
    app: &Frame,
    file: &str,
    label: &str,
    operation: &str,
    axis: bool,
) -> Result<()> {
    open_example(app, file, label).await?;
    let nodes = app
        .doc()?
        .query_selector_all("#constructive button[data-node-path]")?;
    let row = (0..nodes.length())
        .filter_map(|index| nodes.item(index))
        .find(|node| {
            node.text_content()
                .is_some_and(|text| text.contains(operation))
        })
        .ok_or_else(|| error(format!("missing {operation} occurrence")))?;
    let row: HtmlElement = row.unchecked_into();
    let path = row
        .get_attribute("data-node-path")
        .ok_or_else(|| error("missing profile occurrence path"))?;
    row.click();
    assert!(
        app.count("#selection .profile-sketch svg")? > 0,
        "actual generating profile shown"
    );
    assert_eq!(app.count("#selection .profile-sketch .profile-axis, #selection .profile-sketch .profile-axis-point")? > 0, axis, "axis belongs only to revolution");
    if axis {
        assert!(
            app.count("#selection .profile-curve")? >= 4,
            "frustum boundary retained"
        );
    } else {
        let curves = app.doc()?.query_selector_all("#selection .profile-curve")?;
        assert!(
            (0..curves.length())
                .filter_map(|index| curves.item(index))
                .map(|node| node.unchecked_into::<Element>())
                .any(|element| element
                    .get_attribute("points")
                    .is_some_and(|points| points.split_whitespace().count() > 2)),
            "rational curved profile is not just endpoints"
        );
    }
    app.wait("placed profile replay", || {
        Ok(app.text("activity")?.starts_with("Intermediate replay")
            && !app.disabled("nativeReset")?)
    })
    .await?;
    assert!(
        app.count("#selection .profile-sketch svg")? > 0,
        "replay retains selected profile"
    );
    let selected = format!("#constructive button[data-node-path='{path}'].selected");
    assert!(
        app.count(&selected)? > 0
            && app.count(&selected)?
                == app.count("#constructive button[data-node-path].selected")?,
        "selected sketch must not leak between occurrence paths"
    );
    app.click("nativeReset")?;
    app.wait("restore full profile solid", || {
        Ok(app
            .text("activity")?
            .starts_with("Full recovered solid restored"))
    })
    .await
}

async fn verify_assembly(app: &Frame) -> Result<()> {
    open_example(
        app,
        "native_repeated_box_assembly.step",
        "Repeated box assembly",
    )
    .await?;
    assert_eq!(
        app.attribute("#assemblyMode", "aria-pressed")?,
        "true",
        "assembly hierarchy selected"
    );
    let stats = app.text("stats")?;
    for (parent, leaf, expected) in [
        ("0:#363/0:#440", "0:#363/0:#440/0:#420", [100., 220., 300.]),
        ("0:#363/0:#450", "0:#363/0:#450/0:#430", [-60., 200., 300.]),
    ] {
        app.click_query(&format!("#tree [data-occurrence-path='{parent}'] .arrow"))?;
        app.click_query(&format!("#tree [data-occurrence-path='{leaf}']"))?;
        let placement: Value = serde_json::from_str(&app.query_text("#selection .parameters pre")?)
            .map_err(|cause| error(cause.to_string()))?;
        for (index, expected) in expected.into_iter().enumerate() {
            let actual = placement["child_to_root_mm"][index][3]
                .as_f64()
                .ok_or_else(|| error("missing translation"))?;
            assert!(
                (actual - expected).abs() < 1e-8,
                "occurrence {leaf} translation axis {index}: {actual}"
            );
        }
        assert_eq!(
            app.attribute("#assemblyAxes", "aria-pressed")?,
            "true",
            "assembly axes applied"
        );
        assert_eq!(
            app.text("stats")?,
            stats,
            "occurrences reuse recovered definition"
        );
    }
    app.click("assemblyAxes")?;
    assert_eq!(
        app.attribute("#assemblyAxes", "aria-pressed")?,
        "false",
        "definition axes toggle"
    );
    app.click("assemblyAxes")?;
    app.set_value("search", "0:#15", &["input"])?;
    assert_eq!(
        app.count("#tree [data-body-key='0:#15']")?,
        4,
        "repeated paths retained"
    );
    app.set_value("search", "", &["input"])?;
    let report = app.report().await?;
    assert_eq!(
        report["assembly_occurrence"]["path"],
        json!(["0:#363", "0:#450", "0:#430"]),
        "export preserves occurrence identity"
    );
    assert_eq!(
        report["assembly_occurrence"]["displayed_in_assembly_axes"], true,
        "export records axes"
    );
    assert!(
        report["assembly_occurrence"]["center_in_root_mm"]
            .as_array()
            .is_some_and(|values| values.len() == 3
                && values
                    .iter()
                    .all(|value| value.as_f64().is_some_and(f64::is_finite))),
        "export has physical occurrence center"
    );
    Ok(())
}

async fn verify_clipboard(app: &Frame) -> Result<()> {
    let win = app
        .0
        .content_window()
        .ok_or_else(|| error("missing application window"))?;
    let clipboard = win.navigator().clipboard();
    let key = JsValue::from_str("writeText");
    let original = js_sys::Reflect::get(&clipboard, &key)?;
    let value = Rc::new(RefCell::new(None));
    let copied = Rc::clone(&value);
    let write = Closure::<dyn FnMut(String) -> Promise>::new(move |text| {
        *copied.borrow_mut() = Some(text);
        Promise::resolve(&JsValue::UNDEFINED)
    });
    js_sys::Reflect::set(&clipboard, &key, write.as_ref())?;
    let clicked = app.click("copyDiagnostics");
    js_sys::Reflect::set(&clipboard, &key, &original)?;
    clicked?;
    let text = value
        .borrow_mut()
        .take()
        .ok_or_else(|| error("clipboard write missing"))?;
    assert!(
        text.contains("final-body boundary proof does not apply"),
        "clipboard lost replay note"
    );
    assert!(
        !text.contains("Native recovery · Stage note"),
        "clipboard ignored stage filter"
    );
    app.wait("clipboard completion", || {
        Ok(app.text("activity")? == "Filtered diagnostics copied")
    })
    .await
}
