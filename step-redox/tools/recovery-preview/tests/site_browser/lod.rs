use super::*;

#[wasm_bindgen_test]
async fn lod_live_projection_coalesces_without_rebaking() -> Result<()> {
    let app = Frame::open("/lod.html", "Supersample", 125).await?;
    app.wait("LOD demo ready", || Ok(!app.disabled("welcomeSample")?))
        .await?;
    app.click("welcomeSample")?;
    app.comparison_finished("LOD demo").await?;
    app.assert_gpu()?;
    app.settings("Supersample", 125).await?;
    for panel in 0..3 {
        assert_eq!(
            app.attribute(&format!("#status{panel}"), "data-state")?,
            "complete",
            "LOD panel {panel}"
        );
    }
    assert_eq!(app.text("meshCount")?, "2", "unique mesh count");
    assert_eq!(app.text("instanceCount")?, "3", "shared instance count");
    assert_eq!(app.value("mode")?, "live", "live camera is the default");
    assert!(app.hidden("extent")?, "manual extent hidden in live mode");
    app.click_query("#instances [data-instance='1']")?;
    assert_eq!(
        app.text("selectionCount")?,
        "Instance #1",
        "LOD instance selected"
    );
    assert!(
        app.count("#currentTiers .tier-row")? > 1,
        "planar tier visible"
    );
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
    app.generation_open(true)?;
    app.policy_value("Skip meshes below triangles", "1000000")?;
    app.click("zoomIn")?;
    app.wait("zoom with unapplied policy draft", || {
        Ok(app.ready_live()? && app.live_extent()? > fitted * 1.4)
    })
    .await?;
    assert!(
        app.text("filemeta")? == bake_identity && app.text("policyStatus")?.contains("Edited"),
        "zoom does not apply draft policy"
    );
    app.policy_button("Restore model defaults")?;
    app.generation_open(false)?;
    app.click("fit")?;
    app.wait("restore fitted camera", || {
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

    app.click("fit")?;
    app.set_value("tier", "1", &["change"])?;
    app.ready("first ordinal").await?;
    assert!(
        app.triangles(1)? < source,
        "first tier reduces actual geometry"
    );
    assert!(
        app.query_text("#currentTiers .tier-row.selected")?
            .starts_with("LOD 1"),
        "ordinal highlight current"
    );
    let original = app.cuts()?;
    verify_mesh_override(&app, source, original).await?;
    verify_budget_curve(&app).await?;
    verify_cluster_cuts(&app, source, original).await?;
    verify_lod_report(&app).await?;
    let visual = app.visual_report("lod").await?;
    assert_eq!(visual["context"]["executed_settings"]["ordinal"], 1);
    app.responsive(&[(390, 844), (320, 568)], &[]).await?;
    app.assert_gpu()
}

async fn verify_mesh_override(app: &Frame, source: u64, original: [u64; 2]) -> Result<()> {
    app.generation_open(true)?;
    app.policy_button("Customize mesh #0")?;
    assert!(
        app.text("policyEditor")?.contains("2 instances"),
        "override covers repeated mesh definitions"
    );
    let planar: HtmlInputElement = app.policy_label("Exact planar prepass")?.unchecked_into();
    if planar.checked() {
        planar.click();
    }
    Frame::set_element_value(
        app.query("#policyEditor .policy-tier select[aria-label='Tier triangle target units']")?,
        "triangles",
        &["change"],
    )?;
    app.policy_value("Triangles per mesh", "200")?;
    app.click("run")?;
    app.ready("apply exact triangle cap").await?;
    assert!(
        app.text("filemeta")?.contains("1 rebaked"),
        "cap rebakes only changed definition"
    );
    assert_eq!(
        app.triangles(2)?,
        original[1],
        "external baseline remains immutable"
    );
    while app.count("#policyEditor .policy-tier")? > 0 {
        app.policy_button("Remove")?;
    }
    assert!(!app.disabled("run")?, "edited model is applicable");
    app.click("run")?;
    app.ready("apply per-mesh LOD override").await?;
    assert_eq!(app.triangles(0)?, source, "source unchanged by policy");
    assert_eq!(
        app.triangles(2)?,
        original[1],
        "historical cut unchanged by policy"
    );
    assert!(
        app.triangles(1)? > original[0],
        "removing simplification restores selected mesh"
    );
    assert!(
        app.text("filemeta")?.contains("1 rebaked"),
        "only changed mesh rebaked"
    );
    assert!(
        app.text("selection")?.contains("Custom mesh override"),
        "applied override displayed"
    );
    app.policy_button("Restore model defaults")?;
    app.click("run")?;
    app.ready("restore defaults").await?;
    assert_eq!(
        app.cuts()?,
        original,
        "restored default policy reproduces original cuts"
    );
    let slider: HtmlInputElement = app.element("budgetSlider")?.unchecked_into();
    assert!(
        parse_number(&slider.max())? > 0.0,
        "threshold slider derived from model"
    );
    app.generation_open(false)
}

async fn verify_budget_curve(app: &Frame) -> Result<()> {
    app.set_value("mode", "budget", &["change"])?;
    app.ready("projected budget").await?;
    assert_eq!(
        app.count("#budgetCurve path.budget-series")?,
        2,
        "both cost/error curves"
    );
    app.set_value("curveScope", "selected", &["change"])?;
    let target: HtmlInputElement = app.element("triangleBudget")?.unchecked_into();
    assert_eq!(target.max(), "512", "selected mesh instance triangle count");
    app.set_value("triangleBudget", "512", &[])?;
    app.click("findCurrent")?;
    app.ready("solve feasible triangle budget").await?;
    assert!(
        app.text("triangleBudgetStatus")?
            .contains("First feasible cut"),
        "inverse reports feasible cut"
    );
    assert_eq!(
        parse_number(&app.value("budget")?)?.to_bits(),
        0.0f64.to_bits(),
        "source-sized budget needs zero error"
    );
    app.set_value("triangleBudget", "1", &[])?;
    app.click("findExternal")?;
    assert!(
        app.text("triangleBudgetStatus")?.contains("Unreachable"),
        "unreachable triangle count reported"
    );
    app.set_value("curveScope", "all", &["change"])?;
    assert_eq!(target.max(), "2048", "whole-model triangle count restored");
    click_plot(app)?;
    app.ready("choose projected error transition from plot")
        .await?;
    assert!(
        parse_number(&app.value("budget")?)? > 0.0,
        "plot pointer chose a positive transition"
    );
    app.set_value("tier", "1", &[])?;
    app.set_value("mode", "tier", &["change"])?;
    app.ready("restore ordinal mode").await
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "DOM mouse coordinates are integral CSS pixels within the test iframe"
)]
fn click_plot(app: &Frame) -> Result<()> {
    let plot = app.element("budgetCurve")?;
    let rect = plot.get_bounding_client_rect();
    let init = PointerEventInit::new();
    init.set_bubbles(true);
    init.set_button(0);
    init.set_client_x((rect.right() - 2.).round() as i32);
    init.set_client_y((rect.top() + 20.).round() as i32);
    plot.dispatch_event(&PointerEvent::new_with_event_init_dict("pointerdown", &init)?.into())?;
    Ok(())
}

async fn verify_cluster_cuts(app: &Frame, source: u64, original: [u64; 2]) -> Result<()> {
    app.generation_open(true)?;
    app.set_value("lodAlgorithm", "cluster", &["change"])?;
    app.policy_value("Max triangles per cluster", "32")?;
    app.policy_value("Cluster minimum triangles", "0")?;
    app.click("run")?;
    app.ready("bake cluster hierarchy").await?;
    assert!(
        app.text("currentMode")?.contains("Cluster DAG"),
        "cluster algorithm active"
    );
    assert!(
        app.text("selection")?.contains("Hierarchy depth"),
        "hierarchy diagnostics visible"
    );
    assert!(
        app.count("#currentTiers .tier-row")? >= 2,
        "finest cluster cut present"
    );
    assert!(
        app.query_text("#stats > :nth-child(2)")?
            .contains("Drawn clusters"),
        "cluster draw statistics visible"
    );
    assert_eq!(
        app.triangles(0)?,
        source,
        "source retained under cluster build"
    );
    assert_eq!(
        app.triangles(2)?,
        original[1],
        "baseline retained under cluster build"
    );
    app.set_value("tier", "0", &["change"])?;
    app.ready("exact source cluster level").await?;
    assert_eq!(
        app.triangles(1)?,
        source,
        "cluster source level retains exact source"
    );
    let tier: HtmlInputElement = app.element("tier")?.unchecked_into();
    app.set_value("tier", &tier.max(), &["change"])?;
    app.ready("coarse cluster DAG cut").await?;
    assert!(
        app.triangles(1)? < source,
        "coarse cluster DAG reduces geometry"
    );
    app.set_value("lodAlgorithm", "numeric", &["change"])?;
    app.click("run")?;
    app.ready("return to numeric tiers").await?;
    app.set_value("tier", "1", &["change"])?;
    app.ready("restore numeric comparison").await?;
    assert_eq!(
        app.cuts()?,
        original,
        "switching algorithm restores numeric settings"
    );
    app.generation_open(false)
}

async fn verify_lod_report(app: &Frame) -> Result<()> {
    let report = app.report().await?;
    assert_eq!(report["settings"]["ordinal"], 1, "executed tier exported");
    assert!(
        report["summary"]["mesh_catalogue"][0]["current"]
            .as_array()
            .is_some_and(|tiers| !tiers.is_empty()),
        "shared tiers exported"
    );
    assert!(
        report["summary"]["instances"]
            .as_array()
            .is_some_and(|instances| instances
                .iter()
                .all(|instance| instance.get("current").is_none())),
        "instances do not duplicate tiers"
    );
    assert_eq!(
        report["summary"]["config"]["default"]["targets"]
            .as_array()
            .map(Vec::len),
        Some(3),
        "default generation policy exported"
    );
    assert!(
        report["summary"]["config"]["overrides"]
            .as_object()
            .is_some_and(serde_json::Map::is_empty),
        "restored policy has no overrides"
    );
    Ok(())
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
