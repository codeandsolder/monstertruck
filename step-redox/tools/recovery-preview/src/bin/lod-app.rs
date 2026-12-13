#[cfg(target_arch = "wasm32")]
mod browser {
    use js_sys::{Array, Function};
    use monstertruck_inspection_model::browser::{
        InspectionView, VirtualRows, install_file_drop, listener::Listener, worker::WorkerClient,
    };
    use monstertruck_lod_preview::wasm::{
        BudgetPlot, LodBudgetCatalogue, LodBudgetCurve, PolicyEditor, demo_asset,
    };
    use monstertruck_recovery_preview::browser::{
        Dom, Result, callback, callback2, decode, encode, error, error_text, get, log, num,
        precise, precise_number, renderer_call, set, strval, text_file,
    };
    use serde_json::{Value, json};
    use std::{
        cell::{Cell, OnceCell, RefCell},
        rc::Rc,
    };
    use wasm_bindgen::{JsCast, JsValue, closure::Closure};
    use wasm_bindgen_futures::{JsFuture, spawn_local};
    use web_sys::{Element, Event, File, HtmlDetailsElement, HtmlElement};

    thread_local! { static APP: RefCell<Option<Rc<App>>> = const { RefCell::new(None) }; }
    fn array(v: &Value) -> &[Value] { v.as_array().map_or(&[], Vec::as_slice) }
    fn id(v: &Value) -> u32 {
        v.as_u64()
            .and_then(|n| u32::try_from(n).ok())
            .unwrap_or_default()
    }
    fn float(v: &Value) -> f64 { v.as_f64().unwrap_or_default() }

    struct Curve {
        handle: LodBudgetCurve,
        points: Vec<Value>,
    }
    impl Curve {
        fn new(catalogue: &LodBudgetCatalogue, scale: f64, scope: u32) -> Result<Self> {
            let handle = catalogue.curve(scale, scope)?;
            let points = serde_json::from_str(&handle.points()?).map_err(error)?;
            Ok(Self { handle, points })
        }
    }
    struct Curves {
        scale: f64,
        scope: u32,
        whole: Curve,
        selected: Option<Curve>,
    }
    impl Curves {
        fn active(&self) -> &Curve { self.selected.as_ref().unwrap_or(&self.whole) }
    }

    #[derive(Default)]
    struct State {
        request: u64,
        generation: u64,
        worker: Option<WorkerClient>,
        file: Option<File>,
        summary: Option<Value>,
        busy: bool,
        selected: u32,
        stages: [Option<Value>; 3],
        settings: Option<Value>,
        rerun: bool,
        completed: bool,
        render_errors: [Option<String>; 3],
        catalogue: Option<LodBudgetCatalogue>,
        curves: Option<Curves>,
        live_updates: u64,
        retained_updates: u64,
        viewport_failure: Option<String>,
    }
    struct App {
        dom: Dom,
        state: RefCell<State>,
        view: OnceCell<InspectionView>,
        editor: OnceCell<PolicyEditor>,
        plot: OnceCell<BudgetPlot>,
        rows: OnceCell<VirtualRows>,
        listeners: RefCell<Vec<Listener>>,
        projection_timer: Cell<Option<i32>>,
        projection_callback: OnceCell<Closure<dyn FnMut()>>,
    }
    impl App {
        fn view(&self) -> Result<&InspectionView> {
            self.view
                .get()
                .ok_or_else(|| error("Viewport not initialized"))
        }
        fn editor(&self) -> Result<&PolicyEditor> {
            self.editor
                .get()
                .ok_or_else(|| error("Policy editor not initialized"))
        }
        fn plot(&self) -> Result<&BudgetPlot> {
            self.plot
                .get()
                .ok_or_else(|| error("Budget plot not initialized"))
        }
        fn rows(&self) -> Result<&VirtualRows> {
            self.rows
                .get()
                .ok_or_else(|| error("Instance list not initialized"))
        }
        fn activity(&self, message: &str) {
            if let Err(cause) = self.dom.text("activity", message) {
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
        fn listen(
            self: &Rc<Self>,
            id: &str,
            name: &'static str,
            f: impl Fn(&Rc<Self>, Event) -> Result + 'static,
        ) -> Result {
            let weak = Rc::downgrade(self);
            let listener = Listener::bind(self.dom.node(id)?.as_ref(), name, move |event| {
                if let Some(app) = weak.upgrade()
                    && let Err(cause) = f(&app, event)
                {
                    app.fail(cause);
                }
            })?;
            self.listeners.borrow_mut().push(listener);
            Ok(())
        }
        fn live(&self) -> Result<bool> { Ok(self.dom.value("mode")? == "live") }
        fn extent(&self) -> Result<f64> {
            if self.live()? {
                Ok(self
                    .view()?
                    .projected_extent()?
                    .as_f64()
                    .unwrap_or(f64::NAN))
            } else {
                Ok(2.0_f64.powf(self.dom.number("extent")?))
            }
        }
        fn settings(&self) -> Result<Value> {
            let extent = self.extent()?;
            let budget = self.dom.number("budget")?;
            if !extent.is_finite() || extent <= 0.0 || !budget.is_finite() || budget < 0.0 {
                return Err(error("Enter finite nonnegative error and positive extent."));
            }
            let mode = self.dom.value("mode")?;
            let ordinal = if mode == "tier" {
                json!(self.dom.value("tier")?.parse::<u32>().map_err(error)?)
            } else {
                Value::Null
            };
            Ok(
                json!({"mode":mode,"extent":extent,"budget":budget,"samples":if self.dom.checked("measure")? {2048} else {0},"ordinal":ordinal}),
            )
        }
        fn extent_label(&self) -> Result {
            let extent = self.extent()?;
            self.dom
                .text("extentLabel", &format!("{} px", num(&json!(extent))))?;
            self.dom.text(
                "scale",
                &if self.live()? {
                    format!("{} px projected", num(&json!(extent)))
                } else {
                    String::new()
                },
            )?;
            if let Some(summary) = &self.state.borrow().summary {
                let span = float(&summary["frame"]["span_m"]);
                self.dom.text(
                    "modelScale",
                    &format!(
                        "Model extent {} m · {} px/m",
                        precise_number(span),
                        precise_number(extent / span)
                    ),
                )?;
            }
            Ok(())
        }
        fn live_status(&self) -> Result {
            if self.live()? {
                let state = self.state.borrow();
                self.dom.text("liveStatus", &format!("Live · {} cut updates · {} unchanged projections (retained GPU geometry){}", state.live_updates, state.retained_updates, if state.busy {" · updating"} else {""}))?;
            }
            Ok(())
        }
        fn cancel_projection(&self) {
            if let Some(timer) = self.projection_timer.take() {
                self.dom.window.clear_timeout_with_handle(timer);
            }
        }
        fn labels(&self) -> Result {
            self.extent_label()?;
            let live = self.live()?;
            let tier = self.dom.value("mode")? == "tier";
            self.dom.hide("extent", live)?;
            self.dom.hide("liveStatus", !live)?;
            if live {
                self.live_status()?;
            } else {
                self.cancel_projection();
                self.dom.text("liveStatus", "")?;
            }
            self.dom.text("tierLabel", &self.dom.value("tier")?)?;
            self.dom.hide("tierSetting", !tier)?;
            self.dom.hide("budgetSetting", tier)?;
            self.dom.hide("budgetSliderSetting", tier)?;
            self.refresh_thresholds()
        }
        fn live_option(&self) -> Result<Element> {
            self.dom
                .node("mode")?
                .query_selector("option[value='live']")?
                .ok_or_else(|| error("Missing live option"))
        }
        fn projection_changed(self: &Rc<Self>) -> Result {
            let available = self.view()?.projected_extent()?.as_f64().is_some();
            let option = self.live_option()?;
            let was_disabled = option.has_attribute("disabled");
            option.toggle_attribute_with_force("disabled", !available)?;
            if !available && self.live()? {
                self.dom.set_value("mode", "budget")?;
                self.labels()?;
                let update = {
                    let s = self.state.borrow();
                    s.summary.is_some() && !s.busy
                };
                if update {
                    self.update(false, false)?;
                }
                return Ok(());
            }
            if available && was_disabled && self.state.borrow().file.is_none() {
                self.dom.set_value("mode", "live")?;
                self.labels()?;
            }
            if !self.live()? {
                return Ok(());
            }
            self.extent_label()?;
            if self.state.borrow().summary.is_none() {
                return Ok(());
            }
            self.plot()?
                .set_budget(self.dom.number("budget")?.max(0.0), false)?;
            self.dom
                .text("budgetCaption", "Updating projected error curve…")?;
            self.cancel_projection();
            let cb = self
                .projection_callback
                .get()
                .ok_or_else(|| error("Missing projection callback"))?;
            self.projection_timer.set(Some(
                self.dom
                    .window
                    .set_timeout_with_callback_and_timeout_and_arguments_0(
                        cb.as_ref().unchecked_ref(),
                        100,
                    )?,
            ));
            self.controls()?;
            if !self.state.borrow().busy {
                self.update(false, true)?;
            }
            Ok(())
        }
        fn refresh_thresholds(&self) -> Result {
            let extent = self.extent()?;
            let mut s = self.state.borrow_mut();
            let Some(summary) = &s.summary else {
                return Ok(());
            };
            let scale = extent / float(&summary["frame"]["span_m"]);
            if !scale.is_finite() || scale <= 0.0 {
                return Ok(());
            }
            let scope = if self.dom.value("curveScope")? == "selected" {
                s.selected
            } else {
                0
            };
            let changed = s
                .curves
                .as_ref()
                .is_none_or(|c| c.scale != scale || c.scope != scope);
            if changed {
                let old = s.curves.take();
                let reset_count = old.as_ref().is_none_or(|c| c.scope != scope);
                let catalogue = s
                    .catalogue
                    .as_ref()
                    .ok_or_else(|| error("Missing baked catalogue"))?;
                let whole = match old {
                    Some(c) if c.scale == scale => c.whole,
                    _ => Curve::new(catalogue, scale, 0)?,
                };
                let selected = if scope != 0 {
                    Some(Curve::new(catalogue, scale, scope)?)
                } else {
                    None
                };
                let curves = Curves {
                    scale,
                    scope,
                    whole,
                    selected,
                };
                self.plot()?.set_curve(&curves.active().handle)?;
                let source = curves.active().handle.source();
                self.dom
                    .node("triangleBudget")?
                    .set_attribute("max", &source.to_string())?;
                if reset_count {
                    self.dom
                        .set_value("triangleBudget", &source.div_ceil(2).max(1).to_string())?;
                    self.dom.text("triangleBudgetStatus", "")?;
                }
                s.curves = Some(curves);
            }
            let curves = s.curves.as_ref().ok_or_else(|| error("Missing curves"))?;
            let points = &curves.whole.points;
            let budget = self.dom.number("budget")?;
            let index = points
                .partition_point(|p| float(&p["error"]) <= budget)
                .saturating_sub(1);
            self.dom
                .node("budgetSlider")?
                .set_attribute("max", &points.len().saturating_sub(1).to_string())?;
            self.dom.set_value("budgetSlider", &index.to_string())?;
            self.dom.text(
                "budgetLabel",
                &format!(
                    "{} cuts · {} px max",
                    points.len(),
                    points
                        .last()
                        .map_or_else(|| "—".into(), |p| precise(&p["error"]))
                ),
            )?;
            self.plot()?.set_budget(
                budget.max(0.0),
                !s.busy && self.dom.value("mode")? != "tier",
            )?;
            drop(s);
            self.extent_label()
        }
        fn controls(&self) -> Result {
            let s = self.state.borrow();
            let missing = s.summary.is_none();
            let timer = self.projection_timer.get().is_some();
            self.dom.disable("run", s.busy || s.file.is_none())?;
            self.dom.disable("cancel", !s.busy)?;
            self.dom.disable(
                "exportReport",
                s.busy
                    || !s.completed
                    || missing
                    || s.stages.iter().any(Option::is_none)
                    || self.editor()?.dirty(),
            )?;
            for name in [
                "mode",
                "extent",
                "budget",
                "tier",
                "measure",
                "budgetSlider",
            ] {
                self.dom.disable(name, s.busy || missing)?;
            }
            self.dom
                .disable("extent", s.busy || missing || self.live()?)?;
            self.dom
                .disable("budgetSlider", s.busy || missing || timer)?;
            self.editor()?.set_busy(s.busy)?;
            for name in [
                "curveScope",
                "triangleBudget",
                "findCurrent",
                "findExternal",
            ] {
                self.dom
                    .disable(name, s.busy || s.curves.is_none() || timer)?;
            }
            if let Some(option) = self
                .dom
                .node("curveScope")?
                .query_selector("option[value='selected']")?
            {
                option.toggle_attribute_with_force("disabled", s.selected == 0)?;
            }
            if s.selected == 0 {
                self.dom.set_value("curveScope", "all")?;
            }
            if s.curves.is_some() && !timer {
                self.plot()?.set_budget(
                    self.dom.number("budget")?.max(0.0),
                    !s.busy && self.dom.value("mode")? != "tier",
                )?;
            }
            Ok(())
        }
        fn new_worker(self: &Rc<Self>) -> Result {
            let generation = {
                let mut s = self.state.borrow_mut();
                s.worker.take();
                s.generation += 1;
                s.generation
            };
            let message = self.action(move |app, value| {
                if app.state.borrow().generation == generation {
                    app.worker_message(value)?;
                }
                Ok(())
            });
            let failure = self.action(move |app, value| {
                if app.state.borrow().generation == generation {
                    app.state.borrow_mut().busy = false;
                    app.activity(&format!("Worker error: {}", error_text(&value)));
                    app.controls()?;
                }
                Ok(())
            });
            self.state.borrow_mut().worker = Some(WorkerClient::new(
                "./lod-worker_loader.js",
                message,
                failure,
            )?);
            Ok(())
        }
        fn reset(&self) -> Result {
            self.cancel_projection();
            self.plot()?.clear()?;
            {
                let mut s = self.state.borrow_mut();
                s.summary = None;
                s.catalogue = None;
                s.curves = None;
                s.selected = 0;
                s.settings = None;
                s.stages = Default::default();
                s.render_errors = Default::default();
                s.completed = false;
                s.rerun = false;
                s.live_updates = 0;
                s.retained_updates = 0;
            }
            self.editor()?.reset(JsValue::NULL, JsValue::NULL)?;
            self.dom.set_value("curveScope", "all")?;
            self.dom.set_value("triangleBudget", "")?;
            self.dom.set_value("search", "")?;
            for name in ["triangleBudgetStatus", "modelScale"] {
                self.dom.text(name, "")?;
            }
            self.dom.text("budgetLabel", "—")?;
            renderer_call(self.view()?, "clear", &[])?;
            for panel in 0..3 {
                self.dom.status(panel, "idle", "Idle")?;
                self.render_stats(panel)?;
            }
            self.filter_instances()?;
            self.render_selection()?;
            self.view()?.invalidate()
        }
        fn open(self: &Rc<Self>, file: File, planar: Option<bool>, config: Value) -> Result {
            let new_asset = self
                .state
                .borrow()
                .file
                .as_ref()
                .is_none_or(|old| !js_sys::Object::is(old.as_ref(), file.as_ref()));
            if new_asset {
                self.dom.set_value(
                    "mode",
                    if self.view()?.projected_extent()?.is_null() {
                        "budget"
                    } else {
                        "live"
                    },
                )?;
                for (id, value) in [("extent", "9"), ("budget", "1"), ("tier", "0")] {
                    self.dom.set_value(id, value)?;
                }
                self.dom
                    .typed::<HtmlDetailsElement>("generation")?
                    .set_open(false);
            }
            self.new_worker()?;
            self.reset()?;
            let token = {
                let mut s = self.state.borrow_mut();
                s.request += 1;
                s.file = Some(file.clone());
                s.busy = true;
                s.request
            };
            self.labels()?;
            self.controls()?;
            self.dom.text("filename", &file.name())?;
            self.dom.text(
                "filemeta",
                &format!("{} KiB · Local asset", num(&json!(file.size() / 1024.0))),
            )?;
            self.dom.hide("welcome", true)?;
            if self.state.borrow().viewport_failure.is_none() {
                self.dom.hide("viewportError", true)?;
            }
            self.activity("Reading immutable mesh definitions…");
            let app = Rc::clone(self);
            spawn_local(async move {
                let result: Result = async {
                    JsFuture::from(app.view()?.ready()).await?;
                    if app.state.borrow().request != token {
                        return Ok(());
                    }
                    let available = app.view()?.projected_extent()?.as_f64().is_some();
                    app.live_option()?
                        .toggle_attribute_with_force("disabled", !available)?;
                    if new_asset {
                        app.dom
                            .set_value("mode", if available { "live" } else { "budget" })?;
                        app.labels()?;
                    }
                    let bytes = JsFuture::from(file.array_buffer()).await?;
                    if app.state.borrow().request != token {
                        return Ok(());
                    }
                    let settings = app.settings()?;
                    let mut request = settings.clone();
                    request["type"] = json!("open");
                    request["request"] = json!(token);
                    request["planar"] = json!(planar);
                    request["config"] = config;
                    request["panels"] = json!([0, 1, 2]);
                    let message = encode(&request)?;
                    set(&message, "bytes", &bytes)?;
                    let mut s = app.state.borrow_mut();
                    s.settings = Some(settings);
                    s.worker
                        .as_ref()
                        .ok_or_else(|| error("Missing worker"))?
                        .post_message(message, Some(Array::of1(&bytes)))
                }
                .await;
                if let Err(cause) = result
                    && app.state.borrow().request == token
                {
                    app.state.borrow_mut().busy = false;
                    app.fail(cause);
                    if let Err(cause) = app.controls() {
                        app.fail(cause);
                    }
                }
            });
            Ok(())
        }
        fn update(self: &Rc<Self>, apply: bool, live_only: bool) -> Result {
            let mut s = self.state.borrow_mut();
            let Some(file) = s.file.clone() else {
                return Ok(());
            };
            if s.busy {
                if !live_only {
                    s.rerun = true;
                }
                return Ok(());
            }
            if s.summary.is_none() {
                drop(s);
                if !live_only {
                    return self.open(file, None, decode(&self.editor()?.config()?)?);
                }
                return Ok(());
            }
            if apply && let Some(message) = self.editor()?.validate() {
                self.activity(&message);
                return Ok(());
            }
            let next = self.settings()?;
            let bake = apply && self.editor()?.dirty();
            let mut panels = if s.stages[0].is_some() {
                vec![1, 2]
            } else {
                vec![0, 1, 2]
            };
            if !bake
                && self.live()?
                && s.completed
                && panels.len() == 2
                && s.settings
                    .as_ref()
                    .is_some_and(|p| p["samples"] == next["samples"])
            {
                if s.settings.as_ref() == Some(&next) {
                    drop(s);
                    self.controls()?;
                    return Ok(());
                }
                let span = float(
                    &s.summary.as_ref().ok_or_else(|| error("Missing summary"))?["frame"]["span_m"],
                );
                let scale = float(&next["extent"]) / span;
                let budget = float(&next["budget"]);
                let mut changed = Vec::new();
                for panel in [1, 2] {
                    let retained =
                        if let (Some(cat), Some(stage)) = (&s.catalogue, &s.stages[panel]) {
                            serde_json::from_str::<Value>(&cat.reproject(
                                u32::try_from(panel).map_err(error)?,
                                scale,
                                budget,
                                &stage["selected"].to_string(),
                            )?)
                            .map_err(error)?
                        } else {
                            Value::Null
                        };
                    if !retained.is_null() {
                        if let Some(stage) = &mut s.stages[panel] {
                            if let Some(tiers) = stage["selected"].as_array_mut() {
                                for (tier, err) in tiers.iter_mut().zip(array(&retained["errors"]))
                                {
                                    tier["error_px"] = err.clone();
                                }
                            }
                            stage["max_error_px"] = retained["max_error_px"].clone();
                        }
                    } else {
                        changed.push(panel);
                    }
                }
                s.settings = Some(next.clone());
                drop(s);
                for panel in [1, 2] {
                    if !changed.contains(&panel) {
                        self.render_stats(u32::try_from(panel).map_err(error)?)?;
                    }
                }
                s = self.state.borrow_mut();
                panels = changed;
                if panels.is_empty() {
                    s.retained_updates += 1;
                    drop(s);
                    self.live_status()?;
                    return self.controls();
                }
            }
            s.settings = Some(next.clone());
            s.busy = true;
            s.completed = false;
            if self.live()? {
                s.live_updates += 1;
            }
            s.request += 1;
            let mut request = next;
            request["request"] = json!(s.request);
            request["type"] = json!(if bake { "bake" } else { "cut" });
            request["panels"] = json!(panels);
            if bake {
                request["config"] = decode(&self.editor()?.config()?)?;
            }
            let result = s
                .worker
                .as_ref()
                .ok_or_else(|| error("Missing worker"))?
                .post_message(encode(&request)?, None);
            drop(s);
            self.live_status()?;
            self.controls()?;
            result
        }
        fn worker_message(self: &Rc<Self>, value: JsValue) -> Result {
            let request = get(&value, "request")?.as_f64().unwrap_or(-1.0);
            if request != self.state.borrow().request as f64 {
                return Ok(());
            }
            match get(&value, "type")?.as_string().as_deref() {
                Some("defaults") => {
                    let defaults = get(&value, "defaults")?;
                    self.editor()?.reset(defaults.clone(), defaults)?;
                }
                Some("baking") => self.activity("Baking reusable LOD catalogues…"),
                Some("summary") => {
                    let summary = decode(&get(&value, "summary")?)?;
                    let catalogue = LodBudgetCatalogue::new(&summary.to_string())?;
                    self.plot()?.clear()?;
                    self.editor()?.load(encode(&summary)?)?;
                    let selected = self.state.borrow().selected;
                    self.editor()?.select(
                        array(&summary["instances"])
                            .iter()
                            .find(|i| id(&i["id"]) == selected)
                            .map(|i| id(&i["mesh"]) as usize),
                    )?;
                    self.dom.text(
                        "filemeta",
                        &format!(
                            "{} unique meshes · {} instances · {} ms bake · {} rebaked",
                            num(&summary["unique_meshes"]),
                            array(&summary["instances"]).len(),
                            num(&summary["bake_ms"]),
                            num(&summary["rebaked_meshes"])
                        ),
                    )?;
                    self.dom
                        .text("meshCount", &num(&summary["unique_meshes"]))?;
                    self.dom.text(
                        "instanceCount",
                        &array(&summary["instances"]).len().to_string(),
                    )?;
                    self.dom
                        .text("baseline", &strval(&summary["external_backend"]))?;
                    let config = &summary["config"];
                    self.dom.text(
                        "currentMode",
                        if !config["cluster"].is_null() {
                            "Cluster DAG · experimental"
                        } else if config["overrides"]
                            .as_object()
                            .is_some_and(|v| !v.is_empty())
                        {
                            "Custom per-mesh LOD policies"
                        } else if config["default"]["planar"].as_bool() == Some(true) {
                            "Exact planar + numeric tiers"
                        } else {
                            "Numeric index-only tiers"
                        },
                    )?;
                    self.dom.text("policyNote",if summary["policy"]=="vessel"{"Vessel defaults preserve alpha-tested and tiny meshes. Exact planar prepass is experimental for vessels."}else{"Static geometry defaults enable certified exact planar reduction. Edit generation settings to compare alternatives."})?;
                    let max = array(&summary["mesh_catalogue"])
                        .iter()
                        .map(|m| array(&m["current"]).len().max(array(&m["external"]).len()))
                        .max()
                        .unwrap_or_default();
                    self.dom
                        .node("tier")?
                        .set_attribute("max", &max.to_string())?;
                    {
                        let mut s = self.state.borrow_mut();
                        s.curves = None;
                        s.summary = Some(summary);
                        s.catalogue = Some(catalogue);
                    }
                    self.labels()?;
                    self.filter_instances()?;
                    self.render_selection()?;
                }
                Some("working") => {
                    let panel = id(&decode(&get(&value, "panel")?)?);
                    self.dom.status(panel, "working", "Running")?;
                    self.activity("Building comparison cut…");
                }
                Some("stage") => {
                    let panel = id(&decode(&get(&value, "panel")?)?);
                    let index = panel as usize;
                    if index >= 3 {
                        return Err(error("Invalid panel"));
                    }
                    let info = decode(&get(&value, "info")?)?;
                    let count = {
                        let mut s = self.state.borrow_mut();
                        s.stages[index] = Some(info);
                        s.render_errors[index] = None;
                        s.summary
                            .as_ref()
                            .map_or(0, |v| array(&v["instances"]).len())
                    };
                    let result = renderer_call(
                        self.view()?,
                        "set_mesh",
                        &[
                            JsValue::from(panel),
                            get(&value, "vertices")?,
                            get(&value, "groups")?,
                            JsValue::from(u32::try_from(count).map_err(error)?),
                        ],
                    );
                    if let Err(cause) = result {
                        self.state.borrow_mut().render_errors[index] = Some(error_text(&cause));
                        self.dom.status(panel, "error", "GPU error")?;
                        self.gpu_error(&error_text(&cause))?;
                    } else {
                        self.dom.status(panel, "complete", "Complete")?;
                    }
                    self.render_stats(panel)?;
                    self.apply_selection()?;
                    self.view()?.invalidate()?;
                }
                Some("done") => {
                    let rerun = {
                        let mut s = self.state.borrow_mut();
                        s.busy = false;
                        s.completed = true;
                        std::mem::take(&mut s.rerun)
                    };
                    self.live_status()?;
                    self.controls()?;
                    self.run_label()?;
                    self.activity("Comparison finished · Select a part to inspect every tier");
                    if rerun {
                        self.update(false, false)?;
                    } else if self.live()? {
                        self.update(false, true)?;
                    }
                }
                Some("error") => {
                    self.state.borrow_mut().busy = false;
                    self.controls()?;
                    self.activity(&format!("Error: {}", error_text(&get(&value, "error")?)));
                }
                _ => {}
            }
            Ok(())
        }
        fn gpu_error(&self, message: &str) -> Result {
            self.dom.hide("viewportError", false)?;
            self.dom
                .text("viewportError", &format!("WebGPU: {message}"))
        }
        fn run_label(&self) -> Result {
            self.dom.text(
                "run",
                if self.editor()?.dirty() {
                    "Apply LOD settings"
                } else {
                    "Apply & compare"
                },
            )
        }
        fn render_stats(&self, panel: u32) -> Result {
            let s = self.state.borrow();
            let index = panel as usize;
            let root = self
                .dom
                .node("stats")?
                .children()
                .item(panel)
                .ok_or_else(|| error("Missing stats panel"))?;
            root.set_text_content(None);
            let Some(stage) = &s.stages[index] else {
                return Ok(());
            };
            let count = s.stages[0].as_ref().map_or(0.0, |v| float(&v["triangles"]));
            self.dom
                .metric(&root, "Triangles", &num(&stage["triangles"]))?;
            self.dom.metric(
                &root,
                "Source retained",
                &if count > 0.0 {
                    format!(
                        "{}%",
                        num(&json!(100.0 * float(&stage["triangles"]) / count))
                    )
                } else {
                    "—".into()
                },
            )?;
            self.dom.metric(
                &root,
                "Max reported error",
                &format!("{} px", precise(&stage["max_error_px"])),
            )?;
            if panel == 1
                && s.summary
                    .as_ref()
                    .is_some_and(|v| !v["config"]["cluster"].is_null())
            {
                self.dom
                    .metric(&root, "Drawn clusters", &num(&stage["selected_clusters"]))?;
            }
            if panel != 0 && s.settings.as_ref().is_some_and(|v| id(&v["samples"]) != 0) {
                for (label, key, unit) in [
                    ("Sampled RMS", "sampled_rms_m", "m"),
                    ("Sampled max", "sampled_max_m", "m"),
                    ("Cut + sampling", "elapsed_ms", "ms"),
                ] {
                    self.dom
                        .metric(&root, label, &format!("{} {unit}", precise(&stage[key])))?;
                }
            }
            Ok(())
        }
        fn filter_instances(&self) -> Result {
            let query = self.dom.value("search")?.trim().to_lowercase();
            let rows = Array::new();
            if let Some(summary) = &self.state.borrow().summary {
                for i in array(&summary["instances"]) {
                    let text = format!(
                        "{} {} {} {}",
                        id(&i["id"]),
                        id(&i["part"]) + 1,
                        id(&i["mesh"]),
                        strval(&i["material"])
                    )
                    .to_lowercase();
                    if text.contains(&query) {
                        rows.push(&encode(i)?);
                    }
                }
            }
            self.rows()?.set_rows(rows, true)
        }
        fn instance_row(&self, value: JsValue) -> Result<Element> {
            let instance = decode(&value)?;
            let s = self.state.borrow();
            let mesh = id(&instance["mesh"]) as usize;
            let id = id(&instance["id"]);
            let button = self.dom.el("button", "tree-row virtual-row", None)?;
            button.set_attribute("data-instance", &id.to_string())?;
            button
                .class_list()
                .toggle_with_force("selected", id == s.selected)?;
            self.dom.append(&button, "span", "id", &format!("#{id}"))?;
            let triangles = s.summary.as_ref().map_or(Value::Null, |v| {
                v["mesh_catalogue"][mesh]["triangles"].clone()
            });
            self.dom.append(
                &button,
                "span",
                "instance-label",
                &format!(
                    "Part {} · {} · {} tris",
                    instance["part"].as_u64().unwrap_or_default() + 1,
                    strval(&instance["material"]),
                    num(&triangles)
                ),
            )?;
            Ok(button)
        }
        fn select(&self, selected: u32) -> Result {
            let mesh = {
                let mut s = self.state.borrow_mut();
                s.selected = selected;
                s.summary.as_ref().and_then(|v| {
                    array(&v["instances"])
                        .iter()
                        .find(|i| id(&i["id"]) == selected)
                        .map(|i| id(&i["mesh"]) as usize)
                })
            };
            self.editor()?.select(mesh)?;
            self.controls()?;
            self.refresh_thresholds()?;
            self.apply_selection()
        }
        fn apply_selection(&self) -> Result {
            let selected = self.state.borrow().selected;
            let ids = js_sys::Uint32Array::from(if selected == 0 {
                &[][..]
            } else {
                std::slice::from_ref(&selected)
            });
            for panel in 0..3u32 {
                renderer_call(
                    self.view()?,
                    "select",
                    &[JsValue::from(panel), ids.clone().into()],
                )?;
            }
            let rows = self
                .dom
                .node("instances")?
                .query_selector_all("[data-instance]")?;
            for i in 0..rows.length() {
                if let Some(row) = rows.item(i).and_then(|n| n.dyn_into::<Element>().ok()) {
                    row.class_list().toggle_with_force(
                        "selected",
                        row.get_attribute("data-instance")
                            .and_then(|v| v.parse::<u32>().ok())
                            == Some(selected),
                    )?;
                }
            }
            self.render_selection()?;
            self.view()?.invalidate()
        }
        fn render_selection(&self) -> Result {
            for name in ["selection", "currentTiers", "externalTiers"] {
                self.dom.clear(name)?;
            }
            let s = self.state.borrow();
            let root = self.dom.node("selection")?;
            let Some(summary) = &s.summary else {
                self.dom.text("selectionCount", "No instance selected")?;
                return self.dom.text(
                    "selection",
                    "Select geometry or a mesh instance to inspect its complete LOD sequence.",
                );
            };
            let Some(instance) = array(&summary["instances"])
                .iter()
                .find(|i| id(&i["id"]) == s.selected)
            else {
                self.dom.text("selectionCount", "No instance selected")?;
                return self.dom.text(
                    "selection",
                    "Select geometry or a mesh instance to inspect its complete LOD sequence.",
                );
            };
            self.dom
                .text("selectionCount", &format!("Instance #{}", s.selected))?;
            let mesh = id(&instance["mesh"]) as usize;
            let info = &summary["mesh_catalogue"][mesh];
            let cluster = &info["cluster"];
            let dl = self.dom.append(&root, "dl", "", "")?;
            let fields = [
                ("Part", (id(&instance["part"]) + 1).to_string()),
                ("Mesh definition", mesh.to_string()),
                ("Submesh", strval(&instance["submesh"])),
                ("Material", strval(&instance["material"])),
                ("Source triangles", num(&info["triangles"])),
                ("Mesh extent", format!("{} m", precise(&info["extent_m"]))),
                ("Referenced vertices", num(&info["referenced_vertices"])),
                ("Shared instances", strval(&info["instances"])),
                ("Instance scale bound", precise(&instance["scale"])),
                (
                    "Policy",
                    if summary["config"]["overrides"]
                        .get(mesh.to_string())
                        .is_some()
                    {
                        "Custom mesh override".into()
                    } else {
                        "Global defaults".into()
                    },
                ),
            ];
            for (k, v) in fields {
                self.dom.append(&dl, "dt", "", k)?;
                self.dom.append(&dl, "dd", "", &v)?;
            }
            if !cluster.is_null() {
                for (k, key) in [
                    ("Hierarchy depth", "levels"),
                    ("Stored clusters", "clusters"),
                    ("Hierarchy groups", "groups"),
                    ("Pinned groups", "pinned"),
                    ("Stored triangles", "stored_triangles"),
                    ("Snapped vertices", "snapped_vertices"),
                    ("Max snap displacement", "snap_error_m"),
                ] {
                    self.dom.append(&dl, "dt", "", k)?;
                    self.dom.append(
                        &dl,
                        "dd",
                        "",
                        &if key == "snap_error_m" {
                            format!("{} m", precise(&cluster[key]))
                        } else {
                            num(&cluster[key])
                        },
                    )?;
                }
            } else if !summary["config"]["cluster"].is_null() {
                self.dom.append(&dl, "dt", "", "Cluster hierarchy")?;
                self.dom
                    .append(&dl, "dd", "", "Excluded by generation policy")?;
            }
            for (panel, key, target) in [
                (1, "current", "currentTiers"),
                (2, "external", "externalTiers"),
            ] {
                let target = self.dom.node(target)?;
                let chosen = s.stages[panel]
                    .as_ref()
                    .and_then(|stage| {
                        array(&stage["selected"])
                            .iter()
                            .find(|i| id(&i["id"]) == s.selected)
                    })
                    .map(|i| id(&i["tier"]) as usize);
                let source = json!({"triangles":info["triangles"],"error_m":0.0});
                for (i, level) in std::iter::once(&source)
                    .chain(array(&info[key]))
                    .enumerate()
                {
                    let row = self.dom.append(
                        &target,
                        "button",
                        if chosen == Some(i) {
                            "list-row tier-row selected"
                        } else {
                            "list-row tier-row"
                        },
                        "",
                    )?;
                    row.set_attribute("data-tier", &i.to_string())?;
                    let name = if panel == 1 && !summary["config"]["cluster"].is_null() {
                        match i {
                            0 => "Source".into(),
                            1 => "Finest".into(),
                            _ => format!("Cut {}", i - 1),
                        }
                    } else {
                        format!("LOD {i}")
                    };
                    self.dom.append(&row, "span", "", &name)?;
                    self.dom.append(
                        &row,
                        "span",
                        "",
                        &format!(
                            "{} tris{}",
                            num(&level["triangles"]),
                            if level["clusters"].is_null() {
                                String::new()
                            } else {
                                format!(" · {} cl.", num(&level["clusters"]))
                            }
                        ),
                    )?;
                    self.dom.append(
                        &row,
                        "span",
                        "",
                        &format!("{} m", precise(&level["error_m"])),
                    )?;
                }
            }
            Ok(())
        }
        fn apply_budget(self: &Rc<Self>, budget: f64) -> Result {
            if self.state.borrow().busy || self.state.borrow().summary.is_none() {
                return Ok(());
            }
            if self.dom.value("mode")? == "tier" {
                self.dom.set_value("mode", "budget")?;
            }
            self.dom.set_value("budget", &budget.to_string())?;
            self.labels()?;
            self.update(false, false)
        }
        fn fit_budget(self: &Rc<Self>, panel: u32) -> Result {
            let s = self.state.borrow();
            if s.busy || self.projection_timer.get().is_some() {
                return Ok(());
            }
            let Some(curve) = s.curves.as_ref().map(Curves::active) else {
                return Ok(());
            };
            let count = self
                .dom
                .value("triangleBudget")?
                .parse::<usize>()
                .ok()
                .filter(|n| *n > 0);
            let Some(count) = count else {
                return self.dom.text(
                    "triangleBudgetStatus",
                    "Enter a positive integer triangle count.",
                );
            };
            let point: Value =
                serde_json::from_str(&curve.handle.budget_for(panel, count)?).map_err(error)?;
            let key = if panel == 1 { "current" } else { "external" };
            if point.is_null() {
                return self.dom.text("triangleBudgetStatus",&format!("Unreachable with baked tiers. Minimum {} triangles; edit generation targets.",curve.points.last().map_or_else(||"—".into(),|p|num(&p[key]))));
            }
            self.dom.text(
                "triangleBudgetStatus",
                &format!(
                    "First feasible cut: {} tris at {} px.",
                    num(&point[key]),
                    precise(&point["error"])
                ),
            )?;
            drop(s);
            self.apply_budget(float(&point["error"]))
        }
        fn cancel(&self) -> Result {
            self.cancel_projection();
            self.plot()?.clear()?;
            {
                let mut s = self.state.borrow_mut();
                s.request += 1;
                s.generation += 1;
                s.worker.take();
                s.busy = false;
                s.catalogue = None;
                s.curves = None;
                s.summary = None;
                s.rerun = false;
            }
            self.controls()?;
            self.activity("Cancelled · Update comparison to reopen the asset");
            Ok(())
        }
        fn report(&self) -> Result {
            let s = self.state.borrow();
            if s.busy
                || !s.completed
                || s.summary.is_none()
                || s.stages.iter().any(Option::is_none)
                || self.editor()?.dirty()
            {
                return Ok(());
            }
            let stages: Vec<_> = s
                .stages
                .iter()
                .zip(&s.render_errors)
                .map(|(info, render_error)| json!({"info":info,"render_error":render_error}))
                .collect();
            self.dom.download("lod-comparison.json",&json!({"schema":"monstertruck-lod-report-v3","viewport_failure":s.viewport_failure,"viewport_camera":decode(&self.view()?.camera()?)?,"summary":s.summary,"settings":s.settings,"stages":stages}))
        }
        fn bind(self: &Rc<Self>) -> Result {
            self.listen("search", "input", |a, _| a.filter_instances())?;
            self.listen("clear", "click", |a, _| a.select(0))?;
            for name in ["extent", "tier"] {
                self.listen(name, "input", |a, _| a.labels())?;
            }
            for name in ["extent", "tier", "budget", "mode", "measure"] {
                self.listen(name, "change", |a, _| {
                    a.labels()?;
                    a.update(false, false)?;
                    a.controls()
                })?;
            }
            self.listen("budgetSlider", "input", |a, _| {
                let index = a
                    .dom
                    .value("budgetSlider")?
                    .parse::<usize>()
                    .map_err(error)?;
                let budget = a
                    .state
                    .borrow()
                    .curves
                    .as_ref()
                    .and_then(|c| c.whole.points.get(index))
                    .map_or(0.0, |p| float(&p["error"]));
                a.dom.set_value("budget", &budget.to_string())?;
                a.refresh_thresholds()
            })?;
            self.listen("budget", "input", |a, _| a.refresh_thresholds())?;
            self.listen("curveScope", "change", |a, _| a.refresh_thresholds())?;
            self.listen("triangleBudget", "input", |a, _| {
                a.dom.text("triangleBudgetStatus", "")
            })?;
            self.listen("findCurrent", "click", |a, _| a.fit_budget(1))?;
            self.listen("findExternal", "click", |a, _| a.fit_budget(2))?;
            self.listen("budgetSlider", "change", |a, _| a.update(false, false))?;
            self.listen("run", "click", |a, _| a.update(true, false))?;
            self.listen("cancel", "click", |a, _| a.cancel())?;
            for name in ["open", "welcomeOpen"] {
                self.listen(name, "click", |a, _| {
                    a.dom.typed::<HtmlElement>("file")?.click();
                    Ok(())
                })?;
            }
            for name in ["sample", "welcomeSample"] {
                self.dom.disable(name, false)?;
                self.listen(name, "click", |a, _| {
                    a.open(
                        text_file("Procedural tank and panels.lod.json", &demo_asset()?)?,
                        Some(true),
                        Value::Null,
                    )
                })?;
            }
            self.listen("exportReport", "click", |a, _| a.report())?;
            self.listen("instances", "click", |a, event| {
                if let Some(node) = event
                    .target()
                    .and_then(|v| v.dyn_into::<Element>().ok())
                    .and_then(|v| v.closest("[data-instance]").ok().flatten())
                    && let Some(id) = node
                        .get_attribute("data-instance")
                        .and_then(|v| v.parse().ok())
                {
                    a.select(id)?;
                }
                Ok(())
            })?;
            for name in ["currentTiers", "externalTiers"] {
                self.listen(name, "click", |a, event| {
                    if a.state.borrow().busy {
                        return Ok(());
                    }
                    if let Some(node) = event
                        .target()
                        .and_then(|v| v.dyn_into::<Element>().ok())
                        .and_then(|v| v.closest("[data-tier]").ok().flatten())
                        && let Some(tier) = node.get_attribute("data-tier")
                    {
                        a.dom.set_value("mode", "tier")?;
                        a.dom.set_value("tier", &tier)?;
                        a.labels()?;
                        a.update(false, false)?;
                    }
                    Ok(())
                })?;
            }
            install_file_drop(
                "lod",
                self.dom.typed("file")?,
                self.action(|a, v| a.open(v.dyn_into()?, None, Value::Null)),
                self.action(|a, v| {
                    a.activity(&error_text(&v));
                    Ok(())
                }),
            )?;
            Ok(())
        }
    }
    pub(super) fn start() -> Result {
        console_error_panic_hook::set_once();
        let app = Rc::new(App {
            dom: Dom::new()?,
            state: RefCell::new(State::default()),
            view: OnceCell::new(),
            editor: OnceCell::new(),
            plot: OnceCell::new(),
            rows: OnceCell::new(),
            listeners: RefCell::new(Vec::new()),
            projection_timer: Cell::new(None),
            projection_callback: OnceCell::new(),
        });
        let weak = Rc::downgrade(&app);
        let pick = callback2(move |_, id| {
            if let Some(a) = weak.upgrade()
                && let Err(cause) = a.select(id.as_f64().unwrap_or_default() as u32)
            {
                a.fail(cause);
            }
        });
        let view=app.dom.view(json!([{"title":"Source geometry","subtitle":"Original authored vertices"},{"title":"Monstertruck LOD","subtitle":"Index-only tiers","subtitleId":"currentMode"},{"title":"External baseline","subtitle":"Historical whole-mesh LOD","subtitleId":"baseline"}]),&[
            ("onProjection",app.action(|a,_|a.projection_changed())),("onPick",pick),
            ("onError",app.action(|a,v|a.gpu_error(&error_text(&v)))),
            ("onRestored",app.action(|a,_|{if a.state.borrow().viewport_failure.is_none(){a.dom.hide("viewportError",true)?;}Ok(())})),
            ("onReady",app.action(|a,_|{a.activity("WebGPU ready · Open an asset");Ok(())})),
            ("onUnavailable",app.action(|a,v|{let message=error_text(&v);a.state.borrow_mut().viewport_failure=Some(message.clone());a.gpu_error(&format!("{message} · Reopen the app to restore rendering."))}))
        ])?;
        app.view
            .set(view)
            .map_err(|_| error("Duplicate viewport"))?;
        let editor = PolicyEditor::new(
            app.dom.node("policyEditor")?,
            app.dom.node("policyStatus")?,
            app.action(|a, _| {
                a.controls()?;
                a.run_label()
            }),
        )?;
        app.editor
            .set(editor)
            .map_err(|_| error("Duplicate editor"))?;
        let plot = BudgetPlot::new(
            app.dom.node("budgetCurve")?,
            app.dom.node("budgetCaption")?,
            app.action(|a, v| a.apply_budget(v.as_f64().ok_or_else(|| error("Missing budget"))?)),
        )?;
        app.plot.set(plot).map_err(|_| error("Duplicate plot"))?;
        let weak = Rc::downgrade(&app);
        let render = Closure::wrap(Box::new(move |value: JsValue| -> JsValue {
            match weak
                .upgrade()
                .ok_or_else(|| error("Retired application"))
                .and_then(|a| a.instance_row(value))
            {
                Ok(node) => node.into(),
                Err(cause) => wasm_bindgen::throw_val(cause),
            }
        }) as Box<dyn FnMut(JsValue) -> JsValue>)
        .into_js_value()
        .unchecked_into();
        app.rows
            .set(VirtualRows::new(app.dom.typed("instances")?, render, None)?)
            .map_err(|_| error("Duplicate list"))?;
        let weak = Rc::downgrade(&app);
        let projection = Closure::wrap(Box::new(move || {
            if let Some(a) = weak.upgrade() {
                a.projection_timer.set(None);
                if let Err(cause) = a.refresh_thresholds().and_then(|()| a.controls()) {
                    a.fail(cause);
                }
            }
        }) as Box<dyn FnMut()>);
        app.projection_callback
            .set(projection)
            .map_err(|_| error("Duplicate projection callback"))?;
        app.live_option()?.set_attribute("disabled", "")?;
        app.dom.set_value("mode", "budget")?;
        app.bind()?;
        app.labels()?;
        app.controls()?;
        APP.with(|owner| owner.replace(Some(app)));
        Ok(())
    }
}
#[cfg(target_arch = "wasm32")]
fn main() {
    if let Err(cause) = browser::start() {
        wasm_bindgen::throw_val(cause);
    }
}
#[cfg(not(target_arch = "wasm32"))]
fn main() {}
