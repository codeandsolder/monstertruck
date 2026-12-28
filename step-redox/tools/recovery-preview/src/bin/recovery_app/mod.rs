mod diagnostics;
mod evidence;
mod recovery_rows;
mod tree;

use js_sys::{Array, Function};
use monstertruck_inspection_model::{
    browser::{InspectionView, VirtualRows, listener::Listener, worker::WorkerClient},
    wasm::{AssemblyModel, DiagnosticsModel},
};
use monstertruck_recovery_preview::browser::{
    BrowserApp, Dom, Result, VisualReports, callback2, decode, encode, error, error_text, get, num,
    precise, renderer_call, set, strval,
};
use serde_json::{Value, json};
use std::{
    cell::{OnceCell, RefCell},
    collections::{HashMap, HashSet},
    rc::Rc,
};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use wasm_bindgen_futures::{JsFuture, spawn_local};
use web_sys::{Element, Event, File, HtmlElement, HtmlInputElement, Response};

const TITLES: [&str; 3] = ["Original tessellation", "Native recovery", "Mesh recovery"];
const IDENTITY: [f32; 9] = [1., 0., 0., 0., 1., 0., 0., 0., 1.];
thread_local! { static APP:RefCell<Option<Rc<App>>>=const{RefCell::new(None)}; }

fn array(v: &Value) -> &[Value] { v.as_array().map_or(&[], Vec::as_slice) }
fn text(v: &Value) -> &str { v.as_str().unwrap_or_default() }
fn number(v: &Value) -> f64 { v.as_f64().unwrap_or_default() }
fn index(v: &Value) -> usize {
    v.as_u64()
        .and_then(|n| usize::try_from(n).ok())
        .unwrap_or_default()
}
fn strings(v: &Value) -> impl Iterator<Item = &str> { array(v).iter().filter_map(Value::as_str) }
fn path(v: &Value) -> Vec<usize> {
    array(v)
        .iter()
        .filter_map(|v| v.as_u64().and_then(|n| usize::try_from(n).ok()))
        .collect()
}
fn path_key(path: &[usize]) -> String {
    path.iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join("/")
}
fn mm(v: &Value) -> String {
    if v.is_null() {
        "unknown".into()
    } else {
        format!("{} mm", precise(v))
    }
}
fn ms(v: &Value) -> String {
    if v.is_null() {
        "—".into()
    } else if number(v) < 1000.0 {
        format!("{} ms", num(v))
    } else {
        format!("{} s", num(&json!(number(v) / 1000.0)))
    }
}

#[derive(Default)]
struct Detail {
    entity_key: Option<String>,
    node_path: Option<Vec<usize>>,
    group_stage: Option<Rc<Value>>,
    group_id: Option<usize>,
    occurrence: Option<Value>,
    label: String,
    kind: String,
    description: String,
    sources: Vec<String>,
    refs: Vec<String>,
    record: Option<String>,
    record_error: Option<String>,
    record_pending: bool,
    faces: Value,
    polygons: Value,
    input_polygons: Value,
    surface_area: Value,
    parameters: Value,
}
#[derive(Default)]
struct ListState {
    linked: bool,
    rows: Vec<Value>,
    stage: Option<Rc<Value>>,
    feature: Option<Rc<Value>>,
}

struct State {
    worker: Option<WorkerClient>,
    request: u64,
    generation: u64,
    file: Option<File>,
    document_intent: u64,
    doc: Option<Value>,
    entities: HashMap<String, usize>,
    incoming: HashMap<String, Vec<String>>,
    source_roots: Vec<usize>,
    current_body: Option<Value>,
    pending_body: Option<String>,
    reopening: bool,
    stages: [Option<Rc<Value>>; 3],
    feature: Option<Rc<Value>>,
    native_ready: bool,
    busy: bool,
    pending_replay: Option<Option<Vec<usize>>>,
    active_replay: Option<Option<Vec<usize>>>,
    expanded_graph_paths: HashSet<String>,
    selected: HashSet<String>,
    selected_whole: bool,
    detail: Option<Detail>,
    entity_selection: u64,
    expanded: HashSet<String>,
    show_all: bool,
    tree_limit: usize,
    comparison_options: Option<Value>,
    comparison_body: Option<Value>,
    render_errors: [Option<String>; 3],
    viewport_failure: Option<String>,
    phase: &'static str,
    active_panel: Option<usize>,
    run_error: Option<String>,
    replay_issue: Option<String>,
    replay_pending: bool,
    assembly: AssemblyModel,
    assembly_meta: Value,
    assembly_expanded: HashSet<String>,
    assembly_rows: HashMap<String, Value>,
    source_mode: &'static str,
    current_occurrence: Option<Value>,
    assembly_axes: bool,
    lists: [ListState; 2],
    diagnostic_rows: Vec<Value>,
    selected_diagnostic: Option<Value>,
    examples: Vec<Value>,
}
impl State {
    fn new() -> Result<Self> {
        let assembly = AssemblyModel::new("[]")?;
        let assembly_meta = serde_json::from_str(&assembly.metadata()?).map_err(error)?;
        Ok(Self {
            worker: None,
            request: 0,
            generation: 0,
            file: None,
            document_intent: 0,
            doc: None,
            entities: HashMap::new(),
            incoming: HashMap::new(),
            source_roots: Vec::new(),
            current_body: None,
            pending_body: None,
            reopening: false,
            stages: Default::default(),
            feature: None,
            native_ready: false,
            busy: false,
            pending_replay: None,
            active_replay: None,
            expanded_graph_paths: HashSet::new(),
            selected: HashSet::new(),
            selected_whole: false,
            detail: None,
            entity_selection: 0,
            expanded: HashSet::new(),
            show_all: false,
            tree_limit: 800,
            comparison_options: None,
            comparison_body: None,
            render_errors: Default::default(),
            viewport_failure: None,
            phase: "idle",
            active_panel: None,
            run_error: None,
            replay_issue: None,
            replay_pending: false,
            assembly,
            assembly_meta,
            assembly_expanded: HashSet::new(),
            assembly_rows: HashMap::new(),
            source_mode: "step",
            current_occurrence: None,
            assembly_axes: true,
            lists: Default::default(),
            diagnostic_rows: Vec::new(),
            selected_diagnostic: None,
            examples: Vec::new(),
        })
    }
    fn entity(&self, key: &str) -> Option<&Value> {
        self.entities.get(key).and_then(|&i| {
            self.doc
                .as_ref()
                .and_then(|doc| array(&doc["entities"]).get(i))
        })
    }
    fn body_key(&self) -> Option<&str> {
        self.current_body.as_ref().and_then(|v| v["key"].as_str())
    }
    fn visible(&self, panel: usize) -> Option<&Rc<Value>> {
        if panel == 1 && self.feature.is_some() {
            self.feature.as_ref()
        } else {
            self.stages.get(panel).and_then(Option::as_ref)
        }
    }
    fn replace_assembly(&mut self, sections: &Value) -> Result {
        let sections = if sections.is_array() {
            sections.to_string()
        } else {
            "[]".into()
        };
        let assembly = AssemblyModel::new(&sections)?;
        self.assembly_meta = serde_json::from_str(&assembly.metadata()?).map_err(error)?;
        self.assembly = assembly;
        Ok(())
    }
    fn diagnostics_context(&self) -> String {
        json!({"phase":self.phase,"active_panel":self.active_panel,"render_errors":self.render_errors,"error":self.run_error,"replay_issue":self.replay_issue,"viewport_failure":self.viewport_failure}).to_string()
    }
    fn displayed_path(&self) -> Option<Vec<usize>> {
        if let Some(feature) = &self.feature {
            return Some(path(&feature["preview_path"]));
        }
        self.stages[1]
            .as_ref()
            .filter(|v| !v["root"].is_null())
            .map(|v| vec![index(&v["root"])])
    }
    fn replay_matches_selection(&self, replay: &Option<Vec<usize>>) -> bool {
        let Some(node_path) = self.detail.as_ref().and_then(|v| v.node_path.as_ref()) else {
            return false;
        };
        let expected = replay.clone().or_else(|| {
            self.stages[1]
                .as_ref()
                .map(|stage| vec![index(&stage["root"])])
        });
        self.pending_replay
            .as_ref()
            .is_none_or(|pending| pending == replay)
            && expected.as_ref() == Some(node_path)
    }
}
struct App {
    dom: Dom,
    issues: Rc<VisualReports>,
    state: RefCell<State>,
    diagnostics: RefCell<DiagnosticsModel>,
    view: OnceCell<InspectionView>,
    recovery_views: [OnceCell<VirtualRows>; 2],
    diagnostic_view: OnceCell<VirtualRows>,
    listeners: RefCell<Vec<Listener>>,
}
impl BrowserApp for App {
    fn dom(&self) -> &Dom { &self.dom }
    fn view_slot(&self) -> &OnceCell<InspectionView> { &self.view }
    fn listeners(&self) -> &RefCell<Vec<Listener>> { &self.listeners }
}
impl App {
    fn row_callback(
        self: &Rc<Self>,
        render: impl Fn(&Self, Value) -> Result<Element> + 'static,
    ) -> Function {
        let weak = Rc::downgrade(self);
        Closure::wrap(Box::new(move |value: JsValue| -> JsValue {
            let result = weak
                .upgrade()
                .ok_or_else(|| error("Retired application"))
                .and_then(|app| render(&app, decode(&value)?));
            match result {
                Ok(node) => node.into(),
                Err(cause) => wasm_bindgen::throw_val(cause),
            }
        }) as Box<dyn FnMut(JsValue) -> JsValue>)
        .into_js_value()
        .unchecked_into()
    }
    fn gpu_error(&self, message: &str) -> Result {
        self.dom.hide("viewportError", false)?;
        self.dom
            .text("viewportError", &format!("WebGPU: {message}"))
    }
    fn status(&self, panel: usize, state: &str, label: Option<&str>) -> Result {
        let label = label.unwrap_or(match state {
            "idle" => "Idle",
            "working" => "Running",
            "complete" => "Complete",
            "partial" => "Partial",
            "unrecovered" => "Unrecovered",
            "error" => "Error",
            "queued" => "Queued",
            _ => state,
        });
        self.dom
            .status(u32::try_from(panel).map_err(error)?, state, label)
    }
    fn update_scale(&self) -> Result {
        let s = self.state.borrow();
        let frame = s
            .stages
            .iter()
            .filter_map(Option::as_ref)
            .find_map(|v| v.get("frame").filter(|v| !v.is_null()));
        let label = frame.map_or_else(String::new, |v| {
            format!(
                "Body extent {}{}",
                mm(&v["span_mm"]),
                if self
                    .dom
                    .node("assemblyAxes")
                    .ok()
                    .and_then(|n| n.get_attribute("aria-pressed"))
                    .as_deref()
                    == Some("true")
                {
                    " · assembly axes"
                } else {
                    ""
                }
            )
        });
        self.dom.text("scale", &label)
    }
    fn orientation(&self) -> Result {
        let (transform, axes) = {
            let s = self.state.borrow();
            (
                s.current_occurrence
                    .as_ref()
                    .filter(|v| v["body"].as_str() == s.body_key())
                    .and_then(|v| v.get("transform_mm"))
                    .filter(|v| !v.is_null())
                    .cloned(),
                s.assembly_axes,
            )
        };
        let ready = self.view()?.controls_ready();
        let mut applied = transform.is_some() && axes && ready;
        self.dom.hide("assemblyAxes", transform.is_none())?;
        self.dom.disable("assemblyAxes", !ready)?;
        if ready {
            let matrix = if applied {
                transform
                    .as_ref()
                    .map(|v| {
                        array(v)
                            .iter()
                            .take(3)
                            .flat_map(|row| array(row).iter().take(3).map(|v| number(v) as f32))
                            .collect::<Vec<_>>()
                    })
                    .unwrap_or_default()
            } else {
                IDENTITY.to_vec()
            };
            if let Err(cause) = self
                .view()?
                .set_orientation(js_sys::Float32Array::from(matrix.as_slice()))
            {
                self.view()?
                    .set_orientation(js_sys::Float32Array::from(IDENTITY.as_slice()))?;
                applied = false;
                self.state.borrow_mut().assembly_axes = false;
                self.dom.disable("assemblyAxes", true)?;
                self.activity(&format!("Assembly orientation: {}", error_text(&cause)));
            }
        }
        self.dom
            .node("assemblyAxes")?
            .set_attribute("aria-pressed", if applied { "true" } else { "false" })?;
        self.update_scale()?;
        self.view()?.invalidate()
    }
    fn native_controls(&self) -> Result {
        let s = self.state.borrow();
        self.dom.hide("nativeReset", s.feature.is_none())?;
        self.dom.disable("nativeReset", s.busy || !s.native_ready)?;
        self.dom.text(
            "nativeMode",
            &s.feature.as_ref().map_or_else(
                || "STEP B-rep → constructive CAD".into(),
                |v| {
                    format!(
                        "Isolated node {} · Intermediate",
                        strval(&v["preview_node"])
                    )
                },
            ),
        )
    }
    fn set_busy(&self, value: bool) -> Result {
        {
            let mut s = self.state.borrow_mut();
            s.busy = value;
            self.dom.disable("cancel", !value)?;
            self.dom.disable("run", value || s.current_body.is_none())?;
            self.dom.disable(
                "body",
                value
                    || s.doc
                        .as_ref()
                        .is_none_or(|d| array(&d["bodies"]).is_empty()),
            )?;
            self.dom.disable(
                "exportReport",
                value || s.comparison_body.is_none() || s.stages.iter().all(Option::is_none),
            )?;
        }
        self.native_controls()?;
        self.render_selection()?;
        if !value {
            self.request_source_record()?;
        }
        Ok(())
    }
    fn reset_stages(&self) -> Result {
        self.diagnostics.borrow_mut().clear();
        {
            let mut s = self.state.borrow_mut();
            s.expanded_graph_paths.clear();
            s.pending_replay = None;
            s.stages = Default::default();
            s.render_errors = Default::default();
            s.comparison_options = None;
            s.comparison_body = None;
            s.feature = None;
            s.native_ready = false;
            s.phase = "idle";
            s.active_panel = None;
            s.run_error = None;
            s.replay_issue = None;
            s.replay_pending = false;
        }
        self.dom.disable("exportReport", true)?;
        self.native_controls()?;
        renderer_call(self.view()?, "clear", &[])?;
        for panel in 0..3 {
            self.status(panel, "idle", None)?;
            self.render_stats(panel)?;
        }
        self.clear_selection()?;
        self.render_recovery_lists()?;
        self.render_diagnostics(true)?;
        self.dom.text("scale", "")?;
        self.view()?.invalidate()
    }
    fn reset_document(&self) -> Result {
        {
            let mut s = self.state.borrow_mut();
            s.doc = None;
            s.entities.clear();
            s.incoming.clear();
            s.source_roots.clear();
            s.current_body = None;
            s.expanded.clear();
            s.tree_limit = 800;
            s.replace_assembly(&json!([]))?;
            s.assembly_expanded.clear();
            s.assembly_rows.clear();
            s.current_occurrence = None;
            s.assembly_axes = true;
        }
        self.source_mode("step", false)?;
        self.dom.set_value("search", "")?;
        self.dom.hide("sourceTabs", true)?;
        self.orientation()?;
        self.dom.text("entityCount", "—")?;
        self.dom.clear("body")?;
        self.dom
            .append(&self.dom.node("body")?, "option", "", "Reading document…")?;
        self.dom.text("bodymeta", "")?;
        self.dom.clear("tree")?;
        self.dom.append(
            &self.dom.node("tree")?,
            "div",
            "empty-note",
            "Parsing original STEP structure…",
        )?;
        self.reset_stages()
    }
    fn new_worker(self: &Rc<Self>) -> Result {
        let generation = {
            let mut s = self.state.borrow_mut();
            s.worker.take();
            s.generation += 1;
            if let Some(detail) = &mut s.detail {
                detail.record_pending = false;
            }
            s.native_ready = false;
            s.pending_replay = None;
            s.generation
        };
        self.native_controls()?;
        let message = self.action(move |a, value| {
            let current = a.state.borrow().generation == generation;
            if current {
                a.worker_message(value)?;
            }
            Ok(())
        });
        let failure = self.action(move |a, value| {
            let current = a.state.borrow().generation == generation;
            if current {
                a.worker_failed(&format!("Worker error: {}", error_text(&value)))?;
            }
            Ok(())
        });
        self.state.borrow_mut().worker = Some(WorkerClient::new(
            "./recovery-worker_loader.js",
            message,
            failure,
        )?);
        Ok(())
    }
    fn post(&self, message: Value) -> Result {
        self.state
            .borrow()
            .worker
            .as_ref()
            .ok_or_else(|| error("Missing recovery worker"))?
            .post_message(encode(&message)?, None)
    }
    fn read_file(self: &Rc<Self>, file: File, token: u64, wait_gpu: bool) {
        let app = Rc::clone(self);
        spawn_local(async move {
            let result: Result = async {
                if wait_gpu {
                    JsFuture::from(app.view()?.ready()).await?;
                }
                let bytes = JsFuture::from(file.array_buffer()).await?;
                if app.state.borrow().request != token {
                    return Ok(());
                }
                let message = encode(&json!({"type":"open","request":token}))?;
                set(&message, "bytes", &bytes)?;
                app.state
                    .borrow()
                    .worker
                    .as_ref()
                    .ok_or_else(|| error("Missing worker"))?
                    .post_message(message, Some(Array::of1(&bytes)))
            }
            .await;
            if let Err(cause) = result
                && app.state.borrow().request == token
            {
                app.fail(cause);
                if let Err(cause) = app.set_busy(false) {
                    app.fail(cause);
                }
            }
        });
    }
    fn open(self: &Rc<Self>, file: File) -> Result {
        let token = {
            let mut s = self.state.borrow_mut();
            s.document_intent += 1;
            s.file = Some(file.clone());
            s.request += 1;
            s.pending_body = None;
            s.reopening = false;
            s.request
        };
        self.new_worker()?;
        self.reset_document()?;
        self.set_busy(true)?;
        self.dom.text("filename", &file.name())?;
        self.dom.text(
            "filemeta",
            &format!("{} KiB · Local STEP", num(&json!(file.size() / 1024.0))),
        )?;
        self.dom.hide("welcome", true)?;
        self.activity("Reading STEP document…");
        self.read_file(file, token, true);
        Ok(())
    }
    fn fetch_examples(self: &Rc<Self>) {
        let app = Rc::clone(self);
        spawn_local(async move {
            let result: Result = async {
                let response: Response =
                    JsFuture::from(app.dom.window.fetch_with_str("./examples/index.json"))
                        .await?
                        .dyn_into()?;
                if !response.ok() {
                    return Err(error("Example manifest unavailable"));
                }
                let examples = decode(&JsFuture::from(response.json()?).await?)?;
                let picker = app.dom.node("sample")?;
                for entry in array(&examples) {
                    let option = app
                        .dom
                        .append(&picker, "option", "", text(&entry["title"]))?;
                    option.set_attribute("value", text(&entry["file"]))?;
                }
                app.state.borrow_mut().examples = array(&examples).to_vec();
                app.dom.disable("sample", false)
            }
            .await;
            if let Err(cause) = result {
                app.fail(cause);
            }
        });
    }
    fn sample(self: &Rc<Self>, name: Option<String>) -> Result {
        let (entry, intent) = {
            let mut s = self.state.borrow_mut();
            s.document_intent += 1;
            let entry = name
                .as_ref()
                .and_then(|name| s.examples.iter().find(|e| e["file"].as_str() == Some(name)))
                .or_else(|| s.examples.first())
                .cloned();
            (entry, s.document_intent)
        };
        let Some(entry) = entry else {
            return Err(error("Example unavailable"));
        };
        let app = Rc::clone(self);
        self.activity(&format!("Loading {}…", text(&entry["title"])));
        spawn_local(async move {
            let result: Result = async {
                let response: Response = JsFuture::from(
                    app.dom
                        .window
                        .fetch_with_str(&format!("./examples/{}", text(&entry["file"]))),
                )
                .await?
                .dyn_into()?;
                if !response.ok() {
                    return Err(error("Example download failed"));
                }
                let blob = JsFuture::from(response.blob()?).await?;
                if app.state.borrow().document_intent == intent {
                    let file = File::new_with_blob_sequence(
                        &Array::of1(&blob),
                        &format!("Example · {}.step", text(&entry["title"])),
                    )?;
                    app.open(file)?;
                }
                Ok(())
            }
            .await;
            if let Err(cause) = result
                && app.state.borrow().document_intent == intent
            {
                app.fail(cause);
            }
        });
        Ok(())
    }
    fn options(&self) -> Result<Option<Value>> {
        let tolerance = self.dom.number("tol")?;
        let chord = self.dom.number("chord")?;
        let min = |id| {
            self.dom
                .typed::<HtmlInputElement>(id)
                .map(|v| v.min().parse::<f64>().unwrap_or_default())
        };
        if !tolerance.is_finite()
            || tolerance < min("tol")?
            || !chord.is_finite()
            || chord < min("chord")?
        {
            self.activity(
                "Enter finite tolerances at or above the displayed minimum in millimetres",
            );
            return Ok(None);
        }
        let samples = if self.dom.checked("deviation")? {
            self.dom.number("samples")?
        } else {
            0.0
        };
        if self.dom.checked("deviation")?
            && (!samples.is_finite()
                || samples.fract() != 0.0
                || !(1.0..=1048576.0).contains(&samples))
        {
            self.activity("Choose a sample count between 1 and 1048576");
            return Ok(None);
        }
        Ok(Some(
            json!({"tolerance":tolerance,"chord":chord,"deviationSamples":samples as u32}),
        ))
    }
    fn run(&self) -> Result<bool> {
        let Some(body) = self.state.borrow().current_body.clone() else {
            return Ok(false);
        };
        let Some(options) = self.options()? else {
            return Ok(false);
        };
        self.reset_stages()?;
        let token = {
            let mut s = self.state.borrow_mut();
            s.request += 1;
            s.comparison_options = Some(options.clone());
            s.comparison_body = Some(body.clone());
            s.phase = "running";
            s.active_panel = None;
            s.request
        };
        self.set_busy(true)?;
        for panel in 0..3 {
            self.status(panel, "queued", None)?;
        }
        self.activity(&format!("Starting comparison for {}", text(&body["key"])));
        self.render_diagnostics(true)?;
        let mut message = options;
        message["type"] = json!("run");
        message["request"] = json!(token);
        message["section"] = body["section"].clone();
        message["id"] = body["id"].clone();
        self.post(message)?;
        Ok(true)
    }
    fn cancel(self: &Rc<Self>) -> Result {
        let Some(file) = self.state.borrow().file.clone() else {
            return Ok(());
        };
        {
            let mut s = self.state.borrow_mut();
            if s.phase == "running" {
                s.phase = "cancelled";
                s.active_panel = None;
            }
            if s.replay_pending {
                s.replay_issue = Some(
                    "Replay cancelled; rerun comparison to replay or restore geometry.".into(),
                );
                s.replay_pending = false;
            }
        }
        self.render_diagnostics(false)?;
        self.new_worker()?;
        let token = {
            let mut s = self.state.borrow_mut();
            s.request += 1;
            s.pending_body = s.body_key().map(str::to_owned);
            s.reopening = true;
            s.request
        };
        self.set_busy(true)?;
        self.activity("Computation cancelled · Reopening source index");
        for panel in 0..3 {
            if self.state.borrow().stages[panel].is_none() {
                self.status(panel, "idle", Some("Cancelled"))?;
            }
        }
        self.read_file(file, token, false);
        Ok(())
    }
    fn preview(&self, path: Option<Vec<usize>>) -> Result {
        let token = {
            let mut s = self.state.borrow_mut();
            if s.busy || !s.native_ready {
                return Ok(());
            }
            if let Some(detail) = &mut s.detail {
                detail.record_pending = false;
            }
            s.request += 1;
            s.active_replay = Some(path.clone());
            s.replay_pending = true;
            s.replay_issue = None;
            s.request
        };
        self.set_busy(true)?;
        self.render_diagnostics(false)?;
        self.post(json!({"type":"preview","request":token,"path":path}))
    }
    fn flush_replay(&self) -> Result {
        let next = {
            let mut s = self.state.borrow_mut();
            if s.busy || !s.native_ready {
                return Ok(());
            }
            let next = s.pending_replay.take();
            let displayed = s.feature.as_ref().map(|v| path(&v["preview_path"]));
            next.filter(|v| v != &displayed)
        };
        if let Some(path) = next {
            self.preview(path)?;
        }
        Ok(())
    }
    fn worker_failed(&self, message: &str) -> Result {
        {
            let mut s = self.state.borrow_mut();
            s.pending_replay = None;
            if s.phase == "running" {
                s.phase = "failed";
                s.active_panel = None;
            }
            if s.replay_pending {
                s.replay_issue = Some(message.into());
                s.replay_pending = false;
            } else {
                s.run_error = Some(message.into());
            }
        }
        self.activity(message);
        self.set_busy(false)?;
        self.render_diagnostics(false)
    }
    fn upload(&self, panel: usize, info: &Value, value: &JsValue) -> Result {
        renderer_call(
            self.view()?,
            "set_mesh",
            &[
                JsValue::from(u32::try_from(panel).map_err(error)?),
                get(value, "vertices")?,
                get(value, "groups")?,
                JsValue::from(u32::try_from(array(&info["groups"]).len()).map_err(error)?),
            ],
        )
    }
    fn document(&self, doc: Value) -> Result {
        let was_cancelled;
        {
            let mut s = self.state.borrow_mut();
            s.entities.clear();
            s.incoming.clear();
            s.source_roots.clear();
            for (i, e) in array(&doc["entities"]).iter().enumerate() {
                let key = text(&e["key"]).to_owned();
                s.entities.insert(key.clone(), i);
                for child in strings(&e["references"]) {
                    s.incoming
                        .entry(child.to_owned())
                        .or_default()
                        .push(key.clone());
                }
                if strings(&e["kinds"]).any(|k| {
                    matches!(
                        k,
                        "PRODUCT"
                            | "SHAPE_DEFINITION_REPRESENTATION"
                            | "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                    )
                }) {
                    s.source_roots.push(i);
                }
            }
            s.replace_assembly(&doc["assemblies"])?;
            self.dom.hide(
                "sourceTabs",
                array(&s.assembly_meta["roots"]).is_empty()
                    && array(&s.assembly_meta["notes"]).is_empty(),
            )?;
            if !s.reopening {
                s.assembly_expanded = strings(&s.assembly_meta["roots"])
                    .map(str::to_owned)
                    .collect();
                s.source_mode = if s.assembly_meta["has_usages"] == true {
                    "assembly"
                } else {
                    "step"
                };
            }
            self.dom
                .text("entityCount", &array(&doc["entities"]).len().to_string())?;
            self.dom.text(
                "filemeta",
                &format!(
                    "{} KiB · {} solids · {} parse",
                    num(&json!(number(&doc["bytes"]) / 1024.0)),
                    array(&doc["bodies"]).len(),
                    ms(&doc["parse_ms"])
                ),
            )?;
            self.dom.clear("body")?;
            let picker = self.dom.node("body")?;
            for body in array(&doc["bodies"]) {
                let key = text(&body["key"]);
                let label = s
                    .entities
                    .get(key)
                    .and_then(|&i| array(&doc["entities"]).get(i))
                    .map_or("", |v| text(&v["label"]));
                let option = self
                    .dom
                    .append(&picker, "option", "", &format!("{key} {label}"))?;
                option.set_attribute("value", key)?;
            }
            was_cancelled = s.reopening;
            s.reopening = false;
            s.current_body = array(&doc["bodies"])
                .iter()
                .find(|b| b["key"].as_str() == s.pending_body.as_deref())
                .or_else(|| array(&doc["bodies"]).first())
                .cloned();
            s.pending_body = None;
            s.doc = Some(doc);
            if let Some(key) = s.body_key().map(str::to_owned) {
                self.dom.set_value("body", &key)?;
                s.expanded.insert(key);
            }
        }
        let mode = self.state.borrow().source_mode;
        self.source_mode(mode, false)?;
        self.body_meta()?;
        self.render_tree()?;
        self.set_busy(false)?;
        if self.state.borrow().current_body.is_none() {
            self.activity(
                "No supported manifold solid in this document; STEP graph remains available",
            );
        } else if was_cancelled {
            self.activity("Cancelled · Run comparison to restart");
        } else {
            self.run()?;
        }
        Ok(())
    }
    fn worker_message(&self, value: JsValue) -> Result {
        if get(&value, "request")?.as_f64() != Some(self.state.borrow().request as f64) {
            return Ok(());
        }
        let kind = get(&value, "type")?.as_string().unwrap_or_default();
        let panel = get(&value, "panel")?.as_f64().unwrap_or_default() as usize;
        if panel >= 3 {
            return Err(error("Invalid panel"));
        }
        match kind.as_str() {
            "document" => self.document(decode(&get(&value, "summary")?)?)?,
            "working" => {
                self.state.borrow_mut().active_panel = Some(panel);
                self.status(panel, "working", None)?;
                self.activity(&format!("{} · Computing in WASM worker", TITLES[panel]));
            }
            "stage" => {
                let info = Rc::new(decode(&get(&value, "info")?)?);
                let diagnostic = get(&value, "diagnostics")?
                    .as_string()
                    .ok_or_else(|| error("Missing stage diagnostics"))?;
                self.diagnostics
                    .borrow_mut()
                    .set_stage(panel, &diagnostic)?;
                {
                    let mut s = self.state.borrow_mut();
                    s.stages[panel] = Some(Rc::clone(&info));
                    if panel == 1 {
                        s.feature = None;
                        s.native_ready = !info["root"].is_null();
                    }
                }
                self.native_controls()?;
                self.status(panel, text(&info["status"]), None)?;
                if let Err(cause) = self.upload(panel, &info, &value) {
                    let message = error_text(&cause);
                    self.state.borrow_mut().render_errors[panel] = Some(message.clone());
                    self.status(panel, "error", Some("GPU error"))?;
                    self.gpu_error(&message)?;
                }
                self.update_scale()?;
                if panel == 0 {
                    let occurrence = self
                        .state
                        .borrow()
                        .detail
                        .as_ref()
                        .and_then(|d| d.occurrence.clone());
                    if let Some(occurrence) = occurrence {
                        let center = self.occurrence_center(&occurrence, &info["frame"])?;
                        if let Some(detail) = &mut self.state.borrow_mut().detail {
                            detail.parameters["center_in_root_mm"] = center;
                        }
                    }
                }
                self.render_stats(panel)?;
                self.render_recovery_lists()?;
                self.apply_selection()?;
            }
            "entity-record" => {
                let selected = get(&value, "selection")?.as_f64();
                let key = get(&value, "key")?.as_string();
                let mut s = self.state.borrow_mut();
                if selected == Some(s.entity_selection as f64)
                    && let Some(detail) = &mut s.detail
                    && detail.entity_key == key
                {
                    detail.record_pending = false;
                    detail.record = get(&value, "text")?.as_string();
                    detail.record_error = get(&value, "error")?.as_string();
                    drop(s);
                    self.render_selection()?;
                }
                return Ok(());
            }
            "feature-working" => {
                self.activity("Replaying constructive node · Computing in WASM worker")
            }
            "feature" => {
                let info = Rc::new(decode(&get(&value, "info")?)?);
                let replay = (!info["preview_path"].is_null()).then(|| path(&info["preview_path"]));
                if !self.state.borrow().replay_matches_selection(&replay) {
                    return Ok(());
                }
                if index(&info["triangles"]) == 0 {
                    let mut issue = strings(&info["notes"]).collect::<Vec<_>>().join(" · ");
                    if issue.is_empty() {
                        issue = "No solid geometry for this node".into();
                    }
                    self.state.borrow_mut().replay_issue = Some(issue.clone());
                    self.activity(&issue);
                    return self.render_diagnostics(false);
                }
                if let Err(cause) = self.upload(1, &info, &value) {
                    let message = error_text(&cause);
                    self.gpu_error(&message)?;
                    let issue = format!("Feature upload failed: {message}");
                    self.state.borrow_mut().replay_issue = Some(issue.clone());
                    self.activity(&issue);
                    return self.render_diagnostics(false);
                }
                let diagnostic = get(&value, "diagnostics")?
                    .as_string()
                    .ok_or_else(|| error("Missing replay diagnostics"))?;
                let feature = !info["preview_node"].is_null();
                {
                    let mut s = self.state.borrow_mut();
                    s.feature = feature.then(|| Rc::clone(&info));
                    if feature {
                        self.diagnostics.borrow_mut().set_replay(&diagnostic)?;
                    } else {
                        self.diagnostics.borrow_mut().set_stage(1, &diagnostic)?;
                        s.stages[1] = Some(Rc::clone(&info));
                        s.render_errors[1] = None;
                    }
                }
                self.status(
                    1,
                    text(&info["status"]),
                    feature.then_some(if info["status"] == "partial" {
                        "Partial replay"
                    } else {
                        "Intermediate"
                    }),
                )?;
                self.native_controls()?;
                self.render_stats(1)?;
                self.render_recovery_lists()?;
                self.apply_selection()?;
                self.activity(if feature {
                    "Intermediate replay · Final body proof does not apply"
                } else {
                    "Full recovered solid restored"
                });
            }
            "feature-error" => {
                let matches = {
                    let s = self.state.borrow();
                    s.active_replay
                        .as_ref()
                        .is_some_and(|p| s.replay_matches_selection(p))
                };
                if matches {
                    let issue = error_text(&get(&value, "error")?);
                    self.state.borrow_mut().replay_issue = Some(issue.clone());
                    self.activity(&format!("Feature replay: {issue}"));
                }
            }
            "feature-done" => {
                let superseded = {
                    let mut s = self.state.borrow_mut();
                    let superseded = s
                        .active_replay
                        .as_ref()
                        .is_none_or(|p| !s.replay_matches_selection(p));
                    s.active_replay = None;
                    s.replay_pending = false;
                    superseded
                };
                self.set_busy(false)?;
                self.flush_replay()?;
                let s = self.state.borrow();
                if superseded && !s.busy {
                    self.activity(if s.feature.is_some() {
                        "Selection changed · Intermediate replay retained"
                    } else {
                        "Full recovered solid restored"
                    });
                }
            }
            "stage-error" => {
                let issue = error_text(&get(&value, "error")?);
                self.diagnostics
                    .borrow_mut()
                    .set_failure(panel, issue.clone())?;
                self.state.borrow_mut().stages[panel] = Some(Rc::new(
                    json!({"status":"error","notes":[issue],"groups":[],"nodes":[]}),
                ));
                self.status(panel, "error", None)?;
                self.render_stats(panel)?;
                self.render_recovery_lists()?;
                self.apply_selection()?;
            }
            "done" => {
                {
                    let mut s = self.state.borrow_mut();
                    s.phase = "finished";
                    s.active_panel = None;
                }
                self.set_busy(false)?;
                self.activity("Comparison finished · Select geometry or a source entity to inspect correspondence");
                self.flush_replay()?;
            }
            "error" => {
                let message = error_text(&get(&value, "error")?);
                self.worker_failed(&format!("Error: {message}"))?;
                if self.state.borrow().doc.is_none() {
                    self.dom.clear("tree")?;
                    self.dom
                        .append(&self.dom.node("tree")?, "div", "note", &message)?;
                }
            }
            _ => {}
        }
        self.render_diagnostics(false)
    }
    fn report_issue(&self) -> Result {
        let context = {
            let s = self.state.borrow();
            let body = s.comparison_body.as_ref().or(s.current_body.as_ref());
            let mut selected: Vec<_> = s.selected.iter().take(256).cloned().collect();
            selected.sort_unstable();
            json!({
                "inspector":"recovery",
                "file":{"name":s.file.as_ref().map(File::name),"bytes":s.file.as_ref().map(|f| f.size())},
                "body":body.map(|b| json!({"key":b["key"],"section":b["section"],"id":b["id"]})),
                "current_body":s.current_body.as_ref().map(|b| json!({"key":b["key"],"section":b["section"],"id":b["id"]})),
                "phase":s.phase,
                "busy":s.busy,
                "executed_settings":s.comparison_options,
                "visible_controls":{"tessellation":self.dom.value("tol")?,"chord_budget":self.dom.value("chord")?,"deviation":self.dom.checked("deviation")?,"samples":self.dom.value("samples")?},
                "selection":{"ids":selected,"total":s.selected.len(),"whole":s.selected_whole,
                    "entity":s.detail.as_ref().and_then(|d| d.entity_key.as_ref()),
                    "node_path":s.detail.as_ref().and_then(|d| d.node_path.as_ref()),
                    "group":s.detail.as_ref().and_then(|d| d.group_id)},
                "active_panel":s.active_panel,
                "replay":{"active":s.active_replay,"pending":s.replay_pending},
                "assembly":{"axes":s.assembly_axes,"occurrence":s.current_occurrence.as_ref().map(|o| json!({"key":o["key"],"body":o["body"],"path":o["path"]}))},
                "panels":s.stages.iter().map(|stage| stage.is_some()).collect::<Vec<_>>(),
                "diagnostic_selected":s.selected_diagnostic.as_ref().map(|row| json!({"panel":row["panel"],"kind":row["kind"],"group":row["group"],"row":row["row_index"]})),
                "panel_render_failure":s.render_errors.iter().map(Option::is_some).collect::<Vec<_>>(),
            })
        };
        self.issues
            .capture(self.view()?, "Monstertruck Recovery Lab", context)
    }

    fn report(&self) -> Result {
        let s = self.state.borrow();
        if s.busy {
            return Ok(());
        }
        let (Some(body), Some(options)) = (&s.comparison_body, &s.comparison_options) else {
            return Ok(());
        };
        let stages:Vec<_>=s.stages.iter().zip(&s.render_errors).zip(TITLES).map(|((info,render_error),panel)|json!({"panel":panel,"info":info.as_deref(),"render_error":render_error})).collect();
        let occurrence = s
            .current_occurrence
            .as_ref()
            .filter(|v| v["body"] == body["key"])
            .cloned();
        let mut occurrence = occurrence.unwrap_or(Value::Null);
        if !occurrence.is_null() {
            occurrence["displayed_in_assembly_axes"] = json!(
                self.dom
                    .node("assemblyAxes")?
                    .get_attribute("aria-pressed")
                    .as_deref()
                    == Some("true")
            );
            let frame = s.stages[0].as_ref().map_or(&Value::Null, |v| &v["frame"]);
            occurrence["center_in_root_mm"] = Self::occurrence_center_with(&s, &occurrence, frame)?;
        }
        let execution: Value = serde_json::from_str(
            &self
                .diagnostics
                .borrow()
                .execution(&s.diagnostics_context())?,
        )
        .map_err(error)?;
        self.dom.download(&format!("recovery-{}-{}.json",strval(&body["section"]),strval(&body["id"])),&json!({"schema":"monstertruck-recovery-comparison-v3","viewport_failure":s.viewport_failure,"viewport_camera":decode(&self.view()?.camera()?)?,"execution":execution,"source":{"name":s.file.as_ref().map(File::name),"bytes":s.doc.as_ref().map(|v|&v["bytes"]),"encoding":s.doc.as_ref().map(|v|&v["encoding"]),"body":body},"settings":{"tessellation_mm":options["tolerance"],"mesh_chord_budget_mm":options["chord"],"deviation_samples_per_direction":options["deviationSamples"]},"stages":stages,"intermediate_preview":s.feature.as_deref(),"assembly_occurrence":occurrence}))
    }
    fn bind(self: &Rc<Self>) -> Result {
        self.listen("assemblyAxes", "click", |a, _| {
            let axes = a.state.borrow().assembly_axes;
            a.state.borrow_mut().assembly_axes = !axes;
            a.orientation()
        })?;
        self.listen("deviation", "change", |a, _| {
            a.dom.hide("sampleBudget", !a.dom.checked("deviation")?)
        })?;
        self.listen("body", "change", |a, _| a.change_body())?;
        self.listen("run", "click", |a, _| {
            a.run()?;
            Ok(())
        })?;
        self.listen("cancel", "click", |a, _| a.cancel())?;
        self.listen("nativeReset", "click", |a, _| {
            let root = a.state.borrow().stages[1].as_ref().and_then(|v| {
                array(&v["nodes"])
                    .iter()
                    .find(|node| node["id"] == v["root"])
                    .cloned()
            });
            if let Some(node) = root {
                let root = index(&node["id"]);
                a.pick_node(&node, vec![root])?;
            }
            Ok(())
        })?;
        self.listen("exportReport", "click", |a, _| a.report())?;
        self.listen("reportIssue", "click", |a, _| a.report_issue())?;
        for name in ["open", "welcomeOpen"] {
            self.listen(name, "click", |a, _| {
                a.dom.typed::<HtmlElement>("file")?.click();
                Ok(())
            })?;
        }
        self.listen("welcomeSample", "click", |a, _| a.sample(None))?;
        self.listen("sample", "change", |a, _| {
            let name = a.dom.value("sample")?;
            a.dom.set_value("sample", "")?;
            if !name.is_empty() {
                a.sample(Some(name))?;
            }
            Ok(())
        })?;
        self.bind_file_drop("step", |a, file| a.open(file))?;
        self.bind_tree()?;
        self.bind_evidence()?;
        self.bind_recovery_rows()?;
        self.bind_diagnostics()
    }
}
pub(super) fn start() -> Result {
    console_error_panic_hook::set_once();
    let dom = Dom::new()?;
    let issues = VisualReports::new(dom.clone())?;
    let app = Rc::new(App {
        dom,
        issues,
        state: RefCell::new(State::new()?),
        diagnostics: RefCell::new(DiagnosticsModel::new()),
        view: OnceCell::new(),
        recovery_views: Default::default(),
        diagnostic_view: OnceCell::new(),
        listeners: RefCell::new(Vec::new()),
    });
    let weak = Rc::downgrade(&app);
    let pick = callback2(move |panel, group| {
        if let Some(a) = weak.upgrade() {
            let group = group.as_f64().unwrap_or_default() as usize;
            let result = if group == 0 {
                a.clear_selection()
            } else {
                a.pick_group(panel.as_f64().unwrap_or_default() as usize, group)
            };
            if let Err(cause) = result {
                a.fail(cause);
            }
        }
    });
    let view=app.dom.view(json!([{"title":TITLES[0],"subtitle":"STEP B-rep → triangles"},{"title":TITLES[1],"subtitle":"STEP B-rep → constructive CAD","subtitleId":"nativeMode"},{"title":TITLES[2],"subtitle":"Triangles → analytic surfaces"}]),&[
        ("onPick",pick),("onError",app.action(|a,v|a.gpu_error(&error_text(&v)))),
        ("onRestored",app.action(|a,_|{if a.state.borrow().viewport_failure.is_none(){a.dom.hide("viewportError",true)?;}Ok(())})),
        ("onReady",app.action(|a,_|{a.orientation()?;a.activity("WebGPU ready · Open a STEP document");Ok(())})),
        ("onUnavailable",app.action(|a,v|{let message=error_text(&v);a.state.borrow_mut().viewport_failure=Some(message.clone());a.gpu_error(&format!("{message} · Reopen the app to restore rendering."))?;a.orientation()?;a.render_diagnostics(false)}))
    ])?;
    app.view
        .set(view)
        .map_err(|_| error("Duplicate viewport"))?;
    for (i, name) in ["constructive", "regions"].into_iter().enumerate() {
        let panel = i + 1;
        let render = app.row_callback(move |a, v| a.recovery_row(&v, panel));
        app.recovery_views[i]
            .set(VirtualRows::new(app.dom.typed(name)?, render, None)?)
            .map_err(|_| error("Duplicate recovery list"))?;
    }
    app.diagnostic_view
        .set(VirtualRows::new(
            app.dom.typed("diagnosticList")?,
            app.row_callback(|a, v| a.diagnostic_row(&v)),
            None,
        )?)
        .map_err(|_| error("Duplicate diagnostics list"))?;
    app.bind()?;
    for panel in 0..3 {
        app.render_stats(panel)?;
    }
    app.render_recovery_lists()?;
    app.render_diagnostics(true)?;
    app.fetch_examples();
    APP.with(|owner| owner.replace(Some(app)));
    Ok(())
}
