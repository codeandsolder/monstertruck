use super::tree::row_target;
use super::*;

const DIAGNOSTIC_TITLES: [&str; 6] = [
    "Original tessellation",
    "Native recovery",
    "Mesh recovery",
    "Intermediate replay",
    "Worker",
    "Viewport",
];
impl App {
    pub(super) fn show_inspector(&self, diagnostics: bool) -> Result {
        self.dom
            .node("evidenceTab")?
            .set_attribute("aria-pressed", if diagnostics { "false" } else { "true" })?;
        self.dom
            .node("diagnosticsTab")?
            .set_attribute("aria-pressed", if diagnostics { "true" } else { "false" })?;
        self.dom.hide("evidenceView", diagnostics)?;
        self.dom.hide("diagnosticsView", !diagnostics)
    }
    fn diagnostic_panel(&self) -> Result<Option<usize>> {
        Ok(self.dom.value("diagnosticStage")?.parse().ok())
    }
    fn clear_diagnostic(&self) -> Result {
        self.state.borrow_mut().selected_diagnostic = None;
        self.dom.text(
            "diagnosticDetail",
            "Select a diagnostic for its full message and source references.",
        )
    }
    pub(super) fn diagnostic_row(&self, row: &Value) -> Result<Element> {
        if row["empty"] == true {
            return self
                .dom
                .el("div", "virtual-empty", Some(text(&row["message"])));
        }
        let button = self.dom.el("button", "list-row virtual-row", None)?;
        button.set_attribute("title", text(&row["message"]))?;
        button.set_attribute(
            "data-diagnostic-index",
            &index(&row["row_index"]).to_string(),
        )?;
        let label = if text(&row["label"]).is_empty() {
            text(&row["message"]).to_owned()
        } else {
            format!("{}: {}", text(&row["label"]), text(&row["message"]))
        };
        self.dom.append(&button, "span", "virtual-label", &label)?;
        let secondary = if row["input_polygons"].is_null() {
            DIAGNOSTIC_TITLES
                .get(index(&row["panel"]))
                .copied()
                .unwrap_or("Diagnostic")
                .into()
        } else {
            format!("{} polygons", num(&row["input_polygons"]))
        };
        self.dom.append(&button, "span", "secondary", &secondary)?;
        Ok(button)
    }
    fn show_diagnostic(&self, row: Value) -> Result {
        self.state.borrow_mut().selected_diagnostic = Some(row.clone());
        let root = self.dom.node("diagnosticDetail")?;
        root.set_text_content(None);
        let panel = index(&row["panel"]);
        self.dom.append(
            &root,
            "strong",
            "",
            &format!(
                "{} · {}",
                DIAGNOSTIC_TITLES
                    .get(panel)
                    .copied()
                    .unwrap_or("Diagnostic"),
                text(&row["kind"])
            ),
        )?;
        if !text(&row["label"]).is_empty() {
            self.dom.append(&root, "p", "", text(&row["label"]))?;
        }
        self.dom
            .append(&root, "p", "diagnostic-message", text(&row["message"]))?;
        if !row["input_polygons"].is_null() {
            self.dom.append(
                &root,
                "p",
                "",
                &format!("{} affected input polygons", num(&row["input_polygons"])),
            )?;
        }
        if !row["parameters"].is_null() {
            let disclosure = self.disclosure(&root, "Measured carrier evidence")?;
            self.dom.append(
                &disclosure,
                "pre",
                "",
                &serde_json::to_string_pretty(&row["parameters"]).map_err(error)?,
            )?;
        }
        for key in strings(&row["sources"]) {
            self.entity_ref(&root, key)?;
        }
        if !row["group"].is_null() && (panel != 1 || self.state.borrow().feature.is_none()) {
            let button = self.dom.append(&root, "button", "ref", "Inspect region")?;
            button.set_attribute("data-diagnostic-group", &index(&row["group"]).to_string())?;
            button.set_attribute(
                "data-diagnostic-panel",
                &if panel == 3 { 1 } else { panel }.to_string(),
            )?;
        }
        Ok(())
    }
    fn filter_diagnostics(&self, reset: bool) -> Result {
        let panel = self.diagnostic_panel()?;
        let query = self.dom.value("diagnosticSearch")?;
        let indices = self.diagnostics.borrow().filter(panel, &query);
        let rows = Array::new();
        let clear = {
            let s = self.state.borrow();
            let selected = s.selected_diagnostic.as_ref();
            let mut found = false;
            for index in &indices {
                if let Some(row) = s.diagnostic_rows.get(*index) {
                    found |= selected == Some(row);
                    let mut row = row.clone();
                    row["row_index"] = json!(index);
                    rows.push(&encode(&row)?);
                }
            }
            if rows.length() == 0 {
                rows.push(&encode(&json!({"empty":true,"message":if s.diagnostic_rows.is_empty(){"No diagnostic messages"}else{"No matching diagnostics"}}))?);
            }
            selected.is_some() && !found
        };
        if clear {
            self.clear_diagnostic()?;
        }
        self.diagnostic_view
            .get()
            .ok_or_else(|| error("Missing diagnostic view"))?
            .set_rows(rows, reset)?;
        self.dom.disable("copyDiagnostics", indices.is_empty())
    }
    pub(super) fn render_diagnostics(&self, reset: bool) -> Result {
        if reset {
            self.dom.set_value("diagnosticSearch", "")?;
            self.dom.set_value("diagnosticStage", "all")?;
            self.clear_diagnostic()?;
        }
        let context = self.state.borrow().diagnostics_context();
        let snapshot: Value =
            serde_json::from_str(&self.diagnostics.borrow_mut().update(&context)?)
                .map_err(error)?;
        let execution = &snapshot["execution"];
        for panel in 0..array(&execution["stages"]).len() {
            let Some(root) = self
                .dom
                .node("paneOverlay")?
                .children()
                .item(u32::try_from(panel).map_err(error)?)
                .and_then(|node| node.query_selector(".pane-notice").ok().flatten())
            else {
                continue;
            };
            let notice = &snapshot["notices"][panel];
            if let Some(root) = root.dyn_ref::<HtmlElement>() {
                root.set_hidden(notice.is_null());
            }
            root.set_text_content(None);
            if !notice.is_null() {
                self.dom
                    .append(&root, "strong", "", text(&notice["title"]))?;
                self.dom
                    .append(&root, "span", "", text(&notice["message"]))?;
            }
        }
        let summary = self.dom.node("runSummary")?;
        summary.set_text_content(None);
        let selected = {
            let mut s = self.state.borrow_mut();
            let outcome = self.dom.append(
                &summary,
                "strong",
                "",
                match s.phase {
                    "running" => "Comparison running",
                    "finished" => "Comparison finished",
                    "cancelled" => "Comparison cancelled",
                    "failed" => "Comparison failed",
                    _ => "No comparison",
                },
            )?;
            outcome.set_attribute("data-phase", s.phase)?;
            for (panel, status) in array(&execution["stages"]).iter().enumerate() {
                let node = self.dom.append(
                    &summary,
                    "span",
                    "run-stage",
                    &format!(
                        "{}: {}",
                        ["Source", "Native", "Mesh"]
                            .get(panel)
                            .copied()
                            .unwrap_or("Stage"),
                        text(status)
                    ),
                )?;
                node.set_attribute("data-outcome", text(status))?;
            }
            if s.replay_pending {
                self.dom
                    .append(&summary, "span", "run-stage", "Replay running")?;
            }
            if let Some(settings) = &s.comparison_options {
                self.dom.append(
                    &summary,
                    "span",
                    "run-settings",
                    &format!(
                        "Executed: {} tessellation · {} chord · {} samples/direction",
                        mm(&settings["tolerance"]),
                        mm(&settings["chord"]),
                        num(&settings["deviationSamples"])
                    ),
                )?;
            }
            s.diagnostic_rows = array(&snapshot["rows"]).to_vec();
            self.dom
                .text("diagnosticCount", &s.diagnostic_rows.len().to_string())?;
            s.selected_diagnostic.clone()
        };
        if let Some(row) = selected {
            let index = self.diagnostics.borrow().find_row(&row.to_string())?;
            let next =
                index.and_then(|index| self.state.borrow().diagnostic_rows.get(index).cloned());
            if let Some(next) = next {
                self.show_diagnostic(next)?;
            } else {
                self.clear_diagnostic()?;
            }
        }
        self.filter_diagnostics(reset)
    }
    pub(super) fn bind_diagnostics(self: &Rc<Self>) -> Result {
        self.listen("evidenceTab", "click", |a, _| a.show_inspector(false))?;
        self.listen("diagnosticsTab", "click", |a, _| a.show_inspector(true))?;
        self.listen("diagnosticStage", "change", |a, _| {
            a.filter_diagnostics(true)
        })?;
        self.listen("diagnosticSearch", "input", |a, _| {
            a.filter_diagnostics(true)
        })?;
        self.listen("copyDiagnostics", "click", |a, _| {
            let copy = a
                .diagnostics
                .borrow()
                .copy_filtered(a.diagnostic_panel()?, &a.dom.value("diagnosticSearch")?);
            a.clipboard(copy, "Filtered diagnostics copied");
            Ok(())
        })?;
        self.listen("diagnosticList", "click", |a, event| {
            if let Some(button) = row_target(&event, "[data-diagnostic-index]")?
                && let Some(index) = button
                    .get_attribute("data-diagnostic-index")
                    .and_then(|v| v.parse::<usize>().ok())
            {
                let row = a.state.borrow().diagnostic_rows.get(index).cloned();
                if let Some(row) = row {
                    a.show_diagnostic(row)?;
                }
            }
            Ok(())
        })?;
        self.listen("diagnosticDetail", "click", |a, event| {
            if let Some(button) = row_target(&event, "[data-entity-ref]")?
                && let Some(key) = button.get_attribute("data-entity-ref")
            {
                a.show_inspector(false)?;
                return a.navigate_ref(&key);
            }
            if let Some(button) = row_target(&event, "[data-diagnostic-group]")?
                && let Some(group) = button
                    .get_attribute("data-diagnostic-group")
                    .and_then(|v| v.parse().ok())
                && let Some(panel) = button
                    .get_attribute("data-diagnostic-panel")
                    .and_then(|v| v.parse().ok())
            {
                a.show_inspector(false)?;
                a.pick_group(panel, group)?;
            }
            Ok(())
        })
    }
}
