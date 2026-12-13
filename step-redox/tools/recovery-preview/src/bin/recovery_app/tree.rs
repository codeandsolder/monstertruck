use super::*;
use web_sys::KeyboardEvent;

fn toggle(set: &mut HashSet<String>, key: String) {
    if !set.remove(&key) {
        set.insert(key);
    }
}
pub(super) fn row_target(event: &Event, selector: &str) -> Result<Option<Element>> {
    event
        .target()
        .and_then(|v| v.dyn_into::<Element>().ok())
        .map_or(Ok(None), |e| e.closest(selector))
}

impl App {
    pub(super) fn source_mode(&self, mode: &'static str, redraw: bool) -> Result {
        self.state.borrow_mut().source_mode = mode;
        for (id, selected) in [
            ("stepMode", mode == "step"),
            ("assemblyMode", mode == "assembly"),
        ] {
            self.dom
                .node(id)?
                .set_attribute("aria-pressed", if selected { "true" } else { "false" })?;
        }
        self.dom.hide("all", mode == "assembly")?;
        self.dom
            .typed::<HtmlInputElement>("search")?
            .set_placeholder(if mode == "assembly" {
                "Find part, occurrence, #ID…"
            } else {
                "Search entities, #IDs…"
            });
        if redraw {
            self.dom.set_value("search", "")?;
            self.state.borrow_mut().tree_limit = 800;
            self.render_tree()?;
        }
        Ok(())
    }
    pub(super) fn body_meta(&self) -> Result {
        self.dom.clear("bodymeta")?;
        let root = self.dom.node("bodymeta")?;
        {
            let s = self.state.borrow();
            let Some(body) = &s.current_body else {
                return self.dom.text("bodymeta", "No manifold solid");
            };
            self.dom.append(
                &root,
                "div",
                "",
                &format!(
                    "Source uncertainty: {} · body-local frame",
                    mm(&body["uncertainty_mm"])
                ),
            )?;
            if let Some(occurrence) = s
                .current_occurrence
                .as_ref()
                .filter(|o| o["body"] == body["key"])
            {
                let label = self.dom.append(
                    &root,
                    "button",
                    "occurrence-context",
                    text(&occurrence["label"]),
                )?;
                label.set_attribute("title", "Inspect selected assembly occurrence")?;
            }
        }
        self.orientation()
    }
    pub(super) fn change_body(&self) -> Result {
        let key = self.dom.value("body")?;
        {
            let mut s = self.state.borrow_mut();
            s.current_body = s.doc.as_ref().and_then(|doc| {
                array(&doc["bodies"])
                    .iter()
                    .find(|b| b["key"] == key)
                    .cloned()
            });
            s.current_occurrence = None;
            s.expanded = s.body_key().map(str::to_owned).into_iter().collect();
        }
        self.orientation()?;
        self.body_meta()?;
        self.render_tree()?;
        if !self.run()? {
            self.reset_stages()?;
        }
        Ok(())
    }
    pub(super) fn occurrence_center_with(s: &State, info: &Value, frame: &Value) -> Result<Value> {
        if info["transform_mm"].is_null() || frame.is_null() {
            return Ok(Value::Null);
        }
        let center = array(&frame["center_mm"])
            .iter()
            .map(number)
            .collect::<Vec<_>>();
        serde_json::from_str(&s.assembly.center_in_root(
            &info["path"].to_string(),
            info["body"].as_str().map(str::to_owned),
            &center,
        )?)
        .map_err(error)
    }
    pub(super) fn occurrence_center(&self, info: &Value, frame: &Value) -> Result<Value> {
        Self::occurrence_center_with(&self.state.borrow(), info, frame)
    }
    pub(super) fn inspect_occurrence(&self, info: Value) -> Result {
        {
            let mut s = self.state.borrow_mut();
            s.pending_replay = None;
            let mut refs: Vec<String> = strings(&info["path"]).map(str::to_owned).collect();
            for key in ["product", "representation", "body"] {
                if let Some(value) = info[key].as_str()
                    && !refs.iter().any(|r| r == value)
                {
                    refs.push(value.into());
                }
            }
            s.selected = refs.iter().cloned().collect();
            s.selected_whole = info["body"]
                .as_str()
                .is_some_and(|body| Some(body) == s.body_key());
            let frame = s
                .comparison_body
                .as_ref()
                .filter(|body| body["key"] == info["body"])
                .and(s.stages[0].as_ref())
                .map_or(&Value::Null, |v| &v["frame"]);
            let center = Self::occurrence_center_with(&s, &info, frame)?;
            let diagnostics = strings(&info["diagnostics"])
                .collect::<Vec<_>>()
                .join(" · ");
            s.detail = Some(Detail {
                occurrence: Some(info.clone()),
                label: text(&info["label"]).into(),
                kind: if info["body"].is_null() {
                    "Assembly product"
                } else {
                    "Solid occurrence · definition-space geometry"
                }
                .into(),
                description: if diagnostics.is_empty() {
                    "Child-to-root placement. All comparisons are centered on the solid; assembly axes change orientation only.".into()
                } else {
                    diagnostics
                },
                sources: refs,
                parameters: json!({"root":info["root"],"body":info["body"],"child_to_root_mm":info["transform_mm"],"center_in_root_mm":center}),
                ..Default::default()
            });
        }
        self.apply_selection()
    }
    fn select_occurrence(&self, row: &Value) -> Result {
        let body = row["select_body"].as_str().map(str::to_owned);
        let info: Value = serde_json::from_str(
            &self
                .state
                .borrow()
                .assembly
                .occurrence(&row["path"].to_string(), body.clone())?,
        )
        .map_err(error)?;
        if info.is_null() {
            return Ok(());
        }
        if let Some(body) = body {
            let changed = {
                let mut s = self.state.borrow_mut();
                if s.busy {
                    return Ok(());
                }
                let Some(next) = s.doc.as_ref().and_then(|doc| {
                    array(&doc["bodies"])
                        .iter()
                        .find(|b| b["key"] == body)
                        .cloned()
                }) else {
                    return Ok(());
                };
                let changed = s.body_key() != Some(body.as_str())
                    || s.comparison_body.as_ref().is_none_or(|v| v["key"] != body);
                s.current_body = Some(next);
                s.current_occurrence = Some(info.clone());
                s.expanded = HashSet::from([body.clone()]);
                changed
            };
            self.dom.set_value("body", &body)?;
            self.body_meta()?;
            if changed && !self.run()? {
                self.reset_stages()?;
            }
        } else {
            let changed = self
                .state
                .borrow_mut()
                .assembly_expanded
                .insert(text(&row["path_key"]).into());
            if changed {
                self.render_tree()?;
            }
        }
        self.inspect_occurrence(info)
    }
    pub(super) fn update_assembly_selection(&self) -> Result {
        let s = self.state.borrow();
        if s.source_mode != "assembly" {
            return Ok(());
        }
        let selected = s
            .current_occurrence
            .as_ref()
            .map(|o| strings(&o["path"]).collect::<Vec<_>>().join("/"));
        let selected_body = s
            .current_occurrence
            .as_ref()
            .and_then(|o| o["body"].as_str());
        let nodes = self
            .dom
            .node("tree")?
            .query_selector_all("[data-occurrence-path]")?;
        for i in 0..nodes.length() {
            if let Some(node) = nodes.item(i).and_then(|v| v.dyn_into::<Element>().ok()) {
                let key = node
                    .get_attribute("data-occurrence-path")
                    .unwrap_or_default();
                let active = selected.as_ref().is_some_and(|path| {
                    key == *path
                        || selected_body.is_some_and(|body| key == format!("{path}/{body}"))
                });
                node.class_list().toggle_with_force("selected", active)?;
            }
        }
        Ok(())
    }
    fn arrow(
        &self,
        row: &Element,
        expandable: bool,
        open: bool,
        cycle: bool,
        path: &str,
        assembly: bool,
    ) -> Result {
        let arrow = self.dom.append(
            row,
            "button",
            "arrow",
            if cycle {
                "↻"
            } else if !expandable {
                "·"
            } else if open {
                "▾"
            } else {
                "▸"
            },
        )?;
        arrow.set_attribute("data-expand-path", path)?;
        arrow.set_attribute(
            "aria-label",
            match (assembly, open) {
                (true, true) => "Collapse assembly",
                (true, false) => "Expand assembly",
                (false, true) => "Collapse references",
                (false, false) => "Expand references",
            },
        )?;
        arrow.set_attribute("tabindex", if expandable && !cycle { "0" } else { "-1" })?;
        arrow.toggle_attribute_with_force("disabled", cycle || !expandable)?;
        Ok(())
    }
    fn render_assembly_tree(&self) -> Result {
        let root = self.dom.node("tree")?;
        let scroll = Element::scroll_top(&root);
        let query = self.dom.value("search")?.trim().to_lowercase();
        let fragment = self.dom.doc.create_document_fragment();
        let mut map = HashMap::new();
        {
            let s = self.state.borrow();
            let result: Value = serde_json::from_str(&s.assembly.rows(
                &serde_json::to_string(&s.assembly_expanded).map_err(error)?,
                &query,
                s.tree_limit,
            )?)
            .map_err(error)?;
            for item in array(&result["rows"]) {
                let path = text(&item["path_key"]);
                let row = self.dom.el("div", "tree-row assembly-row", None)?;
                row.set_attribute("data-occurrence-path", path)?;
                if let Some(body) = item["body"].as_str() {
                    row.set_attribute("data-body-key", body)?;
                }
                row.set_attribute(
                    "style",
                    &format!("padding-left:{}px", 4 + index(&item["depth"]).min(18) * 12),
                )?;
                let expandable = item["expandable"] == true;
                let open = s.assembly_expanded.contains(path);
                self.arrow(
                    &row,
                    expandable,
                    open || !query.is_empty(),
                    false,
                    path,
                    true,
                )?;
                self.dom.append(&row, "span", "id", &strval(&item["id"]))?;
                self.dom
                    .append(&row, "span", "entity-type", text(&item["label"]))?;
                row.set_attribute("title", text(&item["title"]))?;
                row.set_attribute("tabindex", "0")?;
                fragment.append_child(&row)?;
                map.insert(path.to_owned(), item.clone());
            }
            if result["more"] == true {
                let more = self
                    .dom
                    .el("button", "tree-more", Some("Show more occurrences"))?;
                fragment.append_child(&more)?;
            }
            for note in strings(&s.assembly_meta["notes"]) {
                fragment.append_child(self.dom.el("div", "note", Some(note))?.as_ref())?;
            }
            if array(&result["rows"]).is_empty() && array(&s.assembly_meta["notes"]).is_empty() {
                fragment.append_child(
                    self.dom
                        .el("div", "empty-note", Some("No matching assembly products"))?
                        .as_ref(),
                )?;
            }
        }
        self.state.borrow_mut().assembly_rows = map;
        root.set_text_content(None);
        root.append_child(&fragment)?;
        Element::set_scroll_top(&root, scroll);
        self.update_assembly_selection()
    }
    fn entity_row(
        &self,
        s: &State,
        entry: &Value,
        depth: usize,
        path: &str,
        cycle: bool,
    ) -> Result<Element> {
        let row = self.dom.el("div", "tree-row", None)?;
        let key = text(&entry["key"]);
        row.set_attribute("data-entity-key", key)?;
        row.set_attribute(
            "style",
            &format!("padding-left:{}px", 4 + depth.min(18) * 12),
        )?;
        row.class_list()
            .toggle_with_force("selected", s.selected.contains(key))?;
        self.arrow(
            &row,
            !array(&entry["references"]).is_empty(),
            s.expanded.contains(path),
            cycle,
            path,
            false,
        )?;
        self.dom
            .append(&row, "span", "id", &format!("#{}", strval(&entry["id"])))?;
        let kinds = strings(&entry["kinds"]).collect::<Vec<_>>().join(" + ");
        let label = text(&entry["label"]);
        self.dom.append(
            &row,
            "span",
            "entity-type",
            &if label.is_empty() {
                kinds.clone()
            } else {
                format!("{kinds} · {label}")
            },
        )?;
        row.set_attribute("title", &format!("{key} {kinds}"))?;
        row.set_attribute("tabindex", "0")?;
        Ok(row)
    }
    pub(super) fn render_tree(&self) -> Result {
        if self.state.borrow().doc.is_none() {
            return Ok(());
        }
        if self.state.borrow().source_mode == "assembly" {
            return self.render_assembly_tree();
        }
        let root = self.dom.node("tree")?;
        let scroll = Element::scroll_top(&root);
        let query = self.dom.value("search")?.trim().to_lowercase();
        let fragment = self.dom.doc.create_document_fragment();
        {
            let s = self.state.borrow();
            let Some(doc) = &s.doc else {
                return Ok(());
            };
            let entries = array(&doc["entities"]);
            let roots: Box<dyn Iterator<Item = &Value> + '_> = if !query.is_empty() {
                Box::new(entries.iter().filter(|e| {
                    format!(
                        "{} {} {}",
                        text(&e["key"]),
                        strings(&e["kinds"]).collect::<Vec<_>>().join(" "),
                        text(&e["label"])
                    )
                    .to_lowercase()
                    .contains(&query)
                }))
            } else if s.show_all || s.current_body.is_none() {
                Box::new(entries.iter())
            } else {
                Box::new(
                    s.body_key()
                        .and_then(|key| s.entity(key))
                        .into_iter()
                        .chain(s.source_roots.iter().filter_map(|&i| entries.get(i))),
                )
            };
            let mut count = 0;
            let mut truncated = false;
            for entry in roots {
                let mut pending = vec![(
                    entry,
                    0usize,
                    text(&entry["key"]).to_owned(),
                    HashSet::<String>::new(),
                )];
                while let Some((entry, depth, path, mut ancestors)) = pending.pop() {
                    if count >= s.tree_limit {
                        truncated = true;
                        break;
                    }
                    let key = text(&entry["key"]);
                    let cycle = !ancestors.insert(key.into());
                    fragment
                        .append_child(self.entity_row(&s, entry, depth, &path, cycle)?.as_ref())?;
                    count += 1;
                    if cycle || !s.expanded.contains(&path) {
                        continue;
                    }
                    if depth >= 64 {
                        fragment.append_child(
                            self.dom
                                .el(
                                    "div",
                                    "empty-note",
                                    Some("Further references available through search"),
                                )?
                                .as_ref(),
                        )?;
                        continue;
                    }
                    for (i, key) in strings(&entry["references"])
                        .enumerate()
                        .collect::<Vec<_>>()
                        .into_iter()
                        .rev()
                    {
                        if let Some(child) = s.entity(key) {
                            pending.push((
                                child,
                                depth + 1,
                                format!("{path}/{i}:{key}"),
                                ancestors.clone(),
                            ));
                        }
                    }
                }
                if truncated {
                    break;
                }
            }
            if truncated {
                fragment.append_child(
                    self.dom
                        .el("button", "tree-more", Some("Show more entities"))?
                        .as_ref(),
                )?;
            }
            if count == 0 {
                fragment.append_child(
                    self.dom
                        .el("div", "empty-note", Some("No matching entities"))?
                        .as_ref(),
                )?;
            }
        }
        root.set_text_content(None);
        root.append_child(&fragment)?;
        Element::set_scroll_top(&root, scroll);
        Ok(())
    }
    fn tree_event(&self, event: &Event) -> Result {
        let keypress = event.dyn_ref::<KeyboardEvent>();
        if let Some(key) = keypress {
            if !matches!(key.key().as_str(), "Enter" | " ") {
                return Ok(());
            }
        }
        if let Some(arrow) = row_target(event, "[data-expand-path]")? {
            if keypress.is_some() {
                return Ok(());
            }
            if arrow.has_attribute("disabled") {
                return Ok(());
            }
            let key = arrow.get_attribute("data-expand-path").unwrap_or_default();
            {
                let mut s = self.state.borrow_mut();
                if s.source_mode == "assembly" {
                    toggle(&mut s.assembly_expanded, key);
                } else {
                    toggle(&mut s.expanded, key);
                }
            }
            event.stop_propagation();
            return self.render_tree();
        }
        if row_target(event, ".tree-more")?.is_some() {
            if keypress.is_none() {
                self.state.borrow_mut().tree_limit += 800;
                self.render_tree()?;
            }
            return Ok(());
        }
        if let Some(row) = row_target(event, "[data-occurrence-path]")? {
            if keypress.is_some() {
                event.prevent_default();
            }
            let item = row
                .get_attribute("data-occurrence-path")
                .and_then(|key| self.state.borrow().assembly_rows.get(&key).cloned());
            if let Some(item) = item {
                self.select_occurrence(&item)?;
            }
        } else if let Some(row) = row_target(event, "[data-entity-key]")?
            && let Some(key) = row.get_attribute("data-entity-key")
        {
            if keypress.is_some() {
                event.prevent_default();
            }
            self.pick_entity(&key)?;
        }
        Ok(())
    }
    pub(super) fn bind_tree(self: &Rc<Self>) -> Result {
        self.listen("stepMode", "click", |a, _| a.source_mode("step", true))?;
        self.listen("assemblyMode", "click", |a, _| {
            a.source_mode("assembly", true)
        })?;
        self.listen("tree", "click", |a, e| a.tree_event(&e))?;
        self.listen("tree", "keydown", |a, e| a.tree_event(&e))?;
        self.listen("search", "input", |a, _| {
            a.state.borrow_mut().tree_limit = 800;
            a.render_tree()
        })?;
        self.listen("all", "click", |a, _| {
            let show = {
                let mut s = a.state.borrow_mut();
                s.show_all = !s.show_all;
                s.tree_limit = 800;
                s.show_all
            };
            a.dom
                .node("all")?
                .class_list()
                .toggle_with_force("active", show)?;
            a.render_tree()
        })?;
        self.listen("bodymeta", "click", |a, e| {
            if row_target(&e, ".occurrence-context")?.is_some() {
                let occurrence = a.state.borrow().current_occurrence.clone();
                if let Some(occurrence) = occurrence {
                    a.inspect_occurrence(occurrence)?;
                }
            }
            Ok(())
        })
    }
}
