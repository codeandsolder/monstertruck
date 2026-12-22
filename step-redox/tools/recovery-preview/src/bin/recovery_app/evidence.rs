use super::tree::row_target;
use super::*;
use monstertruck_inspection_model::browser::{profile_sketches_for_node, render_profile_sketches};
use web_sys::HtmlDetailsElement;

impl State {
    fn related_entities<'a>(&self, keys: impl IntoIterator<Item = &'a str>) -> HashSet<String> {
        let roots: Vec<String> = keys.into_iter().map(str::to_owned).collect();
        let mut result = HashSet::new();
        let mut pending = roots.clone();
        while let Some(key) = pending.pop() {
            if !result.insert(key.clone()) {
                continue;
            }
            if let Some(e) = self.entity(&key) {
                pending.extend(
                    strings(&e["references"])
                        .filter(|key| !result.contains(*key))
                        .map(str::to_owned),
                );
            }
        }
        let mut visited = HashSet::new();
        let mut pending = roots;
        while let Some(key) = pending.pop() {
            if !visited.insert(key.clone()) {
                continue;
            }
            if self.entity(&key).is_some_and(|e| {
                strings(&e["kinds"])
                    .any(|k| matches!(k, "ADVANCED_FACE" | "FACE_SURFACE" | "ORIENTED_FACE"))
            }) {
                result.insert(key.clone());
            }
            if let Some(parents) = self.incoming.get(&key) {
                pending.extend(
                    parents
                        .iter()
                        .filter(|key| !visited.contains(*key))
                        .cloned(),
                );
            }
        }
        result
    }
    fn feature_evidence(&self, keys: &[String]) -> HashSet<String> {
        self.related_entities(
            keys.iter()
                .map(String::as_str)
                .filter(|key| Some(*key) != self.body_key()),
        )
    }
    pub(super) fn group_selected(&self, g: &Value, panel: usize) -> bool {
        if panel == 1
            && let Some(path) = self.detail.as_ref().and_then(|d| d.node_path.as_ref())
        {
            return self.displayed_path().as_ref() == Some(path);
        }
        if self.selected_whole {
            return true;
        }
        if let Some(detail) = &self.detail
            && let (Some(group_stage), Some(stage)) = (&detail.group_stage, self.visible(panel))
            && Rc::ptr_eq(group_stage, stage)
        {
            return detail.group_id == Some(index(&g["id"]));
        }
        strings(&g["sources"]).any(|key| self.selected.contains(key))
    }
    pub(super) fn node_selected(&self, node: &Value, key: &str) -> bool {
        if let Some(path) = self.detail.as_ref().and_then(|d| d.node_path.as_ref()) {
            return path_key(path) == key;
        }
        if let (Some(feature), Some(group_stage)) = (
            &self.feature,
            self.detail.as_ref().and_then(|d| d.group_stage.as_ref()),
        ) && Rc::ptr_eq(feature, group_stage)
        {
            return path_key(&path(&feature["preview_path"])) == key;
        }
        self.selected_whole || strings(&node["sources"]).any(|key| self.selected.contains(key))
    }
}
impl App {
    pub(super) fn pick_entity(&self, key: &str) -> Result {
        {
            let mut s = self.state.borrow_mut();
            let Some(entity) = s.entity(key) else {
                return Ok(());
            };
            let detail = Detail {
                entity_key: Some(key.into()),
                label: strings(&entity["kinds"]).collect::<Vec<_>>().join(" + "),
                sources: vec![key.into()],
                description: text(&entity["label"]).into(),
                refs: strings(&entity["references"]).map(str::to_owned).collect(),
                ..Default::default()
            };
            s.pending_replay = None;
            s.selected = s.related_entities([key]);
            s.selected_whole = s.body_key().is_some_and(|key| s.selected.contains(key));
            s.detail = Some(detail);
            s.entity_selection += 1;
        }
        self.show_inspector(false)?;
        self.apply_selection()?;
        self.request_source_record()
    }
    pub(super) fn request_source_record(&self) -> Result {
        let message = {
            let mut s = self.state.borrow_mut();
            if s.busy || s.worker.is_none() {
                return Ok(());
            }
            let Some(detail) = &s.detail else {
                return Ok(());
            };
            let Some(key) = &detail.entity_key else {
                return Ok(());
            };
            if detail.record_pending || detail.record.is_some() || detail.record_error.is_some() {
                return Ok(());
            }
            let Some(entry) = s.entity(key) else {
                return Ok(());
            };
            let message = json!({"type":"inspect","request":s.request,"selection":s.entity_selection,"key":entry["key"],"section":entry["section"],"id":entry["id"]});
            if let Some(detail) = &mut s.detail {
                detail.record_pending = true;
            }
            message
        };
        self.post(message)
    }
    pub(super) fn pick_group(&self, panel: usize, id: usize) -> Result {
        {
            let mut s = self.state.borrow_mut();
            let Some(stage) = s.visible(panel).cloned() else {
                return Ok(());
            };
            let Some(g) = array(&stage["groups"])
                .iter()
                .find(|g| index(&g["id"]) == id)
            else {
                return Ok(());
            };
            let sources: Vec<String> = strings(&g["sources"]).map(str::to_owned).collect();
            s.pending_replay = None;
            let feature = panel == 1 && s.feature.is_some();
            s.selected_whole = !feature
                && s.body_key()
                    .is_some_and(|key| sources.iter().any(|source| source == key));
            s.selected = if feature {
                s.feature_evidence(&sources)
            } else {
                sources.iter().cloned().collect()
            };
            s.detail = Some(Detail {
                group_stage: Some(Rc::clone(&stage)),
                group_id: Some(id),
                label: text(&g["label"]).into(),
                kind: text(&g["kind"]).into(),
                sources,
                description: text(&g["diagnostic"]).into(),
                faces: g["faces"].clone(),
                polygons: g["polygons"].clone(),
                input_polygons: g["input_polygons"].clone(),
                surface_area: g["surface_area_mm2"].clone(),
                parameters: g["parameters"].clone(),
                ..Default::default()
            });
        }
        self.show_inspector(false)?;
        self.apply_selection()
    }
    pub(super) fn pick_node(&self, node: &Value, path: Vec<usize>) -> Result {
        let whole = path.len() == 1;
        {
            let mut s = self.state.borrow_mut();
            let sources: Vec<String> = strings(&node["sources"]).map(str::to_owned).collect();
            s.selected_whole = whole;
            s.selected = if whole {
                sources.iter().cloned().collect()
            } else {
                s.feature_evidence(&sources)
            };
            s.detail = Some(Detail {
                node_path: Some(path.clone()),
                label: text(&node["label"]).into(),
                kind: text(&node["proof"]).into(),
                sources,
                description: if node["residual_mm"].is_null() {
                    String::new()
                } else {
                    format!("Maximum residual: {}", mm(&node["residual_mm"]))
                },
                parameters: node["parameters"].clone(),
                ..Default::default()
            });
            s.pending_replay = Some((!whole).then_some(path));
        }
        self.show_inspector(false)?;
        monstertruck_inspection_model::browser::set_scroll_top(&self.dom.node("selection")?, 0.0)?;
        self.apply_selection()?;
        self.flush_replay()
    }
    pub(super) fn clear_selection(&self) -> Result {
        {
            let mut s = self.state.borrow_mut();
            s.pending_replay = None;
            s.selected.clear();
            s.selected_whole = false;
            s.detail = None;
        }
        self.apply_selection()
    }
    pub(super) fn apply_selection(&self) -> Result {
        let (groups, count, refs, detail) = {
            let s = self.state.borrow();
            let groups: [Vec<u32>; 3] = std::array::from_fn(|panel| {
                s.visible(panel).map_or_else(Vec::new, |stage| {
                    array(&stage["groups"])
                        .iter()
                        .filter(|g| s.group_selected(g, panel))
                        .filter_map(|g| g["id"].as_u64().and_then(|id| u32::try_from(id).ok()))
                        .collect()
                })
            });
            let count = groups.iter().map(Vec::len).sum::<usize>();
            (groups, count, s.selected.len(), s.detail.is_some())
        };
        for (panel, ids) in groups.iter().enumerate() {
            renderer_call(
                self.view()?,
                "select",
                &[
                    JsValue::from(u32::try_from(panel).map_err(error)?),
                    js_sys::Uint32Array::from(ids.as_slice()).into(),
                ],
            )?;
        }
        self.dom.text(
            "selectionCount",
            &if detail {
                format!("{count} groups · {refs} references")
            } else {
                "No selection".into()
            },
        )?;
        self.render_selection()?;
        self.update_selection_rows()?;
        self.update_assembly_selection()?;
        self.view()?.invalidate()
    }
    fn update_selection_rows(&self) -> Result {
        {
            let s = self.state.borrow();
            let nodes = self
                .dom
                .node("tree")?
                .query_selector_all("[data-entity-key]")?;
            for i in 0..nodes.length() {
                if let Some(row) = nodes.item(i).and_then(|n| n.dyn_into::<Element>().ok()) {
                    row.class_list().toggle_with_force(
                        "selected",
                        row.get_attribute("data-entity-key")
                            .is_some_and(|key| s.selected.contains(&key)),
                    )?;
                }
            }
        }
        for (panel, name) in [(1, "constructive"), (2, "regions")] {
            let linked = self.state.borrow().lists[panel - 1].linked;
            if linked {
                self.filter_recovery_rows(panel, false)?;
                continue;
            }
            let s = self.state.borrow();
            let root = self.dom.node(name)?;
            let nodes = root.query_selector_all("[data-node-id]")?;
            for i in 0..nodes.length() {
                if let Some(row) = nodes.item(i).and_then(|n| n.dyn_into::<Element>().ok()) {
                    let id = row
                        .get_attribute("data-node-id")
                        .and_then(|v| v.parse::<usize>().ok());
                    let key = row.get_attribute("data-node-path").unwrap_or_default();
                    let selected = id
                        .and_then(|id| {
                            s.stages[1].as_ref().and_then(|stage| {
                                array(&stage["nodes"])
                                    .iter()
                                    .find(|node| index(&node["id"]) == id)
                            })
                        })
                        .is_some_and(|node| s.node_selected(node, &key));
                    row.class_list().toggle_with_force("selected", selected)?;
                    row.set_attribute("aria-pressed", if selected { "true" } else { "false" })?;
                }
            }
            let nodes = root.query_selector_all("[data-group-id]")?;
            for i in 0..nodes.length() {
                if let Some(row) = nodes.item(i).and_then(|n| n.dyn_into::<Element>().ok()) {
                    let id = row
                        .get_attribute("data-group-id")
                        .and_then(|v| v.parse::<usize>().ok());
                    let selected = id
                        .and_then(|id| {
                            s.visible(panel).and_then(|stage| {
                                array(&stage["groups"])
                                    .iter()
                                    .find(|g| index(&g["id"]) == id)
                            })
                        })
                        .is_some_and(|g| s.group_selected(g, panel));
                    row.class_list().toggle_with_force("selected", selected)?;
                }
            }
        }
        Ok(())
    }
    pub(super) fn entity_ref(&self, parent: &Element, key: &str) -> Result {
        let button = self.dom.append(parent, "button", "ref", key)?;
        button.set_attribute("data-entity-ref", key)
    }
    pub(super) fn navigate_ref(&self, key: &str) -> Result {
        if self.state.borrow().entity(key).is_none() {
            return Ok(());
        }
        self.source_mode("step", false)?;
        self.state.borrow_mut().expanded.insert(key.into());
        self.pick_entity(key)?;
        self.dom.set_value("search", key)?;
        self.state.borrow_mut().tree_limit = 800;
        self.render_tree()
    }
    pub(super) fn disclosure(&self, parent: &Element, title: &str) -> Result<HtmlDetailsElement> {
        let node: HtmlDetailsElement = self.dom.el("details", "parameters", None)?.dyn_into()?;
        node.set_open(true);
        self.dom.append(&node, "summary", "", title)?;
        parent.append_child(&node)?;
        Ok(node)
    }
    pub(super) fn render_selection(&self) -> Result {
        let root = self.dom.node("selection")?;
        root.set_text_content(None);
        let s = self.state.borrow();
        let Some(d) = &s.detail else {
            return self.dom.text(
                "selection",
                "Select a face, recovered region, or source entity.",
            );
        };
        self.dom.append(&root, "strong", "", &d.label)?;
        if d.node_path.is_some() {
            let b = self
                .dom
                .append(&root, "button", "ref", "Isolate this node")?;
            b.set_attribute("data-isolate", "")?;
            b.toggle_attribute_with_force("disabled", s.busy || !s.native_ready)?;
        }
        let sketch_node = d
            .node_path
            .as_ref()
            .and_then(|path| path.last().copied())
            .or_else(|| {
                let feature = s.feature.as_ref()?;
                let group = d.group_stage.as_ref()?;
                Rc::ptr_eq(feature, group).then(|| index(&feature["preview_node"]))
            });
        if let Some(sketch_node) = sketch_node
            && let Some(stage) = &s.stages[1]
        {
            let sketches = profile_sketches_for_node(&encode(&stage["nodes"])?, Some(sketch_node))?;
            if Array::from(&sketches).length() != 0 {
                root.append_child(render_profile_sketches(&sketches)?.as_ref())?;
            }
        }
        if !d.kind.is_empty() {
            self.dom.append(&root, "p", "", &d.kind)?;
        }
        if !d.description.is_empty() {
            self.dom.append(&root, "p", "", &d.description)?;
        }
        if d.entity_key.is_some() {
            let disclosure = self.disclosure(&root, "Authored Part 21 record")?;
            if let Some(record) = &d.record {
                self.dom
                    .append(&disclosure, "pre", "source-record", record)?;
                let copy = self
                    .dom
                    .append(&disclosure, "button", "ref", "Copy record")?;
                copy.set_attribute("data-copy-record", "")?;
                self.dom.append(
                    &disclosure,
                    "p",
                    "small",
                    "Canonical reconstruction · original values, not original whitespace.",
                )?;
            } else {
                self.dom.append(
                    &disclosure,
                    "p",
                    "",
                    d.record_error.as_deref().unwrap_or(if s.busy {
                        "Available when recovery is idle"
                    } else {
                        "Loading source record…"
                    }),
                )?;
            }
        }
        if !d.faces.is_null() {
            self.dom.append(
                &root,
                "p",
                "",
                &format!(
                    "{} faces · {} render polygons",
                    num(&d.faces),
                    num(&d.polygons)
                ),
            )?;
        }
        if !d.surface_area.is_null() {
            self.dom.append(
                &root,
                "p",
                "",
                &format!("Rendered surface area: {:.6} mm²", number(&d.surface_area)),
            )?;
        }
        if !d.input_polygons.is_null() {
            self.dom.append(
                &root,
                "p",
                "",
                &format!("{} contributing input polygons", num(&d.input_polygons)),
            )?;
        }
        if !d.parameters.is_null() {
            let disclosure = self.disclosure(
                &root,
                if d.parameters.get("failed_contacts").is_some() {
                    "Carrier and failure evidence"
                } else {
                    "Physical parameters"
                },
            )?;
            self.dom.append(
                &disclosure,
                "pre",
                "",
                &serde_json::to_string_pretty(&d.parameters).map_err(error)?,
            )?;
        }
        if !d.sources.is_empty() {
            self.dom
                .append(&root, "p", "", "Authored source references")?;
            for key in &d.sources {
                self.entity_ref(&root, key)?;
            }
        }
        if !d.refs.is_empty() {
            self.dom.append(&root, "p", "", "Outgoing references")?;
            for key in d.refs.iter().take(100) {
                self.entity_ref(&root, key)?;
            }
        }
        if d.sources.is_empty() {
            self.dom
                .append(&root, "p", "", "No authored correspondence is available.")?;
        }
        Ok(())
    }
    pub(super) fn clipboard(self: &Rc<Self>, text: String, message: &'static str) {
        // Initiate the write during the user gesture, not a later microtask.
        let pending = self.dom.window.navigator().clipboard().write_text(&text);
        let app = Rc::clone(self);
        spawn_local(async move {
            match JsFuture::from(pending).await {
                Ok(_) => app.activity(message),
                Err(cause) => app.activity(&format!("Clipboard: {}", error_text(&cause))),
            }
        });
    }
    pub(super) fn bind_evidence(self: &Rc<Self>) -> Result {
        self.listen("clear", "click", |a, _| a.clear_selection())?;
        self.listen("selection", "click", |a, event| {
            if let Some(button) = row_target(&event, "[data-entity-ref]")?
                && let Some(key) = button.get_attribute("data-entity-ref")
            {
                return a.navigate_ref(&key);
            }
            if row_target(&event, "[data-isolate]")?.is_some() {
                let path = a
                    .state
                    .borrow()
                    .detail
                    .as_ref()
                    .and_then(|d| d.node_path.clone());
                if let Some(path) = path {
                    return a.preview(Some(path));
                }
            }
            if row_target(&event, "[data-copy-record]")?.is_some() {
                let record = a
                    .state
                    .borrow()
                    .detail
                    .as_ref()
                    .and_then(|d| d.record.clone());
                if let Some(record) = record {
                    a.clipboard(record, "Source record copied");
                }
            }
            Ok(())
        })
    }
}
