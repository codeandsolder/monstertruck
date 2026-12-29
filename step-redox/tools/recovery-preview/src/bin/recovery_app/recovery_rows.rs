use super::tree::row_target;
use super::*;

fn same_stage(a: &Option<Rc<Value>>, b: &Option<Rc<Value>>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => Rc::ptr_eq(a, b),
        (None, None) => true,
        _ => false,
    }
}
impl State {
    fn row_selected(&self, row: &Value, panel: usize) -> bool {
        if !row["node"].is_null() {
            self.node_selected(&row["node"], text(&row["pathKey"]))
        } else if !row["group"].is_null() {
            self.group_selected(&row["group"], panel)
        } else {
            false
        }
    }
    fn build_rows(&self, panel: usize) -> Vec<Value> {
        let Some(stage) = &self.stages[panel] else {
            return vec![
                json!({"empty":true,"label":if panel==1{"Native recovery nodes appear here."}else{"Mesh recovery regions appear here."}}),
            ];
        };
        let mut rows = Vec::new();
        if panel == 1 {
            let nodes: HashMap<_, _> = array(&stage["nodes"])
                .iter()
                .map(|node| (index(&node["id"]), node))
                .collect();
            let mut seen = HashSet::new();
            let mut pending = if stage["root"].is_null() {
                Vec::new()
            } else {
                vec![vec![index(&stage["root"])]]
            };
            while let Some(path) = pending.pop() {
                let Some(&id) = path.last() else {
                    continue;
                };
                let Some(&node) = nodes.get(&id) else {
                    continue;
                };
                let depth = path.len() - 1;
                let key = path_key(&path);
                let repeated = !seen.insert(id);
                rows.push(json!({"node":node,"path":path,"pathKey":key,"depth":depth,"label":format!("{}{}",if repeated{"↪ "}else{""},text(&node["label"])),"secondary":node["proof"].as_str().map_or_else(||format!("node {id}"),str::to_owned),"sources":node["sources"]}));
                let open = !repeated || self.expanded_graph_paths.contains(&key);
                let children = array(&node["children"]);
                if repeated && !children.is_empty() {
                    rows.push(json!({"expandPath":key,"depth":depth+1,"label":if open{"▾ Collapse shared subtree"}else{"▸ Expand shared subtree"}}));
                }
                if open {
                    for child in children.iter().rev() {
                        let child = index(child);
                        if !path.contains(&child) {
                            let mut next = path.clone();
                            next.push(child);
                            pending.push(next);
                        }
                    }
                }
            }
            if self.feature.is_none() && !array(&stage["groups"]).is_empty() {
                rows.push(json!({"heading":true,"label":format!("Native boundary groups ({})",array(&stage["groups"]).len())}));
            }
        }
        if panel != 1 || self.feature.is_none() {
            let mut groups: Vec<_> = array(&stage["groups"]).iter().collect();
            if panel == 2 {
                groups.sort_by(|a, b| {
                    (!text(&b["diagnostic"]).is_empty())
                        .cmp(&(!text(&a["diagnostic"]).is_empty()))
                        .then_with(|| index(&b["input_polygons"]).cmp(&index(&a["input_polygons"])))
                });
            }
            for group in groups {
                let warning = !text(&group["diagnostic"]).is_empty();
                let secondary = if panel == 1 {
                    if array(&group["sources"]).is_empty() {
                        "Local".into()
                    } else {
                        "Certified".into()
                    }
                } else if warning {
                    format!("Unresolved · {}", num(&group["input_polygons"]))
                } else {
                    format!("{} faces", num(&group["faces"]))
                };
                rows.push(json!({"group":group,"label":group["label"],"secondary":secondary,"sources":group["sources"],"description":group["diagnostic"].as_str().unwrap_or(text(&group["kind"])),"warning":warning}));
            }
        }
        for note in strings(&stage["notes"]).chain(
            self.feature
                .as_ref()
                .filter(|_| panel == 1)
                .into_iter()
                .flat_map(|f| strings(&f["notes"])),
        ) {
            rows.push(
                json!({"label":note,"description":note,"secondary":"Diagnostic","warning":true}),
            );
        }
        if rows.is_empty() {
            rows.push(json!({"empty":true,"label":"No recovered geometry."}));
        }
        rows
    }
}
impl App {
    pub(super) fn recovery_row(&self, row: &Value, panel: usize) -> Result<Element> {
        if row["heading"] == true || row["empty"] == true {
            return self.dom.el(
                "div",
                if row["heading"] == true {
                    "virtual-heading"
                } else {
                    "virtual-empty"
                },
                Some(text(&row["label"])),
            );
        }
        let s = self.state.borrow();
        if let Some(path) = row["expandPath"].as_str() {
            let button = self.dom.el(
                "button",
                "list-row virtual-row graph-disclosure",
                Some(text(&row["label"])),
            )?;
            button.set_attribute("data-expand-graph", path)?;
            button.set_attribute(
                "style",
                &format!("padding-left:{}px", 6 + index(&row["depth"]).min(14) * 10),
            )?;
            button.set_attribute(
                "aria-expanded",
                if s.expanded_graph_paths.contains(path) {
                    "true"
                } else {
                    "false"
                },
            )?;
            return Ok(button);
        }
        let button = self.dom.el("button", "list-row virtual-row", None)?;
        button.set_attribute(
            "title",
            row["description"].as_str().unwrap_or(text(&row["label"])),
        )?;
        button
            .class_list()
            .toggle_with_force("selected", s.row_selected(row, panel))?;
        if !row["node"].is_null() {
            button.set_attribute("data-node-id", &index(&row["node"]["id"]).to_string())?;
            button.set_attribute("data-node-path", text(&row["pathKey"]))?;
            button.set_attribute(
                "aria-pressed",
                if s.node_selected(&row["node"], text(&row["pathKey"])) {
                    "true"
                } else {
                    "false"
                },
            )?;
            button.set_attribute(
                "style",
                &format!("padding-left:{}px", 6 + index(&row["depth"]).min(14) * 10),
            )?;
        } else if !row["group"].is_null() {
            button.set_attribute("data-group-id", &index(&row["group"]["id"]).to_string())?;
        } else {
            button.set_attribute("data-note", text(&row["description"]))?;
        }
        self.dom
            .append(&button, "span", "virtual-label", text(&row["label"]))?;
        self.dom.append(
            &button,
            "span",
            if row["warning"] == true {
                "secondary warn"
            } else {
                "secondary"
            },
            text(&row["secondary"]),
        )?;
        Ok(button)
    }
    pub(super) fn filter_recovery_rows(&self, panel: usize, reset: bool) -> Result {
        let query = self
            .dom
            .value(if panel == 1 {
                "nativeSearch"
            } else {
                "meshSearch"
            })?
            .trim()
            .to_lowercase();
        let rows = Array::new();
        {
            let s = self.state.borrow();
            let list = &s.lists[panel - 1];
            for row in &list.rows {
                let matches = query.is_empty()
                    || ["label", "secondary", "description"]
                        .iter()
                        .any(|key| text(&row[*key]).to_lowercase().contains(&query))
                    || strings(&row["sources"]).any(|key| key.to_lowercase().contains(&query));
                let filtered = query.is_empty() && !list.linked
                    || row["heading"] != true
                        && row["empty"] != true
                        && (!list.linked || s.row_selected(row, panel))
                        && matches;
                if filtered {
                    rows.push(&encode(row)?);
                }
            }
            if rows.length() == 0 {
                rows.push(&encode(&json!({"empty":true,"label":if list.linked{"No linked recovery rows"}else{"No matching recovery rows"}}))?);
            }
        }
        self.recovery_views[panel - 1]
            .get()
            .ok_or_else(|| error("Missing recovery rows"))?
            .set_rows(rows, reset)
    }
    pub(super) fn render_recovery_lists(&self) -> Result {
        for panel in [1, 2] {
            let reset = {
                let mut s = self.state.borrow_mut();
                let stage = s.stages[panel].clone();
                let feature = if panel == 1 { s.feature.clone() } else { None };
                let list = &s.lists[panel - 1];
                let new_stage = !same_stage(&list.stage, &stage);
                let changed =
                    new_stage || !same_stage(&list.feature, &feature) || list.rows.is_empty();
                if !changed {
                    continue;
                }
                let rows = s.build_rows(panel);
                s.lists[panel - 1].stage = stage;
                s.lists[panel - 1].feature = feature;
                s.lists[panel - 1].rows = rows;
                new_stage
            };
            self.filter_recovery_rows(panel, reset)?;
        }
        Ok(())
    }
    fn recovery_click(&self, panel: usize, event: &Event) -> Result {
        if let Some(node) = row_target(event, "[data-expand-graph]")? {
            if let Some(key) = node.get_attribute("data-expand-graph") {
                let mut s = self.state.borrow_mut();
                if !s.expanded_graph_paths.remove(&key) {
                    s.expanded_graph_paths.insert(key);
                }
                s.lists[0].rows = s.build_rows(1);
            }
            return self.filter_recovery_rows(1, false);
        }
        if let Some(row) = row_target(event, "[data-node-id]")? {
            let node_id = row
                .get_attribute("data-node-id")
                .and_then(|v| v.parse::<usize>().ok());
            let node_path = row
                .get_attribute("data-node-path")
                .unwrap_or_default()
                .split('/')
                .filter_map(|v| v.parse::<usize>().ok())
                .collect::<Vec<_>>();
            let node = self.state.borrow().stages[1].as_ref().and_then(|stage| {
                array(&stage["nodes"])
                    .iter()
                    .find(|node| Some(index(&node["id"])) == node_id)
                    .cloned()
            });
            if let Some(node) = node {
                self.pick_node(&node, node_path)?;
            }
            return Ok(());
        }
        if let Some(row) = row_target(event, "[data-group-id]")?
            && let Some(id) = row
                .get_attribute("data-group-id")
                .and_then(|v| v.parse::<usize>().ok())
        {
            return self.pick_group(panel, id);
        }
        if let Some(row) = row_target(event, "[data-note]")?
            && let Some(note) = row.get_attribute("data-note")
        {
            {
                let mut s = self.state.borrow_mut();
                s.pending_replay = None;
                s.selected.clear();
                s.selected_whole = false;
                s.detail = Some(Detail {
                    label: "Recovery diagnostic".into(),
                    kind: TITLES[panel].into(),
                    description: note,
                    ..Default::default()
                });
            }
            self.apply_selection()?;
        }
        Ok(())
    }
    pub(super) fn bind_recovery_rows(self: &Rc<Self>) -> Result {
        for (panel, root, search, linked) in [
            (1, "constructive", "nativeSearch", "nativeLinked"),
            (2, "regions", "meshSearch", "meshLinked"),
        ] {
            self.listen(root, "click", move |a, e| a.recovery_click(panel, &e))?;
            self.listen(search, "input", move |a, _| {
                a.filter_recovery_rows(panel, true)
            })?;
            self.listen(linked, "click", move |a, _| {
                let linked = {
                    let mut s = a.state.borrow_mut();
                    let list = &mut s.lists[panel - 1];
                    list.linked = !list.linked;
                    list.linked
                };
                a.dom
                    .node(if panel == 1 {
                        "nativeLinked"
                    } else {
                        "meshLinked"
                    })?
                    .set_attribute("aria-pressed", if linked { "true" } else { "false" })?;
                a.filter_recovery_rows(panel, true)
            })?;
        }
        Ok(())
    }
    pub(super) fn render_stats(&self, panel: usize) -> Result {
        let root = self
            .dom
            .node("stats")?
            .children()
            .item(u32::try_from(panel).map_err(error)?)
            .ok_or_else(|| error("Missing stats panel"))?;
        root.set_text_content(None);
        let state = self.state.borrow();
        let s = state.visible(panel).map_or(&Value::Null, |v| v.as_ref());
        let valid = !s["status"].is_null() && s["status"] != "error";
        let feature = panel == 1 && state.feature.is_some();
        let deviation = &s["surface_deviation"];
        let source = state.stages[0]
            .as_ref()
            .map_or(&Value::Null, |v| v.as_ref());
        let source_area = number(&source["surface_area_mm2"]);
        let comparable = panel != 0
            && !feature
            && s["status"] == "complete"
            && source["status"] == "complete"
            && source_area > 0.0;
        let area_tip = if comparable {
            format!(
                "Difference from source tessellation: {}%",
                precise(&json!(
                    (number(&s["surface_area_mm2"]) / source_area - 1.0) * 100.0
                ))
            )
        } else {
            "Area of emitted f64 triangles, not exact analytic surface area.".into()
        };
        let reference = panel == 0 && !s["deviation_reference_ms"].is_null();
        let forward = &deviation["source_to_result"];
        let reverse = &deviation["result_to_source"];
        let max = if deviation.is_null() {
            Value::Null
        } else {
            json!(number(&forward["sampled_max_mm"]).max(number(&reverse["sampled_max_mm"])))
        };
        let rms = if deviation.is_null() {
            Value::Null
        } else {
            json!(
                number(&forward["rms_mm"]).hypot(number(&reverse["rms_mm"]))
                    / std::f64::consts::SQRT_2
            )
        };
        let distance_tip = if !deviation.is_null() {
            format!(
                "{} samples each direction · source → result: RMS {}, max {} · result → source: RMS {}, max {} · measurement {}. Sampled estimates, not a certified maximum.",
                num(&forward["samples"]),
                mm(&forward["rms_mm"]),
                mm(&forward["sampled_max_mm"]),
                mm(&reverse["rms_mm"]),
                mm(&reverse["sampled_max_mm"]),
                ms(&deviation["elapsed_ms"])
            )
        } else if reference {
            format!(
                "Reference index built in {}",
                ms(&s["deviation_reference_ms"])
            )
        } else {
            "Enable sampling and rerun. Incomplete geometry and intermediate replays do not receive full-body deviation estimates.".into()
        };
        let distance = |v: &Value| {
            if reference {
                "Reference".into()
            } else if v.is_null() {
                "—".into()
            } else {
                mm(v)
            }
        };
        let count = |v: &Value| {
            if valid {
                array(v).len().to_string()
            } else {
                "—".into()
            }
        };
        let mut rows = vec![
            ("Triangles", num(&s["triangles"]), String::new()),
            ("Faces", num(&s["topology_faces"]), String::new()),
            ("Recovery time", ms(&s["elapsed_ms"]), String::new()),
            (
                "Surface area",
                if valid {
                    format!("{:.6} mm²", number(&s["surface_area_mm2"]))
                } else {
                    "—".into()
                },
                area_tip,
            ),
            ("Sampled max", distance(&max), distance_tip.clone()),
            ("Sampled RMS", distance(&rms), distance_tip),
        ];
        match panel{
            0=>rows.extend([("STEP faces",count(&s["groups"]),String::new()),("Skipped triangles",num(&s["degenerate_triangles"]),String::new()),("Reference index",ms(&s["deviation_reference_ms"]),String::new())]),
            1=>rows.extend([
                if feature{("Replay node",num(&s["preview_node"]),String::new())}else{("CAD nodes",count(&s["nodes"]),String::new())},
                ("Boundary proof",if feature{"Not applicable"}else if valid{if s["native_boundary_verified"]==true{"Verified"}else{"Unverified"}}else{"—"}.into(),String::new()),
                if feature{("Replay faces",num(&s["topology_faces"]),String::new())}else{("Matched faces",if s["native_correspondence_faces"].is_null(){"—".into()}else{format!("{} / {}",num(&s["native_correspondence_faces"]),num(&s["topology_faces"]))},"Faces participating in the certified oriented-carrier correspondence. A group can contain multiple faces on either side.".into())}
            ]),
            2=>rows.extend([("Regions",count(&s["groups"]),String::new()),("Input coverage",if number(&s["input_polygons"])>0.0{format!("{}%",num(&json!(100.0*number(&s["covered_polygons"])/number(&s["input_polygons"]))))}else{"—".into()},String::new()),("Measurement",ms(&deviation["elapsed_ms"]),String::new())]),
            _=>{}
        }
        for (label, value, description) in rows {
            let item = self.dom.append(&root, "div", "metric", "")?;
            item.set_attribute("data-metric", label)?;
            item.set_attribute(
                "title",
                if description.is_empty() {
                    &value
                } else {
                    &description
                },
            )?;
            self.dom.append(&item, "small", "", label)?;
            self.dom.append(&item, "strong", "", &value)?;
        }
        Ok(())
    }
}
