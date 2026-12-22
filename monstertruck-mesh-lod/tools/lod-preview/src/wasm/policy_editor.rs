use std::{cell::RefCell, collections::BTreeMap, rc::Rc};

use js_sys::Function;
use monstertruck_inspection_model::browser::{element, listener::Listener};
use serde::Deserialize;
use wasm_bindgen::{JsCast, JsValue, prelude::wasm_bindgen};
use web_sys::{Document, Element, Event, HtmlInputElement, HtmlSelectElement};

use super::error;
use crate::{BakeConfig, ClusterPolicy, Policy, Target, TargetSize, TopologyOptions};

#[derive(Deserialize)]
struct MeshDescription {
    id: usize,
    triangles: usize,
    instances: usize,
    extent_m: f64,
    alpha_tested: bool,
}

#[derive(Deserialize)]
struct Summary {
    config: BakeConfig,
    cluster_defaults: ClusterPolicy,
    mesh_catalogue: Vec<MeshDescription>,
}

fn decode<T: serde::de::DeserializeOwned>(value: &JsValue) -> Result<T, JsValue> {
    let json = js_sys::JSON::stringify(value)?
        .as_string()
        .ok_or_else(|| error("Expected policy metadata"))?;
    serde_json::from_str(&json).map_err(error)
}

fn optional<T: serde::de::DeserializeOwned>(value: &JsValue) -> Result<Option<T>, JsValue> {
    if value.is_null() || value.is_undefined() {
        Ok(None)
    } else {
        decode(value).map(Some)
    }
}

fn number(value: usize) -> f64 { f64::from(u32::try_from(value).unwrap_or(u32::MAX)) }

#[expect(
    clippy::cast_possible_truncation,
    reason = "The value is checked to be a whole nonnegative u32 before conversion"
)]
#[expect(
    clippy::cast_sign_loss,
    reason = "The value is checked to be a whole nonnegative u32 before conversion"
)]
fn integer(value: &str) -> Option<usize> {
    let value = value.parse::<f64>().ok()?;
    (value.is_finite() && value.fract() == 0.0 && (0.0..=f64::from(u32::MAX)).contains(&value))
        .then(|| value as usize)
}

fn finite(value: &str) -> Option<f64> {
    value.parse::<f64>().ok().filter(|value| value.is_finite())
}

#[derive(Default)]
struct Draft {
    config: Option<BakeConfig>,
    defaults: Option<BakeConfig>,
    applied: Option<BakeConfig>,
    summary: Option<Summary>,
    scope: Option<usize>,
    selected: Option<usize>,
    busy: bool,
    invalid: BTreeMap<String, String>,
}

impl Draft {
    fn dirty(&self) -> bool { self.config != self.applied || !self.invalid.is_empty() }

    fn key(&self, field: &str) -> String {
        if field.starts_with("cluster:") {
            field.to_owned()
        } else {
            format!(
                "{}:{field}",
                self.scope
                    .map_or_else(|| "all".into(), |scope| scope.to_string())
            )
        }
    }

    fn policy(&self) -> Option<&Policy> {
        let config = self.config.as_ref()?;
        Some(
            self.scope
                .and_then(|scope| config.overrides.get(&scope))
                .unwrap_or(&config.default),
        )
    }

    fn policy_mut(&mut self) -> Option<&mut Policy> {
        let config = self.config.as_mut()?;
        if let Some(scope) = self.scope {
            config.overrides.get_mut(&scope)
        } else {
            Some(&mut config.default)
        }
    }

    fn affected(&self) -> impl Iterator<Item = &MeshDescription> {
        let overrides = self.config.as_ref().map(|config| &config.overrides);
        self.summary
            .iter()
            .flat_map(|summary| &summary.mesh_catalogue)
            .filter(move |mesh| {
                self.scope.map_or_else(
                    || !overrides.is_some_and(|overrides| overrides.contains_key(&mesh.id)),
                    |scope| mesh.id == scope,
                )
            })
    }

    fn validate(&self) -> anyhow::Result<()> {
        let config = self
            .config
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("Load a model first."))?;
        let summary = self
            .summary
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("Load a model first."))?;
        anyhow::ensure!(
            self.invalid.is_empty(),
            "Enter valid finite numbers for all policy fields."
        );
        config.validate(summary.mesh_catalogue.len())?;
        for mesh in &summary.mesh_catalogue {
            config.policy(mesh.id).validate_for_mesh(mesh.triangles)?;
        }
        Ok(())
    }

    fn estimate(&self, index: usize) -> Option<usize> {
        let policy = self.policy()?;
        let target = policy.targets.get(index)?;
        if self
            .invalid
            .contains_key(&self.key(&format!("target:{index}:size")))
            || self.invalid.contains_key(&self.key("minimum"))
        {
            return None;
        }
        Some(self.affected().fold(0usize, |total, mesh| {
            let triangles = if mesh.triangles < policy.minimum_triangles
                || (policy.preserve_alpha_tested && mesh.alpha_tested)
            {
                mesh.triangles
            } else {
                target.size.count(mesh.triangles)
            };
            total.saturating_add(triangles.saturating_mul(mesh.instances))
        }))
    }

    fn update_number(&mut self, field: &str, value: &str) {
        let key = self.key(field);
        let valid = self.apply_number(field, value);
        if valid {
            self.invalid.remove(&key);
        } else {
            self.invalid.insert(key, value.to_owned());
        }
    }

    fn apply_number(&mut self, field: &str, value: &str) -> bool {
        if let Some(field) = field.strip_prefix("cluster:") {
            let Some(cluster) = self
                .config
                .as_mut()
                .and_then(|config| config.cluster.as_mut())
            else {
                return false;
            };
            let Some(value) = integer(value) else {
                return false;
            };
            match field {
                "max" => cluster.max_triangles = value,
                "minimum" => cluster.minimum_triangles = value,
                "quantization" => {
                    let Ok(bits) = u32::try_from(value) else {
                        return false;
                    };
                    cluster.quantization_bits = bits;
                }
                _ => return false,
            }
            return true;
        }
        let Some(policy) = self.policy_mut() else {
            return false;
        };
        if field == "minimum" {
            let Some(value) = integer(value) else {
                return false;
            };
            policy.minimum_triangles = value;
            return true;
        }
        let Some((index, member)) = target_field(field) else {
            return false;
        };
        let Some(target) = policy.targets.get_mut(index) else {
            return false;
        };
        match member {
            "size" => match target.size {
                TargetSize::Fraction(_) => {
                    let Some(value) = finite(value) else {
                        return false;
                    };
                    target.size = TargetSize::Fraction(value / 100.0);
                }
                TargetSize::Triangles(_) => {
                    let Some(value) = integer(value) else {
                        return false;
                    };
                    target.size = TargetSize::Triangles(value);
                }
            },
            "error" => {
                let Some(value) = finite(value) else {
                    return false;
                };
                let value = value / if target.absolute { 1.0 } else { 100.0 };
                if value.abs() > f64::from(f32::MAX) {
                    return false;
                }
                #[expect(
                    clippy::cast_possible_truncation,
                    reason = "The kernel policy stores its validated finite error as f32"
                )]
                {
                    target.error = value as f32;
                }
            }
            _ => return false,
        }
        true
    }

    fn toggle(&mut self, field: &str, checked: bool) -> bool {
        if let Some(field) = field.strip_prefix("cluster:") {
            let Some(cluster) = self
                .config
                .as_mut()
                .and_then(|config| config.cluster.as_mut())
            else {
                return false;
            };
            match field {
                "lock" => cluster.lock_boundaries = checked,
                "uv" => cluster.protect_uv = checked,
                _ => return false,
            }
            return false;
        }
        let Some(policy) = self.policy_mut() else {
            return false;
        };
        match field {
            "planar" => policy.planar = checked,
            "alpha" => {
                policy.preserve_alpha_tested = checked;
                return true;
            }
            _ => {
                if let Some((index, member)) = target_field(field)
                    && let Some(target) = policy.targets.get_mut(index)
                {
                    match member {
                        "lock" => target.topology.lock_border = checked,
                        "permissive" => target.topology.permissive = checked,
                        "prune" => target.topology.prune = checked,
                        _ => {}
                    }
                }
            }
        }
        false
    }

    fn select(&mut self, field: &str, value: &str) -> bool {
        match field {
            "scope" => {
                self.scope = value.parse().ok();
                return false;
            }
            "algorithm" => {
                if let (Some(config), Some(summary)) = (&mut self.config, &self.summary) {
                    config.cluster = (value == "cluster").then(|| summary.cluster_defaults.clone());
                    self.invalid.retain(|key, _| !key.starts_with("cluster:"));
                }
                return true;
            }
            _ => {}
        }
        let source = self
            .affected()
            .map(|mesh| mesh.triangles)
            .max()
            .unwrap_or(2)
            .max(2);
        let Some((index, member)) = target_field(field) else {
            return false;
        };
        let Some(target) = self
            .policy_mut()
            .and_then(|policy| policy.targets.get_mut(index))
        else {
            return false;
        };
        match member {
            "size-units" => {
                let count = target.size.count(source);
                target.size = if value == "triangles" {
                    TargetSize::Triangles(count.max(1))
                } else {
                    TargetSize::Fraction(number(count.min(source - 1)) / number(source))
                };
                self.invalid
                    .remove(&self.key(&format!("target:{index}:size")));
            }
            "error-units" => {
                target.absolute = value == "absolute";
                self.invalid
                    .remove(&self.key(&format!("target:{index}:error")));
            }
            _ => return false,
        }
        true
    }

    fn action(&mut self, action: &str) -> bool {
        match action {
            "all" => {
                self.scope = None;
                return false;
            }
            "customize" => {
                if let (Some(config), Some(id)) = (&mut self.config, self.selected) {
                    let existed = config.overrides.contains_key(&id);
                    config
                        .overrides
                        .entry(id)
                        .or_insert_with(|| config.default.clone());
                    self.scope = Some(id);
                    return !existed;
                }
            }
            "global" => {
                if let (Some(config), Some(id)) = (&mut self.config, self.scope.take()) {
                    config.overrides.remove(&id);
                    self.invalid
                        .retain(|key, _| !key.starts_with(&format!("{id}:")));
                    return true;
                }
            }
            "restore" => {
                self.config = self.defaults.clone();
                self.scope = None;
                self.invalid.clear();
                return true;
            }
            "add" => {
                if let Some(policy) = self.policy_mut().filter(|policy| policy.targets.len() < 64) {
                    let previous = policy.targets.last();
                    let size =
                        match previous.map_or(TargetSize::Fraction(1.0), |target| target.size) {
                            TargetSize::Fraction(value) => TargetSize::Fraction(value / 2.0),
                            TargetSize::Triangles(value) if value > 1 => {
                                TargetSize::Triangles(value / 2)
                            }
                            TargetSize::Triangles(_) => return false,
                        };
                    let target = previous.cloned().map_or_else(
                        || Target {
                            size,
                            error: 0.0025,
                            absolute: false,
                            topology: TopologyOptions {
                                lock_border: false,
                                permissive: false,
                                prune: false,
                            },
                        },
                        |mut target| {
                            target.size = size;
                            target
                        },
                    );
                    policy.targets.push(target);
                    return true;
                }
            }
            _ => {
                if let Some(index) = action
                    .strip_prefix("remove:")
                    .and_then(|index| index.parse::<usize>().ok())
                    && let Some(policy) = self
                        .policy_mut()
                        .filter(|policy| index < policy.targets.len())
                {
                    policy.targets.remove(index);
                    let prefix = self.key("target:");
                    let old = std::mem::take(&mut self.invalid);
                    for (key, value) in old {
                        if let Some((target, field)) = key
                            .strip_prefix(&prefix)
                            .and_then(|tail| tail.split_once(':'))
                            .and_then(|(target, field)| {
                                target.parse::<usize>().ok().map(|target| (target, field))
                            })
                        {
                            if target != index {
                                self.invalid.insert(
                                    format!(
                                        "{prefix}{}:{field}",
                                        target - usize::from(target > index)
                                    ),
                                    value,
                                );
                            }
                        } else {
                            self.invalid.insert(key, value);
                        }
                    }
                    return true;
                }
            }
        }
        false
    }
}

fn target_field(field: &str) -> Option<(usize, &str)> {
    let (index, member) = field.strip_prefix("target:")?.split_once(':')?;
    Some((index.parse().ok()?, member))
}

struct Editor {
    doc: Document,
    root: Element,
    status: Element,
    change: Function,
    draft: RefCell<Draft>,
    listeners: RefCell<Vec<Listener>>,
}

impl Editor {
    fn add(
        &self,
        parent: &Element,
        tag: &str,
        class: &str,
        text: Option<&str>,
    ) -> Result<Element, JsValue> {
        let node = element(&self.doc, tag, class, text)?;
        parent.append_child(&node)?;
        Ok(node)
    }

    fn button(&self, parent: &Element, label: &str, action: &str) -> Result<(), JsValue> {
        let node = self.add(parent, "button", "", Some(label))?;
        node.set_attribute("type", "button")?;
        node.set_attribute("data-action", action)
    }

    fn selector(
        &self,
        parent: &Element,
        field: &str,
        label: &str,
        options: &[(&str, &str)],
        value: &str,
    ) -> Result<HtmlSelectElement, JsValue> {
        let select: HtmlSelectElement = self.add(parent, "select", "", None)?.dyn_into()?;
        select.set_attribute("data-field", field)?;
        select.set_attribute("aria-label", label)?;
        for (text, value) in options {
            let option = self.add(&select, "option", "", Some(text))?;
            option.set_attribute("value", value)?;
        }
        select.set_value(value);
        Ok(select)
    }

    fn number(
        &self,
        parent: &Element,
        draft: &Draft,
        field: &str,
        label: &str,
        value: f64,
        min: f64,
        max: Option<f64>,
        integer: bool,
    ) -> Result<(), JsValue> {
        let row = self.add(parent, "label", "policy-field", Some(label))?;
        let input: HtmlInputElement = self.add(&row, "input", "", None)?.dyn_into()?;
        input.set_type("number");
        input.set_attribute("data-field", field)?;
        input.set_min(&min.to_string());
        if let Some(max) = max {
            input.set_max(&max.to_string());
        }
        input.set_step(if integer { "1" } else { "any" });
        input.set_value(
            &draft
                .invalid
                .get(&draft.key(field))
                .cloned()
                .unwrap_or_else(|| value.to_string()),
        );
        Ok(())
    }

    fn toggle(
        &self,
        parent: &Element,
        field: &str,
        label: &str,
        checked: bool,
    ) -> Result<(), JsValue> {
        let row = self.add(parent, "label", "policy-check", None)?;
        let input: HtmlInputElement = self.add(&row, "input", "", None)?.dyn_into()?;
        input.set_type("checkbox");
        input.set_attribute("data-field", field)?;
        input.set_checked(checked);
        row.append_child(&self.doc.create_text_node(label))?;
        Ok(())
    }

    fn sync_busy(&self, busy: bool) -> Result<(), JsValue> {
        let controls = self.root.query_selector_all("input,select,button")?;
        for index in 0..controls.length() {
            if let Some(node) = controls
                .item(index)
                .and_then(|node| node.dyn_into::<Element>().ok())
            {
                node.toggle_attribute_with_force("disabled", busy)?;
            }
        }
        Ok(())
    }

    fn update_estimates(&self, draft: &Draft) -> Result<(), JsValue> {
        for index in 0..draft.policy().map_or(0, |policy| policy.targets.len()) {
            if let Some(node) = self
                .root
                .query_selector(&format!("[data-estimate='{index}']"))?
            {
                node.set_text_content(Some(&draft.estimate(index).map_or_else(
                    || "Invalid target".into(),
                    |count| format!("{count} target tris"),
                )));
            }
        }
        Ok(())
    }

    fn refresh_status(&self) {
        let dirty = self.draft.borrow().dirty();
        self.status
            .set_text_content(Some(if dirty { "Edited · apply" } else { "Applied" }));
    }

    fn changed(&self) -> Result<(), JsValue> {
        self.refresh_status();
        self.change.call0(&JsValue::UNDEFINED)?;
        Ok(())
    }

    fn render(&self) -> Result<(), JsValue> {
        self.root.set_text_content(None);
        let draft = self.draft.borrow();
        let (Some(config), Some(summary)) = (&draft.config, &draft.summary) else {
            self.status.set_text_content(Some("Load a model"));
            return Ok(());
        };
        let engine = self.add(
            &self.root,
            "label",
            "policy-field",
            Some("Generation algorithm"),
        )?;
        let selector = self.selector(
            &engine,
            "algorithm",
            "Generation algorithm",
            &[
                ("Whole-mesh index tiers", "numeric"),
                ("Cluster hierarchy (experimental)", "cluster"),
            ],
            if config.cluster.is_some() {
                "cluster"
            } else {
                "numeric"
            },
        )?;
        selector.set_id("lodAlgorithm");
        if let Some(cluster) = &config.cluster {
            let section = self.add(&self.root, "div", "policy-tier", None)?;
            self.add(&section, "strong", "", Some("Hierarchy settings"))?;
            self.number(
                &section,
                &draft,
                "cluster:max",
                "Max triangles per cluster",
                number(cluster.max_triangles),
                4.0,
                Some(256.0),
                true,
            )?;
            self.number(
                &section,
                &draft,
                "cluster:quantization",
                "Quantization bits",
                f64::from(cluster.quantization_bits),
                8.0,
                Some(24.0),
                true,
            )?;
            self.number(
                &section,
                &draft,
                "cluster:minimum",
                "Cluster minimum triangles",
                number(cluster.minimum_triangles),
                0.0,
                None,
                true,
            )?;
            self.toggle(
                &section,
                "cluster:lock",
                "Lock geometric boundaries",
                cluster.lock_boundaries,
            )?;
            self.toggle(
                &section,
                "cluster:uv",
                "Protect primary/secondary UV seams",
                cluster.protect_uv,
            )?;
            self.add(&section, "p", "small muted", Some("Uses the actual cluster DAG builder and source-relative cut selector. Vessel clustering is experimental; excluded meshes retain source geometry."))?;
        }
        let nav = self.add(&self.root, "div", "policy-scope", None)?;
        self.button(&nav, "All meshes", "all")?;
        let mut options = vec![("Global defaults".to_owned(), "all".to_owned())];
        options.extend(
            config
                .overrides
                .keys()
                .map(|key| (format!("Mesh #{key}"), key.to_string())),
        );
        let options: Vec<_> = options
            .iter()
            .map(|(text, value)| (text.as_str(), value.as_str()))
            .collect();
        self.selector(
            &nav,
            "scope",
            "Mesh policy scope",
            &options,
            &draft
                .scope
                .map_or_else(|| "all".into(), |scope| scope.to_string()),
        )?;
        if let Some(id) = draft.selected {
            self.button(
                &nav,
                &format!(
                    "{} mesh #{id}",
                    if config.overrides.contains_key(&id) {
                        "Edit"
                    } else {
                        "Customize"
                    }
                ),
                "customize",
            )?;
        }
        let affected: Vec<_> = draft.affected().collect();
        let instances: usize = affected.iter().map(|mesh| mesh.instances).sum();
        let triangles: usize = affected
            .iter()
            .map(|mesh| mesh.triangles.saturating_mul(mesh.instances))
            .sum();
        let mut description = format!(
            "{} definitions · {instances} instances · {triangles} source triangles",
            affected.len()
        );
        if let Some(scope) = draft.scope
            && let Some(mesh) = summary.mesh_catalogue.iter().find(|mesh| mesh.id == scope)
        {
            use std::fmt::Write as _;
            write!(
                description,
                " · {:.5} m mesh extent{}",
                mesh.extent_m,
                if mesh.alpha_tested {
                    " · alpha-tested"
                } else {
                    ""
                }
            )
            .map_err(error)?;
        }
        self.add(&self.root, "p", "small muted", Some(&description))?;
        let Some(policy) = draft.policy() else {
            return Ok(());
        };
        self.toggle(&self.root, "planar", "Exact planar prepass", policy.planar)?;
        self.toggle(
            &self.root,
            "alpha",
            "Preserve alpha-tested meshes",
            policy.preserve_alpha_tested,
        )?;
        self.number(
            &self.root,
            &draft,
            "minimum",
            "Skip meshes below triangles",
            number(policy.minimum_triangles),
            0.0,
            None,
            true,
        )?;
        if config.cluster.is_none() {
            self.add(&self.root, "p", "small muted", Some("Each numeric tier targets a percentage of the original triangles or an exact triangle cap per mesh. Error is relative to each mesh extent (%) or absolute (m); switching units reinterprets the stored limit. Topology and attributes may limit reduction."))?;
            let rows = self.add(&self.root, "div", "policy-tiers", None)?;
            for (index, target) in policy.targets.iter().enumerate() {
                let key = |member| format!("target:{index}:{member}");
                let card = self.add(&rows, "div", "policy-tier", None)?;
                let heading = self.add(&card, "div", "policy-tier-heading", None)?;
                self.add(
                    &heading,
                    "strong",
                    "",
                    Some(&format!("Target {}", index + 1)),
                )?;
                self.add(&heading, "span", "muted small", None)?
                    .set_attribute("data-estimate", &index.to_string())?;
                self.button(&heading, "Remove", &format!("remove:{index}"))?;
                let fields = self.add(&card, "div", "policy-target-fields", None)?;
                let (absolute, size) = match target.size {
                    TargetSize::Triangles(size) => (true, number(size)),
                    TargetSize::Fraction(fraction) => (false, fraction * 100.0),
                };
                self.number(
                    &fields,
                    &draft,
                    &key("size"),
                    if absolute {
                        "Triangles per mesh"
                    } else {
                        "Retain %"
                    },
                    size,
                    if absolute { 1.0 } else { 0.0 },
                    (!absolute).then_some(100.0),
                    absolute,
                )?;
                self.selector(
                    &fields,
                    &key("size-units"),
                    "Tier triangle target units",
                    &[("Retained %", "fraction"), ("Triangle cap", "triangles")],
                    if absolute { "triangles" } else { "fraction" },
                )?;
                self.number(
                    &fields,
                    &draft,
                    &key("error"),
                    if target.absolute {
                        "Error (m)"
                    } else {
                        "Error (% extent)"
                    },
                    f64::from(target.error) * if target.absolute { 1.0 } else { 100.0 },
                    0.0,
                    None,
                    false,
                )?;
                self.selector(
                    &fields,
                    &key("error-units"),
                    "Tier error units",
                    &[("Relative (%)", "relative"), ("Absolute (m)", "absolute")],
                    if target.absolute {
                        "absolute"
                    } else {
                        "relative"
                    },
                )?;
                for (member, label, value) in [
                    ("lock", "Lock borders", target.topology.lock_border),
                    (
                        "permissive",
                        "Permit seam collapse",
                        target.topology.permissive,
                    ),
                    ("prune", "Prune disconnected pieces", target.topology.prune),
                ] {
                    self.toggle(&card, &key(member), label, value)?;
                }
            }
            if policy.targets.len() < 64 {
                self.button(&self.root, "Add coarser reduction target", "add")?;
            }
        } else {
            self.add(&self.root, "p", "small muted", Some("Cluster levels are generated by the hierarchy, not the whole-mesh target table. The numeric targets are retained when switching modes."))?;
        }
        if let Some(scope) = draft.scope {
            self.button(
                &self.root,
                &format!("Use global policy for mesh #{scope}"),
                "global",
            )?;
        }
        self.button(&self.root, "Restore model defaults", "restore")?;
        self.update_estimates(&draft)?;
        self.sync_busy(draft.busy)?;
        self.status.set_text_content(Some(if draft.dirty() {
            "Edited · apply"
        } else {
            "Applied"
        }));
        Ok(())
    }

    fn event(&self, event: Event) -> Result<(), JsValue> {
        let Some(target) = event
            .target()
            .and_then(|target| target.dyn_into::<Element>().ok())
        else {
            return Ok(());
        };
        let (changed, redraw) = {
            let mut draft = self.draft.borrow_mut();
            if draft.busy {
                return Ok(());
            }
            match event.type_().as_str() {
                "click" => {
                    let Some(action) = target
                        .closest("[data-action]")?
                        .and_then(|node| node.get_attribute("data-action"))
                    else {
                        return Ok(());
                    };
                    (draft.action(&action), true)
                }
                "input" => {
                    let Some(input) = target
                        .dyn_ref::<HtmlInputElement>()
                        .filter(|input| input.type_() == "number")
                    else {
                        return Ok(());
                    };
                    let Some(field) = input.get_attribute("data-field") else {
                        return Ok(());
                    };
                    draft.update_number(&field, &input.value());
                    (true, false)
                }
                "change" => {
                    let Some(field) = target.get_attribute("data-field") else {
                        return Ok(());
                    };
                    if let Some(select) = target.dyn_ref::<HtmlSelectElement>() {
                        (draft.select(&field, &select.value()), true)
                    } else if let Some(input) = target
                        .dyn_ref::<HtmlInputElement>()
                        .filter(|input| input.type_() == "checkbox")
                    {
                        (true, draft.toggle(&field, input.checked()))
                    } else {
                        return Ok(());
                    }
                }
                _ => return Ok(()),
            }
        };
        if redraw {
            self.render()?;
        } else {
            self.update_estimates(&self.draft.borrow())?;
        }
        if changed {
            self.changed()?;
        }
        Ok(())
    }
}

/// Retained editor for the exact kernel bake policy. Invalid intermediate
/// number input is preserved separately and cannot reach a bake request.
#[wasm_bindgen]
pub struct PolicyEditor(Rc<Editor>);

#[wasm_bindgen]
impl PolicyEditor {
    #[wasm_bindgen(constructor)]
    pub fn new(root: Element, status: Element, change: Function) -> Result<Self, JsValue> {
        let doc = root
            .owner_document()
            .ok_or_else(|| error("Missing editor document"))?;
        let editor = Rc::new(Editor {
            doc,
            root,
            status,
            change,
            draft: RefCell::new(Draft::default()),
            listeners: RefCell::new(Vec::new()),
        });
        for kind in ["input", "change", "click"] {
            let weak = Rc::downgrade(&editor);
            let listener = Listener::bind(&editor.root, kind, move |event| {
                if let Some(editor) = weak.upgrade()
                    && let Err(cause) = editor.event(event)
                {
                    web_sys::console::error_1(&cause);
                }
            })?;
            editor.listeners.borrow_mut().push(listener);
        }
        Ok(Self(editor))
    }

    #[wasm_bindgen(getter)]
    pub fn config(&self) -> Result<JsValue, JsValue> {
        let draft = self.0.draft.borrow();
        js_sys::JSON::parse(&serde_json::to_string(&draft.config).map_err(error)?)
    }

    #[wasm_bindgen(getter)]
    pub fn dirty(&self) -> bool { self.0.draft.borrow().dirty() }

    pub fn reset(&self, defaults: JsValue, config: JsValue) -> Result<(), JsValue> {
        let busy = self.0.draft.borrow().busy;
        let config = optional(&config)?;
        self.0.draft.replace(Draft {
            defaults: optional(&defaults)?,
            applied: config.clone(),
            config,
            busy,
            ..Draft::default()
        });
        self.0.render()
    }

    pub fn load(&self, summary: JsValue) -> Result<(), JsValue> {
        let summary: Summary = decode(&summary)?;
        {
            let mut draft = self.0.draft.borrow_mut();
            draft.config = Some(summary.config.clone());
            draft.applied = Some(summary.config.clone());
            draft.summary = Some(summary);
            draft.invalid.clear();
            if draft.scope.is_some_and(|scope| {
                !draft
                    .config
                    .as_ref()
                    .is_some_and(|config| config.overrides.contains_key(&scope))
            }) {
                draft.scope = None;
            }
        }
        self.0.render()
    }

    pub fn select(&self, mesh: Option<usize>) -> Result<(), JsValue> {
        {
            let mut draft = self.0.draft.borrow_mut();
            if draft.selected == mesh {
                return Ok(());
            }
            draft.selected = mesh;
        }
        self.0.render()
    }

    #[wasm_bindgen(js_name = setBusy)]
    pub fn set_busy(&self, busy: bool) -> Result<(), JsValue> {
        self.0.draft.borrow_mut().busy = busy;
        self.0.sync_busy(busy)
    }

    pub fn validate(&self) -> Option<String> {
        self.0
            .draft
            .borrow()
            .validate()
            .err()
            .map(|cause| cause.to_string())
    }
}
