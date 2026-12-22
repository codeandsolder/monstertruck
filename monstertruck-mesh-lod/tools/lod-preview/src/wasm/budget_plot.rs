use super::{LodBudgetCurve, error};
use crate::{BudgetCurve, BudgetPoint};
use js_sys::Function;
use monstertruck_inspection_model::browser::svg;
use std::{cell::RefCell, rc::Rc};
use wasm_bindgen::{JsCast, JsValue, closure::Closure, prelude::wasm_bindgen};
use web_sys::{Document, Element, PointerEvent};

const LEFT: f64 = 44.0;
const RIGHT: f64 = 274.0;
const TOP: f64 = 15.0;
const BOTTOM: f64 = 112.0;

fn count(value: usize) -> f64 { f64::from(u32::try_from(value).unwrap_or(u32::MAX)) }

struct Cursor {
    line: Element,
    current: Element,
    external: Element,
    root: Element,
}

struct Plot {
    doc: Document,
    svg: Element,
    caption: Element,
    curve: Option<BudgetCurve>,
    budget: f64,
    active: bool,
    maximum: f64,
    knee: f64,
    cursor: Option<Cursor>,
}

impl Plot {
    fn x(&self, error: f64) -> f64 {
        LEFT + (RIGHT - LEFT) * (error.max(0.0) / self.knee).ln_1p()
            / (self.maximum / self.knee).ln_1p()
    }

    fn y(&self, triangles: f64) -> f64 {
        let source = self
            .curve
            .as_ref()
            .map_or(1.0, |curve| count(curve.source()).max(1.0));
        BOTTOM - (BOTTOM - TOP) * triangles / source
    }

    fn append(
        &self,
        name: &str,
        attributes: &[(&str, &str)],
        text: Option<&str>,
    ) -> Result<Element, JsValue> {
        let node = svg(&self.doc, name, attributes)?;
        node.set_text_content(text);
        self.svg.append_child(&node)?;
        Ok(node)
    }

    fn render(&mut self) -> Result<(), JsValue> {
        self.svg.set_text_content(None);
        self.cursor = None;
        let Some(curve) = &self.curve else {
            self.caption
                .set_text_content(Some("Load a model to inspect its error/cost curve."));
            self.svg.class_list().remove_1("interactive")?;
            return Ok(());
        };
        let points = curve.points();
        let Some(first) = points.first() else {
            return Err(error("Empty LOD curve"));
        };
        self.maximum = points.last().map_or(
            1.0,
            |point| if point.error > 0.0 { point.error } else { 1.0 },
        );
        self.knee = (self.maximum * 0.01).max(f64::MIN_POSITIVE);
        for fraction in [0.0, 0.5, 1.0] {
            let triangles = count(curve.source()) * fraction;
            let y = self.y(triangles);
            self.append(
                "line",
                &[
                    ("x1", "44"),
                    ("x2", "274"),
                    ("y1", &y.to_string()),
                    ("y2", &y.to_string()),
                    ("class", "budget-grid"),
                ],
                None,
            )?;
            self.append(
                "text",
                &[
                    ("x", "39"),
                    ("y", &(y + 3.0).to_string()),
                    ("text-anchor", "end"),
                    ("class", "budget-axis"),
                ],
                Some(&format!("{triangles:.0}")),
            )?;
        }
        for (fraction, anchor) in [(0.0, "start"), (0.5, "middle"), (1.0, "end")] {
            let error = self.knee * (fraction * (self.maximum / self.knee).ln_1p()).exp_m1();
            self.append(
                "text",
                &[
                    ("x", &self.x(error).to_string()),
                    ("y", "128"),
                    ("text-anchor", anchor),
                    ("class", "budget-axis"),
                ],
                Some(&format!("{error:.4} px")),
            )?;
        }
        for (class, current) in [("external", false), ("current", true)] {
            let y = |point: &BudgetPoint| {
                self.y(count(if current {
                    point.current
                } else {
                    point.external
                }))
            };
            let mut last_x = LEFT;
            let mut last_y = y(first);
            let mut path = format!("M{LEFT} {last_y}");
            let mut bins: Vec<(f64, f64)> = Vec::new();
            for point in &points[1..] {
                let x = (self.x(point.error) * 4.0).round() / 4.0;
                let value = y(point);
                if let Some(last) = bins.last_mut().filter(|last| last.0 == x) {
                    last.1 = value;
                } else {
                    bins.push((x, value));
                }
            }
            use std::fmt::Write as _;
            for (x, y) in bins {
                if y == last_y {
                    continue;
                }
                if x != last_x {
                    write!(path, "H{x}").map_err(error)?;
                }
                write!(path, "V{y}").map_err(error)?;
                last_x = x;
                last_y = y;
            }
            write!(path, "H{RIGHT}").map_err(error)?;
            self.append(
                "path",
                &[
                    ("d", &path),
                    ("class", &format!("budget-series {class}")),
                    ("fill", "none"),
                ],
                None,
            )?;
        }
        let root = svg(&self.doc, "g", &[])?;
        let line = svg(
            &self.doc,
            "line",
            &[("y1", "15"), ("y2", "112"), ("class", "budget-marker")],
        )?;
        let current = svg(
            &self.doc,
            "circle",
            &[("r", "3"), ("class", "budget-dot current")],
        )?;
        let external = svg(
            &self.doc,
            "circle",
            &[("r", "3"), ("class", "budget-dot external")],
        )?;
        for node in [&line, &external, &current] {
            root.append_child(node)?;
        }
        self.svg.append_child(&root)?;
        self.cursor = Some(Cursor {
            line,
            current,
            external,
            root,
        });
        self.update()
    }

    fn update(&self) -> Result<(), JsValue> {
        let (Some(curve), Some(cursor)) = (&self.curve, &self.cursor) else {
            return Ok(());
        };
        let point = curve.cut_at(self.budget);
        let x = self.x(self.budget.min(self.maximum)).to_string();
        cursor
            .root
            .set_attribute("style", if self.active { "" } else { "display:none" })?;
        cursor.line.set_attribute("x1", &x)?;
        cursor.line.set_attribute("x2", &x)?;
        for (node, triangles) in [
            (&cursor.current, point.current),
            (&cursor.external, point.external),
        ] {
            node.set_attribute("cx", &x)?;
            node.set_attribute("cy", &self.y(count(triangles)).to_string())?;
        }
        let text = if self.active {
            format!(
                "At {:.4} px: {} current · {} external tris",
                self.budget, point.current, point.external
            )
        } else {
            "Switch to error-budget mode to select a cut on the curve.".into()
        };
        self.caption.set_text_content(Some(&text));
        self.svg
            .class_list()
            .toggle_with_force("interactive", self.active)?;
        Ok(())
    }

    fn nearest(&self, client_x: f64) -> Option<f64> {
        let curve = self.curve.as_ref().filter(|_| self.active)?;
        let rect = self.svg.get_bounding_client_rect();
        if rect.width() <= 0.0 {
            return None;
        }
        let target = ((client_x - rect.left()) * 288.0 / rect.width()).clamp(LEFT, RIGHT);
        let points = curve.points();
        let right = points
            .partition_point(|point| self.x(point.error) < target)
            .min(points.len().saturating_sub(1));
        let right = points.get(right)?;
        let left = &points[points
            .partition_point(|point| self.x(point.error) < target)
            .saturating_sub(1)
            .min(points.len() - 1)];
        Some(
            if (target - self.x(left.error)).abs() <= (self.x(right.error) - target).abs() {
                left.error
            } else {
                right.error
            },
        )
    }
}

/// Retained SVG view over the exact Rust budget catalogue. Pointer selection
/// chooses a real transition; display binning never changes the cut selector.
#[wasm_bindgen]
pub struct BudgetPlot {
    state: Rc<RefCell<Plot>>,
    listener: Closure<dyn FnMut(PointerEvent)>,
}

#[wasm_bindgen]
impl BudgetPlot {
    #[wasm_bindgen(constructor)]
    pub fn new(svg: Element, caption: Element, on_budget: Function) -> Result<Self, JsValue> {
        let doc = svg
            .owner_document()
            .ok_or_else(|| error("Missing plot document"))?;
        svg.set_attribute("viewBox", "0 0 288 140")?;
        let state = Rc::new(RefCell::new(Plot {
            doc,
            svg: svg.clone(),
            caption,
            curve: None,
            budget: 0.0,
            active: false,
            maximum: 1.0,
            knee: 1.0,
            cursor: None,
        }));
        let weak = Rc::downgrade(&state);
        let listener = Closure::wrap(Box::new(move |event: PointerEvent| {
            if event.button() != 0 {
                return;
            }
            let Some(state) = weak.upgrade() else {
                return;
            };
            let nearest = state.borrow().nearest(f64::from(event.client_x()));
            if let Some(budget) = nearest
                && let Err(cause) = on_budget.call1(&JsValue::UNDEFINED, &JsValue::from_f64(budget))
            {
                web_sys::console::error_1(&cause);
            }
        }) as Box<dyn FnMut(PointerEvent)>);
        svg.add_event_listener_with_callback("pointerdown", listener.as_ref().unchecked_ref())?;
        Ok(Self { state, listener })
    }

    #[wasm_bindgen(js_name = setCurve)]
    pub fn set_curve(&self, curve: &LodBudgetCurve) -> Result<(), JsValue> {
        let mut state = self.state.borrow_mut();
        state.curve = Some(curve.0.clone());
        state.render()
    }

    pub fn clear(&self) -> Result<(), JsValue> {
        let mut state = self.state.borrow_mut();
        state.curve = None;
        state.render()
    }

    #[wasm_bindgen(js_name = setBudget)]
    pub fn set_budget(&self, budget: f64, active: bool) -> Result<(), JsValue> {
        if !budget.is_finite() || budget < 0.0 {
            return Err(error("Invalid projected budget"));
        }
        let mut state = self.state.borrow_mut();
        state.budget = budget;
        state.active = active;
        state.update()
    }
}

impl Drop for BudgetPlot {
    fn drop(&mut self) {
        let _ = self.state.borrow().svg.remove_event_listener_with_callback(
            "pointerdown",
            self.listener.as_ref().unchecked_ref(),
        );
    }
}
