use super::{document, element, error, svg};
use crate::sketch::{ProfileSketch, SketchNode, profile_sketches};
use wasm_bindgen::{JsValue, prelude::wasm_bindgen};
use web_sys::{Document, Element};

fn decode<T: serde::de::DeserializeOwned>(value: &JsValue) -> Result<T, JsValue> {
    let json = js_sys::JSON::stringify(value)?;
    let json = json
        .as_string()
        .ok_or_else(|| error("Expected JSON value"))?;
    serde_json::from_str(&json).map_err(error)
}

#[wasm_bindgen(js_name = profileSketchesForNode)]
pub fn profile_sketches_for_node(nodes: &JsValue, id: Option<usize>) -> Result<JsValue, JsValue> {
    let nodes: Vec<SketchNode> = decode(nodes)?;
    let result = serde_json::to_string(profile_sketches(&nodes, id)).map_err(error)?;
    js_sys::JSON::parse(&result)
}

fn figure(doc: &Document, sketch: &ProfileSketch) -> Result<Element, JsValue> {
    let figure = element(doc, "figure", "profile-sketch", None)?;
    let caption = element(
        doc,
        "figcaption",
        "",
        Some(&format!("{} · sketch-local XY (mm)", sketch.label)),
    )?;
    figure.append_child(&caption)?;
    let (mut min, mut max) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for point in sketch.loops.iter().flatten().flatten() {
        for i in 0..2 {
            min[i] = min[i].min(point[i]);
            max[i] = max[i].max(point[i]);
        }
    }
    if !min.iter().chain(&max).all(|value| value.is_finite()) {
        figure.append_child(
            element(
                doc,
                "p",
                "",
                Some(
                    sketch
                        .error
                        .as_deref()
                        .unwrap_or("No drawable profile curves"),
                ),
            )?
            .as_ref(),
        )?;
        return Ok(figure);
    }
    let [width, height] = std::array::from_fn(|i| max[i] - min[i]);
    let center: [f64; 2] = std::array::from_fn(|i| f64::midpoint(min[i], max[i]));
    let span = width.max(height);
    let mut projected = None;
    if let Some(axis) = sketch.axis {
        let [x, y, _] = axis.origin_mm;
        let [dx, dy, _] = axis.direction;
        let length = dx.hypot(dy);
        let direction = (length > 1e-12).then(|| [dx / length, dy / length]);
        let point = direction.map_or([x, y], |[dx, dy]| {
            let projection = (center[0] - x).mul_add(dx, (center[1] - y) * dy);
            [projection.mul_add(dx, x), projection.mul_add(dy, y)]
        });
        for i in 0..2 {
            min[i] = min[i].min(point[i]);
            max[i] = max[i].max(point[i]);
        }
        projected = Some((point, direction));
    }
    let fit = (max[0] - min[0])
        .max(max[1] - min[1])
        .max(if span == 0.0 { 1.0 } else { span });
    let pad = fit * 0.08;
    let view_box = format!(
        "{} {} {} {}",
        min[0] - pad,
        -max[1] - pad,
        max[0] - min[0] + 2.0 * pad,
        max[1] - min[1] + 2.0 * pad
    );
    let drawing = svg(
        doc,
        "svg",
        &[
            ("viewBox", &view_box),
            ("role", "img"),
            ("aria-label", &format!("{} recovered profile", sketch.label)),
            ("preserveAspectRatio", "xMidYMid meet"),
        ],
    )?;
    if let Some(([x, y], direction)) = projected {
        let node = if let Some([dx, dy]) = direction {
            let d = 2.0 * fit;
            svg(
                doc,
                "line",
                &[
                    ("class", "profile-axis"),
                    ("x1", &(x - d * dx).to_string()),
                    ("y1", &(-y + d * dy).to_string()),
                    ("x2", &(x + d * dx).to_string()),
                    ("y2", &(-y - d * dy).to_string()),
                    ("vector-effect", "non-scaling-stroke"),
                ],
            )?
        } else {
            svg(
                doc,
                "circle",
                &[
                    ("class", "profile-axis-point"),
                    ("cx", &x.to_string()),
                    ("cy", &(-y).to_string()),
                    ("r", &(fit * 0.015).to_string()),
                    ("vector-effect", "non-scaling-stroke"),
                ],
            )?
        };
        drawing.append_child(&node)?;
    }
    for curve in sketch
        .loops
        .iter()
        .flatten()
        .filter(|curve| curve.len() >= 2)
    {
        let points = curve
            .iter()
            .map(|[x, y]| format!("{x},{}", -y))
            .collect::<Vec<_>>()
            .join(" ");
        drawing.append_child(
            svg(
                doc,
                "polyline",
                &[
                    ("class", "profile-curve"),
                    ("points", &points),
                    ("vector-effect", "non-scaling-stroke"),
                ],
            )?
            .as_ref(),
        )?;
    }
    figure.append_child(&drawing)?;
    let count = sketch.loops.len();
    let mut note = format!(
        "{width:.5} × {height:.5} mm · {count} loop{}",
        if count == 1 { "" } else { "s" }
    );
    if let Some(axis) = sketch.axis {
        let in_plane =
            axis.origin_mm[2].abs() <= span.max(1.0) * 1e-9 && axis.direction[2].abs() <= 1e-9;
        note.push_str(if in_plane {
            " · Rotation axis"
        } else {
            " · Rotation axis projected"
        });
    }
    figure.append_child(element(doc, "div", "profile-caption", Some(&note))?.as_ref())?;
    Ok(figure)
}

/// Render the original sampled curves without altering their local coordinates.
pub fn render_sketches(doc: &Document, sketches: &[ProfileSketch]) -> Result<Element, JsValue> {
    let root = element(doc, "div", "profile-sketches", None)?;
    for sketch in sketches {
        root.append_child(figure(doc, sketch)?.as_ref())?;
    }
    Ok(root)
}

#[wasm_bindgen(js_name = renderProfileSketches)]
pub fn render_profile_sketches(sketches: &JsValue) -> Result<Element, JsValue> {
    render_sketches(&document()?, &decode::<Vec<ProfileSketch>>(sketches)?)
}
