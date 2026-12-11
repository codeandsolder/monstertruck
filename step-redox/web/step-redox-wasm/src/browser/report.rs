use super::{Result, get};
use crate::document::Document as StepDocument;
use step_redox::{parameters::RecoveredCountParameter, patterns::InstancePattern};
use wasm_bindgen::JsCast;
use web_sys::{Document, Element, HtmlElement, HtmlInputElement};

pub(super) fn human_bytes(bytes: f64) -> String {
    let mut value = bytes;
    for unit in ["B", "kB", "MB", "GB"] {
        if value < 1000.0 || unit == "GB" {
            return if unit == "B" {
                format!("{value:.0} {unit}")
            } else {
                format!("{value:.2} {unit}")
            };
        }
        value /= 1000.0;
    }
    unreachable!("finite unit list ends with GB")
}

pub(super) fn text(document: &Document, id: &str, value: &str) -> Result<()> {
    get::<Element>(document, id)?.set_text_content(Some(value));
    Ok(())
}

fn append(
    document: &Document,
    parent: &Element,
    tag: &str,
    class: &str,
    text: &str,
) -> Result<Element> {
    let element = document.create_element(tag)?;
    if !class.is_empty() {
        element.set_class_name(class);
    }
    if !text.is_empty() {
        element.set_text_content(Some(text));
    }
    parent.append_child(&element)?;
    Ok(element)
}

fn row(
    document: &Document,
    host: &Element,
    class: &str,
    heading: &str,
    details: &[String],
) -> Result<Element> {
    let row = append(document, host, "div", class, "")?;
    let info = append(document, &row, "div", "", "")?;
    append(document, &info, "strong", "", heading)?;
    let meta = append(document, &info, "div", "meta", "")?;
    for detail in details {
        append(document, &meta, "span", "", detail)?;
    }
    append(document, &row, "div", "edit", "")
}

fn edit_control(
    document: &Document,
    host: &Element,
    index: usize,
    count: usize,
    coupled: bool,
) -> Result<()> {
    let input = append(
        document,
        host,
        "input",
        if coupled { "sites" } else { "count" },
        "",
    )?
    .dyn_into::<HtmlInputElement>()?;
    input.set_type("number");
    input.set_min(if coupled { "4" } else { "1" });
    input.set_step("1");
    input.set_value(&count.to_string());
    input.set_attribute(
        "aria-label",
        if coupled {
            "site count"
        } else {
            "instance count"
        },
    )?;
    if !coupled {
        let anchor = append(document, host, "select", "anchor", "")?;
        anchor.set_attribute("aria-label", "anchor")?;
        for name in ["center", "start", "end"] {
            append(document, &anchor, "option", "", name)?.set_attribute("value", name)?;
        }
    }
    let button = append(
        document,
        host,
        "button",
        "apply",
        if coupled { "Regenerate" } else { "Apply" },
    )?;
    button.set_attribute("data-edit", if coupled { "count" } else { "pattern" })?;
    button.set_attribute("data-index", &index.to_string())?;
    Ok(())
}

fn render_count(
    document: &Document,
    host: &Element,
    index: usize,
    parameter: &RecoveredCountParameter,
) -> Result<()> {
    let control = row(
        document,
        host,
        "pattern countParameter",
        &format!("Parametric count: {} instances", parameter.total_instances),
        &[
            format!("{} sites", parameter.sites),
            format!("{}/site", parameter.instances_per_site),
            format!("pitch {:.6} mm", parameter.pitch_mm),
            format!("{} coupled body grammars", parameter.periodic_bodies.len()),
            format!("{} coupled rows", parameter.instance_patterns.len()),
        ],
    )?;
    edit_control(document, &control, index, parameter.sites, true)
}

fn render_pattern(
    document: &Document,
    host: &Element,
    index: usize,
    pattern: &InstancePattern,
    coupled: bool,
    editable_sites: Option<usize>,
) -> Result<()> {
    let pitch = pattern
        .pitch
        .iter()
        .map(|value| format!("{value:.6}"))
        .collect::<Vec<_>>()
        .join(" × ");
    let grid = pattern
        .grid_shape
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(" × ");
    let mut details = vec![
        format!("{}D", pattern.dimension),
        format!("pitch {pitch} mm"),
        format!("grid {grid}"),
        format!("residual {:.2e} mm", pattern.max_residual_mm),
    ];
    if coupled {
        details.push("coupled to parametric body".to_owned());
    }
    let instances = pattern.item_ids.len() + usize::from(pattern.implicit_identity_site.is_some());
    let control = row(
        document,
        host,
        "pattern",
        &format!("Pattern {}: {instances} instances", index + 1),
        &details,
    )?;
    if let Some(sites) = editable_sites {
        edit_control(document, &control, index, sites, false)?;
    } else {
        append(
            document,
            &control,
            "span",
            "",
            if coupled {
                "edit through count parameter"
            } else {
                "read-only pattern"
            },
        )?;
    }
    Ok(())
}

pub(super) fn render(document: &Document, output: &StepDocument) -> Result<()> {
    // Browser addresses have at most 32 bits of addressable WASM memory.
    let input = output.input_size as f64;
    let size = output.bytes.len() as f64;
    text(document, "inputBytes", &human_bytes(input))?;
    text(document, "outputBytes", &human_bytes(size))?;
    text(document, "ratio", &format!("{:.2}%", 100.0 * size / input))?;
    text(
        document,
        "entities",
        &output.report.stats.as_ref().map_or_else(
            || "—".to_owned(),
            |stats| format!("{} → {}", stats.input_entities, stats.output_entities),
        ),
    )?;
    text(
        document,
        "recoverySummary",
        &output.report.recovery_summary(),
    )?;
    let audit = &output.report.compatibility;
    let compatibility: Element = get(document, "compatibility")?;
    compatibility.set_class_name(if audit.conservative_structure {
        "compatibility ok"
    } else {
        "compatibility warn"
    });
    compatibility.set_text_content(Some(&if audit.conservative_structure {
        "No audited structural compatibility risks remain.".to_owned()
    } else {
        let detail = audit
            .structural_risk_entities
            .iter()
            .map(|(key, value)| format!("{key}: {value}"))
            .collect::<Vec<_>>()
            .join(" · ");
        format!("Uses compact/less-universal constructs: {detail}")
    }));
    let count_panel: HtmlElement = get(document, "countParamsPanel")?;
    let counts: Element = get(document, "countParams")?;
    counts.set_text_content(None);
    let mut has_count = false;
    for (index, parameter) in output.report.count_parameters.iter().enumerate() {
        if parameter.body_grammar_proven {
            render_count(document, &counts, index, parameter)?;
            has_count = true;
        }
    }
    count_panel.set_hidden(!has_count);
    let patterns_panel: HtmlElement = get(document, "patternsPanel")?;
    let patterns: Element = get(document, "patterns")?;
    patterns.set_text_content(None);
    let coupled = output.report.coupled_patterns();
    for (index, pattern) in output.report.patterns.iter().enumerate() {
        render_pattern(
            document,
            &patterns,
            index,
            pattern,
            coupled.contains(&index),
            output.report.editable_pattern_sites(index),
        )?;
    }
    patterns_panel.set_hidden(output.report.patterns.is_empty());
    text(
        document,
        "report",
        &output.report_json().map_err(super::error)?,
    )
}
