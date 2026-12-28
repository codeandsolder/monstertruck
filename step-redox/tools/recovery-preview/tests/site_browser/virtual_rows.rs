use super::*;
use js_sys::{Array, Function};
use monstertruck_inspection_model::browser::VirtualRows;
use web_sys::{FocusOptions, HtmlLinkElement};

#[wasm_bindgen_test]
async fn virtual_rows_retain_identity_at_distant_scroll() -> Result<()> {
    let doc = window()?
        .document()
        .ok_or_else(|| error("missing document"))?;
    let css: HtmlLinkElement = doc.create_element("link")?.unchecked_into();
    css.set_rel("stylesheet");
    css.set_href("/style.css");
    let loaded = Promise::new(&mut |resolve, reject| {
        css.set_onload(Some(&resolve));
        css.set_onerror(Some(&reject));
    });
    doc.head()
        .ok_or_else(|| error("missing head"))?
        .append_child(&css)?;
    JsFuture::from(loaded).await?;
    css.set_onload(None);
    css.set_onerror(None);
    let host: HtmlElement = doc.create_element("div")?.unchecked_into();
    host.set_attribute(
        "style",
        "position:fixed;inset:0 auto auto 0;width:400px;height:220px;overflow:auto",
    )?;
    doc.body()
        .ok_or_else(|| error("missing body"))?
        .append_child(&host)?;
    let clicked = Rc::new(RefCell::new(None));
    let observed = Rc::clone(&clicked);
    let render_doc = doc.clone();
    let render = Closure::<dyn FnMut(u32) -> JsValue>::new(move |value| {
        let row: HtmlElement = match render_doc.create_element("button") {
            Ok(row) => row.unchecked_into(),
            Err(cause) => return cause,
        };
        row.set_class_name("list-row virtual-row");
        row.set_text_content(Some(&format!("Region {value}")));
        let observed = Rc::clone(&observed);
        let click = Closure::<dyn FnMut()>::new(move || *observed.borrow_mut() = Some(value));
        row.set_onclick(Some(click.into_js_value().unchecked_ref()));
        row.into()
    });
    let view = VirtualRows::new(
        host.clone(),
        render.as_ref().unchecked_ref::<Function>().clone(),
        None,
    )?;
    let rows = Array::new();
    for index in 0..100_000u32 {
        rows.push(&JsValue::from(index));
    }
    view.set_rows(rows, true)?;
    assert!(
        host.query_selector_all("button")?.length() < 50,
        "entire dataset mounted"
    );
    monstertruck_inspection_model::browser::set_scroll_top(host.as_ref(), 75_000.0 * 28.0)?;
    sleep(100).await?;
    let target: HtmlElement = host
        .query_selector("button[data-row-index='75000']")?
        .ok_or_else(|| error("distant row not mounted"))?
        .unchecked_into();
    assert_eq!(target.text_content().as_deref(), Some("Region 75000"));
    target.click();
    assert_eq!(*clicked.borrow(), Some(75_000), "distant row lost identity");
    let focus = FocusOptions::new();
    focus.set_prevent_scroll(true);
    target.focus_with_options(&focus)?;
    let key = KeyboardEventInit::new();
    key.set_key("ArrowDown");
    key.set_bubbles(true);
    target.dispatch_event(
        &KeyboardEvent::new_with_keyboard_event_init_dict("keydown", &key)?.into(),
    )?;
    assert_eq!(
        doc.active_element()
            .and_then(|element| element.get_attribute("data-row-index"))
            .as_deref(),
        Some("75001"),
        "virtual row keyboard navigation"
    );
    let filtered = Array::new();
    filtered.push(&JsValue::from(123u32));
    filtered.push(&JsValue::from(456u32));
    view.set_rows(filtered, true)?;
    assert_eq!(
        host.query_selector_all("button")?.length(),
        2,
        "filtered list did not shrink"
    );
    assert_eq!(
        monstertruck_inspection_model::browser::scroll_top(host.as_ref())?,
        0.0,
        "filtered list retained stale scroll"
    );
    host.remove();
    css.remove();
    drop(view);
    drop(render);
    Ok(())
}
