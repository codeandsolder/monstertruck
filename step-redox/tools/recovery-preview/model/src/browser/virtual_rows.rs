use std::{
    cell::{Cell, RefCell},
    ops::Range,
    rc::Rc,
};

use js_sys::{Array, Function};
use wasm_bindgen::{JsCast, JsValue, closure::Closure, prelude::wasm_bindgen};
use web_sys::{
    Document, Element, Event, FocusOptions, HtmlElement, KeyboardEvent, ResizeObserver, Window,
};

use super::{element, error, scroll_top, set_scroll_top};

const OVERSCAN: u32 = 12;

struct Rows {
    values: Array,
    visible: Option<Range<u32>>,
}

struct State {
    doc: Document,
    browser: Window,
    root: HtmlElement,
    content: Element,
    window: Element,
    render: Function,
    height: u32,
    rows: RefCell<Rows>,
    frame: Cell<Option<i32>>,
}

fn focus(node: &Element) -> Result<(), JsValue> {
    let node: &HtmlElement = node
        .dyn_ref()
        .ok_or_else(|| error("Row cannot receive focus"))?;
    let options = FocusOptions::new();
    options.set_prevent_scroll(true);
    node.focus_with_options(&options)
}

impl State {
    fn visible(&self, count: u32) -> Result<Range<u32>, JsValue> {
        let scroll = scroll_top(&self.root)?.max(0.0) as u32;
        let height = u32::try_from(self.root.client_height().max(0)).unwrap_or_default();
        Ok((scroll / self.height).saturating_sub(OVERSCAN).min(count)
            ..scroll
                .saturating_add(height)
                .div_ceil(self.height)
                .saturating_add(OVERSCAN)
                .min(count))
    }

    fn update(&self, force: bool) -> Result<(), JsValue> {
        let (values, range) = {
            let mut rows = self.rows.borrow_mut();
            let range = self.visible(rows.values.length())?;
            if !force && rows.visible.as_ref() == Some(&range) {
                return Ok(());
            }
            rows.visible = Some(range.clone());
            (rows.values.clone(), range)
        };
        let focused = self
            .doc
            .active_element()
            .filter(|node| self.root.contains(Some(node)))
            .and_then(|node| node.get_attribute("data-row-index"));
        let fragment = self.doc.create_document_fragment();
        for index in range.clone() {
            let row: Element = self
                .render
                .call1(&JsValue::UNDEFINED, &values.get(index))?
                .dyn_into()?;
            row.set_attribute("data-row-index", &index.to_string())?;
            if let Some(html) = row.dyn_ref::<HtmlElement>() {
                html.style()
                    .set_property("height", &format!("{}px", self.height))?;
            }
            fragment.append_child(&row)?;
        }
        let offset = u64::from(range.start) * u64::from(self.height);
        self.window
            .set_attribute("style", &format!("transform:translateY({offset}px)"))?;
        self.window.set_text_content(None);
        self.window.append_child(&fragment)?;
        if let Some(index) = focused
            && let Some(node) = self
                .window
                .query_selector(&format!("button[data-row-index='{index}']"))?
        {
            focus(&node)?;
        }
        Ok(())
    }

    fn navigate(&self, event: &KeyboardEvent) -> Result<(), JsValue> {
        let direction: i64 = match event.key().as_str() {
            "ArrowDown" => 1,
            "ArrowUp" => -1,
            _ => return Ok(()),
        };
        let Some(target) = event
            .target()
            .and_then(|target| target.dyn_into::<Element>().ok())
        else {
            return Ok(());
        };
        let Some(button) = target.closest("button[data-row-index]")? else {
            return Ok(());
        };
        let Some(index) = button
            .get_attribute("data-row-index")
            .and_then(|index| index.parse::<i64>().ok())
        else {
            return Ok(());
        };
        let count = i64::from(self.rows.borrow().values.length());
        let mut next = index + direction;
        while (0..count).contains(&next) {
            let top = next * i64::from(self.height) - i64::from(self.root.client_height()) / 2;
            set_scroll_top(
                &self.root,
                f64::from(i32::try_from(top.max(0)).unwrap_or(i32::MAX)),
            )?;
            self.update(true)?;
            if let Some(button) = self
                .window
                .query_selector(&format!("button[data-row-index='{next}']"))?
            {
                event.prevent_default();
                focus(&button)?;
                break;
            }
            next += direction;
        }
        Ok(())
    }

    fn schedule(&self, callback: &Function) {
        if self.frame.get().is_none() {
            match self.browser.request_animation_frame(callback) {
                Ok(id) => self.frame.set(Some(id)),
                Err(cause) => web_sys::console::error_1(&cause),
            }
        }
    }
}

/// Fixed-height retained DOM window. Rows retain dataset identity across
/// scroll, filtering and keyboard navigation. The owner releases all event
/// subscriptions and pending frames when dropped.
#[wasm_bindgen]
pub struct VirtualRows {
    state: Rc<State>,
    observer: ResizeObserver,
    scroll: Closure<dyn FnMut(Event)>,
    key: Closure<dyn FnMut(KeyboardEvent)>,
    _resize: Closure<dyn FnMut()>,
    _animation: Rc<Closure<dyn FnMut()>>,
}

#[wasm_bindgen]
impl VirtualRows {
    #[wasm_bindgen(constructor)]
    pub fn new(root: HtmlElement, render: Function, height: Option<u32>) -> Result<Self, JsValue> {
        let height = height.unwrap_or(28);
        if height == 0 {
            return Err(error("Row height must be positive"));
        }
        let doc = root
            .owner_document()
            .ok_or_else(|| error("Missing document"))?;
        let browser = doc
            .default_view()
            .ok_or_else(|| error("Missing browser window"))?;
        let content = element(&doc, "div", "virtual-content", None)?;
        let window = element(&doc, "div", "virtual-window", None)?;
        content.append_child(&window)?;
        root.set_text_content(None);
        root.append_child(&content)?;
        let state = Rc::new(State {
            doc,
            browser,
            root,
            content,
            window,
            render,
            height,
            rows: RefCell::new(Rows {
                values: Array::new(),
                visible: None,
            }),
            frame: Cell::new(None),
        });
        let weak = Rc::downgrade(&state);
        let animation = Rc::new(Closure::<dyn FnMut()>::new(move || {
            if let Some(state) = weak.upgrade() {
                state.frame.set(None);
                if let Err(cause) = state.update(false) {
                    web_sys::console::error_1(&cause);
                }
            }
        }));
        let weak = Rc::downgrade(&state);
        let callback = Rc::clone(&animation);
        let resize = Closure::<dyn FnMut()>::new(move || {
            if let Some(state) = weak.upgrade() {
                state.schedule(callback.as_ref().as_ref().unchecked_ref());
            }
        });
        let observer = ResizeObserver::new(resize.as_ref().unchecked_ref())?;
        let weak = Rc::downgrade(&state);
        let callback = Rc::clone(&animation);
        let scroll = Closure::<dyn FnMut(Event)>::new(move |_| {
            if let Some(state) = weak.upgrade() {
                state.schedule(callback.as_ref().as_ref().unchecked_ref());
            }
        });
        let weak = Rc::downgrade(&state);
        let key = Closure::<dyn FnMut(KeyboardEvent)>::new(move |event| {
            if let Some(state) = weak.upgrade()
                && let Err(cause) = state.navigate(&event)
            {
                web_sys::console::error_1(&cause);
            }
        });
        state
            .root
            .add_event_listener_with_callback("scroll", scroll.as_ref().unchecked_ref())?;
        if let Err(cause) = state
            .root
            .add_event_listener_with_callback("keydown", key.as_ref().unchecked_ref())
        {
            let _ = state
                .root
                .remove_event_listener_with_callback("scroll", scroll.as_ref().unchecked_ref());
            return Err(cause);
        }
        observer.observe(&state.root);
        Ok(Self {
            state,
            observer,
            scroll,
            key,
            _resize: resize,
            _animation: animation,
        })
    }

    #[wasm_bindgen(js_name = setRows)]
    pub fn set_rows(&self, values: Array, reset_scroll: bool) -> Result<(), JsValue> {
        let extent = u64::from(values.length()) * u64::from(self.state.height);
        self.state
            .content
            .set_attribute("style", &format!("height:{extent}px"))?;
        *self.state.rows.borrow_mut() = Rows {
            values,
            visible: None,
        };
        if reset_scroll {
            set_scroll_top(&self.state.root, 0.0)?;
        }
        self.state.update(true)
    }
}

impl Drop for VirtualRows {
    fn drop(&mut self) {
        self.observer.disconnect();
        if let Some(frame) = self.state.frame.take() {
            let _ = self.state.browser.cancel_animation_frame(frame);
        }
        let _ = self
            .state
            .root
            .remove_event_listener_with_callback("scroll", self.scroll.as_ref().unchecked_ref());
        let _ = self
            .state
            .root
            .remove_event_listener_with_callback("keydown", self.key.as_ref().unchecked_ref());
    }
}
