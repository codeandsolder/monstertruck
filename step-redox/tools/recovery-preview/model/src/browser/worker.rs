//! Shared browser worker transport. Metadata is structured-cloned; bulk
//! geometry and source data transfer ownership of their typed-array buffers.
use super::error;
use js_sys::{Array, ArrayBuffer, Float32Array, Function, Reflect, Uint8Array, Uint32Array};
use serde::Serialize;
use serde::de::DeserializeOwned;
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};
use wasm_bindgen::{JsCast, JsValue, closure::Closure, prelude::wasm_bindgen};
use web_sys::{
    DedicatedWorkerGlobalScope, ErrorEvent, MessageEvent, Worker, WorkerOptions, WorkerType,
};

pub fn encode(value: &impl Serialize) -> Result<JsValue, JsValue> {
    js_sys::JSON::parse(&serde_json::to_string(value).map_err(error)?)
}

pub fn decode<T: DeserializeOwned>(value: &JsValue) -> Result<T, JsValue> {
    let json = js_sys::JSON::stringify(value)?
        .as_string()
        .ok_or_else(|| error("Expected worker metadata"))?;
    serde_json::from_str(&json).map_err(error)
}

pub fn field(value: &JsValue, key: &str) -> Result<JsValue, JsValue> {
    Reflect::get(value, &JsValue::from_str(key))
}

fn set(value: &JsValue, key: &str, data: &JsValue) -> Result<(), JsValue> {
    if Reflect::set(value, &JsValue::from_str(key), data)? {
        Ok(())
    } else {
        Err(error("Cannot set worker message field"))
    }
}

pub fn source_bytes(message: &JsValue) -> Result<Vec<u8>, JsValue> {
    let buffer: ArrayBuffer = field(message, "bytes")?.dyn_into()?;
    Ok(Uint8Array::new(buffer.as_ref()).to_vec())
}

/// The worker owns its kernel/session and sends progressive results. The
/// browser may terminate the entire worker to cancel synchronous geometry.
pub struct WorkerPort(DedicatedWorkerGlobalScope);

impl WorkerPort {
    pub fn install(
        mut handler: impl FnMut(&Self, JsValue) -> Result<(), JsValue> + 'static,
    ) -> Result<(), JsValue> {
        let scope: DedicatedWorkerGlobalScope = js_sys::global().dyn_into()?;
        let port = Self(scope.clone());
        let callback = Closure::wrap(Box::new(move |event: MessageEvent| {
            let value = event.data();
            let request = field(&value, "request").unwrap_or(JsValue::UNDEFINED);
            if let Err(cause) = handler(&port, value) {
                let message = js_sys::Object::new();
                let result = set(&message, "type", &JsValue::from_str("error"))
                    .and_then(|()| set(&message, "request", &request))
                    .and_then(|()| set(&message, "error", &JsValue::from_str(&error_text(&cause))))
                    .and_then(|()| port.0.post_message(&message));
                if let Err(cause) = result {
                    web_sys::console::error_1(&cause);
                }
            }
        }) as Box<dyn FnMut(MessageEvent)>);
        scope.set_onmessage(Some(callback.as_ref().unchecked_ref()));
        callback.forget();
        scope.post_message(&encode(&serde_json::json!({"type": "ready"}))?)
    }

    pub fn post(&self, metadata: &impl Serialize) -> Result<(), JsValue> {
        self.0.post_message(&encode(metadata)?)
    }

    pub fn stage(
        &self,
        metadata: &impl Serialize,
        vertices: &[f32],
        groups: &[u32],
    ) -> Result<(), JsValue> {
        let message = encode(metadata)?;
        let vertices = Float32Array::from(vertices);
        let groups = Uint32Array::from(groups);
        set(&message, "vertices", &vertices)?;
        set(&message, "groups", &groups)?;
        let buffers = Array::new();
        buffers.push(&vertices.buffer());
        buffers.push(&groups.buffer());
        self.0.post_message_with_transfer(&message, &buffers)
    }
}

fn error_text(value: &JsValue) -> String {
    value
        .as_string()
        .or_else(|| field(value, "message").ok()?.as_string())
        .unwrap_or_else(|| format!("{value:?}"))
}

struct Pending {
    message: JsValue,
    transfer: Option<Array>,
}

impl Pending {
    fn send(self, worker: &Worker) -> Result<(), JsValue> {
        match self.transfer {
            Some(buffers) => worker.post_message_with_transfer(&self.message, &buffers),
            None => worker.post_message(&self.message),
        }
    }
}

struct ClientState {
    worker: Worker,
    on_message: Function,
    on_error: Function,
    ready: Cell<bool>,
    retired: Cell<bool>,
    pending: RefCell<Vec<Pending>>,
}

impl ClientState {
    fn fail(&self, cause: &JsValue) {
        if let Err(error) = self
            .on_error
            .call1(&JsValue::UNDEFINED, &JsValue::from_str(&error_text(cause)))
        {
            web_sys::console::error_1(&error);
        }
    }

    fn receive(&self, message: JsValue) -> Result<(), JsValue> {
        if self.retired.get() {
            return Ok(());
        }
        if field(&message, "type")?.as_string().as_deref() == Some("ready") {
            self.ready.set(true);
            let pending = self.pending.take();
            for message in pending {
                message.send(&self.worker)?;
            }
        } else {
            self.on_message.call1(&JsValue::UNDEFINED, &message)?;
        }
        Ok(())
    }

    fn retire(&self) {
        self.retired.set(true);
        self.worker.set_onmessage(None);
        self.worker.set_onerror(None);
        self.worker.terminate();
        self.pending.borrow_mut().clear();
    }
}

/// A cancellable worker instance that queues requests until the WASM
/// worker has installed its own message handler.
#[wasm_bindgen]
pub struct WorkerClient {
    state: Rc<ClientState>,
    _message: Closure<dyn FnMut(MessageEvent)>,
    _error: Closure<dyn FnMut(ErrorEvent)>,
}

#[wasm_bindgen]
impl WorkerClient {
    #[wasm_bindgen(constructor)]
    pub fn new(url: &str, on_message: Function, on_error: Function) -> Result<Self, JsValue> {
        let options = WorkerOptions::new();
        options.set_type(WorkerType::Module);
        let worker = Worker::new_with_options(url, &options)?;
        let state = Rc::new(ClientState {
            worker,
            on_message,
            on_error,
            ready: Cell::new(false),
            retired: Cell::new(false),
            pending: RefCell::new(Vec::new()),
        });
        let weak = Rc::downgrade(&state);
        let message = Closure::wrap(Box::new(move |event: MessageEvent| {
            if let Some(state) = weak.upgrade()
                && let Err(cause) = state.receive(event.data())
            {
                state.fail(&cause);
            }
        }) as Box<dyn FnMut(MessageEvent)>);
        let weak = Rc::downgrade(&state);
        let failure = Closure::wrap(Box::new(move |event: ErrorEvent| {
            if let Some(state) = weak.upgrade() {
                let cause = JsValue::from_str(&event.message());
                state.retire();
                state.fail(&cause);
            }
        }) as Box<dyn FnMut(ErrorEvent)>);
        state
            .worker
            .set_onmessage(Some(message.as_ref().unchecked_ref()));
        state
            .worker
            .set_onerror(Some(failure.as_ref().unchecked_ref()));
        Ok(Self {
            state,
            _message: message,
            _error: failure,
        })
    }

    #[wasm_bindgen(js_name = postMessage)]
    pub fn post_message(&self, message: JsValue, transfer: Option<Array>) -> Result<(), JsValue> {
        if self.state.retired.get() {
            return Err(error("Worker has been retired"));
        }
        let pending = Pending { message, transfer };
        if self.state.ready.get() {
            pending.send(&self.state.worker)
        } else {
            self.state.pending.borrow_mut().push(pending);
            Ok(())
        }
    }

    pub fn terminate(&self) { self.state.retire(); }
}

impl Drop for WorkerClient {
    fn drop(&mut self) { self.state.retire(); }
}
