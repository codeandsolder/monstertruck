//! Single-use, same-origin local file handoff between the two inspector pages.
use super::{
    error,
    wire::{field, set},
};
use js_sys::{Date, Object, Promise};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use wasm_bindgen_futures::JsFuture;
use web_sys::{
    File, IdbCursorWithValue, IdbDatabase, IdbObjectStoreParameters, IdbRequest, IdbTransaction,
    IdbTransactionMode, Window,
};

const DATABASE: &str = "monstertruck-file-handoff";
const STORE: &str = "files";
const LIFETIME_MS: f64 = 60_000.0;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Mode {
    Step,
    Lod,
}

impl Mode {
    pub(super) fn from_name(name: &str) -> Option<Self> {
        match name.rsplit_once('.')?.1.to_ascii_lowercase().as_str() {
            "step" | "stp" | "p21" => Some(Self::Step),
            "json" | "lod" => Some(Self::Lod),
            _ => None,
        }
    }

    pub(super) fn parse(value: &str) -> Result<Self, JsValue> {
        match value {
            "step" => Ok(Self::Step),
            "lod" => Ok(Self::Lod),
            _ => Err(error("Unknown inspection mode")),
        }
    }

    pub(super) const fn name(self) -> &'static str {
        match self {
            Self::Step => "step",
            Self::Lod => "lod",
        }
    }

    pub(super) const fn page(self) -> &'static str {
        match self {
            Self::Step => "./index.html",
            Self::Lod => "./lod.html",
        }
    }
}

struct Database(IdbDatabase);
impl Drop for Database {
    fn drop(&mut self) { self.0.close(); }
}

async fn open(window: &Window) -> Result<Database, JsValue> {
    let factory = window
        .indexed_db()?
        .ok_or_else(|| error("IndexedDB unavailable"))?;
    let request = factory.open_with_u32(DATABASE, 1)?;
    let upgrade_request = request.clone();
    let upgrade = Closure::wrap(Box::new(move || {
        let result = (|| {
            let db: IdbDatabase = upgrade_request.result()?.dyn_into()?;
            let options = IdbObjectStoreParameters::new();
            options.set_key_path(&JsValue::from_str("id"));
            db.create_object_store_with_optional_parameters(STORE, &options)?;
            Ok::<_, JsValue>(())
        })();
        if result.is_err()
            && let Some(tx) = upgrade_request.transaction()
        {
            let _ = tx.abort();
        }
    }) as Box<dyn FnMut()>);
    request.set_onupgradeneeded(Some(upgrade.as_ref().unchecked_ref()));
    let promise = Promise::new(&mut |resolve, reject| {
        request.set_onsuccess(Some(&resolve));
        request.set_onerror(Some(&reject));
        request.set_onblocked(Some(&reject));
    });
    let outcome = JsFuture::from(promise).await;
    request.set_onsuccess(None);
    request.set_onerror(None);
    request.set_onblocked(None);
    request.set_onupgradeneeded(None);
    outcome.map_err(|_| error("Local file handoff database could not be opened"))?;
    Ok(Database(request.result()?.dyn_into()?))
}

fn completed(tx: &IdbTransaction) -> Promise {
    Promise::new(&mut |resolve, reject| {
        tx.set_oncomplete(Some(&resolve));
        tx.set_onabort(Some(&reject));
    })
}

fn expired(record: &JsValue, now: f64) -> bool {
    field(record, "expires")
        .ok()
        .and_then(|value| value.as_f64())
        .is_none_or(|expires| !expires.is_finite() || expires < now)
}

pub(super) async fn save(window: &Window, file: &File, mode: Mode) -> Result<String, JsValue> {
    let mut random = [0u8; 16];
    window
        .crypto()?
        .get_random_values_with_u8_array(&mut random)?;
    let id = random
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    let db = open(window).await?;
    let tx =
        db.0.transaction_with_str_and_mode(STORE, IdbTransactionMode::Readwrite)?;
    let store = tx.object_store(STORE)?;
    let complete = completed(&tx);
    let now = Date::now();
    let record = Object::new();
    set(&record, "id", &JsValue::from_str(&id))?;
    set(&record, "file", file.as_ref())?;
    set(&record, "mode", &JsValue::from_str(mode.name()))?;
    set(&record, "expires", &JsValue::from_f64(now + LIFETIME_MS))?;
    let cursor = store.open_cursor()?;
    let request = cursor.clone();
    let transaction = tx.clone();
    let callback = Closure::wrap(Box::new(move || {
        let result = (|| {
            let value = request.result()?;
            if value.is_null() || value.is_undefined() {
                store.put(&record)?;
            } else {
                let entry: IdbCursorWithValue = value.dyn_into()?;
                if expired(&entry.value()?, now) {
                    entry.delete()?;
                }
                entry.continue_()?;
            }
            Ok::<_, JsValue>(())
        })();
        if result.is_err() {
            let _ = transaction.abort();
        }
    }) as Box<dyn FnMut()>);
    cursor.set_onsuccess(Some(callback.as_ref().unchecked_ref()));
    let outcome = JsFuture::from(complete).await;
    cursor.set_onsuccess(None);
    outcome.map_err(|_| error("Local file handoff write failed"))?;
    Ok(id)
}

pub(super) async fn take(window: &Window, id: &str, mode: Mode) -> Result<Option<File>, JsValue> {
    let db = open(window).await?;
    let tx =
        db.0.transaction_with_str_and_mode(STORE, IdbTransactionMode::Readwrite)?;
    let complete = completed(&tx);
    let store = tx.object_store(STORE)?;
    let key = JsValue::from_str(id);
    let request: IdbRequest = store.get(&key)?;
    // Both operations are in the same read/write transaction. A second page
    // racing this consumer cannot retrieve the same file.
    store.delete(&key)?;
    JsFuture::from(complete)
        .await
        .map_err(|_| error("Local file handoff read failed"))?;
    let record = request.result()?;
    if record.is_null()
        || record.is_undefined()
        || expired(&record, Date::now())
        || field(&record, "mode")?.as_string().as_deref() != Some(mode.name())
    {
        return Ok(None);
    }
    Ok(Some(field(&record, "file")?.dyn_into()?))
}
