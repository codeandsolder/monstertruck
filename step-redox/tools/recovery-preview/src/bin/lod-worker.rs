#[cfg(target_arch = "wasm32")]
mod browser {
    use monstertruck_inspection_model::browser::worker::{WorkerPort, decode, source_bytes};
    use monstertruck_lod_preview::{BakeConfig, Cut, LodSession};
    use serde::Deserialize;
    use serde_json::{Value, json};
    use std::num::NonZeroU32;
    use wasm_bindgen::JsValue;

    #[derive(Deserialize)]
    struct Request {
        request: u64,
        extent: f64,
        budget: f64,
        samples: u32,
        ordinal: Option<usize>,
        panels: Vec<u32>,
        #[serde(flatten)]
        operation: Operation,
    }

    #[derive(Deserialize)]
    #[serde(tag = "type", rename_all = "lowercase")]
    enum Operation {
        Open {
            config: Option<BakeConfig>,
            planar: Option<bool>,
        },
        Bake {
            config: BakeConfig,
        },
        Cut,
    }

    fn error(error: impl std::fmt::Display) -> JsValue { JsValue::from_str(&error.to_string()) }

    pub(super) fn start() -> Result<(), JsValue> {
        console_error_panic_hook::set_once();
        let mut document: Option<LodSession> = None;
        WorkerPort::install(move |port, value| {
            let Request {
                request,
                extent,
                budget,
                samples,
                ordinal,
                panels,
                operation,
            } = decode(&value)?;
            let config = match operation {
                Operation::Open { config, planar } => {
                    document = None;
                    let session = LodSession::open(&source_bytes(&value)?).map_err(error)?;
                    let defaults = session.default_config();
                    port.post(&json!({"type":"defaults","request":request,"defaults":defaults}))?;
                    let mut config = config.unwrap_or(defaults);
                    if let Some(planar) = planar {
                        config.default.planar = planar;
                    }
                    document = Some(session);
                    Some(config)
                }
                Operation::Bake { config } => Some(config),
                Operation::Cut => None,
            };
            let doc = document.as_mut().ok_or_else(|| error("No LOD asset"))?;
            if let Some(config) = config {
                port.post(&json!({"type":"baking","request":request}))?;
                doc.bake(config)
                    .map_err(|cause| error(format!("{cause:#}")))?;
                let summary: Value =
                    serde_json::from_str(&doc.summary().map_err(error)?).map_err(error)?;
                port.post(&json!({"type":"summary","request":request,"summary":summary}))?;
            }
            for panel in panels {
                port.post(&json!({"type":"working","request":request,"panel":panel}))?;
                let stage = doc
                    .stage(
                        panel,
                        Cut {
                            extent_px: extent,
                            budget_px: budget,
                            ordinal,
                        },
                        NonZeroU32::new(samples),
                    )
                    .map_err(error)?;
                port.stage(
                    &json!({"type":"stage","request":request,"panel":panel,"info":stage.info}),
                    &stage.vertices,
                    &stage.groups,
                )?;
            }
            port.post(&json!({"type":"done","request":request}))
        })
    }
}

#[cfg(target_arch = "wasm32")]
fn main() {
    if let Err(cause) = browser::start() {
        wasm_bindgen::throw_val(cause);
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn main() {
    eprintln!("This entrypoint requires a browser WebAssembly target.");
}
