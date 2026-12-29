#[cfg(target_arch = "wasm32")]
mod browser {
    use monstertruck_inspection_model::browser::worker::{WorkerPort, decode, source_bytes};
    use monstertruck_recovery_preview::{PreviewSession, Stage};
    use serde::Deserialize;
    use serde_json::json;
    use std::num::NonZeroU32;
    use wasm_bindgen::JsValue;

    #[derive(Deserialize)]
    struct Request {
        request: u64,
        #[serde(flatten)]
        operation: Operation,
    }

    #[derive(Deserialize)]
    #[serde(tag = "type", rename_all = "lowercase")]
    enum Operation {
        Open,
        Inspect {
            selection: u64,
            key: String,
            section: usize,
            id: String,
        },
        Preview {
            path: Option<Vec<usize>>,
        },
        Run {
            section: usize,
            id: String,
            tolerance: f64,
            chord: f64,
            #[serde(rename = "deviationSamples")]
            deviation_samples: u32,
        },
    }

    fn error(error: impl std::fmt::Display) -> JsValue { JsValue::from_str(&error.to_string()) }

    fn stage(
        port: &WorkerPort,
        request: u64,
        panel: u32,
        kind: &str,
        work: impl FnOnce() -> anyhow::Result<Stage>,
    ) -> Result<bool, JsValue> {
        let working = if kind == "feature" {
            "feature-working"
        } else {
            "working"
        };
        port.post(&json!({"type":working,"request":request,"panel":panel}))?;
        match work() {
            Ok(stage) => {
                let metadata = json!({"type":kind,"request":request,"panel":panel,"info":stage.info,"diagnostics":serde_json::to_string(&stage.info.diagnostics()).map_err(error)?});
                port.stage(&metadata, &stage.vertices, &stage.triangle_groups)?;
                Ok(true)
            }
            Err(cause) => {
                port.post(&json!({"type":format!("{kind}-error"),"request":request,"panel":panel,"error":format!("{cause:#}")}))?;
                Ok(false)
            }
        }
    }

    pub(super) fn start() -> Result<(), JsValue> {
        console_error_panic_hook::set_once();
        let mut document: Option<PreviewSession> = None;
        WorkerPort::install(move |port, value| {
            let Request { request, operation } = decode(&value)?;
            match operation {
                Operation::Open => {
                    document = None;
                    let session = PreviewSession::open(&source_bytes(&value)?).map_err(error)?;
                    port.post(
                        &json!({"type":"document","request":request,"summary":session.summary()}),
                    )?;
                    document = Some(session);
                }
                Operation::Inspect {
                    selection,
                    key,
                    section,
                    id,
                } => {
                    let result = (|| {
                        let doc = document
                            .as_ref()
                            .ok_or_else(|| anyhow::anyhow!("No document"))?;
                        doc.source_text(section, id.parse()?)
                    })();
                    match result {
                        Ok(text) => port.post(&json!({"type":"entity-record","request":request,"selection":selection,"key":key,"text":text}))?,
                        Err(cause) => port.post(&json!({"type":"entity-record","request":request,"selection":selection,"key":key,"error":format!("{cause:#}")}))?,
                    }
                }
                Operation::Preview { path } => {
                    let doc = document.as_mut().ok_or_else(|| error("No document"))?;
                    stage(port, request, 1, "feature", || match path {
                        Some(path) => doc.preview_native_node(&path),
                        None => doc.recover_native(),
                    })?;
                    port.post(&json!({"type":"feature-done","request":request}))?;
                }
                Operation::Run {
                    section,
                    id,
                    tolerance,
                    chord,
                    deviation_samples,
                } => {
                    let doc = document.as_mut().ok_or_else(|| error("No document"))?;
                    if stage(port, request, 0, "stage", || {
                        doc.tessellate(
                            section,
                            id.parse()?,
                            tolerance,
                            NonZeroU32::new(deviation_samples),
                        )
                    })? {
                        stage(port, request, 1, "stage", || doc.recover_native())?;
                        stage(port, request, 2, "stage", || doc.recover_mesh(chord))?;
                    } else {
                        for panel in [1, 2] {
                            port.post(&json!({"type":"stage-error","request":request,"panel":panel,"error":"Source tessellation unavailable"}))?;
                        }
                    }
                    port.post(&json!({"type":"done","request":request}))?;
                }
            }
            Ok(())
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
