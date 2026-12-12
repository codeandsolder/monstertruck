use super::*;
use js_sys::{Array, Uint8Array};
use web_sys::{
    DataTransfer, DragEvent, DragEventInit, File, IdbDatabase, IdbRequest, IdbRequestReadyState,
};

fn file(name: &str, bytes: &[u8]) -> Result<File> {
    let chunks = Array::new();
    chunks.push(&Uint8Array::from(bytes));
    File::new_with_u8_array_sequence(&chunks, name)
}

fn drop_files(app: &Frame, files: &[File]) -> Result<()> {
    let transfer = DataTransfer::new()?;
    for file in files {
        transfer.items().add_with_file(file)?;
    }
    let canvas = app.element("canvas")?;
    let init = DragEventInit::new();
    init.set_bubbles(true);
    init.set_cancelable(true);
    init.set_data_transfer(Some(&transfer));
    for kind in ["dragenter", "dragover"] {
        assert!(
            !canvas.dispatch_event(&DragEvent::new_with_event_init_dict(kind, &init)?.into())?,
            "{kind} not accepted"
        );
    }
    assert!(!app.hidden("fileDropOverlay")?, "missing drop overlay");
    assert!(
        !canvas.dispatch_event(&DragEvent::new_with_event_init_dict("drop", &init)?.into())?,
        "drop would navigate browser"
    );
    Ok(())
}

async fn transferred(app: &Frame, path: &str, filename: &str) -> Result<()> {
    app.wait(filename, || {
        let Some(win) = app.0.content_window() else {
            return Ok(false);
        };
        Ok(win.location().pathname()?.ends_with(path)
            && app.text("filename").is_ok_and(|text| text == filename)
            && app
                .text("activity")
                .is_ok_and(|text| text.starts_with("Comparison finished")))
    })
    .await?;
    let win = app
        .0
        .content_window()
        .ok_or_else(|| error("missing handoff window"))?;
    assert!(
        win.location().hash()?.is_empty(),
        "handoff token was not consumed"
    );
    Ok(())
}

async fn request_result(request: &IdbRequest) -> Result<JsValue> {
    let deadline = Date::now() + 10_000.;
    while request.ready_state() != IdbRequestReadyState::Done {
        if Date::now() > deadline {
            return Err(error("IndexedDB request timed out"));
        }
        sleep(20).await?;
    }
    request.result()
}

#[wasm_bindgen_test]
async fn file_drop_and_cross_tab_handoff() -> Result<()> {
    let app = Frame::open("/lod.html", "Supersample", 125).await?;
    app.wait("LOD demo ready", || Ok(!app.disabled("welcomeSample")?))
        .await?;
    app.click("welcomeSample")?;
    app.comparison_finished("procedural asset").await?;
    let asset = monstertruck_lod_preview::demo_asset().map_err(|cause| error(cause.to_string()))?;
    drop_files(&app, &[file("notes.txt", b"not a model")?])?;
    assert!(
        !app.hidden("fileDropError")? && app.hidden("fileDropOverlay")?,
        "unsupported file feedback"
    );
    assert!(
        app.text("filename")?.contains("Procedural tank"),
        "unsupported drop replaced model"
    );
    drop_files(
        &app,
        &[
            file("one.lod.json", asset.as_bytes())?,
            file("two.lod.json", asset.as_bytes())?,
        ],
    )?;
    assert!(
        app.text("fileDropError")?.contains("one model"),
        "multiple files were discarded"
    );
    drop_files(&app, &[file("Dropped vessel.LOD.JSON", asset.as_bytes())?])?;
    transferred(&app, "/lod.html", "Dropped vessel.LOD.JSON").await?;
    assert!(
        app.hidden("fileDropOverlay")? && app.hidden("fileDropError")?,
        "feedback did not reset"
    );
    let step = include_bytes!("../../../../validation/fixtures/native_body_corpus_box.step");
    drop_files(&app, &[file("Dropped box.STP", step)?])?;
    transferred(&app, "/index.html", "Dropped box.STP").await?;
    drop_files(&app, &[file("Returned vessel.lod.json", asset.as_bytes())?])?;
    transferred(&app, "/lod.html", "Returned vessel.lod.json").await?;
    let win = app
        .0
        .content_window()
        .ok_or_else(|| error("missing application window"))?;
    let factory = win
        .indexed_db()?
        .ok_or_else(|| error("IndexedDB unavailable"))?;
    let request = factory.open_with_u32("monstertruck-file-handoff", 1)?;
    let db: IdbDatabase = request_result(request.as_ref()).await?.unchecked_into();
    let transaction = db.transaction_with_str("files")?;
    let count = transaction.object_store("files")?.count()?;
    let remaining = request_result(&count).await?;
    db.close();
    assert_eq!(
        remaining.as_f64(),
        Some(0.),
        "consumed handoff retained local file data"
    );
    Ok(())
}
