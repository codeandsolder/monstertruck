import init, {RecoveryDocument} from "./pkg/recovery/monstertruck_recovery_preview.js";

const ready = init();
let doc = null;
const post = (type, request, extra = {}) => self.postMessage({type, request, ...extra});
function stage(request, panel, fn, mode = "stage") {
  post(mode === "feature" ? "feature-working" : "working", request, {panel});
  let result;
  try {
    result = fn();
    const info = JSON.parse(result.info()), diagnostics = result.diagnostics();
    const vertices = result.take_vertices();
    const groups = result.take_triangle_groups();
    self.postMessage({type:mode, request, panel, info, diagnostics, vertices, groups}, [vertices.buffer, groups.buffer]);
    return true;
  } catch (error) {
    post(mode+"-error", request, {panel, error:String(error)});
    return false;
  } finally { result?.free(); }
}
self.onmessage = async ({data}) => {
  const {type, request} = data;
  try {
    await ready;
    if (type === "open") {
      doc?.free();
      doc = null;
      doc = new RecoveryDocument(new Uint8Array(data.bytes));
      post("document", request, {summary:JSON.parse(doc.summary())});
    } else if (type === "inspect") {
      try {
        if (!doc) throw Error("No document");
        post("entity-record", request, {selection:data.selection,key:data.key,text:doc.source_text(data.section,data.id)});
      } catch(error) {
        post("entity-record", request, {selection:data.selection,key:data.key,error:String(error)});
      }
    } else if (type === "preview") {
      if (!doc) throw Error("No document");
      stage(request, 1, () => data.path == null ? doc.recover_native() : doc.preview_native_node(new Uint32Array(data.path)), "feature");
      post("feature-done", request);
    } else if (type === "run") {
      if (!doc) throw Error("No document");
      if (stage(request, 0, () => doc.tessellate(data.section, data.id, data.tolerance, data.deviationSamples))) {
        stage(request, 1, () => doc.recover_native());
        stage(request, 2, () => doc.recover_mesh(data.chord));
      } else {
        for (const panel of [1,2]) post("stage-error", request, {panel,error:"Source tessellation unavailable"});
      }
      post("done", request);
    }
  } catch (error) { post("error", request, {error:String(error)}); }
};
