import init, {RecoveryDocument} from "./pkg/recovery/monstertruck_recovery_preview.js";

const ready = init();
let doc = null;
const post = (type, request, extra = {}) => self.postMessage({type, request, ...extra});
function stage(request, panel, fn) {
  post("working", request, {panel});
  let result;
  try {
    result = fn();
    const info = JSON.parse(result.info());
    const vertices = result.take_vertices();
    const groups = result.take_triangle_groups();
    self.postMessage({type:"stage", request, panel, info, vertices, groups}, [vertices.buffer, groups.buffer]);
    return true;
  } catch (error) {
    post("stage-error", request, {panel, error:String(error)});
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
    } else if (type === "run") {
      if (!doc) throw Error("No document");
      if (stage(request, 0, () => doc.tessellate(data.section, data.id, data.tolerance))) {
        stage(request, 2, () => doc.recover_mesh(data.chord));
        stage(request, 1, () => doc.recover_native());
      } else {
        for (const panel of [1,2]) post("stage-error", request, {panel,error:"Source tessellation unavailable"});
      }
      post("done", request);
    }
  } catch (error) { post("error", request, {error:String(error)}); }
};
