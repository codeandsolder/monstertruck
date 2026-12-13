use std::{cell::RefCell, rc::Rc};

use js_sys::{Array, Float32Array, Uint8Array, Uint32Array};
use monstertruck_modeling::{InnerSpace, Matrix3, Rad, Vector3};
use monstertruck_wasm::{PolygonMesh, Solid, builder, step_in::Table};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use wasm_bindgen_futures::{JsFuture, spawn_local};
use web_sys::{
    Blob, BlobPropertyBag, Document, Element, Event, EventTarget, HtmlAnchorElement,
    HtmlCanvasElement, HtmlInputElement, PointerEvent, Url, WebGl2RenderingContext as Gl,
    WebGlBuffer, WebGlProgram, WebGlShader, WebGlUniformLocation,
};

fn error(message: &str) -> JsValue { JsValue::from_str(message) }

fn element(document: &Document, id: &str) -> Result<Element, JsValue> {
    document.get_element_by_id(id).ok_or_else(|| error(id))
}

fn shader(gl: &Gl, document: &Document, id: &str, kind: u32) -> Result<WebGlShader, JsValue> {
    let source = element(document, id)?
        .text_content()
        .ok_or_else(|| error(id))?;
    let shader = gl
        .create_shader(kind)
        .ok_or_else(|| error("Cannot allocate shader"))?;
    gl.shader_source(&shader, &source);
    gl.compile_shader(&shader);
    if gl
        .get_shader_parameter(&shader, Gl::COMPILE_STATUS)
        .as_bool()
        != Some(true)
    {
        return Err(error(&gl.get_shader_info_log(&shader).unwrap_or_default()));
    }
    Ok(shader)
}

fn program(gl: &Gl, document: &Document) -> Result<WebGlProgram, JsValue> {
    let vertex = shader(gl, document, "vertexshader", Gl::VERTEX_SHADER)?;
    let fragment = shader(gl, document, "fragmentshader", Gl::FRAGMENT_SHADER)?;
    let program = gl
        .create_program()
        .ok_or_else(|| error("Cannot allocate shader program"))?;
    gl.attach_shader(&program, &vertex);
    gl.attach_shader(&program, &fragment);
    gl.link_program(&program);
    if gl
        .get_program_parameter(&program, Gl::LINK_STATUS)
        .as_bool()
        != Some(true)
    {
        return Err(error(
            &gl.get_program_info_log(&program).unwrap_or_default(),
        ));
    }
    gl.use_program(Some(&program));
    gl.delete_shader(Some(&vertex));
    gl.delete_shader(Some(&fragment));
    Ok(program)
}

struct Camera {
    gaze: Vector3,
    direction: Vector3,
    up: Vector3,
    distance: f64,
}

impl Camera {
    fn fitted(mesh: &PolygonMesh) -> Result<Self, JsValue> {
        let bounds = mesh.bounding_box();
        let [x0, y0, z0, x1, y1, z1] = bounds.as_slice() else {
            return Err(error("Invalid mesh bounds"));
        };
        let lo = Vector3::new(*x0, *y0, *z0);
        let hi = Vector3::new(*x1, *y1, *z1);
        let extent = hi - lo;
        let span = extent.x.max(extent.y).max(extent.z);
        if !span.is_finite() || span <= 0.0 {
            return Err(error("Mesh has no finite extent"));
        }
        Ok(Self {
            gaze: (lo + hi) * 0.5,
            direction: -Vector3::unit_z(),
            up: Vector3::unit_y(),
            distance: 2.0 * span,
        })
    }

    fn orbit(&mut self, dx: f64, dy: f64) {
        let right = self.direction.cross(self.up);
        let axis = self.up * (dx * 0.01) - right * (dy * 0.01);
        let angle = axis.magnitude();
        if angle > 0.0 && angle.is_finite() {
            let rotation = Matrix3::from_axis_angle(axis / angle, Rad(-angle));
            self.direction = rotation * self.direction;
            self.up = rotation * self.up;
        }
    }

    fn position(&self) -> Vector3 { self.gaze - self.direction * self.distance }
}

struct Viewer {
    gl: Gl,
    vertices: WebGlBuffer,
    indices: WebGlBuffer,
    attributes: [u32; 3],
    uniforms: [Option<WebGlUniformLocation>; 4],
    mesh: PolygonMesh,
    camera: Camera,
    count: i32,
    pointer: Option<(i32, f64, f64)>,
    generation: u64,
}

impl Viewer {
    fn new(canvas: &HtmlCanvasElement, document: &Document) -> Result<Self, JsValue> {
        let gl: Gl = canvas
            .get_context("webgl2")?
            .ok_or_else(|| error("WebGL2 unavailable"))?
            .dyn_into()?;
        let program = program(&gl, document)?;
        let attributes =
            ["position", "uv", "normal"].map(|name| gl.get_attrib_location(&program, name));
        let attributes = attributes.map(|index| u32::try_from(index).unwrap_or(u32::MAX));
        if attributes[0] == u32::MAX || attributes[2] == u32::MAX {
            return Err(error("Required shader attributes unavailable"));
        }
        let uniforms = [
            "camera_position",
            "camera_direction",
            "camera_updirection",
            "resolution",
        ]
        .map(|name| gl.get_uniform_location(&program, name));
        let vertices = gl
            .create_buffer()
            .ok_or_else(|| error("Cannot allocate vertex buffer"))?;
        let indices = gl
            .create_buffer()
            .ok_or_else(|| error("Cannot allocate index buffer"))?;
        gl.enable(Gl::CULL_FACE);
        gl.enable(Gl::DEPTH_TEST);
        gl.clear_color(0.0, 0.0, 0.0, 1.0);
        let mut shape = builder::vertex(-0.5, -0.5, -0.5).upcast();
        for vector in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            shape = builder::extrude(&shape, &vector)?;
        }
        let mesh = shape
            .into_solid()
            .ok_or_else(|| error("Expected cube"))?
            .to_polygon(0.01);
        let camera = Camera::fitted(&mesh)?;
        let mut viewer = Self {
            gl,
            vertices,
            indices,
            attributes,
            uniforms,
            mesh,
            camera,
            count: 0,
            pointer: None,
            generation: 0,
        };
        viewer.upload()?;
        Ok(viewer)
    }

    fn upload(&mut self) -> Result<(), JsValue> {
        let mut buffer = self
            .mesh
            .to_buffer()
            .ok_or_else(|| error("Cannot pack mesh"))?;
        let vertices = Float32Array::from(buffer.take_vertex_buffer().as_slice());
        let indices = Uint32Array::from(buffer.take_index_buffer().as_slice());
        self.count =
            i32::try_from(indices.length()).map_err(|_| error("Mesh exceeds WebGL draw limit"))?;
        self.gl.bind_buffer(Gl::ARRAY_BUFFER, Some(&self.vertices));
        self.gl
            .buffer_data_with_array_buffer_view(Gl::ARRAY_BUFFER, &vertices, Gl::STATIC_DRAW);
        for (index, size, offset) in [(0, 3, 0), (1, 2, 12), (2, 3, 20)] {
            let attribute = self.attributes[index];
            if attribute != u32::MAX {
                self.gl.enable_vertex_attrib_array(attribute);
                self.gl.vertex_attrib_pointer_with_i32(
                    attribute,
                    size,
                    Gl::FLOAT,
                    false,
                    32,
                    offset,
                );
            }
        }
        self.gl
            .bind_buffer(Gl::ELEMENT_ARRAY_BUFFER, Some(&self.indices));
        self.gl.buffer_data_with_array_buffer_view(
            Gl::ELEMENT_ARRAY_BUFFER,
            &indices,
            Gl::STATIC_DRAW,
        );
        self.draw();
        Ok(())
    }

    fn draw(&self) {
        let gl = &self.gl;
        gl.viewport(0, 0, gl.drawing_buffer_width(), gl.drawing_buffer_height());
        gl.clear(Gl::COLOR_BUFFER_BIT | Gl::DEPTH_BUFFER_BIT);
        for (uniform, vector) in self.uniforms.iter().zip([
            self.camera.position(),
            self.camera.direction,
            self.camera.up,
        ]) {
            // The shader's uniform representation is explicitly f32.
            #[expect(
                clippy::cast_possible_truncation,
                reason = "WebGL float uniforms use f32"
            )]
            let values = [vector.x as f32, vector.y as f32, vector.z as f32];
            gl.uniform3fv_with_f32_array(uniform.as_ref(), &values);
        }
        #[expect(
            clippy::cast_precision_loss,
            reason = "WebGL resolution uniform uses f32"
        )]
        gl.uniform2f(
            self.uniforms[3].as_ref(),
            gl.drawing_buffer_width() as f32,
            gl.drawing_buffer_height() as f32,
        );
        gl.draw_elements_with_i32(Gl::TRIANGLES, self.count, Gl::UNSIGNED_INT, 0);
    }

    fn replace(&mut self, mesh: PolygonMesh) -> Result<(), JsValue> {
        let camera = Camera::fitted(&mesh)?;
        self.mesh = mesh;
        self.camera = camera;
        self.upload()
    }
}

fn read_mesh(name: &str, bytes: &[u8]) -> Result<PolygonMesh, JsValue> {
    let extension = name
        .rsplit('.')
        .next()
        .unwrap_or_default()
        .to_ascii_lowercase();
    match extension.as_str() {
        "json" => Solid::from_json(bytes)
            .map(|solid| solid.to_polygon(0.01))
            .ok_or_else(|| error("Invalid solid JSON")),
        "step" | "stp" => {
            let text = std::str::from_utf8(bytes).map_err(|_| error("Invalid STEP text"))?;
            let table = Table::from_step(text).ok_or_else(|| error("Cannot parse STEP"))?;
            let mut shells = table.shell_indices().into_iter();
            let first = shells.next().ok_or_else(|| error("STEP has no shells"))?;
            let polygon = |id| {
                table
                    .shape(id)
                    .map(|shape| shape.to_polygon(0.01))
                    .ok_or_else(|| error("Cannot mesh STEP shell"))
            };
            let mut mesh = polygon(first)?;
            for id in shells {
                mesh.merge(polygon(id)?);
            }
            Ok(mesh)
        }
        _ => Err(error("Expected JSON or STEP")),
    }
}

fn listen<T: JsCast + 'static>(
    target: &EventTarget,
    name: &str,
    mut handler: impl FnMut(T) + 'static,
) -> Result<(), JsValue> {
    let closure = Closure::wrap(Box::new(move |event: Event| {
        if let Ok(value) = event.dyn_into::<T>() {
            handler(value);
        }
    }) as Box<dyn FnMut(Event)>);
    target.add_event_listener_with_callback(name, closure.as_ref().unchecked_ref())?;
    // The page owns its DOM targets for the lifetime of the example.
    closure.forget();
    Ok(())
}

pub(super) fn start() -> Result<(), JsValue> {
    let document = web_sys::window()
        .and_then(|window| window.document())
        .ok_or_else(|| error("Document unavailable"))?;
    let canvas: HtmlCanvasElement = element(&document, "canvas")?.dyn_into()?;
    canvas.set_width(768);
    canvas.set_height(768);
    let status = element(&document, "status")?;
    let viewer = Rc::new(RefCell::new(Viewer::new(&canvas, &document)?));
    {
        let viewer = Rc::clone(&viewer);
        let target = canvas.clone();
        listen(&canvas, "pointerdown", move |event: PointerEvent| {
            let id = event.pointer_id();
            if target.set_pointer_capture(id).is_ok() {
                viewer.borrow_mut().pointer =
                    Some((id, f64::from(event.client_x()), f64::from(event.client_y())));
            }
        })?;
    }
    {
        let viewer = Rc::clone(&viewer);
        listen(&canvas, "pointermove", move |event: PointerEvent| {
            let mut viewer = viewer.borrow_mut();
            if let Some((id, x, y)) = viewer.pointer
                && id == event.pointer_id()
            {
                viewer.camera.orbit(
                    f64::from(event.client_x()) - x,
                    y - f64::from(event.client_y()),
                );
                viewer.pointer =
                    Some((id, f64::from(event.client_x()), f64::from(event.client_y())));
                viewer.draw();
            }
        })?;
    }
    for name in ["pointerup", "pointercancel", "lostpointercapture"] {
        let viewer = Rc::clone(&viewer);
        listen(&canvas, name, move |event: PointerEvent| {
            let mut viewer = viewer.borrow_mut();
            if viewer
                .pointer
                .is_some_and(|(id, _, _)| id == event.pointer_id())
            {
                viewer.pointer = None;
            }
        })?;
    }
    let input: HtmlInputElement = element(&document, "file")?.dyn_into()?;
    {
        let viewer = Rc::clone(&viewer);
        let status = status.clone();
        let input = input.clone();
        listen(
            element(&document, "file")?.as_ref(),
            "change",
            move |_: Event| {
                let Some(file) = input.files().and_then(|files| files.get(0)) else {
                    return;
                };
                let generation = {
                    let mut viewer = viewer.borrow_mut();
                    viewer.generation += 1;
                    viewer.generation
                };
                let viewer = Rc::clone(&viewer);
                let status = status.clone();
                status.set_text_content(Some("Reading model…"));
                spawn_local(async move {
                    let result = async {
                        let bytes =
                            Uint8Array::new(&JsFuture::from(file.array_buffer()).await?).to_vec();
                        if viewer.borrow().generation != generation {
                            return Ok(());
                        }
                        let mesh = read_mesh(&file.name(), &bytes)?;
                        viewer.borrow_mut().replace(mesh)
                    }
                    .await;
                    if viewer.borrow().generation == generation {
                        status.set_text_content(Some(
                            &result.map_or_else(|e| format!("{e:?}"), |()| file.name()),
                        ));
                    }
                });
            },
        )?;
    }
    listen(
        element(&document, "download-mesh")?.as_ref(),
        "click",
        move |_: Event| {
            let result = (|| {
                let bytes = viewer
                    .borrow()
                    .mesh
                    .to_obj()
                    .ok_or_else(|| error("Cannot export OBJ"))?;
                let parts = Array::new();
                parts.push(&Uint8Array::from(bytes.as_slice()));
                let options = BlobPropertyBag::new();
                options.set_type("text/plain");
                let blob = Blob::new_with_u8_array_sequence_and_options(&parts, &options)?;
                let url = Url::create_object_url_with_blob(&blob)?;
                let anchor: HtmlAnchorElement = document.create_element("a")?.dyn_into()?;
                anchor.set_href(&url);
                anchor.set_download("meshdata.obj");
                anchor.click();
                Url::revoke_object_url(&url)
            })();
            if let Err(error) = result {
                status.set_text_content(Some(&format!("{error:?}")));
            }
        },
    )?;
    Ok(())
}
