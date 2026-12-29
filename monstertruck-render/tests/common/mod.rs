#![expect(
    dead_code,
    reason = "shared render-test helpers are consumed only by selected test targets"
)]

use monstertruck_gpu::*;
use rayon::prelude::*;
use std::error::Error;
use std::sync::Arc;
use wgpu::*;

pub type TestResult<T = ()> = Result<T, Box<dyn Error>>;

#[derive(Clone, Debug)]
pub struct Plane<'a> {
    pub shader: &'a str,
    pub vs_entpt: &'a str,
    pub fs_entpt: &'a str,
    pub id: RenderId,
}

#[macro_export]
macro_rules! new_plane {
    ($shader: expr, $vs_endpt: expr, $fs_endpt: expr) => {
        Plane {
            shader: include_str!($shader),
            vs_entpt: $vs_endpt,
            fs_entpt: $fs_endpt,
            id: RenderId::generate(),
        }
    };
}

impl Rendered for Plane<'_> {
    impl_render_id!(id);
    fn vertex_buffer(
        &self,
        handler: &DeviceHandler,
    ) -> (Arc<BufferHandler>, Option<Arc<BufferHandler>>) {
        eprintln!("create vertex buffer");
        let vertex_buffer =
            BufferHandler::from_slice(&[0, 1, 2, 3], handler.device(), BufferUsages::VERTEX);
        let index_buffer =
            BufferHandler::from_slice(&[0, 1, 2, 2, 1, 3], handler.device(), BufferUsages::INDEX);
        (Arc::new(vertex_buffer), Some(Arc::new(index_buffer)))
    }
    fn bind_group_layout(&self, handler: &DeviceHandler) -> Arc<BindGroupLayout> {
        eprintln!("create bind group layout");
        Arc::new(bind_group_util::create_bind_group_layout(
            handler.device(),
            &[],
        ))
    }
    fn bind_group(&self, handler: &DeviceHandler, layout: &BindGroupLayout) -> Arc<BindGroup> {
        eprintln!("create bind group");
        Arc::new(handler.device().create_bind_group(&BindGroupDescriptor {
            label: None,
            layout,
            entries: &[],
        }))
    }
    fn pipeline(
        &self,
        handler: &DeviceHandler,
        layout: &PipelineLayout,
        scene_desc: &SceneDescriptor,
    ) -> Arc<RenderPipeline> {
        eprintln!("create pipeline");
        let device = handler.device();
        let source = ShaderSource::Wgsl(self.shader.into());
        let module = device.create_shader_module(ShaderModuleDescriptor {
            source,
            label: None,
        });
        Arc::new(
            handler
                .device()
                .create_render_pipeline(&RenderPipelineDescriptor {
                    layout: Some(layout),
                    vertex: VertexState {
                        module: &module,
                        entry_point: Some(self.vs_entpt),
                        buffers: &[Some(VertexBufferLayout {
                            array_stride: std::mem::size_of::<u32>() as BufferAddress,
                            step_mode: VertexStepMode::Vertex,
                            attributes: &[VertexAttribute {
                                format: VertexFormat::Uint32,
                                offset: 0,
                                shader_location: 0,
                            }],
                        })],
                        compilation_options: PipelineCompilationOptions::default(),
                    },
                    fragment: Some(FragmentState {
                        module: &module,
                        entry_point: Some(self.fs_entpt),
                        targets: &[Some(ColorTargetState {
                            format: scene_desc.render_texture.format,
                            blend: Some(BlendState::REPLACE),
                            write_mask: ColorWrites::ALL,
                        })],
                        compilation_options: PipelineCompilationOptions::default(),
                    }),
                    primitive: PrimitiveState {
                        topology: PrimitiveTopology::TriangleList,
                        front_face: FrontFace::Ccw,
                        cull_mode: None,
                        polygon_mode: PolygonMode::Fill,
                        ..Default::default()
                    },
                    depth_stencil: Some(DepthStencilState {
                        format: TextureFormat::Depth32Float,
                        depth_write_enabled: Some(true),
                        depth_compare: Some(wgpu::CompareFunction::Less),
                        stencil: StencilState::default(),
                        bias: DepthBiasState::default(),
                    }),
                    multisample: MultisampleState {
                        count: scene_desc.backend_buffer.sample_count,
                        mask: !0,
                        alpha_to_coverage_enabled: false,
                    },
                    label: None,
                    multiview_mask: None,
                    cache: None,
                }),
        )
    }
}

pub fn render_one<R: Rendered>(scene: &mut Scene, object: &R) -> TestResult<Vec<u8>> {
    scene.add_object(object);
    let result = pollster::block_on(scene.render_to_buffer());
    scene.remove_object(object);
    Ok(result?)
}

pub fn nontex_answer_texture(scene: &mut Scene) -> TestResult<Vec<u8>> {
    let plane = new_plane!("../shaders/plane.wgsl", "vs_main", "unicolor");
    render_one(scene, &plane)
}

pub fn random_texture(scene: &mut Scene) -> TestResult<Vec<u8>> {
    let plane = new_plane!("../shaders/plane.wgsl", "vs_main", "random_texture");
    render_one(scene, &plane)
}

pub fn gradation_texture(scene: &mut Scene) -> TestResult<Vec<u8>> {
    let plane = new_plane!("../shaders/plane.wgsl", "vs_main", "gradation_texture");
    render_one(scene, &plane)
}

pub fn init_device(instance: &Instance) -> TestResult<DeviceHandler> {
    pollster::block_on(async {
        let adapter = instance
            .request_adapter(&RequestAdapterOptions {
                power_preference: PowerPreference::HighPerformance,
                compatible_surface: None,
                force_fallback_adapter: false,
                apply_limit_buckets: false,
            })
            .await?;
        eprintln!("{:?}", adapter.get_info());
        let (device, queue) = adapter
            .request_device(&DeviceDescriptor {
                required_features: Features::default(),
                required_limits: Limits::default(),
                memory_hints: MemoryHints::default(),
                trace: Trace::default(),
                experimental_features: ExperimentalFeatures::disabled(),
                default_queue: wgpu::QueueDescriptor::default(),
                label: None,
            })
            .await?;
        Ok(DeviceHandler::new(adapter, device, queue))
    })
}

pub const fn swap_chain_descriptor(size: (u32, u32)) -> SurfaceConfiguration {
    SurfaceConfiguration {
        usage: TextureUsages::RENDER_ATTACHMENT,
        format: TextureFormat::Rgba8Unorm,
        color_space: SurfaceColorSpace::Auto,
        width: size.0,
        height: size.1,
        present_mode: PresentMode::Mailbox,
        view_formats: Vec::new(),
        alpha_mode: CompositeAlphaMode::Auto,
        desired_maximum_frame_latency: 2,
    }
}

pub fn texture_descriptor(config: &RenderTextureConfig) -> TextureDescriptor<'static> {
    TextureDescriptor {
        label: None,
        size: Extent3d {
            width: config.canvas_size.0,
            height: config.canvas_size.1,
            depth_or_array_layers: 1,
        },
        mip_level_count: 1,
        sample_count: 1,
        dimension: TextureDimension::D2,
        format: config.format,
        view_formats: &[],
        texture_binding_view_dimension: None,
        usage: TextureUsages::RENDER_ATTACHMENT | TextureUsages::COPY_SRC,
    }
}

pub fn save_buffer<P: AsRef<std::path::Path>>(path: P, vec: &[u8], size: (u32, u32)) -> TestResult {
    image::save_buffer(path, vec, size.0, size.1, image::ColorType::Rgba8)?;
    Ok(())
}

pub fn same_buffer(vec0: &[u8], vec1: &[u8]) -> bool {
    vec0.par_iter()
        .zip(vec1)
        .all(move |(i, j)| std::cmp::max(i, j) - std::cmp::min(i, j) < 3)
}

pub fn count_difference(vec0: &[u8], vec1: &[u8]) -> usize {
    vec0.par_iter()
        .zip(vec1)
        .filter(move |(i, j)| *std::cmp::max(i, j) - *std::cmp::min(i, j) > 2)
        .count()
}

pub fn os_alt_exec_test<F>(test: F) -> TestResult
where F: Fn(Backends, &str) -> TestResult {
    let _ = env_logger::try_init();
    if cfg!(target_os = "windows") {
        test(Backends::VULKAN, "output/vulkan/")?;
        test(Backends::DX12, "output/dx12/")?;
    } else if cfg!(target_os = "macos") {
        test(Backends::METAL, "output/")?;
    } else {
        test(Backends::VULKAN, "output/")?;
    }
    Ok(())
}
