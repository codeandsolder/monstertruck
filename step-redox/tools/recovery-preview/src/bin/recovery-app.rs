#[cfg(target_arch = "wasm32")]
mod recovery_app;

#[cfg(target_arch = "wasm32")]
fn main() {
    if let Err(cause) = recovery_app::start() {
        wasm_bindgen::throw_val(cause);
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn main() {
    eprintln!("This entrypoint requires a browser WebAssembly target.");
}
