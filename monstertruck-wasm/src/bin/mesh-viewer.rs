#[cfg(target_arch = "wasm32")]
#[path = "mesh-viewer/browser.rs"]
mod browser;

#[cfg(target_arch = "wasm32")]
fn main() {
    if let Err(error) = browser::start() {
        gloo_console::error!(error);
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn main() {
    eprintln!("Build the browser example with Trunk from monstertruck-wasm/examples.");
}
