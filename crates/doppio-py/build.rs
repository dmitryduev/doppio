//! Lets plain `cargo build` link the extension module on macOS, where undefined symbols are an
//! error by default: the Python symbols are resolved when the interpreter imports the module.
//! (maturin passes the same arguments itself; other platforms need none.)

fn main() {
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos") {
        println!("cargo:rustc-cdylib-link-arg=-undefined");
        println!("cargo:rustc-cdylib-link-arg=dynamic_lookup");
    }
}
