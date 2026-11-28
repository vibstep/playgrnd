// With the `cuda` feature: the binaries find cuBLAS / cuSOLVER of the toolkit the gpu crate was built with (rpath).
fn main() {
    if std::env::var_os("CARGO_FEATURE_CUDA").is_some() {
        if let Ok(d) = std::env::var("DEP_SRIFCUDA_LIBDIR") {
            println!("cargo:rustc-link-arg=-Wl,-rpath,{}", d);
        }
    }
}
