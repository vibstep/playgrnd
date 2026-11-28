// Compiles the C shim (cpp/shim.cpp) against Meta's VRS library and links what build_vrs.sh builds:
// VRS_PREFIX (default ~/vio_ref/vrs_src) with src/vrs (headers) and lib/libsrif_vrs_deps.a (VRS and Ocean, static),
// and the system libraries VRS uses (Ubuntu packages, see build_vrs.sh).
use std::path::PathBuf;

fn main() {
    let vs = std::env::var("VRS_PREFIX").map(PathBuf::from).unwrap_or_else(|_| {
        PathBuf::from(std::env::var("HOME").expect("HOME")).join("vio_ref/vrs_src")
    });
    let deps = vs.join("lib/libsrif_vrs_deps.a");
    if !deps.exists() {
        panic!(
            "srif-vrs: {} not found: build Meta's VRS library first with srif/vrs/build_vrs.sh (or set VRS_PREFIX)",
            deps.display()
        );
    }
    println!("cargo:rerun-if-changed=cpp/shim.cpp");
    println!("cargo:rerun-if-changed=cpp/shim.h");
    println!("cargo:rerun-if-env-changed=VRS_PREFIX");
    println!("cargo:rerun-if-changed={}", deps.display());
    cc::Build::new()
        .cpp(true)
        .std("c++17")
        .opt_level(2)
        .define("OSS_BUILD_MODE", None)
        .include(vs.join("src/vrs"))
        .include(vs.join("src/vrs/vrs/oss"))
        .flag("-fPIC")
        .warnings(false)
        .file("cpp/shim.cpp")
        .compile("srif_vrs_shim");
    println!("cargo:rustc-link-search=native={}", vs.join("lib").display());
    // (not bundled into the rlib: passed to the final link after the shim)
    println!("cargo:rustc-link-lib=static:-bundle=srif_vrs_deps");
    for l in ["turbojpeg", "jpeg", "png16", "z", "lz4", "zstd", "xxhash", "fmt", "stdc++"] {
        println!("cargo:rustc-link-lib=dylib={}", l);
    }
}
