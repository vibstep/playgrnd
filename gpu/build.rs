// Compiles cuda/*.cu with nvcc into libsrifcuda.a and links it with the CUDA runtime (static), cuBLAS and
// cuSOLVER (shared). Fails with a clear message when the toolkit is not found.
use std::path::{Path, PathBuf};
use std::process::Command;

fn main() {
    let home = std::env::var("CUDA_HOME")
        .or_else(|_| std::env::var("CUDA_PATH"))
        .unwrap_or_else(|_| "/usr/local/cuda".to_string());
    let home = PathBuf::from(home);
    let nvcc = home.join("bin/nvcc");
    let lib = home.join("lib64");
    println!("cargo:rerun-if-env-changed=CUDA_HOME");
    println!("cargo:rerun-if-env-changed=CUDA_PATH");
    println!("cargo:rerun-if-env-changed=GPU_ARCH");
    println!("cargo:rerun-if-env-changed=NVCC_CCBIN");
    if !nvcc.exists() || !lib.join("libcudart_static.a").exists() {
        panic!(
            "\n\nsrif-gpu: the CUDA toolkit was not found at {} (no bin/nvcc or lib64/libcudart_static.a).\n\
             Set CUDA_HOME to the toolkit (e.g. CUDA_HOME=/usr/local/cuda-13.5), or build without the GPU path\n\
             (srif: without --features cuda; srif-track: without --features cuda).\n\n",
            home.display()
        );
    }
    let out = PathBuf::from(std::env::var("OUT_DIR").unwrap());
    let arch = std::env::var("GPU_ARCH").unwrap_or_else(|_| "sm_75".to_string());
    let dir = Path::new("cuda");
    println!("cargo:rerun-if-changed=cuda");
    let mut srcs: Vec<PathBuf> = std::fs::read_dir(dir).unwrap().filter_map(|e| e.ok().map(|e| e.path())).collect();
    srcs.sort();
    for s in &srcs {
        println!("cargo:rerun-if-changed={}", s.display());
    }
    let mut objs = Vec::new();
    for s in srcs.iter().filter(|s| s.extension().map_or(false, |e| e == "cu")) {
        let o = out.join(format!("{}.o", s.file_stem().unwrap().to_string_lossy()));
        let mut c = Command::new(&nvcc);
        // -fmad=false: no contraction of a * b + c into one rounding, as the Rust code (which never contracts);
        // the kernels that want fused multiply-add write fma() explicitly
        c.args(["-c", "-O3", "-std=c++17", "-fmad=false", "-Xcompiler", "-fPIC", "-lineinfo"])
            .arg(format!("-arch={}", arch))
            .arg("-Icuda")
            .arg("-o")
            .arg(&o)
            .arg(s);
        if std::env::var_os("CARGO_FEATURE_F32").is_some() {
            // (feature f32: `real` of cuda/real.h is float)
            c.arg("-DSRIF_F32");
        }
        if let Ok(cc) = std::env::var("NVCC_CCBIN") {
            c.arg("-ccbin").arg(cc);
        }
        let st = c.status().unwrap_or_else(|e| panic!("srif-gpu: cannot run {}: {}", nvcc.display(), e));
        if !st.success() {
            panic!("srif-gpu: nvcc failed on {}", s.display());
        }
        objs.push(o);
    }
    let a = out.join("libsrifcuda.a");
    let _ = std::fs::remove_file(&a);
    let st = Command::new("ar").arg("crs").arg(&a).args(&objs).status().expect("srif-gpu: cannot run ar");
    assert!(st.success(), "srif-gpu: ar failed");
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=srifcuda");
    println!("cargo:rustc-link-search=native={}", lib.display());
    println!("cargo:rustc-link-lib=static=cudart_static");
    println!("cargo:rustc-link-lib=dylib=cublas");
    println!("cargo:rustc-link-lib=dylib=cusolver");
    println!("cargo:rustc-link-lib=dylib=stdc++");
    println!("cargo:rustc-link-lib=dylib=dl");
    println!("cargo:rustc-link-lib=dylib=rt");
    println!("cargo:rustc-link-lib=dylib=pthread");
    // for the build scripts of the binaries (rpath of cuBLAS / cuSOLVER): DEP_SRIFCUDA_LIBDIR
    println!("cargo:libdir={}", lib.display());
    // the tests and examples of this crate
    println!("cargo:rustc-link-arg=-Wl,-rpath,{}", lib.display());
}
