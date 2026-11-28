//! The GPU switch: `GPU=1` (and the crate built with the `cuda` feature) selects the CUDA paths of the front end and
//! the estimator (kernels in ../gpu). `on()` is false otherwise, and every caller then runs the CPU code unchanged.
//! The device is initialized once, at the first call of `on()` that finds GPU set; a failure there is fatal (a run
//! asked for the GPU must not silently fall back to the CPU).
//!
//! GPUSTAGES=<list> (default: all) restricts the GPU to some stages, by name: `photo` (front end), `solve`
//! (linearization of the bundle adjustment), `slide` (elimination passes); e.g. GPUSTAGES=photo,solve.

#[cfg(feature = "cuda")]
pub use srif_gpu as dev;

/// GPU=1 and the GPU paths compiled in
pub fn on() -> bool {
    #[cfg(feature = "cuda")]
    {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| {
            let want = std::env::var("GPU").map(|v| v != "0" && !v.is_empty()).unwrap_or(false);
            if !want {
                return false;
            }
            match srif_gpu::init(0) {
                Ok(d) => {
                    eprintln!("GPU: {} (compute capability {}.{}), {} MB of {} MB free", d.name, d.cc / 10, d.cc % 10, d.free >> 20, d.total >> 20);
                    true
                }
                Err(e) => {
                    eprintln!("GPU=1 but the device cannot be used: {}", e);
                    std::process::exit(3);
                }
            }
        })
    }
    #[cfg(not(feature = "cuda"))]
    {
        if std::env::var("GPU").map(|v| v != "0" && !v.is_empty()).unwrap_or(false) {
            static WARN: std::sync::Once = std::sync::Once::new();
            WARN.call_once(|| {
                eprintln!("GPU=1 but this binary was built without the cuda feature");
                std::process::exit(3);
            });
        }
        false
    }
}

/// the GPU runs stage `name` (see GPUSTAGES)
pub fn stage(name: &str) -> bool {
    if !on() {
        return false;
    }
    static ST: std::sync::OnceLock<Option<Vec<String>>> = std::sync::OnceLock::new();
    match ST.get_or_init(|| std::env::var("GPUSTAGES").ok().map(|v| v.split(',').map(|s| s.trim().to_string()).collect())) {
        None => true,
        Some(v) => v.iter().any(|s| s == name),
    }
}

/// GPUCHK=1: every GPU stage also runs its CPU form on the same state and the differences are counted (PROF=1 prints
/// them as "PROFN chk: ..."): the verification mode, slow
pub fn check() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var("GPUCHK").map(|v| v != "0" && !v.is_empty()).unwrap_or(false))
}
