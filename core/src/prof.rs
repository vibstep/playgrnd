//! Stage timing (`Prof` / `Tic` of farlift.cpp): `let _t = Tic::new("b:rows");` adds the time until the end of the
//! scope to the stage; `report()` prints "PROF <stage> <seconds> s" for every stage used, in the order of the names,
//! when PROF is set in the environment. Used from the serial parts of the estimator only. Stages nest: a stage's time
//! includes that of the stages started inside it ("b:lin:points" is part of "b:linearize", "b:elim" of "b:latents"
//! when the latents call it, "b:rows" of "b:process" when the rows come from points).
//!
//! `count(name, value)` keeps the mean and the maximum of a quantity (sizes of the problem), printed as
//! "PROFN <name> mean <m> max <x> (<n>)". `FrameTimes`: the per-frame wall times of the run and their statistics.
use std::collections::BTreeMap;
use std::sync::Mutex;
use std::time::Instant;

static PROF: Mutex<BTreeMap<&'static str, f64>> = Mutex::new(BTreeMap::new());
static COUNT: Mutex<BTreeMap<&'static str, (f64, f64, u64)>> = Mutex::new(BTreeMap::new());

pub struct Tic {
    n: &'static str,
    b: Instant,
}
impl Tic {
    pub fn new(n: &'static str) -> Tic {
        Tic { n, b: Instant::now() }
    }
}
impl Drop for Tic {
    fn drop(&mut self) {
        let dt = self.b.elapsed().as_secs_f64();
        *PROF.lock().unwrap().entry(self.n).or_insert(0.0) += dt;
    }
}

/// time measured elsewhere (e.g. on the device), added to a stage
pub fn add(n: &'static str, dt: impl Into<f64>) {
    let dt: f64 = dt.into();
    *PROF.lock().unwrap().entry(n).or_insert(0.0) += dt;
}

/// PROF is set: the sizes of the problem are counted
pub fn enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("PROF").is_some())
}

/// the time of every stage so far, in seconds
pub fn totals() -> Vec<(&'static str, f64)> {
    PROF.lock().unwrap().iter().map(|(k, v)| (*k, *v)).collect()
}

/// a size of the problem, sampled wherever it is called from
pub fn count(n: &'static str, v: impl Into<f64>) {
    if !enabled() {
        return;
    }
    let v: f64 = v.into();
    let mut c = COUNT.lock().unwrap();
    let e = c.entry(n).or_insert((0.0, 0.0, 0));
    e.0 += v;
    e.1 = e.1.max(v);
    e.2 += 1;
}

/// what the destructor of the C++ `gProf` prints at exit
pub fn report() {
    if std::env::var_os("PROF").is_some() {
        for (k, v) in PROF.lock().unwrap().iter() {
            eprintln!("PROF {} {} s", k, crate::fmt::g6(*v));
        }
        for (k, v) in COUNT.lock().unwrap().iter() {
            eprintln!("PROFN {} mean {} max {} ({})", k, crate::fmt::g6(v.0 / v.2.max(1) as f64), crate::fmt::g6(v.1), v.2);
        }
    }
}

/// Wall time of every frame, in milliseconds: the whole frame, and its two parts (the solve: prediction, new
/// observations, bundle adjustment, gating; the slide: linearization of observations, elimination of frames, latents).
#[derive(Default)]
pub struct FrameTimes {
    pub all: Vec<f64>,
    pub solve: Vec<f64>,
    pub slide: Vec<f64>,
}
impl FrameTimes {
    pub fn push(&mut self, solve: f64, slide: f64, all: f64) {
        self.solve.push(solve);
        self.slide.push(slide);
        self.all.push(all);
    }
    /// (mean, median, 95th percentile, maximum, frame of the maximum)
    pub fn stats(v: &[f64]) -> (f64, f64, f64, f64, usize) {
        if v.is_empty() {
            return (0.0, 0.0, 0.0, 0.0, 0);
        }
        let mut s = v.to_vec();
        s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let n = s.len();
        let q = |f: f64| s[((f * (n - 1) as f64).round() as usize).min(n - 1)];
        let mut imax = 0;
        for (i, x) in v.iter().enumerate() {
            if *x > v[imax] {
                imax = i;
            }
        }
        (v.iter().sum::<f64>() / n as f64, q(0.5), q(0.95), s[n - 1], imax)
    }
    /// the line of the final log: "  time per frame (ms): ..."
    pub fn line(&self) -> String {
        let g = crate::fmt::g6;
        let part = |name: &str, v: &[f64]| {
            let (mean, med, p95, max, imax) = Self::stats(v);
            format!("{} mean {} median {} p95 {} max {} (frame {})", name, g(mean), g(med), g(p95), g(max), imax)
        };
        format!("  time per frame (ms): {}; {}; {}", part("all", &self.all), part("solve", &self.solve), part("slide", &self.slide))
    }
}
