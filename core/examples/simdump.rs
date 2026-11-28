//! Test aid: prints the simulated data in the format of R/out/jobs/rs_simdump.cpp (the C++ generator), to check
//! that the port of the generator draws the same numbers.   simdump <seed> <T> <N> <L> <cond>
use srif::Real;
use srif::config::env;
use srif::mat::V2;
use srif::nav::Inertial;
use srif::rng::{Mt19937, Normal};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (seed, t, np, l): (i32, usize, usize, usize) = (a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap(), a[4].parse().unwrap());
    let g = Inertial::new(env("GRAVITY", 9.81));
    let d = srif::sim::simulate(&g, seed, t, np, l, env("KB", 0.0) > 0.0, &a[5], env("IMUSCALE", 1.0), env("STEPS", 10.0) as usize, env("EXCITE", 1.0), 1.0, 0, 0.0, 0.0).0;
    let f = |x: Real| format!("{:.17e}", x);
    println!("tracks {}", d.tracks.len());
    for i in 0..t {
        let x = &d.truth[i];
        println!("truth {} {} {} {} {} {} {} {} {} {}", i, f(x.p[0]), f(x.p[1]), f(x.p[2]), f(x.v[0]), f(x.v[1]), f(x.v[2]), f(x.ba[0]), f(x.bg[1]), f(x.r[(0, 1)]));
        if !d.imu[i].is_empty() {
            println!("imu {} {} {}", i, f(d.imu[i][0].w[0]), f(d.imu[i].last().unwrap().a[2]));
        }
    }
    for (k, tr) in d.tracks.iter().enumerate() {
        println!("track {} {} {} {} {} {} {}", k, tr.cam, tr.start, tr.len, f(tr.p[0]), f(tr.p[1]), f(tr.p[2]));
    }
    println!("initial {} {} {} {}", f(d.initial.v[0]), f(d.initial.v[1]), f(d.initial.v[2]), f(d.initial.r[(0, 0)]));
    let mut gen = Mt19937::new((1000 + seed) as u32);
    let mut nd = Normal::new();
    for _ in 0..3 {
        let y = nd.draw(&mut gen);
        let x = nd.draw(&mut gen);
        let z = V2::new(x as Real, y as Real);
        println!("noise {} {}", f(z[0]), f(z[1]));
    }
}
