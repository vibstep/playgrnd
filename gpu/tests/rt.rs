//! The runtime wrappers: device found, buffers, a kernel in double precision, launch and transfer costs.
use srif_gpu::*;

#[test]
fn runtime_basics() {
    let d = init(0).expect("no CUDA device");
    eprintln!("device {} (cc {}), {} of {} MB free", d.name, d.cc, d.free >> 20, d.total >> 20);
    let s = Stream::new().unwrap();
    let n = 1000;
    let x: Vec<f64> = (0..n).map(|i| i as f64 * 0.5).collect();
    let y: Vec<f64> = (0..n).map(|i| 1.0 / (1.0 + i as f64)).collect();
    let (mut dx, mut dy) = (DBuf::new(), DBuf::new());
    dx.upload(&x, &s).unwrap();
    dy.upload(&y, &s).unwrap();
    axpy(1.25, &dx, &mut dy, &s).unwrap();
    let r = dy.to_vec(&s).unwrap();
    for i in 0..n {
        assert_eq!(r[i].to_bits(), (1.25 * x[i] + y[i]).to_bits());
    }
    // launch cost and a 2 MB round trip through pinned memory
    let (e0, e1) = (Event::new().unwrap(), Event::new().unwrap());
    let t = std::time::Instant::now();
    for _ in 0..1000 {
        s.empty_kernel().unwrap();
        s.sync().unwrap();
    }
    eprintln!("empty launch + sync: {:.2} us", t.elapsed().as_secs_f64() * 1e3);
    let mut h: HBuf<f64> = HBuf::default();
    h.resize(1 << 18).unwrap();
    let mut db: DBuf<f64> = DBuf::with_len(1 << 18).unwrap();
    let t = std::time::Instant::now();
    for _ in 0..100 {
        e0.record(&s).unwrap();
        db.upload_at(0, &h, &s).unwrap();
        db.download_at(0, &mut h, &s).unwrap();
        e1.record(&s).unwrap();
        s.sync().unwrap();
    }
    eprintln!("2 MB up + down (pinned): {:.3} ms wall, {:.3} ms on the device", t.elapsed().as_secs_f64() * 10.0, e1.since(&e0).unwrap());
}

/// fused multiply-adds per second, double and single precision, on the whole device
#[test]
fn fma_throughput() {
    init(0).unwrap();
    let s = Stream::new().unwrap();
    let mut out: DBuf<f64> = DBuf::with_len(1).unwrap();
    let (e0, e1) = (Event::new().unwrap(), Event::new().unwrap());
    for dbl in [1, 0] {
        for rep in 0..3 {
            let (blocks, threads, it) = (68 * 8, 256, 20000);
            e0.record(&s).unwrap();
            unsafe { srif_gpu::ffi::gp_fma_bench(dbl, blocks, threads, it, out.mut_ptr(), s.handle()) };
            e1.record(&s).unwrap();
            s.sync().unwrap();
            let ms = e1.since(&e0).unwrap() as f64;
            let flops = 2.0 * 4.0 * blocks as f64 * threads as f64 * it as f64;
            eprintln!("{} precision, run {}: {:.1} GFLOP/s ({:.2} ms)", if dbl == 1 { "double" } else { "single" }, rep, flops / ms * 1e-6, ms);
        }
    }
}
