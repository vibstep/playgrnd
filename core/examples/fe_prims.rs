//! Test aid for the image primitives of the photometric front end (photo/img.rs, align.rs, cand.rs): prints what the
//! C++ harness out/jobs/fe2_prims.cpp prints with photo.hpp, to compare (out/jobs/fe2_prims.sh).
//!   fe_prims <a.png> <b.png> <gamma 0|1> <cal file> <aria 0|1> <max radius> <out prefix>
//!   fe_prims bench <directory of PNG files> <n> <gamma 0|1>
//! writes <prefix>.pyr (binary: per image and level w, h as i32 and the pixels as f32) and <prefix>.txt (candidates
//! of image a, camera model round trips, linearizations and alignments of their templates on image b).
use srif::Real;
use nalgebra::Matrix2;
use srif::cam::Kb;
use srif::fmt::g;
use srif::mat::*;
use srif::photo::align::*;
use srif::photo::cand::*;
use srif::photo::img::*;
use std::io::Write;

/// fe_prims bench <directory of PNG files> <n> <gamma 0|1> : time of `load` and of `pyramid` on the first n files
fn bench(a: &[String]) {
    let mut names: Vec<String> = std::fs::read_dir(&a[2]).unwrap().map(|e| e.unwrap().path().to_string_lossy().into_owned()).filter(|p| p.ends_with(".png")).collect();
    names.sort();
    names.truncate(a[3].parse().unwrap());
    let gamma = a[4] != "0";
    let (mut tl, mut tp, mut sum) = (0.0f64, 0.0f64, 0.0f64);
    for rep in 0..2 {
        // (the first pass brings the files into the page cache)
        tl = 0.0;
        tp = 0.0;
        for nm in &names {
            let t0 = std::time::Instant::now();
            let im = load(nm, gamma).expect("image");
            let t1 = std::time::Instant::now();
            let py = pyramid(im, 2);
            tp += t1.elapsed().as_secs_f64();
            tl += (t1 - t0).as_secs_f64();
            if rep == 1 {
                sum += py[2].d[py[2].d.len() / 2] as f64;
            }
        }
    }
    let n = names.len() as f64;
    println!("bench rust: {} images, load {:.3} ms/image, pyramid {:.3} ms/image (checksum {})", names.len(), 1e3 * tl / n, 1e3 * tp / n, g(sum, 9));
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a[1] == "bench" {
        return bench(&a);
    }
    let gamma = a[3] != "0";
    let aria = a[5] != "0";
    let max_r: Real = a[6].parse().unwrap();
    let pa = pyramid(load(&a[1], gamma).expect("image a"), 2);
    let pb = pyramid(load(&a[2], gamma).expect("image b"), 2);
    let mut f = std::io::BufWriter::new(std::fs::File::create(format!("{}.pyr", a[7])).unwrap());
    for py in [&pa, &pb] {
        for im in py.iter() {
            f.write_all(&(im.w as i32).to_le_bytes()).unwrap();
            f.write_all(&(im.h as i32).to_le_bytes()).unwrap();
            for v in &im.d {
                f.write_all(&v.to_le_bytes()).unwrap();
            }
        }
    }
    f.flush().unwrap();
    let nums: Vec<Real> = std::fs::read_to_string(&a[4]).unwrap().split_ascii_whitespace().map(|t| t.parse().unwrap()).collect();
    let mut kb = Kb { fx: nums[0], fy: nums[1], cx: nums[2], cy: nums[3], ..Default::default() };
    if aria {
        kb.aria = true;
        kb.ak.copy_from_slice(&nums[4..10]);
        kb.ap.copy_from_slice(&nums[10..12]);
        kb.as_.copy_from_slice(&nums[12..16]);
    } else {
        kb.k.copy_from_slice(&nums[4..8]);
    }
    let mut t = std::io::BufWriter::new(std::fs::File::create(format!("{}.txt", a[7])).unwrap());
    let e = |x: Real| g(x, 17);
    let mut pat = Pattern::default();
    pat.set(2);
    for blk in [0, 32] {
        let best = cell_best(&pa[0], 10, 7.0, kb.cx, kb.cy, max_r, 14, blk);
        let occ = vec![0u8; best.len()];
        let cand = candidates(&best, &occ);
        for c in &cand {
            writeln!(t, "cand{} {} {} {}", blk, c.x, c.y, g(c.g2 as Real, 9)).unwrap();
        }
        if blk != 0 {
            continue;
        }
        let warps = [Matrix2::identity(), Matrix2::new(1.05, 0.08, -0.06, 0.97)];
        let offs = [V2::new(0.0, 0.0), V2::new(1.5, -0.7), V2::new(-2.3, 3.1), V2::new(6.0, 5.0)];
        for (ci, c) in cand.iter().enumerate() {
            let u = V2::new(c.x as Real, c.y as Real);
            let ray = kb.unproj(&u);
            let (px, ok) = kb.proj(&ray);
            writeln!(t, "cam {} {} {} {} {} {} {} {}", c.x, c.y, e(ray.x), e(ray.y), e(ray.z), ok as i32, e(px.x), e(px.y)).unwrap();
            let tm = match make_template(&pa, &pat, &u) {
                Some(tm) => tm,
                None => {
                    writeln!(t, "tmpl {} {} none", c.x, c.y).unwrap();
                    continue;
                }
            };
            let mut s = format!("tmpl {} {}", c.x, c.y);
            for tl in &tm {
                s.push_str(&format!(" {}", tl.len()));
                for v in tl {
                    s.push_str(&format!(" {}", g(*v as Real, 9)));
                }
            }
            writeln!(t, "{}", s).unwrap();
            for (wi, w) in warps.iter().enumerate() {
                for (oi, off) in offs.iter().enumerate() {
                    let st = u + off;
                    match linearize_at(&pb[0], &pat, &tm[0], w, &st) {
                        Some(l) => {
                            let (lam, v) = eig2(&l.h);
                            let x = [l.h[(0, 0)], l.h[(1, 0)], l.h[(1, 1)], l.b.x, l.b.y, l.zncc, l.rms, lam[0], lam[1], v[(0, 0)], v[(1, 0)], v[(0, 1)], v[(1, 1)]];
                            let s: Vec<String> = x.iter().map(|&y| e(y)).collect();
                            writeln!(t, "lin {} {} {} {}", ci, wi, oi, s.join(" ")).unwrap();
                        }
                        None => writeln!(t, "lin {} {} {} none", ci, wi, oi).unwrap(),
                    }
                    for lev in [2, 0] {
                        let mut p = st;
                        match align(&pb, &pat, &tm, w, &mut p, lev, 4.0) {
                            Some(o) => {
                                let si = sqrt_info(&o.h, 10.0, 0.3);
                                let x = [p.x, p.y, o.zncc, o.rms, o.h[(0, 0)], o.h[(1, 0)], o.h[(1, 1)], si[(0, 0)], si[(1, 0)], si[(1, 1)]];
                                let s: Vec<String> = x.iter().map(|&y| e(y)).collect();
                                writeln!(t, "align {} {} {} {} {}", ci, wi, oi, lev, s.join(" ")).unwrap();
                            }
                            None => writeln!(t, "align {} {} {} {} none", ci, wi, oi, lev).unwrap(),
                        }
                    }
                }
            }
        }
    }
    t.flush().unwrap();
}
