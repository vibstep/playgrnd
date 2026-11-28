//! Ports of tools/lamaria_merge.py and tools/init_att.py (text in, text out, the same bytes).
use crate::klt::att_from_acc;
use crate::util::{self, g};
use std::collections::HashMap;
use std::fmt::Write;
use std::path::Path;

type Ob<'a> = (i64, usize, &'a str, &'a str);
type Fr<'a> = (&'a str, Vec<&'a str>, Vec<Ob<'a>>);

fn parse<'a>(path: &Path, text: &'a str) -> Result<(Vec<&'a str>, Vec<Fr<'a>>), String> {
    let l: Vec<&str> = text.split('\n').collect();
    let (mut head, mut frames) = (Vec::new(), Vec::new());
    let mut i = 0;
    let bad = || format!("{}: malformed track file", path.display());
    while i < l.len() {
        if l[i].starts_with("F ") {
            let p: Vec<&str> = l[i].split_whitespace().collect();
            if p.len() != 4 {
                return Err(bad());
            }
            let ni: usize = p[2].parse().map_err(|_| bad())?;
            let no: usize = p[3].parse().map_err(|_| bad())?;
            let mut ob = Vec::with_capacity(no);
            for r in l.iter().skip(i + 1 + ni).take(no) {
                let q: Vec<&str> = r.split_whitespace().collect();
                if q.len() < 3 {
                    return Err(bad());
                }
                let c = if q.len() == 4 { q[1].parse().map_err(|_| bad())? } else { 0 };
                ob.push((q[0].parse().map_err(|_| bad())?, c, q[q.len() - 2], q[q.len() - 1]));
            }
            let imu = l.iter().skip(i + 1).take(ni).copied().collect();
            frames.push((p[1], imu, ob));
            i += 1 + ni + no;
        } else {
            if !l[i].trim().is_empty() {
                head.push(l[i]);
            }
            i += 1;
        }
    }
    Ok((head, frames))
}

/// lamaria_merge.py: the track files of camera 0 and camera 1 (each with the matches of its points in the other
/// camera) -> one two-camera file. Camera indices of file b swapped, its ids shifted by 10^6. Returns the summary.
pub fn merge(f0: &Path, f1: &Path, out: &Path, noshared: bool) -> Result<String, String> {
    const OFF: i64 = 1000000;
    let rd = |p: &Path| std::fs::read_to_string(p).map_err(|e| format!("{}: {}", p.display(), e));
    let (text0, text1) = (rd(f0)?, rd(f1)?);
    let (h0, fr0) = parse(f0, &text0)?;
    let (h1, fr1) = parse(f1, &text1)?;
    let e1 = h1.iter().find(|l| l.starts_with("E ")).ok_or("second file has no E line")?;
    let t1: HashMap<&str, &Vec<Ob>> = fr1.iter().map(|f| (f.0, &f.2)).collect();
    let mut n = [0u64; 4];
    let mut o = String::with_capacity(text0.len() + text1.len());
    o.push_str(&h0.iter().filter(|l| !l.starts_with("E1 ") && !l.starts_with("C ")).copied().collect::<Vec<_>>().join("\n"));
    o.push_str("\nE1 ");
    o.push_str(&e1[2..]);
    o.push_str("\nC 2\n");
    let empty = Vec::new();
    for (t, imu, ob) in &fr0 {
        let ob1 = t1.get(t).copied().unwrap_or(&empty);
        let keep = |x: &&Ob| !noshared || x.1 == 0;
        let (na, nb) = (ob.iter().filter(keep).count(), ob1.iter().filter(keep).count());
        let (a, b) = (ob.iter().filter(keep), ob1.iter().filter(keep));
        writeln!(o, "F {} {} {}", t, imu.len(), na + nb).unwrap();
        for l in imu {
            o.push_str(l);
            o.push('\n');
        }
        for (i, c, u, v) in a {
            writeln!(o, "{} {} {} {}", i, c, u, v).unwrap();
            n[*c] += 1;
        }
        for (i, c, u, v) in b {
            writeln!(o, "{} {} {} {}", i + OFF, 1 - c, u, v).unwrap();
            n[2 + c] += 1;
        }
    }
    std::fs::write(out, o).map_err(|e| format!("{}: {}", out.display(), e))?;
    let k = fr0.len().max(1) as f64;
    Ok(format!(
        "{} frames; per frame: camera-0 points {:.0} (also seen by camera 1: {:.0}), camera-1 points {:.0} (also seen by camera 0: {:.0})",
        fr0.len(),
        n[0] as f64 / k,
        n[1] as f64 / k,
        n[2] as f64 / k,
        n[3] as f64 / k
    ))
}

type M3 = [[f64; 3]; 3];

fn mm(a: &M3, b: &M3) -> M3 {
    crate::cam::mat3_mul(a, b)
}

fn expm(w: [f64; 3]) -> M3 {
    let th = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
    let k = [[0.0, -w[2], w[1]], [w[2], 0.0, -w[0]], [-w[1], w[0], 0.0]];
    let mut r = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    if th < 1e-9 {
        for i in 0..3 {
            for j in 0..3 {
                r[i][j] += k[i][j];
            }
        }
        return r;
    }
    let kk = mm(&k, &k);
    let (a, b) = (th.sin() / th, (1.0 - th.cos()) / (th * th));
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = r[i][j] + a * k[i][j] + b * kk[i][j];
        }
    }
    r
}

/// init_att.py: the initial attitude (quaternion of the 'I' line) from the accelerometer samples of
/// [start - before, start + after], each rotated into the body frame of the start with the integrated gyro.
pub fn init_att(raw: &Path, src: &Path, dst: &Path, before: f64, after: f64) -> Result<String, String> {
    let imu = util::read_imu(&raw.join("imu0/data.csv"))?;
    let t = &imu.t;
    let text = std::fs::read_to_string(src).map_err(|e| format!("{}: {}", src.display(), e))?;
    // the I line and the first F line (both in the first lines of the file)
    let (mut i_at, mut f_line) = (None, None);
    let mut pos = 0;
    for l in text.split('\n') {
        if i_at.is_none() && l.starts_with("I ") {
            i_at = Some((pos, pos + l.len()));
        }
        if l.starts_with("F ") {
            f_line = Some(l);
            break;
        }
        pos += l.len() + 1;
    }
    let (i0, i1) = i_at.ok_or("no I line before the first frame")?;
    let t0: f64 = f_line.ok_or("no frame")?.split_whitespace().nth(1).ok_or("bad F line")?.parse().map_err(|_| "bad F line")?;
    let k0 = util::lower_bound(t, t0);
    let lo = util::lower_bound(t, t0 - before);
    let hi = util::lower_bound(t, t0 + after);
    let id: M3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let ac = |k: usize| [imu.d[k][3], imu.d[k][4], imu.d[k][5]];
    let mut acc: Vec<[f64; 3]> = Vec::new();
    let mut r = id; // body(t) -> body(t0), forward in time
    for k in k0..hi {
        acc.push(crate::cam::mat3_vec(&r, &ac(k)));
        let dt = t[(k + 1).min(t.len() - 1)] - t[k];
        r = mm(&r, &expm([imu.d[k][0] * dt, imu.d[k][1] * dt, imu.d[k][2] * dt]));
    }
    r = id;
    for k in (lo..k0).rev() {
        let dt = t[k + 1] - t[k];
        r = mm(&r, &expm([-imu.d[k][0] * dt, -imu.d[k][1] * dt, -imu.d[k][2] * dt]));
        acc.push(crate::cam::mat3_vec(&r, &ac(k)));
    }
    if acc.is_empty() {
        return Err("no IMU samples around the start".into());
    }
    let mut s = [0f64; 3];
    for a in &acc {
        for c in 0..3 {
            s[c] += a[c];
        }
    }
    let n = acc.len() as f64;
    let am = [s[0] / n, s[1] / n, s[2] / n];
    let (q, zb) = att_from_acc(am);
    let mut f: Vec<String> = text[i0..i1].split_whitespace().map(|s| s.to_string()).collect();
    if f.len() < 8 {
        return Err("bad I line".into());
    }
    let qo: Vec<f64> = f[4..8].iter().map(|v| v.parse().unwrap_or(0.0)).collect();
    let qn = (qo[0] * qo[0] + qo[1] * qo[1] + qo[2] * qo[2] + qo[3] * qo[3]).sqrt();
    let (w_, x_, y_, z_) = (qo[0] / qn, qo[1] / qn, qo[2] / qn, qo[3] / qn);
    let zo = [2.0 * (x_ * z_ - w_ * y_), 2.0 * (y_ * z_ + w_ * x_), 1.0 - 2.0 * (x_ * x_ + y_ * y_)];
    let ang = (zo[0] * zb[0] + zo[1] * zb[1] + zo[2] * zb[2]).clamp(-1.0, 1.0).acos().to_degrees();
    for c in 0..4 {
        f[4 + c] = g(q[c], 12);
    }
    let mut o = String::with_capacity(text.len() + 64);
    o.push_str(&text[..i0]);
    o.push_str(&f.join(" "));
    o.push_str(&text[i1..]);
    std::fs::write(dst, o).map_err(|e| format!("{}: {}", dst.display(), e))?;
    Ok(format!(
        "{}: {} samples over {:+.2} .. {:+.2} s, mean specific force {:.3} m/s2, tilt changed by {:.1} deg",
        dst.display(),
        acc.len(),
        t[lo] - t0,
        t[hi - 1] - t0,
        (am[0] * am[0] + am[1] * am[1] + am[2] * am[2]).sqrt(),
        ang
    ))
}
