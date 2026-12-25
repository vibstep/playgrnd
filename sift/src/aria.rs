//! The fisheye model of the Aria grey cameras (polynomial in the angle, tangential and thin-prism terms), pixel to
//! unit ray, from the calibration text the estimator's front end reads (PHCAL with PHARIA=1: per camera
//! `fx fy cx cy k0..k5 p0 p1 s0..s3`). For the tool and the tests; inside the estimator the rays come from the
//! front end's own model (the same formulas).

#[derive(Clone, Copy, Debug, Default)]
pub struct AriaCam {
    pub fx: f64,
    pub fy: f64,
    pub cx: f64,
    pub cy: f64,
    pub k: [f64; 6],
    pub p: [f64; 2],
    pub s: [f64; 4],
}

impl AriaCam {
    fn dist(&self, th: f64) -> f64 {
        let t2 = th * th;
        let mut pw = t2;
        let mut sum = 1.0;
        for k in self.k {
            sum += k * pw;
            pw *= t2;
        }
        th * sum
    }
    /// the unit ray of a pixel (first pixel centre at 0, 0)
    pub fn unproject(&self, u: f64, v: f64) -> [f64; 3] {
        let (x0, y0) = ((u - self.cx) / self.fx, (v - self.cy) / self.fy);
        let (p, s) = (&self.p, &self.s);
        let (mut a, mut b) = (x0, y0);
        for _ in 0..20 {
            let r2 = a * a + b * b;
            let na = x0 - ((2.0 * a * a + r2) * p[0] + 2.0 * a * b * p[1] + s[0] * r2 + s[1] * r2 * r2);
            let nb = y0 - ((2.0 * b * b + r2) * p[1] + 2.0 * a * b * p[0] + s[2] * r2 + s[3] * r2 * r2);
            a = na;
            b = nb;
        }
        let td = a.hypot(b);
        if td < 1e-12 {
            return [0.0, 0.0, 1.0];
        }
        // the angle whose distorted radius is td: bisection on the rising part of the polynomial
        let mut hi = 0.0f64;
        while hi < 3.0 && self.dist(hi + 0.05) > self.dist(hi) && self.dist(hi) < td {
            hi += 0.05;
        }
        let mut lo = (hi - 0.05).max(0.0);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if self.dist(m) < td {
                lo = m;
            } else {
                hi = m;
            }
        }
        let th = 0.5 * (lo + hi);
        let sc = th.sin() / td;
        [sc * a, sc * b, th.cos()]
    }
    /// the pixel of a ray (for the tests)
    pub fn project(&self, r: &[f64; 3]) -> [f64; 2] {
        let n = (r[0] * r[0] + r[1] * r[1]).sqrt();
        let th = n.atan2(r[2]);
        let td = self.dist(th);
        let (a, b) = if n > 1e-12 { (td * r[0] / n, td * r[1] / n) } else { (0.0, 0.0) };
        let r2 = a * a + b * b;
        let (p, s) = (&self.p, &self.s);
        let x = a + (2.0 * a * a + r2) * p[0] + 2.0 * a * b * p[1] + s[0] * r2 + s[1] * r2 * r2;
        let y = b + (2.0 * b * b + r2) * p[1] + 2.0 * a * b * p[0] + s[2] * r2 + s[3] * r2 * r2;
        [self.fx * x + self.cx, self.fy * y + self.cy]
    }
}

/// the two cameras of a calibration text (32 numbers)
pub fn parse_cal(txt: &str) -> Option<[AriaCam; 2]> {
    let v: Vec<f64> = txt.split_ascii_whitespace().filter_map(|t| t.parse::<f64>().ok()).collect();
    if v.len() < 32 {
        return None;
    }
    let one = |q: &[f64]| AriaCam { fx: q[0], fy: q[1], cx: q[2], cy: q[3], k: [q[4], q[5], q[6], q[7], q[8], q[9]], p: [q[10], q[11]], s: [q[12], q[13], q[14], q[15]] };
    Some([one(&v[..16]), one(&v[16..32])])
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pixel_ray_pixel() {
        let txt = "241.6 241.6 322.9 240.4 -0.0248 0.0963 -0.0633 0.0062 0.0035 -0.00073 0.0009 0.00036 -0.0014 -0.0001 -0.00046 -0.0001 \
                   241.3 241.3 321.6 239.6 -0.0254 0.0965 -0.0640 0.0062 0.0037 -0.0008 0.0017 -0.001 -0.0026 0.00005 0.0014 -0.00008";
        let c = parse_cal(txt).unwrap();
        for cam in c {
            for (u, v) in [(322.9, 240.4), (100.0, 50.0), (600.0, 400.0), (60.0, 430.0)] {
                let r = cam.unproject(u, v);
                assert!((r[0] * r[0] + r[1] * r[1] + r[2] * r[2] - 1.0).abs() < 1e-12);
                let p = cam.project(&r);
                assert!((p[0] - u).abs() < 1e-6 && (p[1] - v).abs() < 1e-6, "{} {} -> {} {}", u, v, p[0], p[1]);
            }
        }
        assert!(parse_cal("1 2 3").is_none());
    }
}
