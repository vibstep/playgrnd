//! The camera models of the tracker (the third, radial-tangential, is not a port: see `radtan_unproj`). The two
//! first, ported from klt_frontend.py operation by operation (the track files hold
//! the undistorted normalized coordinates, so these decide the written numbers): Project Aria's
//! FisheyeRadTanThinPrism (6 radial, 2 tangential, 4 thin-prism coefficients) and Kannala-Brandt as
//! cv::fisheye::undistortPoints inverts it.

pub type M3 = [[f64; 3]; 3];

#[derive(Clone, Copy, PartialEq)]
pub enum Model {
    Aria,
    Kb,
    /// pinhole with radial-tangential distortion (k1 k2 p1 p2 and, when given, k3; EuRoC's sensor.yaml)
    RadTan,
}

#[derive(Clone)]
pub struct Cam {
    pub model: Model,
    pub fu: f64,
    pub fv: f64,
    pub cu: f64,
    pub cv: f64,
    pub d: Vec<f64>,
}

#[inline]
fn pw(t2: f64, n: i32) -> f64 {
    // numpy: t2 ** 1 is a copy, t2 ** 2 a square, higher powers pow()
    match n {
        1 => t2,
        2 => t2 * t2,
        _ => t2.powf(n as f64),
    }
}

impl Cam {
    /// tangential + thin-prism part: undistorted fisheye point -> distorted, with the Jacobian
    fn aria_dist(&self, x: f64, y: f64) -> ([f64; 2], [f64; 4]) {
        let d = &self.d;
        let (p0, p1, s0, s1, s2, s3) = (d[6], d[7], d[8], d[9], d[10], d[11]);
        let r2 = x * x + y * y;
        let r4 = r2 * r2;
        let tp = 2.0 * (x * p0 + y * p1);
        let u = [x + tp * x + r2 * p0 + s0 * r2 + s1 * r4, y + tp * y + r2 * p1 + s2 * r2 + s3 * r4];
        let j00 = 1.0 + tp + 2.0 * p0 * x + 2.0 * x * (p0 + s0 + 2.0 * s1 * r2);
        let j01 = 2.0 * p1 * x + 2.0 * y * (p0 + s0 + 2.0 * s1 * r2);
        let j10 = 2.0 * p0 * y + 2.0 * x * (p1 + s2 + 2.0 * s3 * r2);
        let j11 = 1.0 + tp + 2.0 * p1 * y + 2.0 * y * (p1 + s2 + 2.0 * s3 * r2);
        (u, [j00, j01, j10, j11])
    }

    /// ray -> pixel (Aria)
    pub fn aria_proj(&self, q: [f64; 3]) -> [f64; 2] {
        let d = &self.d;
        let r = q[0].hypot(q[1]);
        let th = r.atan2(q[2]);
        let t2 = th * th;
        let mut s = 0.0;
        for i in 0..6 {
            s += d[i] * pw(t2, i as i32 + 1);
        }
        let a = 1.0 + s;
        let sc = if r > 1e-12 { th * a / r.max(1e-12) } else { 0.0 };
        let (u, _) = self.aria_dist(q[0] * sc, q[1] * sc);
        [self.fu * u[0] + self.cu, self.fv * u[1] + self.cv]
    }

    /// pixel -> normalized coordinates (x/z, y/z) (Aria)
    pub fn aria_unproj(&self, p: [f64; 2]) -> [f64; 2] {
        let d = &self.d;
        let u = [(p[0] - self.cu) / self.fu, (p[1] - self.cv) / self.fv];
        let mut xr = u;
        for _ in 0..12 {
            let (e, j) = self.aria_dist(xr[0], xr[1]);
            let e = [e[0] - u[0], e[1] - u[1]];
            let det = j[0] * j[3] - j[1] * j[2];
            xr[0] -= (j[3] * e[0] - j[1] * e[1]) / det;
            xr[1] -= (j[0] * e[1] - j[2] * e[0]) / det;
        }
        let rd = (xr[0] * xr[0] + xr[1] * xr[1]).sqrt();
        let mut th = rd;
        for _ in 0..12 {
            let t2 = th * th;
            let (mut s, mut ds) = (0.0, 0.0);
            for i in 0..6 {
                let pwr = pw(t2, i as i32 + 1);
                s += d[i] * pwr;
                ds += ((2 * i + 3) as f64 * d[i]) * pwr;
            }
            let f = th * (1.0 + s) - rd;
            let df = 1.0 + ds;
            th -= f / df;
        }
        let th = if th > 1.5 { 1.5 } else { th }; // np.minimum: a NaN stays a NaN
        let k = th.tan() / if rd > 1e-12 { rd } else { 1e-12 };
        [xr[0] * k, xr[1] * k]
    }

    /// cv::fisheye::undistortPoints(p, K, D[:4]) (Newton, at most 10 steps, 1e-8)
    pub fn kb_unproj(&self, p: [f64; 2]) -> [f64; 2] {
        let k = &self.d;
        let pw_ = [(p[0] - self.cu) / self.fu, (p[1] - self.cv) / self.fv];
        let mut theta_d = (pw_[0] * pw_[0] + pw_[1] * pw_[1]).sqrt();
        let hp = std::f64::consts::FRAC_PI_2;
        theta_d = theta_d.max(-hp).min(hp);
        let mut converged = false;
        let mut theta = theta_d;
        let mut scale = 0.0;
        if theta_d.abs() > 1e-8 {
            for _ in 0..10 {
                let t2 = theta * theta;
                let t4 = t2 * t2;
                let t6 = t4 * t2;
                let t8 = t6 * t2;
                let (k0, k1, k2, k3) = (k[0] * t2, k[1] * t4, k[2] * t6, k[3] * t8);
                let fix = (theta * (1.0 + k0 + k1 + k2 + k3) - theta_d) / (1.0 + 3.0 * k0 + 5.0 * k1 + 7.0 * k2 + 9.0 * k3);
                theta -= fix;
                if fix.abs() < 1e-8 {
                    converged = true;
                    break;
                }
            }
            scale = theta.tan() / theta_d;
        } else {
            converged = true;
        }
        let flipped = (theta_d < 0.0 && theta > 0.0) || (theta_d > 0.0 && theta < 0.0);
        if converged && !flipped {
            [pw_[0] * scale, pw_[1] * scale]
        } else {
            [-1000000.0, -1000000.0]
        }
    }

    /// the normalized image point of a pixel of the radial-tangential model (Newton on the two equations)
    pub fn radtan_unproj(&self, p: [f64; 2]) -> [f64; 2] {
        let (k1, k2, p1, p2, k3) = (self.d[0], self.d[1], self.d[2], self.d[3], self.d.get(4).copied().unwrap_or(0.0));
        let (xd, yd) = ((p[0] - self.cu) / self.fu, (p[1] - self.cv) / self.fv);
        let (mut x, mut y) = (xd, yd);
        for _ in 0..30 {
            let r2 = x * x + y * y;
            let cd = 1.0 + r2 * (k1 + r2 * (k2 + k3 * r2));
            let ex = x * cd + 2.0 * p1 * x * y + p2 * (r2 + 2.0 * x * x) - xd;
            let ey = y * cd + p1 * (r2 + 2.0 * y * y) + 2.0 * p2 * x * y - yd;
            let dcd = 2.0 * (k1 + r2 * (2.0 * k2 + 3.0 * k3 * r2));
            let j00 = cd + x * x * dcd + 2.0 * p1 * y + 6.0 * p2 * x;
            let j01 = x * y * dcd + 2.0 * p1 * x + 2.0 * p2 * y;
            let j11 = cd + y * y * dcd + 6.0 * p1 * y + 2.0 * p2 * x;
            let det = j00 * j11 - j01 * j01;
            if !(det.abs() > 1e-12) {
                return [-1000000.0, -1000000.0];
            }
            x -= (j11 * ex - j01 * ey) / det;
            y -= (-j01 * ex + j00 * ey) / det;
            if ex * ex + ey * ey < 1e-24 {
                break;
            }
        }
        [x, y]
    }

    pub fn undist(&self, p: [f64; 2]) -> [f64; 2] {
        match self.model {
            Model::Aria => self.aria_unproj(p),
            Model::Kb => self.kb_unproj(p),
            Model::RadTan => self.radtan_unproj(p),
        }
    }
}

// ---- small linear algebra

pub fn mat3_mul(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}

pub fn mat3_vec(a: &M3, v: &[f64; 3]) -> [f64; 3] {
    [
        a[0][0] * v[0] + a[0][1] * v[1] + a[0][2] * v[2],
        a[1][0] * v[0] + a[1][1] * v[1] + a[1][2] * v[2],
        a[2][0] * v[0] + a[2][1] * v[1] + a[2][2] * v[2],
    ]
}

pub type M4 = [[f64; 4]; 4];

pub fn mat4_mul(a: &M4, b: &M4) -> M4 {
    let mut c = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let mut s = 0.0;
            for k in 0..4 {
                s += a[i][k] * b[k][j];
            }
            c[i][j] = s;
        }
    }
    c
}

/// Inverse by LU with partial pivoting (the steps of LAPACK's getrf / getrs, as numpy.linalg.inv).
pub fn mat4_inv(a: &M4) -> M4 {
    let n = 4;
    let mut lu = *a;
    let mut piv = [0usize; 4];
    for j in 0..n {
        let mut p = j;
        for i in j + 1..n {
            if lu[i][j].abs() > lu[p][j].abs() {
                p = i;
            }
        }
        piv[j] = p;
        lu.swap(j, p);
        let r = 1.0 / lu[j][j];
        for i in j + 1..n {
            lu[i][j] *= r;
        }
        for i in j + 1..n {
            for k in j + 1..n {
                lu[i][k] -= lu[i][j] * lu[j][k];
            }
        }
    }
    let mut inv = [[0.0; 4]; 4];
    for c in 0..n {
        let mut b = [0.0; 4];
        b[c] = 1.0;
        for j in 0..n {
            b.swap(j, piv[j]);
        }
        for i in 0..n {
            for k in 0..i {
                b[i] -= lu[i][k] * b[k];
            }
        }
        for i in (0..n).rev() {
            for k in i + 1..n {
                b[i] -= lu[i][k] * b[k];
            }
            b[i] /= lu[i][i];
        }
        for i in 0..n {
            inv[i][c] = b[i];
        }
    }
    inv
}
