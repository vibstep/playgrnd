//! (INGLOG8=<file>) the binary log of what enters the dense block other than the visual rows (those: INGLOG6,
//! photo/mod.rs): the frozen inertial rows, the calibration steps (walk, release of the safe start), the dense block
//! at the start (the priors) and every elimination of dense scalars with its coupled points. For the VI-BA comparison's
//! reconstruction of the filter's system (2026-12-12). Writing it changes nothing in the estimate.
//!
//! Little-endian. Every record: u32 "IN8R" (0x52384e49), u32 kind, u32 payload bytes, payload. Every f64 a double
//! whatever `Real` is. A Nav is 21 f64: p (3), v (3), ba (3), bg (3), R (9, row-major; world from body).
//!   kind 5 names    (once, first) u32 n, n x [u32 length, bytes]: the names of the calibration columns 0..n_cal
//!   kind 3 snapshot (once, right before the first inertial or point rows enter): the dense block as it stands then
//!                   (the priors: calibration, the safe start's hold, the first frame's prior). Every record before it
//!                   in the file is contained in it; i32 newest frame id, k, n_cal, n_hc, n_lat, nf; nf x [i32 frame
//!                   id, i32 column]; f64 rx (k x k, row-major), dx (k), dense_delta (k: value - linearization point
//!                   of every dense column at the snapshot). Rows: rx dev - dx (dev = dense_delta at any state).
//!   kind 1 inertial (`ingest_imu`, slide.rs) i32 frame a id, frame b id, newest frame id, nic (IMU calibration
//!                   columns), nsamp (samples of the factor), column of a, column of b, 0; f64 t_a, t_b, sum of the
//!                   samples' dt; Nav a now, a lin, b now, b lin; r now (15, whitened: linv boxminus(x_b,
//!                   predict(x_a))), r at the linearization points (15, same calibration), rhs entered (15); Ja (15x15),
//!                   Jb (15x15) (whitened, at the linearization points with FEJIMU), linv (15x15); nic x [u32 dense
//!                   column, u32 index q], Jc (15 x nic, row-major), dev of those columns (nic).
//!                   The rows entered: [Ja | Jb | Jc] dev - rhs, dev = (boxminus(x_a, lin_a), boxminus(x_b, lin_b),
//!                   calibration deviations); rhs = Ja dev_a,now + Jb dev_b,now - r + Jc dev_c,now.
//!   kind 2 cal step (`cal_walk`, `cal_inflate`; only after the snapshot) i32 newest frame id, sub (0 walk, 1
//!                   release), nc, 0; f64 dt; W (nc x nc, row-major): the rows W (c' - c), rhs 0, appended to the
//!                   block with c' the new copy, then c eliminated (exact); dense_delta of the calibration columns
//!                   (nc) at the step.
//!   kind 4 elim     (`elim_scalars`, `elim_block_known`, `elim_free`) i32 newest frame id, kind (0 non-keyframe /
//!                   1 keyframe, latents, keyrig; as the caller's), ne, POL, path (0 elim_scalars, 1 known, 2 free),
//!                   0; ne x [i32 frame id (-1 latent, -2 keyrig, -3 calibration, -4 other), i32 component or
//!                   column within its group, u32 dense column, u32 coupled points, f64 sum over points of |column|^2
//!                   (the points' rows on it), f64 |rx column|^2 (the dense block's rows on it), f64 rhs part]
use crate::brk::Brk;
use crate::nav::Nav;
use std::io::Write;

static LOG8: std::sync::Mutex<Option<std::io::BufWriter<std::fs::File>>> = std::sync::Mutex::new(None);
static ON8: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
static SNAP8: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
const MAGIC: u32 = 0x5238_4e49;

pub fn on() -> bool {
    ON8.load(std::sync::atomic::Ordering::Relaxed)
}
fn snapped() -> bool {
    SNAP8.load(std::sync::atomic::Ordering::Relaxed)
}
/// (photo_setup) the file is opened once
pub fn start(path: &str) {
    let mut g = LOG8.lock().unwrap();
    if g.is_none() {
        match std::fs::File::create(path) {
            Ok(f) => {
                *g = Some(std::io::BufWriter::with_capacity(1 << 20, f));
                ON8.store(true, std::sync::atomic::Ordering::Relaxed);
            }
            Err(err) => eprintln!("INGLOG8: cannot create {}: {}", path, err),
        }
    }
}
pub fn flush() {
    if let Some(w) = LOG8.lock().unwrap().as_mut() {
        let _ = w.flush();
    }
}
#[derive(Default)]
struct Rec {
    b: Vec<u8>,
}
impl Rec {
    fn i(&mut self, v: i32) {
        self.b.extend_from_slice(&v.to_le_bytes());
    }
    fn u(&mut self, v: u32) {
        self.b.extend_from_slice(&v.to_le_bytes());
    }
    fn f(&mut self, v: f64) {
        self.b.extend_from_slice(&v.to_le_bytes());
    }
    fn nav(&mut self, x: &Nav) {
        for v in [&x.p, &x.v, &x.ba, &x.bg] {
            for i in 0..3 {
                self.f(v[i] as f64);
            }
        }
        for i in 0..3 {
            for j in 0..3 {
                self.f(x.r[(i, j)] as f64);
            }
        }
    }
    fn send(self, kind: u32) {
        if let Some(w) = LOG8.lock().unwrap().as_mut() {
            let _ = w.write_all(&MAGIC.to_le_bytes());
            let _ = w.write_all(&kind.to_le_bytes());
            let _ = w.write_all(&(self.b.len() as u32).to_le_bytes());
            let _ = w.write_all(&self.b);
        }
    }
}

impl Brk {
    fn newest_id(&self) -> i32 {
        self.w.fr.back().map(|f| f.id).unwrap_or(-1)
    }
    /// (before the first inertial or point rows) the names and the dense block as it stands: once
    pub fn ing8_snapshot(&self) {
        if !on() || snapped() {
            return;
        }
        SNAP8.store(true, std::sync::atomic::Ordering::Relaxed);
        let mut r = Rec::default();
        let nc = self.w.n_cal;
        r.u(nc as u32);
        for j in 0..nc {
            let s = self.w.x.names.get(j).cloned().unwrap_or_else(|| format!("c{}", j));
            r.u(s.len() as u32);
            r.b.extend_from_slice(s.as_bytes());
        }
        r.send(5);
        let k = self.w.k;
        let mut r = Rec::default();
        let blk: Vec<(i32, usize)> = self.w.fr.iter().filter(|f| f.blk).map(|f| (f.id, f.col)).collect();
        for v in [self.newest_id(), k as i32, nc as i32, self.w.n_hc as i32, self.w.n_lat as i32, blk.len() as i32] {
            r.i(v);
        }
        for (id, c) in &blk {
            r.i(*id);
            r.i(*c as i32);
        }
        for i in 0..k {
            for j in 0..k {
                r.f(if i < self.rx.nrows() && j < self.rx.ncols() { self.rx[(i, j)] as f64 } else { 0.0 });
            }
        }
        for i in 0..k {
            r.f(if i < self.dx.nrows() { self.dx[i] as f64 } else { 0.0 });
        }
        let dl = self.w.dense_delta();
        for i in 0..k {
            r.f(dl[i] as f64);
        }
        r.send(3);
    }
    /// (ingest_imu) the frozen inertial rows
    #[allow(clippy::too_many_arguments)]
    pub fn ing8_imu(&self, gi: usize, hi: usize, r_now: &crate::mat::V15, r_lin: &crate::mat::V15, rhs: &crate::mat::V15, jl: &crate::mat::M15, jr: &crate::mat::M15, jc: &crate::calx::MIC) {
        self.ing8_snapshot();
        let (g, h) = (&self.w.fr[gi], &self.w.fr[hi]);
        let ic = &self.w.x.icols;
        let mut r = Rec::default();
        let dts: f64 = h.imu.iter().map(|s| s.dt).sum();
        for v in [g.id, h.id, self.newest_id(), ic.len() as i32, h.imu.len() as i32, g.col as i32, h.col as i32, 0] {
            r.i(v);
        }
        r.f(g.t);
        r.f(h.t);
        r.f(dts);
        for x in [&g.x, &g.lin, &h.x, &h.lin] {
            r.nav(x);
        }
        for v in [r_now, r_lin, rhs] {
            for i in 0..15 {
                r.f(v[i] as f64);
            }
        }
        for m in [jl, jr, &h.linv] {
            for i in 0..15 {
                for j in 0..15 {
                    r.f(m[(i, j)] as f64);
                }
            }
        }
        for &(col, q) in ic {
            r.u(col as u32);
            r.u(q as u32);
        }
        for i in 0..15 {
            for &(_, q) in ic {
                r.f(jc[(i, q)] as f64);
            }
        }
        for &(col, q) in ic {
            r.f(self.w.x.dev_imu(col, q) as f64);
        }
        r.send(1);
    }
    /// (cal_walk, cal_inflate) the step's rows W (c' - c)
    pub fn ing8_cal(&self, sub: u32, dt: f64, w: &crate::mat::M) {
        if !on() || !snapped() {
            return;
        }
        let nc = self.w.n_cal;
        let mut r = Rec::default();
        for v in [self.newest_id(), sub as i32, nc as i32, 0] {
            r.i(v);
        }
        r.f(dt);
        for i in 0..nc {
            for j in 0..nc {
                r.f(w[(i, j)] as f64);
            }
        }
        let dl = self.w.dense_delta();
        for i in 0..nc {
            r.f(dl[i] as f64);
        }
        r.send(2);
    }
    /// (before an elimination) the eliminated dense columns, their coupled points and the dense block's part on them
    pub fn ing8_elim(&self, ecols: &[usize], kind: usize, path: u32) {
        if !on() || !snapped() {
            return;
        }
        let (k, ld) = (self.w.k, self.w.ld);
        let (nc, nh, nl) = (self.w.n_cal, self.w.n_hc, self.w.n_lat);
        let mut r = Rec::default();
        for v in [self.newest_id(), kind as i32, ecols.len() as i32, self.w.cfg.pol, path as i32, 0] {
            r.i(v);
        }
        for &c in ecols {
            let (who, comp) = if c < nc {
                (-3, c as i32)
            } else if c < nc + nh {
                (-2, (c - nc) as i32)
            } else if c < nc + nh + nl {
                (-1, (c - nc - nh) as i32)
            } else if let Some(f) = self.w.fr.iter().find(|f| f.blk && c >= f.col && c < f.col + 15) {
                (f.id, (c - f.col) as i32)
            } else {
                (-4, c as i32)
            };
            let (mut n, mut s) = (0u32, 0.0f64);
            for p in self.pt.values() {
                let m = p.a.nrows();
                if m == 0 || ld + c >= p.a.ncols() {
                    continue;
                }
                let cs = &p.a.as_slice()[(ld + c) * m..(ld + c + 1) * m];
                let q: f64 = cs.iter().map(|&x| (x as f64) * (x as f64)).sum();
                if q > 0.0 {
                    n += 1;
                    s += q;
                }
            }
            let mut dn = 0.0f64;
            if c < k && c < self.rx.ncols() {
                for i in 0..self.rx.nrows() {
                    dn += (self.rx[(i, c)] as f64).powi(2);
                }
            }
            r.i(who);
            r.i(comp);
            r.u(c as u32);
            r.u(n);
            r.f(s);
            r.f(dn);
            r.f(if c < self.dx.nrows() { self.dx[c] as f64 } else { 0.0 });
        }
        r.send(4);
    }
}
