//! The parts of numpy (and of the OpenBLAS kernels behind it) that eval_traj.py and rpetime.py rely on, with the same
//! order of the floating-point operations, so that the printed digits are those of the Python tools:
//! text loading, sums (sequential along axis 0, pairwise for one-dimensional reductions), interpolation, the small
//! matrix products, and the number formats of Python.

use std::sync::OnceLock;

/// A table read by `loadtxt`, row-major.
pub struct Table {
    pub rows: usize,
    pub cols: usize,
    pub v: Vec<f64>,
}

impl Table {
    #[inline]
    pub fn at(&self, r: usize, c: usize) -> f64 {
        self.v[r * self.cols + c]
    }
    /// numpy.loadtxt returns a two-dimensional array only with at least two rows and two columns.
    pub fn two_dim(&self) -> bool {
        self.rows >= 2 && self.cols >= 2
    }
    pub fn col(&self, c: usize) -> Vec<f64> {
        (0..self.rows).map(|r| self.at(r, c)).collect()
    }
}

/// The text of the file, or the last line of the Python error.
pub fn read_text(path: &str) -> Result<String, String> {
    match std::fs::read(path) {
        Ok(b) => Ok(String::from_utf8_lossy(&b).into_owned()),
        Err(_) => Err(format!("FileNotFoundError: {path} not found.")),
    }
}

/// numpy.loadtxt(path, comments='#', delimiter=',' or whitespace). Errors carry the last line of the Python traceback.
pub fn loadtxt(path: &str, comma: bool) -> Result<Table, String> {
    let bytes = std::fs::read(path).map_err(|_| format!("FileNotFoundError: {path} not found."))?;
    let mut t = Table { rows: 0, cols: 0, v: Vec::with_capacity(bytes.len() / 10) };
    let mut toks: Vec<&[u8]> = Vec::new();
    for raw in bytes.split(|&b| b == b'\n' || b == b'\r') {
        let line = match raw.iter().position(|&b| b == b'#') {
            Some(k) => &raw[..k],
            None => raw,
        };
        toks.clear();
        if comma {
            if line.is_empty() {
                continue;
            }
            toks.extend(line.split(|&b| b == b','));
        } else {
            toks.extend(line.split(|b| b.is_ascii_whitespace()).filter(|s| !s.is_empty()));
            if toks.is_empty() {
                continue;
            }
        }
        if t.rows == 0 {
            t.cols = toks.len();
        } else if toks.len() != t.cols {
            return Err(format!(
                "ValueError: the number of columns changed from {} to {} at row {}; use `usecols` to select a subset and avoid this error",
                t.cols,
                toks.len(),
                t.rows + 1
            ));
        }
        for (c, tok) in toks.iter().enumerate() {
            match std::str::from_utf8(tok.trim_ascii()).ok().and_then(|s| s.parse::<f64>().ok()) {
                Some(x) => t.v.push(x),
                None => {
                    return Err(format!(
                        "ValueError: could not convert string '{}' to float64 at row {}, column {}.",
                        String::from_utf8_lossy(tok),
                        t.rows,
                        c + 1
                    ))
                }
            }
        }
        t.rows += 1;
    }
    Ok(t)
}

/// Plain sequential sum (numpy reductions along the first axis of a C-ordered array, and short sums).
pub fn seq_sum(a: impl Iterator<Item = f64>) -> f64 {
    let mut s = 0.0;
    for x in a {
        s += x;
    }
    s
}

/// numpy's pairwise summation (reductions of a one-dimensional array): blocks of at most 128 terms summed with 8
/// accumulators, halves split at multiples of 8.
pub fn pairwise_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut s = 0.0;
        for &x in a {
            s += x;
        }
        s
    } else if n <= 128 {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - (n % 8) {
            for k in 0..8 {
                r[k] += a[i + k];
            }
            i += 8;
        }
        let mut s = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            s += a[i];
            i += 1;
        }
        s
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise_sum(&a[..n2]) + pairwise_sum(&a[n2..])
    }
}

pub fn pairwise_mean(a: &[f64]) -> f64 {
    pairwise_sum(a) / a.len() as f64
}

/// numpy.searchsorted(xp, x) (side left): the first index with xp[i] >= x; NaN sorts last.
pub fn searchsorted(xp: &[f64], x: f64) -> usize {
    if x.is_nan() {
        return xp.len();
    }
    xp.partition_point(|&v| v < x)
}

/// numpy.interp(x, xp, fp) for one abscissa.
pub fn interp(x: f64, xp: &[f64], fp: &[f64]) -> f64 {
    let n = xp.len();
    if x.is_nan() || n == 0 {
        return f64::NAN;
    }
    if x > xp[n - 1] {
        return fp[n - 1];
    }
    if x < xp[0] {
        return fp[0];
    }
    let j = xp.partition_point(|&v| v <= x) - 1;
    if j == n - 1 || xp[j] == x {
        return fp[j];
    }
    let slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
    let mut r = slope * (x - xp[j]) + fp[j];
    if r.is_nan() {
        r = slope * (x - xp[j + 1]) + fp[j + 1];
        if r.is_nan() && fp[j] == fp[j + 1] {
            r = fp[j];
        }
    }
    r
}

pub type V3 = [f64; 3];
pub type M3 = [[f64; 3]; 3];

pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// numpy.linalg.norm of a short vector: sqrt of the BLAS dot product, which is a plain sequential sum.
pub fn norm(a: &[f64]) -> f64 {
    let mut s = 0.0;
    for &x in a {
        s += x * x;
    }
    s.sqrt()
}

/// `R.T @ v` (BLAS gemv on the transposed view): plain sequential sum.
pub fn mtv(r: &M3, v: V3) -> V3 {
    let mut o = [0.0; 3];
    for i in 0..3 {
        let mut s = 0.0;
        for k in 0..3 {
            s += r[k][i] * v[k];
        }
        o[i] = s;
    }
    o
}

/// `R @ v` with R C-contiguous (the gemv kernel of OpenBLAS for a 3x3 matrix, contracted by its compiler).
pub fn mv(r: &M3, v: V3) -> V3 {
    let mut o = [0.0; 3];
    for i in 0..3 {
        o[i] = r[i][2].mul_add(v[2], r[i][0].mul_add(v[0], r[i][1] * v[1]));
    }
    o
}

/// One row of a gemm product with three terms: fused sequential sum.
#[inline]
pub fn dot3f(a: V3, b: V3) -> f64 {
    a[2].mul_add(b[2], a[1].mul_add(b[1], a[0] * b[0]))
}

/// `A.T @ B` of 3x3 matrices (gemm).
pub fn mtm(a: &M3, b: &M3) -> M3 {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = dot3f([a[0][i], a[1][i], a[2][i]], [b[0][j], b[1][j], b[2][j]]);
        }
    }
    o
}

/// `A @ B` of 3x3 matrices (gemm).
pub fn mm(a: &M3, b: &M3) -> M3 {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = dot3f(a[i], [b[0][j], b[1][j], b[2][j]]);
        }
    }
    o
}

/// One entry of a gemm product with a long inner dimension, sum of a(k) * b(k) for k < n, in the order of the
/// OpenBLAS driver: fused accumulation inside blocks of 256 terms (the last two blocks balanced), blocks added up.
pub fn gemm_dot(n: usize, a: impl Fn(usize) -> f64, b: impl Fn(usize) -> f64) -> f64 {
    const Q: usize = 256;
    let (mut c, mut ls) = (0.0, 0);
    while ls < n {
        let mut m = n - ls;
        if m >= 2 * Q {
            m = Q;
        } else if m > Q {
            m = (m / 2 + 3) & !3;
        }
        let mut acc = 0.0f64;
        for k in ls..ls + m {
            acc = a(k).mul_add(b(k), acc);
        }
        c = if ls == 0 { acc } else { c + acc };
        ls += m;
    }
    c
}

/// Number of significant digits requested by SRIF_EVAL_DIGITS (exponent notation for every number, used to compare
/// the two implementations beyond the printed digits); None = the formats of the Python tools.
fn digits() -> Option<usize> {
    static D: OnceLock<Option<usize>> = OnceLock::new();
    *D.get_or_init(|| std::env::var("SRIF_EVAL_DIGITS").ok().and_then(|s| s.parse().ok()).filter(|&d| d >= 1))
}

/// Python's `f"{x:.<prec>f}"`.
pub fn ff(x: f64, prec: usize) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    match digits() {
        None => format!("{:.*}", prec, x),
        Some(d) => {
            // Python's `f"{x:.<d-1>e}"`: exponent with a sign and at least two digits
            let s = format!("{:.*e}", d - 1, x);
            let (m, e) = s.split_once('e').unwrap();
            let e: i32 = e.parse().unwrap();
            format!("{}e{}{:02}", m, if e < 0 { '-' } else { '+' }, e.abs())
        }
    }
}

/// Python's `f"{x:<width>.<prec>f}"`.
pub fn fw(x: f64, width: usize, prec: usize) -> String {
    format!("{:>w$}", ff(x, prec), w = width)
}

/// Python's `int(x)` of a float, printed; the errors carry the last line of the traceback.
pub fn py_int(x: f64) -> Result<String, String> {
    if x.is_nan() {
        return Err("ValueError: cannot convert float NaN to integer".into());
    }
    if x.is_infinite() {
        return Err("OverflowError: cannot convert float infinity to integer".into());
    }
    let t = x.trunc();
    Ok(if t == 0.0 { "0".into() } else { format!("{:.0}", t) })
}

/// The file name of a path, as `os.path.basename` / `f.split('/')[-1]`.
pub fn basename(p: &str) -> &str {
    p.rsplit('/').next().unwrap_or(p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats_round_half_even_like_python() {
        assert_eq!([ff(0.5, 0), ff(1.5, 0), ff(2.5, 0), ff(3.5, 0)], ["0", "2", "2", "4"]);
        assert_eq!(ff(0.125, 2), "0.12");
        assert_eq!(ff(0.0625, 3), "0.062");
        assert_eq!(ff(-0.0001, 3), "-0.000");
        assert_eq!(fw(f64::NAN, 6, 1), "   nan");
        assert_eq!(ff(f64::NEG_INFINITY, 3), "-inf");
        assert_eq!(ff(1e22, 0), "10000000000000000000000");
        assert_eq!(py_int(-0.5).unwrap(), "0");
        assert_eq!(py_int(1e20).unwrap(), "100000000000000000000");
        assert_eq!(py_int(-3.7).unwrap(), "-3");
    }

    #[test]
    fn interp_and_search_like_numpy() {
        let xp = [1.0, 2.0, 2.0, 3.0];
        let fp = [10.0, 20.0, 30.0, 40.0];
        let r: Vec<f64> = [1.0, 1.5, 2.0, 2.5, 3.0].iter().map(|&x| interp(x, &xp, &fp)).collect();
        assert_eq!(r, [10.0, 15.0, 30.0, 35.0, 40.0]);
        let g = [1.0, 2.0, 3.0];
        let j: Vec<usize> = [0.0, 1.0, 1.5, 3.0, 4.0, f64::NAN].iter().map(|&x| searchsorted(&g, x).clamp(1, 2)).collect();
        assert_eq!(j, [1, 1, 1, 2, 2, 2]);
    }

    #[test]
    fn pairwise_blocks() {
        let a: Vec<f64> = (0..1000).map(|i| 1.0 / (1.0 + i as f64)).collect();
        let s = pairwise_sum(&a);
        let e: f64 = a.iter().sum();
        assert!((s - e).abs() < 1e-12);
        assert_eq!(pairwise_sum(&a[..5]), a[..5].iter().sum::<f64>());
    }
}
