//! Number formatting as the C++ streams of brk.cpp print them, so that the logs and the output files have the same
//! text: `operator<<` of a double is printf's `%g` with the stream precision (6 by default), and Eigen prints the
//! coefficients of a row vector right-aligned to the width of the widest one, separated by one space.

/// printf("%.{p}g", x) (of the value as a double: single-precision values print as C++ prints a float)
pub fn g(x: impl Into<f64>, p: usize) -> String {
    let x: f64 = x.into();
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan".into() } else { "nan".into() };
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf".into() } else { "inf".into() };
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    let p = p.max(1);
    // the decimal exponent after rounding to p significant digits
    let e = format!("{:.*e}", p - 1, x);
    let (mant, exp) = e.split_once('e').unwrap();
    let ex: i32 = exp.parse().unwrap();
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if ex < -4 || ex >= p as i32 {
        format!("{}e{}{:02}", strip(mant), if ex < 0 { '-' } else { '+' }, ex.abs())
    } else {
        strip(&format!("{:.*}", (p as i32 - 1 - ex) as usize, x))
    }
}

/// `%g` with the default precision of a stream
pub fn g6(x: impl Into<f64>) -> String {
    g(x, 6)
}

/// A row of coefficients as Eigen's `operator<<` prints `v.transpose()` on a stream of precision `p`
pub fn row<T: Copy + Into<f64>>(v: &[T], p: usize) -> String {
    let s: Vec<String> = v.iter().map(|&x| g(x, p)).collect();
    let w = s.iter().map(|x| x.len()).max().unwrap_or(0);
    let mut out = String::new();
    for (i, x) in s.iter().enumerate() {
        if i > 0 {
            out.push(' ');
        }
        for _ in x.len()..w {
            out.push(' ');
        }
        out.push_str(x);
    }
    out
}

/// `atof`: the longest prefix that is a decimal number, 0 if there is none
pub fn atof(s: &str) -> f64 {
    let t = s.trim_start_matches(|c: char| c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\x0b' || c == '\x0c');
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let low = t[i..].to_ascii_lowercase();
    for (name, val) in [("infinity", f64::INFINITY), ("inf", f64::INFINITY), ("nan", f64::NAN)] {
        if low.starts_with(name) {
            return if b[0] == b'-' { -val } else { val };
        }
    }
    let d0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut nd = i - d0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let f0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        nd += i - f0;
    }
    if nd == 0 {
        return 0.0;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut j = i + 1;
        if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
            j += 1;
        }
        let e0 = j;
        while j < b.len() && b[j].is_ascii_digit() {
            j += 1;
        }
        if j > e0 {
            i = j;
        }
    }
    t[..i].parse::<f64>().unwrap_or(0.0)
}

/// `atoi`: the longest prefix that is a decimal integer, 0 if there is none
pub fn atoi(s: &str) -> i32 {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let d0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i == d0 {
        return 0;
    }
    t[..i].parse::<i64>().map(|v| v as i32).unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn percent_g() {
        assert_eq!(g6(0.0), "0");
        assert_eq!(g6(1.0), "1");
        assert_eq!(g6(1.5), "1.5");
        assert_eq!(g6(176.712345), "176.712");
        assert_eq!(g6(6.11611e-06), "6.11611e-06");
        assert_eq!(g6(0.0001), "0.0001");
        assert_eq!(g6(0.00001), "1e-05");
        assert_eq!(g6(999999.5), "1e+06");
        assert_eq!(g6(123456.7), "123457");
        assert_eq!(g6(1234567.0), "1.23457e+06");
        assert_eq!(g6(-2.5043e-16), "-2.5043e-16");
        assert_eq!(g(1389.650666375, 12), "1389.65066637");
        assert_eq!(g6(100.0), "100");
        assert_eq!(g6(0.1 + 0.2), "0.3");
        assert_eq!(row(&[1.42133, 1.8718, -2.8054], 6), "1.42133  1.8718 -2.8054");
        assert_eq!(atof(".3"), 0.3);
        assert_eq!(atof("1e9"), 1e9);
        assert_eq!(atof("3.5abc"), 3.5);
        assert_eq!(atof("r0r1"), 0.0);
        assert_eq!(atof("-1"), -1.0);
        assert_eq!(atoi("12x"), 12);
    }
}
