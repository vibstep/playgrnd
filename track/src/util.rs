//! Number formatting as Python's '%g', the bits of YAML / CSV reading the dataset needs, binary search.

/// Python's f'{v:.{p}g}'.
pub fn g(v: f64, p: usize) -> String {
    if v == 0.0 {
        return if v.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    if v.is_nan() {
        return "nan".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let s = format!("{:.*e}", p - 1, v);
    let (m, e) = s.split_once('e').unwrap();
    let x: i32 = e.parse().unwrap();
    let strip = |t: &str| -> String {
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t.to_string()
        }
    };
    if x >= -4 && x < p as i32 {
        strip(&format!("{:.*}", (p as i32 - 1 - x) as usize, v))
    } else {
        format!("{}e{}{:02}", strip(m), if x < 0 { '-' } else { '+' }, x.abs())
    }
}

/// `key : [ a, b, ... ]` (first occurrence), as the regular expression of the Python tracker reads it.
pub fn yaml_list(text: &str, key: &str) -> Result<Vec<f64>, String> {
    let mut from = 0;
    while let Some(i) = text[from..].find(key) {
        let rest = &text[from + i + key.len()..];
        let r = rest.trim_start();
        if let Some(r) = r.strip_prefix(':') {
            let r = r.trim_start();
            if let Some(r) = r.strip_prefix('[') {
                if let Some(end) = r.find(']') {
                    return r[..end]
                        .replace('\n', " ")
                        .split(',')
                        .map(|v| v.trim().parse::<f64>().map_err(|e| format!("{}: '{}': {}", key, v, e)))
                        .collect();
                }
            }
        }
        from += i + key.len();
    }
    Err(format!("no list '{}' in the calibration file", key))
}

/// `key : number` (first occurrence)
pub fn yaml_num(text: &str, key: &str) -> Result<f64, String> {
    let mut from = 0;
    while let Some(i) = text[from..].find(key) {
        let rest = &text[from + i + key.len()..];
        if let Some(r) = rest.trim_start().strip_prefix(':') {
            let r = r.trim_start();
            let n: String = r.chars().take_while(|c| c.is_ascii_digit() || ".eE+-".contains(*c)).collect();
            if !n.is_empty() {
                return n.parse::<f64>().map_err(|e| format!("{}: {}", key, e));
            }
        }
        from += i + key.len();
    }
    Err(format!("no value '{}' in the IMU file", key))
}

/// rows `- [a, b, c, d]` of a YAML matrix
pub fn yaml_rows(text: &str) -> Vec<Vec<f64>> {
    let mut out = Vec::new();
    let b = text.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'-' {
            let mut j = i + 1;
            while j < b.len() && (b[j] as char).is_whitespace() {
                j += 1;
            }
            if j < b.len() && b[j] == b'[' {
                if let Some(e) = text[j..].find(']') {
                    let row: Vec<f64> = text[j + 1..j + e].split(',').filter_map(|v| v.trim().parse().ok()).collect();
                    out.push(row);
                    i = j + e;
                }
            }
        }
        i += 1;
    }
    out
}

/// numpy.searchsorted(a, v, 'left')
pub fn lower_bound(a: &[f64], v: f64) -> usize {
    a.partition_point(|&x| x < v)
}

/// numpy.searchsorted(a, v, 'right')
pub fn upper_bound(a: &[f64], v: f64) -> usize {
    a.partition_point(|&x| x <= v)
}

pub struct Imu {
    pub t: Vec<f64>,
    pub d: Vec<[f64; 6]>, // gyro, accelerometer
}

/// imu0/data.csv: t[ns], gyro (3), accelerometer (3); lines starting with '#' skipped.
pub fn read_imu(path: &std::path::Path) -> Result<Imu, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path.display(), e))?;
    let mut imu = Imu { t: Vec::new(), d: Vec::new() };
    for l in text.lines() {
        if l.starts_with('#') || l.trim().is_empty() {
            continue;
        }
        let mut it = l.split(',');
        let t: f64 = it.next().unwrap().trim().parse().map_err(|e| format!("{}: {}", path.display(), e))?;
        let mut r = [0f64; 6];
        for v in r.iter_mut() {
            *v = it.next().ok_or_else(|| format!("{}: short line", path.display()))?.trim().parse().map_err(|e| format!("{}: {}", path.display(), e))?;
        }
        imu.t.push(t * 1e-9);
        imu.d.push(r);
    }
    Ok(imu)
}

/// cam/data.csv: t[ns], file name -> (seconds, name)
pub fn read_cam_csv(path: &std::path::Path) -> Result<Vec<(f64, String)>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path.display(), e))?;
    let mut out = Vec::new();
    for l in text.lines() {
        if l.starts_with('#') || l.trim().is_empty() {
            continue;
        }
        let (a, b) = l.split_once(',').ok_or_else(|| format!("{}: bad line", path.display()))?;
        let ns: i128 = a.trim().parse().map_err(|e| format!("{}: {}", path.display(), e))?;
        out.push((ns as f64 * 1e-9, b.trim().to_string()));
    }
    Ok(out)
}
