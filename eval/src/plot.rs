//! The figure of `srif-eval ate --plot`: top view and side view of the SE(3)-aligned trajectories over the ground
//! truth, and position error over time (the three panels of eval_traj.py, as an SVG file).

use crate::ate::Evaluated;
use crate::np::V3;
use std::fmt::Write;

const INK: &str = "#0b0b0b";
const INK2: &str = "#52514e";
const MUTED: &str = "#898781";
const GRID: &str = "#e1e0d9";
const SURF: &str = "#fcfcfb";
const SPINE: &str = "#c3c2b7";
const COLS: [&str; 6] = ["#2a78d6", "#eb6834", "#1baf7a", "#8a5cd6", "#c9891a", "#d64f8a"];

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// Tick positions of a range: steps of 1, 2 or 5 times a power of ten.
fn ticks(lo: f64, hi: f64, target: f64) -> Vec<f64> {
    let raw = (hi - lo) / target;
    if !(raw > 0.0) || !raw.is_finite() {
        return vec![lo];
    }
    let p = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw).unwrap_or(10.0 * p);
    let mut v = Vec::new();
    let mut k = (lo / step).ceil();
    while k * step <= hi + 1e-9 * step && v.len() < 100 {
        v.push(k * step);
        k += 1.0;
    }
    v
}

fn label(v: f64, step: f64) -> String {
    let d = if step >= 1.0 { 0 } else { (-step.log10().floor()) as usize };
    let s = format!("{:.*}", d.min(6), v);
    if s.starts_with('-') && s[1..].chars().all(|c| c == '0' || c == '.') {
        s[1..].to_string()
    } else {
        s
    }
}

/// One panel: box (x, y, w, h) in pixels, data range, lines (points in data units, colour, width).
struct Panel<'a> {
    bx: [f64; 4],
    title: &'a str,
    xlabel: &'a str,
    ylabel: &'a str,
    equal: bool,
    lines: Vec<(Vec<(f64, f64)>, &'a str, f64)>,
    legend: Vec<(String, &'a str)>,
}

impl Panel<'_> {
    fn draw(&self, s: &mut String) {
        let [bx, by, bw, bh] = self.bx;
        let pts = || self.lines.iter().flat_map(|l| l.0.iter()).filter(|p| p.0.is_finite() && p.1.is_finite());
        let (mut x0, mut x1, mut y0, mut y1) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
        for p in pts() {
            x0 = x0.min(p.0);
            x1 = x1.max(p.0);
            y0 = y0.min(p.1);
            y1 = y1.max(p.1);
        }
        if !(x0 <= x1) {
            (x0, x1, y0, y1) = (0.0, 1.0, 0.0, 1.0);
        }
        let pad = |a: f64, b: f64| {
            let m = if b > a { 0.05 * (b - a) } else { 0.5 };
            (a - m, b + m)
        };
        (x0, x1) = pad(x0, x1);
        (y0, y1) = pad(y0, y1);
        if self.equal {
            // same length per unit on both axes: widen the range of the axis with room to spare
            let k = ((x1 - x0) / bw).max((y1 - y0) / bh);
            let (cx, cy) = (0.5 * (x0 + x1), 0.5 * (y0 + y1));
            (x0, x1) = (cx - 0.5 * k * bw, cx + 0.5 * k * bw);
            (y0, y1) = (cy - 0.5 * k * bh, cy + 0.5 * k * bh);
        }
        let px = |x: f64| bx + (x - x0) / (x1 - x0) * bw;
        let py = |y: f64| by + bh - (y - y0) / (y1 - y0) * bh;
        let (tx, ty) = (ticks(x0, x1, 6.0), ticks(y0, y1, if self.equal { 6.0 * bh / bw } else { 6.0 }));
        let stepx = if tx.len() > 1 { tx[1] - tx[0] } else { 1.0 };
        let stepy = if ty.len() > 1 { ty[1] - ty[0] } else { 1.0 };
        for &v in &tx {
            let _ = write!(s, "<line x1='{0:.1}' y1='{1:.1}' x2='{0:.1}' y2='{2:.1}' stroke='{GRID}' stroke-width='0.7'/>", px(v), by, by + bh);
            let _ = write!(s, "<text x='{:.1}' y='{:.1}' font-size='11' fill='{MUTED}' text-anchor='middle'>{}</text>", px(v), by + bh + 15.0, label(v, stepx));
        }
        for &v in &ty {
            let _ = write!(s, "<line x1='{1:.1}' y1='{0:.1}' x2='{2:.1}' y2='{0:.1}' stroke='{GRID}' stroke-width='0.7'/>", py(v), bx, bx + bw);
            let _ = write!(s, "<text x='{:.1}' y='{:.1}' font-size='11' fill='{MUTED}' text-anchor='end'>{}</text>", bx - 6.0, py(v) + 4.0, label(v, stepy));
        }
        let _ = write!(s, "<clipPath id='c{0:.0}'><rect x='{0:.1}' y='{1:.1}' width='{2:.1}' height='{3:.1}'/></clipPath>", bx, by, bw, bh);
        for (pts, col, lw) in &self.lines {
            let mut d = String::new();
            let mut pen = false;
            for p in pts {
                if p.0.is_finite() && p.1.is_finite() {
                    let _ = write!(d, "{}{:.1} {:.1}", if pen { "L" } else { "M" }, px(p.0), py(p.1));
                    pen = true;
                } else {
                    pen = false;
                }
            }
            let _ = write!(s, "<path d='{d}' fill='none' stroke='{col}' stroke-width='{:.2}' stroke-linejoin='round' clip-path='url(#c{bx:.0})'/>", lw * 1.39);
        }
        let _ = write!(s, "<rect x='{bx:.1}' y='{by:.1}' width='{bw:.1}' height='{bh:.1}' fill='none' stroke='{SPINE}'/>");
        let _ = write!(s, "<text x='{bx:.1}' y='{:.1}' font-size='15' fill='{INK}'>{}</text>", by - 8.0, esc(self.title));
        let _ = write!(s, "<text x='{:.1}' y='{:.1}' font-size='12.5' fill='{INK2}' text-anchor='middle'>{}</text>", bx + 0.5 * bw, by + bh + 34.0, esc(self.xlabel));
        let _ = write!(s, "<text transform='translate({:.1} {:.1}) rotate(-90)' font-size='12.5' fill='{INK2}' text-anchor='middle'>{}</text>", bx - 44.0, by + 0.5 * bh, esc(self.ylabel));
        for (k, (text, col)) in self.legend.iter().enumerate() {
            let y = by + 16.0 + 16.0 * k as f64;
            let _ = write!(s, "<line x1='{:.1}' y1='{:.1}' x2='{:.1}' y2='{:.1}' stroke='{col}' stroke-width='2'/>", bx + 10.0, y - 4.0, bx + 32.0, y - 4.0);
            let _ = write!(s, "<text x='{:.1}' y='{y:.1}' font-size='11.5' fill='{INK}'>{}</text>", bx + 38.0, esc(text));
        }
    }
}

/// Writes the figure. matplotlib is not available here, so the format is SVG whatever the extension asked for:
/// a file name with another extension gets `.svg` in its place, and the name used is reported.
pub fn write(file: &str, title: &str, res: &[Evaluated]) -> Result<(), String> {
    let path = std::path::Path::new(file);
    let target = if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("svg")) { path.to_path_buf() } else { path.with_extension("svg") };
    let (w, h) = (1700.0, 560.0);
    let top = if title.is_empty() { 34.0 } else { 62.0 };
    let (left, gap, right, bottom) = (64.0, 70.0, 16.0, 46.0);
    let unit = (w - left - 2.0 * gap - right) / 3.25;
    let bh = h - top - bottom;
    let boxes = [[left, top, unit, bh], [left + unit + gap, top, unit, bh], [left + 2.0 * (unit + gap), top, 1.25 * unit, bh]];
    let proj = |v: &[V3], a: usize, b: usize| -> Vec<(f64, f64)> { v.iter().map(|p| (p[a], p[b])).collect() };
    let runs: Vec<(&Evaluated, &str)> = res.iter().zip(COLS).collect();
    let gt = &res[0].gt;
    let mut panels = [
        Panel { bx: boxes[0], title: "Top view (SE3-aligned)", xlabel: "x (m)", ylabel: "y (m)", equal: true, lines: vec![(proj(gt, 0, 1), INK, 2.2)], legend: vec![("ground truth".to_string(), INK)] },
        Panel { bx: boxes[1], title: "Side view", xlabel: "x (m)", ylabel: "z (m)", equal: true, lines: vec![(proj(gt, 0, 2), INK, 2.2)], legend: vec![] },
        Panel { bx: boxes[2], title: "Error over time", xlabel: "time (s)", ylabel: "position error (m)", equal: false, lines: vec![], legend: vec![] },
    ];
    for (r, col) in &runs {
        panels[0].lines.push((proj(&r.aligned, 0, 1), col, 1.2));
        panels[0].legend.push((r.name.clone(), col));
        panels[1].lines.push((proj(&r.aligned, 0, 2), col, 1.2));
        let err = r.aligned.iter().zip(&r.gt).zip(&r.tt).map(|((a, g), t)| (*t, crate::np::norm(&crate::np::sub(*a, *g)))).collect();
        panels[2].lines.push((err, col, 1.4));
        panels[2].legend.push((format!("{}: ATE {:.3} m", r.name, r.ate_se3), col));
    }
    let mut s = format!("<svg xmlns='http://www.w3.org/2000/svg' width='{w}' height='{h}' viewBox='0 0 {w} {h}' font-family='DejaVu Sans, Helvetica, Arial, sans-serif'>");
    let _ = write!(s, "<rect width='{w}' height='{h}' fill='{SURF}'/>");
    if !title.is_empty() {
        let _ = write!(s, "<text x='17' y='26' font-size='18' fill='{INK}'>{}</text>", esc(title));
    }
    for p in &panels {
        p.draw(&mut s);
    }
    s.push_str("</svg>\n");
    std::fs::write(&target, s).map_err(|e| format!("OSError: {}: {e}", target.display()))?;
    if target != path {
        eprintln!("srif-eval: figure written as SVG to {}", target.display());
    }
    Ok(())
}
