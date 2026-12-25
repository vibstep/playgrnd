//! `srif-viz serve`: reads a record (on, while it grows), and serves the page and its data.
//!
//! What the page asks for (binary answers are lists of sections as in the record, format.rs; positions in scene
//! coordinates, single precision):
//!   /status            JSON: first and last frame, counts, segments, restarts, reference trajectories, `rev`
//!   /meta              JSON: the record's header as key/value pairs
//!   /frame/<id>        HEAD' IMG FRAME' CAM KEYRIG' OBS POINT' of one frame (the entries marked ' are the wire forms
//!                      below; the others are the record's)
//!   /traj?from=<id>    TRAJ, one entry per frame number from <id> to the last
//!   /map?from=<n>      MAP, the frozen points from index n (at most 250000 per answer)
//!   /ties?from=<n>     TIES from index n
//!   /ref/<k>           REFP, the k-th reference trajectory
//!   /img/<cam>/<id>    the image of the frame in that camera, as stored
//!   /log?m=<text>      a line of the page for the server's error stream (script errors)
//! Wire entries:
//!   HEAD' 96   frame u32 | seg u32 | t f64 | nobs u32 | npts u32 | ngate u32 | flags u32 | pos f32 x3 |
//!              solve, slide, all ms f32 x3 | v f32 x3 | ba f32 x3 | bg f32 x3 | t - t0 f32
//!   FRAME' 40  id i32 | flags u32 | p f32 x3 | q f32 x4 | t - t0 f32
//!   KEYRIG' 44 slot i32 | frame i32 | flags u32 | npts u32 | p f32 x3 | q f32 x4
//!   POINT' 52  the record's POINT with the anchor in scene coordinates, the direction turned with the segment, and
//!              one more f32: the marginal standard deviation of rho (NaN: none)
//!   TRAJ 40    id i32 | flags u32 (bit 0 valid, bits 1.. the FRAME flags, bits 16.. the segment) | p f32 x3 |
//!              q f32 x4 | t - t0 f32
//!   MAP 24     p f32 x3 | sr / rho f32 | kind u8 | flags u8 | seg u16 | frame u32
//!   TIES 36    frame u32 | the record's TIE
//!   REFP 12    p f32 x3
use crate::http::{js, Request, Response};
use crate::images::Images;
use crate::state::State;
use srif_viz::format::*;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, RwLock};

pub const T_TRAJ: u8 = 20;
pub const T_MAP: u8 = 21;
pub const T_REFP: u8 = 22;
pub const T_TIES: u8 = 23;

pub struct App {
    pub path: String,
    pub state: RwLock<State>,
    pub images: Images,
    /// the page's files from this folder instead of the ones built in (for work on the page)
    pub web: Option<String>,
    /// the last decoded message of marginal uncertainties: its frame, id -> standard deviation
    marg: Mutex<Option<(u32, Arc<HashMap<i32, f32>>)>>,
    key: u128,
}

const INDEX: &str = include_str!("../web/index.html");
const APP_JS: &str = include_str!("../web/app.js");
const GL_JS: &str = include_str!("../web/gl.js");

impl App {
    pub fn new(path: String, state: State, images: Images, web: Option<String>) -> App {
        App { path, state: RwLock::new(state), images, web, marg: Mutex::new(None), key: std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_nanos()) }
    }

    /// Reads the record on: every complete message not yet seen. Returns how many were read.
    pub fn poll(&self, f: &mut std::fs::File) -> usize {
        let Ok(len) = f.metadata().map(|m| m.len()) else { return 0 };
        let from = self.state.read().unwrap().off;
        if len <= from {
            return 0;
        }
        let mut heads = Vec::new();
        let Ok(off) = scan(f, from, len, &mut heads) else { return 0 };
        // in batches, so that the page is answered while a long record loads
        for ch in heads.chunks(200) {
            let mut s = self.state.write().unwrap();
            for m in ch {
                s.ingest(f, m);
            }
        }
        self.state.write().unwrap().off = off;
        heads.len()
    }

    fn file(&self) -> Option<std::fs::File> {
        std::fs::File::open(&self.path).ok()
    }

    fn asset(&self, name: &str, built_in: &'static str, ctype: &'static str) -> Response {
        if let Some(dir) = &self.web {
            if let Ok(b) = std::fs::read(format!("{}/{}", dir, name)) {
                return Response::ok(ctype, b);
            }
        }
        Response::ok(ctype, built_in.as_bytes().to_vec())
    }

    fn status(&self) -> Response {
        let s = self.state.read().unwrap();
        let segs: Vec<String> = s
            .segs
            .iter()
            .map(|g| format!("{{\"seg\":{},\"first\":{},\"last\":{},\"end\":{},\"kept\":{},\"removed\":{}}}", g.seg, g.first, g.last, g.end, g.kept, g.removed))
            .collect();
        let rs: Vec<String> = s.restarts.iter().map(|(f, n)| format!("{{\"frame\":{},\"rule\":{}}}", f, js(n))).collect();
        let mut refs: Vec<String> = s.refs.iter().map(|(n, v)| format!("{{\"name\":{},\"n\":{},\"ver\":0}}", js(n), v.len())).collect();
        // (the ground truth is the last reference; its points move when it is fitted again: `ver`)
        if let (Some(g), Some(ft)) = (&s.gt, &s.gt_fit) {
            let name = format!("ground truth (fitted {}, {:.2} m rms there)", if ft.start_only { "at the start" } else { "to the whole run" }, ft.rms);
            refs.push(format!("{{\"name\":{},\"n\":{},\"ver\":{}}}", js(&name), g.t.len(), s.gt_ver));
        }
        Response::json(format!(
            "{{\"first\":{},\"last\":{},\"id0\":{},\"frames\":{},\"map\":{},\"ties\":{},\"ended\":{},\"loading\":{},\"gaps\":{},\"dropped\":{},\"rev\":{},\"t0\":{},\"images\":{},\"marg\":{},\"segs\":[{}],\"restarts\":[{}],\"refs\":[{}]}}",
            s.first,
            s.last,
            s.id0,
            s.n_frames,
            s.map.len(),
            s.ties.len(),
            s.ended,
            s.loading,
            s.gaps,
            s.dropped,
            s.rev,
            s.t0,
            js(self.images.what()),
            s.marg.len(),
            segs.join(","),
            rs.join(","),
            refs.join(",")
        ))
    }

    fn meta(&self) -> Response {
        let s = self.state.read().unwrap();
        let mut kv: Vec<String> = s.header.lines().filter_map(|l| l.split_once('=')).map(|(k, v)| format!("{}:{}", js(k.trim()), js(v.trim()))).collect();
        // (a word of this run of the viewer: the page puts it into the addresses of the replies a browser may keep,
        // so that what it kept of another record served at the same port is not taken for this one's)
        kv.push(format!("\"viewer.key\":\"{}\"", self.key));
        Response::json(format!("{{{}}}", kv.join(",")))
    }

    /// the marginal standard deviations that belong to frame `id`: the newest message at or before it, not older
    /// than 30 frames
    fn marg_for(&self, id: u32) -> Option<Arc<HashMap<i32, f32>>> {
        let m = {
            let s = self.state.read().unwrap();
            let k = s.marg.partition_point(|m| m.frame <= id);
            if k == 0 {
                return None;
            }
            let m = s.marg[k - 1];
            if id - m.frame > 30 {
                return None;
            }
            m
        };
        if let Some((f, h)) = self.marg.lock().unwrap().as_ref() {
            if *f == m.frame {
                return Some(h.clone());
            }
        }
        let p = payload(&mut self.file()?, &m).ok()?;
        let s = find(&p, sec::MARG).filter(|s| s.entry >= size::MARG)?;
        let h: Arc<HashMap<i32, f32>> = Arc::new(s.entries().map(|e| (ri32(e, 0), rf32(e, 4))).collect());
        *self.marg.lock().unwrap() = Some((m.frame, h.clone()));
        Some(h)
    }

    fn frame(&self, id: i32) -> Response {
        let (m, timing) = {
            let s = self.state.read().unwrap();
            let k = id - s.id0;
            if id < 0 || k < 0 || k as usize >= s.frames.len() {
                return Response::not_found();
            }
            match s.frames[k as usize] {
                Some(m) => (m, s.timing[k as usize]),
                None => return Response::not_found(),
            }
        };
        let Some(p) = self.file().and_then(|mut f| payload(&mut f, &m).ok()) else { return Response::not_found() };
        let Some(h) = find(&p, sec::HEAD).filter(|s| s.entry >= size::HEAD && s.count > 0).map(|s| Head::get(s.data)) else { return Response::not_found() };
        // A record with the points in every nth frame only (VIZPTS): the points of the last frame before this one
        // that has them, of the same segment and at most 30 frames back.
        let mut older: Option<(Vec<u8>, Head)> = None;
        if find(&p, sec::POINT).is_none() {
            let back: Vec<MsgHead> = {
                let s = self.state.read().unwrap();
                let k = (id - s.id0) as usize;
                (k.saturating_sub(30)..k).rev().filter_map(|j| s.frames[j]).collect()
            };
            for mb in back {
                let Some(pb) = self.file().and_then(|mut f| payload(&mut f, &mb).ok()) else { break };
                let Some(hb) = find(&pb, sec::HEAD).filter(|s| s.entry >= size::HEAD && s.count > 0).map(|s| Head::get(s.data)) else { break };
                if hb.seg != h.seg {
                    break;
                }
                if find(&pb, sec::POINT).is_some() {
                    older = Some((pb, hb));
                    break;
                }
            }
        }
        let marg = if find(&p, sec::POINT).is_some() || older.is_some() { self.marg_for(m.frame) } else { None };
        let s = self.state.read().unwrap();
        let xf = s.xf_of(h.seg);
        let t0 = s.t0;
        let mut b = Buf::new();
        b.0.reserve(p.len() + 256);
        // the newest frame's state for the head
        let newest = find(&p, sec::FRAME).filter(|s| s.entry >= size::FRAME).and_then(|s| s.entries().map(Frame::get).find(|f| f.id == id));
        let at = b.begin(sec::HEAD, 100);
        b.u32(m.frame);
        b.u32(h.seg);
        b.f64(h.t);
        b.u32(h.nobs);
        b.u32(h.npts);
        b.u32(h.ngate);
        b.u32(h.flags);
        b.f32s(&newest.map_or([f32::NAN; 3], |f| s.scene(h.seg, f.p)));
        b.f32s(&timing);
        b.f32s(&newest.map_or([f32::NAN; 3], |f| {
            let v = xf.rot([f.v[0] as f64, f.v[1] as f64, f.v[2] as f64]);
            [v[0] as f32, v[1] as f32, v[2] as f32]
        }));
        b.f32s(&newest.map_or([f32::NAN; 3], |f| f.ba));
        b.f32s(&newest.map_or([f32::NAN; 3], |f| f.bg));
        b.f32((h.t - t0) as f32);
        // the distance of the newest frame from the ground truth at its time (not a number: none)
        let gt_d = match (&s.gt, &s.gt_fit, newest) {
            (Some(g), Some(ft), Some(f)) => g.at(h.t, g.gap).map_or(f32::NAN, |gp| {
                let (a, e) = (ft.apply(gp), s.xf_of(h.seg).apply(f.p));
                ((a[0] - e[0]).powi(2) + (a[1] - e[1]).powi(2) + (a[2] - e[2]).powi(2)).sqrt() as f32
            }),
            _ => f32::NAN,
        };
        b.f32(gt_d);
        b.end(at);
        // the points of a message with the head `hh` (their anchors are counted from its origin)
        let points = |b: &mut Buf, sc: &Section, hh: &Head| {
            let at = b.begin(sec::POINT, 52);
            for q in sc.entries().map(Point::get) {
                let a = s.scene(hh.seg, [hh.origin[0] + q.anchor[0] as f64, hh.origin[1] + q.anchor[1] as f64, hh.origin[2] + q.anchor[2] as f64]);
                let d = xf.rot([q.dir[0] as f64, q.dir[1] as f64, q.dir[2] as f64]);
                Point { anchor: a, dir: [d[0] as f32, d[1] as f32, d[2] as f32], ..q }.put(b);
                b.f32(marg.as_ref().and_then(|h| h.get(&q.id).copied()).unwrap_or(f32::NAN));
            }
            b.end(at);
        };
        for sc in Sections(&p) {
            match sc.tag {
                sec::IMG | sec::CAM | sec::OBS => {
                    let at = b.begin(sc.tag, sc.entry);
                    b.0.extend_from_slice(sc.data);
                    b.end(at);
                }
                sec::FRAME if sc.entry >= size::FRAME => {
                    let at = b.begin(sec::FRAME, 40);
                    for f in sc.entries().map(Frame::get) {
                        b.i32(f.id);
                        b.u32(f.flags);
                        b.f32s(&s.scene(h.seg, f.p));
                        b.f32s(&xf.rot_q(f.q));
                        b.f32((f.t - t0) as f32);
                    }
                    b.end(at);
                }
                sec::KEYRIG if sc.entry >= size::KEYRIG => {
                    let at = b.begin(sec::KEYRIG, 44);
                    for r in sc.entries().map(Keyrig::get) {
                        b.i32(r.slot);
                        b.i32(r.frame);
                        b.u32(r.flags);
                        b.u32(r.npts);
                        b.f32s(&s.scene(h.seg, r.p));
                        b.f32s(&xf.rot_q(r.q));
                    }
                    b.end(at);
                }
                sec::POINT if sc.entry >= size::POINT => points(&mut b, &sc, &h),
                _ => {}
            }
        }
        if let Some((pb, hb)) = &older {
            if let Some(sc) = find(pb, sec::POINT).filter(|sc| sc.entry >= size::POINT) {
                points(&mut b, &sc, hb);
            }
        }
        let r = Response::bin(b.0);
        if s.ended {
            r.cached()
        } else {
            r
        }
    }

    fn traj(&self, from: i32) -> Response {
        let s = self.state.read().unwrap();
        let mut b = Buf::new();
        let at = b.begin(T_TRAJ, 40);
        let k0 = (from - s.id0).max(0) as usize;
        for (k, e) in s.traj.iter().enumerate().skip(k0) {
            b.i32(k as i32 + s.id0);
            b.u32(if e.valid { 1 | (e.flags & 0x7fff) << 1 | (e.seg & 0xffff) << 16 } else { 0 });
            b.f32s(&if e.valid { s.scene(e.seg, e.p) } else { [f32::NAN; 3] });
            b.f32s(&s.xf_of(e.seg).rot_q(e.q));
            b.f32((e.t - s.t0) as f32);
        }
        b.end(at);
        Response::bin(b.0)
    }

    fn map(&self, from: usize) -> Response {
        let s = self.state.read().unwrap();
        let mut b = Buf::new();
        let at = b.begin(T_MAP, 24);
        for p in s.map.iter().skip(from).take(250_000) {
            b.f32s(&s.scene(p.seg, p.p));
            b.f32(p.rel);
            b.u8(p.kind);
            b.u8(p.flags);
            b.u16(p.seg.min(0xffff) as u16);
            b.u32(p.frame);
        }
        b.end(at);
        Response::bin(b.0)
    }

    fn ties(&self, from: usize) -> Response {
        let s = self.state.read().unwrap();
        let mut b = Buf::new();
        let at = b.begin(T_TIES, 36);
        for (f, t) in s.ties.iter().skip(from) {
            b.u32(*f);
            t.put(&mut b);
        }
        b.end(at);
        Response::bin(b.0)
    }

    /// the key pixels of the place rig that was frame `frame` (an OBS section), as the record has them
    fn rig(&self, frame: i32) -> Response {
        let Some(m) = self.state.read().unwrap().rigs.get(&frame).copied() else { return Response::not_found() };
        let Some(p) = self.file().and_then(|mut f| payload(&mut f, &m).ok()) else { return Response::not_found() };
        let mut b = Buf::new();
        if let Some(sc) = find(&p, sec::OBS) {
            let at = b.begin(sc.tag, sc.entry);
            b.0.extend_from_slice(sc.data);
            b.end(at);
        }
        Response::bin(b.0).cached()
    }

    fn reference(&self, k: usize) -> Response {
        let s = self.state.read().unwrap();
        let o = s.origin.unwrap_or([0.0; 3]);
        let mut b = Buf::new();
        let at = b.begin(T_REFP, 12);
        if let Some((_, v)) = s.refs.get(k) {
            for p in v {
                b.f32s(&[(p[0] - o[0]) as f32, (p[1] - o[1]) as f32, (p[2] - o[2]) as f32]);
            }
        } else if let (true, Some(g), Some(ft)) = (k == s.refs.len(), &s.gt, &s.gt_fit) {
            // the ground truth, moved onto the estimate; at most 60000 points. A hole in it (motion capture at the
            // two ends of a walk only) is marked by a point that is not a number: the page breaks the line there.
            let step = g.t.len().div_ceil(60000).max(1);
            let mut last = f64::NAN;
            for i in (0..g.t.len()).step_by(step) {
                if g.t[i] - last > 2.0 {
                    b.f32s(&[f32::NAN; 3]);
                }
                last = g.t[i];
                let p = ft.apply(g.p[i]);
                b.f32s(&[(p[0] - o[0]) as f32, (p[1] - o[1]) as f32, (p[2] - o[2]) as f32]);
            }
        } else {
            return Response::not_found();
        }
        b.end(at);
        Response::bin(b.0)
    }

    fn image(&self, cam: usize, id: i32) -> Response {
        let t = {
            let s = self.state.read().unwrap();
            let k = id - s.id0;
            if cam >= 3 || id < 0 || k < 0 || k as usize >= s.img_t.len() {
                return Response::not_found();
            }
            s.img_t[k as usize][cam]
        };
        if t < 0 {
            return Response::not_found();
        }
        match self.images.get(cam, t) {
            Some((b, ty)) => Response::ok(ty, b).cached(),
            None => Response::not_found(),
        }
    }

    pub fn handle(&self, r: &Request) -> Response {
        let p = r.path.as_str();
        let seg: Vec<&str> = p.split('/').filter(|s| !s.is_empty()).collect();
        match seg.as_slice() {
            [] | ["index.html"] => self.asset("index.html", INDEX, "text/html; charset=utf-8"),
            ["app.js"] => self.asset("app.js", APP_JS, "text/javascript; charset=utf-8"),
            ["gl.js"] => self.asset("gl.js", GL_JS, "text/javascript; charset=utf-8"),
            ["status"] => self.status(),
            ["meta"] => self.meta(),
            ["frame", id] => id.parse().map_or_else(|_| Response::not_found(), |id| self.frame(id)),
            ["traj"] => self.traj(r.q_num("from").unwrap_or(0)),
            ["map"] => self.map(r.q_num("from").unwrap_or(0)),
            ["ties"] => self.ties(r.q_num("from").unwrap_or(0)),
            ["ref", k] => k.parse().map_or_else(|_| Response::not_found(), |k| self.reference(k)),
            ["rig", f] => f.parse().map_or_else(|_| Response::not_found(), |f| self.rig(f)),
            ["img", cam, id] => match (cam.parse(), id.parse()) {
                (Ok(c), Ok(i)) => self.image(c, i),
                _ => Response::not_found(),
            },
            ["log"] => {
                eprintln!("page: {}", r.q("m").unwrap_or(""));
                Response::ok("text/plain", Vec::new())
            }
            _ => Response::not_found(),
        }
    }
}
