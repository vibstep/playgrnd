//! The record of the visualizer: what the estimator publishes per frame, as a file that can be read while it grows.
//!
//! File: the magic `SRIFVIZ1`, a u32 length and that many bytes of header text (lines `key=value`), then messages.
//! Everything is little endian.
//!
//! Message: 12 bytes of head, then the payload.
//!     u32 length of the payload as stored | u8 type (`msg`) | u8 flags | u16 0 | u32 frame
//! flags: `COMPRESSED` the payload is a raw deflate stream; `GAP` messages were dropped before this one (the queue of
//! the estimator's hook was full). `frame` is the filter's frame number the message belongs to.
//!
//! Payload: a list of sections. Section: 8 bytes of head, then `count` entries of `entry` bytes each.
//!     u8 tag (`sec`) | u8 0 | u16 entry | u32 count
//! A reader skips the tags it does not know. Every entry size is a multiple of 4.
//!
//! A frame message is self-contained: it holds the whole window, all observations of the newest frame and all points
//! of the estimator at that frame, never differences against an earlier message. A reader that misses a message
//! loses nothing but that frame.
//!
//! The entries (offsets in bytes):
//!   HEAD 56     t f64 | origin f64 x3 (position of the newest frame; the points' anchors are relative to it) |
//!               seg u32 | nobs u32 | npts u32 | ngate u32 | flags u32 (`head`) | 0 u32
//!   IMG 16      cam u32 | 0 u32 | t_ns i64 (capture time of the image the frame used in that camera)
//!   FRAME 96    id i32 | flags u32 (`frame`) | t f64 | p f64 x3 | q f32 x4 (w x y z, body to world) | v f32 x3 |
//!               ba f32 x3 | bg f32 x3 | 0 u32
//!   CAM 32      cam u32 | q f32 x4 (camera to body) | t f32 x3 (camera in the body frame)
//!   KEYRIG 56   slot i32 | frame i32 | flags u32 (`rig`) | npts u32 | p f64 x3 | q f32 x4
//!   OBS 24      id i32 | cam u8 | kind u8 (`kind`) | state u8 (`state`) | flags u8 (`obs`) | px f32 | py f32 |
//!               rx f32 | ry f32 (predicted minus observed pixel; NaN: not known)
//!   POINT 48    id i32 | kind u8 | flags u8 (`pt`) | nobs u16 | host i32 (frame) | born i32 (frame) |
//!               anchor f32 x3 (relative to HEAD.origin) | dir f32 x3 | rho f32 | sr f32
//!               position = origin + anchor + dir / rho; sr: standard deviation of rho with the frames fixed
//!   SEGXF 32    psi f64 | tau f64 x3 (the segment's world into the frame of the trajectory: Rz(psi) x + tau)
//!   MARG 8      id i32 | sr f32 (standard deviation of rho with the frames free)
//!   TIE 32      id i32 | rig_frame i32 | cam u8 | cam2 u8 (255: none) | 0 u16 | px f32 x2 | px2 f32 x2 | file_id i32
//!   SEG 56      seg u32 | first i32 | last i32 | end u32 (`seg_end`) | kept u32 | removed u32 | psi f64 | tau f64 x3
//!   REF 32      t f64 | p f64 x3 (a reference trajectory in the frame of the trajectory; TEXT before it: its name)
//!   TIMING 16   solve f32 | slide f32 | all f32 (ms) | dropped u32 (messages dropped so far)
//!   TEXT 4      bytes of UTF-8, padded with zeros to a multiple of 4
use flate2::write::DeflateEncoder;
use flate2::Compression;
use std::io::{self, Read, Seek, SeekFrom, Write};

pub const MAGIC: &[u8; 8] = b"SRIFVIZ1";
pub const COMPRESSED: u8 = 1;
pub const GAP: u8 = 2;

/// message types
pub mod msg {
    pub const FRAME: u8 = 1;
    /// TIMING of the frame (after its slide)
    pub const TIMING: u8 = 2;
    /// a restart decided at the frame: TEXT (the rule's name), SEG (the table so far)
    pub const RESTART: u8 = 3;
    /// the segment table (SEG), when it changed
    pub const SEGS: u8 = 4;
    /// a place rig adopted or dropped: KEYRIG (flags say which)
    pub const RIG: u8 = 5;
    /// ties made at the frame: TIE
    pub const TIE: u8 = 6;
    /// the marginal depth uncertainty of the frame's active points: MARG
    pub const MARG: u8 = 7;
    /// the end of the record (a run that ended)
    pub const END: u8 = 8;
    /// a reference trajectory: TEXT (name), REF
    pub const REFTRAJ: u8 = 9;
}

/// section tags
pub mod sec {
    pub const HEAD: u8 = 1;
    pub const IMG: u8 = 2;
    pub const FRAME: u8 = 3;
    pub const CAM: u8 = 4;
    pub const KEYRIG: u8 = 5;
    pub const OBS: u8 = 6;
    pub const POINT: u8 = 7;
    pub const SEGXF: u8 = 8;
    pub const MARG: u8 = 9;
    pub const TIE: u8 = 10;
    pub const SEG: u8 = 11;
    pub const REF: u8 = 12;
    pub const TIMING: u8 = 13;
    pub const TEXT: u8 = 14;
}

/// entry sizes
pub mod size {
    pub const HEAD: usize = 56;
    pub const IMG: usize = 16;
    pub const FRAME: usize = 96;
    pub const CAM: usize = 32;
    pub const KEYRIG: usize = 56;
    pub const OBS: usize = 24;
    pub const POINT: usize = 48;
    pub const SEGXF: usize = 32;
    pub const MARG: usize = 8;
    pub const TIE: usize = 32;
    pub const SEG: usize = 56;
    pub const REF: usize = 32;
    pub const TIMING: usize = 16;
}

/// kinds of points and observations
pub mod kind {
    /// a corner track of the tracks file
    pub const CORNER: u8 = 0;
    /// a photometric patch of the front end
    pub const PHOTO: u8 = 1;
    /// a tie point of the feature tracker (a point of a place rig)
    pub const TIE: u8 = 2;
    /// a point of the matcher
    pub const MATCH: u8 = 3;
}

/// states of an observation of the newest frame
pub mod state {
    /// kept in the frame (after the gate)
    pub const USED: u8 = 0;
    /// rejected by the newest-frame gate (its own residual)
    pub const GATED: u8 = 1;
    /// removed with its point (another observation of the point was gated)
    pub const WITH_POINT: u8 = 2;
    /// behind the camera at its linearization (imported logs)
    pub const BEHIND: u8 = 3;
    /// never linearized (imported logs: still raw at the end, or never offered)
    pub const UNUSED: u8 = 4;
}

/// flags of an observation
pub mod obs {
    pub const NEW: u8 = 1;
    pub const AGAIN: u8 = 2;
    pub const PROBATION: u8 = 4;
    pub const KEYRIG: u8 = 8;
    pub const STRUCK: u8 = 16;
    pub const NO_DEPTH: u8 = 32;
    /// its track was dropped for good in this frame (too many strikes)
    pub const DEAD: u8 = 64;
}

/// flags of a point
pub mod pt {
    pub const ACTIVE: u8 = 1;
    /// it has a depth
    pub const TRI: u8 = 2;
    pub const ADMITTED: u8 = 4;
    pub const KEYRIG: u8 = 8;
    pub const DORMANT: u8 = 16;
    pub const KEPT: u8 = 32;
    pub const NEW: u8 = 64;
    /// observed in the newest frame
    pub const SEEN: u8 = 128;
}

/// flags of HEAD
pub mod head {
    /// the filter solved at this frame (after the grace time of the start)
    pub const SOLVED: u32 = 1;
    /// the message is made from stored logs (import), not by the estimator
    pub const IMPORTED: u32 = 2;
    /// the filter started at this frame and the trajectory also takes the frames of its start-up window, with
    /// the estimates the window holds now
    pub const FILL: u32 = 4;
}

/// flags of FRAME
pub mod frame {
    pub const KEYFRAME: u32 = 1;
    /// in the linear block (its observations are absorbed)
    pub const BLOCK: u32 = 2;
    pub const NEWEST: u32 = 4;
}

/// flags of KEYRIG
pub mod rig {
    pub const ALIVE: u32 = 1;
    pub const PLACE: u32 = 2;
    /// (message RIG) the rig was adopted / dropped at this frame
    pub const ADOPTED: u32 = 4;
    pub const DROPPED: u32 = 8;
}

/// ends of a segment (SEG.end)
pub mod seg_end {
    pub const RUNNING: u32 = 0;
    pub const DIVERGED: u32 = 1;
    pub const LOST: u32 = 2;
    pub const DATA: u32 = 3;
    pub const STOP: u32 = 4;
    /// the segment's start was discarded (its poses and points are not part of the trajectory)
    pub const DISCARDED: u32 = 5;
}

/// A payload being built: little-endian values appended to a byte vector, grouped into sections.
#[derive(Default)]
pub struct Buf(pub Vec<u8>);

impl Buf {
    pub fn new() -> Self {
        Buf(Vec::new())
    }
    pub fn clear(&mut self) {
        self.0.clear();
    }
    pub fn u8(&mut self, v: u8) {
        self.0.push(v);
    }
    pub fn u16(&mut self, v: u16) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    pub fn u32(&mut self, v: u32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    pub fn i32(&mut self, v: i32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    pub fn i64(&mut self, v: i64) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    pub fn f32(&mut self, v: f32) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    pub fn f64(&mut self, v: f64) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    pub fn f32s(&mut self, v: &[f32]) {
        for x in v {
            self.f32(*x);
        }
    }
    pub fn f64s(&mut self, v: &[f64]) {
        for x in v {
            self.f64(*x);
        }
    }
    /// starts a section; the value returned is given to `end`
    pub fn begin(&mut self, tag: u8, entry: usize) -> usize {
        let at = self.0.len();
        self.u8(tag);
        self.u8(0);
        self.u16(entry as u16);
        self.u32(0);
        at
    }
    /// ends the section started at `at`: its count is set from the bytes written since
    pub fn end(&mut self, at: usize) {
        let entry = u16::from_le_bytes([self.0[at + 2], self.0[at + 3]]) as usize;
        let n = self.0.len() - at - 8;
        debug_assert!(entry > 0 && n % entry == 0, "section {}: {} bytes are not entries of {}", self.0[at], n, entry);
        let c = (n / entry.max(1)) as u32;
        self.0[at + 4..at + 8].copy_from_slice(&c.to_le_bytes());
    }
    /// a TEXT section
    pub fn text(&mut self, s: &str) {
        let at = self.begin(sec::TEXT, 4);
        self.0.extend_from_slice(s.as_bytes());
        while (self.0.len() - at) % 4 != 0 {
            self.0.push(0);
        }
        self.end(at);
    }
}

/// One section of a payload.
#[derive(Clone, Copy)]
pub struct Section<'a> {
    pub tag: u8,
    pub entry: usize,
    pub count: usize,
    pub data: &'a [u8],
}

impl<'a> Section<'a> {
    pub fn entries(&self) -> std::slice::ChunksExact<'a, u8> {
        self.data.chunks_exact(self.entry.max(1))
    }
    /// (TEXT) the text without its padding
    pub fn text(&self) -> String {
        let end = self.data.iter().rposition(|&b| b != 0).map_or(0, |i| i + 1);
        String::from_utf8_lossy(&self.data[..end]).into_owned()
    }
}

/// The sections of a payload, in order; stops at the first one that does not fit.
pub struct Sections<'a>(pub &'a [u8]);

impl<'a> Iterator for Sections<'a> {
    type Item = Section<'a>;
    fn next(&mut self) -> Option<Section<'a>> {
        let b = self.0;
        if b.len() < 8 {
            return None;
        }
        let entry = u16::from_le_bytes([b[2], b[3]]) as usize;
        let count = u32::from_le_bytes([b[4], b[5], b[6], b[7]]) as usize;
        let n = entry.checked_mul(count)?;
        if b.len() - 8 < n {
            return None;
        }
        self.0 = &b[8 + n..];
        Some(Section { tag: b[0], entry, count, data: &b[8..8 + n] })
    }
}

/// the first section with the tag
pub fn find<'a>(payload: &'a [u8], tag: u8) -> Option<Section<'a>> {
    Sections(payload).find(|s| s.tag == tag)
}

// -- readers of little-endian values at an offset (the caller has checked the entry size)
pub fn ru32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
}
pub fn ri32(b: &[u8], o: usize) -> i32 {
    ru32(b, o) as i32
}
pub fn ru16(b: &[u8], o: usize) -> u16 {
    u16::from_le_bytes([b[o], b[o + 1]])
}
pub fn rf32(b: &[u8], o: usize) -> f32 {
    f32::from_bits(ru32(b, o))
}
pub fn ri64(b: &[u8], o: usize) -> i64 {
    let mut a = [0u8; 8];
    a.copy_from_slice(&b[o..o + 8]);
    i64::from_le_bytes(a)
}
pub fn rf64(b: &[u8], o: usize) -> f64 {
    f64::from_bits(ri64(b, o) as u64)
}
pub fn rf64x3(b: &[u8], o: usize) -> [f64; 3] {
    [rf64(b, o), rf64(b, o + 8), rf64(b, o + 16)]
}
pub fn rf32x3(b: &[u8], o: usize) -> [f32; 3] {
    [rf32(b, o), rf32(b, o + 4), rf32(b, o + 8)]
}
pub fn rf32x4(b: &[u8], o: usize) -> [f32; 4] {
    [rf32(b, o), rf32(b, o + 4), rf32(b, o + 8), rf32(b, o + 12)]
}

/// HEAD
#[derive(Clone, Copy, Debug, Default)]
pub struct Head {
    pub t: f64,
    pub origin: [f64; 3],
    pub seg: u32,
    pub nobs: u32,
    pub npts: u32,
    pub ngate: u32,
    pub flags: u32,
}
impl Head {
    pub fn put(&self, b: &mut Buf) {
        let at = b.begin(sec::HEAD, size::HEAD);
        b.f64(self.t);
        b.f64s(&self.origin);
        b.u32(self.seg);
        b.u32(self.nobs);
        b.u32(self.npts);
        b.u32(self.ngate);
        b.u32(self.flags);
        b.u32(0);
        b.end(at);
    }
    pub fn get(e: &[u8]) -> Head {
        Head { t: rf64(e, 0), origin: rf64x3(e, 8), seg: ru32(e, 32), nobs: ru32(e, 36), npts: ru32(e, 40), ngate: ru32(e, 44), flags: ru32(e, 48) }
    }
}

/// FRAME: a frame of the window
#[derive(Clone, Copy, Debug, Default)]
pub struct Frame {
    pub id: i32,
    pub flags: u32,
    pub t: f64,
    pub p: [f64; 3],
    pub q: [f32; 4],
    pub v: [f32; 3],
    pub ba: [f32; 3],
    pub bg: [f32; 3],
}
impl Frame {
    pub fn put(&self, b: &mut Buf) {
        b.i32(self.id);
        b.u32(self.flags);
        b.f64(self.t);
        b.f64s(&self.p);
        b.f32s(&self.q);
        b.f32s(&self.v);
        b.f32s(&self.ba);
        b.f32s(&self.bg);
        b.u32(0);
    }
    pub fn get(e: &[u8]) -> Frame {
        Frame { id: ri32(e, 0), flags: ru32(e, 4), t: rf64(e, 8), p: rf64x3(e, 16), q: rf32x4(e, 40), v: rf32x3(e, 56), ba: rf32x3(e, 68), bg: rf32x3(e, 80) }
    }
}

/// KEYRIG
#[derive(Clone, Copy, Debug, Default)]
pub struct Keyrig {
    pub slot: i32,
    pub frame: i32,
    pub flags: u32,
    pub npts: u32,
    pub p: [f64; 3],
    pub q: [f32; 4],
}
impl Keyrig {
    pub fn put(&self, b: &mut Buf) {
        b.i32(self.slot);
        b.i32(self.frame);
        b.u32(self.flags);
        b.u32(self.npts);
        b.f64s(&self.p);
        b.f32s(&self.q);
    }
    pub fn get(e: &[u8]) -> Keyrig {
        Keyrig { slot: ri32(e, 0), frame: ri32(e, 4), flags: ru32(e, 8), npts: ru32(e, 12), p: rf64x3(e, 16), q: rf32x4(e, 40) }
    }
}

/// OBS: an observation of the newest frame
#[derive(Clone, Copy, Debug)]
pub struct Obs {
    pub id: i32,
    pub cam: u8,
    pub kind: u8,
    pub state: u8,
    pub flags: u8,
    pub px: [f32; 2],
    pub r: [f32; 2],
}
impl Obs {
    pub fn put(&self, b: &mut Buf) {
        b.i32(self.id);
        b.u8(self.cam);
        b.u8(self.kind);
        b.u8(self.state);
        b.u8(self.flags);
        b.f32s(&self.px);
        b.f32s(&self.r);
    }
    pub fn get(e: &[u8]) -> Obs {
        Obs { id: ri32(e, 0), cam: e[4], kind: e[5], state: e[6], flags: e[7], px: [rf32(e, 8), rf32(e, 12)], r: [rf32(e, 16), rf32(e, 20)] }
    }
}

/// POINT
#[derive(Clone, Copy, Debug)]
pub struct Point {
    pub id: i32,
    pub kind: u8,
    pub flags: u8,
    pub nobs: u16,
    pub host: i32,
    pub born: i32,
    pub anchor: [f32; 3],
    pub dir: [f32; 3],
    pub rho: f32,
    pub sr: f32,
}
impl Point {
    pub fn put(&self, b: &mut Buf) {
        b.i32(self.id);
        b.u8(self.kind);
        b.u8(self.flags);
        b.u16(self.nobs);
        b.i32(self.host);
        b.i32(self.born);
        b.f32s(&self.anchor);
        b.f32s(&self.dir);
        b.f32(self.rho);
        b.f32(self.sr);
    }
    pub fn get(e: &[u8]) -> Point {
        Point { id: ri32(e, 0), kind: e[4], flags: e[5], nobs: ru16(e, 6), host: ri32(e, 8), born: ri32(e, 12), anchor: rf32x3(e, 16), dir: rf32x3(e, 28), rho: rf32(e, 40), sr: rf32(e, 44) }
    }
}

/// SEG: a segment of the trajectory
#[derive(Clone, Copy, Debug, Default)]
pub struct Seg {
    pub seg: u32,
    pub first: i32,
    pub last: i32,
    pub end: u32,
    pub kept: u32,
    pub removed: u32,
    pub psi: f64,
    pub tau: [f64; 3],
}
impl Seg {
    pub fn put(&self, b: &mut Buf) {
        b.u32(self.seg);
        b.i32(self.first);
        b.i32(self.last);
        b.u32(self.end);
        b.u32(self.kept);
        b.u32(self.removed);
        b.f64(self.psi);
        b.f64s(&self.tau);
    }
    pub fn get(e: &[u8]) -> Seg {
        Seg { seg: ru32(e, 0), first: ri32(e, 4), last: ri32(e, 8), end: ru32(e, 12), kept: ru32(e, 16), removed: ru32(e, 20), psi: rf64(e, 24), tau: rf64x3(e, 32) }
    }
}

/// TIE: a tie point made in a place rig
#[derive(Clone, Copy, Debug)]
pub struct Tie {
    pub id: i32,
    pub rig_frame: i32,
    pub cam: u8,
    pub cam2: u8,
    pub px: [f32; 2],
    pub px2: [f32; 2],
    pub file_id: i32,
}
impl Tie {
    pub fn put(&self, b: &mut Buf) {
        b.i32(self.id);
        b.i32(self.rig_frame);
        b.u8(self.cam);
        b.u8(self.cam2);
        b.u16(0);
        b.f32s(&self.px);
        b.f32s(&self.px2);
        b.i32(self.file_id);
    }
    pub fn get(e: &[u8]) -> Tie {
        Tie { id: ri32(e, 0), rig_frame: ri32(e, 4), cam: e[8], cam2: e[9], px: [rf32(e, 12), rf32(e, 16)], px2: [rf32(e, 20), rf32(e, 24)], file_id: ri32(e, 28) }
    }
}

/// Writes a record: the header, then messages (compressed above a small size).
pub struct Writer<W: Write> {
    w: W,
    scratch: Vec<u8>,
    level: Compression,
}

impl<W: Write> Writer<W> {
    /// `header`: lines `key=value`
    pub fn new(mut w: W, header: &str) -> io::Result<Self> {
        w.write_all(MAGIC)?;
        w.write_all(&(header.len() as u32).to_le_bytes())?;
        w.write_all(header.as_bytes())?;
        Ok(Writer { w, scratch: Vec::new(), level: Compression::fast() })
    }
    /// one message; `flags`: GAP or 0 (COMPRESSED is set here)
    pub fn message(&mut self, ty: u8, flags: u8, frame: u32, payload: &[u8]) -> io::Result<()> {
        let (body, fl): (&[u8], u8) = if payload.len() >= 256 {
            self.scratch.clear();
            let mut e = DeflateEncoder::new(std::mem::take(&mut self.scratch), self.level);
            e.write_all(payload)?;
            self.scratch = e.finish()?;
            if self.scratch.len() < payload.len() {
                (&self.scratch, flags | COMPRESSED)
            } else {
                (payload, flags & !COMPRESSED)
            }
        } else {
            (payload, flags & !COMPRESSED)
        };
        let mut h = [0u8; 12];
        h[0..4].copy_from_slice(&(body.len() as u32).to_le_bytes());
        h[4] = ty;
        h[5] = fl;
        h[8..12].copy_from_slice(&frame.to_le_bytes());
        self.w.write_all(&h)?;
        self.w.write_all(body)
    }
    pub fn flush(&mut self) -> io::Result<()> {
        self.w.flush()
    }
    pub fn into_inner(self) -> W {
        self.w
    }
}

/// The head of a message and where its payload is in the file.
#[derive(Clone, Copy, Debug)]
pub struct MsgHead {
    pub off: u64,
    pub len: u32,
    pub ty: u8,
    pub flags: u8,
    pub frame: u32,
}

/// Reads the magic and the header text; the offset of the first message. Err: not a record (or not yet whole).
pub fn read_header<R: Read + Seek>(r: &mut R) -> io::Result<(String, u64)> {
    r.seek(SeekFrom::Start(0))?;
    let mut m = [0u8; 12];
    r.read_exact(&mut m)?;
    if &m[0..8] != MAGIC {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "not a srif-viz record"));
    }
    let n = u32::from_le_bytes([m[8], m[9], m[10], m[11]]) as usize;
    if n > (1 << 24) {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "header too long"));
    }
    let mut t = vec![0u8; n];
    r.read_exact(&mut t)?;
    Ok((String::from_utf8_lossy(&t).into_owned(), 12 + n as u64))
}

/// The heads of the complete messages from offset `from` to the end of the file as it is now (`file_len`); the
/// offset where the next scan continues. A message whose payload is not whole yet (a record being written) ends
/// the scan without an error.
pub fn scan<R: Read + Seek>(r: &mut R, from: u64, file_len: u64, out: &mut Vec<MsgHead>) -> io::Result<u64> {
    let mut at = from;
    let mut h = [0u8; 12];
    loop {
        if at + 12 > file_len {
            return Ok(at);
        }
        r.seek(SeekFrom::Start(at))?;
        r.read_exact(&mut h)?;
        let len = u32::from_le_bytes([h[0], h[1], h[2], h[3]]);
        if at + 12 + len as u64 > file_len {
            return Ok(at);
        }
        out.push(MsgHead { off: at + 12, len, ty: h[4], flags: h[5], frame: u32::from_le_bytes([h[8], h[9], h[10], h[11]]) });
        at += 12 + len as u64;
    }
}

/// The payload of a message, decompressed.
pub fn payload<R: Read + Seek>(r: &mut R, m: &MsgHead) -> io::Result<Vec<u8>> {
    r.seek(SeekFrom::Start(m.off))?;
    let mut b = vec![0u8; m.len as usize];
    r.read_exact(&mut b)?;
    if m.flags & COMPRESSED == 0 {
        return Ok(b);
    }
    let mut out = Vec::with_capacity(b.len() * 3);
    flate2::read::DeflateDecoder::new(&b[..]).read_to_end(&mut out)?;
    Ok(out)
}

/// The value of `key` in a header text.
pub fn header_get<'a>(header: &'a str, key: &str) -> Option<&'a str> {
    header.lines().find_map(|l| {
        let (k, v) = l.split_once('=')?;
        (k.trim() == key).then_some(v.trim())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip() {
        let mut b = Buf::new();
        Head { t: 1.5, origin: [1.0, 2.0, 3.0], seg: 2, nobs: 7, npts: 9, ngate: 1, flags: head::SOLVED }.put(&mut b);
        let at = b.begin(sec::OBS, size::OBS);
        for i in 0..300 {
            Obs { id: i, cam: (i % 3) as u8, kind: kind::PHOTO, state: state::GATED, flags: obs::NEW, px: [i as f32, 2.0], r: [0.25, f32::NAN] }.put(&mut b);
        }
        b.end(at);
        let at = b.begin(sec::POINT, size::POINT);
        Point { id: 5, kind: kind::TIE, flags: pt::TRI, nobs: 4, host: 3, born: 2, anchor: [1.0, 2.0, 3.0], dir: [0.0, 0.0, 1.0], rho: 0.5, sr: 0.01 }.put(&mut b);
        b.end(at);
        b.text("hello");
        let mut w = Writer::new(std::io::Cursor::new(Vec::new()), "a=1\nname = x y\n").unwrap();
        w.message(msg::FRAME, 0, 42, &b.0).unwrap();
        w.message(msg::END, GAP, 43, &[]).unwrap();
        let bytes = w.into_inner().into_inner();
        // a truncated copy (a record being written) gives the first message only
        for cut in [bytes.len(), bytes.len() - 5] {
            let mut c = std::io::Cursor::new(bytes[..cut].to_vec());
            let (h, off) = read_header(&mut c).unwrap();
            assert_eq!(header_get(&h, "name"), Some("x y"));
            let mut ms = Vec::new();
            let end = scan(&mut c, off, cut as u64, &mut ms).unwrap();
            assert_eq!(ms.len(), if cut == bytes.len() { 2 } else { 1 });
            assert_eq!(end as usize, if cut == bytes.len() { cut } else { bytes.len() - 12 });
            assert_eq!((ms[0].ty, ms[0].frame), (msg::FRAME, 42));
            assert!(ms[0].flags & COMPRESSED != 0);
            let p = payload(&mut c, &ms[0]).unwrap();
            assert_eq!(p, b.0);
            let h = Head::get(find(&p, sec::HEAD).unwrap().data);
            assert_eq!((h.t, h.origin, h.seg, h.ngate), (1.5, [1.0, 2.0, 3.0], 2, 1));
            let o = find(&p, sec::OBS).unwrap();
            assert_eq!(o.count, 300);
            let o7 = Obs::get(o.entries().nth(7).unwrap());
            assert_eq!((o7.id, o7.cam, o7.state, o7.px[0]), (7, 1, state::GATED, 7.0));
            assert!(o7.r[1].is_nan());
            let q = Point::get(find(&p, sec::POINT).unwrap().data);
            assert_eq!((q.id, q.kind, q.nobs, q.host, q.rho), (5, kind::TIE, 4, 3, 0.5));
            assert_eq!(find(&p, sec::TEXT).unwrap().text(), "hello");
        }
    }
}
