//! (SEMLIVE) The live source of the label maps: one child process (a label-map server such as tools/sem_server.py,
//! started with `sh -c <command>`) and one worker thread that owns its stdin and stdout. The estimator sends requests
//! to the worker through a channel; the worker writes each one to the child, reads the child's record and sends it
//! back through a second channel. Switches, protocol and how the records are applied: the head of photo/sem.rs.
use std::io::{BufRead, BufReader, Read, Write};
use std::process::{Child, Command, Stdio};
use std::sync::mpsc::{self, Receiver, RecvError, Sender, TryRecvError};
use std::sync::Mutex;
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

/// bytes of a request's head: u64 time (ns), u8 camera, u16 width, u16 height (little-endian)
pub const REQ_HEAD: usize = 13;
/// bytes of a record's head: u64 time (ns), u8 camera
pub const REC_HEAD: usize = 9;
/// longest header line read from the child (bytes)
const HDR_MAX: u64 = 256;
/// how long a child whose output has closed is given to exit before it is killed
const EXIT_GRACE: Duration = Duration::from_secs(5);

/// a request: the raw 8-bit image (row-major, w * h bytes) of a camera at a frame time
#[derive(Clone, Debug)]
pub struct Req {
    pub t_ns: u64,
    pub cam: u8,
    pub w: u16,
    pub h: u16,
    pub px: Vec<u8>,
}

/// a record of the child: time and camera of its request, the class ids
#[derive(Clone, Debug, PartialEq)]
pub struct Rec {
    pub t_ns: u64,
    pub cam: u8,
    pub lab: Vec<u8>,
}

/// what the worker sends back
#[derive(Debug)]
pub enum Msg {
    /// the child's header line, parsed: cell, cells per row, per column, cameras
    Hdr(usize, usize, usize, usize),
    Rec(Rec),
    /// the child can serve no more: why (the child's pipes are closed and it has been waited for)
    End(String),
}

/// the head of a request
pub fn req_head(r: &Req) -> [u8; REQ_HEAD] {
    let mut b = [0u8; REQ_HEAD];
    b[0..8].copy_from_slice(&r.t_ns.to_le_bytes());
    b[8] = r.cam;
    b[9..11].copy_from_slice(&r.w.to_le_bytes());
    b[11..13].copy_from_slice(&r.h.to_le_bytes());
    b
}

/// a request written to `out` (head, then the pixels), flushed
pub fn write_req<W: Write>(out: &mut W, r: &Req) -> std::io::Result<()> {
    out.write_all(&req_head(r))?;
    out.write_all(&r.px)?;
    out.flush()
}

/// a record of `REC_HEAD + n` bytes
pub fn decode_rec(b: &[u8]) -> Rec {
    let mut tb = [0u8; 8];
    tb.copy_from_slice(&b[0..8]);
    Rec { t_ns: u64::from_le_bytes(tb), cam: b[8], lab: b[REC_HEAD..].to_vec() }
}

/// the record's bytes as in the label-map file (and as the child writes it)
pub fn encode_rec(r: &Rec) -> Vec<u8> {
    let mut b = Vec::with_capacity(REC_HEAD + r.lab.len());
    b.extend_from_slice(&r.t_ns.to_le_bytes());
    b.push(r.cam);
    b.extend_from_slice(&r.lab);
    b
}

/// the header line `SEMMASK1 <cell> <W> <H> <ncam>` (with its newline): cell, W, H, ncam, as the file's
pub fn parse_hdr(line: &[u8]) -> Result<(usize, usize, usize, usize), String> {
    let s = super::sem::Sem::parse(line)?;
    if !s.t.is_empty() {
        return Err("bytes after the header line".to_string());
    }
    Ok((s.cell, s.w, s.h, s.ncam))
}

/// what to do at a frame about a new map (`Live::decide`)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plan {
    /// not a map frame, or the source is gone
    None,
    /// submit this frame's images
    Submit,
    /// (asynchronous) the previous map is still being computed: skipped
    Skip,
    /// (deterministic) wait for the records of the previous map, then submit
    WaitSubmit,
}

/// the map frames: every `every`-th frame by index; `busy`: records of an earlier map have not arrived; `det`: the
/// deterministic mode (SEMDELAY > 0) never skips a map frame, it waits
pub fn decide(fid: i32, every: i32, busy: bool, det: bool, alive: bool) -> Plan {
    if !alive || every <= 0 || fid < 0 || fid % every != 0 {
        Plan::None
    } else if !busy {
        Plan::Submit
    } else if det {
        Plan::WaitSubmit
    } else {
        Plan::Skip
    }
}

/// the child and the worker
pub struct Live {
    pub cmd: String,
    tx: Option<Sender<Req>>,
    /// (in a mutex: the front end's state is shared with the parallel loops, and a receiver is not `Sync`)
    rx: Mutex<Receiver<Msg>>,
    th: Option<JoinHandle<String>>,
    /// the child's exit status (after `finish`)
    pub status: String,
}

impl std::fmt::Debug for Live {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Live({:?})", self.cmd)
    }
}

impl Live {
    /// starts `sh -c <cmd>` with piped stdin and stdout (stderr: the estimator's) and the worker; the header is the
    /// first message of `rx`
    pub fn start(cmd: &str) -> Result<Live, String> {
        let child = Command::new("sh").arg("-c").arg(cmd).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::inherit()).spawn().map_err(|e| format!("cannot start 'sh -c {}': {}", cmd, e))?;
        let (tx, rq) = mpsc::channel::<Req>();
        let (rtx, rx) = mpsc::channel::<Msg>();
        let th = std::thread::Builder::new().name("semlive".to_string()).spawn(move || worker(child, rq, rtx)).map_err(|e| format!("cannot start the worker thread: {}", e))?;
        Ok(Live { cmd: cmd.to_string(), tx: Some(tx), rx: Mutex::new(rx), th: Some(th), status: String::new() })
    }
    /// the next message (blocking); Err when the worker has ended and every message is taken
    pub fn recv(&self) -> Result<Msg, RecvError> {
        self.rx.lock().map_err(|_| RecvError)?.recv()
    }
    /// the next message if one has arrived
    pub fn try_recv(&self) -> Result<Msg, TryRecvError> {
        self.rx.lock().map_err(|_| TryRecvError::Disconnected)?.try_recv()
    }
    /// a request to the worker; false when the worker is gone
    pub fn send(&self, r: Req) -> bool {
        self.tx.as_ref().map_or(false, |t| t.send(r).is_ok())
    }
    /// the end: the request channel closed (the worker answers the requests queued, closes the child's stdin and waits
    /// for it), the worker joined; the messages not taken yet can still be received. Idempotent.
    pub fn finish(&mut self) {
        self.tx = None;
        if let Some(th) = self.th.take() {
            self.status = th.join().unwrap_or_else(|_| "the worker thread failed".to_string());
        }
    }
}

impl Drop for Live {
    fn drop(&mut self) {
        self.finish();
    }
}

/// the child's end: its stdin closed (by the caller), then waited for; when `grace`, killed if it has not exited
/// within EXIT_GRACE (its output closed or a protocol error: it is not serving any more)
fn reap(child: &mut Child, grace: bool) -> String {
    if grace {
        let t0 = Instant::now();
        loop {
            match child.try_wait() {
                Ok(Some(_)) => break,
                Ok(None) if t0.elapsed() < EXIT_GRACE => std::thread::sleep(Duration::from_millis(20)),
                _ => {
                    let _ = child.kill();
                    break;
                }
            }
        }
    }
    match child.wait() {
        Ok(st) => match (st.code(), std::os::unix::process::ExitStatusExt::signal(&st)) {
            (Some(c), _) => format!("exit {}", c),
            (None, Some(s)) => format!("signal {}", s),
            _ => format!("{}", st),
        },
        Err(e) => format!("not waited for ({})", e),
    }
}

/// the worker: the header line, then one record per request, in order; returns the child's exit status
fn worker(mut child: Child, rq: Receiver<Req>, tx: Sender<Msg>) -> String {
    let mut stdin = child.stdin.take();
    let mut rd = BufReader::new(child.stdout.take().expect("piped stdout"));
    let mut line = Vec::new();
    let hdr = match (&mut rd).take(HDR_MAX).read_until(b'\n', &mut line) {
        Ok(0) | Err(_) => Err("the label-map process ended before its header line".to_string()),
        Ok(_) if line.last() != Some(&b'\n') => Err(format!("no header line within {} bytes: '{}'", HDR_MAX, String::from_utf8_lossy(&line).trim_end())),
        Ok(_) => parse_hdr(&line),
    };
    let n = match hdr {
        Ok((cell, w, h, ncam)) => {
            let _ = tx.send(Msg::Hdr(cell, w, h, ncam));
            w * h
        }
        Err(e) => {
            drop(stdin);
            let st = reap(&mut child, true);
            let _ = tx.send(Msg::End(format!("{} (child {})", e, st)));
            return st;
        }
    };
    let mut why: Option<String> = None;
    let mut done = 0usize;
    while let Ok(r) = rq.recv() {
        let w = match stdin.as_mut() {
            Some(w) => w,
            None => break,
        };
        if let Err(e) = write_req(w, &r) {
            why = Some(format!("request {} could not be written: {}", done, e));
            break;
        }
        let mut b = vec![0u8; REC_HEAD + n];
        if let Err(e) = rd.read_exact(&mut b) {
            why = Some(format!("no record for request {} (the label-map process closed its output: {})", done, e));
            break;
        }
        let rec = decode_rec(&b);
        if rec.t_ns != r.t_ns || rec.cam != r.cam {
            why = Some(format!("record {} is for time {} ns camera {}, the request was for {} ns camera {}", done, rec.t_ns, rec.cam, r.t_ns, r.cam));
            break;
        }
        done += 1;
        if tx.send(Msg::Rec(rec)).is_err() {
            break;
        }
    }
    drop(stdin);
    let st = reap(&mut child, why.is_some());
    if let Some(w) = why {
        let _ = tx.send(Msg::End(format!("{} (child {})", w, st)));
    }
    st
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encoding() {
        let r = Req { t_ns: 0x0102_0304_0506_0708, cam: 1, w: 640, h: 480, px: vec![7u8; 4] };
        let h = req_head(&r);
        assert_eq!(h, [8, 7, 6, 5, 4, 3, 2, 1, 1, 128, 2, 224, 1]);
        let mut v = Vec::new();
        write_req(&mut v, &r).unwrap();
        assert_eq!(v.len(), REQ_HEAD + 4);
        assert_eq!(&v[REQ_HEAD..], &[7, 7, 7, 7]);
        let rec = Rec { t_ns: 83_670_811_337_000, cam: 1, lab: vec![0, 1, 2, 6, 9] };
        let b = encode_rec(&rec);
        assert_eq!(b.len(), REC_HEAD + 5);
        assert_eq!(decode_rec(&b), rec);
        // a record as the label-map file has it
        let mut f = b"SEMMASK1 8 5 1 2\n".to_vec();
        f.extend_from_slice(&b);
        let s = super::super::sem::Sem::parse(&f).unwrap();
        assert_eq!((s.t[0], s.cam[0], &s.lab[0][..]), (rec.t_ns as i64, 1, &rec.lab[..]));
        assert_eq!(parse_hdr(b"SEMMASK1 8 80 60 2\n").unwrap(), (8, 80, 60, 2));
        assert!(parse_hdr(b"SEMMASK1 8 80 60\n").is_err());
        assert!(parse_hdr(b"hello\n").is_err());
    }

    #[test]
    fn map_frames() {
        // every 20th frame by index; the asynchronous mode skips while busy, the deterministic one waits
        let sub: Vec<i32> = (0..100).filter(|&f| decide(f, 20, false, false, true) == Plan::Submit).collect();
        assert_eq!(sub, vec![0, 20, 40, 60, 80]);
        assert_eq!(decide(40, 20, true, false, true), Plan::Skip);
        assert_eq!(decide(40, 20, true, true, true), Plan::WaitSubmit);
        assert_eq!(decide(41, 20, true, true, true), Plan::None);
        assert_eq!(decide(40, 20, false, true, false), Plan::None);
        assert_eq!(decide(7, 1, false, false, true), Plan::Submit);
        // a busy worker at every map frame: map frames alternate in the asynchronous mode when a map takes 20 to 39
        // frames (simulated: busy until the frame its records arrive)
        let (mut busy_until, mut got) = (-1i32, Vec::new());
        for f in 0..200 {
            if decide(f, 20, f < busy_until, false, true) == Plan::Submit {
                got.push(f);
                busy_until = f + 25;
            }
        }
        assert_eq!(got, vec![0, 40, 80, 120, 160]);
    }

    /// a child that answers `k` requests of a 4 x 3 image with all-zero maps of 2 x 2 cells, then exits
    fn stub(k: usize) -> String {
        format!("printf 'SEMMASK1 2 2 2 2\\n'; i=0; while [ $i -lt {} ]; do dd bs=9 count=1 iflag=fullblock status=none; dd bs=16 count=1 iflag=fullblock status=none of=/dev/null; head -c 4 /dev/zero; i=$((i+1)); done", k)
    }

    fn req(t: u64, cam: u8) -> Req {
        Req { t_ns: t, cam, w: 4, h: 3, px: vec![200u8; 12] }
    }

    #[test]
    fn round_trip_with_a_stub() {
        let mut l = Live::start(&stub(3)).unwrap();
        match l.recv().unwrap() {
            Msg::Hdr(c, w, h, n) => assert_eq!((c, w, h, n), (2, 2, 2, 2)),
            m => panic!("{:?}", m),
        }
        for (t, c) in [(1_000u64, 0u8), (1_000, 1), (2_000, 0)] {
            assert!(l.send(req(t, c)));
            match l.recv().unwrap() {
                Msg::Rec(r) => assert_eq!(r, Rec { t_ns: t, cam: c, lab: vec![0; 4] }),
                m => panic!("{:?}", m),
            }
        }
        // the stub has exited: the fourth request ends the worker with one message, then the channel closes
        assert!(l.send(req(3_000, 0)));
        match l.recv().unwrap() {
            Msg::End(w) => assert!(w.contains("no record for request 3") || w.contains("could not be written"), "{}", w),
            m => panic!("{:?}", m),
        }
        assert!(l.recv().is_err());
        l.finish();
        assert_eq!(l.status, "exit 0");
        // a normal end: the child exits at EOF on its stdin
        let mut l = Live::start(&stub(1)).unwrap();
        assert!(matches!(l.recv().unwrap(), Msg::Hdr(..)));
        assert!(l.send(req(5, 0)));
        assert!(matches!(l.recv().unwrap(), Msg::Rec(_)));
        l.finish();
        assert_eq!(l.status, "exit 0");
        assert!(l.recv().is_err());
    }

    #[test]
    fn child_without_header() {
        for (cmd, what) in [("exit 3", "ended before its header"), ("printf 'SEMMASK1 8 80\\n'", "bad header"), ("printf 'x%.0s' $(seq 300)", "no header line")] {
            let mut l = Live::start(cmd).unwrap();
            match l.recv().unwrap() {
                Msg::End(w) => assert!(w.contains(what), "{}: {}", cmd, w),
                m => panic!("{}: {:?}", cmd, m),
            }
            l.finish();
            assert!(!l.status.is_empty());
        }
    }
}
