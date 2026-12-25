//! Where the viewer takes the images from: the recording itself (the JPEG bytes as stored, feature `vrs`), or the
//! PNG folders `<dir>/cam<c>/data/`. An image there is the one `<dir>/cam<c>/data.csv` names for the frame's time
//! (lines `t_ns,file`: recordings whose files are not named by the time the estimator uses, a counter or the
//! camera's own clock), else `<t_ns>.png`. The bytes go to the browser unchanged.

/// the images of a mav0 folder: per camera the lines of its `data.csv`, by time (empty: no such file)
pub struct PngDir {
    dir: String,
    names: Vec<Vec<(i64, String)>>,
}

/// a time of `data.csv` is the frame's when it is this near (the estimator's times went through seconds)
const CSV_TOL_NS: i64 = 2_000_000;

impl PngDir {
    pub fn open(dir: &str) -> PngDir {
        let mut names = Vec::new();
        for c in 0..8 {
            let mut v: Vec<(i64, String)> = Vec::new();
            if let Ok(txt) = std::fs::read_to_string(format!("{}/cam{}/data.csv", dir, c)) {
                for l in txt.lines() {
                    let mut it = l.split(',');
                    if let (Some(t), Some(f)) = (it.next(), it.next()) {
                        let f = f.trim();
                        // (a plain file name only: nothing that leaves the folder)
                        if let (Ok(t), true) = (t.trim().parse::<i64>(), !f.is_empty() && !f.contains('/') && !f.contains("..")) {
                            v.push((t, f.to_string()));
                        }
                    }
                }
                v.sort();
            }
            names.push(v);
        }
        PngDir { dir: dir.to_string(), names }
    }
    fn file(&self, cam: usize, t_ns: i64) -> String {
        if let Some(v) = self.names.get(cam).filter(|v| !v.is_empty()) {
            let k = v.partition_point(|e| e.0 < t_ns);
            let near = [k.checked_sub(1), Some(k)].into_iter().flatten().filter_map(|i| v.get(i)).min_by_key(|e| (e.0 - t_ns).abs());
            if let Some(e) = near.filter(|e| (e.0 - t_ns).abs() <= CSV_TOL_NS) {
                return format!("{}/cam{}/data/{}", self.dir, cam, e.1);
            }
        }
        format!("{}/cam{}/data/{}.png", self.dir, cam, t_ns)
    }
}

pub enum Images {
    None,
    Png(PngDir),
    #[cfg(feature = "vrs")]
    Vrs(srif_vrs::Recording),
}

impl Images {
    #[cfg(feature = "vrs")]
    pub fn vrs(path: &str) -> Result<Images, String> {
        let r = srif_vrs::Recording::open(path)?;
        r.set_max_readers(4);
        Ok(Images::Vrs(r))
    }
    #[cfg(not(feature = "vrs"))]
    pub fn vrs(path: &str) -> Result<Images, String> {
        Err(format!("{}: this srif-viz was built without the feature vrs (build with --features srif-viz/vrs)", path))
    }

    pub fn what(&self) -> &'static str {
        match self {
            Images::None => "none",
            Images::Png(_) => "png",
            #[cfg(feature = "vrs")]
            Images::Vrs(_) => "vrs",
        }
    }

    /// the image of camera `cam` (0, 1 grey left / right; 2 colour) taken at `t_ns`: its bytes and their type
    pub fn get(&self, cam: usize, t_ns: i64) -> Option<(Vec<u8>, &'static str)> {
        match self {
            Images::None => None,
            Images::Png(d) => std::fs::read(d.file(cam, t_ns)).ok().map(|b| (b, "image/png")),
            #[cfg(feature = "vrs")]
            Images::Vrs(r) => {
                use srif_vrs::StreamId;
                // the grey cameras share a time stamp (within 1 ms); the colour camera runs at its own rate: the
                // record nearest to the frame, at most 60 ms away
                let (id, tol) = match cam {
                    0 => (StreamId::SLAM_LEFT, srif_vrs::NAME_TOL_NS),
                    1 => (StreamId::SLAM_RIGHT, srif_vrs::NAME_TOL_NS),
                    2 => (StreamId::RGB, 60_000_000),
                    _ => return None,
                };
                let i = r.index_at(id, t_ns, tol)?;
                let (b, _) = r.encoded(id, i).ok()?;
                if b.is_empty() {
                    return None;
                }
                Some((b, "image/jpeg"))
            }
        }
    }
}
