//! Causal holding of points across gaps (HOLD=1; off by default).
//!
//! Without the switch the tracks reader knows the whole file: `Brk::last_fr` holds the last frame in which each
//! track is observed, and a point that has rows and no raw observations stays alive while that frame is still to
//! come (`slide::gone_pt`). That knowledge is an oracle: a point outlives a gap because the file says it returns.
//! With HOLD=1 nothing of the file's future is used:
//!
//!   last_fr          every entry of the reader's tracks starts at -1 and is set, frame by frame before the frame
//!                    is added (main.rs), to the newest frame in which the track has been observed so far. Every
//!                    reader of `last_fr` (slide.rs, hist.rs, photo/sem.rs) then sees the past only. EAGER (which
//!                    needs to know that a track has ended) is refused.
//!   holding          a point of the "O" rows of the tracks file (tracks of another front end, e.g. SIFT; `ok`) that
//!                    has its 3 rows and no raw observations is kept ("held", dormant) instead of being removed, by a
//!                    rule that uses the past only (`Brk::hold_spare`, every slide):
//!                      HOLDT=<s>    (1e9)  at most that long since its last raw observation;
//!                      HOLDGOOD=1   (0)    only if its rows determine it well enough (`Win::hist_good`, HISTSIGB,
//!                                          HISTSIGR);
//!                      HOLDN=<n>    (10000) at most n held points: the least recently observed go first (LRU);
//!                      HOLDCELL=<m> (0: off) and HOLDCELLN=<k> (50): at most k held points per cell of m metres
//!                                          (cell of the newest frame's position when the point was last observed),
//!                                          the least recently observed of a cell go first; applied before HOLDN.
//!                    A point that is not held goes as without the switch (its rows are finished into the dense
//!                    block). The corner tracks of the file and the photometric points are never held.
//!   seen again       an observation of a held point is an ordinary observation of a point with rows (`add_frame`),
//!                    exactly as with the oracle. An observation whose point is gone starts a new point with the same
//!                    identifier (as for a point on probation that left with its frames).
//!   the gap limit    the reader's GAPMAX re-identification is causal (decided at the observation that comes after
//!                    the gap); with HOLD give GAPMAX=30000 so that the filter alone decides.
//!
//! Statistics: one line at the end of the run (`hold_report`): held points per frame (mean, largest), removals by
//! age, quality, cell and budget, re-observations of held points (all, and after more than 30 s).
use crate::brk::Brk;
use crate::config::env;
use crate::fmt::g6;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub struct HoldStats {
    pub n_fr: i64,
    pub sum_held: i64,
    pub max_held: usize,
    pub drop_age: i64,
    pub drop_bad: i64,
    pub drop_cell: i64,
    pub drop_n: i64,
    pub reobs: i64,
    pub reobs30: i64,
    pub gap_sum: f64,
    pub gap_max: f64,
}

#[derive(Default)]
pub struct Hold {
    pub on: bool,
    /// per identifier of the reader: the point comes from "O" rows (it may be held)
    pub ok: Vec<bool>,
    pub t_max: f64,
    pub n_max: usize,
    pub good: bool,
    pub cell: f64,
    pub cell_n: usize,
    /// of every holdable point with rows: time of its newest raw observation, cell key there
    pub last: BTreeMap<i32, (f64, (i64, i64, i64))>,
    /// the points held after the last slide
    pub held: BTreeSet<i32>,
    pub st: HoldStats,
}

impl Hold {
    /// from the environment; `ok` from the reader (empty without "O" rows)
    pub fn setup(ok: Vec<bool>) -> Hold {
        let on = env("HOLD", 0.0) > 0.0;
        if !on {
            return Hold::default();
        }
        let h = Hold {
            on,
            ok,
            t_max: f64::from(env("HOLDT", 1e9)),
            n_max: env("HOLDN", 10000.0).max(0.0) as usize,
            good: env("HOLDGOOD", 0.0) > 0.0,
            cell: f64::from(env("HOLDCELL", 0.0)),
            cell_n: env("HOLDCELLN", 50.0).max(0.0) as usize,
            ..Default::default()
        };
        let n_ok = h.ok.iter().filter(|x| **x).count();
        eprintln!(
            "HOLD: causal last_fr; points of \"O\" rows held after their last raw observation for at most {} s (HOLDT), quality test {} (HOLDGOOD), at most {} (HOLDN, least recently observed go first), cell {} m with at most {} each (HOLDCELL, HOLDCELLN); {} holdable identifiers",
            g6(h.t_max as crate::Real),
            h.good,
            h.n_max,
            g6(h.cell as crate::Real),
            h.cell_n,
            n_ok
        );
        h
    }
    fn key(&self, p: &crate::mat::V3) -> (i64, i64, i64) {
        if self.cell <= 0.0 {
            return (0, 0, 0);
        }
        let c = self.cell;
        ((f64::from(p.x) / c).floor() as i64, (f64::from(p.y) / c).floor() as i64, (f64::from(p.z) / c).floor() as i64)
    }
}

/// (unit-testable core of the rule) candidates (last time, cell key, id) of dormant points that passed age and
/// quality: the ids kept by the per-cell cap and the budget, least recently observed dropped first; counts dropped by
/// cell and by budget
pub(crate) fn hold_select(mut cand: Vec<(f64, (i64, i64, i64), i32)>, cell_on: bool, cell_n: usize, n_max: usize) -> (BTreeSet<i32>, i64, i64) {
    // newest first; ties by identifier
    cand.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal).then(a.2.cmp(&b.2)));
    let mut n_cell = 0i64;
    if cell_on {
        let mut per: BTreeMap<(i64, i64, i64), usize> = BTreeMap::new();
        cand.retain(|c| {
            let e = per.entry(c.1).or_insert(0);
            *e += 1;
            if *e > cell_n {
                n_cell += 1;
                false
            } else {
                true
            }
        });
    }
    let mut n_bud = 0i64;
    if cand.len() > n_max {
        n_bud = (cand.len() - n_max) as i64;
        cand.truncate(n_max);
    }
    (cand.iter().map(|c| c.2).collect(), n_cell, n_bud)
}

impl Brk {
    /// (HOLD, every slide before the points without observations are removed) the identifiers of the points held
    /// now; empty without the switch
    pub fn hold_spare(&mut self) -> BTreeSet<i32> {
        if !self.hold.on {
            return BTreeSet::new();
        }
        let (t, pos) = match self.w.fr.back() {
            Some(f) => (f.t, f.x.p),
            None => return BTreeSet::new(),
        };
        let key_now = self.hold.key(&pos);
        let pt = &self.pt;
        self.hold.last.retain(|id, _| pt.contains_key(id));
        let mut cand: Vec<(f64, (i64, i64, i64), i32)> = Vec::new();
        let (mut d_age, mut d_bad) = (0i64, 0i64);
        for (id, p) in self.pt.iter() {
            let i = *id as usize;
            if *id < 0 || i >= self.hold.ok.len() || !self.hold.ok[i] {
                continue;
            }
            if !p.refs.is_empty() {
                let tl = p.refs.iter().map(|r| self.w.fr[r.fi].t).fold(f64::MIN, f64::max);
                if self.hold.held.contains(id) {
                    if let Some((t0, _)) = self.hold.last.get(id) {
                        let g = tl - t0;
                        self.hold.st.reobs += 1;
                        self.hold.st.reobs30 += (g > 30.0) as i64;
                        self.hold.st.gap_sum += g;
                        self.hold.st.gap_max = self.hold.st.gap_max.max(g);
                    }
                }
                if p.a.nrows() == 3 {
                    self.hold.last.insert(*id, (tl, key_now));
                }
                continue;
            }
            if p.a.nrows() != 3 || p.keep {
                continue;
            }
            let (tl, key) = *self.hold.last.get(id).unwrap_or(&(t, key_now));
            if t - tl > self.hold.t_max {
                d_age += 1;
                continue;
            }
            if self.hold.good && !self.w.hist_good(p) {
                d_bad += 1;
                continue;
            }
            cand.push((tl, key, *id));
        }
        let (keep, d_cell, d_n) = hold_select(cand, self.hold.cell > 0.0, self.hold.cell_n, self.hold.n_max);
        let st = &mut self.hold.st;
        st.drop_age += d_age;
        st.drop_bad += d_bad;
        st.drop_cell += d_cell;
        st.drop_n += d_n;
        st.n_fr += 1;
        st.sum_held += keep.len() as i64;
        st.max_held = st.max_held.max(keep.len());
        self.hold.held = keep.clone();
        keep
    }
    /// the final log line
    pub fn hold_report(&self) {
        if !self.hold.on {
            return;
        }
        let st = &self.hold.st;
        eprintln!(
            "  HOLD: held points per slide mean {} max {}; removed by age {} quality {} cell {} budget {}; held points observed again {} (after more than 30 s {}), mean gap {} s, longest {} s",
            g6((st.sum_held as f64 / st.n_fr.max(1) as f64) as crate::Real),
            st.max_held,
            st.drop_age,
            st.drop_bad,
            st.drop_cell,
            st.drop_n,
            st.reobs,
            st.reobs30,
            g6((st.gap_sum / st.reobs.max(1) as f64) as crate::Real),
            g6(st.gap_max as crate::Real)
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn lru_budget_and_cells() {
        let c = vec![(1.0, (0, 0, 0), 5), (3.0, (0, 0, 0), 7), (2.0, (1, 0, 0), 9), (3.0, (0, 0, 0), 6)];
        // budget 2, no cells: the two most recent (ties by id)
        let (k, nc, nb) = hold_select(c.clone(), false, 0, 2);
        assert_eq!(k.into_iter().collect::<Vec<_>>(), vec![6, 7]);
        assert_eq!((nc, nb), (0, 2));
        // one per cell: 6 (newest of cell 0) and 9
        let (k, nc, nb) = hold_select(c.clone(), true, 1, 10);
        assert_eq!(k.into_iter().collect::<Vec<_>>(), vec![6, 9]);
        assert_eq!((nc, nb), (2, 0));
        // everything fits
        let (k, _, _) = hold_select(c, false, 0, 10);
        assert_eq!(k.len(), 4);
    }
}
