#!/usr/bin/env python3
"""nt_patch1.py <core_night dir> : RESTPH (no photometric points while the device is still at rest after a start at
rest). Applied once to a fresh copy of srif/core (= build/srif_u6). Each replacement must match exactly once."""
import sys

D = sys.argv[1]


def rep(path, old, new):
    p = f"{D}/{path}"
    s = open(p).read()
    if s.count(old) != 1:
        sys.exit(f"{path}: {s.count(old)} matches for {old[:60]!r}")
    open(p, "w").write(s.replace(old, new))


# brk.rs: the state of the hold
rep("src/brk.rs", "    pub via_pool: Vec<(i32, crate::mat::V3, crate::mat::V2, f64)>,\n",
    "    pub via_pool: Vec<(i32, crate::mat::V3, crate::mat::V2, f64)>,\n"
    "    /// (srif-night, RESTPH) 0: off or not a start at rest; 1: the start was at rest and the device has not moved\n"
    "    /// since (no photometric points); 2: released. `rest_t`: time of the frame the filter started at rest\n"
    "    pub rest_ph: u8,\n    pub rest_t: f64,\n")
rep("src/brk.rs", "            via_pool: Vec::new(),\n",
    "            via_pool: Vec::new(),\n            rest_ph: 0,\n            rest_t: 0.0,\n")

# start.rs: the three places where the filter starts at rest
old_rest = '                give_up(self, &format!("no parallax, start at rest: {}", msg));\n                self.via_state = 1;\n                return false;\n'
new_rest = '                give_up(self, &format!("no parallax, start at rest: {}", msg));\n                self.via_state = 1;\n                self.rest_hold_on();\n                return false;\n'
rep("src/start.rs", old_rest, new_rest)
old_rest0 = '            give_up(self, &format!("no parallax, start at rest: {}", msg));\n            self.via_state = 1;\n            return false;\n'
new_rest0 = '            give_up(self, &format!("no parallax, start at rest: {}", msg));\n            self.via_state = 1;\n            self.rest_hold_on();\n            return false;\n'
rep("src/start.rs", old_rest0, new_rest0)
rep("src/start.rs",
    '            eprintln!("VIA frame {}: no usable alignment at the end of the grace time, inertial samples quiet: start at rest", back_id);\n',
    '            eprintln!("VIA frame {}: no usable alignment at the end of the grace time, inertial samples quiet: start at rest", back_id);\n            self.rest_hold_on();\n')
# the functions
rep("src/start.rs", "    fn via_fallback(&mut self, ids: &[i32], quiet: bool, back_id: i32) -> bool {\n",
    """    /// (srif-night, RESTPH=1) the filter starts at rest: the photometric front end makes and follows no points until
    /// the inertial samples show that the device moves (`rest_hold_step`). A point made without motion has no
    /// parallax to fix its distance (and at night hardly a stereo match: 3 % of the new points on sequence_4_2), and
    /// on sequence_4_2 such points made during the 2.5 s of rest after the start are what the divergence needs
    /// (report/low_light.md, Fixes). Nothing else changes: the corner tracks are used as before.
    pub fn rest_hold_on(&mut self) {
        if crate::config::env("RESTPH", 0.0) > 0.0 && self.rest_ph == 0 {
            self.rest_ph = 1;
            self.rest_t = self.w.fr.back().map(|f| f.t).unwrap_or(0.0);
            eprintln!("RESTPH: start at rest at t {}: no photometric points until the device moves", crate::fmt::g6(self.rest_t));
        }
    }
    /// (srif-night, RESTPH) the hold ends at the first frame whose inertial samples (those since the previous frame)
    /// show motion: the largest angular rate, less the frame's gyroscope bias, above RESTW (0.25 rad/s) or the sd of
    /// the accelerometer vector above RESTA (0.5 m/s2); or after RESTMAX (10) seconds. Values of sequence_4_2's
    /// start: at rest 0.04-0.14 rad/s and 0.05-0.22 m/s2 per frame, the first moving frames 0.27-0.6 rad/s.
    pub fn rest_hold_step(&mut self, imu: &[crate::nav::Imu], bg: &crate::mat::V3, t: f64) -> bool {
        if self.rest_ph != 1 {
            return false;
        }
        let env = crate::config::env;
        let (mut gm, mut n) = (0.0 as Real, 0usize);
        let (mut s1, mut s2) = (crate::mat::V3::zeros(), crate::mat::V3::zeros());
        for im in imu {
            gm = gm.max((im.w - bg).norm());
            s1 += im.a;
            s2 += im.a.component_mul(&im.a);
            n += 1;
        }
        let sd = if n >= 2 {
            let nf = n as Real;
            let var = s2 / nf - (s1 / nf).component_mul(&(s1 / nf));
            (var[0] + var[1] + var[2]).max(0.0).sqrt()
        } else {
            0.0
        };
        let moving = gm > env("RESTW", 0.25) || sd > env("RESTA", 0.5);
        if moving || t - self.rest_t > f64::from(env("RESTMAX", 10.0)) {
            self.rest_ph = 2;
            eprintln!("RESTPH: released at t {} ({} s after the start; largest rate {} rad/s, accelerometer sd {} m/s2)", crate::fmt::g6(t), crate::fmt::g6(t - self.rest_t), crate::fmt::g6(gm), crate::fmt::g6(sd));
            return false;
        }
        true
    }
    fn via_fallback(&mut self, ids: &[i32], quiet: bool, back_id: i32) -> bool {
""")

# optimize.rs: the hook of the front end
rep("src/optimize.rs",
    "        if self.ph.mode != 0 && self.via_state != 0 && !(self.w.cfg.ph_start > 0.0 && t - self.w.x.t_first < f64::from(self.w.cfg.ph_start)) {\n",
    "        // (srif-night, RESTPH) not while the device is still at rest after a start at rest\n"
    "        let rest_hold = self.rest_ph == 1 && self.rest_hold_step(&f.imu, &f.x.bg, t);\n"
    "        if self.ph.mode != 0 && self.via_state != 0 && !rest_hold && !(self.w.cfg.ph_start > 0.0 && t - self.w.x.t_first < f64::from(self.w.cfg.ph_start)) {\n")
print("patched")
