//! Counters and diagnostics of a run (the statistics members of `Brk` in brk.cpp), printed at the end by `main`.

#[derive(Clone, Debug, Default)]
pub struct Stats {
    /// (INGLOG) lines of the ingestion log made by `ingest_ob`, written (and emptied) by its caller
    pub ilog: Vec<String>,
    /// (INGLOG6) binary records of the rows entered by `ingest_ob`, written (and emptied) by its caller
    pub ibin: Vec<u8>,
    pub n_gate: i64,
    /// (GATEMODE=1) of `n_gate`: the points the newest-frame gate removed, and their observations
    pub n_gate_new: i64,
    pub n_gate_new_obs: i64,
    /// (GATEAUX) rows of an auxiliary camera the newest-frame gate removed alone (no strike)
    pub n_gate_aux: i64,
    /// (GATEAUX=2) strikes given to the points of those rows
    pub n_gate_aux_strike: i64,
    /// (GATEAUXTE) failed rows of an auxiliary camera from an image exposed at or under GATEAUXTE: gated as without
    /// GATEAUX (their points are in `n_gate_new`)
    pub n_gate_aux_short: i64,
    /// (GATETAPER) newest-frame gate: rows judged in the zone (weight between 0 and 1), rows at zero weight
    /// (removed), points dropped by their strikes
    pub n_tap: [i64; 3],
    /// (PHW2GATE) newest-frame gate: observations with a direction weight judged, gated by the isotropic residual,
    /// of those passed by the weighted one, passed by the isotropic residual and gated by the weighted one
    pub w2g: [i64; 4],
    /// (GATE2) observations judged by GATE2 and gated: the newest-frame gate, the gate of the linearization
    pub g2: [i64; 2],
    pub g2i: [i64; 2],
    /// (SIG2) observations whose weight was divided by SIG2
    pub n_sig2: i64,
    /// (STRIKEYOUNG) points dropped young at a strike that STRIKES would have kept; (STRIKEHEAL) strike counts set
    /// back to 0; (STRIKELEAK) strike counts lowered by one; (SIGSTRIKE) observations whose weight was divided by
    /// SIGSTRIKE
    pub n_young: i64,
    pub n_heal: i64,
    pub n_leak: i64,
    pub n_sigs: i64,
    pub n_behind: i64,
    pub n_kf: i64,
    pub n_non_kf: i64,
    pub n_iter: i64,
    pub n_opt: i64,
    pub n_rej: i64,
    pub n_ing: i64,
    pub n_ing_rows: i64,
    // eliminations of dense scalars, [non-keyframe, keyframe]
    pub ret_sum: [f64; 2],
    pub coup_sum: [f64; 2],
    pub ret_w: [f64; 2],
    pub share_sum: [f64; 2],
    pub ret_n: [i64; 2],
    pub pass_n: [i64; 2],
    pub n_drop_imm: i64,
    pub n_proc: i64,
    pub n_obs_all: i64,
    pub n_obs_dead: i64,
    pub n_rehost: i64,
    // lifted points
    pub n_transport: i64,
    pub n_finish: i64,
    pub n_unlift: i64,
    pub n_to_lifted: i64,
    /// (PROB) points admitted to the solve
    pub n_adm: i64,
    // latents: coupling kept / all
    pub lat_kept: f64,
    pub lat_all: f64,
    // (simulation) what a new row says, falsely, about the scale: see ingest_ob
    pub sc_false: f64,
    pub sc_true: f64,
    pub sc_g2: f64,
    pub sc_ga: f64,
    pub sc_ga2: f64,
    pub sc_n: i64,
    // CHK=1
    pub lift_chk: [f64; 2],
    pub lift_chk_row: f64,
    pub lift_chk_back: f64,
    pub lift_chk_t: f64,
    pub lift_chk_q: f64,
    pub cal_chk_t: f64,
    /// camera intrinsics: columns against central differences of the pixel unprojected again (relative, worst and
    /// sum / number), and the error of the first-order model at the current values (whitened units, worst)
    pub intr_chk: f64,
    pub intr_chk_sum: f64,
    pub intr_chk_n: i64,
    pub intr_lin: f64,
    pub intr_at: f64,
    /// inertial calibration against central differences (relative), for [Dg, Da, td, ta]: sensitivity of the
    /// prediction, columns of the factor at a zero residual, at the actual residual; the columns on the two frames
    pub imu_chk: [[f64; 3]; 4],
    pub imu_chk_fr: f64,
    /// (IMURAW) the segments cut from the raw samples against those of the tracks file: worst differences of
    /// duration (s), rate (rad/s), acceleration (m/s^2), and frames whose number of segments differs
    pub raw_chk: [f64; 3],
    pub raw_chk_n: i64,
    /// normal equations against differences of the gradient (camera intrinsics, inertial calibration), worst
    pub sys_chk: [f64; 2],
    /// state of the generator of the random perturbations of the checks
    pub chk_rng: u64,
    /// (FEJ=3) projections made, and left out because the change was above FEJOCMAX: [rows of points, inertial
    /// factors, transports]
    pub n_oc: [i64; 3],
    pub n_oc_skip: [i64; 3],
    /// GAUGE=1 (gauge.rs)
    pub ga: crate::gauge::GaugeStats,
}
impl Stats {
    /// (FEJ=3) is the projection that changes a Jacobian of norm `nj` by `dj` to be made? (kind: 0 rows of a point,
    /// 1 inertial factor, 2 transport); counted, and recorded for the diagnostics
    pub fn oc_ok(&mut self, kind: usize, dj: crate::Real, nj: crate::Real, max: crate::Real) -> bool {
        self.ga.proj(kind, dj, nj);
        let ok = !(max > 0.0 && dj > max * nj);
        if ok {
            self.n_oc[kind] += 1;
        } else {
            self.n_oc_skip[kind] += 1;
        }
        ok
    }
    /// uniform in [-1, 1] (the checks perturb with `Eigen::Random`, which is the C library's `rand`; here a 64-bit
    /// linear congruential generator: the checks do not depend on the sequence)
    pub fn random(&mut self) -> crate::Real {
        self.chk_rng = self.chk_rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (((self.chk_rng >> 11) as f64) / ((1u64 << 52) as f64) - 1.0) as crate::Real
    }
}
