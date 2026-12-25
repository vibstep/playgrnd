//! srif-eval: trajectory evaluation for the run scripts, with the printed lines of the Python tools it replaces.
//!   srif-eval ate <ground truth dir> <trajectory> ...            = python3 eval_traj.py <ground truth dir> <trajectory> ...
//!   srif-eval rpe <pgt.txt> <window s> <step s> <trajectory> ... = python3 tools/rpetime.py <pgt.txt> <window s> <step s> <trajectory> ...
//!       (--interp [--snap], not in the Python tool: ground truth at some times only, estimate interpolated there,
//!       or windows moved to the ground-truth times that have an estimate; see rpe.rs)
//!   srif-eval fpv <groundtruth.txt> <trajectory> ...             the relative error of the UZH-FPV leader board
//!       (rpg_trajectory_evaluation's relative error over sub-trajectories of 40 .. 120 m; fpv.rs)
//! Results go to the standard output. An error ends the run with exit status 1 and, on the standard error, the last
//! line that the Python tool prints for the same failure (the run scripts keep the last line of both streams).
//! SRIF_EVAL_DIGITS=<n> prints every number with n significant digits in exponent notation (comparison of
//! implementations beyond the printed digits).

mod ate;
mod fpv;
mod np;
mod plot;
mod rpe;

use std::io::Write;

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    let r = match argv.first().map(String::as_str) {
        Some("ate") => ate::run(&argv[1..], &mut out),
        Some("rpe") => rpe::run(&argv[1..], &mut out),
        Some("fpv") => fpv::run(&argv[1..], &mut out),
        _ => Err(format!("usage: {}\n       {}\n       {}", ate::USAGE, rpe::USAGE, fpv::USAGE)),
    };
    let _ = out.flush();
    if let Err(e) = r {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
