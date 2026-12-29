//! Shared-workload benchmark (#185): the ten inputs every runtime's
//! benchmark pins (asciichem-ruby benchmarks/README.md). Measures
//! parse and parse + text render over fixed time budgets, so a fast
//! and a slow engine both get stable per-input numbers. The benchmark
//! workflow runs this on a clean runner; the numbers feed the site's
//! performance guide.
//!
//! Run manually:
//!   cargo run --release --example workload
//!
//! BENCH_SECONDS (default 2) sets the time budget per suite.

use std::hint::black_box;
use std::time::{Duration, Instant};

const WORKLOAD: [&str; 10] = [
    "H_2O",
    "Ca^2+",
    "SO_4^2-",
    "(R)-CH_3CH(OH)COOH",
    "2H_2 + O_2 -> 2H_2O",
    "N_2 + 3H_2 <=>[Fe][400C] 2NH_3",
    "C1-C-C-C-C-C1",
    "CH_3-CH_2-OH",
    "^14C @name(\"carbon-14\") @cas(\"14104-86-4\")",
    "A ->[heat] B ->[cool] C",
];

fn measure(label: &str, budget: Duration, mut f: impl FnMut(&str)) {
    for source in WORKLOAD {
        f(source); // warm-up + correctness gate
    }
    let mut iterations: u64 = 0;
    let started = Instant::now();
    let mut elapsed = Duration::ZERO;
    while elapsed < budget {
        for source in WORKLOAD {
            f(source);
        }
        iterations += 1;
        elapsed = started.elapsed();
    }
    let total = iterations * WORKLOAD.len() as u64;
    let per_input = elapsed.as_secs_f64() / total as f64;
    let label = format!("{label}:");
    println!(
        "{label:<12}{iterations:>6} batches of 10 in {:5.2} s → {:7.1} µs/input ({:.0} inputs/s)",
        elapsed.as_secs_f64(),
        per_input * 1e6,
        1.0 / per_input
    );
}

fn main() {
    let budget = std::env::var("BENCH_SECONDS")
        .ok()
        .and_then(|value| value.parse::<f64>().ok())
        .map(Duration::from_secs_f64)
        .unwrap_or(Duration::from_secs(2));
    println!(
        "AsciiChem {} — Rust {} — shared workload ({} inputs), {} s per suite",
        env!("CARGO_PKG_VERSION"),
        std::env::consts::ARCH,
        WORKLOAD.len(),
        budget.as_secs_f64()
    );
    measure("parse", budget, |source| {
        let _ = black_box(asciichem::parse_nodes(black_box(source)));
    });
    measure("round-trip", budget, |source| {
        let _ = black_box(asciichem::parse_to_text(black_box(source)));
    });
}
