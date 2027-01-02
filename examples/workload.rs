//! Shared-workload benchmark (benchmark contract v1).
//!
//! Reads the vendored `benchmarks/workload.json` (byte-identical with
//! `asciichem-tests/benchmarks/workload.json`), checks every input's
//! canonical Text output, and measures parse and parse + text render.
//!
//! The benchmark workflow runs this on a clean runner and uploads the
//! `asciichem-benchmark/v1` JSON artifact; the numbers feed the site's
//! performance guide.
//!
//! Run manually:
//!   cargo run --release --example workload
//!
//! Environment:
//!   BENCH_WORKLOAD  workload JSON path (default benchmarks/workload.json)
//!   BENCH_SECONDS   total timing budget per suite (default 2)
//!   BENCH_SAMPLES   timed samples per input (default 5)
//!   BENCH_JSON      write the asciichem-benchmark/v1 result to this path

use std::fs;
use std::hint::black_box;
use std::path::PathBuf;
use std::process::Command;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use serde_json::{json, Value};

struct Input {
    id: String,
    source: String,
    expected_text: String,
}

struct Stats {
    samples_us: Vec<f64>,
    mean_us: f64,
    median_us: f64,
    min_us: f64,
    max_us: f64,
    stdev_us: f64,
}

fn round3(value: f64) -> f64 {
    (value * 1000.0).round() / 1000.0
}

fn load_workload() -> Value {
    let path = std::env::var("BENCH_WORKLOAD")
        .map(PathBuf::from)
        .unwrap_or_else(|_| {
            PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("benchmarks")
                .join("workload.json")
        });
    let text = fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("read {}: {error}", path.display()));
    serde_json::from_str(&text).unwrap_or_else(|error| panic!("parse {}: {error}", path.display()))
}

fn inputs_from(workload: &Value) -> Vec<Input> {
    let rows = workload
        .get("inputs")
        .and_then(Value::as_array)
        .expect("workload.inputs");
    rows.iter()
        .map(|row| Input {
            id: row["id"].as_str().expect("input.id").to_string(),
            source: row["source"].as_str().expect("input.source").to_string(),
            expected_text: row["expectedText"]
                .as_str()
                .expect("input.expectedText")
                .to_string(),
        })
        .collect()
}

fn stats(samples_us: &[f64]) -> Stats {
    let mut sorted = samples_us.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).expect("finite timings"));
    let n = sorted.len();
    let mean_us = samples_us.iter().sum::<f64>() / n as f64;
    let median_us = if n % 2 == 1 {
        sorted[n / 2]
    } else {
        (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0
    };
    let variance = samples_us
        .iter()
        .map(|value| (value - mean_us).powi(2))
        .sum::<f64>()
        / n as f64;
    Stats {
        samples_us: samples_us.to_vec(),
        mean_us,
        median_us,
        min_us: sorted[0],
        max_us: sorted[n - 1],
        stdev_us: variance.sqrt(),
    }
}

fn cpu_model() -> String {
    if let Ok(text) = fs::read_to_string("/proc/cpuinfo") {
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("model name") {
                if let Some((_, value)) = rest.split_once(':') {
                    let trimmed = value.trim();
                    if !trimmed.is_empty() {
                        return trimmed.to_string();
                    }
                }
            }
        }
    }
    format!("{} ({} bits)", std::env::consts::ARCH, usize::BITS)
}

fn rustc_version() -> String {
    Command::new("rustc")
        .arg("--version")
        .output()
        .ok()
        .and_then(|output| String::from_utf8(output.stdout).ok())
        .map(|text| text.trim().to_string())
        .filter(|text| !text.is_empty())
        .unwrap_or_else(|| format!("rustc ({})", std::env::consts::ARCH))
}

fn civil_from_days(days: i64) -> (i64, u32, u32) {
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let year = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = mp + if mp < 10 { 3 } else { -9 };
    let year = year + if month <= 2 { 1 } else { 0 };
    (year, month as u32, day as u32)
}

fn iso8601_utc_now() -> String {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_secs())
        .unwrap_or(0);
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let (year, month, day) = civil_from_days(days);
    let hour = rem / 3600;
    let minute = (rem % 3600) / 60;
    let second = rem % 60;
    format!("{year:04}-{month:02}-{day:02}T{hour:02}:{minute:02}:{second:02}Z")
}

fn measure_suite(
    name: &str,
    inputs: &[Input],
    budget: f64,
    samples: usize,
    mut f: impl FnMut(&str),
) -> Value {
    let slot = budget / (samples * inputs.len()) as f64;
    assert!(slot > 0.0, "BENCH_SECONDS too small: sample slot {slot} s");
    let mut per_input: Vec<Vec<f64>> = vec![Vec::with_capacity(samples); inputs.len()];
    for _ in 0..samples {
        for (index, input) in inputs.iter().enumerate() {
            let mut iterations: u64 = 0;
            let started = Instant::now();
            let mut elapsed = 0.0;
            while elapsed < slot {
                f(&input.source);
                iterations += 1;
                elapsed = started.elapsed().as_secs_f64();
            }
            per_input[index].push(elapsed * 1_000_000.0 / iterations as f64);
        }
    }

    let mut entries = Vec::with_capacity(inputs.len());
    let mut median_sum = 0.0;
    println!("{name}:");
    for (index, input) in inputs.iter().enumerate() {
        let result = stats(&per_input[index]);
        median_sum += result.median_us;
        println!(
            "  {:<24} {:7.1} µs median (min {:.1}, max {:.1}, sd {:.1})",
            input.id, result.median_us, result.min_us, result.max_us, result.stdev_us
        );
        entries.push(json!({
            "id": input.id.as_str(),
            "source": input.source.as_str(),
            "samplesUs": result
                .samples_us
                .iter()
                .map(|value| round3(*value))
                .collect::<Vec<f64>>(),
            "meanUs": round3(result.mean_us),
            "medianUs": round3(result.median_us),
            "minUs": round3(result.min_us),
            "maxUs": round3(result.max_us),
            "stdevUs": round3(result.stdev_us),
        }));
    }
    let per_input_us = median_sum / inputs.len() as f64;
    let inputs_per_second = if per_input_us > 0.0 {
        1_000_000.0 / per_input_us
    } else {
        0.0
    };
    println!(
        "{:<12}{:7.1} µs/input ({:.0} inputs/s)",
        format!("{name}:"),
        per_input_us,
        inputs_per_second
    );
    json!({
        "name": name,
        "inputs": entries,
        "perInputUs": round3(per_input_us),
        "inputsPerSecond": round3(inputs_per_second),
    })
}

fn main() {
    let budget = std::env::var("BENCH_SECONDS")
        .ok()
        .and_then(|value| value.parse::<f64>().ok())
        .unwrap_or(2.0);
    let samples = std::env::var("BENCH_SAMPLES")
        .ok()
        .and_then(|value| value.parse::<usize>().ok())
        .unwrap_or(5);
    assert!(samples > 0, "BENCH_SAMPLES must be positive");

    let workload = load_workload();
    let workload_id = workload["id"].as_str().expect("workload.id");
    let workload_schema = workload["schema"].as_str().expect("workload.schema");
    let inputs = inputs_from(&workload);
    assert!(!inputs.is_empty(), "workload has no inputs");

    // Warm-up and correctness gate: every input must parse and its
    // canonical Text output must match the shared workload's expectedText.
    for input in &inputs {
        let actual = asciichem::parse_to_text(&input.source).unwrap_or_else(|error| {
            panic!(
                "benchmark correctness gate parse failed for {}: {error}",
                input.id
            )
        });
        assert_eq!(
            actual, input.expected_text,
            "benchmark correctness gate failed for {}",
            input.id
        );
    }
    for input in &inputs {
        asciichem::parse_nodes(&input.source)
            .unwrap_or_else(|error| panic!("warm parse failed for {}: {error}", input.id));
    }

    let rustc = rustc_version();
    println!(
        "AsciiChem {} — {} — workload {} ({} inputs), {} s/suite, {} samples",
        env!("CARGO_PKG_VERSION"),
        rustc,
        workload_id,
        inputs.len(),
        budget,
        samples
    );

    let parse_suite = measure_suite("parse", &inputs, budget, samples, |source| {
        let nodes = asciichem::parse_nodes(black_box(source)).expect("parse");
        black_box(nodes);
    });
    let round_trip_suite = measure_suite("round-trip", &inputs, budget, samples, |source| {
        let text = asciichem::parse_to_text(black_box(source)).expect("parse_to_text");
        black_box(text);
    });

    let result = json!({
        "schema": "asciichem-benchmark/v1",
        "implementation": "asciichem-rs",
        "version": env!("CARGO_PKG_VERSION"),
        "runtime": rustc,
        "platform": format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH),
        "cpu": cpu_model(),
        "timestamp": iso8601_utc_now(),
        "commit": std::env::var("GITHUB_SHA").unwrap_or_default(),
        "workload": {"id": workload_id, "schema": workload_schema},
        "budgetSeconds": budget,
        "samples": samples,
        "suites": [parse_suite, round_trip_suite],
    });
    let json_path = std::env::var("BENCH_JSON").unwrap_or_default();
    if !json_path.is_empty() {
        let body = serde_json::to_string_pretty(&result).expect("serialize result");
        fs::write(&json_path, format!("{body}\n"))
            .unwrap_or_else(|error| panic!("write {json_path}: {error}"));
    }
}
