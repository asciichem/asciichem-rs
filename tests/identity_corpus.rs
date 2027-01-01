//! Identity-layer conformance over the chemomer oracle corpus
//! (chemomer/inchi-tests): every `identity*.json` case's recorded
//! molfile derives — through the IN-PROCESS chemomer dependency — the
//! recorded InChI, AuxInfo and InChIKey byte-identically. This is the
//! same corpus family and the same pin (v0.3.41) chemomer's own CI
//! gates, run here against the consumed crate rather than the engine
//! checkout. Absent corpus = the test reports a skip rather than
//! failing a fresh clone, the same hermetic shape as the
//! ASCIICHEM_CORPUS gates.

use std::fs;
use std::path::PathBuf;

fn corpus_dir() -> Option<PathBuf> {
    let dir = std::env::var("CHEMOMER_CORPUS")
        .map(PathBuf::from)
        .unwrap_or_else(|_| PathBuf::from("../inchi-tests/corpus/fixtures"));
    dir.is_dir().then_some(dir)
}

/// The corpus's dated triage ledger (corpus/triage.json): the same
/// expected-failure records chemomer's own gates read. A triaged row
/// is a dated debt; a triaged row that passes is a retirement to act
/// on. `engineBudget: "exempt"` marks the search-explosion rows
/// (chemomer#154) that must never derive in the gate.
fn load_ledger(dir: &std::path::Path) -> serde_json::Value {
    match fs::read_to_string(dir.parent().unwrap_or(dir).join("triage.json")) {
        Ok(text) => serde_json::from_str(&text).expect("valid ledger"),
        Err(_) => serde_json::Value::Null,
    }
}

struct Case {
    id: String,
    molfile: String,
    inchi: String,
    aux: Option<String>,
    inchikey: String,
}

fn load_cases() -> Option<Vec<Case>> {
    let dir = corpus_dir()?;
    let mut cases = Vec::new();
    let mut paths: Vec<PathBuf> = fs::read_dir(&dir)
        .expect("read corpus dir")
        .filter_map(|entry| {
            let path = entry.expect("dir entry").path();
            let name = path.file_name()?.to_str()?.to_string();
            name.starts_with("identity")
                .then_some(name.ends_with(".json"))
                .filter(|is_json| *is_json)
                .map(|_| path)
        })
        .collect();
    paths.sort();
    for path in paths {
        let text = fs::read_to_string(&path).expect("read fixture file");
        let parsed: Vec<serde_json::Value> =
            serde_json::from_str(&text).expect("valid fixture JSON");
        for case in parsed {
            let (Some(molfile), Some(inchi), Some(inchikey)) = (
                case.get("molfile").and_then(serde_json::Value::as_str),
                case.get("inchi").and_then(serde_json::Value::as_str),
                case.get("inchikey").and_then(serde_json::Value::as_str),
            ) else {
                continue;
            };
            cases.push(Case {
                id: case
                    .get("id")
                    .and_then(serde_json::Value::as_str)
                    .unwrap_or("<unnamed>")
                    .to_string(),
                molfile: molfile.to_string(),
                inchi: inchi.to_string(),
                aux: case
                    .get("aux")
                    .and_then(serde_json::Value::as_str)
                    .map(str::to_string),
                inchikey: inchikey.to_string(),
            });
        }
    }
    Some(cases)
}

#[test]
fn identity_family_is_byte_exact_in_process() {
    let Some(cases) = load_cases() else {
        eprintln!("chemomer corpus not cloned as a sibling (or set CHEMOMER_CORPUS); skipping");
        return;
    };

    // The oxyanion rows (chemomer#151) gated from the start once the
    // corpus corrected its broken salt drawings — eleven rows carried
    // misrouted M CHG indices from the merge step and citrate drew a
    // five-valent carbon (inchi-tests v0.3.51); the earlier skip
    // list retired with the corrected recordings.

    // The corpus's triage ledger marks the dated debts;
    // `engineBudget: "exempt"` rows skip before deriving (the
    // chemomer#154 search explosion class) so every other row derives
    // to completion contention-free — no per-row timing, no
    // abandonment (an abandoned thread would poison every other
    // row's timing). The throughput floor lives in the inline
    // perf gates.
    let triage = load_ledger(
        std::env::var("CHEMOMER_CORPUS")
            .map(PathBuf::from)
            .unwrap_or_else(|_| PathBuf::from("../inchi-tests/corpus/fixtures"))
            .as_path(),
    );
    let triaged = |id: &str| triage.get(id).map(|_| ()).is_some();
    let budget_exempt = |id: &str| {
        triage
            .get(id)
            .and_then(|entry| entry.get("engineBudget"))
            .and_then(|flag| flag.as_str())
            == Some("exempt")
    };

    // The corpus family rides six figures with the breadth tranches;
    // the per-case work is independent, so the gate fans out over the
    // cores (rayon, dev-only).
    use rayon::prelude::*;

    enum Row {
        Matched,
        /// The per-atom |charge| > 1 guard (the engine's
        /// GetAtomChargeType refusal, fired by the aux leg's
        /// re-standardization): counted, the same dated engine scope
        /// the chemomer gate counts.
        Beyond(String),
        ExpectedFailure,
        Mismatched(Vec<String>),
    }

    let outcomes: Vec<Row> = cases
        .par_iter()
        .map(|case| {
            if budget_exempt(&case.id) {
                return Row::ExpectedFailure;
            }
            let identity = match asciichem::identity::derive_from_molfile(&case.molfile) {
                Ok(identity) => identity,
                Err(error) => {
                    if error.message().contains("beyond the ±1 corpus gate") {
                        return Row::Beyond(case.id.clone());
                    }
                    if triaged(&case.id) {
                        return Row::ExpectedFailure;
                    }
                    panic!("{}: derivation failed: {error}", case.id);
                }
            };
            let mut mismatch = Vec::new();
            if identity.inchi.as_deref() != Some(case.inchi.as_str()) {
                mismatch.push(format!(
                    "{}: inchi\n  recorded: {}\n  derived:  {:?}",
                    case.id, case.inchi, identity.inchi
                ));
            }
            if identity.inchikey.as_deref() != Some(case.inchikey.as_str()) {
                mismatch.push(format!(
                    "{}: inchikey\n  recorded: {}\n  derived:  {:?}",
                    case.id, case.inchikey, identity.inchikey
                ));
            }
            if let Some(aux) = &case.aux {
                if identity.aux.as_deref() != Some(aux.as_str()) {
                    mismatch.push(format!(
                        "{}: aux\n  recorded: {}\n  derived:  {:?}",
                        case.id, aux, identity.aux
                    ));
                }
            }
            if mismatch.is_empty() {
                if triaged(&case.id) {
                    panic!(
                        "{}: triaged fixture now PASSES — retire its triage entry",
                        case.id
                    );
                }
                Row::Matched
            } else if triaged(&case.id) {
                Row::ExpectedFailure
            } else {
                Row::Mismatched(mismatch)
            }
        })
        .collect();

    let mut beyond = Vec::new();
    let mut expected_failures = 0usize;
    let mut mismatches = Vec::new();
    let mut matched = 0usize;
    for row in outcomes {
        match row {
            Row::Matched => matched += 1,
            Row::Beyond(id) => beyond.push(id),
            Row::ExpectedFailure => expected_failures += 1,
            Row::Mismatched(mismatch) => mismatches.extend(mismatch),
        }
    }
    eprintln!(
        "beyond the ±1 corpus gate: {} rows {:?}",
        beyond.len(),
        beyond
    );
    eprintln!("triaged expected failures: {expected_failures}");

    assert!(
        cases.len() > 5000,
        "expected the full identity family, got {}",
        cases.len()
    );
    assert!(
        mismatches.is_empty(),
        "{} mismatch(es):\n{}",
        mismatches.len(),
        mismatches.join("\n")
    );
    eprintln!(
        "identity family: {matched} cases byte-exact in-process, {expected_failures} triaged \
         expected failures, {} beyond the ±1 guard",
        beyond.len()
    );
}
