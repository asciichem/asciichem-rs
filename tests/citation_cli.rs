//! The `cite` CLI format surface (#349): `--format|-t` selects Relaton
//! XML (default), BibTeX, CSL-JSON, or RIS, and the new resolver
//! sources work through `resolve`/`cite`. Invoked in-process through
//! the CLI dispatch seam with a recorded fetch and a temporary cache —
//! no network (the same pattern as the other CLI contract tests).

use asciichem::resolver::cache::Cache;
use asciichem::resolver::{Fetch, Registry, ResolverError};
use std::path::PathBuf;

fn fixture(relpath: &str) -> String {
    let path: PathBuf = [
        env!("CARGO_MANIFEST_DIR"),
        "tests",
        "fixtures",
        "resolver",
        relpath,
    ]
    .iter()
    .collect();
    std::fs::read_to_string(path).expect("recorded fixture present")
}

/// Answers every request with the recorded body (a value fake carrying
/// recorded data).
struct RecordedFetch {
    body: String,
}

impl Fetch for RecordedFetch {
    fn get(&self, _url: &str, _headers: &[(&str, &str)]) -> Result<Option<String>, ResolverError> {
        Ok(Some(self.body.clone()))
    }
}

fn temp_cache(tag: &str) -> Cache {
    use std::sync::atomic::{AtomicU32, Ordering};
    static SEQUENCE: AtomicU32 = AtomicU32::new(0);
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|since| since.as_nanos())
        .unwrap_or_default();
    let sequence = SEQUENCE.fetch_add(1, Ordering::Relaxed);
    Cache::at_dir(
        std::env::temp_dir().join(format!("asciichem-citation-cli-{tag}-{unique}-{sequence}")),
    )
}

struct CapturedCli {
    code: i32,
    stdout: String,
    stderr: String,
}

fn run_cli(argv: &[&str], body: &str, cache: &Cache) -> CapturedCli {
    let fetch = RecordedFetch {
        body: body.to_string(),
    };
    let registry = Registry::shipped();
    let deps = asciichem::cli::Deps {
        fetch: &fetch,
        cache,
        registry: &registry,
    };
    let mut out = Vec::<u8>::new();
    let mut err = Vec::<u8>::new();
    let arguments = std::iter::once("asciichem").chain(argv.iter().copied());
    let code = asciichem::cli::run(arguments, &deps, &mut out, &mut err);
    CapturedCli {
        code,
        stdout: String::from_utf8_lossy(&out).into_owned(),
        stderr: String::from_utf8_lossy(&err).into_owned(),
    }
}

#[test]
fn cite_emits_bibtex_csl_and_ris_through_format() {
    let body = fixture("pubchem/aspirin.json");
    let cache = temp_cache("formats");
    let bibtex = run_cli(
        &["cite", "--name", "aspirin", "--format", "bibtex"],
        &body,
        &cache,
    );
    assert_eq!(bibtex.code, 0, "{}", bibtex.stderr);
    assert!(
        bibtex
            .stdout
            .starts_with("@misc{BSYNRYMUTXBXSQ-UHFFFAOYSA-N,\n"),
        "{}",
        bibtex.stdout
    );
    let csl = run_cli(&["cite", "--name", "aspirin", "-t", "csl"], &body, &cache);
    assert_eq!(csl.code, 0, "{}", csl.stderr);
    let parsed: serde_json::Value = serde_json::from_str(&csl.stdout).expect("csl is JSON");
    assert_eq!(parsed["type"], "dataset");
    let ris = run_cli(&["cite", "--name", "aspirin", "-t", "ris"], &body, &cache);
    assert_eq!(ris.code, 0, "{}", ris.stderr);
    assert!(ris.stdout.starts_with("TY  - DATA\n"), "{}", ris.stdout);
    // The default stays Relaton XML.
    let relaton = run_cli(&["cite", "--name", "aspirin"], &body, &cache);
    assert_eq!(relaton.code, 0, "{}", relaton.stderr);
    assert!(
        relaton.stdout.contains("type=\"dataset\""),
        "{}",
        relaton.stdout
    );
    assert!(
        relaton.stdout.contains("PubChem CID 2244"),
        "{}",
        relaton.stdout
    );
}

#[test]
fn cite_rejects_an_unknown_format() {
    let cli = run_cli(
        &["cite", "--name", "aspirin", "-t", "endnote"],
        &fixture("pubchem/aspirin.json"),
        &temp_cache("unknown"),
    );
    assert_eq!(cli.code, 4, "{}", cli.stderr);
    assert!(cli.stderr.starts_with("Cite error: "), "{}", cli.stderr);
    assert!(
        cli.stderr.contains("unknown citation format"),
        "{}",
        cli.stderr
    );
    assert!(
        cli.stderr.contains("formats: relaton, bibtex, csl, ris"),
        "{}",
        cli.stderr
    );
}

#[test]
fn resolve_and_cite_support_the_new_sources() {
    let body = fixture("chebi/aspirin.json");
    let cache = temp_cache("chebi");
    let resolved = run_cli(
        &[
            "resolve",
            "--inchikey",
            "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
            "--source",
            "chebi",
            "-t",
            "text",
        ],
        &body,
        &cache,
    );
    assert_eq!(resolved.code, 0, "{}", resolved.stderr);
    assert_eq!(resolved.stdout, "acetylsalicylic acid\n");
    let cited = run_cli(
        &[
            "cite",
            "--inchikey",
            "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
            "--source",
            "chebi",
            "-t",
            "bibtex",
        ],
        &body,
        &cache,
    );
    assert_eq!(cited.code, 0, "{}", cited.stderr);
    assert!(
        cited
            .stdout
            .starts_with("@misc{BSYNRYMUTXBXSQ-UHFFFAOYSA-N,\n"),
        "{}",
        cited.stdout
    );
    assert!(
        cited
            .stdout
            .contains("ChEBI, European Bioinformatics Institute (EMBL-EBI)"),
        "{}",
        cited.stdout
    );
}
