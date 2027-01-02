//! AsciiChem — Rust core (TODO.v2/13 item 7).
//!
//! Fourth implementation under the single-contract rule. The grammar
//! is NOT reimplemented: this crate consumes the compiled PARG artifact
//! of the AsciiChem syntax (`artifacts/asciichem.json`, checksummed and
//! verified by `parsanol` at load) and runs it on parsanol's portable
//! engine — the same artifact the reference implementation's `:parg`
//! engine runs.
//!
//! Current scope: parse acceptance/rejection, the L0 wire round-trip,
//! the L1 text round-trip, and L2 MathML goldens over the shared
//! corpus — the parse tree walks through parsanol's parslet-compatible
//! transform into the DSL shapes (`value`), a typed model subset
//! (`model`) built from them (`build`), with the canonical text
//! renderer on the model, the MathML renderer (`mathml`) byte-exact
//! against the corpus L2 goldens, the inline HTML renderer (`html`)
//! and the mhchem LaTeX renderer (`latex`) matching the reference's
//! formatter output, and the canonical wire JSON (`wire`)
//! field-for-field with the shared v1 schemas. The structure
//! interchange layer (`structure`, `smiles`, `molfile`, `sdf`, `xyz`,
//! `perception`) ingests and emits SMILES, reaction SMILES, SMARTS,
//! molfile V2000, multi-record SDF, and XYZ coordinates with the shared
//! perception semantics (implicit hydrogens, Hückel aromatic rings,
//! stereo carry-through, reaction atom maps), gated by the corpus's
//! SMILES, molfile, perception, and structure-interchange families.
//! The identity layer (`identity`) derives
//! InChI/AuxInfo/InChIKey in-process through the chemomer dependency,
//! and the reaction-identity layer (`rinchi`) derives and decodes the
//! RInChI reaction identifiers through the same engine — RXNfile/RDfile
//! in, the five oracle lines out, and RInChI strings back into their
//! components.
//! The linter ([`crate::linter`]) walks the model and reports
//! chemistry errors — balance, charge balance, valence, isotope
//! sanity, element validation, unclosed rings, identifier
//! format/consistency, and the identity cross-check through the same
//! in-process engine. The resolver ([`crate::resolver`]) turns
//! identifiers into substance records across PubChem, OPSIN, CAS
//! Common Chemistry, Wikidata, ChEBI, and ChEMBL — TTL-cached in the
//! user cache dir, provenance-stamped with each source's required
//! attribution, per-source isolated, and serialized through the wire
//! substance-record form.
//! The mechanism step graph ([`crate::mechanism_graph`]) derives what
//! the verbatim `mechanism{}` entries imply — each step's reaction
//! re-parsed with the same grammar, per-step catalysts, and the
//! step-to-step links a shared product-reactant species makes.
//! Constructs outside the subset report
//! `Unsupported` rather than guessing.
//!
//! The CML round-trip ([`crate::cml`]) carries the model through the
//! canonical CML wire with the aci: extension channels (atom
//! attributes, top-level elements, molecule groups), parsed and
//! serialized entirely by the linked leptris engine.
//! The citation layer ([`crate::citation`]) turns a resolved substance
//! ([`crate::resolver::Substance`]) into the dataset-type Relaton
//! bibitem XML — one per (substance, source), built and serialized
//! through the leptris engine, byte-exact with the Ruby emission.
//! The JATS layer ([`crate::jats`]) renders the JATS-compatible inline
//! fragment — `<alternatives>` with the MathML rendering and an
//! inline-graphic SVG data URI, `<disp-formula>` for reactions, and
//! escaped text for text-only nodes — built and serialized through the
//! leptris engine.
//! The CLI ([`crate::cli`]) drives all of it from the `asciichem`
//! binary — the eleven commands the Ruby CLI ships, one dispatch, the
//! contract (stdout shapes + exit codes) testable offline.

use std::sync::{Arc, OnceLock};

pub mod biologic_expansion;
pub mod build;
pub mod cif;
pub mod citation;
pub mod cli;
pub mod cml;
pub mod helm;
pub mod html;
pub mod identifiers;
pub mod identity;
pub mod jats;
pub mod jcamp;
pub mod kekule;
pub mod latex;
pub mod layout;
pub mod linter;
pub mod math_plurimath;
pub mod mathml;
pub mod mcp;
pub mod mechanism_graph;
pub mod mhchem;
pub mod model;
pub mod molfile;
pub mod omml;
pub mod perception;
pub mod quantities;
pub mod resolver;
pub mod rinchi;
pub mod sdf;
pub mod smiles;
pub mod spectrum_plot;
pub mod structure;
pub mod svg;
pub mod value;
pub mod wire;
pub mod xyz;

use parsanol::portable::grammar::Grammar;
use parsanol::portable::parser_analysis::ParserAnalysis;
use parsanol::{AstArena, PargArtifact, PortableParser};

const ARTIFACT: &str = include_str!("../artifacts/asciichem.json");

/// A parse rejection with a human-readable message.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseError {
    /// What went wrong (load failure, position, or short capture).
    pub message: String,
}

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for ParseError {}

impl ParseError {
    /// Whether this error is a resource-limit rejection
    /// ([`MAX_INPUT_BYTES`] / [`MAX_NESTING_DEPTH`]) rather than a
    /// grammar rejection.
    pub fn is_limit(&self) -> bool {
        self.message.starts_with(LIMIT_EXCEEDED_PREFIX)
    }
}

/// Resource limits for untrusted input (issue #144): the maximum source
/// size and bracket nesting depth a parse accepts.
///
/// 1 MiB of source and 32 nested `(` / `[` / `{` levels — ~3x the
/// shared corpus maximum (depth 10) and below every runtime's recursion
/// ceiling (Python ~52, Ruby ~64; deeper Rust parses than
/// [`INLINE_PARSE_DEPTH`] run on the deep-stack worker). Enforced before
/// the parser runs: the violation is a [`ParseError`] whose
/// [`ParseError::is_limit`] is true.
pub const MAX_INPUT_BYTES: usize = 1_048_576;
pub const MAX_NESTING_DEPTH: usize = 32;

/// 1 MiB ceiling on any resolver HTTP response body (and the cache
/// entries written from one) — the same ceiling as the parser input
/// (issue #144).
pub const MAX_RESPONSE_BYTES: usize = 1_048_576;
/// Resolver HTTP redirect hops (HTTPS only, issue #144).
pub const MAX_REDIRECTS: usize = 3;

const LIMIT_EXCEEDED_PREFIX: &str = "input limit exceeded: ";

/// The deepest bracket nesting in `source` (quoted text and backtick
/// math are skipped — their contents are not chemistry structure).
pub fn nesting_depth(source: &str) -> usize {
    let mut depth = 0usize;
    let mut deepest = 0usize;
    let mut quote: Option<char> = None;
    for ch in source.chars() {
        if let Some(open) = quote {
            if ch == open {
                quote = None;
            }
        } else if ch == '"' || ch == '`' {
            quote = Some(ch);
        } else if ch == '(' || ch == '[' || ch == '{' {
            depth += 1;
            if depth > deepest {
                deepest = depth;
            }
        } else if (ch == ')' || ch == ']' || ch == '}') && depth > 0 {
            depth -= 1;
        }
    }
    deepest
}

fn limit_error(message: String) -> ParseError {
    ParseError {
        message: format!("{LIMIT_EXCEEDED_PREFIX}{message}"),
    }
}

/// Validates `source` against the resource limits and returns the
/// bracket nesting depth (0 when `nesting` is false). `nesting: false`
/// skips the bracket-depth scan (input grammars without bracket
/// structure).
pub(crate) fn check_limits_and_depth(source: &str, nesting: bool) -> Result<usize, ParseError> {
    if source.len() > MAX_INPUT_BYTES {
        return Err(limit_error(format!(
            "{} bytes exceeds the {MAX_INPUT_BYTES}-byte limit",
            source.len()
        )));
    }
    if !nesting {
        return Ok(0);
    }
    let depth = nesting_depth(source);
    if depth > MAX_NESTING_DEPTH {
        return Err(limit_error(format!(
            "nesting depth {depth} exceeds the {MAX_NESTING_DEPTH} limit"
        )));
    }
    Ok(depth)
}

/// Validates `source` against the resource limits. `nesting: false`
/// skips the bracket-depth scan (input grammars without bracket
/// structure).
pub(crate) fn check_limits(source: &str, nesting: bool) -> Result<(), ParseError> {
    check_limits_and_depth(source, nesting).map(|_| ())
}

pub fn grammar() -> Result<&'static Grammar, ParseError> {
    static CELL: OnceLock<Result<Grammar, String>> = OnceLock::new();
    let loaded = CELL.get_or_init(|| {
        let artifact = PargArtifact::from_json(ARTIFACT)
            .map_err(|error| format!("PARG artifact load failed: {error:?}"))?;
        artifact
            .grammar("formula")
            .map_err(|error| format!("PARG entry extraction failed: {error:?}"))
    });
    loaded.as_ref().map_err(|message| ParseError {
        message: message.clone(),
    })
}

/// The parser's pure grammar analyses, computed once for the static
/// AsciiChem grammar and shared by every parse. Constructing a
/// `PortableParser` with `new` recomputes them per call; on the
/// 910-atom grammar that was a measurable slice of every short parse.
fn parser_analysis() -> Result<&'static Arc<ParserAnalysis>, ParseError> {
    static CELL: OnceLock<Arc<ParserAnalysis>> = OnceLock::new();
    if let Some(analysis) = CELL.get() {
        return Ok(analysis);
    }
    let grammar = grammar()?;
    Ok(CELL.get_or_init(|| Arc::new(ParserAnalysis::compute(grammar))))
}

/// Stack reserved for the recursive PEG engine. Deeply nested input
/// (the corpus fuzz cases) exceeds a default thread stack, so parsing
/// runs on a dedicated thread with a generous stack — reserved
/// virtually, committed only as used.
const PARSE_STACK_BYTES: usize = 64 * 1024 * 1024;

/// A persistent parse worker: one thread with the deep stack, spawned
/// once, reused for every parse. Spawning a fresh 64 MiB-reserved
/// thread per call cost ~300 µs — two orders of magnitude above the
/// parse itself.
mod worker {
    use super::ParseError;
    use std::sync::mpsc::{channel, Sender};
    use std::sync::OnceLock;

    type Job = Box<dyn FnOnce() + Send>;

    fn worker() -> &'static Sender<Job> {
        static SENDER: OnceLock<Sender<Job>> = OnceLock::new();
        SENDER.get_or_init(|| {
            let (sender, receiver) = channel::<Job>();
            std::thread::Builder::new()
                .name("asciichem-parse".into())
                .stack_size(super::PARSE_STACK_BYTES)
                .spawn(move || {
                    while let Ok(job) = receiver.recv() {
                        job();
                    }
                })
                .expect("spawn persistent parser thread");
            sender
        })
    }

    /// Runs `f` on the deep-stack worker thread, returning its result.
    pub fn run<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> T {
        let (result_tx, result_rx) = channel();
        worker()
            .send(Box::new(move || {
                result_tx.send(f()).ok();
            }))
            .expect("parser worker alive");
        result_rx.recv().expect("parser worker returned a result")
    }

    /// Convenience for parse results: mirrors the caller's error type.
    pub fn parse<T: Send + 'static>(
        f: impl FnOnce() -> Result<T, ParseError> + Send + 'static,
    ) -> Result<T, ParseError> {
        run(f)
    }
}

/// Parses AsciiChem text into the model subset's formula nodes —
/// the shared front half of every renderer.
/// Inputs at or below this length parse on the CALLER's stack: PEG
/// recursion depth is bounded by input length, so a short input
/// cannot exhaust a default 8 MB stack — and skipping the deep-stack
/// worker hop is worth ~200 µs per parse. Longer inputs go to the
/// worker (the corpus fuzz cases genuinely need the 64 MiB stack).
const INLINE_PARSE_MAX: usize = 16 * 1024;

/// Inputs nested deeper than this go to the deep-stack worker even when
/// short: PEG recursion depth tracks bracket nesting, and a debug build
/// exhausts a caller stack a little past depth 32 (issue #144).
const INLINE_PARSE_DEPTH: usize = 16;

pub fn parse_nodes(input: &str) -> Result<Vec<model::Node>, ParseError> {
    let depth = check_limits_and_depth(input, true)?;
    let source = input.trim();
    if source.len() <= INLINE_PARSE_MAX && depth <= INLINE_PARSE_DEPTH {
        return parse_nodes_direct(source);
    }
    let owned = source.to_string();
    worker::parse(move || parse_nodes_direct(&owned))
}

/// Parses on the deep-stack worker unconditionally: the acceptance and
/// MathML entry points historically ran on a generous stack, and some
/// rejected inputs recurse deeply before failing. The worker is
/// persistent, so this still avoids the old per-call fresh-thread spawn.
pub(crate) fn parse_nodes_deep(input: &str) -> Result<Vec<model::Node>, ParseError> {
    check_limits(input, true)?;
    let owned = input.trim().to_string();
    worker::parse(move || parse_nodes_direct(&owned))
}

/// The parse itself — runs ON the deep-stack worker. Internal: never
/// call from inside another worker job (the worker is single-threaded;
/// nesting self-deadlocks).
pub(crate) fn parse_nodes_direct(source: &str) -> Result<Vec<model::Node>, ParseError> {
    let value = parse_value(source)?;
    build::build_formula(&value).map_err(|error| ParseError {
        message: error.to_string(),
    })
}

pub fn parse_to_text(input: &str) -> Result<String, ParseError> {
    let depth = check_limits_and_depth(input, true)?;
    let source = input.trim();
    if source.len() <= INLINE_PARSE_MAX && depth <= INLINE_PARSE_DEPTH {
        return parse_to_text_inner(source);
    }
    let owned = source.to_string();
    worker::parse(move || parse_to_text_inner(&owned))
}

fn parse_to_text_inner(source: &str) -> Result<String, ParseError> {
    let nodes = parse_nodes_direct(source)?;
    let rendered: Vec<String> = nodes.iter().map(|n| n.to_string()).collect();
    Ok(rendered.join(" "))
}

fn parse_value(source: &str) -> Result<parsanol::portable::transform::Value, ParseError> {
    let grammar = grammar()?;
    let analysis = parser_analysis()?;
    let mut arena = AstArena::for_input(source.len());
    let mut parser = PortableParser::with_analysis(grammar, source, &mut arena, analysis);
    let _ = parser.set_diagnostics_policy(parsanol::portable::DiagnosticsPolicy::Pending);
    let result = parser.parse_with_end_pos().map_err(|error| ParseError {
        message: error.to_string(),
    })?;
    if result.end_pos < source.len() {
        return Err(ParseError {
            message: format!(
                "input not fully captured: consumed {} of {} bytes",
                result.end_pos,
                source.len()
            ),
        });
    }
    let shaped = parsanol::portable::parslet_transform::to_parslet_compatible(
        &result.value,
        &mut arena,
        source,
    );
    let value = parsanol::portable::transform::ast_to_value(&shaped, &arena, source);
    Ok(value::normalise(&value))
}

/// Parses AsciiChem text through the PARG grammar. `Ok(())` when the
/// whole trimmed input is accepted; a rejection or a short capture is
/// an error (never a silently partial parse).
pub fn parse(input: &str) -> Result<(), ParseError> {
    // The acceptance probe is parse AND build: a capture tree the
    // builder rejects (the structure reference's dot-components, for
    // one) is a rejection, exactly as the other runtimes' parse entry
    // points classify it. `parse_nodes_deep` enforces the resource
    // limits and reuses the persistent deep-stack worker.
    parse_nodes_deep(input).map(|_| ())
}
