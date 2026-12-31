//! The source adapter seam — the Rust mirror of the Ruby
//! `AsciiChem::Resolver::Adapter`. A source declares its name, its
//! supported conventions and its attribution, and answers
//! [`Adapter::fetch_record`]; everything around it (the TTL cache,
//! provenance stamping) is the trait's default
//! [`Adapter::resolve`].
//!
//! The transport ([`Fetch`]) is injectable so specs run offline on
//! recorded fixtures — the same seam as the Ruby specs' injected
//! fetch Structs. [`NetFetch`] is the live default: minimal stdlib
//! HTTP over ureq with rustls (the maintainer-vetted dependency),
//! HTTPS only, 5s connect / 10s read timeouts, at most
//! [`crate::MAX_REDIRECTS`] redirects, and a
//! [`crate::MAX_RESPONSE_BYTES`] response ceiling (issue #144) — the
//! Ruby `NetFetch` posture.

use crate::resolver::cache::Cache;
use crate::resolver::substance::{Identifier, Provenance, Substance};
use crate::resolver::{timestamp, ResolverError};
use std::time::Duration;

/// The transport seam: `Ok(Some(body))` on success, `Ok(None)` for a
/// not-found answer (HTTP 404) — sources legitimately answer "unknown
/// substance" — and [`ResolverError::Source`] for every other outcome.
pub trait Fetch {
    fn get(&self, url: &str, headers: &[(&str, &str)]) -> Result<Option<String>, ResolverError>;
}

/// Minimal HTTP transport over ureq with rustls. No retries: PubChem
/// asks for politeness, and every adapter's failure posture already
/// isolates one dead endpoint.
pub struct NetFetch {
    agent: ureq::Agent,
}

impl Default for NetFetch {
    fn default() -> Self {
        let config = ureq::Agent::config_builder()
            .timeout_connect(Some(Duration::from_secs(5)))
            .timeout_per_read(Some(Duration::from_secs(10)))
            .max_redirects(crate::MAX_REDIRECTS as u32)
            .build();
        NetFetch {
            agent: ureq::Agent::new_with_config(config),
        }
    }
}

impl Fetch for NetFetch {
    fn get(&self, url: &str, headers: &[(&str, &str)]) -> Result<Option<String>, ResolverError> {
        if !url.starts_with("https://") {
            return Err(ResolverError::Source(format!(
                "resolver URLs must be https: {url}"
            )));
        }
        let mut request = self
            .agent
            .get(url)
            .header("User-Agent", "asciichem-resolver");
        for (name, value) in headers {
            request = request.header(*name, *value);
        }
        match request.call() {
            Ok(mut response) => response
                .body_mut()
                .with_config()
                .limit(crate::MAX_RESPONSE_BYTES as u64)
                .read_to_string()
                .map(Some)
                .map_err(|error| match error {
                    ureq::Error::BodyExceedsLimit(_) => ResolverError::Source(format!(
                        "resolver response exceeds the {}-byte limit",
                        crate::MAX_RESPONSE_BYTES
                    )),
                    other => ResolverError::Source(other.to_string()),
                }),
            Err(ureq::Error::StatusCode(404)) => Ok(None),
            Err(ureq::Error::StatusCode(code)) => Err(ResolverError::Source(format!(
                "HTTP {code}: {}",
                ureq::http::StatusCode::from_u16(code)
                    .ok()
                    .and_then(|status| status.canonical_reason())
                    .unwrap_or("unknown status")
            ))),
            Err(ureq::Error::TooManyRedirects) => {
                Err(ResolverError::Source("too many redirects".to_string()))
            }
            Err(error) => Err(ResolverError::Source(error.to_string())),
        }
    }
}

/// Percent-encoding for URL path/query values, byte-for-byte the Ruby
/// `CGI.escape` table: unreserved alphanumerics plus `_`, `.`, `-`
/// pass through, space becomes `+`, everything else (byte-wise, so
/// multi-byte UTF-8 splits) becomes `%XX` uppercase.
pub(crate) fn cgi_escape(value: &str) -> String {
    let mut escaped = String::with_capacity(value.len());
    for byte in value.bytes() {
        match byte {
            b'a'..=b'z' | b'A'..=b'Z' | b'0'..=b'9' | b'_' | b'.' | b'-' => {
                escaped.push(byte as char)
            }
            b' ' => escaped.push('+'),
            _ => escaped.push_str(&format!("%{byte:02X}")),
        }
    }
    escaped
}

/// A source adapter. The shipped sources register themselves into
/// [`crate::resolver::Registry::shipped`]; extension sources register
/// the same shape through [`crate::resolver::Registry::register`].
pub trait Adapter {
    /// The source name — the registry key and the provenance `source`.
    fn source_name(&self) -> &'static str;

    /// The identifier conventions this source answers.
    fn supported_conventions(&self) -> &'static [&'static str];

    /// The source's required attribution (licence terms — CAS Common
    /// Chemistry's CC BY-NC 4.0 line must survive into the rendered
    /// document). None when the source name itself is the whole story.
    fn attribution(&self) -> Option<String> {
        None
    }

    /// Whether this source answers `convention`.
    fn supports(&self, convention: &str) -> bool {
        self.supported_conventions().contains(&convention)
    }

    /// The record this source answers for (value, convention), or
    /// `Ok(None)` when it does not know the substance — not-found is
    /// nil, not an error, because sources legitimately answer unknown
    /// during multi-source resolution. `now` is the injectable clock
    /// the record's provenance stamps (the replay seam).
    fn fetch_record(
        &self,
        value: &str,
        convention: &str,
        fetch: &dyn Fetch,
        now: Option<&str>,
    ) -> Result<Option<Substance>, ResolverError>;

    /// The provenance stamped on identifiers that arrive without one
    /// (the extension seam's backstop; the shipped sources stamp at
    /// construction already). `now` is the injectable clock — the
    /// retrieval time in wire form; `None` reads the system clock (the
    /// live path; replayed fixtures pin the instant).
    fn default_provenance(&self, now: Option<&str>) -> Provenance {
        Provenance {
            source: self.source_name().to_string(),
            retrieved_at: Some(now.map(str::to_string).unwrap_or_else(timestamp::now_utc)),
            source_version: None,
            attribution: self.attribution(),
        }
    }

    /// Cache-aware resolution around [`Adapter::fetch_record`]:
    /// serve from the TTL cache unless `refresh`, cache the answer
    /// when there is one, and stamp identifiers that arrived without
    /// provenance. `now` rides [`Adapter::default_provenance`].
    fn resolve(
        &self,
        value: &str,
        convention: &str,
        fetch: &dyn Fetch,
        cache: &Cache,
        refresh: bool,
        now: Option<&str>,
    ) -> Result<Option<Substance>, ResolverError> {
        let key = cache.key_for(self.source_name(), convention, value);
        if !refresh {
            if let Some(cached) = cache.read(&key) {
                return Ok(Some(cached));
            }
        }
        let mut substance = self.fetch_record(value, convention, fetch, now)?;
        if let Some(substance) = substance.as_mut() {
            let default_provenance = self.default_provenance(now);
            for identifier in &mut substance.identifiers {
                if identifier.provenance.is_none() {
                    identifier.provenance = Some(default_provenance.clone());
                }
            }
            cache.write(&key, substance);
        }
        Ok(substance)
    }
}

/// Best-effort structure from a source SMILES: parsed when the SMILES
/// sits within the supported subset ([`crate::smiles`]), `None`
/// otherwise — the SMILES stays available as an identifier, nothing is
/// dropped. Shared by all three shipped adapters.
pub(crate) fn parse_structure(smiles: Option<&str>) -> Option<crate::model::Molecule> {
    let smiles = smiles?;
    let nodes = crate::smiles::parse_smiles(smiles).ok()?;
    nodes.into_iter().find_map(|node| match node {
        crate::model::Node::Molecule(molecule) => Some(molecule),
        _ => None,
    })
}

/// Appends an identifier when the source supplied a non-empty value:
/// a missing or empty field contributes no identifier (the adapters'
/// shared presence filter).
pub(crate) fn add_identifier(
    identifiers: &mut Vec<Identifier>,
    value: Option<String>,
    convention: &str,
    provenance: &Provenance,
) {
    if let Some(value) = value.filter(|value| !value.is_empty()) {
        identifiers.push(Identifier {
            value,
            convention: convention.to_string(),
            provenance: Some(provenance.clone()),
        });
    }
}

/// A JSON scalar (string, number, or boolean) as text; null, arrays,
/// and objects are absent — the adapters' shared source-field reader.
pub(crate) fn json_scalar(value: Option<&serde_json::Value>) -> Option<String> {
    match value? {
        serde_json::Value::String(text) => Some(text.clone()),
        scalar @ (serde_json::Value::Number(_) | serde_json::Value::Bool(_)) => {
            Some(scalar.to_string())
        }
        _ => None,
    }
}

/// Numeric coercion for source fields that arrive as strings, numbers,
/// or absent (None when it cannot be parsed) — the Ruby `to_f` posture
/// on the recorded well-formed forms.
pub(crate) fn json_scalar_f64(value: Option<&serde_json::Value>) -> Option<f64> {
    match value? {
        serde_json::Value::Number(number) => number.as_f64(),
        serde_json::Value::String(text) => text.trim().parse::<f64>().ok(),
        _ => None,
    }
}

#[cfg(test)]
pub(crate) mod testing {
    //! Recorded-response transports for the offline specs (the Rust
    //! mirror of the Ruby specs' fetch Structs) — value fakes carrying
    //! data, never behaviour mocks.

    use super::{Fetch, ResolverError};
    use std::cell::RefCell;

    /// Answers every request with the recorded body (`None` = 404).
    pub(crate) struct RecordedFetch {
        pub(crate) body: Option<String>,
    }

    impl Fetch for RecordedFetch {
        fn get(
            &self,
            _url: &str,
            _headers: &[(&str, &str)],
        ) -> Result<Option<String>, ResolverError> {
            Ok(self.body.clone())
        }
    }

    /// One captured request: the URL and the exact header pairs.
    #[derive(Debug, Clone, PartialEq, Eq)]
    pub(crate) struct CapturedCall {
        pub(crate) url: String,
        pub(crate) headers: Vec<(String, String)>,
    }

    /// Captures requested URLs and headers; answers not-found.
    pub(crate) struct CaptureFetch {
        pub(crate) captured: RefCell<Vec<CapturedCall>>,
    }

    impl CaptureFetch {
        pub(crate) fn new() -> Self {
            CaptureFetch {
                captured: RefCell::new(Vec::new()),
            }
        }

        pub(crate) fn calls(&self) -> Vec<CapturedCall> {
            self.captured.borrow().clone()
        }
    }

    impl Fetch for CaptureFetch {
        fn get(
            &self,
            url: &str,
            headers: &[(&str, &str)],
        ) -> Result<Option<String>, ResolverError> {
            self.captured.borrow_mut().push(CapturedCall {
                url: url.to_string(),
                headers: headers
                    .iter()
                    .map(|(name, value)| (name.to_string(), value.to_string()))
                    .collect(),
            });
            Ok(None)
        }
    }

    /// Reads a recorded fixture from the shared test fixtures.
    pub(crate) fn fixture(relpath: &str) -> String {
        std::fs::read_to_string(format!(
            "{}/tests/fixtures/resolver/{relpath}",
            env!("CARGO_MANIFEST_DIR")
        ))
        .expect("recorded fixture present")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn net_fetch_rejects_non_https_before_any_request() {
        let error = NetFetch::default()
            .get("http://example.com/x", &[])
            .expect_err("non-https URLs are rejected");
        assert!(
            error.to_string().contains("must be https"),
            "unexpected error: {error}"
        );
    }

    #[test]
    fn cgi_escape_matches_the_ruby_table() {
        assert_eq!(cgi_escape("aspirin"), "aspirin");
        assert_eq!(cgi_escape("50-78-2"), "50-78-2");
        assert_eq!(cgi_escape("2,3-dimethylbutane"), "2%2C3-dimethylbutane");
        assert_eq!(cgi_escape("acetyl salicylic acid"), "acetyl+salicylic+acid");
        // SMILES punctuation, byte-wise.
        assert_eq!(cgi_escape("CC(=O)O"), "CC%28%3DO%29O");
        assert_eq!(cgi_escape("C[C@H](N)"), "C%5BC%40H%5D%28N%29");
        // Non-ASCII splits byte-wise, like CGI.escape.
        assert_eq!(cgi_escape("é"), "%C3%A9");
    }
}
