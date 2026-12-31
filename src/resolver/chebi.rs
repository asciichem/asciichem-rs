//! ChEBI source adapter (#349) — the Rust mirror of the Ruby
//! `AsciiChem::Resolver::Chebi`: the ChEBI backend search API
//! (<https://www.ebi.ac.uk/chebi/backend/api/public/es_search/>).
//! One search per resolution; the term matches the ChEBI name,
//! accession, InChI, InChIKey, SMILES, and CAS registrations.
//! CC BY 4.0 licence.
//!
//! Citation profile: publisher EMBL-EBI, entry link
//! `https://www.ebi.ac.uk/chebi/searchId.do?chebiId={accession}`,
//! identifier "ChEBI {accession}".

use crate::resolver::adapter::{
    add_identifier, cgi_escape, json_scalar, json_scalar_f64, parse_structure, Adapter, Fetch,
};
use crate::resolver::substance::Substance;
use crate::resolver::ResolverError;

const BASE: &str = "https://www.ebi.ac.uk/chebi/backend/api/public/es_search/";

/// The ChEBI source.
#[derive(Debug, Clone, Copy, Default)]
pub struct Chebi;

impl Adapter for Chebi {
    fn source_name(&self) -> &'static str {
        "chebi"
    }

    fn supported_conventions(&self) -> &'static [&'static str] {
        &[
            "name",
            "cas",
            "inchi",
            "inchikey",
            "smiles",
            "canonical-smiles",
        ]
    }

    fn attribution(&self) -> Option<String> {
        Some("ChEBI (CC BY 4.0)".to_string())
    }

    fn fetch_record(
        &self,
        value: &str,
        convention: &str,
        fetch: &dyn Fetch,
        now: Option<&str>,
    ) -> Result<Option<Substance>, ResolverError> {
        if !self.supports(convention) {
            return Err(ResolverError::Source(format!(
                "chebi does not support the {convention} convention"
            )));
        }
        let url = format!("{BASE}?term={}", cgi_escape(value));
        let Some(body) = fetch.get(&url, &[])? else {
            return Ok(None);
        };
        let payload: serde_json::Value = serde_json::from_str(&body).map_err(|error| {
            ResolverError::Source(format!("chebi returned malformed JSON: {error}"))
        })?;
        let source = payload
            .get("results")
            .and_then(|results| results.get(0))
            .and_then(|first| first.get("_source"));
        let Some(source) = source else {
            return Ok(None);
        };
        Ok(substance_from(self, source, now))
    }
}

fn substance_from(
    adapter: &Chebi,
    source: &serde_json::Value,
    now: Option<&str>,
) -> Option<Substance> {
    let provenance = adapter.default_provenance(now);
    let mut identifiers = Vec::new();
    add_identifier(
        &mut identifiers,
        json_scalar(source.get("chebi_accession")),
        "chebi",
        &provenance,
    );
    add_identifier(
        &mut identifiers,
        json_scalar(source.get("inchikey")),
        "inchikey",
        &provenance,
    );
    add_identifier(
        &mut identifiers,
        json_scalar(source.get("inchi")),
        "inchi",
        &provenance,
    );
    let smiles = json_scalar(source.get("smiles"));
    add_identifier(
        &mut identifiers,
        smiles.clone(),
        "canonical-smiles",
        &provenance,
    );
    if identifiers.is_empty() {
        return None;
    }
    Some(Substance {
        preferred_name: json_scalar(source.get("name"))
            .or_else(|| json_scalar(source.get("ascii_name"))),
        synonyms: Vec::new(),
        formula: json_scalar(source.get("formula")),
        molecular_weight: json_scalar_f64(source.get("mass")),
        identifiers,
        properties: Vec::new(),
        structure: parse_structure(smiles.as_deref()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::resolver::adapter::testing::{fixture, CaptureFetch, RecordedFetch};
    use crate::resolver::cache::temp_cache;
    use crate::resolver::Registry;

    const PINNED: &str = "2026-01-05T09:30:00Z";

    fn resolve_with(body: &str) -> Option<Substance> {
        Chebi
            .resolve(
                "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
                "inchikey",
                &RecordedFetch {
                    body: Some(body.to_string()),
                },
                &temp_cache("chebi"),
                false,
                Some(PINNED),
            )
            .expect("resolves")
    }

    #[test]
    fn registers_itself_as_the_chebi_source() {
        let registry = Registry::shipped();
        assert!(registry.source_names().contains(&"chebi"));
        let adapter = registry.adapter("chebi").expect("registered");
        assert_eq!(adapter.source_name(), "chebi");
    }

    #[test]
    fn supports_the_documented_identifier_conventions() {
        for convention in [
            "name",
            "cas",
            "inchi",
            "inchikey",
            "smiles",
            "canonical-smiles",
        ] {
            assert!(Chebi.supports(convention), "{convention}");
        }
        assert!(!Chebi.supports("iupac-name"));
        assert!(!Chebi.supports("pubchem-cid"));
    }

    #[test]
    fn resolves_aspirin_by_inchikey_from_the_recorded_search_response() {
        let substance = resolve_with(&fixture("chebi/aspirin.json")).expect("answers");
        assert_eq!(
            substance.preferred_name.as_deref(),
            Some("acetylsalicylic acid")
        );
        assert_eq!(substance.formula.as_deref(), Some("C9H8O4"));
        assert_eq!(substance.molecular_weight, Some(180.159));
        assert_eq!(substance.identifier_value("chebi"), Some("CHEBI:15365"));
        assert_eq!(
            substance.identifier_value("inchikey"),
            Some("BSYNRYMUTXBXSQ-UHFFFAOYSA-N")
        );
        assert_eq!(
            substance.identifier_value("inchi"),
            Some("InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)")
        );
        assert_eq!(
            substance.identifier_value("canonical-smiles"),
            Some("CC(=O)Oc1ccccc1C(=O)O")
        );
        assert!(substance.structure.is_some());
        let conventions: Vec<&str> = substance
            .identifiers
            .iter()
            .map(|identifier| identifier.convention.as_str())
            .collect();
        assert_eq!(
            conventions,
            ["chebi", "inchikey", "inchi", "canonical-smiles"]
        );
        let provenance = substance.provenance().expect("carries provenance");
        assert_eq!(provenance.source, "chebi");
        assert_eq!(provenance.attribution.as_deref(), Some("ChEBI (CC BY 4.0)"));
        assert_eq!(provenance.retrieved_at.as_deref(), Some(PINNED));
    }

    #[test]
    fn falls_back_to_the_ascii_name_for_the_preferred_name() {
        let body = fixture("chebi/aspirin.json").replace(
            r#""name":"acetylsalicylic acid","ascii_name":"acetylsalicylic acid""#,
            r#""ascii_name":"acetylsalicylic acid ascii""#,
        );
        let substance = resolve_with(&body).expect("answers");
        assert_eq!(
            substance.preferred_name.as_deref(),
            Some("acetylsalicylic acid ascii")
        );
    }

    #[test]
    fn builds_the_es_search_url_with_the_escaped_term() {
        let capture = CaptureFetch::new();
        Chebi
            .resolve(
                "50-78-2",
                "cas",
                &capture,
                &temp_cache("chebi-url"),
                false,
                None,
            )
            .expect("not-found is not an error");
        Chebi
            .resolve(
                "a b:c",
                "name",
                &capture,
                &temp_cache("chebi-url"),
                false,
                None,
            )
            .expect("not-found is not an error");
        let calls = capture.calls();
        assert_eq!(calls.len(), 2);
        assert_eq!(
            calls[0].url,
            "https://www.ebi.ac.uk/chebi/backend/api/public/es_search/?term=50-78-2"
        );
        assert_eq!(
            calls[1].url,
            "https://www.ebi.ac.uk/chebi/backend/api/public/es_search/?term=a+b%3Ac"
        );
        assert!(calls[0].headers.is_empty(), "{:?}", calls[0].headers);
    }

    #[test]
    fn returns_none_for_an_empty_result_set() {
        assert_eq!(resolve_with(r#"{"results":[]}"#), None);
        assert_eq!(resolve_with("{}"), None);
    }

    #[test]
    fn rejects_unsupported_conventions() {
        let error = Chebi
            .resolve(
                "x",
                "iupac-name",
                &RecordedFetch { body: None },
                &temp_cache("chebi-conv"),
                false,
                None,
            )
            .expect_err("unsupported conventions error");
        assert!(error.to_string().contains("does not support"), "{error}");
    }

    #[test]
    fn surfaces_malformed_json() {
        let error = Chebi
            .resolve(
                "x",
                "name",
                &RecordedFetch {
                    body: Some("<html>nope</html>".to_string()),
                },
                &temp_cache("chebi-json"),
                false,
                None,
            )
            .expect_err("malformed JSON errors");
        assert!(
            error.to_string().contains("chebi returned malformed JSON"),
            "{error}"
        );
    }
}
