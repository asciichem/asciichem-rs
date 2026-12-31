//! Wikidata source adapter (#349) — the Rust mirror of the Ruby
//! `AsciiChem::Resolver::Wikidata`: entity lookup over the Wikidata
//! Query Service (SPARQL). One query per resolution, keyed by the
//! chemical properties: P231 CAS, P233 canonical SMILES, P234 InChI,
//! P235 InChIKey; names match the English label. CC0 licence.
//!
//! Citation profile: publisher Wikimedia Foundation, entity link
//! `https://www.wikidata.org/wiki/{qid}`, identifier "Wikidata {qid}".

use crate::resolver::adapter::{
    add_identifier, cgi_escape, json_scalar, parse_structure, Adapter, Fetch,
};
use crate::resolver::substance::Substance;
use crate::resolver::ResolverError;

const BASE: &str = "https://query.wikidata.org/sparql";
const FILTERS: [(&str, &str); 6] = [
    ("name", r#"?item rdfs:label "%<value>s"@en ."#),
    ("cas", r#"?item wdt:P231 "%<value>s" ."#),
    ("inchi", r#"?item wdt:P234 "%<value>s" ."#),
    ("inchikey", r#"?item wdt:P235 "%<value>s" ."#),
    ("smiles", r#"?item wdt:P233 "%<value>s" ."#),
    ("canonical-smiles", r#"?item wdt:P233 "%<value>s" ."#),
];
const QUERY: &str = r#"SELECT ?item ?itemLabel ?cas ?inchi ?inchikey ?smiles WHERE { %<filter>s OPTIONAL { ?item wdt:P231 ?cas } OPTIONAL { ?item wdt:P234 ?inchi } OPTIONAL { ?item wdt:P235 ?inchikey } OPTIONAL { ?item wdt:P233 ?smiles } SERVICE wikibase:label { bd:serviceParam wikibase:language "en". } } LIMIT 1"#;

/// The Wikidata source.
#[derive(Debug, Clone, Copy, Default)]
pub struct Wikidata;

impl Adapter for Wikidata {
    fn source_name(&self) -> &'static str {
        "wikidata"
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
        Some("Wikidata (CC0 1.0)".to_string())
    }

    fn fetch_record(
        &self,
        value: &str,
        convention: &str,
        fetch: &dyn Fetch,
        now: Option<&str>,
    ) -> Result<Option<Substance>, ResolverError> {
        let query = query_for(value, convention)?;
        let url = url_for(&query);
        let Some(body) = fetch.get(&url, &[])? else {
            return Ok(None);
        };
        let payload: serde_json::Value = serde_json::from_str(&body).map_err(|error| {
            ResolverError::Source(format!("wikidata returned malformed JSON: {error}"))
        })?;
        let binding = payload
            .get("results")
            .and_then(|results| results.get("bindings"))
            .and_then(|bindings| bindings.get(0));
        let Some(binding) = binding else {
            return Ok(None);
        };
        Ok(substance_from(self, binding, now))
    }
}

/// The SPARQL query for (value, convention) — the filter clause's
/// literal escaped, the query template filled.
fn query_for(value: &str, convention: &str) -> Result<String, ResolverError> {
    let filter = FILTERS
        .iter()
        .find(|(name, _)| *name == convention)
        .map(|(_, filter)| *filter)
        .ok_or_else(|| {
            ResolverError::Source(format!(
                "wikidata does not support the {convention} convention"
            ))
        })?;
    let filter = filter.replace("%<value>s", &escape_literal(value));
    Ok(QUERY.replace("%<filter>s", &filter))
}

/// SPARQL string-literal escaping: backslash and double quote.
fn escape_literal(value: &str) -> String {
    let mut escaped = String::with_capacity(value.len());
    for character in value.chars() {
        if character == '"' || character == '\\' {
            escaped.push('\\');
        }
        escaped.push(character);
    }
    escaped
}

fn url_for(query: &str) -> String {
    format!("{BASE}?format=json&query={}", cgi_escape(query))
}

/// A binding entry's `value` field as text.
fn value_of(binding: &serde_json::Value, key: &str) -> Option<String> {
    json_scalar(binding.get(key).and_then(|entry| entry.get("value")))
}

fn substance_from(
    adapter: &Wikidata,
    binding: &serde_json::Value,
    now: Option<&str>,
) -> Option<Substance> {
    let provenance = adapter.default_provenance(now);
    // The entity URI's last non-empty path segment (`.../entity/Q18216`
    // → `Q18216`), the Ruby `split("/").last` shape.
    let qid = value_of(binding, "item").and_then(|item| {
        item.split('/')
            .rfind(|part| !part.is_empty())
            .map(str::to_string)
    });
    let mut identifiers = Vec::new();
    add_identifier(&mut identifiers, qid, "wikidata-qid", &provenance);
    add_identifier(
        &mut identifiers,
        value_of(binding, "cas"),
        "cas",
        &provenance,
    );
    add_identifier(
        &mut identifiers,
        value_of(binding, "inchikey"),
        "inchikey",
        &provenance,
    );
    add_identifier(
        &mut identifiers,
        value_of(binding, "inchi"),
        "inchi",
        &provenance,
    );
    let smiles = value_of(binding, "smiles");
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
        preferred_name: value_of(binding, "itemLabel"),
        synonyms: Vec::new(),
        formula: None,
        molecular_weight: None,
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
        Wikidata
            .resolve(
                "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
                "inchikey",
                &RecordedFetch {
                    body: Some(body.to_string()),
                },
                &temp_cache("wikidata"),
                false,
                Some(PINNED),
            )
            .expect("resolves")
    }

    #[test]
    fn registers_itself_as_the_wikidata_source() {
        let registry = Registry::shipped();
        assert!(registry.source_names().contains(&"wikidata"));
        let adapter = registry.adapter("wikidata").expect("registered");
        assert_eq!(adapter.source_name(), "wikidata");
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
            assert!(Wikidata.supports(convention), "{convention}");
        }
        assert!(!Wikidata.supports("pubchem-cid"));
        assert!(!Wikidata.supports("iupac-name"));
    }

    #[test]
    fn resolves_aspirin_by_inchikey_from_the_recorded_sparql_response() {
        let substance = resolve_with(&fixture("wikidata/aspirin.json")).expect("answers");
        assert_eq!(substance.preferred_name.as_deref(), Some("aspirin"));
        assert_eq!(substance.identifier_value("wikidata-qid"), Some("Q18216"));
        assert_eq!(substance.identifier_value("cas"), Some("50-78-2"));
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
            Some("CC(=O)OC1=CC=CC=C1C(=O)O")
        );
        assert!(substance.structure.is_some());
        // Identifier order is load-bearing for citation keywords.
        let conventions: Vec<&str> = substance
            .identifiers
            .iter()
            .map(|identifier| identifier.convention.as_str())
            .collect();
        assert_eq!(
            conventions,
            [
                "wikidata-qid",
                "cas",
                "inchikey",
                "inchi",
                "canonical-smiles"
            ]
        );
        let provenance = substance.provenance().expect("carries provenance");
        assert_eq!(provenance.source, "wikidata");
        assert_eq!(
            provenance.attribution.as_deref(),
            Some("Wikidata (CC0 1.0)")
        );
        assert_eq!(provenance.retrieved_at.as_deref(), Some(PINNED));
    }

    #[test]
    fn builds_a_sparql_url_per_convention() {
        let capture = CaptureFetch::new();
        for convention in ["name", "cas", "inchi", "inchikey", "smiles"] {
            let value = match convention {
                "inchikey" => "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
                _ => "50-78-2",
            };
            Wikidata
                .resolve(
                    value,
                    convention,
                    &capture,
                    &temp_cache("wikidata-url"),
                    false,
                    None,
                )
                .expect("not-found is not an error");
        }
        let calls = capture.calls();
        assert_eq!(calls.len(), 5);
        for call in &calls {
            assert!(
                call.url
                    .starts_with("https://query.wikidata.org/sparql?format=json&query="),
                "{}",
                call.url
            );
            assert!(call.headers.is_empty(), "{:?}", call.headers);
        }
        assert!(calls[0].url.contains("rdfs%3Alabel"), "{}", calls[0].url);
        assert!(calls[3].url.contains("wdt%3AP235"), "{}", calls[3].url);
        assert_eq!(
            calls[3].url,
            "https://query.wikidata.org/sparql?format=json&query=SELECT+%3Fitem+%3FitemLabel+%3Fcas+%3Finchi+%3Finchikey+%3Fsmiles+WHERE+%7B+%3Fitem+wdt%3AP235+%22BSYNRYMUTXBXSQ-UHFFFAOYSA-N%22+.+OPTIONAL+%7B+%3Fitem+wdt%3AP231+%3Fcas+%7D+OPTIONAL+%7B+%3Fitem+wdt%3AP234+%3Finchi+%7D+OPTIONAL+%7B+%3Fitem+wdt%3AP235+%3Finchikey+%7D+OPTIONAL+%7B+%3Fitem+wdt%3AP233+%3Fsmiles+%7D+SERVICE+wikibase%3Alabel+%7B+bd%3AserviceParam+wikibase%3Alanguage+%22en%22.+%7D+%7D+LIMIT+1"
        );
    }

    #[test]
    fn escapes_sparql_literals() {
        let query = query_for("a\"b\\c", "name").expect("query");
        assert!(query.contains(r#"rdfs:label "a\"b\\c"@en"#), "{query}");
    }

    #[test]
    fn returns_none_for_an_empty_result_set() {
        assert_eq!(resolve_with(r#"{"results":{"bindings":[]}}"#), None);
        assert_eq!(resolve_with("{}"), None);
    }

    #[test]
    fn rejects_unsupported_conventions() {
        let error = Wikidata
            .resolve(
                "x",
                "iupac-name",
                &RecordedFetch { body: None },
                &temp_cache("wikidata-conv"),
                false,
                None,
            )
            .expect_err("unsupported conventions error");
        assert!(error.to_string().contains("does not support"), "{error}");
    }

    #[test]
    fn surfaces_malformed_json() {
        let error = Wikidata
            .resolve(
                "x",
                "name",
                &RecordedFetch {
                    body: Some("<html>nope</html>".to_string()),
                },
                &temp_cache("wikidata-json"),
                false,
                None,
            )
            .expect_err("malformed JSON errors");
        assert!(
            error
                .to_string()
                .contains("wikidata returned malformed JSON"),
            "{error}"
        );
    }

    #[test]
    fn keeps_an_unparseable_smiles_as_an_identifier() {
        let body = r#"{"results":{"bindings":[{
            "item":{"value":"http://www.wikidata.org/entity/Q1"},
            "smiles":{"value":"not a smiles at all"}
        }]}}"#;
        let substance = resolve_with(body).expect("answers");
        assert_eq!(substance.structure, None);
        assert_eq!(
            substance.identifier_value("canonical-smiles"),
            Some("not a smiles at all")
        );
        assert_eq!(substance.identifier_value("wikidata-qid"), Some("Q1"));
    }
}
