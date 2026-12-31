//! ChEMBL source adapter (#349) — the Rust mirror of the Ruby
//! `AsciiChem::Resolver::Chembl`: the ChEMBL molecule resource
//! (<https://www.ebi.ac.uk/chembl/api/data/molecule.json>). One
//! filtered request per resolution: pref_name for names,
//! standard_inchi_key / standard_inchi for InChI keys and strings,
//! canonical_smiles flexmatch for SMILES. CC BY-SA 3.0 licence.
//!
//! Citation profile: publisher EMBL-EBI, entry link
//! `https://www.ebi.ac.uk/chembl/compound_report_card/{chembl_id}/`,
//! identifier "ChEMBL {chembl_id}".

use crate::resolver::adapter::{
    add_identifier, cgi_escape, json_scalar, json_scalar_f64, parse_structure, Adapter, Fetch,
};
use crate::resolver::substance::Substance;
use crate::resolver::ResolverError;

const BASE: &str = "https://www.ebi.ac.uk/chembl/api/data/molecule.json";
const PARAMS: [(&str, &str); 5] = [
    ("name", "pref_name__iexact"),
    ("inchi", "molecule_structures__standard_inchi"),
    ("inchikey", "molecule_structures__standard_inchi_key"),
    ("smiles", "molecule_structures__canonical_smiles__flexmatch"),
    (
        "canonical-smiles",
        "molecule_structures__canonical_smiles__flexmatch",
    ),
];

/// The ChEMBL source.
#[derive(Debug, Clone, Copy, Default)]
pub struct Chembl;

impl Adapter for Chembl {
    fn source_name(&self) -> &'static str {
        "chembl"
    }

    fn supported_conventions(&self) -> &'static [&'static str] {
        &["name", "inchi", "inchikey", "smiles", "canonical-smiles"]
    }

    fn attribution(&self) -> Option<String> {
        Some("ChEMBL (CC BY-SA 3.0)".to_string())
    }

    fn fetch_record(
        &self,
        value: &str,
        convention: &str,
        fetch: &dyn Fetch,
        now: Option<&str>,
    ) -> Result<Option<Substance>, ResolverError> {
        let url = url_for(value, convention)?;
        let Some(body) = fetch.get(&url, &[])? else {
            return Ok(None);
        };
        let payload: serde_json::Value = serde_json::from_str(&body).map_err(|error| {
            ResolverError::Source(format!("chembl returned malformed JSON: {error}"))
        })?;
        let molecule = payload
            .get("molecules")
            .and_then(|molecules| molecules.get(0));
        let Some(molecule) = molecule else {
            return Ok(None);
        };
        Ok(substance_from(self, molecule, now))
    }
}

/// The filtered molecule URL for (value, convention).
fn url_for(value: &str, convention: &str) -> Result<String, ResolverError> {
    let param = PARAMS
        .iter()
        .find(|(name, _)| *name == convention)
        .map(|(_, param)| *param)
        .ok_or_else(|| {
            ResolverError::Source(format!(
                "chembl does not support the {convention} convention"
            ))
        })?;
    Ok(format!("{BASE}?{param}={}", cgi_escape(value)))
}

/// A nested object field (absent or non-object reads as empty, the
/// Ruby `molecule["molecule_structures"] || {}` posture).
fn object_field<'a>(object: &'a serde_json::Value, key: &str) -> Option<&'a serde_json::Value> {
    object.get(key).filter(|value| value.is_object())
}

fn member<'a>(object: Option<&'a serde_json::Value>, key: &str) -> Option<&'a serde_json::Value> {
    object.and_then(|object| object.get(key))
}

fn substance_from(
    adapter: &Chembl,
    molecule: &serde_json::Value,
    now: Option<&str>,
) -> Option<Substance> {
    let provenance = adapter.default_provenance(now);
    let structures = object_field(molecule, "molecule_structures");
    let properties = object_field(molecule, "molecule_properties");
    let mut identifiers = Vec::new();
    add_identifier(
        &mut identifiers,
        json_scalar(molecule.get("molecule_chembl_id")),
        "chembl",
        &provenance,
    );
    add_identifier(
        &mut identifiers,
        json_scalar(member(structures, "standard_inchi_key")),
        "inchikey",
        &provenance,
    );
    add_identifier(
        &mut identifiers,
        json_scalar(member(structures, "standard_inchi")),
        "inchi",
        &provenance,
    );
    let smiles = json_scalar(member(structures, "canonical_smiles"));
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
        preferred_name: json_scalar(molecule.get("pref_name")),
        synonyms: Vec::new(),
        formula: json_scalar(member(properties, "full_molformula")),
        molecular_weight: json_scalar_f64(member(properties, "full_mwt")),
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
        Chembl
            .resolve(
                "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
                "inchikey",
                &RecordedFetch {
                    body: Some(body.to_string()),
                },
                &temp_cache("chembl"),
                false,
                Some(PINNED),
            )
            .expect("resolves")
    }

    #[test]
    fn registers_itself_as_the_chembl_source() {
        let registry = Registry::shipped();
        assert!(registry.source_names().contains(&"chembl"));
        let adapter = registry.adapter("chembl").expect("registered");
        assert_eq!(adapter.source_name(), "chembl");
    }

    #[test]
    fn supports_the_documented_identifier_conventions() {
        for convention in ["name", "inchi", "inchikey", "smiles", "canonical-smiles"] {
            assert!(Chembl.supports(convention), "{convention}");
        }
        assert!(!Chembl.supports("cas"));
        assert!(!Chembl.supports("iupac-name"));
    }

    #[test]
    fn resolves_aspirin_by_inchikey_from_the_recorded_molecule_response() {
        let substance = resolve_with(&fixture("chembl/aspirin.json")).expect("answers");
        assert_eq!(substance.preferred_name.as_deref(), Some("ASPIRIN"));
        assert_eq!(substance.formula.as_deref(), Some("C9H8O4"));
        assert_eq!(substance.molecular_weight, Some(180.16));
        assert_eq!(substance.identifier_value("chembl"), Some("CHEMBL25"));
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
            ["chembl", "inchikey", "inchi", "canonical-smiles"]
        );
        let provenance = substance.provenance().expect("carries provenance");
        assert_eq!(provenance.source, "chembl");
        assert_eq!(
            provenance.attribution.as_deref(),
            Some("ChEMBL (CC BY-SA 3.0)")
        );
        assert_eq!(provenance.retrieved_at.as_deref(), Some(PINNED));
    }

    #[test]
    fn builds_the_filtered_molecule_url_per_convention() {
        let capture = CaptureFetch::new();
        Chembl
            .resolve(
                "aspirin",
                "name",
                &capture,
                &temp_cache("chembl-url"),
                false,
                None,
            )
            .expect("not-found is not an error");
        Chembl
            .resolve(
                "CC(=O)O",
                "smiles",
                &capture,
                &temp_cache("chembl-url"),
                false,
                None,
            )
            .expect("not-found is not an error");
        Chembl
            .resolve(
                "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
                "inchikey",
                &capture,
                &temp_cache("chembl-url"),
                false,
                None,
            )
            .expect("not-found is not an error");
        let calls = capture.calls();
        assert_eq!(calls.len(), 3);
        assert_eq!(
            calls[0].url,
            "https://www.ebi.ac.uk/chembl/api/data/molecule.json?pref_name__iexact=aspirin"
        );
        assert!(
            calls[1]
                .url
                .contains("molecule_structures__canonical_smiles__flexmatch=CC%28%3DO%29O"),
            "{}",
            calls[1].url
        );
        assert_eq!(
            calls[2].url,
            "https://www.ebi.ac.uk/chembl/api/data/molecule.json?molecule_structures__standard_inchi_key=BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
        );
        assert!(calls[0].headers.is_empty(), "{:?}", calls[0].headers);
    }

    #[test]
    fn returns_none_for_an_empty_molecule_list() {
        assert_eq!(resolve_with(r#"{"molecules":[]}"#), None);
        assert_eq!(resolve_with("{}"), None);
    }

    #[test]
    fn rejects_unsupported_conventions() {
        let error = Chembl
            .resolve(
                "x",
                "cas",
                &RecordedFetch { body: None },
                &temp_cache("chembl-conv"),
                false,
                None,
            )
            .expect_err("unsupported conventions error");
        assert!(error.to_string().contains("does not support"), "{error}");
    }

    #[test]
    fn surfaces_malformed_json() {
        let error = Chembl
            .resolve(
                "x",
                "name",
                &RecordedFetch {
                    body: Some("<html>nope</html>".to_string()),
                },
                &temp_cache("chembl-json"),
                false,
                None,
            )
            .expect_err("malformed JSON errors");
        assert!(
            error.to_string().contains("chembl returned malformed JSON"),
            "{error}"
        );
    }
}
