//! The citation track (TODO.v2/17 phase 1, slice 6): one dataset-type
//! Relaton bibitem per (substance, source) — two databases agreeing on
//! a substance are still two different documents. Semantics mirror the
//! Ruby `AsciiChem::Citation` contract exactly: source profiles
//! ([`PROFILES`], plus the fallback default), the InChIKey-anchored
//! wire the metanorma plugin consumes, the accessed date, every
//! identifier carried as a keyword for cross-checking, and the
//! provenance record as a bibliographic note (licence terms — CAS
//! Common Chemistry's CC BY-NC 4.0 line — must survive into the
//! rendered document).
//!
//! The bibitem XML is BUILT and SERIALIZED through the leptris engine
//! (the mandated serialization layer): [`relaton`] assembles a typed
//! [`relaton::Bibitem`] payload and emits it via the engine's
//! programmatic construction API ([`engine`]) — no hand-rolled XML
//! strings; escaping, well-formedness, and the serialization bytes all
//! come from libleptris. The goldens in `tests/citation_golden.rs` are
//! byte-captures of the Ruby emission for the same substances.
//!
//! The format writers (#349) extend the citation track beyond Relaton
//! XML: [`write`] dispatches to [`to_xml`] (default), [`to_bibtex`],
//! [`to_csl_json`], and [`to_ris`] — the same byte shapes the shared
//! corpus's citation family pins.

pub mod engine;
pub mod relaton;

use crate::resolver::{Provenance, Substance};
use relaton::Bibitem;
use serde::Serialize;
use std::time::{SystemTime, UNIX_EPOCH};

/// Source-specific citation profile: the publisher string, the source
/// link shape, and the document identifier. Adding a source is one
/// entry in [`PROFILES`] (OCP); unknown sources fall back to
/// [`DEFAULT_PROFILE`], whose fields derive from the substance itself.
struct Profile {
    publisher: Option<&'static str>,
    link_for: fn(&Substance) -> Option<String>,
    identifier_for: fn(&Substance) -> Option<String>,
}

/// The known sources. Keys are the resolver's source names.
const PROFILES: &[(&str, Profile)] = &[
    (
        "pubchem",
        Profile {
            publisher: Some("PubChem, U.S. National Library of Medicine"),
            link_for: |substance| {
                substance
                    .identifier_value("pubchem-cid")
                    .map(|cid| format!("https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"))
            },
            identifier_for: |substance| {
                substance
                    .identifier_value("pubchem-cid")
                    .map(|cid| format!("PubChem CID {cid}"))
            },
        },
    ),
    (
        "common_chemistry",
        Profile {
            publisher: Some("CAS Common Chemistry"),
            link_for: |substance| {
                substance
                    .identifier_value("cas")
                    .map(|cas| format!("https://commonchemistry.cas.org/detail?cas_rn={cas}"))
            },
            identifier_for: |substance| {
                substance
                    .identifier_value("cas")
                    .map(|cas| format!("CAS RN {cas}"))
            },
        },
    ),
    (
        "wikidata",
        Profile {
            publisher: Some("Wikidata, Wikimedia Foundation"),
            link_for: |substance| {
                substance
                    .identifier_value("wikidata-qid")
                    .map(|qid| format!("https://www.wikidata.org/wiki/{qid}"))
            },
            identifier_for: |substance| {
                substance
                    .identifier_value("wikidata-qid")
                    .map(|qid| format!("Wikidata {qid}"))
            },
        },
    ),
    (
        "chebi",
        Profile {
            publisher: Some("ChEBI, European Bioinformatics Institute (EMBL-EBI)"),
            link_for: |substance| {
                substance
                    .identifier_value("chebi")
                    .map(|id| format!("https://www.ebi.ac.uk/chebi/searchId.do?chebiId={id}"))
            },
            identifier_for: |substance| {
                substance
                    .identifier_value("chebi")
                    .map(|id| format!("ChEBI {id}"))
            },
        },
    ),
    (
        "chembl",
        Profile {
            publisher: Some("ChEMBL, European Bioinformatics Institute (EMBL-EBI)"),
            link_for: |substance| {
                substance
                    .identifier_value("chembl")
                    .map(|id| format!("https://www.ebi.ac.uk/chembl/compound_report_card/{id}/"))
            },
            identifier_for: |substance| {
                substance
                    .identifier_value("chembl")
                    .map(|id| format!("ChEMBL {id}"))
            },
        },
    ),
];

/// The fallback profile for sources without a dedicated entry: no
/// publisher override, no link, and the document identifier is the
/// substance's first identifier.
const DEFAULT_PROFILE: Profile = Profile {
    publisher: None,
    link_for: |_substance| None,
    identifier_for: |substance| {
        substance
            .identifiers
            .first()
            .map(|first| format!("{}: {}", first.convention, first.value))
    },
};

fn profile_for(source: &str) -> &'static Profile {
    PROFILES
        .iter()
        .find(|(name, _)| *name == source)
        .map(|(_, profile)| profile)
        .unwrap_or(&DEFAULT_PROFILE)
}

/// The citation format writers (#349): Relaton XML (default), BibTeX,
/// CSL-JSON, and RIS.
pub const FORMATS: [&str; 4] = ["relaton", "bibtex", "csl", "ris"];

/// The citation track speaks one error type, mirroring the Ruby
/// `AsciiChem::Error` shape.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// The substance carries no provenance — it is hand-built, not
    /// resolved. Resolve it first (the resolver, TODO.v2/17 slice 5).
    NoProvenance,
    /// An unsupported citation format name was requested.
    UnknownFormat(String),
    /// The leptris engine rejected a build or serialization step.
    Engine(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::NoProvenance => {
                write!(
                    f,
                    "substance has no provenance - resolve it first (the resolver)"
                )
            }
            Error::UnknownFormat(format) => write!(
                f,
                "unknown citation format {format:?} (formats: {})",
                FORMATS.join(", ")
            ),
            Error::Engine(message) => write!(f, "leptris engine error: {message}"),
        }
    }
}

impl std::error::Error for Error {}

/// The version-independent citation fields shared by every format
/// writer: the Relaton payload and the plain-text formats.
struct Fields {
    title: String,
    docidentifier: String,
    publisher: String,
    accessed_on: String,
    link: Option<String>,
    keywords: Vec<String>,
    note: Option<String>,
}

fn fields(substance: &Substance, profile: &Profile, provenance: &Provenance) -> Fields {
    let publisher = profile.publisher.unwrap_or(&provenance.source).to_string();
    let docidentifier = (profile.identifier_for)(substance)
        .unwrap_or_else(|| format!("{} substance", provenance.source));
    Fields {
        title: format!("{} - {} substance record", title_base(substance), publisher),
        docidentifier,
        publisher,
        accessed_on: accessed_on(provenance),
        link: (profile.link_for)(substance),
        keywords: substance
            .identifiers
            .iter()
            .map(|identifier| format!("{}={}", identifier.convention, identifier.value))
            .collect(),
        note: provenance.note_text(),
    }
}

/// Builds a dataset-type bibitem payload for the substance as cited
/// from its recorded source. Raises [`Error::NoProvenance`] when the
/// substance carries no provenance (hand-built, not resolved).
pub fn bibitem(substance: &Substance) -> Result<Bibitem, Error> {
    let provenance = substance.provenance().ok_or(Error::NoProvenance)?;
    let profile = profile_for(&provenance.source);
    let fields = fields(substance, profile, provenance);

    Ok(Bibitem {
        bibitem_type: "dataset".to_string(),
        title: fields.title,
        docidentifier_type: provenance.source.clone(),
        docidentifier: fields.docidentifier,
        publisher: fields.publisher,
        accessed_on: fields.accessed_on,
        link: fields.link,
        keywords: fields.keywords,
        note: fields.note,
    })
}

/// Convenience: the bibitem XML (what a document pipeline embeds) —
/// the byte-exact Ruby emission shape, serialized through the leptris
/// engine.
pub fn to_xml(substance: &Substance) -> Result<String, Error> {
    bibitem(substance)?.to_xml()
}

/// The citation format writers (#349): Relaton XML (default), BibTeX,
/// CSL-JSON, and RIS. One citation per (substance, source).
pub fn write(substance: &Substance, format: &str) -> Result<String, Error> {
    match format {
        "relaton" => to_xml(substance),
        "bibtex" => to_bibtex(substance),
        "csl" | "csl-json" | "csl_json" => to_csl_json(substance),
        "ris" => to_ris(substance),
        other => Err(Error::UnknownFormat(other.to_string())),
    }
}

/// The citation fields shared by the plain-text formats (BibTeX,
/// CSL-JSON, RIS): the Relaton fields plus the deterministic entry
/// key, year, and note text.
struct CitationData {
    key: String,
    title: String,
    publisher: String,
    year: String,
    accessed_on: String,
    link: Option<String>,
    keywords: Vec<String>,
    note: String,
}

fn citation_data(substance: &Substance) -> Result<CitationData, Error> {
    let provenance = substance.provenance().ok_or(Error::NoProvenance)?;
    let profile = profile_for(&provenance.source);
    let fields = fields(substance, profile, provenance);
    let key = entry_key(substance, provenance);
    let note = note_text(&fields, provenance);
    let year = fields.accessed_on.chars().take(4).collect();
    Ok(CitationData {
        key,
        title: fields.title,
        publisher: fields.publisher,
        year,
        accessed_on: fields.accessed_on,
        link: fields.link,
        keywords: fields.keywords,
        note,
    })
}

/// Deterministic entry key: the InChIKey when present, otherwise
/// source:convention:value of the first identifier, sanitized to
/// BibTeX-key-safe characters.
fn entry_key(substance: &Substance, provenance: &Provenance) -> String {
    if let Some(key) = substance.identifier_value("inchikey") {
        if !key.is_empty() {
            return key.to_string();
        }
    }
    let raw = match substance.identifiers.first() {
        Some(first) => format!("{}:{}:{}", provenance.source, first.convention, first.value),
        None => provenance.source.clone(),
    };
    raw.chars()
        .map(|character| {
            if character.is_ascii_alphanumeric() || matches!(character, ':' | '.' | '_' | '-') {
                character
            } else {
                '_'
            }
        })
        .collect()
}

/// The note: identifier, source, retrieval date, and the provenance
/// sentence (version + attribution) when it has content.
fn note_text(fields: &Fields, provenance: &Provenance) -> String {
    let mut parts = vec![
        fields.docidentifier.clone(),
        format!("source: {}", provenance.source),
        format!("retrieved: {}", fields.accessed_on),
    ];
    if let Some(note) = provenance.note_text() {
        parts.push(note);
    }
    parts
        .into_iter()
        .filter(|part| !part.is_empty())
        .collect::<Vec<_>>()
        .join("; ")
}

/// BibTeX @misc entry: deterministic key (InChIKey else
/// source:convention:value), title, year, howpublished = \url{link}
/// when the source has a link, and a note carrying the identifier,
/// source, retrieval date, and provenance attribution.
pub fn to_bibtex(substance: &Substance) -> Result<String, Error> {
    let data = citation_data(substance)?;
    let mut lines = vec![format!("@misc{{{},", data.key)];
    lines.push(format!("  title = {{{}}},", bibtex_escape(&data.title)));
    lines.push(format!("  year = {{{}}},", data.year));
    if let Some(link) = &data.link {
        lines.push(format!("  howpublished = {{\\url{{{link}}}}},"));
    }
    lines.push(format!("  note = {{{}}}", bibtex_escape(&data.note)));
    lines.push("}".to_string());
    Ok(lines.join("\n"))
}

/// LaTeX special-character escapes for BibTeX field values.
fn bibtex_escape(text: &str) -> String {
    let mut escaped = String::with_capacity(text.len());
    for character in text.chars() {
        match character {
            '\\' => escaped.push_str(r"\textbackslash{}"),
            '{' => escaped.push_str(r"\{"),
            '}' => escaped.push_str(r"\}"),
            '&' => escaped.push_str(r"\&"),
            '%' => escaped.push_str(r"\%"),
            '$' => escaped.push_str(r"\$"),
            '#' => escaped.push_str(r"\#"),
            '_' => escaped.push_str(r"\_"),
            '~' => escaped.push_str(r"\textasciitilde{}"),
            '^' => escaped.push_str(r"\textasciicircum{}"),
            other => escaped.push(other),
        }
    }
    escaped
}

/// The CSL-JSON item: one object, compact, fixed key order (the URL
/// key is omitted when the source has no link).
#[derive(Serialize)]
struct CslItem<'a> {
    id: &'a str,
    #[serde(rename = "type")]
    item_type: &'a str,
    title: &'a str,
    publisher: &'a str,
    #[serde(rename = "URL", skip_serializing_if = "Option::is_none")]
    url: Option<&'a str>,
    accessed: CslAccessed,
    note: &'a str,
    keyword: String,
}

#[derive(Serialize)]
struct CslAccessed {
    #[serde(rename = "date-parts")]
    date_parts: Vec<Vec<i64>>,
}

/// CSL-JSON item (one object, compact, fixed key order).
pub fn to_csl_json(substance: &Substance) -> Result<String, Error> {
    let data = citation_data(substance)?;
    let date_parts = data
        .accessed_on
        .split('-')
        .map(|part| part.parse::<i64>().unwrap_or(0))
        .collect::<Vec<_>>();
    let item = CslItem {
        id: &data.key,
        item_type: "dataset",
        title: &data.title,
        publisher: &data.publisher,
        url: data.link.as_deref(),
        accessed: CslAccessed {
            date_parts: vec![date_parts],
        },
        note: &data.note,
        keyword: data.keywords.join(", "),
    };
    serde_json::to_string(&item).map_err(|error| Error::Engine(error.to_string()))
}

/// RIS record: TY DATA with TI/AU/PY/UR/N1/ID/KW fields and the
/// ER terminator.
pub fn to_ris(substance: &Substance) -> Result<String, Error> {
    let data = citation_data(substance)?;
    let mut lines = vec![
        "TY  - DATA".to_string(),
        format!("TI  - {}", data.title),
        format!("AU  - {}", data.publisher),
        format!("PY  - {}", data.year),
    ];
    if let Some(link) = &data.link {
        lines.push(format!("UR  - {link}"));
    }
    lines.push(format!("N1  - {}", data.note));
    lines.push(format!("ID  - {}", data.key));
    for keyword in &data.keywords {
        lines.push(format!("KW  - {keyword}"));
    }
    lines.push("ER  - ".to_string());
    Ok(lines.join("\n"))
}

/// The title base prefers the resolved name, then the registry keys
/// (CAS, then InChIKey), then the bare "Substance". The lookup
/// results go through `to_string`, so the chain compiles whether the
/// substance hands out owned strings or borrows (the slice-5
/// contract hands out borrows).
fn title_base(substance: &Substance) -> String {
    substance
        .preferred_name
        .clone()
        .or_else(|| {
            substance
                .identifier_value("cas")
                .map(|value| value.to_string())
        })
        .or_else(|| {
            substance
                .identifier_value("inchikey")
                .map(|value| value.to_string())
        })
        .unwrap_or_else(|| "Substance".to_string())
}

/// The accessed date: the provenance's retrieval date (first ten
/// characters — the ISO timestamp's `YYYY-MM-DD`), or today (UTC)
/// when the resolver recorded no retrieval time.
fn accessed_on(provenance: &crate::resolver::Provenance) -> String {
    match &provenance.retrieved_at {
        Some(timestamp) if timestamp.len() >= 10 => timestamp[..10].to_string(),
        _ => today_utc(),
    }
}

/// Today's UTC date as `YYYY-MM-DD`, from the system clock.
fn today_utc() -> String {
    let seconds = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("system clock before the epoch")
        .as_secs();
    let (year, month, day) = civil_from_days((seconds / 86_400) as i64);
    format!("{year:04}-{month:02}-{day:02}")
}

/// Days since the epoch to a civil (year, month, day) — Howard
/// Hinnant's algorithm, the standard date-arithmetic reference.
fn civil_from_days(days: i64) -> (i64, u32, u32) {
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let day_of_era = (z - era * 146_097) as u64; // [0, 146096]
    let year_of_era =
        (day_of_era - day_of_era / 1460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;
    let year = year_of_era as i64 + era * 400;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let mp = (5 * day_of_year + 2) / 153;
    let day = (day_of_year - (153 * mp + 2) / 5 + 1) as u32;
    let month = if mp < 10 { mp + 3 } else { mp - 9 } as u32;
    (if month <= 2 { year + 1 } else { year }, month, day)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::resolver::Identifier;

    fn provenance(source: &str) -> Provenance {
        Provenance {
            source: source.to_string(),
            retrieved_at: Some("2026-01-05T09:30:00Z".to_string()),
            source_version: None,
            attribution: None,
        }
    }

    fn substance(source: &str, identifiers: &[(&str, &str)]) -> Substance {
        let provenance = provenance(source);
        Substance {
            preferred_name: None,
            synonyms: Vec::new(),
            formula: None,
            molecular_weight: None,
            identifiers: identifiers
                .iter()
                .map(|(convention, value)| Identifier {
                    value: (*value).to_string(),
                    convention: (*convention).to_string(),
                    provenance: Some(provenance.clone()),
                })
                .collect(),
            properties: Vec::new(),
            structure: None,
        }
    }

    #[test]
    fn builds_the_pubchem_payload() {
        let substance = substance(
            "pubchem",
            &[
                ("pubchem-cid", "2244"),
                ("inchikey", "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"),
            ],
        );
        let item = bibitem(&substance).expect("bibitem");
        assert_eq!(item.bibitem_type, "dataset");
        // The title base falls through the registry keys to the
        // InChIKey when no name or CAS is recorded.
        assert_eq!(
            item.title,
            "BSYNRYMUTXBXSQ-UHFFFAOYSA-N - PubChem, U.S. National Library of Medicine substance record"
        );
        assert_eq!(item.docidentifier_type, "pubchem");
        assert_eq!(item.docidentifier, "PubChem CID 2244");
        assert_eq!(item.accessed_on, "2026-01-05");
        assert_eq!(
            item.link,
            Some("https://pubchem.ncbi.nlm.nih.gov/compound/2244".to_string())
        );
        assert_eq!(
            item.keywords,
            ["pubchem-cid=2244", "inchikey=BSYNRYMUTXBXSQ-UHFFFAOYSA-N"]
        );
    }

    #[test]
    fn prefers_the_name_for_the_title_base() {
        let mut substance = substance("pubchem", &[("pubchem-cid", "2244")]);
        substance.preferred_name = Some("2-acetyloxybenzoic acid".to_string());
        let item = bibitem(&substance).expect("bibitem");
        assert!(item.title.starts_with("2-acetyloxybenzoic acid - "));
    }

    #[test]
    fn falls_back_to_the_cas_then_inchikey_then_substance() {
        let cas = substance("example", &[("cas", "50-78-2")]);
        assert!(bibitem(&cas)
            .expect("bibitem")
            .title
            .starts_with("50-78-2 - "));

        let inchikey = substance("example", &[("inchikey", "BSYNRYMUTXBXSQ-UHFFFAOYSA-N")]);
        assert!(bibitem(&inchikey)
            .expect("bibitem")
            .title
            .starts_with("BSYNRYMUTXBXSQ-UHFFFAOYSA-N - "));

        let nothing = substance("example", &[("note", "x")]);
        assert!(bibitem(&nothing)
            .expect("bibitem")
            .title
            .starts_with("Substance - "));
    }

    #[test]
    fn cites_common_chemistry_with_its_own_profile() {
        let substance = substance("common_chemistry", &[("cas", "50-78-2")]);
        let item = bibitem(&substance).expect("bibitem");
        assert_eq!(item.publisher, "CAS Common Chemistry");
        assert_eq!(item.docidentifier, "CAS RN 50-78-2");
        assert_eq!(
            item.link,
            Some("https://commonchemistry.cas.org/detail?cas_rn=50-78-2".to_string())
        );
    }

    #[test]
    fn unknown_sources_fall_back_to_the_default_profile() {
        let substance = substance("example", &[("cas", "50-78-2")]);
        let item = bibitem(&substance).expect("bibitem");
        // publisher falls back to the source name, docid to the first
        // identifier, no link.
        assert_eq!(item.publisher, "example");
        assert_eq!(item.docidentifier, "cas: 50-78-2");
        assert_eq!(item.docidentifier_type, "example");
        assert_eq!(item.link, None);
    }

    #[test]
    fn a_profile_without_its_identifier_still_cites() {
        // PubChem record with no CID recorded: docid falls back to the
        // "{source} substance" shape, no link.
        let substance = substance("pubchem", &[("inchikey", "BSYNRYMUTXBXSQ-UHFFFAOYSA-N")]);
        let item = bibitem(&substance).expect("bibitem");
        assert_eq!(item.docidentifier, "pubchem substance");
        assert_eq!(item.link, None);
    }

    #[test]
    fn raises_for_substances_without_provenance() {
        let bare = Substance {
            preferred_name: None,
            synonyms: Vec::new(),
            formula: None,
            molecular_weight: None,
            identifiers: vec![Identifier {
                value: "50-78-2".to_string(),
                convention: "cas".to_string(),
                provenance: None,
            }],
            properties: Vec::new(),
            structure: None,
        };
        assert_eq!(bibitem(&bare), Err(Error::NoProvenance));
        assert_eq!(
            Error::NoProvenance.to_string(),
            "substance has no provenance - resolve it first (the resolver)"
        );
    }

    #[test]
    fn the_note_travels_from_the_provenance() {
        let mut provenance = provenance("example");
        provenance.source_version = Some("2026.11".to_string());
        provenance.attribution = Some("Example Data Source".to_string());
        let substance = Substance {
            identifiers: vec![Identifier {
                value: "50-78-2".to_string(),
                convention: "cas".to_string(),
                provenance: Some(provenance),
            }],
            ..substance("example", &[]).clone()
        };
        assert_eq!(
            bibitem(&substance).expect("bibitem").note,
            Some("Retrieved from example; version 2026.11; Example Data Source".to_string())
        );
    }

    #[test]
    fn a_retrieval_time_shorter_than_a_date_falls_back_to_today() {
        let mut provenance = provenance("example");
        provenance.retrieved_at = Some("bad".to_string());
        let substance = Substance {
            identifiers: vec![Identifier {
                value: "50-78-2".to_string(),
                convention: "cas".to_string(),
                provenance: Some(provenance),
            }],
            ..substance("example", &[]).clone()
        };
        let item = bibitem(&substance).expect("bibitem");
        assert_eq!(item.accessed_on, today_utc());
    }

    #[test]
    fn civil_days_land_on_known_dates() {
        assert_eq!(civil_from_days(0), (1970, 1, 1));
        assert_eq!(civil_from_days(19_723), (2024, 1, 1)); // 2024-01-01
        assert_eq!(civil_from_days(20_650), (2026, 7, 16)); // 2026-07-16
        assert_eq!(civil_from_days(-1), (1969, 12, 31));
        // The leap day itself.
        assert_eq!(civil_from_days(19_743), (2024, 1, 21));
    }

    #[test]
    fn today_utc_is_the_epoch_day_shape() {
        let today = today_utc();
        assert_eq!(today.len(), 10);
        assert_eq!(today.as_bytes()[4], b'-');
        assert_eq!(today.as_bytes()[7], b'-');
    }

    // -- format writers (#349) -------------------------------------------

    fn pubchem_aspirin() -> Substance {
        let provenance = Provenance {
            source: "pubchem".to_string(),
            retrieved_at: Some("2026-01-05T09:30:00Z".to_string()),
            source_version: None,
            attribution: Some("PubChem, U.S. National Library of Medicine".to_string()),
        };
        let identifier = |convention: &str, value: &str| Identifier {
            value: value.to_string(),
            convention: convention.to_string(),
            provenance: Some(provenance.clone()),
        };
        Substance {
            preferred_name: Some("2-acetyloxybenzoic acid".to_string()),
            synonyms: Vec::new(),
            formula: Some("C9H8O4".to_string()),
            molecular_weight: Some(180.16),
            identifiers: vec![
                identifier("pubchem-cid", "2244"),
                identifier("inchikey", "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"),
                identifier(
                    "inchi",
                    "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
                ),
                identifier("canonical-smiles", "CC(=O)OC1=CC=CC=C1C(=O)O"),
            ],
            properties: Vec::new(),
            structure: None,
        }
    }

    #[test]
    fn writes_a_bibtex_entry_with_deterministic_key_note_and_url() {
        let bibtex = to_bibtex(&pubchem_aspirin()).expect("bibtex");
        assert_eq!(
            bibtex,
            "@misc{BSYNRYMUTXBXSQ-UHFFFAOYSA-N,\n\
             \x20 title = {2-acetyloxybenzoic acid - PubChem, U.S. National Library of Medicine substance record},\n\
             \x20 year = {2026},\n\
             \x20 howpublished = {\\url{https://pubchem.ncbi.nlm.nih.gov/compound/2244}},\n\
             \x20 note = {PubChem CID 2244; source: pubchem; retrieved: 2026-01-05; Retrieved from pubchem; PubChem, U.S. National Library of Medicine}\n\
             }"
        );
    }

    #[test]
    fn escapes_latex_special_characters_in_bibtex_field_values() {
        let mut record = provenance("common_chemistry");
        record.attribution = Some("CAS Common Chemistry (CC BY-NC 4.0)".to_string());
        let substance = Substance {
            identifiers: vec![Identifier {
                value: "50-78-2".to_string(),
                convention: "cas".to_string(),
                provenance: Some(record),
            }],
            ..substance("common_chemistry", &[]).clone()
        };
        let bibtex = to_bibtex(&substance).expect("bibtex");
        assert!(
            bibtex.starts_with("@misc{common_chemistry:cas:50-78-2,"),
            "{bibtex}"
        );
        assert!(bibtex.contains(r"common\_chemistry"), "{bibtex}");
    }

    #[test]
    fn escapes_every_latex_special_character() {
        let substance = Substance {
            preferred_name: Some("A\\B{C}D&E%F$G#H_I~J^K".to_string()),
            identifiers: vec![Identifier {
                value: "X".to_string(),
                convention: "cas".to_string(),
                provenance: Some(provenance("example")),
            }],
            ..substance("example", &[]).clone()
        };
        let bibtex = to_bibtex(&substance).expect("bibtex");
        assert!(
            bibtex.contains(
                r"  title = {A\textbackslash{}B\{C\}D\&E\%F\$G\#H\_I\textasciitilde{}J\textasciicircum{}K - example substance record},"
            ),
            "{bibtex}"
        );
    }

    #[test]
    fn entry_key_falls_back_to_sanitized_source_convention_value() {
        let substance = substance("example", &[("cas", "a b/c")]);
        let bibtex = to_bibtex(&substance).expect("bibtex");
        assert!(bibtex.starts_with("@misc{example:cas:a_b_c,"), "{bibtex}");
    }

    #[test]
    fn writes_a_csl_json_dataset_item_with_fixed_key_order() {
        let csl = to_csl_json(&pubchem_aspirin()).expect("csl");
        assert_eq!(
            csl,
            r#"{"id":"BSYNRYMUTXBXSQ-UHFFFAOYSA-N","type":"dataset","title":"2-acetyloxybenzoic acid - PubChem, U.S. National Library of Medicine substance record","publisher":"PubChem, U.S. National Library of Medicine","URL":"https://pubchem.ncbi.nlm.nih.gov/compound/2244","accessed":{"date-parts":[[2026,1,5]]},"note":"PubChem CID 2244; source: pubchem; retrieved: 2026-01-05; Retrieved from pubchem; PubChem, U.S. National Library of Medicine","keyword":"pubchem-cid=2244, inchikey=BSYNRYMUTXBXSQ-UHFFFAOYSA-N, inchi=InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12), canonical-smiles=CC(=O)OC1=CC=CC=C1C(=O)O"}"#
        );
    }

    #[test]
    fn csl_json_omits_the_url_without_a_link() {
        let csl = to_csl_json(&substance("example", &[("cas", "50-78-2")])).expect("csl");
        assert_eq!(
            csl,
            r#"{"id":"example:cas:50-78-2","type":"dataset","title":"50-78-2 - example substance record","publisher":"example","accessed":{"date-parts":[[2026,1,5]]},"note":"cas: 50-78-2; source: example; retrieved: 2026-01-05","keyword":"cas=50-78-2"}"#
        );
    }

    #[test]
    fn writes_a_ris_data_record_with_the_documented_fields() {
        let ris = to_ris(&pubchem_aspirin()).expect("ris");
        assert_eq!(
            ris,
            "TY  - DATA\n\
             TI  - 2-acetyloxybenzoic acid - PubChem, U.S. National Library of Medicine substance record\n\
             AU  - PubChem, U.S. National Library of Medicine\n\
             PY  - 2026\n\
             UR  - https://pubchem.ncbi.nlm.nih.gov/compound/2244\n\
             N1  - PubChem CID 2244; source: pubchem; retrieved: 2026-01-05; Retrieved from pubchem; PubChem, U.S. National Library of Medicine\n\
             ID  - BSYNRYMUTXBXSQ-UHFFFAOYSA-N\n\
             KW  - pubchem-cid=2244\n\
             KW  - inchikey=BSYNRYMUTXBXSQ-UHFFFAOYSA-N\n\
             KW  - inchi=InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)\n\
             KW  - canonical-smiles=CC(=O)OC1=CC=CC=C1C(=O)O\n\
             ER  - "
        );
    }

    #[test]
    fn ris_omits_the_url_without_a_link() {
        let ris = to_ris(&substance("example", &[("cas", "50-78-2")])).expect("ris");
        assert!(!ris.contains("UR  - "), "{ris}");
        assert!(ris.ends_with("\nER  - "), "{ris}");
    }

    #[test]
    fn write_dispatches_with_relaton_as_the_default() {
        let substance = pubchem_aspirin();
        assert_eq!(
            write(&substance, "relaton").expect("relaton"),
            to_xml(&substance).expect("xml")
        );
        assert_eq!(
            write(&substance, "bibtex").expect("bibtex"),
            to_bibtex(&substance).expect("bibtex")
        );
        for alias in ["csl", "csl-json", "csl_json"] {
            assert_eq!(
                write(&substance, alias).expect("csl"),
                to_csl_json(&substance).expect("csl")
            );
        }
        assert_eq!(
            write(&substance, "ris").expect("ris"),
            to_ris(&substance).expect("ris")
        );
        let error = write(&substance, "endnote").expect_err("unknown format");
        assert_eq!(error, Error::UnknownFormat("endnote".to_string()));
        assert_eq!(
            error.to_string(),
            "unknown citation format \"endnote\" (formats: relaton, bibtex, csl, ris)"
        );
    }

    #[test]
    fn cites_the_new_sources_with_their_own_profiles() {
        for (source, convention, value, publisher, link, docidentifier) in [
            (
                "wikidata",
                "wikidata-qid",
                "Q18216",
                "Wikidata, Wikimedia Foundation",
                "https://www.wikidata.org/wiki/Q18216",
                "Wikidata Q18216",
            ),
            (
                "chebi",
                "chebi",
                "CHEBI:15365",
                "ChEBI, European Bioinformatics Institute (EMBL-EBI)",
                "https://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:15365",
                "ChEBI CHEBI:15365",
            ),
            (
                "chembl",
                "chembl",
                "CHEMBL25",
                "ChEMBL, European Bioinformatics Institute (EMBL-EBI)",
                "https://www.ebi.ac.uk/chembl/compound_report_card/CHEMBL25/",
                "ChEMBL CHEMBL25",
            ),
        ] {
            let substance = substance(source, &[(convention, value)]);
            let item = bibitem(&substance).expect("bibitem");
            assert_eq!(item.publisher, publisher, "{source}");
            assert_eq!(item.link.as_deref(), Some(link), "{source}");
            assert_eq!(item.docidentifier, docidentifier, "{source}");
            assert_eq!(item.docidentifier_type, source, "{source}");
        }
    }

    #[test]
    fn new_profiles_without_their_identifier_still_cite() {
        let substance = substance("chebi", &[("cas", "50-78-2")]);
        let item = bibitem(&substance).expect("bibitem");
        assert_eq!(
            item.publisher,
            "ChEBI, European Bioinformatics Institute (EMBL-EBI)"
        );
        assert_eq!(item.docidentifier, "chebi substance");
        assert_eq!(item.link, None);
    }

    #[test]
    fn format_writers_reject_substances_without_provenance() {
        let bare = Substance {
            preferred_name: None,
            synonyms: Vec::new(),
            formula: None,
            molecular_weight: None,
            identifiers: vec![Identifier {
                value: "50-78-2".to_string(),
                convention: "cas".to_string(),
                provenance: None,
            }],
            properties: Vec::new(),
            structure: None,
        };
        assert_eq!(to_bibtex(&bare), Err(Error::NoProvenance));
        assert_eq!(to_csl_json(&bare), Err(Error::NoProvenance));
        assert_eq!(to_ris(&bare), Err(Error::NoProvenance));
        assert_eq!(write(&bare, "bibtex"), Err(Error::NoProvenance));
    }
}
