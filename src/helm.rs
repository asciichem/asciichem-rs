//! HELM (Hierarchical Editing Language for Macromolecules) ingest and
//! egress edge (asciichem-ruby#353): the Rust mirror of
//! `AsciiChem::Helm`. HELM is an exchange notation, not a native
//! AsciiChem syntax: [`parse_helm`] maps a minimal supported subset to
//! the native `Peptide` / `NucleicAcid` nodes, and [`write_helm`]
//! emits the canonical HELM back.
//!
//! Supported subset:
//! - `PEPTIDE1{His.Ser.Gln}$$$$V2.0` — natural amino acids as
//!   three-letter codes or one-letter codes (`H.S.Q`), and `[dX]`
//!   D-residues (`[dA]` → Ala with modification `D`), in N→C order.
//! - `DNA1{d(A)P.d(G)P.d(C)P.d(T)P}$$$$V2.0` or `DNA1{A.G.C.T}` —
//!   the optional `P` after each `d(B)`, or bare base letters.
//! - `RNA1{R(A)P.R(U)P}$$$$V2.0` or `RNA1{A.U}`.
//!
//! Everything outside the native node (other chemistries, monomer
//! brackets, connections, caps, modifications) is rejected with a
//! positioned `ParseError` naming the offset.

use std::fmt;

use crate::model::{
    nucleic_bases, nucleic_other_base, ruby_inspect, Node, NucleicAcid, NucleicBase, Peptide,
    PeptideResidue, NUCLEIC_DEFAULT_DIRECTION, NUCLEIC_KINDS, PEPTIDE_DEFAULT_DIRECTION,
    PEPTIDE_RESIDUE_CODES,
};
use crate::ParseError;

/// The only HELM version this edge speaks.
pub const HELM_VERSION: &str = "V2.0";
/// The `$$$$` version terminator between the polymer sections and the
/// version header.
pub const HELM_HEADER: &str = "$$$$";

const SUPPORTED_SECTIONS: [&str; 3] = ["PEPTIDE1", "DNA1", "RNA1"];

/// One-letter ⟷ three-letter natural amino-acid codes (the reference's
/// `PEPTIDE_ONE_LETTER`).
const PEPTIDE_ONE_LETTER: [(&str, &str); 20] = [
    ("A", "Ala"),
    ("R", "Arg"),
    ("N", "Asn"),
    ("D", "Asp"),
    ("C", "Cys"),
    ("Q", "Gln"),
    ("E", "Glu"),
    ("G", "Gly"),
    ("H", "His"),
    ("I", "Ile"),
    ("L", "Leu"),
    ("K", "Lys"),
    ("M", "Met"),
    ("F", "Phe"),
    ("P", "Pro"),
    ("S", "Ser"),
    ("T", "Thr"),
    ("W", "Trp"),
    ("Y", "Tyr"),
    ("V", "Val"),
];

fn one_letter_to_code(letter: &str) -> Option<&'static str> {
    PEPTIDE_ONE_LETTER
        .iter()
        .find(|(one, _)| *one == letter)
        .map(|(_, code)| *code)
}

fn code_to_one_letter(code: &str) -> Option<&'static str> {
    PEPTIDE_ONE_LETTER
        .iter()
        .find(|(_, three)| *three == code)
        .map(|(one, _)| *one)
}

/// HELM egress failure — the reference's `FormatError`: the model has
/// no minimal-HELM form (reversed direction, terminal caps,
/// modifications, non-biologic nodes). Never a silent simplification.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FormatError {
    pub message: String,
}

impl fmt::Display for FormatError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for FormatError {}

fn format_error(message: impl Into<String>) -> FormatError {
    FormatError {
        message: message.into(),
    }
}

fn helm_error(message: &str, offset: usize) -> ParseError {
    ParseError {
        message: format!("HELM parse error at offset {offset}: {message}"),
    }
}

/// The character offset of a byte index (the reference reports
/// character offsets).
fn char_offset(text: &str, byte_index: usize) -> usize {
    text[..byte_index].chars().count()
}

/// Parses a supported HELM string into a formula's nodes — one
/// `Peptide` or `NucleicAcid` node (the reference's `Helm.parse`).
pub fn parse_helm(source: &str) -> Result<Vec<Node>, ParseError> {
    let text = source;
    let Some(header_byte) = text.find(HELM_HEADER) else {
        return Err(helm_error(
            &format!("missing the {HELM_HEADER} version terminator"),
            text.chars().count(),
        ));
    };
    let header_index = char_offset(text, header_byte);
    let version_offset = header_index + HELM_HEADER.len();
    let version = text[header_byte + HELM_HEADER.len()..].trim();
    if version != HELM_VERSION {
        return Err(helm_error(
            &format!(
                "unsupported HELM version {} (expected {HELM_VERSION})",
                ruby_inspect(version)
            ),
            version_offset,
        ));
    }
    parse_section(&text[..header_byte])
}

fn parse_section(section: &str) -> Result<Vec<Node>, ParseError> {
    if let Some(byte_index) = section.find(['|', '$']) {
        return Err(helm_error(
            "only a single HELM polymer section is supported",
            char_offset(section, byte_index),
        ));
    }
    let Some((name, name_end)) = section_name(section) else {
        return Err(helm_error(
            &format!(
                "malformed HELM polymer section {} (expected PEPTIDE1{{...}}, DNA1{{...}}, or RNA1{{...}})",
                ruby_inspect(section)
            ),
            0,
        ));
    };
    if !SUPPORTED_SECTIONS.contains(&name) {
        return Err(helm_error(
            &format!(
                "unsupported HELM polymer {} (supported: {})",
                ruby_inspect(name),
                SUPPORTED_SECTIONS.join(", ")
            ),
            0,
        ));
    }
    let body_byte = name_end;
    let body_offset = char_offset(section, body_byte);
    let Some(closing_byte) = section[body_byte..].find('}').map(|i| i + body_byte) else {
        return Err(helm_error(
            "malformed HELM polymer section: missing '}'",
            section.chars().count(),
        ));
    };
    if closing_byte != section.len() - 1 {
        return Err(helm_error(
            "unexpected content after the HELM polymer body",
            char_offset(section, closing_byte) + 1,
        ));
    }
    let payload = &section[body_byte..section.len() - 1];
    match name {
        "PEPTIDE1" => peptide_node(payload, body_offset),
        "DNA1" => nucleic_node("DNA", payload, body_offset),
        _ => nucleic_node("RNA", payload, body_offset),
    }
}

/// `\A([A-Za-z][A-Za-z0-9]*)\{`: the section name plus the byte index
/// just past the opening brace.
fn section_name(section: &str) -> Option<(&str, usize)> {
    let bytes = section.as_bytes();
    let &first = bytes.first()?;
    if !first.is_ascii_alphabetic() {
        return None;
    }
    let mut end = 1usize;
    while end < bytes.len() && bytes[end].is_ascii_alphanumeric() {
        end += 1;
    }
    if bytes.get(end).copied() == Some(b'{') {
        Some((&section[..end], end + 1))
    } else {
        None
    }
}

// -- parsing -------------------------------------------------------------

fn peptide_node(payload: &str, body_offset: usize) -> Result<Vec<Node>, ParseError> {
    let mut residues = Vec::new();
    for (token, offset) in split_monomers(payload, body_offset, "peptide")? {
        residues.push(parse_peptide_monomer(token, offset)?);
    }
    Ok(vec![Node::Peptide(Peptide {
        name: None,
        direction: PEPTIDE_DEFAULT_DIRECTION.to_string(),
        n_cap: None,
        c_cap: None,
        residues,
    })])
}

fn parse_peptide_monomer(token: &str, offset: usize) -> Result<PeptideResidue, ParseError> {
    // `\A\[d([A-Z])\]\z`
    if let Some(inner) = token
        .strip_prefix("[d")
        .and_then(|rest| rest.strip_suffix(']'))
    {
        let mut chars = inner.chars();
        if let (Some(letter), None) = (chars.next(), chars.next()) {
            if letter.is_ascii_uppercase() {
                let letter = letter.to_string();
                let Some(code) = one_letter_to_code(&letter) else {
                    return Err(helm_error(
                        &format!("unknown D-residue {} in HELM peptide", ruby_inspect(token)),
                        offset,
                    ));
                };
                return Ok(PeptideResidue {
                    code: code.to_string(),
                    modification: Some("D".to_string()),
                });
            }
        }
    }
    if token.starts_with('[') {
        return Err(helm_error(
            &format!(
                "unsupported HELM peptide monomer {} (only natural residues and [dX] D-residues are supported)",
                ruby_inspect(token)
            ),
            offset,
        ));
    }
    let code = match one_letter_to_code(token) {
        Some(code) => code,
        None if PEPTIDE_RESIDUE_CODES.contains(&token) => token,
        None => {
            return Err(helm_error(
                &format!(
                    "unknown HELM peptide monomer {} (expected a one-letter or three-letter natural amino-acid code)",
                    ruby_inspect(token)
                ),
                offset,
            ))
        }
    };
    Ok(PeptideResidue {
        code: code.to_string(),
        modification: None,
    })
}

fn nucleic_node(kind: &str, payload: &str, body_offset: usize) -> Result<Vec<Node>, ParseError> {
    let mut bases = Vec::new();
    for (token, offset) in split_monomers(payload, body_offset, "nucleic-acid")? {
        bases.push(parse_nucleic_monomer(kind, token, offset)?);
    }
    Ok(vec![Node::NucleicAcid(NucleicAcid {
        name: None,
        kind: kind.to_string(),
        direction: NUCLEIC_DEFAULT_DIRECTION.to_string(),
        n_cap: None,
        c_cap: None,
        bases,
    })])
}

fn parse_nucleic_monomer(
    kind: &str,
    token: &str,
    offset: usize,
) -> Result<NucleicBase, ParseError> {
    if let Some((sugar, letter)) = sugar_monomer(token) {
        let expected = if kind == "DNA" { "d" } else { "R" };
        if sugar != expected {
            return Err(helm_error(
                &format!(
                    "HELM {kind}1 monomer {} uses the wrong sugar ({kind} uses {expected}(BASE))",
                    ruby_inspect(token)
                ),
                offset,
            ));
        }
        return nucleic_base(kind, letter, token, offset);
    }
    let mut chars = token.chars();
    if let (Some(letter), None) = (chars.next(), chars.next()) {
        if matches!(letter, 'A' | 'C' | 'G' | 'T' | 'U') {
            let letter = letter.to_string();
            return nucleic_base(kind, &letter, token, offset);
        }
    }
    Err(helm_error(
        &format!("unsupported HELM {kind}1 monomer {}", ruby_inspect(token)),
        offset,
    ))
}

/// `\A([dR])\(([ACGTU])\)P?\z` → (sugar, base letter).
fn sugar_monomer(token: &str) -> Option<(&'static str, &'static str)> {
    let (sugar, rest) = if let Some(rest) = token.strip_prefix("d(") {
        ("d", rest)
    } else {
        ("R", token.strip_prefix("R(")?)
    };
    let body = rest.strip_suffix(")P").or_else(|| rest.strip_suffix(')'))?;
    let letter = match body {
        "A" => "A",
        "C" => "C",
        "G" => "G",
        "T" => "T",
        "U" => "U",
        _ => return None,
    };
    Some((sugar, letter))
}

fn nucleic_base(
    kind: &str,
    letter: &str,
    token: &str,
    offset: usize,
) -> Result<NucleicBase, ParseError> {
    let allowed = nucleic_bases(kind).unwrap_or(&[]);
    if allowed.contains(&letter) {
        return Ok(NucleicBase {
            code: letter.to_string(),
            modification: None,
        });
    }
    if Some(letter) == nucleic_other_base(kind) {
        return Err(helm_error(
            &format!(
                "HELM {kind}1 does not accept base {letter} (mixed alphabets: {kind} accepts {})",
                allowed.join(", ")
            ),
            offset,
        ));
    }
    Err(helm_error(
        &format!(
            "HELM {kind}1 monomer {} is not allowed (allowed bases: {})",
            ruby_inspect(token),
            allowed.join(", ")
        ),
        offset,
    ))
}

/// Dot-separated monomer list with each token's absolute character
/// offset in the source (the body offset is the payload start).
fn split_monomers<'a>(
    payload: &'a str,
    body_offset: usize,
    kind: &str,
) -> Result<Vec<(&'a str, usize)>, ParseError> {
    if payload.is_empty() {
        return Err(helm_error(
            &format!("HELM {kind} polymer contains no monomers"),
            body_offset,
        ));
    }
    let mut tokens = Vec::new();
    let mut cursor = 0usize;
    for raw in payload.split('.') {
        let offset = body_offset + cursor;
        if raw.is_empty() {
            return Err(helm_error(&format!("empty HELM {kind} monomer"), offset));
        }
        if raw != raw.trim() {
            return Err(helm_error(
                &format!("whitespace is not allowed in a HELM {kind} monomer"),
                offset,
            ));
        }
        tokens.push((raw, offset));
        cursor += raw.chars().count() + 1;
    }
    Ok(tokens)
}

// -- writing -------------------------------------------------------------

/// Emits canonical HELM for a peptide or nucleic-acid node (or a
/// formula holding exactly one of them). Reversed direction, terminal
/// caps, and modifications have no minimal-HELM form and raise a
/// `FormatError`; the model is never silently simplified (the
/// reference's `Helm.write`).
pub fn write_helm(nodes: &[Node]) -> Result<String, FormatError> {
    let node = single_node(nodes)?;
    match node {
        Node::Peptide(peptide) => write_peptide(peptide),
        Node::NucleicAcid(nucleic) => write_nucleic(nucleic),
        other => Err(format_error(format!(
            "HELM output supports a peptide or nucleic-acid node, got {}",
            ruby_class_name(other)
        ))),
    }
}

fn single_node(nodes: &[Node]) -> Result<&Node, FormatError> {
    if nodes.len() != 1 {
        return Err(format_error(format!(
            "HELM output needs exactly one peptide or nucleic-acid node, got {} node(s)",
            nodes.len()
        )));
    }
    Ok(&nodes[0])
}

fn ruby_class_name(node: &Node) -> &'static str {
    match node {
        Node::Atom(_) => "AsciiChem::Model::Atom",
        Node::Bond(_) => "AsciiChem::Model::Bond",
        Node::Group(_) => "AsciiChem::Model::Group",
        Node::Molecule(_) => "AsciiChem::Model::Molecule",
        Node::Adduct(_) => "AsciiChem::Model::Adduct",
        Node::Electron(_) => "AsciiChem::Model::Electron",
        Node::Cell(_) => "AsciiChem::Model::Cell",
        Node::Reaction(_) => "AsciiChem::Model::Reaction",
        Node::ReactionCascade(_) => "AsciiChem::Model::ReactionCascade",
        Node::ElectronConfiguration(_) => "AsciiChem::Model::ElectronConfiguration",
        Node::Mechanism(_) => "AsciiChem::Model::Mechanism",
        Node::Crystal(_) => "AsciiChem::Model::Crystal",
        Node::Spectrum(_) => "AsciiChem::Model::Spectrum",
        Node::Calculation(_) => "AsciiChem::Model::Calculation",
        Node::ZMatrix(_) => "AsciiChem::Model::ZMatrix",
        Node::Polymer(_) => "AsciiChem::Model::Polymer",
        Node::Peptide(_) => "AsciiChem::Model::Peptide",
        Node::NucleicAcid(_) => "AsciiChem::Model::NucleicAcid",
        Node::EmbeddedMath(_) => "AsciiChem::Model::EmbeddedMath",
        Node::Text(_) => "AsciiChem::Model::Text",
    }
}

/// `nil` or the Ruby-inspect-quoted string (the reference's
/// `#{value.inspect}` over a nullable attribute).
fn ruby_option_inspect(value: &Option<String>) -> String {
    match value {
        Some(text) => ruby_inspect(text),
        None => "nil".to_string(),
    }
}

fn write_peptide(peptide: &Peptide) -> Result<String, FormatError> {
    if peptide.direction != PEPTIDE_DEFAULT_DIRECTION {
        return Err(format_error(format!(
            "HELM output cannot express peptide direction {} (only N->C)",
            ruby_inspect(&peptide.direction)
        )));
    }
    if peptide.n_cap.is_some() || peptide.c_cap.is_some() {
        return Err(format_error(format!(
            "HELM output cannot express peptide terminal caps (N={}, C={})",
            ruby_option_inspect(&peptide.n_cap),
            ruby_option_inspect(&peptide.c_cap)
        )));
    }
    if peptide.residues.is_empty() {
        return Err(format_error(
            "HELM output needs at least one peptide residue",
        ));
    }
    let mut letters = Vec::with_capacity(peptide.residues.len());
    for residue in &peptide.residues {
        letters.push(peptide_letter(residue)?);
    }
    Ok(format!(
        "PEPTIDE1{{{}}}{HELM_HEADER}{HELM_VERSION}",
        letters.join(".")
    ))
}

fn peptide_letter(residue: &PeptideResidue) -> Result<&'static str, FormatError> {
    if let Some(modification) = &residue.modification {
        return Err(format_error(format!(
            "HELM output cannot express peptide modification {} on {} (only unmodified natural residues)",
            ruby_inspect(modification),
            residue.code
        )));
    }
    code_to_one_letter(&residue.code).ok_or_else(|| {
        format_error(format!(
            "HELM output has no one-letter code for peptide residue {}",
            ruby_inspect(&residue.code)
        ))
    })
}

fn write_nucleic(node: &NucleicAcid) -> Result<String, FormatError> {
    if node.direction != NUCLEIC_DEFAULT_DIRECTION {
        return Err(format_error(format!(
            "HELM output cannot express nucleic-acid direction {} (only 5->3)",
            ruby_inspect(&node.direction)
        )));
    }
    if node.n_cap.is_some() || node.c_cap.is_some() {
        return Err(format_error(format!(
            "HELM output cannot express nucleic-acid terminal caps (N={}, C={})",
            ruby_option_inspect(&node.n_cap),
            ruby_option_inspect(&node.c_cap)
        )));
    }
    if !NUCLEIC_KINDS.contains(&node.kind.as_str()) {
        return Err(format_error(format!(
            "HELM output has no nucleic-acid kind {} (allowed: {})",
            ruby_inspect(&node.kind),
            NUCLEIC_KINDS.join(", ")
        )));
    }
    if node.bases.is_empty() {
        return Err(format_error(
            "HELM output needs at least one nucleic-acid base",
        ));
    }
    let mut monomers = Vec::with_capacity(node.bases.len());
    for base in &node.bases {
        monomers.push(nucleic_monomer_text(&node.kind, base)?);
    }
    Ok(format!(
        "{}1{{{}}}{HELM_HEADER}{HELM_VERSION}",
        node.kind,
        monomers.join(".")
    ))
}

fn nucleic_monomer_text(kind: &str, base: &NucleicBase) -> Result<String, FormatError> {
    if let Some(modification) = &base.modification {
        return Err(format_error(format!(
            "HELM output cannot express nucleic-acid modification {} on base {}",
            ruby_inspect(modification),
            base.code
        )));
    }
    let allowed = nucleic_bases(kind).unwrap_or(&[]);
    if !allowed.contains(&base.code.as_str()) {
        return Err(format_error(format!(
            "HELM output cannot express base {} in a {kind} sequence (allowed: {})",
            ruby_inspect(&base.code),
            allowed.join(", ")
        )));
    }
    let sugar = if kind == "DNA" { "d" } else { "R" };
    Ok(format!("{sugar}({})P", base.code))
}
