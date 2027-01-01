//! HELM (Hierarchical Editing Language for Macromolecules) ingest and
//! egress edge (asciichem-ruby#353, asciichem-ruby#374): the Rust
//! mirror of `AsciiChem::Helm`. HELM is an exchange notation, not a
//! native AsciiChem syntax: [`parse_helm`] maps the supported subset to
//! the native `Peptide` / `NucleicAcid` nodes, and [`write_helm`] emits
//! the canonical HELM back.
//!
//! Supported subset:
//! - `PEPTIDE1{His.Ser.Gln}$$$$V2.0` — natural amino acids as
//!   three-letter codes or one-letter codes (`H.S.Q`, including `U`
//!   for Sec and `O` for Pyl); `[dX]` D-residues (`[dA]` -> Ala with
//!   modification `D`); bracketed residue modifications
//!   `[Ac-Ala]`/`[Ala-NH2]` (prefix and suffix modifiers); and
//!   terminal caps `[N=Ac]`/`[C=NH2]` (plus the aliases `[ac]`/`[Ac]`
//!   at the N-terminus and `[am]`/`[NH2]` at the C-terminus).
//! - `DNA1{d(A)P.d(G)P.d(C)P.d(T)P}$$$$V2.0` or `DNA1{A.G.C.T}` —
//!   the optional `P` after each `d(B)`, or bare base letters; a
//!   modification is carried inside the sugar parentheses as
//!   `d(C(m6A))P` (bare `C(m6A)` also accepted); terminal caps as
//!   `[N=OH]` / `[C=OH]`.
//! - `RNA1{R(A)P.R(U)P}$$$$V2.0` or `RNA1{A.U}`.
//!
//! Sequences are always written in chemical order (N->C for peptides,
//! 5'->3' for nucleic acids): a reversed AsciiChem direction is emitted
//! in chemical order, and ingest always produces the default direction
//! (`N->C` / `5->3`). Everything outside the supported subset (other
//! chemistries, connection sections) is rejected with a positioned
//! `ParseError` naming the offset.

use std::fmt;

use crate::model::{
    is_ruby_space, nucleic_bases, nucleic_other_base, peptide_code_for_letter,
    peptide_letter_for_code, ruby_class_name, ruby_inspect, ruby_strip, Node, NucleicAcid,
    NucleicBase, Peptide, PeptideResidue, NUCLEIC_DEFAULT_DIRECTION, NUCLEIC_KINDS,
    PEPTIDE_DEFAULT_DIRECTION, PEPTIDE_PREFIX_MODIFIERS, PEPTIDE_RESIDUE_CODES,
    PEPTIDE_SUFFIX_MODIFIERS,
};
use crate::ParseError;

/// The only HELM version this edge speaks.
pub const HELM_VERSION: &str = "V2.0";
/// The `$$$$` version terminator between the polymer sections and the
/// version header.
pub const HELM_HEADER: &str = "$$$$";

const SUPPORTED_SECTIONS: [&str; 3] = ["PEPTIDE1", "DNA1", "RNA1"];

/// HELM egress failure — the reference's `FormatError`: the model has
/// no HELM form (non-biologic nodes, an invalid modification, a base
/// outside the kind's alphabet, an empty sequence). Never a silent
/// simplification.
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
    let version = ruby_strip(&text[header_byte + HELM_HEADER.len()..]);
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
    let payload = &section[body_byte..closing_byte];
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

/// Generic terminal cap token `\\A\\[([NC])=([^\\[\\]\\s]+)\\]\\z`:
/// `(side, value)`.
fn cap_pattern(token: &str) -> Option<(&'static str, &str)> {
    let inner = token.strip_prefix('[')?.strip_suffix(']')?;
    let (side, value) = inner.split_once('=')?;
    let side = match side {
        "N" => "N",
        "C" => "C",
        _ => return None,
    };
    if value.is_empty() {
        return None;
    }
    if value
        .chars()
        .any(|ch| ch == '[' || ch == ']' || is_ruby_space(ch))
    {
        return None;
    }
    Some((side, value))
}

/// Generic terminal cap token `[N=...]` / `[C=...]`. Only the first
/// token may be an N cap and only the last a C cap.
fn generic_cap(
    token: &str,
    offset: usize,
    token_count: usize,
    index: usize,
    kind: &str,
) -> Result<Option<(&'static str, String)>, ParseError> {
    let Some((side, value)) = cap_pattern(token) else {
        return Ok(None);
    };
    if side == "N" && index > 0 {
        return Err(helm_error(
            &format!(
                "HELM {kind} N-terminal cap {} must be the first monomer",
                ruby_inspect(token)
            ),
            offset,
        ));
    }
    if side == "C" && index != token_count - 1 {
        return Err(helm_error(
            &format!(
                "HELM {kind} C-terminal cap {} must be the last monomer",
                ruby_inspect(token)
            ),
            offset,
        ));
    }
    Ok(Some((side, value.to_string())))
}

/// Pistoia-style cap aliases: `[ac]`/`[Ac]` as the first monomer is an
/// N-terminal Ac cap, `[am]`/`[NH2]` as the last is a C-terminal NH2
/// cap.
fn alias_cap(
    token: &str,
    offset: usize,
    token_count: usize,
    index: usize,
) -> Result<Option<(&'static str, String)>, ParseError> {
    match token {
        "[ac]" | "[Ac]" => {
            if index != 0 {
                return Err(helm_error(
                    &format!(
                        "HELM peptide N-terminal cap {} must be the first monomer",
                        ruby_inspect(token)
                    ),
                    offset,
                ));
            }
            Ok(Some(("N", "Ac".to_string())))
        }
        "[am]" | "[NH2]" => {
            if index != token_count - 1 {
                return Err(helm_error(
                    &format!(
                        "HELM peptide C-terminal cap {} must be the last monomer",
                        ruby_inspect(token)
                    ),
                    offset,
                ));
            }
            Ok(Some(("C", "NH2".to_string())))
        }
        _ => Ok(None),
    }
}

fn peptide_node(payload: &str, body_offset: usize) -> Result<Vec<Node>, ParseError> {
    let tokens = split_monomers(payload, body_offset, "peptide")?;
    let token_count = tokens.len();
    let mut n_cap: Option<String> = None;
    let mut c_cap: Option<String> = None;
    let mut residues = Vec::new();
    for (index, (token, offset)) in tokens.iter().enumerate() {
        let cap = match generic_cap(token, *offset, token_count, index, "peptide")? {
            Some(cap) => Some(cap),
            None => alias_cap(token, *offset, token_count, index)?,
        };
        if let Some((side, value)) = cap {
            if side == "N" {
                n_cap = Some(value);
            } else {
                c_cap = Some(value);
            }
        } else {
            residues.push(parse_peptide_monomer(token, *offset)?);
        }
    }
    if residues.is_empty() {
        return Err(helm_error(
            "HELM peptide polymer contains no residues",
            body_offset,
        ));
    }
    Ok(vec![Node::Peptide(Peptide {
        name: None,
        direction: PEPTIDE_DEFAULT_DIRECTION.to_string(),
        n_cap,
        c_cap,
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
                let Some(code) = peptide_code_for_letter(&letter) else {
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
        return bracket_modified_residue(token, offset);
    }
    let code = match peptide_code_for_letter(token) {
        Some(code) => code.to_string(),
        None => three_letter_residue(token, offset)?.to_string(),
    };
    Ok(PeptideResidue {
        code,
        modification: None,
    })
}

/// `\A\[([A-Za-z0-9]+)-([A-Za-z0-9]+)\]\z` -> `(first, second)`.
fn split_bracket_modification(token: &str) -> Option<(&str, &str)> {
    let inner = token.strip_prefix('[')?.strip_suffix(']')?;
    let (first, second) = inner.split_once('-')?;
    if first.is_empty() || second.is_empty() {
        return None;
    }
    if !first.chars().all(|ch| ch.is_ascii_alphanumeric())
        || !second.chars().all(|ch| ch.is_ascii_alphanumeric())
    {
        return None;
    }
    Some((first, second))
}

/// Bracketed residue modifications in canonical label form:
/// `[Ac-Ala]`, `[Boc-Gly]`, `[Ala-NH2]`, `[Ser-OH]`.
fn bracket_modified_residue(token: &str, offset: usize) -> Result<PeptideResidue, ParseError> {
    if let Some((first, second)) = split_bracket_modification(token) {
        if PEPTIDE_PREFIX_MODIFIERS.contains(&first) && PEPTIDE_RESIDUE_CODES.contains(&second) {
            return Ok(PeptideResidue {
                code: second.to_string(),
                modification: Some(first.to_string()),
            });
        }
        if PEPTIDE_RESIDUE_CODES.contains(&first) && PEPTIDE_SUFFIX_MODIFIERS.contains(&second) {
            return Ok(PeptideResidue {
                code: first.to_string(),
                modification: Some(second.to_string()),
            });
        }
    }
    Err(helm_error(
        &format!(
            "unsupported HELM peptide monomer {} (only natural residues, [dX] D-residues, \
             bracketed modifications such as [Ac-Ala] or [Ala-NH2], and terminal caps are supported)",
            ruby_inspect(token)
        ),
        offset,
    ))
}

fn three_letter_residue(token: &str, offset: usize) -> Result<&'static str, ParseError> {
    if let Some(code) = PEPTIDE_RESIDUE_CODES
        .iter()
        .find(|code| **code == token)
        .copied()
    {
        return Ok(code);
    }
    Err(helm_error(
        &format!(
            "unknown HELM peptide monomer {} (expected a one-letter or three-letter natural amino-acid code)",
            ruby_inspect(token)
        ),
        offset,
    ))
}

fn nucleic_node(kind: &str, payload: &str, body_offset: usize) -> Result<Vec<Node>, ParseError> {
    let tokens = split_monomers(payload, body_offset, "nucleic-acid")?;
    let token_count = tokens.len();
    let mut n_cap: Option<String> = None;
    let mut c_cap: Option<String> = None;
    let mut bases = Vec::new();
    for (index, (token, offset)) in tokens.iter().enumerate() {
        if let Some((side, value)) =
            generic_cap(token, *offset, token_count, index, "nucleic-acid")?
        {
            if side == "N" {
                n_cap = Some(value);
            } else {
                c_cap = Some(value);
            }
        } else {
            bases.push(parse_nucleic_monomer(kind, token, *offset)?);
        }
    }
    if bases.is_empty() {
        return Err(helm_error(
            "HELM nucleic-acid polymer contains no monomers",
            body_offset,
        ));
    }
    Ok(vec![Node::NucleicAcid(NucleicAcid {
        name: None,
        kind: kind.to_string(),
        direction: NUCLEIC_DEFAULT_DIRECTION.to_string(),
        n_cap,
        c_cap,
        bases,
    })])
}

/// Parses a base letter plus an optional parenthesised modification:
/// `([ACGTU])(?:\(([^()]+)\))?\z`.
fn base_with_modification(body: &str) -> Option<(&'static str, Option<&str>)> {
    let mut chars = body.chars();
    let letter = match chars.next()? {
        'A' => "A",
        'C' => "C",
        'G' => "G",
        'T' => "T",
        'U' => "U",
        _ => return None,
    };
    let rest = chars.as_str();
    if rest.is_empty() {
        return Some((letter, None));
    }
    let inner = rest.strip_prefix('(')?.strip_suffix(')')?;
    if inner.is_empty() || inner.contains('(') || inner.contains(')') {
        return None;
    }
    Some((letter, Some(inner)))
}

/// `\A([dR])\(([ACGTU])(?:\(([^()]+)\))?\)P?\z` -> (sugar, letter,
/// modification).
fn sugar_monomer(token: &str) -> Option<(&'static str, &'static str, Option<&str>)> {
    let (sugar, rest) = if let Some(rest) = token.strip_prefix("d(") {
        ("d", rest)
    } else {
        ("R", token.strip_prefix("R(")?)
    };
    // The sugar closes with `)` and an optional trailing `P`.
    let without_p = rest.strip_suffix('P').unwrap_or(rest);
    let body = without_p.strip_suffix(')')?;
    let (letter, modification) = base_with_modification(body)?;
    Some((sugar, letter, modification))
}

fn parse_nucleic_monomer(
    kind: &str,
    token: &str,
    offset: usize,
) -> Result<NucleicBase, ParseError> {
    if let Some((sugar, letter, modification)) = sugar_monomer(token) {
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
        return nucleic_base(kind, letter, modification, token, offset);
    }
    if let Some((letter, modification)) = base_with_modification(token) {
        return nucleic_base(kind, letter, modification, token, offset);
    }
    Err(helm_error(
        &format!("unsupported HELM {kind}1 monomer {}", ruby_inspect(token)),
        offset,
    ))
}

fn nucleic_base(
    kind: &str,
    letter: &'static str,
    modification: Option<&str>,
    token: &str,
    offset: usize,
) -> Result<NucleicBase, ParseError> {
    if let Some(modification) = modification {
        if modification.chars().any(is_ruby_space) {
            return Err(helm_error(
                &format!(
                    "HELM {kind}1 base modification {} must not contain whitespace",
                    ruby_inspect(modification)
                ),
                offset,
            ));
        }
    }
    let allowed = nucleic_bases(kind).unwrap_or(&[]);
    if allowed.contains(&letter) {
        return Ok(NucleicBase {
            code: letter.to_string(),
            modification: modification.map(str::to_string),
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
        if raw != ruby_strip(raw) {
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
/// formula holding exactly one of them). Sequences are emitted in
/// chemical order, so reversed directions are expressed by reversing
/// the monomer order; modifications and terminal caps have a
/// documented bracket form (the reference's `Helm.write`).
pub fn write_helm(nodes: &[Node]) -> Result<String, FormatError> {
    let node = single_node(nodes)?;
    write_helm_node(node)
}

/// Emits canonical HELM for a single node (the reference's
/// `Helm.write(node)` form).
pub fn write_helm_node(node: &Node) -> Result<String, FormatError> {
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

fn write_peptide(peptide: &Peptide) -> Result<String, FormatError> {
    if peptide.residues.is_empty() {
        return Err(format_error(
            "HELM output needs at least one peptide residue",
        ));
    }
    let mut tokens: Vec<String> = Vec::new();
    if let Some(n_cap) = &peptide.n_cap {
        tokens.push(cap_token("N", n_cap)?);
    }
    for residue in peptide.n_to_c_residues() {
        tokens.push(peptide_monomer_text(residue)?);
    }
    if let Some(c_cap) = &peptide.c_cap {
        tokens.push(cap_token("C", c_cap)?);
    }
    Ok(format!(
        "PEPTIDE1{{{}}}{HELM_HEADER}{HELM_VERSION}",
        tokens.join(".")
    ))
}

fn peptide_monomer_text(residue: &PeptideResidue) -> Result<String, FormatError> {
    let letter = peptide_letter_for_code(&residue.code);
    match residue.modification.as_deref() {
        None | Some("") => {
            let Some(letter) = letter else {
                return Err(format_error(format!(
                    "HELM output has no one-letter code for peptide residue {}",
                    ruby_inspect(&residue.code)
                )));
            };
            Ok(letter.to_string())
        }
        Some("D") => {
            let Some(letter) = letter else {
                return Err(format_error(format!(
                    "HELM output has no one-letter code for peptide residue {}",
                    ruby_inspect(&residue.code)
                )));
            };
            Ok(format!("[d{letter}]"))
        }
        Some(modification) if PEPTIDE_PREFIX_MODIFIERS.contains(&modification) => {
            Ok(format!("[{modification}-{}]", residue.code))
        }
        Some(modification) if PEPTIDE_SUFFIX_MODIFIERS.contains(&modification) => {
            Ok(format!("[{}-{modification}]", residue.code))
        }
        Some(modification) => Err(format_error(format!(
            "HELM output cannot express peptide modification {} on {}",
            ruby_inspect(modification),
            residue.code
        ))),
    }
}

fn write_nucleic(node: &NucleicAcid) -> Result<String, FormatError> {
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
    let mut tokens: Vec<String> = Vec::new();
    if let Some(n_cap) = &node.n_cap {
        tokens.push(cap_token("N", n_cap)?);
    }
    for base in node.five_to_three_bases() {
        tokens.push(nucleic_monomer_text(&node.kind, base)?);
    }
    if let Some(c_cap) = &node.c_cap {
        tokens.push(cap_token("C", c_cap)?);
    }
    Ok(format!(
        "{}1{{{}}}{HELM_HEADER}{HELM_VERSION}",
        node.kind,
        tokens.join(".")
    ))
}

fn nucleic_monomer_text(kind: &str, base: &NucleicBase) -> Result<String, FormatError> {
    let allowed = nucleic_bases(kind).unwrap_or(&[]);
    if !allowed.contains(&base.code.as_str()) {
        return Err(format_error(format!(
            "HELM output cannot express base {} in a {kind} sequence (allowed: {})",
            ruby_inspect(&base.code),
            allowed.join(", ")
        )));
    }
    let modification = base.modification.as_deref();
    if let Some(modification) = modification {
        if modification
            .chars()
            .any(|ch| ch == '(' || ch == ')' || ch == '.' || is_ruby_space(ch))
        {
            return Err(format_error(format!(
                "HELM output cannot express nucleic-acid modification {} on base {}",
                ruby_inspect(modification),
                base.code
            )));
        }
    }
    let monomer = match modification {
        Some(modification) if !modification.is_empty() => format!("{}({modification})", base.code),
        _ => base.code.clone(),
    };
    let sugar = if kind == "DNA" { "d" } else { "R" };
    Ok(format!("{sugar}({monomer})P"))
}

/// `[N=value]` / `[C=value]`; a cap that is empty or carries
/// whitespace/brackets has no HELM form.
fn cap_token(side: &str, value: &str) -> Result<String, FormatError> {
    if value.is_empty()
        || value
            .chars()
            .any(|ch| ch == '[' || ch == ']' || is_ruby_space(ch))
    {
        return Err(format_error(format!(
            "HELM output cannot express terminal cap {}",
            ruby_inspect(value)
        )));
    }
    Ok(format!("[{side}={value}]"))
}
