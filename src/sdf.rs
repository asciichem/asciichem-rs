//! Multi-record SDF (Structure-Data File): `$$$$`-delimited V2000
//! molfile records (ASCII-Chem #348). Each record parses through the
//! molfile reader into its own formula document (a `Vec<Node>` holding
//! one `Node::Molecule`); the writer appends each record's V2000
//! molblock and the `$$$$` delimiter.

use crate::model::{Molecule, Node};
use crate::ParseError;

/// The SDF record delimiter line.
pub const DELIMITER: &str = "$$$$";

type Result<T> = std::result::Result<T, ParseError>;

/// Parses an SDF source into one formula document per
/// `$$$$`-delimited record, each holding the record's `Node::Molecule`.
/// Blank records are skipped; a final record without a trailing
/// delimiter is still parsed.
pub fn parse_sdf(source: &str) -> Result<Vec<Vec<Node>>> {
    crate::check_limits(source, false)?;
    let normalized = source.replace("\r\n", "\n");
    let mut records: Vec<Vec<Node>> = Vec::new();
    let mut current: Vec<&str> = Vec::new();
    for line in normalized.split('\n') {
        if line.trim() == DELIMITER {
            flush(&current, &mut records)?;
            current.clear();
        } else {
            current.push(line);
        }
    }
    flush(&current, &mut records)?;
    Ok(records)
}

fn flush(lines: &[&str], out: &mut Vec<Vec<Node>>) -> Result<()> {
    if lines.iter().all(|line| line.trim().is_empty()) {
        return Ok(());
    }
    let record = format!("{}\n", lines.join("\n"));
    let molecule = crate::molfile::parse_molfile(&record)?;
    out.push(vec![Node::Molecule(molecule)]);
    Ok(())
}

/// Emits SDF records for a list of formula documents, each holding one
/// `Node::Molecule`. Each record is the molblock followed by the `$$$$`
/// delimiter line.
pub fn write_sdf(records: &[Vec<Node>]) -> Result<String> {
    if records.is_empty() {
        return Err(ParseError {
            message: "SDF needs at least one structure".into(),
        });
    }
    let mut out = String::new();
    for record in records {
        out.push_str(&write_sdf_document(record)?);
    }
    Ok(out)
}

/// Emits one SDF record for a single molecule.
pub fn write_sdf_molecule(molecule: &Molecule) -> Result<String> {
    record_molecule(molecule)
}

/// Emits one SDF record for a formula document (a molecule-only
/// `Vec<Node>` holding one `Node::Molecule`).
pub fn write_sdf_document(nodes: &[Node]) -> Result<String> {
    if !nodes.iter().all(|node| matches!(node, Node::Molecule(_))) {
        return Err(ParseError {
            message: "SDF record must contain molecules only".into(),
        });
    }
    match nodes {
        [Node::Molecule(molecule)] => record_molecule(molecule),
        _ => Err(ParseError {
            message: "SDF record must contain one molecule".into(),
        }),
    }
}

fn record_molecule(molecule: &Molecule) -> Result<String> {
    let block = crate::molfile::write_molfile(molecule, "")?;
    if block.ends_with('\n') {
        Ok(format!("{block}{DELIMITER}\n"))
    } else {
        Ok(format!("{block}\n{DELIMITER}\n"))
    }
}
