//! XYZ coordinate files: a record is an atom-count line, a comment
//! line, and one `Element x y z` line per atom; multiple records
//! concatenate. The reader carries the atoms (with x2/y2/z2
//! coordinates, no bonds) into a formula document (a `Vec<Node>`
//! holding one `Node::Molecule`); the writer emits the model's
//! coordinates, one record per molecule.
//!
//! The comment line is not part of the semantic model: the reader
//! consumes it, and the writer emits the caller's `comment` (empty by
//! default) so canonical output is deterministic.

use crate::model::{Atom, Molecule, Node};
use crate::ParseError;

type Result<T> = std::result::Result<T, ParseError>;

/// Parses one or more XYZ records into a list of formula documents
/// (one per record; each holds a `Node::Molecule` whose atoms carry
/// x2/y2/z2 coordinates).
pub fn parse_xyz(source: &str) -> Result<Vec<Vec<Node>>> {
    crate::check_limits(source, false)?;
    let normalized = source.replace("\r\n", "\n");
    // Ruby's String#split("\n") drops trailing empty fields; mirror it
    // so `"1\n"` has no comment line rather than an empty one.
    let mut lines: Vec<&str> = normalized.split('\n').collect();
    while lines.last() == Some(&"") {
        lines.pop();
    }
    let mut records = Vec::new();
    let mut index = 0usize;
    while index < lines.len() {
        if lines[index].trim().is_empty() {
            index += 1;
            continue;
        }
        index = parse_record(&lines, index, &mut records)?;
    }
    Ok(records)
}

fn parse_record(lines: &[&str], start: usize, records: &mut Vec<Vec<Node>>) -> Result<usize> {
    let count_line = lines[start].trim();
    if count_line.is_empty() || !count_line.chars().all(|ch| ch.is_ascii_digit()) {
        return Err(ParseError {
            message: format!(
                "XYZ line {}: atom count must be an integer, got {:?}",
                start + 1,
                lines[start]
            ),
        });
    }
    let count: usize = count_line.parse().map_err(|_| ParseError {
        message: format!(
            "XYZ line {}: atom count must be an integer, got {:?}",
            start + 1,
            lines[start]
        ),
    })?;
    if lines.get(start + 1).is_none() {
        return Err(ParseError {
            message: format!(
                "XYZ record at line {} is missing its comment line",
                start + 1
            ),
        });
    }
    let mut atoms = Vec::with_capacity(count);
    for offset in 0..count {
        let Some(line) = lines.get(start + 2 + offset) else {
            return Err(ParseError {
                message: format!(
                    "XYZ record at line {}: expected {count} atom lines",
                    start + 1
                ),
            });
        };
        atoms.push(parse_atom(line, start + 3 + offset)?);
    }
    records.push(vec![Node::Molecule(Molecule {
        nodes: atoms.into_iter().map(Node::Atom).collect(),
        ..Molecule::default()
    })]);
    Ok(start + 2 + count)
}

fn parse_atom(line: &str, line_number: usize) -> Result<Atom> {
    let parts: Vec<&str> = line.split_whitespace().collect();
    if parts.len() < 4 {
        return Err(ParseError {
            message: format!("XYZ line {line_number}: expected 'Element x y z', got {line:?}"),
        });
    }
    let element = parts[0];
    if !valid_element_symbol(element) {
        return Err(ParseError {
            message: format!("XYZ line {line_number}: invalid element symbol {element:?}"),
        });
    }
    let x = coordinate(parts[1], line_number)?;
    let y = coordinate(parts[2], line_number)?;
    let z = coordinate(parts[3], line_number)?;
    Ok(Atom {
        element: element.to_string(),
        x2: Some(x),
        y2: Some(y),
        z2: Some(z),
        ..Atom::default()
    })
}

fn valid_element_symbol(symbol: &str) -> bool {
    let mut chars = symbol.chars();
    match (chars.next(), chars.next(), chars.next()) {
        (Some(first), None, None) => first.is_ascii_uppercase(),
        (Some(first), Some(second), None) => {
            first.is_ascii_uppercase() && second.is_ascii_lowercase()
        }
        _ => false,
    }
}

fn coordinate(token: &str, line_number: usize) -> Result<f64> {
    token.parse::<f64>().map_err(|_| ParseError {
        message: format!("XYZ line {line_number}: {token:?} is not a number"),
    })
}

/// Emits XYZ records for a list of formula documents, each holding
/// one `Node::Molecule`. Atoms without coordinates write the origin;
/// each coordinate is written with six decimals. The comment line is
/// blank unless `comment` is given.
pub fn write_xyz(records: &[Vec<Node>], comment: Option<&str>) -> Result<String> {
    if records.is_empty() {
        return Err(ParseError {
            message: "XYZ needs at least one structure".into(),
        });
    }
    let comment = comment.unwrap_or_default();
    let mut out = String::new();
    for record in records {
        out.push_str(&write_xyz_document(record, Some(comment))?);
    }
    Ok(out)
}

/// Emits one XYZ record for a single molecule.
pub fn write_xyz_molecule(molecule: &Molecule, comment: Option<&str>) -> Result<String> {
    let mut atoms = Vec::new();
    collect_atoms(&molecule.nodes, &mut atoms);
    write_record(atoms, comment.unwrap_or_default())
}

/// Emits one XYZ record for a formula document (a `Vec<Node>` holding
/// one `Node::Molecule`).
pub fn write_xyz_document(nodes: &[Node], comment: Option<&str>) -> Result<String> {
    let molecule = match nodes {
        [Node::Molecule(molecule)] => molecule,
        _ => {
            return Err(ParseError {
                message: "XYZ record must be a single molecule".into(),
            })
        }
    };
    let mut atoms = Vec::new();
    collect_atoms(&molecule.nodes, &mut atoms);
    write_record(atoms, comment.unwrap_or_default())
}

fn collect_atoms(nodes: &[Node], out: &mut Vec<Atom>) {
    for node in nodes {
        match node {
            Node::Atom(atom) => out.push(atom.clone()),
            Node::Group(group) => collect_atoms(&group.nodes, out),
            Node::Molecule(molecule) => collect_atoms(&molecule.nodes, out),
            _ => {}
        }
    }
}

fn write_record(atoms: Vec<Atom>, comment: &str) -> Result<String> {
    if atoms.is_empty() {
        return Err(ParseError {
            message: "XYZ record has no atoms".into(),
        });
    }
    let mut lines = vec![atoms.len().to_string(), comment.to_string()];
    for atom in &atoms {
        lines.push(format!(
            "{} {:.6} {:.6} {:.6}",
            atom.element,
            coord(atom.x2),
            coord(atom.y2),
            coord(atom.z2)
        ));
    }
    Ok(format!("{}\n", lines.join("\n")))
}

fn coord(value: Option<f64>) -> f64 {
    match value {
        Some(number) if number != 0.0 => number,
        _ => 0.0,
    }
}
