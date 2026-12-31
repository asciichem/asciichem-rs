//! CIF (IUCr Crystallographic Information File) ingestion and emission
//! for the crystal model (asciichem-ruby#346): the Rust mirror of
//! `AsciiChem::Cif`.
//!
//! ```ignore
//! let nodes = asciichem::cif::parse_cif(source)?;   // one Node::Crystal per data_ block
//! let text = asciichem::cif::write_cif(&nodes)?;    // minimal deterministic CIF
//! ```
use std::collections::BTreeMap;

use crate::model::{Atom, Crystal, Node};
use crate::ParseError;

const CELL_TAGS: [(&str, &str); 6] = [
    ("a", "_cell_length_a"),
    ("b", "_cell_length_b"),
    ("c", "_cell_length_c"),
    ("alpha", "_cell_angle_alpha"),
    ("beta", "_cell_angle_beta"),
    ("gamma", "_cell_angle_gamma"),
];

const SPACE_GROUP_TAGS: [&str; 4] = [
    "_symmetry_space_group_name_h-m",
    "_space_group_name_h-m_alt",
    "_space_group_it_number",
    "_symmetry_int_tables_number",
];

const REQUIRED_FRACT: [&str; 3] = [
    "_atom_site_fract_x",
    "_atom_site_fract_y",
    "_atom_site_fract_z",
];

const CARTESIAN_TAGS: [&str; 3] = [
    "_atom_site_cartn_x",
    "_atom_site_cartn_y",
    "_atom_site_cartn_z",
];

#[derive(Debug, Clone)]
struct Token {
    value: String,
    line: usize,
}

#[derive(Debug, Clone)]
struct LoopInfo {
    tags: Vec<String>,
    rows: Vec<BTreeMap<String, Token>>,
    line: usize,
}

#[derive(Debug, Clone)]
struct Block {
    name: String,
    line: usize,
    tags: BTreeMap<String, Token>,
    loops: Vec<LoopInfo>,
}

fn error(message: impl Into<String>) -> ParseError {
    ParseError {
        message: message.into(),
    }
}

fn format_number(value: f64) -> String {
    if value == value.trunc() {
        format!("{}", value as i64)
    } else {
        format!("{value}")
    }
}

fn strip_uncertainty(raw: &str) -> String {
    let trimmed = raw.trim();
    if let Some(open) = trimmed.rfind('(') {
        if trimmed.ends_with(')')
            && open + 1 < trimmed.len() - 1
            && trimmed[open + 1..trimmed.len() - 1]
                .bytes()
                .all(|byte| byte.is_ascii_digit())
        {
            return trimmed[..open].to_string();
        }
    }
    trimmed.to_string()
}

fn valid_number(text: &str) -> bool {
    let bytes = text.as_bytes();
    let mut position = 0;
    if position < bytes.len() && (bytes[position] == b'+' || bytes[position] == b'-') {
        position += 1;
    }
    let mut before = 0;
    while position < bytes.len() && bytes[position].is_ascii_digit() {
        position += 1;
        before += 1;
    }
    let mut after = 0;
    if position < bytes.len() && bytes[position] == b'.' {
        position += 1;
        while position < bytes.len() && bytes[position].is_ascii_digit() {
            position += 1;
            after += 1;
        }
    }
    if before == 0 && after == 0 {
        return false;
    }
    if position < bytes.len() && (bytes[position] == b'e' || bytes[position] == b'E') {
        position += 1;
        if position < bytes.len() && (bytes[position] == b'+' || bytes[position] == b'-') {
            position += 1;
        }
        let mut exponent_digits = 0;
        while position < bytes.len() && bytes[position].is_ascii_digit() {
            position += 1;
            exponent_digits += 1;
        }
        if exponent_digits == 0 {
            return false;
        }
    }
    position == bytes.len()
}

fn is_whitespace(byte: u8) -> bool {
    matches!(byte, b' ' | b'\t' | b'\r' | b'\n')
}

fn tokenize(source: &str) -> Result<Vec<Token>, ParseError> {
    let lines: Vec<&str> = source.split('\n').collect();
    let mut tokens: Vec<Token> = Vec::new();
    let mut index = 0;
    while index < lines.len() {
        let line = lines[index];
        let line_number = index + 1;
        if line.starts_with(';') {
            let (text, next) = read_text_field(&lines, index)?;
            tokens.push(Token {
                value: text,
                line: line_number,
            });
            index = next;
            continue;
        }
        scan_line(line, line_number, &mut tokens)?;
        index += 1;
    }
    Ok(tokens)
}

fn read_text_field(lines: &[&str], start: usize) -> Result<(String, usize), ParseError> {
    let start_line = start + 1;
    let mut index = start + 1;
    let mut body: Vec<String> = Vec::new();
    while index < lines.len() && !lines[index].starts_with(';') {
        let text = lines[index];
        body.push(text.strip_suffix('\r').unwrap_or(text).to_string());
        index += 1;
    }
    if index >= lines.len() {
        return Err(error(format!(
            "CIF unterminated text field starting at line {start_line}"
        )));
    }
    Ok((body.join("\n"), index + 1))
}

fn scan_line(line: &str, line_number: usize, tokens: &mut Vec<Token>) -> Result<(), ParseError> {
    let bytes = line.as_bytes();
    let mut position = 0;
    while position < bytes.len() {
        let byte = bytes[position];
        if is_whitespace(byte) {
            position += 1;
        } else if byte == b'#' {
            break;
        } else if byte == b'\'' || byte == b'"' {
            let (value, next) = read_quoted(line, bytes, position, line_number)?;
            tokens.push(Token {
                value,
                line: line_number,
            });
            position = next;
        } else {
            let start = position;
            position += 1;
            while position < bytes.len() && !is_whitespace(bytes[position]) {
                position += 1;
            }
            tokens.push(Token {
                value: line[start..position].to_string(),
                line: line_number,
            });
        }
    }
    Ok(())
}

fn read_quoted(
    line: &str,
    bytes: &[u8],
    start: usize,
    line_number: usize,
) -> Result<(String, usize), ParseError> {
    let quote = bytes[start];
    let mut position = start + 1;
    while position < bytes.len() {
        if bytes[position] == quote
            && (position + 1 >= bytes.len() || is_whitespace(bytes[position + 1]))
        {
            return Ok((line[start + 1..position].to_string(), position + 1));
        }
        position += 1;
    }
    Err(error(format!(
        "CIF unterminated quoted value at line {line_number}"
    )))
}

fn data_block(value: &str) -> bool {
    value.starts_with("data_")
}

fn reserved(value: &str) -> bool {
    value.starts_with('_')
        || value.starts_with("data_")
        || value.starts_with("save_")
        || value == "loop_"
        || value == "stop_"
        || value == "global_"
}

struct Parser {
    tokens: Vec<Token>,
    index: usize,
}

impl Parser {
    fn take(&mut self) -> Option<Token> {
        let token = self.tokens.get(self.index).cloned();
        if token.is_some() {
            self.index += 1;
        }
        token
    }

    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.index)
    }

    fn parse(&mut self) -> Result<Vec<Node>, ParseError> {
        let mut blocks: Vec<Block> = Vec::new();
        let mut current: Option<Block> = None;
        while let Some(token) = self.take() {
            let value = token.value.clone();
            if data_block(&value) {
                if let Some(block) = current.take() {
                    blocks.push(block);
                }
                current = Some(Block {
                    name: value[5..].to_string(),
                    line: token.line,
                    tags: BTreeMap::new(),
                    loops: Vec::new(),
                });
            } else if value == "loop_" {
                let Some(block) = current.as_mut() else {
                    return Err(error(format!(
                        "CIF loop_ outside a data_ block (line {})",
                        token.line
                    )));
                };
                self.parse_loop(block, token.line)?;
            } else if value.starts_with('_') {
                let Some(block) = current.as_mut() else {
                    return Err(error(format!(
                        "CIF tag {} outside a data_ block (line {})",
                        token.value, token.line
                    )));
                };
                self.store_tag(block, &token)?;
            } else if value == "stop_" {
                continue;
            } else if value.starts_with("save_") || value == "global_" {
                return Err(error(format!(
                    "unsupported CIF construct {value:?} (line {})",
                    token.line
                )));
            } else {
                return Err(error(format!(
                    "unexpected CIF token {value:?} (line {})",
                    token.line
                )));
            }
        }
        if let Some(block) = current {
            blocks.push(block);
        }
        if blocks.is_empty() {
            return Err(error("CIF has no data_ block"));
        }
        let mut nodes = Vec::with_capacity(blocks.len());
        for block in &blocks {
            nodes.push(Node::Crystal(self.build_crystal(block)?));
        }
        Ok(nodes)
    }

    fn store_tag(&mut self, block: &mut Block, token: &Token) -> Result<(), ParseError> {
        let value_token = self.take();
        match value_token {
            Some(value_token) if !reserved(&value_token.value) => {
                block.tags.insert(token.value.to_lowercase(), value_token);
                Ok(())
            }
            _ => Err(error(format!(
                "CIF tag {} has no value (line {})",
                token.value, token.line
            ))),
        }
    }

    fn parse_loop(&mut self, block: &mut Block, line: usize) -> Result<(), ParseError> {
        let mut columns: Vec<Token> = Vec::new();
        while self
            .peek()
            .map(|token| token.value.starts_with('_'))
            .unwrap_or(false)
        {
            columns.push(self.take().unwrap());
        }
        if columns.is_empty() {
            return Err(error(format!("CIF loop_ has no columns (line {line})")));
        }
        let mut values: Vec<Token> = Vec::new();
        while self
            .peek()
            .map(|token| !reserved(&token.value))
            .unwrap_or(false)
        {
            values.push(self.take().unwrap());
        }
        if !values.len().is_multiple_of(columns.len()) {
            return Err(error(format!(
                "CIF loop columns ({}) do not divide {} values (line {line})",
                columns.len(),
                values.len()
            )));
        }
        let tag_names: Vec<String> = columns
            .iter()
            .map(|column| column.value.to_lowercase())
            .collect();
        let mut rows: Vec<BTreeMap<String, Token>> = Vec::new();
        for chunk in values.chunks(columns.len()) {
            let mut row: BTreeMap<String, Token> = BTreeMap::new();
            for (column_index, name) in tag_names.iter().enumerate() {
                row.insert(name.clone(), chunk[column_index].clone());
            }
            rows.push(row);
        }
        block.loops.push(LoopInfo {
            tags: tag_names,
            rows,
            line,
        });
        Ok(())
    }

    fn build_crystal(&self, block: &Block) -> Result<Crystal, ParseError> {
        let mut cell: BTreeMap<String, String> = BTreeMap::new();
        for (attribute, tag) in CELL_TAGS {
            if let Some(token) = block.tags.get(tag) {
                cell.insert(
                    attribute.to_string(),
                    format_number(self.numeric(token, attribute)?),
                );
            }
        }
        let spacegroup = self.spacegroup_value(&block.tags);
        let mut atoms: Vec<Atom> = Vec::new();
        for information in &block.loops {
            if !information
                .tags
                .iter()
                .any(|tag| tag.starts_with("_atom_site_"))
            {
                continue;
            }
            atoms.extend(self.parse_atom_loop(information)?);
        }
        if cell.is_empty() && spacegroup.is_none() && atoms.is_empty() {
            return Err(error(format!(
                "CIF data block {:?} has no cell parameters or atom sites (line {})",
                block.name, block.line
            )));
        }
        Ok(Crystal {
            name: if block.name.is_empty() {
                None
            } else {
                Some(block.name.clone())
            },
            a: cell.get("a").cloned(),
            b: cell.get("b").cloned(),
            c: cell.get("c").cloned(),
            alpha: cell.get("alpha").cloned(),
            beta: cell.get("beta").cloned(),
            gamma: cell.get("gamma").cloned(),
            spacegroup,
            atoms,
        })
    }

    fn spacegroup_value(&self, tags: &BTreeMap<String, Token>) -> Option<String> {
        for tag in SPACE_GROUP_TAGS {
            if let Some(token) = tags.get(tag) {
                let text = token.value.trim();
                return if text.is_empty() {
                    None
                } else {
                    Some(text.to_string())
                };
            }
        }
        None
    }

    fn parse_atom_loop(&self, information: &LoopInfo) -> Result<Vec<Atom>, ParseError> {
        let missing: Vec<&str> = REQUIRED_FRACT
            .iter()
            .copied()
            .filter(|tag| !information.tags.iter().any(|present| present == tag))
            .collect();
        if !missing.is_empty() {
            return Err(error(format!(
                "CIF atom_site loop needs {} (line {})",
                missing.join(", "),
                information.line
            )));
        }
        if CARTESIAN_TAGS
            .iter()
            .any(|tag| information.tags.iter().any(|present| present == tag))
        {
            return Err(error(
                "CIF atom_site loop: Cartesian coordinates are unsupported; provide _atom_site_fract_x/_y/_z",
            ));
        }
        let mut atoms = Vec::with_capacity(information.rows.len());
        for row in &information.rows {
            let element = self.atom_element(row)?;
            if let Some(occupancy) = row.get("_atom_site_occupancy") {
                self.numeric(occupancy, "_atom_site_occupancy")?;
            }
            let label = row.get("_atom_site_label").map(|token| token.value.clone());
            let x = self.numeric(&row["_atom_site_fract_x"], "_atom_site_fract_x")?;
            let y = self.numeric(&row["_atom_site_fract_y"], "_atom_site_fract_y")?;
            let z = self.numeric(&row["_atom_site_fract_z"], "_atom_site_fract_z")?;
            atoms.push(Atom {
                element,
                atom_title: label,
                x_fract: Some(x),
                y_fract: Some(y),
                z_fract: Some(z),
                ..Atom::default()
            });
        }
        Ok(atoms)
    }

    fn atom_element(&self, row: &BTreeMap<String, Token>) -> Result<String, ParseError> {
        let symbol = row.get("_atom_site_type_symbol");
        let label = row.get("_atom_site_label");
        let Some(source) = symbol.or(label) else {
            return Err(error(
                "CIF atom_site loop has neither _atom_site_type_symbol nor _atom_site_label",
            ));
        };
        let raw = source.value.trim();
        let element: Option<String> = if symbol.is_some() {
            let letters: String = raw
                .chars()
                .take_while(|character| character.is_ascii_alphabetic())
                .collect();
            if (1..=2).contains(&letters.len()) {
                let mut chars = letters.chars();
                let first = chars.next().unwrap().to_ascii_uppercase();
                let rest = chars.as_str().to_ascii_lowercase();
                Some(format!("{first}{rest}"))
            } else {
                None
            }
        } else {
            let mut chars = raw.chars();
            match chars.next() {
                Some(first) if first.is_ascii_uppercase() => {
                    let mut candidate = first.to_string();
                    if let Some(second) = chars.next() {
                        if second.is_ascii_lowercase() {
                            candidate.push(second);
                        }
                    }
                    Some(candidate)
                }
                _ => None,
            }
        };
        match element {
            Some(element) if valid_element_symbol(&element) => Ok(element),
            _ => Err(error(format!(
                "CIF cannot derive an element symbol from {raw:?} (line {})",
                source.line
            ))),
        }
    }

    fn numeric(&self, token: &Token, what: &str) -> Result<f64, ParseError> {
        let raw = token.value.trim();
        let cleaned = strip_uncertainty(raw);
        if !valid_number(&cleaned) {
            return Err(error(format!(
                "CIF {what}: invalid number {raw:?} (line {})",
                token.line
            )));
        }
        cleaned.parse::<f64>().map_err(|_| {
            error(format!(
                "CIF {what}: invalid number {raw:?} (line {})",
                token.line
            ))
        })
    }
}

fn valid_element_symbol(symbol: &str) -> bool {
    let mut chars = symbol.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    if !first.is_ascii_uppercase() {
        return false;
    }
    let rest: Vec<char> = chars.collect();
    rest.len() <= 1 && rest.iter().all(|character| character.is_ascii_lowercase())
}

fn is_simple_value(text: &str) -> bool {
    let mut chars = text.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    if !first.is_ascii_alphanumeric() {
        return false;
    }
    chars.all(|character| {
        character.is_ascii_alphanumeric()
            || matches!(character, '_' | '.' | '+' | '(' | ')' | '/' | '-')
    })
}

fn quote(value: &str) -> Result<String, ParseError> {
    if !value.starts_with('_') && is_simple_value(value) {
        return Ok(value.to_string());
    }
    if !value.contains('\'') {
        return Ok(format!("'{value}'"));
    }
    if !value.contains('"') {
        return Ok(format!("\"{value}\""));
    }
    Err(error(format!("CIF cannot quote value {value:?}")))
}

fn format_fraction(value: Option<f64>, atom: &Atom) -> Result<String, ParseError> {
    match value {
        Some(value) => Ok(format_number(value)),
        None => Err(error(format!(
            "CIF output needs fractional coordinates on atom {}",
            atom.element
        ))),
    }
}

fn block_name(crystal: &Crystal) -> String {
    let name = crystal.name.as_deref().unwrap_or("").trim();
    if name.is_empty() {
        "crystal".to_string()
    } else {
        name.split_whitespace().collect::<Vec<_>>().join("_")
    }
}

/// Minimal deterministic CIF for one crystal.
pub fn write_crystal(crystal: &Crystal) -> Result<String, ParseError> {
    let mut lines: Vec<String> = vec![format!("data_{}", block_name(crystal))];
    let cell: [(Option<&str>, &str); 6] = [
        (crystal.a.as_deref(), "_cell_length_a"),
        (crystal.b.as_deref(), "_cell_length_b"),
        (crystal.c.as_deref(), "_cell_length_c"),
        (crystal.alpha.as_deref(), "_cell_angle_alpha"),
        (crystal.beta.as_deref(), "_cell_angle_beta"),
        (crystal.gamma.as_deref(), "_cell_angle_gamma"),
    ];
    for (value, tag) in cell {
        if let Some(value) = value {
            let number = match value.parse::<f64>() {
                Ok(number) => format_number(number),
                Err(_) => value.to_string(),
            };
            lines.push(format!("{tag} {number}"));
        }
    }
    if let Some(spacegroup) = crystal.spacegroup.as_deref() {
        lines.push(format!(
            "_symmetry_space_group_name_H-M {}",
            quote(spacegroup)?
        ));
    }
    if !crystal.atoms.is_empty() {
        lines.push("loop_".to_string());
        for tag in [
            "_atom_site_label",
            "_atom_site_type_symbol",
            "_atom_site_fract_x",
            "_atom_site_fract_y",
            "_atom_site_fract_z",
        ] {
            lines.push(tag.to_string());
        }
        for (index, atom) in crystal.atoms.iter().enumerate() {
            let label = match atom.atom_title.as_deref() {
                Some(title) if !title.is_empty() => title.to_string(),
                _ => format!("{}{}", atom.element, index + 1),
            };
            lines.push(format!(
                "{} {} {} {} {}",
                quote(&label)?,
                quote(&atom.element)?,
                format_fraction(atom.x_fract, atom)?,
                format_fraction(atom.y_fract, atom)?,
                format_fraction(atom.z_fract, atom)?,
            ));
        }
    }
    Ok(format!("{}\n", lines.join("\n")))
}

/// Minimal deterministic CIF for the crystals in a document (one data
/// block per crystal, joined by a newline).
pub fn write_cif(nodes: &[Node]) -> Result<String, ParseError> {
    let crystals: Vec<&Crystal> = nodes
        .iter()
        .filter_map(|node| match node {
            Node::Crystal(crystal) => Some(crystal),
            _ => None,
        })
        .collect();
    if crystals.is_empty() {
        return Err(error("CIF output needs a crystal"));
    }
    let blocks: Vec<String> = crystals
        .iter()
        .map(|crystal| write_crystal(crystal))
        .collect::<Result<_, _>>()?;
    Ok(blocks.join("\n"))
}

/// Parses CIF text into the crystal nodes of the document (one
/// `Node::Crystal` per `data_` block).
pub fn parse_cif(source: &str) -> Result<Vec<Node>, ParseError> {
    let mut parser = Parser {
        tokens: tokenize(source)?,
        index: 0,
    };
    parser.parse()
}
