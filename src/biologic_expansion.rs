//! Opt-in structure expansion for biologic nodes (asciichem-ruby#373):
//! the Rust mirror of `AsciiChem::BiologicExpansion`. Turns a
//! fixed-size polymer, peptide, or nucleic-acid node into a discrete
//! `Molecule` for InChI derivation. The canonical model is never
//! changed; expansion is only a derivation step bounded by a documented
//! atom cap.
//!
//! - Polymer: a single plain repeat-unit block with a finite positive
//!   integer `n` is expanded by repeating the authored repeat unit `n`
//!   times between the head and tail fragments (default H).
//! - Peptide: residues are expanded to a stereochemical SMILES chain
//!   (L configuration by default; D flips the alpha centre); prefix
//!   modifiers become N-acyl or stereo groups; N/C caps and terminal
//!   OH/NH2 suffix modifiers are supported.
//! - Nucleic acid: unmodified DNA/RNA bases are expanded to a
//!   stereochemical phosphodiester SMILES chain in 5'->3' order with
//!   free terminal OH groups.

use std::fmt;

use crate::model::{
    ruby_class_name, ruby_inspect, ruby_strip, Atom, Molecule, Node, NucleicAcid, Peptide,
    PeptideResidue, Polymer, NUCLEIC_KINDS,
};

/// Documented cap on the number of atoms in an expanded structure.
pub const MAX_ATOMS: usize = 256;

/// Side-chain SMILES attached at the alpha carbon, in the
/// `N[C@@H](R)C(=O)` backbone order. L configuration (Ile/Thr carry
/// their side-chain stereocentre).
pub const PEPTIDE_SIDE_CHAINS: [(&str, &str); 20] = [
    ("Ala", "C"),
    ("Arg", "CCCNC(=N)N"),
    ("Asn", "CC(N)=O"),
    ("Asp", "CC(=O)O"),
    ("Cys", "CS"),
    ("Gln", "CCC(N)=O"),
    ("Glu", "CCC(=O)O"),
    ("His", "Cc1c[nH]cn1"),
    ("Ile", "[C@@H](C)CC"),
    ("Leu", "CC(C)C"),
    ("Lys", "CCCCN"),
    ("Met", "CCSC"),
    ("Phe", "Cc1ccccc1"),
    ("Ser", "CO"),
    ("Sec", "C[SeH]"),
    ("Thr", "[C@H](O)C"),
    ("Trp", "Cc1c[nH]c2ccccc12"),
    ("Tyr", "Cc1ccc(O)cc1"),
    ("Val", "C(C)C"),
    ("Pyl", "CCCCNC(=O)[C@@H]1N=CC[C@H]1C"),
];

/// N-acyl protecting groups, written as a branch starting at the
/// carbonyl carbon bonded to the residue nitrogen.
pub const PEPTIDE_ACYL: [(&str, &str); 3] = [
    ("Ac", "C(=O)C"),
    ("Boc", "C(=O)OC(C)(C)C"),
    ("Fmoc", "C(=O)OCC1c2ccccc2-c2ccccc21"),
];

/// DNA nucleoside SMILES ordered from the 5'-O (leading atom) through
/// C5' and the sugar ring to the 3'-O (trailing atom).
const DNA_UNITS: [(&str, &str); 4] = [
    ("A", "OC[C@H]1O[C@@H](n2c3c(c(N)ncn3)nc2)C[C@@H]1O"),
    ("C", "OC[C@H]1O[C@@H](n2c(=O)nc(N)cc2)C[C@@H]1O"),
    ("G", "OC[C@H]1O[C@@H](n2c3nc(N)[nH]c(=O)c3nc2)C[C@@H]1O"),
    ("T", "OC[C@H]1O[C@@H](n2c(=O)[nH]c(=O)c(C)c2)C[C@@H]1O"),
];

/// RNA nucleoside SMILES, same ordering convention.
const RNA_UNITS: [(&str, &str); 4] = [
    ("A", "OC[C@H]1O[C@@H](n2cnc3c2ncnc3N)[C@H](O)[C@@H]1O"),
    ("C", "OC[C@H]1O[C@@H](n2c(=O)nc(N)cc2)[C@H](O)[C@@H]1O"),
    (
        "G",
        "OC[C@H]1O[C@@H](n2cnc3c(=O)[nH]c(N)nc23)[C@H](O)[C@@H]1O",
    ),
    ("U", "OC[C@H]1O[C@@H](n2c(=O)[nH]c(=O)cc2)[C@H](O)[C@@H]1O"),
];

/// Expansion failure — the reference's `AsciiChem::Error` from
/// `BiologicExpansion.expand` naming why the node cannot be expanded.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExpandError {
    pub message: String,
}

impl fmt::Display for ExpandError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for ExpandError {}

fn expand_error(message: impl Into<String>) -> ExpandError {
    ExpandError {
        message: message.into(),
    }
}

fn peptide_side_chain(code: &str) -> Option<&'static str> {
    PEPTIDE_SIDE_CHAINS
        .iter()
        .find(|(name, _)| *name == code)
        .map(|(_, side)| *side)
}

fn peptide_acyl(modification: &str) -> Option<&'static str> {
    PEPTIDE_ACYL
        .iter()
        .find(|(name, _)| *name == modification)
        .map(|(_, acyl)| *acyl)
}

fn nucleic_unit(kind: &str, base: &str) -> Option<&'static str> {
    let table: &[(&str, &str)] = match kind {
        "DNA" => &DNA_UNITS,
        "RNA" => &RNA_UNITS,
        _ => return None,
    };
    table
        .iter()
        .find(|(code, _)| *code == base)
        .map(|(_, unit)| *unit)
}

/// Expands a Polymer, Peptide, or NucleicAcid node into one discrete
/// Molecule, or raises an [`ExpandError`] naming why the node cannot
/// be expanded.
pub fn expand(node: &Node) -> Result<Molecule, ExpandError> {
    match node {
        Node::Peptide(peptide) => expand_peptide(peptide),
        Node::NucleicAcid(node) => expand_nucleic(node),
        Node::Polymer(node) => expand_polymer(node),
        other => Err(expand_error(format!(
            "cannot expand {}",
            ruby_class_name(other)
        ))),
    }
}

/// The number of atoms a node expands to: an atom counts 1, a
/// molecule or group sums its children, anything else counts 0.
pub fn atom_count(node: &Node) -> usize {
    match node {
        Node::Atom(_) => 1,
        Node::Molecule(molecule) => atom_count_nodes(&molecule.nodes),
        Node::Group(group) => atom_count_nodes(&group.nodes),
        _ => 0,
    }
}

fn atom_count_nodes(nodes: &[Node]) -> usize {
    nodes.iter().map(atom_count).sum()
}

// -- peptide -------------------------------------------------------------

fn expand_peptide(peptide: &Peptide) -> Result<Molecule, ExpandError> {
    let residues = peptide.n_to_c_residues();
    if residues.is_empty() {
        return Err(expand_error("cannot expand peptide: sequence is empty"));
    }
    validate_peptide_caps(peptide)?;
    if residues.len() > MAX_ATOMS {
        return Err(expand_error(format!(
            "cannot expand peptide: {} residues exceed the atom cap ({MAX_ATOMS})",
            residues.len()
        )));
    }
    let smiles = peptide_smiles(
        &residues,
        peptide.n_cap.as_deref(),
        peptide.c_cap.as_deref(),
    )?;
    molecule_from_smiles(&smiles, "peptide")
}

fn validate_peptide_caps(peptide: &Peptide) -> Result<(), ExpandError> {
    if let Some(n_cap) = peptide.n_cap.as_deref() {
        if !(n_cap == "H" || peptide_acyl(n_cap).is_some()) {
            return Err(expand_error(format!(
                "cannot expand peptide: unsupported N-terminal cap {}",
                ruby_inspect(n_cap)
            )));
        }
    }
    if let Some(c_cap) = peptide.c_cap.as_deref() {
        if !(c_cap == "OH" || c_cap == "NH2") {
            return Err(expand_error(format!(
                "cannot expand peptide: unsupported C-terminal cap {}",
                ruby_inspect(c_cap)
            )));
        }
    }
    Ok(())
}

fn peptide_smiles(
    residues: &[&PeptideResidue],
    n_cap: Option<&str>,
    c_cap: Option<&str>,
) -> Result<String, ExpandError> {
    let mut out = String::new();
    let last_index = residues.len() - 1;
    for (index, residue) in residues.iter().enumerate() {
        let first = index == 0;
        let last = index == last_index;
        out.push_str(&peptide_residue_smiles(residue, first, last, n_cap, c_cap)?);
    }
    Ok(out)
}

fn peptide_residue_smiles(
    residue: &PeptideResidue,
    first: bool,
    last: bool,
    n_cap: Option<&str>,
    c_cap: Option<&str>,
) -> Result<String, ExpandError> {
    let code = residue.code.as_str();
    let modification = residue.modification.as_deref();
    if !(code == "Gly" || code == "Pro" || peptide_side_chain(code).is_some()) {
        return Err(expand_error(format!(
            "cannot expand peptide: unknown residue {}",
            ruby_inspect(code)
        )));
    }
    let mut prefix_acyl = peptide_prefix_acyl(modification)?;
    if first {
        if let Some(n_cap) = n_cap {
            if let Some(acyl) = peptide_acyl(n_cap) {
                if prefix_acyl.is_some() {
                    return Err(expand_error(format!(
                        "cannot expand peptide: two N-terminal acyl groups ({n_cap} and {})",
                        modification.unwrap_or_default()
                    )));
                }
                prefix_acyl = Some(acyl);
            }
        }
    }
    let terminal = peptide_terminal_atom(modification, last, c_cap)?;
    if code == "Pro" && prefix_acyl.is_some() && !first {
        return Err(expand_error(
            "cannot expand peptide: N-acylation of internal proline is not supported",
        ));
    }
    let body = peptide_backbone_smiles(code, modification, prefix_acyl);
    Ok(if last {
        format!("{body}{}", terminal.unwrap_or_default())
    } else {
        body
    })
}

fn peptide_prefix_acyl(modification: Option<&str>) -> Result<Option<&'static str>, ExpandError> {
    let Some(modification) = modification else {
        return Ok(None);
    };
    if modification == "D" || modification == "L" {
        return Ok(None);
    }
    if let Some(acyl) = peptide_acyl(modification) {
        return Ok(Some(acyl));
    }
    if modification == "OH" || modification == "NH2" {
        return Ok(None);
    }
    Err(expand_error(format!(
        "cannot expand peptide: unsupported modification {}",
        ruby_inspect(modification)
    )))
}

fn peptide_terminal_atom(
    modification: Option<&str>,
    last: bool,
    c_cap: Option<&str>,
) -> Result<Option<&'static str>, ExpandError> {
    if let Some(modification) = modification {
        if modification == "OH" || modification == "NH2" {
            if !last {
                return Err(expand_error(format!(
                    "cannot expand peptide: suffix modifier {} on a non-terminal residue",
                    ruby_inspect(modification)
                )));
            }
            return Ok(Some(if modification == "OH" { "O" } else { "N" }));
        }
    }
    if !last {
        return Ok(None);
    }
    let cap = c_cap.unwrap_or("OH");
    match cap {
        "OH" => Ok(Some("O")),
        "NH2" => Ok(Some("N")),
        other => Err(expand_error(format!(
            "cannot expand peptide: unsupported C-terminal cap {}",
            ruby_inspect(other)
        ))),
    }
}

fn peptide_backbone_smiles(
    code: &str,
    modification: Option<&str>,
    prefix_acyl: Option<&str>,
) -> String {
    let d_config = modification == Some("D");
    match code {
        "Gly" => match prefix_acyl {
            Some(acyl) => format!("N({acyl})CC(=O)"),
            None => "NCC(=O)".to_string(),
        },
        "Pro" => {
            let stereo = if d_config { "@@" } else { "@" };
            match prefix_acyl {
                Some(acyl) => format!("N1({acyl})CCC[C{stereo}H]1C(=O)"),
                None => format!("N1CCC[C{stereo}H]1C(=O)"),
            }
        }
        _ => {
            let stereo = if d_config { "@" } else { "@@" };
            let acyl = match prefix_acyl {
                Some(acyl) => format!("({acyl})"),
                None => String::new(),
            };
            let side = peptide_side_chain(code).unwrap_or_default();
            format!("N{acyl}[C{stereo}H]({side})C(=O)")
        }
    }
}

// -- nucleic acid --------------------------------------------------------

fn expand_nucleic(node: &NucleicAcid) -> Result<Molecule, ExpandError> {
    let bases = node.five_to_three_bases();
    if bases.is_empty() {
        return Err(expand_error(
            "cannot expand nucleic acid: sequence is empty",
        ));
    }
    validate_nucleic_caps(node)?;
    if !NUCLEIC_KINDS.contains(&node.kind.as_str()) {
        return Err(expand_error(format!(
            "cannot expand nucleic acid: unknown kind {}",
            ruby_inspect(&node.kind)
        )));
    }
    if bases.len() * 15 > MAX_ATOMS {
        return Err(expand_error(format!(
            "cannot expand nucleic acid: {} bases exceed the atom cap ({MAX_ATOMS})",
            bases.len()
        )));
    }
    let mut parts: Vec<&'static str> = Vec::with_capacity(bases.len());
    for base in &bases {
        if let Some(modification) = base.modification.as_deref() {
            if !modification.is_empty() {
                return Err(expand_error(format!(
                    "cannot expand nucleic acid: modified base {}({modification}) is not supported",
                    base.code
                )));
            }
        }
        let Some(unit) = nucleic_unit(&node.kind, &base.code) else {
            return Err(expand_error(format!(
                "cannot expand nucleic acid: base {} is not allowed in {}",
                ruby_inspect(&base.code),
                node.kind
            )));
        };
        parts.push(unit);
    }
    molecule_from_smiles(&parts.join("P(=O)(O)"), "nucleic acid")
}

fn validate_nucleic_caps(node: &NucleicAcid) -> Result<(), ExpandError> {
    if let Some(n_cap) = node.n_cap.as_deref() {
        if n_cap != "OH" {
            return Err(expand_error(format!(
                "cannot expand nucleic acid: unsupported N-terminal cap {}",
                ruby_inspect(n_cap)
            )));
        }
    }
    if let Some(c_cap) = node.c_cap.as_deref() {
        if c_cap != "OH" {
            return Err(expand_error(format!(
                "cannot expand nucleic acid: unsupported C-terminal cap {}",
                ruby_inspect(c_cap)
            )));
        }
    }
    Ok(())
}

// -- polymer -------------------------------------------------------------

/// `\A[1-9]\d*\z` -> the integer (saturated at `u128::MAX`, which is
/// far past the atom cap and only reachable for absurd digit runs).
fn positive_integer(value: &str) -> Option<u128> {
    let bytes = value.as_bytes();
    if bytes.is_empty() || !(b'1'..=b'9').contains(&bytes[0]) {
        return None;
    }
    if !bytes.iter().all(|byte| byte.is_ascii_digit()) {
        return None;
    }
    Some(value.parse::<u128>().unwrap_or(u128::MAX))
}

fn expand_polymer(node: &Polymer) -> Result<Molecule, ExpandError> {
    let n = node.param("n");
    let count = match n.and_then(positive_integer) {
        Some(count) => count,
        None => {
            let shown = match n {
                Some(value) => ruby_inspect(value),
                None => "nil".to_string(),
            };
            return Err(expand_error(format!(
                "cannot expand polymer: degree of polymerization n={shown} is not a fixed positive integer"
            )));
        }
    };
    if !(node.blocks.len() == 1 && node.blocks[0].name.is_none() && node.blocks[0].count.is_none())
    {
        return Err(expand_error(
            "cannot expand polymer: only a single plain repeat-unit block is expandable",
        ));
    }
    let block = &node.blocks[0];
    if block.nodes.is_empty() {
        return Err(expand_error("cannot expand polymer: repeat unit is empty"));
    }
    if count > MAX_ATOMS as u128 {
        return Err(expand_error(format!(
            "cannot expand polymer: n={count} exceeds the atom cap ({MAX_ATOMS})"
        )));
    }
    let count = count as usize;
    let body = smiles_for_biologic_nodes(&block.nodes)?;
    let head = cap_smiles(node.param("head").unwrap_or("H"), "head")?;
    let tail = cap_smiles(node.param("tail").unwrap_or("H"), "tail")?;
    let body_atoms = match crate::smiles::parse_smiles(&body) {
        Ok(nodes) => atom_count_nodes(&nodes),
        Err(error) => return Err(expand_error(error.message)),
    };
    if count * body_atoms > MAX_ATOMS {
        return Err(expand_error(format!(
            "cannot expand polymer: expanded structure has at least {} atoms, exceeding the atom cap ({MAX_ATOMS})",
            count * body_atoms
        )));
    }
    let smiles = format!("{head}{}{tail}", body.repeat(count));
    let molecule = molecule_from_smiles(&smiles, "polymer")?;
    if atom_count_nodes(&molecule.nodes) > MAX_ATOMS {
        return Err(expand_error(format!(
            "cannot expand polymer: expanded structure exceeds the atom cap ({MAX_ATOMS})"
        )));
    }
    Ok(molecule)
}

fn cap_smiles(text: &str, label: &str) -> Result<String, ExpandError> {
    let stripped = ruby_strip(text);
    if stripped == "H" {
        return Ok(String::new());
    }
    let nodes = match crate::parse_nodes(stripped) {
        Ok(nodes) => nodes,
        Err(error) => {
            return Err(expand_error(format!(
                "cannot expand polymer: {label} fragment {} is not supported ({})",
                ruby_inspect(text),
                error.message
            )));
        }
    };
    if nodes.len() != 1 || !matches!(nodes[0], Node::Molecule(_)) {
        return Err(expand_error(format!(
            "cannot expand polymer: {label} fragment {} is not a single fragment",
            ruby_inspect(text)
        )));
    }
    match &nodes[0] {
        Node::Molecule(molecule) => smiles_for_biologic_nodes(&molecule.nodes),
        _ => unreachable!("checked a molecule above"),
    }
}

/// Converts an AsciiChem formula-style node list (explicit bonds,
/// hydrogens as attached H markers, parenthesised branches) into a
/// SMILES fragment. Formula-compressed groups such as `C_6H_5`
/// (subscripted heavy atoms) do not define a unique structure and are
/// rejected.
fn smiles_for_biologic_nodes(nodes: &[Node]) -> Result<String, ExpandError> {
    let mut out = String::new();
    let mut pending: Option<String> = None;
    let mut have_atom = false;
    for node in nodes {
        match node {
            Node::Atom(atom) => {
                let (fragment, next_pending, next_have_atom) =
                    smiles_atom_fragment(atom, pending.as_deref(), have_atom)?;
                out.push_str(&fragment);
                pending = next_pending;
                have_atom = next_have_atom;
            }
            Node::Bond(bond) => {
                if pending.is_some() {
                    return Err(expand_error(
                        "cannot expand polymer: two bond tokens in a row",
                    ));
                }
                pending = Some(bond.kind.clone());
            }
            Node::Group(group) => {
                let (fragment, next_pending) = smiles_group_fragment(group, pending.as_deref())?;
                out.push_str(&fragment);
                pending = next_pending;
            }
            Node::Molecule(molecule) => {
                out.push_str(&smiles_for_biologic_nodes(&molecule.nodes)?);
            }
            other => {
                return Err(expand_error(format!(
                    "cannot expand polymer: unsupported node {} in repeat unit",
                    ruby_class_name(other)
                )));
            }
        }
    }
    if pending.is_some() {
        return Err(expand_error("cannot expand polymer: dangling bond token"));
    }
    if out.is_empty() {
        return Err(expand_error("cannot expand polymer: empty fragment"));
    }
    Ok(out)
}

fn smiles_atom_fragment(
    atom: &Atom,
    pending: Option<&str>,
    have_atom: bool,
) -> Result<(String, Option<String>, bool), ExpandError> {
    if atom.element == "H" {
        if let Some(kind) = pending {
            let symbol = bond_symbol(kind)?;
            return Ok((format!("{symbol}[H]"), None, true));
        }
        if have_atom {
            return Ok((String::new(), None, have_atom));
        }
        return Err(expand_error(
            "cannot expand polymer: hydrogen fragment has no attachment atom",
        ));
    }
    validate_smiles_atom(atom)?;
    let mut fragment = String::new();
    if let Some(kind) = pending {
        fragment.push_str(bond_symbol(kind)?);
    } else if have_atom {
        return Err(expand_error(
            "cannot expand polymer: adjacent atoms without an explicit bond token",
        ));
    }
    fragment.push_str(&atom.element);
    Ok((fragment, None, true))
}

fn smiles_group_fragment(
    group: &crate::model::Group,
    pending: Option<&str>,
) -> Result<(String, Option<String>), ExpandError> {
    if group.multiplicity.is_some() {
        return Err(expand_error(
            "cannot expand polymer: grouped multiplicity is not supported",
        ));
    }
    if group.bracket != "paren" {
        return Err(expand_error(
            "cannot expand polymer: only parenthesised branches are supported",
        ));
    }
    let mut inner_nodes: Vec<Node> = Vec::new();
    for child in &group.nodes {
        match child {
            Node::Molecule(molecule) => inner_nodes.extend(molecule.nodes.iter().cloned()),
            other => inner_nodes.push(other.clone()),
        }
    }
    let inner = smiles_for_biologic_nodes(&inner_nodes)?;
    let branch_bond = match pending {
        Some(kind) => bond_symbol(kind)?,
        None => "",
    };
    Ok((format!("({branch_bond}{inner})"), None))
}

fn validate_smiles_atom(atom: &Atom) -> Result<(), ExpandError> {
    if let Some(subscript) = &atom.subscript {
        return Err(expand_error(format!(
            "cannot expand polymer: formula-compressed atom {}_{} does not define a unique structure",
            atom.element, subscript
        )));
    }
    let annotated = atom.isotope.is_some()
        || atom.atomic_number.is_some()
        || atom.superscript.is_some()
        || atom.charge.is_some()
        || atom.oxidation_state.is_some()
        || atom.lone_pairs.is_some()
        || atom.radical_electrons.is_some()
        || atom.ring_closures.is_some()
        || atom.aromatic == Some(true)
        || atom.hydrogens.is_some()
        || atom.chirality.is_some()
        || atom.atom_map.is_some();
    if annotated {
        return Err(expand_error(format!(
            "cannot expand polymer: annotated atom {} is not supported",
            atom.element
        )));
    }
    Ok(())
}

fn bond_symbol(kind: &str) -> Result<&'static str, ExpandError> {
    match kind {
        "single" | "-" => Ok("-"),
        "double" | "=" => Ok("="),
        "triple" | "#" => Ok("#"),
        "aromatic" | ":" => Ok(":"),
        _ => Err(expand_error(format!(
            "cannot expand polymer: unsupported bond kind {}",
            ruby_inspect(kind)
        ))),
    }
}

fn molecule_from_smiles(smiles: &str, kind: &str) -> Result<Molecule, ExpandError> {
    let nodes = crate::smiles::parse_smiles(smiles).map_err(|error| expand_error(error.message))?;
    let molecules: Vec<&Node> = nodes
        .iter()
        .filter(|node| matches!(node, Node::Molecule(_)))
        .collect();
    if nodes.len() != 1 || molecules.len() != 1 {
        return Err(expand_error(format!(
            "cannot expand {kind}: expanded structure is not a single molecule"
        )));
    }
    let molecule = match molecules[0] {
        Node::Molecule(molecule) => molecule,
        _ => unreachable!("filtered to molecules"),
    };
    let atoms = atom_count_nodes(&molecule.nodes);
    if atoms > MAX_ATOMS {
        return Err(expand_error(format!(
            "cannot expand {kind}: expanded structure has {atoms} atoms, exceeding the atom cap ({MAX_ATOMS})"
        )));
    }
    Ok(molecule.clone())
}
