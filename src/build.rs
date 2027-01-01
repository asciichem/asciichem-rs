//! Value tree → semantic model. The Rust counterpart of the
//! reference's TransformRules, scoped to the formula/reaction subset;
//! constructs outside the subset raise `Unsupported` rather than
//! guessing.

use std::collections::HashMap;

use parsanol::portable::transform::Value;

use crate::model::{
    nucleic_bases, nucleic_other_base, ruby_inspect, Adduct, Atom, Bond, Calculation,
    CalculationProperty, Cell, Conditions, Crystal, Electron, ElectronConfiguration, Flow, Group,
    HalfCell, Identifier, Mechanism, MechanismStep, Molecule, Name, Node, NucleicAcid, NucleicBase,
    Peptide, PeptideResidue, Polymer, PolymerBlock, Reaction, ReactionCascade, Spectrum,
    SpectrumPeak, ZMatrix, ZRow, NUCLEIC_DEFAULT_DIRECTION, NUCLEIC_DIRECTIONS,
    PEPTIDE_DEFAULT_DIRECTION, PEPTIDE_DIRECTIONS, PEPTIDE_ONE_LETTER_CODES,
    PEPTIDE_PREFIX_MODIFIERS, PEPTIDE_RESIDUE_CODES, PEPTIDE_SUFFIX_MODIFIERS, POLYMER_PARAM_ORDER,
};

#[derive(Debug, Clone, PartialEq)]
pub enum BuildError {
    Unsupported(String),
    Malformed(String),
    /// A semantic validation rejection from a builder rule — the
    /// reference's `ParseError`. Displayed verbatim.
    Invalid(String),
}

impl std::fmt::Display for BuildError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            BuildError::Unsupported(what) => {
                write!(f, "not yet supported in the Rust core: {what}")
            }
            BuildError::Malformed(what) => write!(f, "malformed capture tree: {what}"),
            BuildError::Invalid(what) => write!(f, "{what}"),
        }
    }
}

type Result<T> = std::result::Result<T, BuildError>;

/// Atom annotation captures with no model home yet (cartesian
/// coordinates, parity, spin). The fractional triple is NOT here:
/// `@f(x,y,z)` maps into the atom (the crystal node's data), and the
/// `@t("...")` title maps into `atom_title`.
const UNSUPPORTED_ATOM_KEYS: [&str; 5] = ["x2", "y2", "z2", "atom_parity", "spin_multiplicity"];

const BOND_KEYS: [(&str, &str); 10] = [
    ("direction_up", "single"),
    ("direction_down", "single"),
    ("quadruple", "quadruple"),
    ("triple", "triple"),
    ("wedge", "wedge"),
    ("hash", "hash"),
    ("dative", "dative"),
    ("wavy", "wavy"),
    ("double", "double"),
    ("single", "single"),
];

const ARROW_KINDS: [(&str, &str); 6] = [
    ("<=>+", "donation"),
    ("<=>-", "removal"),
    ("<=>", "equilibrium"),
    ("<->", "resonance"),
    ("->", "forward"),
    ("<-", "reverse"),
];

const STEREO_LETTERS: [(&str, &str); 10] = [
    ("R", "R"),
    ("S", "S"),
    ("E", "E"),
    ("Z", "Z"),
    ("a", "alpha"),
    ("alpha", "alpha"),
    ("α", "alpha"),
    ("b", "beta"),
    ("beta", "beta"),
    ("β", "beta"),
];

const IDENTIFIER_TYPES: [&str; 4] = ["inchi", "smiles", "cas", "chebi"];

pub fn build_formula(value: &Value) -> Result<Vec<Node>> {
    let hash = expect_hash(value)?;
    let subtree = hash
        .get("formula")
        .ok_or_else(|| BuildError::Malformed("tree has no formula capture".into()))?;
    match subtree {
        Value::Array(items) => items.iter().map(build_node).collect(),
        Value::Nil => Ok(vec![]),
        other => Ok(vec![build_node(other)?]),
    }
}

fn expect_hash(value: &Value) -> Result<&HashMap<String, Value>> {
    match value {
        Value::Hash(hash) => Ok(hash),
        _ => Err(BuildError::Malformed(format!(
            "expected hash, got {value:?}"
        ))),
    }
}

fn str_of(value: Option<&Value>) -> Option<String> {
    match value {
        Some(Value::String(s)) => Some(s.clone()),
        _ => None,
    }
}

fn strip_value(value: Option<&Value>) -> Option<String> {
    let s = str_of(value)?;
    let s = s.trim().to_string();
    if s.is_empty() {
        None
    } else {
        Some(s)
    }
}

pub fn build_node(value: &Value) -> Result<Node> {
    let hash = expect_hash(value)?;
    if let Some(text) = hash.get("text_run").or_else(|| hash.get("group_text_run")) {
        return Ok(Node::Text(strip_quotes(
            &str_of(Some(text)).unwrap_or_default(),
        )));
    }
    if let Some(reference) = hash.get("structure_reference") {
        return build_structure_reference(reference);
    }
    if let Some(source) = hash.get("math_source") {
        return Ok(Node::EmbeddedMath(str_of(Some(source)).unwrap_or_default()));
    }
    if let Some(atom) = hash.get("atom") {
        return build_atom(atom);
    }
    if let Some(ec) = hash.get("electron_config") {
        return build_electron_configuration(ec);
    }
    if let Some(mech) = hash.get("mechanism_node") {
        return build_mechanism(mech);
    }
    if let Some(crystal) = hash.get("crystal_node") {
        return build_crystal(crystal);
    }
    if let Some(spectrum) = hash.get("spectrum_node") {
        return build_spectrum(spectrum);
    }
    if let Some(calc) = hash.get("calc_node") {
        return build_calculation(calc);
    }
    if let Some(zmatrix) = hash.get("zmatrix_node") {
        return build_zmatrix(zmatrix);
    }
    if let Some(polymer) = hash.get("polymer_node") {
        return build_polymer(polymer);
    }
    if let Some(peptide) = hash.get("peptide_node") {
        return build_peptide(peptide);
    }
    if let Some(nucleic) = hash.get("nucleic_node") {
        return build_nucleic(nucleic);
    }
    if hash.contains_key("open_bracket") && hash.contains_key("group_nodes") {
        return build_group(hash);
    }
    if hash.contains_key("mol") && hash.contains_key("annotations") {
        return build_annotated_molecule(hash);
    }
    if hash.contains_key("reactants") && hash.contains_key("arrow") && hash.contains_key("products")
    {
        return build_reaction_from_hash(hash);
    }
    if let Some(cascade) = hash.get("cascade") {
        return build_cascade(cascade);
    }
    if let Some(inner) = hash.get("adduct") {
        return match inner {
            Value::Hash(adduct_hash) => build_adduct(adduct_hash),
            other => Err(BuildError::Malformed(format!("adduct {other:?}"))),
        };
    }
    if let Some(electron) = hash.get("electron") {
        return build_electron(electron);
    }
    if let Some(cell) = hash.get("cell") {
        return build_cell(cell);
    }
    if hash.contains_key("units") && hash.contains_key("components") {
        return build_adduct(hash);
    }
    if hash.contains_key("units") {
        return build_molecule(hash);
    }
    for (key, kind) in BOND_KEYS {
        if hash.contains_key(key) {
            let direction = match key {
                "direction_up" => Some("up".to_string()),
                "direction_down" => Some("down".to_string()),
                _ => None,
            };
            return Ok(Node::Bond(Bond {
                kind: kind.to_string(),
                direction,
            }));
        }
    }
    Err(BuildError::Unsupported(format!("capture keys {:?}", {
        let mut keys: Vec<String> = hash.keys().cloned().collect();
        keys.sort();
        keys
    })))
}

fn strip_quotes(s: &str) -> String {
    if s.starts_with('"') && s.ends_with('"') && s.len() >= 2 {
        s[1..s.len() - 1].to_string()
    } else {
        s.to_string()
    }
}

fn build_atom(value: &Value) -> Result<Node> {
    let hash = expect_hash(value)?;
    for key in UNSUPPORTED_ATOM_KEYS {
        if hash.contains_key(key) {
            return Err(BuildError::Unsupported(format!(
                "crystal-coordinate atom fields ({key})"
            )));
        }
    }
    let element = str_of(hash.get("element"))
        .ok_or_else(|| BuildError::Malformed("atom without element".into()))?;
    let superscript = strip_marker(str_of(hash.get("superscript")).as_deref(), Some('^'));
    let charge = detected_charge(superscript.as_deref());
    let oxidation_state = detected_oxidation_state(superscript.as_deref());
    let superscript = if charge.is_none() && oxidation_state.is_none() {
        superscript
    } else {
        None
    };
    Ok(Node::Atom(Atom {
        element,
        isotope: strip_marker(str_of(hash.get("isotope")).as_deref(), None),
        atomic_number: strip_marker(str_of(hash.get("atomic_number")).as_deref(), None),
        subscript: strip_marker(str_of(hash.get("subscript")).as_deref(), Some('_')),
        superscript,
        charge,
        oxidation_state,
        lone_pairs: lewis_count(hash.get("lone_pairs")),
        radical_electrons: lewis_count(hash.get("radical_electrons")),
        ring_closures: strip_value(hash.get("ring_closures")),
        // Aromatic flags and stated hydrogens are structure-interchange
        // fields (SMILES lowercase atoms, bracket `[nH]`); the AsciiChem
        // text grammar does not capture them.
        aromatic: None,
        hydrogens: None,
        chirality: str_of(hash.get("chirality")),
        atom_title: str_of(hash.get("atom_title")),
        x2: None,
        y2: None,
        z2: None,
        x_fract: fract_float(hash.get("x_fract")),
        y_fract: fract_float(hash.get("y_fract")),
        z_fract: fract_float(hash.get("z_fract")),
        // The reaction atom-map number (grammar v0.13.0): the `@map(n)`
        // annotation capture, kept as authored digits.
        atom_map: str_of(hash.get("atom_map")),
        // The text grammar's chirality speaks the model's own creation
        // order — no semantic ligand order (the identity convention).
        ligand_order: None,
    }))
}

// Ruby's `String#to_f` for the fractional captures: the leading
// numeric prefix, 0.0 when there is none (the grammar only produces
// clean floats, so the fallback mirrors the reference without
// second-guessing it).
fn fract_float(value: Option<&Value>) -> Option<f64> {
    let s = str_of(value)?;
    let trimmed = s.trim_start();
    let digits: String = trimmed
        .trim_start_matches(['+', '-'])
        .chars()
        .take_while(|c| c.is_ascii_digit() || *c == '.')
        .collect();
    let parsed: f64 = digits.parse().unwrap_or(0.0);
    Some(match trimmed.starts_with('-') {
        true => -parsed,
        false => parsed,
    })
}

// Strip a leading marker char (`^` or `_`) from the captured value;
// nil/empty → None. Mirrors AtomBuilder.strip_marker.
fn strip_marker(value: Option<&str>, marker: Option<char>) -> Option<String> {
    let mut s = value?.to_string();
    if let Some(marker) = marker {
        if s.starts_with(marker) {
            s.remove(0);
        }
    }
    if s.starts_with('^') || s.starts_with('_') {
        s.remove(0);
    }
    if s.is_empty() {
        None
    } else {
        Some(s)
    }
}

fn detected_charge(superscript: Option<&str>) -> Option<String> {
    let s = strip_marker(superscript, Some('^'))?;
    let s = s.as_str();
    // \A(?<n>\d*)(?<sign>[+-])\z  or  \A(?<sign>[+-])(?<n>\d*)\z
    let bytes = s.as_bytes();
    let (n, sign) = match (bytes.first(), bytes.last()) {
        (Some(first), Some(last)) if (*last == b'+' || *last == b'-') && first.is_ascii_digit() => {
            (s.split_at(s.len() - 1).0, *last)
        }
        (Some(first), Some(last))
            if (*first == b'+' || *first == b'-') && last.is_ascii_digit() =>
        {
            (&s[1..], *first)
        }
        (Some(only), _) if *only == b'+' || *only == b'-' => ("", *only),
        _ => return None,
    };
    let all_digits = n.bytes().all(|b| b.is_ascii_digit());
    if !all_digits {
        return None;
    }
    Some(if n.is_empty() {
        (sign as char).to_string()
    } else {
        format!("{}{}", n, sign as char)
    })
}

fn detected_oxidation_state(superscript: Option<&str>) -> Option<String> {
    let s = strip_marker(superscript, Some('^'))?;
    let inner = s.strip_prefix('(')?.strip_suffix(')')?;
    if !inner.is_empty() && inner.bytes().all(|b| b"IVXLCDM".contains(&b)) {
        Some(inner.to_string())
    } else {
        None
    }
}

fn lewis_count(value: Option<&Value>) -> Option<u32> {
    let s = str_of(value)?;
    let len = s.len() as u32;
    if len > 0 {
        Some(len)
    } else {
        None
    }
}

fn build_adduct(hash: &HashMap<String, Value>) -> Result<Node> {
    // The middle-dot connective (grammar v0.9.0): the lead molecule's
    // captures ride under the `molecule` key; each component carries
    // a semantics-free `dot` plus its own `molecule`.
    let lead = match hash.get("molecule") {
        Some(Value::Hash(mol)) => build_molecule_from_hash(mol)?,
        Some(other) => {
            return Err(BuildError::Malformed(format!(
                "adduct lead molecule {other:?}"
            )))
        }
        None => {
            return Err(BuildError::Malformed(
                "adduct without a lead molecule".into(),
            ))
        }
    };
    let mut components = vec![lead];
    if let Some(Value::Array(items)) = hash.get("components") {
        for item in items {
            match item {
                Value::Hash(component) => match component.get("molecule") {
                    Some(Value::Hash(mol)) => {
                        components.push(build_molecule_from_hash(mol)?);
                    }
                    Some(other) => {
                        return Err(BuildError::Malformed(format!(
                            "adduct component molecule {other:?}"
                        )))
                    }
                    None => {
                        return Err(BuildError::Malformed(
                            "adduct component without a molecule".into(),
                        ))
                    }
                },
                other => return Err(BuildError::Malformed(format!("adduct component {other:?}"))),
            }
        }
    }
    Ok(Node::Adduct(Adduct { components }))
}

/// The free electron (grammar v0.12.0): `e^-` / `e^+`, optionally
/// coefficiented (`2e^-`).
fn build_electron(value: &Value) -> Result<Node> {
    let hash = expect_hash(value)?;
    let coefficient = match hash.get("coefficient") {
        Some(Value::Hash(coef)) => str_of(coef.get("value")),
        Some(Value::String(s)) => Some(s.clone()),
        _ => None,
    };
    let charge = str_of(hash.get("charge")).unwrap_or_else(|| "-".to_string());
    Ok(Node::Electron(Electron {
        coefficient,
        charge,
    }))
}

fn build_half_cell(value: &Value) -> Result<HalfCell> {
    let wrapper = expect_hash(value)?;
    let hash = match wrapper.get("half_cell") {
        Some(Value::Hash(inner)) => inner,
        _ => wrapper,
    };
    let lead = hash
        .get("molecule")
        .ok_or_else(|| BuildError::Malformed("half cell without a lead molecule".into()))?;
    let mut species = vec![build_molecule_from_hash(expect_hash(lead)?)?];
    if let Some(Value::Array(items)) = hash.get("rest") {
        for item in items {
            let entry = expect_hash(item)?;
            let molecule = entry.get("molecule").ok_or_else(|| {
                BuildError::Malformed("half cell species without a molecule".into())
            })?;
            species.push(build_molecule_from_hash(expect_hash(molecule)?)?);
        }
    }
    Ok(HalfCell { species })
}

fn build_cell(value: &Value) -> Result<Node> {
    let hash = expect_hash(value)?;
    let left = hash
        .get("left")
        .ok_or_else(|| BuildError::Malformed("cell without a left half-cell".into()))?;
    let right = hash
        .get("right")
        .ok_or_else(|| BuildError::Malformed("cell without a right half-cell".into()))?;
    Ok(Node::Cell(Cell {
        left: build_half_cell(left)?,
        right: build_half_cell(right)?,
    }))
}

fn build_molecule_from_hash(hash: &HashMap<String, Value>) -> Result<Molecule> {
    match build_molecule(hash)? {
        Node::Molecule(molecule) => Ok(molecule),
        other => Err(BuildError::Malformed(format!(
            "adduct component is not a molecule: {other:?}"
        ))),
    }
}

fn build_molecule(hash: &HashMap<String, Value>) -> Result<Node> {
    let nodes = match hash.get("units") {
        Some(Value::Array(items)) => items.iter().map(build_node).collect::<Result<Vec<_>>>()?,
        Some(Value::Nil) | None => vec![],
        Some(other) => vec![build_node(other)?],
    };
    let coefficient = match hash.get("coefficient") {
        Some(Value::Hash(coef)) => str_of(coef.get("value")),
        Some(Value::String(s)) => Some(s.clone()),
        _ => None,
    };
    let stereo = match str_of(hash.get("stereo")).as_deref() {
        None => None,
        Some(letter) => {
            let symbol = STEREO_LETTERS
                .iter()
                .find(|(l, _)| *l == letter)
                .map(|(_, symbol)| symbol.to_string())
                .ok_or_else(|| BuildError::Unsupported(format!("stereo letter {letter:?}")))?;
            Some(symbol)
        }
    };
    // The molecule-level state mark (grammar v0.7.0): the authored
    // glyph maps to the semantic word the model carries.
    let state = match str_of(hash.get("state")).as_deref() {
        None | Some("") => None,
        Some(glyph) => Some(
            match glyph {
                "v" => "precipitate",
                "^" => "gas",
                other => return Err(BuildError::Unsupported(format!("state mark {other:?}"))),
            }
            .to_string(),
        ),
    };
    // The molecule-level phase (grammar v0.11.0): the tight
    // parenthesised spelling maps to the semantic word the model
    // carries.
    let phase = match str_of(hash.get("phase")).as_deref() {
        None | Some("") => None,
        Some(token) => Some(
            match token {
                "aq" => "aqueous",
                "l" => "liquid",
                "s" => "solid",
                "g" => "gas",
                other => return Err(BuildError::Unsupported(format!("phase {other:?}"))),
            }
            .to_string(),
        ),
    };
    Ok(Node::Molecule(Molecule {
        nodes,
        coefficient,
        stereo,
        state,
        phase,
        names: vec![],
        identifiers: vec![],
        title: None,
        formulas: vec![],
        labels: vec![],
        properties: vec![],
        metadata: vec![],
    }))
}

/// The standalone structure reference (grammar v0.6.0, asciichem-rs#45):
/// `@smiles("...")` standing alone is an ingest edge — the annotation
/// carries the structure in, the model is the molecule this runtime's
/// own SMILES reader produces. The attached form
/// (`molecule @smiles(...)`) never reaches here: there the value rides
/// apply_annotation as the identifier annotation it has always been.
fn build_structure_reference(reference: &Value) -> Result<Node> {
    let hash = expect_hash(reference)?;
    let source = str_of(hash.get("ref_type")).unwrap_or_default();
    if source != "smiles" {
        return Err(BuildError::Malformed(format!(
            "the structure reference carries no {source} source yet (v1 carries smiles)"
        )));
    }
    let value = strip_quotes(&str_of(hash.get("ref_value")).unwrap_or_default());
    let nodes = crate::smiles::parse_smiles(&value).map_err(|error| {
        BuildError::Malformed(format!("structure reference: {}", error.message))
    })?;
    if nodes.len() != 1 {
        return Err(BuildError::Malformed(
            "the structure reference carries one connected structure (write dot-disconnected components as separate references)".into(),
        ));
    }
    Ok(nodes.into_iter().next().expect("one node"))
}

fn build_annotated_molecule(hash: &HashMap<String, Value>) -> Result<Node> {
    let mut node = build_node(
        hash.get("mol")
            .ok_or_else(|| BuildError::Malformed("annotated molecule without mol".into()))?,
    )?;
    let annotations = match hash.get("annotations") {
        Some(Value::Array(items)) => items.clone(),
        Some(Value::Nil) | None => vec![],
        Some(other) => vec![other.clone()],
    };
    if let Node::Molecule(mol) = &mut node {
        for ann in &annotations {
            apply_annotation(mol, expect_hash(ann)?);
        }
        return Ok(node);
    }
    Err(BuildError::Malformed(
        "annotated molecule body is not a molecule".into(),
    ))
}

fn apply_annotation(mol: &mut Molecule, ann: &HashMap<String, Value>) {
    if let Some(meta_key) = str_of(ann.get("meta_key")) {
        mol.metadata
            .push((meta_key, str_of(ann.get("meta_value")).unwrap_or_default()));
        return;
    }
    let ann_type = str_of(ann.get("ann_type")).unwrap_or_default();
    let value = str_of(ann.get("ann_value")).unwrap_or_default();
    match ann_type.as_str() {
        "name" => mol.names.push(Name { content: value }),
        "title" => mol.title = Some(value),
        "formula" => mol.formulas.push(value),
        "label" => mol.labels.push(value),
        kind if IDENTIFIER_TYPES.contains(&kind) => mol.identifiers.push(Identifier {
            value,
            convention: kind.to_string(),
        }),
        kind => mol.properties.push((kind.to_string(), value)),
    }
}

fn build_group(hash: &HashMap<String, Value>) -> Result<Node> {
    let nodes = match hash.get("group_nodes") {
        Some(Value::Array(items)) => items.iter().map(build_node).collect::<Result<Vec<_>>>()?,
        Some(Value::Nil) | None => vec![],
        Some(other) => vec![build_node(other)?],
    };
    let open = str_of(hash.get("open_bracket")).unwrap_or_default();
    let bracket = match open.as_str() {
        "[" => "square",
        "{" => "brace",
        _ => "paren",
    };
    let multiplicity =
        str_of(hash.get("multiplicity")).map(|m| m.strip_prefix('_').unwrap_or(&m).to_string());
    Ok(Node::Group(Group {
        nodes,
        multiplicity,
        bracket: bracket.to_string(),
    }))
}

fn build_reaction_from_hash(hash: &HashMap<String, Value>) -> Result<Node> {
    let reactants = as_terms(hash.get("reactants"))?;
    let products = as_terms(hash.get("products"))?;
    let arrow = expect_hash(
        hash.get("arrow")
            .ok_or_else(|| BuildError::Malformed("reaction without arrow".into()))?,
    )?;
    Ok(Node::Reaction(build_reaction(reactants, arrow, products)?))
}

fn build_reaction(
    reactants: Vec<Node>,
    arrow: &HashMap<String, Value>,
    products: Vec<Node>,
) -> Result<Reaction> {
    let kind = str_of(arrow.get("kind")).unwrap_or_default();
    let arrow_kind = ARROW_KINDS
        .iter()
        .find(|(literal, _)| *literal == kind)
        .map(|(_, name)| name.to_string())
        .unwrap_or_else(|| "forward".to_string());
    let above = condition_text(arrow.get("above"));
    let below = condition_text(arrow.get("below"));
    let conditions = if above.is_none() && below.is_none() {
        None
    } else {
        Some(Conditions { above, below })
    };
    Ok(Reaction {
        reactants,
        products,
        arrow: arrow_kind,
        conditions,
    })
}

fn condition_text(value: Option<&Value>) -> Option<String> {
    match value? {
        Value::Hash(hash) => str_of(hash.get("text")),
        Value::String(s) => Some(s.clone()),
        _ => None,
    }
}

fn as_terms(value: Option<&Value>) -> Result<Vec<Node>> {
    match value {
        Some(Value::Array(items)) => items.iter().map(build_node).collect(),
        Some(Value::Nil) | None => Ok(vec![]),
        Some(other) => Ok(vec![build_node(other)?]),
    }
}

fn build_cascade(value: &Value) -> Result<Node> {
    let hash = match value {
        Value::Array(items) => items
            .iter()
            .find_map(|item| {
                let hash = expect_hash(item).ok()?;
                if hash.contains_key("first") {
                    Some(hash)
                } else {
                    None
                }
            })
            .ok_or_else(|| BuildError::Malformed("cascade array without first".into()))?,
        Value::Hash(_) => expect_hash(value)?,
        _ => return Err(BuildError::Malformed("cascade is not a hash/array".into())),
    };
    let first = build_node(
        hash.get("first")
            .ok_or_else(|| BuildError::Malformed("cascade without first".into()))?,
    )?;
    let Node::Reaction(reaction) = first else {
        return Err(BuildError::Malformed(
            "cascade first is not a reaction".into(),
        ));
    };
    let mut steps = vec![reaction];
    let segments = match hash.get("segments") {
        Some(Value::Array(items)) => items.clone(),
        Some(Value::Nil) | None => vec![],
        Some(other) => vec![other.clone()],
    };
    for segment in &segments {
        let seg = expect_hash(segment)?;
        let arrow = expect_hash(
            seg.get("arrow")
                .ok_or_else(|| BuildError::Malformed("cascade segment without arrow".into()))?,
        )?;
        let products = as_terms(seg.get("products"))?;
        let prev_products = steps.last().expect("seeded").products.clone();
        steps.push(build_reaction(prev_products, arrow, products)?);
    }
    Ok(Node::ReactionCascade(ReactionCascade { steps }))
}

fn build_electron_configuration(value: &Value) -> Result<Node> {
    let pairs = match value {
        Value::Array(items) => items.clone(),
        Value::Nil => vec![],
        other => vec![other.clone()],
    };
    let mut orbitals = vec![];
    for pair in &pairs {
        let hash = expect_hash(pair)?;
        let orbital = str_of(hash.get("orbital"))
            .ok_or_else(|| BuildError::Malformed("orbital without label".into()))?;
        let occupancy = str_of(hash.get("occupancy"))
            .ok_or_else(|| BuildError::Malformed("orbital without occupancy".into()))?;
        orbitals.push((orbital, occupancy));
    }
    Ok(Node::ElectronConfiguration(ElectronConfiguration {
        orbitals,
    }))
}

fn build_mechanism(value: &Value) -> Result<Node> {
    // The grammar names `mechanism >> body.maybe`: with no body the
    // capture is the bare literal string — the empty mechanism (the
    // reference's MechanismBuilder gets a nil body).
    let hash = match value {
        Value::Hash(hash) => hash,
        Value::String(_) => return Ok(Node::Mechanism(Mechanism::default())),
        other => {
            return Err(BuildError::Malformed(format!(
                "expected hash, got {other:?}"
            )))
        }
    };
    let body = strip_value(hash.get("mechanism_body"));
    let mut steps = vec![];
    let mut spectators = vec![];
    for (label, value) in parse_entries(body.as_deref())? {
        if label == "spectator" {
            for token in value.split_whitespace() {
                spectators.push(token.to_string());
            }
        } else {
            let (reaction, flows) = split_flows(&label, &value)?;
            steps.push(MechanismStep {
                label,
                reaction,
                flows,
            });
        }
    }
    Ok(Node::Mechanism(Mechanism { steps, spectators }))
}

// -- crystals -------------------------------------------------------------

/// Builds a Crystal from the grammar's raw captures (name, the
/// `a=...,sg=...` parameter string, the atoms body) — the reference's
/// CrystalBuilder: the parameters split on `,`/`=`, the body re-parsed
/// through the full formula grammar with its atoms kept.
fn build_crystal(value: &Value) -> Result<Node> {
    // The grammar names `crystal >> name.maybe >> ...`: with no
    // name/params/body capture the node is the bare literal string —
    // the empty crystal record (the reference's builder gets nil
    // captures).
    let hash = match value {
        Value::Hash(hash) => hash,
        Value::String(_) => return Ok(Node::Crystal(Crystal::default())),
        other => {
            return Err(BuildError::Malformed(format!(
                "expected hash, got {other:?}"
            )))
        }
    };
    let name = strip_value(hash.get("crystal_name"));
    let params = parse_crystal_params(str_of(hash.get("crystal_params")).as_deref());
    let cell = |key: &str| params.get(key).cloned().flatten();
    let body = strip_value(hash.get("crystal_body"));
    Ok(Node::Crystal(Crystal {
        name,
        a: cell("a"),
        b: cell("b"),
        c: cell("c"),
        alpha: cell("alpha"),
        beta: cell("beta"),
        gamma: cell("gamma"),
        spacegroup: cell("sg"),
        atoms: crystal_atoms(body.as_deref())?,
    }))
}

/// `a=5.64,sg=Fm-3m` → the parameter map. A pair without `=` carries
/// a nil value (the reference's `val&.strip`).
fn parse_crystal_params(params: Option<&str>) -> HashMap<String, Option<String>> {
    let Some(params) = params else {
        return HashMap::new();
    };
    params
        .split(',')
        .filter_map(|pair| {
            let (key, value) = pair.trim().split_once('=')?;
            let key = key.trim();
            (!key.is_empty()).then(|| (key.to_string(), Some(value.trim().to_string())))
        })
        .collect()
}

/// The crystal body's atoms: the body re-parses through the full
/// formula grammar and its molecules' atoms are kept (the reference's
/// `parse_atoms`). Runs on the CURRENT stack — the deep-stack worker
/// is single-threaded, so routing the inner parse through
/// [`crate::parse_nodes`] from a worker-driven build would deadlock.
fn crystal_atoms(body: Option<&str>) -> Result<Vec<Atom>> {
    let Some(body) = body else {
        return Ok(vec![]);
    };
    let nodes = crate::parse_nodes_direct(body)
        .map_err(|error| BuildError::Malformed(format!("crystal body failed to parse: {error}")))?;
    let mut atoms = Vec::new();
    for node in &nodes {
        let Node::Molecule(molecule) = node else {
            continue;
        };
        for inner in &molecule.nodes {
            if let Node::Atom(atom) = inner {
                atoms.push(atom.clone());
            }
        }
    }
    Ok(atoms)
}

// -- spectra, calculations, z-matrices ------------------------------------

/// Builds a Spectrum from the grammar's raw captures (technique, the
/// `k=v,...` parameter string, the peak-line body) — the reference's
/// SpectrumBuilder: each body line is one peak, a quoted tail is the
/// assignment. A bare `spectrum` literal (no body capture) is the
/// empty record.
fn build_spectrum(value: &Value) -> Result<Node> {
    let (technique, params_raw, body) = match value {
        Value::Hash(hash) => {
            let technique = strip_value(hash.get("spectrum_type"));
            let params_raw = str_of(hash.get("spectrum_params"));
            let body = strip_value(hash.get("spectrum_body"));
            (technique, params_raw, body)
        }
        // The grammar names `spectrum >> body.maybe`: with no body the
        // capture is the bare literal string — the empty record (the
        // reference's builder gets a nil body).
        Value::String(_) => (None, None, None),
        other => {
            return Err(BuildError::Malformed(format!(
                "expected hash, got {other:?}"
            )))
        }
    };
    validate_colon_lines(body.as_deref(), "spectrum peak")?;
    let mut peaks = Vec::new();
    for line in body.iter().flat_map(|body| body.split('\n')) {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        // A quoted run anywhere in the line is the assignment (the
        // reference's /"([^"]*)"/ scan); it leaves the token stream.
        let mut assignment = None;
        let mut line = line.to_string();
        if let Some(open) = line.find('"') {
            if let Some(len) = line[open + 1..].find('"') {
                assignment = Some(line[open + 1..][..len].to_string());
                line.replace_range(open..=open + 1 + len, "");
                line = line.trim().to_string();
            }
        }
        // The reference splits the remaining line at its first `:`; when
        // the quoted assignment consumed the only colon, the whole
        // remainder is the position and there is no intensity
        // (`spectrum[ir]{3300": 100 "O-H}` -> position `3300O-H`).
        let (position, rest) = match line.split_once(':') {
            Some((position, rest)) => (position.trim().to_string(), rest),
            None => (line.trim().to_string(), ""),
        };
        let tokens: Vec<&str> = rest.split_whitespace().collect();
        peaks.push(SpectrumPeak {
            position: (!position.is_empty()).then_some(position),
            intensity: tokens.first().map(|token| (*token).to_string()),
            multiplicity: tokens.get(1).map(|token| (*token).to_string()),
            assignment,
        });
    }
    let params = parse_params(params_raw.as_deref());
    Ok(Node::Spectrum(Spectrum {
        technique,
        params,
        peaks,
    }))
}

/// Builds a Calculation from the `method/basis` parameter string and
/// the `title: value units` property lines (the reference's
/// CalculationBuilder). A bare `calc` literal is the empty record.
fn build_calculation(value: &Value) -> Result<Node> {
    let (params_raw, body) = match value {
        Value::Hash(hash) => {
            let params_raw = strip_value(hash.get("calc_params"));
            let body = strip_value(hash.get("calc_body"));
            (params_raw, body)
        }
        Value::String(_) => (None, None),
        other => {
            return Err(BuildError::Malformed(format!(
                "expected hash, got {other:?}"
            )))
        }
    };
    validate_colon_lines(body.as_deref(), "calculation property")?;
    let (method, basis) = match params_raw {
        None => (None, None),
        // The reference splits at the FIRST `/` and keeps both sides
        // even when empty (`calc(/)` keeps method and basis as "").
        Some(params) => match params.split_once('/') {
            Some((method, basis)) => (
                Some(method.trim().to_string()),
                Some(basis.trim().to_string()),
            ),
            None => (Some(params.trim().to_string()), None),
        },
    };
    let mut properties = Vec::new();
    for line in body.iter().flat_map(|body| body.split('\n')) {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let Some((key, rest)) = line.split_once(':') else {
            continue;
        };
        let tokens: Vec<&str> = rest.split_whitespace().collect();
        properties.push(CalculationProperty {
            title: key.trim().to_string(),
            value: tokens.first().copied().unwrap_or_default().to_string(),
            units: tokens.get(1).map(|token| (*token).to_string()),
        });
    }
    Ok(Node::Calculation(Calculation {
        method,
        basis,
        properties,
    }))
}

/// Builds a ZMatrix: each body line is one row, whitespace-split into
/// the atom/distance/angle/dihedral token slots (the reference's
/// ZMatrixBuilder). A bare `zmatrix` literal is the empty record.
fn build_zmatrix(value: &Value) -> Result<Node> {
    let body = match value {
        Value::Hash(hash) => strip_value(hash.get("zmatrix_body")),
        Value::String(_) => None,
        other => {
            return Err(BuildError::Malformed(format!(
                "expected hash, got {other:?}"
            )))
        }
    };
    let mut rows = Vec::new();
    for line in body.iter().flat_map(|body| body.split('\n')) {
        let tokens: Vec<&str> = line.split_whitespace().collect();
        if tokens.is_empty() {
            continue;
        }
        let token = |index: usize| tokens.get(index).map(|token| (*token).to_string());
        rows.push(ZRow {
            atom: tokens[0].to_string(),
            ref1: token(1),
            distance: token(2),
            ref2: token(3),
            angle: token(4),
            ref3: token(5),
            dihedral: token(6),
        });
    }
    Ok(Node::ZMatrix(ZMatrix { rows }))
}

/// `solvent=CDCl3,type=1H` → the ordered parameter map. A pair without
/// `=` keeps its key with the empty value (the reference's
/// `partition('=')` — unlike the crystal's params, spectra keep the
/// authored key).
fn parse_params(params: Option<&str>) -> Vec<(String, String)> {
    let Some(params) = params else {
        return Vec::new();
    };
    params
        .split(',')
        .filter_map(|pair| {
            let pair = pair.trim();
            // The reference's partition('='): no '=' keeps the whole
            // pair as the key with the empty value.
            let (key, value) = match pair.split_once('=') {
                Some((key, value)) => (key, value),
                None => (pair, ""),
            };
            let key = key.trim();
            (!key.is_empty()).then(|| (key.to_string(), value.trim().to_string()))
        })
        .collect()
}

/// The spectrum/calculation bodies are line-oriented `key: rest`
/// records; a nonblank line without the separator is malformed (the
/// reference's `validate_colon_lines`).
fn validate_colon_lines(body: Option<&str>, what: &str) -> Result<()> {
    let Some(body) = body else {
        return Ok(());
    };
    for (index, line) in body.split('\n').enumerate() {
        let line = line.trim();
        if !line.is_empty() && !line.contains(':') {
            return Err(BuildError::Malformed(format!(
                "{what} on line {} is missing ':' separator: {line:?}",
                index + 1
            )));
        }
    }
    Ok(())
}

fn parse_entries(body: Option<&str>) -> Result<Vec<(String, String)>> {
    let body = match body {
        None => return Ok(vec![]),
        Some(body) => body,
    };
    let mut entries = vec![];
    for line in body.split('\n') {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let Some((key, value)) = line.split_once(':') else {
            return Err(BuildError::Malformed(format!(
                "mechanism entry is missing ':' separator: {line:?}"
            )));
        };
        entries.push((key.trim().to_string(), value.trim().to_string()));
    }
    Ok(entries)
}

fn split_flows(label: &str, value: &str) -> Result<(String, Vec<Flow>)> {
    // The reference's String#split('|') drops trailing empty fields:
    // `A |` is the bare reaction, while an interior empty clause
    // (`A | | B`) stays and is rejected as unknown.
    let mut parts: Vec<&str> = value.split('|').collect();
    while parts.last().is_some_and(|part| part.is_empty()) {
        parts.pop();
    }
    let mut clauses = parts.into_iter().map(str::trim);
    let reaction = clauses.next().unwrap_or_default().to_string();
    let mut flows = vec![];
    for clause in clauses {
        let Some((kind, payload)) = clause.split_once(':') else {
            return Err(BuildError::Malformed(format!(
                "mechanism step {label:?} has an unknown clause: {clause:?} (supported: \"flow: SOURCE > TARGET\")"
            )));
        };
        // `flow:` with an empty payload is an empty flow list — the
        // reference requires the payload to exist, not to be non-empty.
        if kind.trim() != "flow" {
            return Err(BuildError::Malformed(format!(
                "mechanism step {label:?} has an unknown clause: {clause:?} (supported: \"flow: SOURCE > TARGET\")"
            )));
        }
        for arrow in payload.split(';') {
            let arrow = arrow.trim();
            if arrow.is_empty() {
                continue;
            }
            let Some((source, target)) = arrow.split_once('>') else {
                return Err(BuildError::Malformed(format!(
                    "mechanism step {label:?} has a malformed flow: {arrow:?} (expected \"SOURCE > TARGET\")"
                )));
            };
            let (source, target) = (source.trim(), target.trim());
            if source.is_empty() || target.is_empty() {
                return Err(BuildError::Malformed(format!(
                    "mechanism step {label:?} has a malformed flow: {arrow:?} (expected \"SOURCE > TARGET\")"
                )));
            }
            let (source_text, source_map) = parse_flow_endpoint(source);
            let (target_text, target_map) = parse_flow_endpoint(target);
            flows.push(Flow {
                source: source_text,
                target: target_text,
                source_map,
                target_map,
            });
        }
    }
    Ok((reaction, flows))
}

/// `:N` is an atom-map reference (digit string); any other endpoint
/// stays verbatim (the reference's `parse_flow_endpoint`).
fn parse_flow_endpoint(text: &str) -> (String, Option<String>) {
    let Some(digits) = text.strip_prefix(':') else {
        return (text.to_string(), None);
    };
    if !digits.is_empty() && digits.bytes().all(|byte| byte.is_ascii_digit()) {
        (format!(":{digits}"), Some(digits.to_string()))
    } else {
        (text.to_string(), None)
    }
}

// -- polymers and biologics (grammar v0.14.0, asciichem-ruby#353) --------

/// The capture hash of a keyword construct (`polymer_node` and kin):
/// a hash of the named captures, or `None` for anything else (the bare
/// keyword literal — the reference's `data.is_a?(Hash) ? data : {}`,
/// every capture reading as absent).
fn construct_captures(value: &Value) -> Option<&HashMap<String, Value>> {
    match value {
        Value::Hash(hash) => Some(hash),
        _ => None,
    }
}

/// The authored value of one parsed parameter (first match wins — the
/// parameter list holds unique keys).
fn param_value<'a>(params: &'a [(String, String)], key: &str) -> Option<&'a str> {
    params
        .iter()
        .find(|(name, _)| name == key)
        .map(|(_, value)| value.as_str())
}

/// `key=value` params over a fixed key set (the reference's
/// `parse_named_params`): trimmed, authored order kept, every value
/// required. An unknown key is a ParseError — never silently dropped.
fn parse_named_params(
    params: Option<&str>,
    kind: &str,
    allowed: &[&str],
) -> Result<Vec<(String, String)>> {
    let Some(params) = params else {
        return Ok(Vec::new());
    };
    let mut memo: Vec<(String, String)> = Vec::new();
    for pair in params.split(',') {
        let text = pair.trim();
        if text.is_empty() {
            continue;
        }
        let (key, value) = match text.split_once('=') {
            Some((key, value)) => (key.trim().to_string(), Some(value.trim())),
            None => (text.trim().to_string(), None),
        };
        if key.is_empty() || value.is_none() {
            return Err(BuildError::Invalid(format!(
                "{kind} parameter {} must be written as key=value",
                ruby_inspect(text)
            )));
        }
        if !allowed.contains(&key.as_str()) {
            return Err(BuildError::Invalid(format!(
                "{kind} parameter {} is not supported (allowed: {})",
                ruby_inspect(&key),
                allowed.join(", ")
            )));
        }
        let value = value.unwrap_or_default().trim();
        if value.is_empty() {
            return Err(BuildError::Invalid(format!(
                "{kind} parameter {} has an empty value",
                ruby_inspect(&key)
            )));
        }
        // Ruby Hash semantics: a duplicate key keeps its original
        // position and takes the latest value.
        match memo.iter_mut().find(|(existing, _)| *existing == key) {
            Some((_, existing)) => *existing = value.to_string(),
            None => memo.push((key, value.to_string())),
        }
    }
    Ok(memo)
}

/// Builds a Polymer from grammar captures (the reference's
/// `PolymerBuilder`): `key=value` params over the authorable parameter
/// set, and a body that is either one repeat-unit fragment (parsed as
/// AsciiChem) or a `block[Name](n=Count){...}` list joined by the
/// adduct ` . ` connective at brace depth 0.
fn build_polymer(value: &Value) -> Result<Node> {
    let (name, params_raw, body) = match construct_captures(value) {
        Some(hash) => (
            strip_value(hash.get("polymer_name")),
            strip_value(hash.get("polymer_params")),
            strip_value(hash.get("polymer_body")),
        ),
        None => (None, None, None),
    };
    let params = parse_named_params(params_raw.as_deref(), "polymer", &POLYMER_PARAM_ORDER)?;
    let blocks = parse_polymer_blocks(body.as_deref())?;
    Ok(Node::Polymer(Polymer {
        name,
        params,
        blocks,
    }))
}

fn parse_polymer_blocks(body: Option<&str>) -> Result<Vec<PolymerBlock>> {
    let Some(body) = body else {
        return Err(BuildError::Invalid(
            "polymer body is required: give a repeat unit or block[...] list".into(),
        ));
    };
    let body = body.trim();
    if body.starts_with("block") {
        let mut blocks = Vec::new();
        for part in split_polymer_blocks(body)? {
            blocks.push(parse_polymer_block(&part)?);
        }
        return Ok(blocks);
    }
    Ok(vec![PolymerBlock {
        name: None,
        count: None,
        nodes: repeat_unit_nodes(body)?,
    }])
}

/// Splits the block list on the ` . ` connective only at brace depth 0,
/// so a repeat unit's own braces never split a block.
fn split_polymer_blocks(body: &str) -> Result<Vec<String>> {
    const SEPARATOR: &str = " . ";
    let mut parts = Vec::new();
    let mut depth: i64 = 0;
    let mut start = 0usize;
    let mut index = 0usize;
    let bytes = body.as_bytes();
    while index < bytes.len() {
        match bytes[index] {
            b'{' => depth += 1,
            b'}' => depth -= 1,
            _ => {
                if depth == 0 && bytes[index..].starts_with(SEPARATOR.as_bytes()) {
                    parts.push(body[start..index].trim().to_string());
                    index += SEPARATOR.len();
                    start = index;
                    continue;
                }
            }
        }
        index += 1;
    }
    parts.push(body[start..].trim().to_string());
    if parts.iter().any(|part| part.is_empty()) {
        return Err(BuildError::Invalid(
            "polymer block list has an empty block".into(),
        ));
    }
    Ok(parts)
}

/// One `block[NAME](n=COUNT){REPEAT UNIT}` entry: the reference's
/// `BLOCK_PATTERN = \Ablock(?:\[([^\]]*)\])?(?:\(([^)]*)\))?\{(.*)\}\z/m`.
fn parse_polymer_block(part: &str) -> Result<PolymerBlock> {
    let malformed = || {
        BuildError::Invalid(format!(
            "malformed polymer block {} (expected block[NAME](n=COUNT){{REPEAT UNIT}})",
            ruby_inspect(part)
        ))
    };
    let Some(mut rest) = part.strip_prefix("block") else {
        return Err(malformed());
    };
    let mut name: Option<&str> = None;
    if let Some(after) = rest.strip_prefix('[') {
        let Some(close) = after.find(']') else {
            return Err(malformed());
        };
        name = Some(&after[..close]);
        rest = &after[close + 1..];
    }
    let mut params: Option<&str> = None;
    if let Some(after) = rest.strip_prefix('(') {
        let Some(close) = after.find(')') else {
            return Err(malformed());
        };
        params = Some(&after[..close]);
        rest = &after[close + 1..];
    }
    let Some(after) = rest.strip_prefix('{') else {
        return Err(malformed());
    };
    let Some(body) = after.strip_suffix('}') else {
        return Err(malformed());
    };
    Ok(PolymerBlock {
        name: strip_value_str(name),
        count: parse_block_count(params)?,
        nodes: repeat_unit_nodes(body.trim())?,
    })
}

/// `strip_value` over a plain `&str` (empty/whitespace reads as
/// absent).
fn strip_value_str(value: Option<&str>) -> Option<String> {
    let value = value?.trim();
    (!value.is_empty()).then(|| value.to_string())
}

/// Block params: only `n=<count>` is supported (the linter validates
/// the count value); any other key is rejected. A pair without `=`
/// carries a nil value; `k=` keeps the empty string (the reference's
/// `parse_params`).
fn parse_block_count(params: Option<&str>) -> Result<Option<String>> {
    let Some(params) = strip_value_str(params) else {
        return Ok(None);
    };
    let mut count: Option<String> = None;
    for pair in params.split(',') {
        let (key, value) = match pair.trim().split_once('=') {
            Some((key, value)) => (key.trim(), Some(value.trim())),
            None => (pair.trim(), None),
        };
        if key.is_empty() {
            continue;
        }
        if key != "n" {
            return Err(BuildError::Invalid(format!(
                "polymer block parameter {} is not supported (allowed: n)",
                ruby_inspect(key)
            )));
        }
        match value {
            None | Some("") => {
                return Err(BuildError::Invalid(
                    "polymer block parameter \"n\" has no value".into(),
                ))
            }
            Some(value) => count = Some(value.to_string()),
        }
    }
    Ok(count)
}

/// The repeat-unit fragment of a polymer block, re-parsed through the
/// full formula grammar (runs on the CURRENT stack — the deep-stack
/// worker is single-threaded, so routing the inner parse through
/// [`crate::parse_nodes`] from a worker-driven build would deadlock).
fn repeat_unit_nodes(body: &str) -> Result<Vec<Node>> {
    if body.is_empty() {
        return Err(BuildError::Invalid("polymer repeat unit is empty".into()));
    }
    crate::parse_nodes_direct(body).map_err(|error| BuildError::Invalid(error.message))
}

fn peptide_body_required() -> BuildError {
    BuildError::Invalid("peptide body is required: give a residue sequence".into())
}

/// Builds a Peptide from grammar captures (the reference's
/// `PeptideBuilder`): parameters `direction` (N->C default, or C->N),
/// `N` and `C` terminal caps; the body is a `-`-separated residue
/// sequence with prefix (`D-Ala`, `Ac-Ala`) and suffix (`Ala-NH2`)
/// modifications.
fn build_peptide(value: &Value) -> Result<Node> {
    let (name, params_raw, body) = match construct_captures(value) {
        Some(hash) => (
            strip_value(hash.get("peptide_name")),
            strip_value(hash.get("peptide_params")),
            strip_value(hash.get("peptide_body")),
        ),
        None => (None, None, None),
    };
    let params = parse_named_params(params_raw.as_deref(), "peptide", &["direction", "N", "C"])?;
    let direction = param_value(&params, "direction")
        .unwrap_or(PEPTIDE_DEFAULT_DIRECTION)
        .to_string();
    if !PEPTIDE_DIRECTIONS.contains(&direction.as_str()) {
        return Err(BuildError::Invalid(format!(
            "peptide direction {} is not supported (allowed: {})",
            ruby_inspect(&direction),
            PEPTIDE_DIRECTIONS.join(", ")
        )));
    }
    let residues = parse_peptide_residues(body.as_deref())?;
    Ok(Node::Peptide(Peptide {
        name,
        direction,
        n_cap: param_value(&params, "N").map(str::to_string),
        c_cap: param_value(&params, "C").map(str::to_string),
        residues,
    }))
}

fn parse_peptide_residues(body: Option<&str>) -> Result<Vec<PeptideResidue>> {
    let Some(body) = body else {
        return Err(peptide_body_required());
    };
    let mut tokens: Vec<&str> = Vec::new();
    for (index, raw) in body.split('-').enumerate() {
        let token = raw.trim();
        if token.is_empty() {
            return Err(BuildError::Invalid(format!(
                "peptide sequence has an empty residue token (position {})",
                index + 1
            )));
        }
        tokens.push(token);
    }
    let mut residues: Vec<PeptideResidue> = Vec::new();
    let mut pending_prefix: Option<String> = None;
    for (index, token) in tokens.iter().enumerate() {
        let next_token = tokens.get(index + 1).copied();
        pending_prefix = consume_peptide_token(token, next_token, &mut residues, pending_prefix)?;
    }
    if let Some(prefix) = pending_prefix {
        return Err(BuildError::Invalid(format!(
            "peptide residue modifier {} has no residue",
            ruby_inspect(&prefix)
        )));
    }
    if residues.is_empty() {
        return Err(BuildError::Invalid("peptide sequence is empty".into()));
    }
    Ok(residues)
}

/// A residue token's canonical three-letter code: a three-letter code
/// as authored, or a one-letter code mapped through
/// [`PEPTIDE_ONE_LETTER_CODES`]. `D` and `L` double as prefix
/// modifiers, so they are resolved in [`consume_peptide_token`] before
/// reaching this lookup.
fn peptide_residue_code(token: &str) -> Option<&'static str> {
    if PEPTIDE_RESIDUE_CODES.contains(&token) {
        return PEPTIDE_RESIDUE_CODES
            .iter()
            .find(|code| **code == token)
            .copied();
    }
    PEPTIDE_ONE_LETTER_CODES
        .iter()
        .find(|(one, _)| *one == token)
        .map(|(_, code)| *code)
}

/// One-letter `D` and `L` are both amino-acid codes (Asp, Leu) and
/// prefix modifiers. A modifier reading wins only when the next token
/// is a three-letter residue token (`D-Ala`) or another prefix
/// modifier (`D-Ac-Ala`), preserving the existing modifier syntax;
/// before a one-letter residue token (or at the end) the token is the
/// one-letter residue, so one-letter sequences may use D and L freely
/// (`D-A-G` is Asp-Ala-Gly).
fn prefix_modifier_token(token: &str, next_token: Option<&str>) -> bool {
    if !PEPTIDE_PREFIX_MODIFIERS.contains(&token) {
        return false;
    }
    let is_one_letter = PEPTIDE_ONE_LETTER_CODES
        .iter()
        .any(|(one, _)| *one == token);
    if !is_one_letter {
        return true;
    }
    match next_token {
        Some(next) => {
            PEPTIDE_RESIDUE_CODES.contains(&next) || PEPTIDE_PREFIX_MODIFIERS.contains(&next)
        }
        None => false,
    }
}

fn unknown_peptide_residue(token: &str) -> BuildError {
    let modifiers: Vec<&str> = PEPTIDE_PREFIX_MODIFIERS
        .iter()
        .chain(PEPTIDE_SUFFIX_MODIFIERS.iter())
        .copied()
        .collect();
    BuildError::Invalid(format!(
        "unknown peptide residue {} (expected a three-letter IUPAC code such as Ala, Gly, Ser, \
         a one-letter code such as A, G, S, or a modifier {})",
        ruby_inspect(token),
        modifiers.join(", ")
    ))
}

fn consume_peptide_token(
    token: &str,
    next_token: Option<&str>,
    residues: &mut Vec<PeptideResidue>,
    pending_prefix: Option<String>,
) -> Result<Option<String>> {
    if let Some(prefix) = pending_prefix {
        if let Some(code) = peptide_residue_code(token) {
            residues.push(PeptideResidue {
                code: code.to_string(),
                modification: Some(prefix),
            });
            return Ok(None);
        }
        if PEPTIDE_PREFIX_MODIFIERS.contains(&token) {
            return Err(BuildError::Invalid(format!(
                "peptide residue modifier {} has no residue before {}",
                ruby_inspect(&prefix),
                ruby_inspect(token)
            )));
        }
        if PEPTIDE_SUFFIX_MODIFIERS.contains(&token) {
            attach_peptide_suffix(residues, token)?;
            return Ok(Some(prefix));
        }
        return Err(unknown_peptide_residue(token));
    }
    if prefix_modifier_token(token, next_token) {
        return Ok(Some(token.to_string()));
    }
    if let Some(code) = peptide_residue_code(token) {
        residues.push(PeptideResidue {
            code: code.to_string(),
            modification: None,
        });
        return Ok(None);
    }
    if PEPTIDE_SUFFIX_MODIFIERS.contains(&token) {
        attach_peptide_suffix(residues, token)?;
        return Ok(None);
    }
    Err(unknown_peptide_residue(token))
}

fn attach_peptide_suffix(residues: &mut [PeptideResidue], token: &str) -> Result<()> {
    let Some(previous) = residues.last_mut() else {
        return Err(BuildError::Invalid(format!(
            "peptide suffix modifier {} has no preceding residue",
            ruby_inspect(token)
        )));
    };
    if let Some(existing) = &previous.modification {
        return Err(BuildError::Invalid(format!(
            "peptide residue {} already carries modification {}; cannot also attach suffix {}",
            previous.code,
            ruby_inspect(existing),
            ruby_inspect(token)
        )));
    }
    previous.modification = Some(token.to_string());
    Ok(())
}

/// Builds a NucleicAcid from grammar captures (the reference's
/// `NucleicBuilder`): parameters `direction` (5->3 default, or 3->5),
/// `N` and `C` terminal caps; the body is a `-`-separated base
/// sequence with `C(m6A)` modifications. The alphabet kind (DNA or
/// RNA) comes from the name when it declares one, else from the bases.
fn build_nucleic(value: &Value) -> Result<Node> {
    let (name, params_raw, body) = match construct_captures(value) {
        Some(hash) => (
            strip_value(hash.get("nucleic_name")),
            strip_value(hash.get("nucleic_params")),
            strip_value(hash.get("nucleic_body")),
        ),
        None => (None, None, None),
    };
    let params = parse_named_params(params_raw.as_deref(), "nucleic", &["direction", "N", "C"])?;
    let direction = param_value(&params, "direction")
        .unwrap_or(NUCLEIC_DEFAULT_DIRECTION)
        .to_string();
    if !NUCLEIC_DIRECTIONS.contains(&direction.as_str()) {
        return Err(BuildError::Invalid(format!(
            "nucleic direction {} is not supported (allowed: {})",
            ruby_inspect(&direction),
            NUCLEIC_DIRECTIONS.join(", ")
        )));
    }
    let bases = parse_nucleic_bases(body.as_deref())?;
    let codes: Vec<String> = bases.iter().map(|base| base.code.clone()).collect();
    let kind = NucleicAcid::infer_kind(name.as_deref(), &codes);
    validate_nucleic_bases(&bases, &kind, name.as_deref())?;
    Ok(Node::NucleicAcid(NucleicAcid {
        name,
        kind,
        direction,
        n_cap: param_value(&params, "N").map(str::to_string),
        c_cap: param_value(&params, "C").map(str::to_string),
        bases,
    }))
}

fn parse_nucleic_bases(body: Option<&str>) -> Result<Vec<NucleicBase>> {
    let Some(body) = body else {
        return Err(BuildError::Invalid(
            "nucleic body is required: give a base sequence".into(),
        ));
    };
    let mut bases = Vec::new();
    for (index, raw) in body.split('-').enumerate() {
        bases.push(parse_nucleic_base(raw.trim(), index)?);
    }
    if bases.is_empty() {
        return Err(BuildError::Invalid("nucleic acid sequence is empty".into()));
    }
    Ok(bases)
}

/// One base token: `TOKEN_PATTERN = \A([ACGTU])(?:\(([^()]+)\))?\z`
/// with the modification trimmed (whitespace-only reads as absent).
fn parse_nucleic_base(token: &str, index: usize) -> Result<NucleicBase> {
    if token.is_empty() {
        return Err(BuildError::Invalid(format!(
            "nucleic acid sequence has an empty base token (position {})",
            index + 1
        )));
    }
    let invalid = || {
        BuildError::Invalid(format!(
            "invalid nucleic acid base token {} (expected A, C, G, T or U, optionally with a modification such as C(m6A))",
            ruby_inspect(token)
        ))
    };
    let mut chars = token.chars();
    let Some(code) = chars.next() else {
        return Err(invalid());
    };
    if !matches!(code, 'A' | 'C' | 'G' | 'T' | 'U') {
        return Err(invalid());
    }
    let rest: String = chars.collect();
    let modification = if rest.is_empty() {
        None
    } else {
        let Some(inner) = rest
            .strip_prefix('(')
            .and_then(|inner| inner.strip_suffix(')'))
        else {
            return Err(invalid());
        };
        if inner.is_empty() || inner.contains('(') || inner.contains(')') {
            return Err(invalid());
        }
        let trimmed = inner.trim();
        (!trimmed.is_empty()).then(|| trimmed.to_string())
    };
    Ok(NucleicBase {
        code: code.to_string(),
        modification,
    })
}

fn validate_nucleic_bases(bases: &[NucleicBase], kind: &str, name: Option<&str>) -> Result<()> {
    for base in bases {
        if NucleicAcid::base_allowed(kind, &base.code) {
            continue;
        }
        let allowed = nucleic_bases(kind).unwrap_or(&[]).join(", ");
        let label = match name {
            Some(name) => format!("nucleic[{name}]"),
            None => "nucleic".to_string(),
        };
        if Some(base.code.as_str()) == nucleic_other_base(kind) {
            return Err(BuildError::Invalid(format!(
                "{label} does not accept base {} (mixed alphabets: {kind} accepts {allowed})",
                base.code
            )));
        }
        return Err(BuildError::Invalid(format!(
            "{label} has invalid base {} (allowed: {allowed})",
            ruby_inspect(&base.code)
        )));
    }
    Ok(())
}

#[cfg(test)]
mod structure_reference_tests {
    use crate::model::Node;
    use crate::parse_nodes;

    #[test]
    fn the_reference_ingests_the_molecule() {
        let nodes = parse_nodes(r#"@smiles("c1cc[nH]c1")"#).expect("parses");
        assert_eq!(nodes.len(), 1);
        match nodes.first() {
            Some(Node::Molecule(mol)) => {
                let elements: Vec<&str> = mol
                    .nodes
                    .iter()
                    .filter_map(|n| match n {
                        Node::Atom(atom) => Some(atom.element.as_str()),
                        _ => None,
                    })
                    .collect();
                assert_eq!(elements, ["C", "C", "C", "N", "C"]);
            }
            other => panic!("not a molecule: {other:?}"),
        }
    }

    #[test]
    fn the_reference_rejects_other_sources() {
        // The grammar hard-codes the smiles word: @molfile rejects at
        // parse time (the parsanol engine's refusal), never reaching
        // the build layer's guidance.
        assert!(parse_nodes(r#"@molfile("CCO")"#).is_err());
    }

    #[test]
    fn the_reference_rejects_dot_components() {
        let error = parse_nodes(r#"@smiles("CC.O")"#).expect_err("rejects");
        assert!(
            error.message.contains("one connected structure"),
            "{}",
            error.message
        );
    }

    #[test]
    fn the_attached_form_stays_the_identifier_annotation() {
        let nodes = parse_nodes(r#"H_2O @smiles("CCO")"#).expect("parses");
        match nodes.first() {
            Some(Node::Molecule(mol)) => {
                assert!(
                    mol.identifiers.iter().any(|id| id.convention == "smiles"),
                    "the attached smiles rides the identifiers: {:?}",
                    mol.identifiers
                );
            }
            other => panic!("not a molecule: {other:?}"),
        }
    }
}
