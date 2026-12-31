//! Quantitative tools on the semantic model (asciichem-ruby#352): the
//! Rust mirror of `AsciiChem::Quantities`.
//!
//! ```ignore
//! let nodes = asciichem::parse_nodes("C_3H_8 + O_2 -> CO_2 + H_2O")?;
//! let balanced = asciichem::quantities::balance(&nodes)?;
//! let result = asciichem::quantities::mass(&nodes)?;
//! let states = asciichem::quantities::oxidation(&nodes)?;
//! ```
//!
//! Every entry point takes the parsed document (`&[Node]`) — the Rust
//! crate's formula representation — and failures are
//! [`QuantitiesError`].
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use crate::linter::periodic_table;
use crate::model::{Atom, Group, Molecule, Node};

/// A quantitative-tool failure: unbalanceable reaction, missing data,
/// fractional or ambiguous oxidation states.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QuantitiesError {
    pub message: String,
}

impl QuantitiesError {
    fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }
}

impl fmt::Display for QuantitiesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for QuantitiesError {}

// -- composition ---------------------------------------------------------

/// The composition of a formula or species: element counts, isotope
/// counts per element, and the overall formal charge.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct CompositionResult {
    pub elements: BTreeMap<String, i64>,
    pub isotopes: BTreeMap<String, BTreeMap<String, i64>>,
    pub charge: i64,
}

/// The composition of one species (a reaction term): the species' own
/// stoichiometric coefficient is NOT applied — it is the unknown the
/// balancer solves for. Coefficients of nested molecules, adduct
/// components and group multiplicities are applied.
pub fn species_composition(node: &Node) -> Result<CompositionResult, QuantitiesError> {
    let mut result = CompositionResult::default();
    walk(node, &mut result, 1, true)?;
    Ok(result)
}

/// The composition of a whole formula: every stoichiometric
/// coefficient is applied (`2H_2O` counts two waters; the `5` of
/// `CuSO4 . 5H2O` counts five).
pub fn formula_composition(nodes: &[Node]) -> Result<CompositionResult, QuantitiesError> {
    let mut result = CompositionResult::default();
    for node in nodes {
        walk(node, &mut result, 1, false)?;
    }
    Ok(result)
}

fn walk(
    node: &Node,
    acc: &mut CompositionResult,
    mult: i64,
    top: bool,
) -> Result<(), QuantitiesError> {
    match node {
        Node::Molecule(molecule) => walk_molecule(molecule, acc, mult, top),
        Node::Group(group) => {
            let group_mult = group_multiplier(group);
            for child in &group.nodes {
                walk(child, acc, mult * group_mult, false)?;
            }
            Ok(())
        }
        Node::Adduct(adduct) => {
            for component in &adduct.components {
                walk_molecule(component, acc, mult, false)?;
            }
            Ok(())
        }
        Node::Atom(atom) => walk_atom(atom, acc, mult),
        Node::Electron(electron) => {
            let coefficient = if top {
                1
            } else {
                electron.stoichiometric_coefficient() as i64
            };
            acc.charge += electron.charge_value() * mult * coefficient;
            Ok(())
        }
        Node::Cell(_) => Err(QuantitiesError::new(
            "cannot compose Cell: unsupported node kind",
        )),
        Node::Bond(_) | Node::EmbeddedMath(_) | Node::Text(_) | Node::ElectronConfiguration(_) => {
            Ok(())
        }
        other => Err(QuantitiesError::new(format!(
            "cannot compose {}: unsupported node kind",
            node_kind_name(other)
        ))),
    }
}

fn walk_molecule(
    molecule: &Molecule,
    acc: &mut CompositionResult,
    mult: i64,
    top: bool,
) -> Result<(), QuantitiesError> {
    let coefficient = if top {
        1
    } else {
        molecule.stoichiometric_coefficient() as i64
    };
    for child in &molecule.nodes {
        walk(child, acc, mult * coefficient, false)?;
    }
    Ok(())
}

fn walk_atom(atom: &Atom, acc: &mut CompositionResult, mult: i64) -> Result<(), QuantitiesError> {
    let count = subscript_count(atom)?;
    let total = if count == 0 { 1 } else { count } * mult;
    *acc.elements.entry(atom.element.clone()).or_insert(0) += total;
    let by_isotope = acc.isotopes.entry(atom.element.clone()).or_default();
    *by_isotope
        .entry(atom.isotope.clone().unwrap_or_default())
        .or_insert(0) += total;
    // A formal charge on an atom is the species charge as authored
    // (`SO_4^2-` carries 2- on the O atom) — not multiplied by the
    // atom's subscript count.
    acc.charge += charge_value(atom.charge.as_deref())? * mult;
    Ok(())
}

fn subscript_count(atom: &Atom) -> Result<i64, QuantitiesError> {
    let Some(raw) = atom.subscript.as_deref() else {
        return Ok(1);
    };
    let digits = raw.strip_prefix('{').unwrap_or(raw);
    let digits = digits.strip_suffix('}').unwrap_or(digits);
    if !digits.is_empty() && digits.bytes().all(|byte| byte.is_ascii_digit()) {
        if let Ok(value) = digits.parse::<i64>() {
            return Ok(value);
        }
    }
    Err(QuantitiesError::new(format!(
        "cannot compose variable-subscript atom {}",
        atom.element
    )))
}

fn group_multiplier(group: &Group) -> i64 {
    let Some(raw) = group.multiplicity.as_deref() else {
        return 1;
    };
    if !raw.is_empty() && raw.bytes().all(|byte| byte.is_ascii_digit()) {
        match raw.parse::<i64>() {
            Ok(value) if value > 0 => return value,
            _ => {}
        }
    }
    1
}

/// Integer formal charge from a canonical charge string ("2+", "+",
/// "-", "3-", and the legacy prefix forms "+2", "-1").
fn charge_value(charge: Option<&str>) -> Result<i64, QuantitiesError> {
    let Some(charge) = charge else {
        return Ok(0);
    };
    if charge.is_empty() {
        return Ok(0);
    }
    if !charge.is_ascii() {
        return Err(QuantitiesError::new(format!(
            "unrecognised charge {charge:?}"
        )));
    }
    let digits =
        |text: &str| -> bool { !text.is_empty() && text.bytes().all(|byte| byte.is_ascii_digit()) };
    let last = &charge[charge.len() - 1..];
    let prefix = &charge[..charge.len() - 1];
    if (last == "+" || last == "-") && digits(prefix) {
        let value = prefix.parse::<i64>().unwrap_or(0);
        return Ok(if last == "+" { value } else { -value });
    }
    let first = &charge[..1];
    let rest = &charge[1..];
    if (first == "+" || first == "-") && digits(rest) {
        let value = rest.parse::<i64>().unwrap_or(0);
        return Ok(if first == "+" { value } else { -value });
    }
    if charge == "+" || charge == "-" {
        return Ok(if charge == "+" { 1 } else { -1 });
    }
    Err(QuantitiesError::new(format!(
        "unrecognised charge {charge:?}"
    )))
}

fn node_kind_name(node: &Node) -> &'static str {
    match node {
        Node::Atom(_) => "Atom",
        Node::Bond(_) => "Bond",
        Node::Group(_) => "Group",
        Node::Molecule(_) => "Molecule",
        Node::Adduct(_) => "Adduct",
        Node::Electron(_) => "Electron",
        Node::Cell(_) => "Cell",
        Node::Reaction(_) => "Reaction",
        Node::ReactionCascade(_) => "ReactionCascade",
        Node::ElectronConfiguration(_) => "ElectronConfiguration",
        Node::Mechanism(_) => "Mechanism",
        Node::Crystal(_) => "Crystal",
        Node::Spectrum(_) => "Spectrum",
        Node::Calculation(_) => "Calculation",
        Node::ZMatrix(_) => "ZMatrix",
        Node::Polymer(_) => "Polymer",
        Node::Peptide(_) => "Peptide",
        Node::NucleicAcid(_) => "NucleicAcid",
        Node::EmbeddedMath(_) => "EmbeddedMath",
        Node::Text(_) => "Text",
    }
}

// -- exact rational arithmetic for the balancer --------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rat {
    num: i128,
    den: i128,
}

fn gcd_i128(a: i128, b: i128) -> i128 {
    let mut x = a.abs();
    let mut y = b.abs();
    while y != 0 {
        let remainder = x % y;
        x = y;
        y = remainder;
    }
    x
}

fn lcm_i128(a: i128, b: i128) -> i128 {
    if a == 0 || b == 0 {
        0
    } else {
        (a / gcd_i128(a, b)) * b
    }
}

impl Rat {
    fn new(num: i128, den: i128) -> Self {
        debug_assert!(den != 0);
        if num == 0 {
            return Rat { num: 0, den: 1 };
        }
        let sign = if den < 0 { -1 } else { 1 };
        let gcd = gcd_i128(num, den);
        Rat {
            num: sign * num / gcd,
            den: sign * den / gcd,
        }
    }

    fn is_zero(self) -> bool {
        self.num == 0
    }

    fn neg(self) -> Rat {
        Rat {
            num: -self.num,
            den: self.den,
        }
    }

    fn mul(self, other: Rat) -> Rat {
        Rat::new(self.num * other.num, self.den * other.den)
    }

    fn div(self, other: Rat) -> Rat {
        Rat::new(self.num * other.den, self.den * other.num)
    }

    fn sub(self, other: Rat) -> Rat {
        Rat::new(
            self.num * other.den - other.num * self.den,
            self.den * other.den,
        )
    }
}

// -- balancer ------------------------------------------------------------

/// Solves the smallest positive integer stoichiometric coefficients
/// over element and charge conservation by exact rational Gaussian
/// elimination; returns the balanced document (a coefficient of 1 is
/// omitted).
pub fn balance(nodes: &[Node]) -> Result<Vec<Node>, QuantitiesError> {
    let Some(index) = nodes
        .iter()
        .position(|node| matches!(node, Node::Reaction(_)))
    else {
        return Err(QuantitiesError::new(
            "cannot balance: the input is not a reaction (expected ->)",
        ));
    };
    let reaction = match &nodes[index] {
        Node::Reaction(reaction) => reaction,
        _ => unreachable!("index points at a reaction"),
    };
    let reactant_count = reaction.reactants.len();
    let species: Vec<&Node> = reaction
        .reactants
        .iter()
        .chain(reaction.products.iter())
        .collect();
    let coefficients = solve(&species, reactant_count)?;
    let mut balanced = reaction.clone();
    for (position, node) in balanced
        .reactants
        .iter_mut()
        .chain(balanced.products.iter_mut())
        .enumerate()
    {
        let coefficient = coefficients[position];
        if coefficient > 1 && !matches!(node, Node::Molecule(_) | Node::Electron(_)) {
            return Err(QuantitiesError::new(
                "cannot balance: only molecules can carry a coefficient",
            ));
        }
        match node {
            Node::Molecule(molecule) => {
                molecule.coefficient = if coefficient > 1 {
                    Some(coefficient.to_string())
                } else {
                    None
                };
            }
            Node::Electron(electron) => {
                electron.coefficient = if coefficient > 1 {
                    Some(coefficient.to_string())
                } else {
                    None
                };
            }
            _ => {}
        }
    }
    let mut result = nodes.to_vec();
    result[index] = Node::Reaction(balanced);
    Ok(result)
}

fn solve(species: &[&Node], reactant_count: usize) -> Result<Vec<i64>, QuantitiesError> {
    let compositions: Vec<CompositionResult> = species
        .iter()
        .map(|node| species_composition(node))
        .collect::<Result<_, _>>()?;
    let rows = constraint_rows(&compositions, reactant_count);
    let basis = nullspace(&rows, species.len());
    if basis.is_empty() {
        return Err(QuantitiesError::new(format!(
            "cannot balance: no combination of these {} species conserves every element and charge",
            species.len()
        )));
    }
    if basis.len() > 1 {
        return Err(QuantitiesError::new(format!(
            "cannot balance: underdetermined — {} independent balances exist",
            basis.len()
        )));
    }
    positive_integers(&basis[0], species)
}

/// One row per element (sorted) plus the charge row when any species
/// is charged. Reactants are positive columns, products negative.
fn constraint_rows(compositions: &[CompositionResult], reactant_count: usize) -> Vec<Vec<i128>> {
    let elements: BTreeSet<&String> = compositions
        .iter()
        .flat_map(|composition| composition.elements.keys())
        .collect();
    let signs: Vec<i128> = (0..compositions.len())
        .map(|index| if index < reactant_count { 1 } else { -1 })
        .collect();
    let mut rows: Vec<Vec<i128>> = elements
        .into_iter()
        .map(|element| {
            compositions
                .iter()
                .enumerate()
                .map(|(index, composition)| {
                    i128::from(composition.elements.get(element).copied().unwrap_or(0))
                        * signs[index]
                })
                .collect()
        })
        .collect();
    if compositions
        .iter()
        .any(|composition| composition.charge != 0)
    {
        rows.push(
            compositions
                .iter()
                .enumerate()
                .map(|(index, composition)| i128::from(composition.charge) * signs[index])
                .collect(),
        );
    }
    rows
}

fn nullspace(rows: &[Vec<i128>], ncols: usize) -> Vec<Vec<Rat>> {
    let mut matrix: Vec<Vec<Rat>> = rows
        .iter()
        .map(|row| row.iter().map(|&value| Rat::new(value, 1)).collect())
        .collect();
    let pivot_cols = row_reduce(&mut matrix, ncols);
    let mut basis = Vec::new();
    for free in 0..ncols {
        if pivot_cols.contains(&free) {
            continue;
        }
        let mut vector = vec![Rat::new(0, 1); ncols];
        vector[free] = Rat::new(1, 1);
        for (row, &col) in pivot_cols.iter().enumerate() {
            vector[col] = matrix[row][free].neg();
        }
        basis.push(vector);
    }
    basis
}

fn row_reduce(matrix: &mut [Vec<Rat>], ncols: usize) -> Vec<usize> {
    let mut pivot_cols = Vec::new();
    let mut row = 0usize;
    for col in 0..ncols {
        let Some(pivot) = (row..matrix.len()).find(|&r| !matrix[r][col].is_zero()) else {
            continue;
        };
        matrix.swap(row, pivot);
        let divisor = matrix[row][col];
        let pivot_row: Vec<Rat> = matrix[row].iter().map(|value| value.div(divisor)).collect();
        matrix[row] = pivot_row;
        for r in 0..matrix.len() {
            if r == row || matrix[r][col].is_zero() {
                continue;
            }
            let factor = matrix[r][col];
            let reduced: Vec<Rat> = matrix[r]
                .iter()
                .enumerate()
                .map(|(c, value)| value.sub(matrix[row][c].mul(factor)))
                .collect();
            matrix[r] = reduced;
        }
        pivot_cols.push(col);
        row += 1;
        if row == matrix.len() {
            break;
        }
    }
    pivot_cols
}

fn positive_integers(vector: &[Rat], species: &[&Node]) -> Result<Vec<i64>, QuantitiesError> {
    let mut integers = to_integers(vector);
    if integers.iter().all(|&value| value <= 0) {
        integers = integers.iter().map(|value| value.abs()).collect();
    }
    if !integers.iter().all(|&value| value > 0) {
        let names: Vec<String> = integers
            .iter()
            .enumerate()
            .filter(|(_, value)| **value <= 0)
            .map(|(index, _)| species[index].to_string())
            .collect();
        return Err(QuantitiesError::new(format!(
            "cannot balance: no positive integer solution ({})",
            names.join(", ")
        )));
    }
    let divisor = integers
        .iter()
        .fold(0i128, |accumulator, &value| gcd_i128(accumulator, value));
    Ok(integers
        .iter()
        .map(|&value| (value / divisor) as i64)
        .collect())
}

fn to_integers(vector: &[Rat]) -> Vec<i128> {
    let mut denominator = 1i128;
    for value in vector {
        denominator = lcm_i128(denominator, value.den);
    }
    vector
        .iter()
        .map(|value| value.num * (denominator / value.den))
        .collect()
}

// -- mass ----------------------------------------------------------------

const MOLAR_DECIMALS: i32 = 4;
const EXACT_DECIMALS: i32 = 6;
const FRACTION_DECIMALS: i32 = 6;

/// One Hill-order composition row with its mass fraction (`None` when
/// the element has no mass data).
#[derive(Debug, Clone, PartialEq)]
pub struct CompositionRow {
    pub element: String,
    pub count: i64,
    pub mass_fraction: Option<f64>,
}

/// Molar mass (standard atomic weights), exact mass (monoisotopic,
/// isotope-aware), and the Hill-order composition.
#[derive(Debug, Clone, PartialEq)]
pub struct MassResult {
    pub formula: String,
    pub molar_mass: Option<f64>,
    pub exact_mass: Option<f64>,
    pub composition: Vec<CompositionRow>,
}

/// Molar mass and exact mass with the element composition in Hill
/// order.
pub fn mass(nodes: &[Node]) -> Result<MassResult, QuantitiesError> {
    if nodes
        .iter()
        .any(|node| matches!(node, Node::Reaction(_) | Node::ReactionCascade(_)))
    {
        return Err(QuantitiesError::new("mass needs a formula, not a reaction"));
    }
    let composition = formula_composition(nodes)?;
    if composition.elements.is_empty() {
        return Err(QuantitiesError::new("mass needs a chemical formula"));
    }
    let molar = molar_mass(&composition.elements);
    let exact = exact_mass(&composition.isotopes);
    Ok(MassResult {
        formula: nodes
            .iter()
            .map(Node::to_string)
            .collect::<Vec<_>>()
            .join(" "),
        molar_mass: molar.map(|value| round_to(value, MOLAR_DECIMALS)),
        exact_mass: exact.map(|value| round_to(value, EXACT_DECIMALS)),
        composition: composition_rows(&composition.elements, molar),
    })
}

fn molar_mass(elements: &BTreeMap<String, i64>) -> Option<f64> {
    let mut total = 0.0;
    for (element, count) in elements {
        total += periodic_table::atomic_mass(element)? * *count as f64;
    }
    Some(total)
}

fn exact_mass(isotopes: &BTreeMap<String, BTreeMap<String, i64>>) -> Option<f64> {
    let mut total = 0.0;
    for (element, by_isotope) in isotopes {
        for (isotope, count) in by_isotope {
            total += isotope_mass(element, isotope)? * *count as f64;
        }
    }
    Some(total)
}

/// A labelled isotope uses its nuclide mass (an isotope outside the
/// table falls back to its nominal mass number); an unlabelled atom
/// uses the element's most abundant (monoisotopic) mass.
fn isotope_mass(element: &str, isotope: &str) -> Option<f64> {
    if isotope.is_empty() {
        return periodic_table::monoisotopic_mass(element);
    }
    Some(match periodic_table::nuclide_mass(element, isotope) {
        Some(mass) => mass,
        None => isotope.parse::<f64>().unwrap_or(0.0),
    })
}

fn composition_rows(elements: &BTreeMap<String, i64>, molar: Option<f64>) -> Vec<CompositionRow> {
    hill_order(elements)
        .into_iter()
        .map(|(element, count)| {
            let weight = periodic_table::atomic_mass(&element);
            let fraction = match (weight, molar) {
                (Some(weight), Some(molar)) if molar > 0.0 => {
                    Some(round_to(weight * count as f64 / molar, FRACTION_DECIMALS))
                }
                _ => None,
            };
            CompositionRow {
                element,
                count,
                mass_fraction: fraction,
            }
        })
        .collect()
}

/// Hill order: with carbon — C, then H, then the rest alphabetically;
/// without carbon — everything alphabetically.
fn hill_order(elements: &BTreeMap<String, i64>) -> Vec<(String, i64)> {
    let present: Vec<(String, i64)> = elements
        .iter()
        .filter(|(_, count)| **count != 0)
        .map(|(element, count)| (element.clone(), *count))
        .collect();
    if !present.iter().any(|(element, _)| element == "C") {
        return present;
    }
    let mut ordered = Vec::with_capacity(present.len());
    ordered.push(("C".to_string(), elements.get("C").copied().unwrap_or(0)));
    if let Some(count) = elements.get("H") {
        if *count != 0 {
            ordered.push(("H".to_string(), *count));
        }
    }
    for (element, count) in present {
        if element != "C" && element != "H" {
            ordered.push((element, count));
        }
    }
    ordered
}

fn round_to(value: f64, digits: i32) -> f64 {
    let factor = 10f64.powi(digits);
    (value * factor).round() / factor
}

/// Human line: `H_2O: 18.015 g/mol (exact 18.0106)`.
pub fn format_mass(result: &MassResult) -> String {
    let molar = match result.molar_mass {
        Some(value) => format!("{value:.3}"),
        None => "unknown".to_string(),
    };
    let mut line = format!("{}: {} g/mol", result.formula, molar);
    if let Some(exact) = result.exact_mass {
        line.push_str(&format!(" (exact {exact:.4})"));
    }
    line
}

// -- oxidation states ----------------------------------------------------

/// Elements with a single standard oxidation state in common compounds.
const FIXED: &[(&str, i64)] = &[
    ("F", -1),
    ("Li", 1),
    ("Na", 1),
    ("K", 1),
    ("Rb", 1),
    ("Cs", 1),
    ("Be", 2),
    ("Mg", 2),
    ("Ca", 2),
    ("Sr", 2),
    ("Ba", 2),
    ("Al", 3),
    ("Sc", 3),
    ("Zn", 2),
    ("Ag", 1),
];
const METALS: &[&str] = &[
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba", "Al", "Sc", "Ti", "V", "Cr", "Mn",
    "Fe", "Co", "Ni", "Cu", "Zn", "Ag", "Sn", "Pb", "Bi", "U",
];
const NONMETALS: &[&str] = &[
    "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "As", "Se", "Br", "I",
];
const HALOGENS: &[&str] = &["Cl", "Br", "I"];
/// Partners that make oxygen a variable element (peroxides and
/// superoxides: H2O2, Na2O2, KO2) — transition-metal oxoanions keep
/// the standard O = -2.
const ALKALI_LIKE: &[&str] = &[
    "H", "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
];
/// Candidate states for elements solved by charge conservation when
/// more than one element type is unassigned (bounded search; no
/// guessing — zero or multiple hits raise).
const CANDIDATES: &[(&str, &[i64])] = &[
    ("S", &[-2, 0, 2, 4, 6]),
    ("N", &[-3, 0, 1, 2, 3, 4, 5]),
    ("P", &[-3, 0, 3, 5]),
    ("Cl", &[-1, 1, 3, 5, 7]),
    ("Br", &[-1, 1, 3, 5, 7]),
    ("I", &[-1, 1, 3, 5, 7]),
    ("C", &[-4, -3, -2, -1, 0, 1, 2, 3, 4]),
    ("Fe", &[2, 3]),
    ("Cu", &[1, 2]),
    ("Mn", &[2, 3, 4, 6, 7]),
    ("Cr", &[2, 3, 6]),
    ("O", &[-2, -1, 1, 2]),
];

/// One authored atom (0-based index in atom order) with its assigned
/// oxidation state.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OxidationAtom {
    pub index: usize,
    pub element: String,
    pub oxidation_state: i64,
}

/// The oxidation state per element in Hill order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OxidationElement {
    pub element: String,
    pub oxidation_state: i64,
}

/// Oxidation states per atom and per element.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OxidationResult {
    pub formula: String,
    pub atoms: Vec<OxidationAtom>,
    pub by_element: Vec<OxidationElement>,
}

/// Assigns oxidation states from standard rules (F, alkali and
/// alkaline-earth metals, Zn/Ag/Sc/Al, H, O, halogens) and charge
/// conservation; a single unassigned element is solved exactly, several
/// are searched over bounded candidate states. A fractional state or an
/// ambiguous assignment raises explicitly instead of guessing.
pub fn oxidation(nodes: &[Node]) -> Result<OxidationResult, QuantitiesError> {
    if nodes
        .iter()
        .any(|node| matches!(node, Node::Reaction(_) | Node::ReactionCascade(_)))
    {
        return Err(QuantitiesError::new(
            "oxidation needs a formula, not a reaction",
        ));
    }
    let composition = formula_composition(nodes)?;
    let elements: BTreeMap<String, i64> = composition
        .elements
        .into_iter()
        .filter(|(_, count)| *count != 0)
        .collect();
    if elements.is_empty() {
        return Err(QuantitiesError::new("oxidation needs a chemical formula"));
    }
    let states = assign_oxidation(&elements, composition.charge)?;
    let by_element = hill_order(&elements)
        .into_iter()
        .map(|(element, _)| {
            let oxidation_state = states[&element];
            OxidationElement {
                element,
                oxidation_state,
            }
        })
        .collect();
    let mut collected = Vec::new();
    for node in nodes {
        walk_atoms(node, &mut collected);
    }
    let atoms = collected
        .into_iter()
        .enumerate()
        .map(|(index, atom)| {
            let oxidation_state = states[&atom.element];
            OxidationAtom {
                index,
                element: atom.element.clone(),
                oxidation_state,
            }
        })
        .collect();
    Ok(OxidationResult {
        formula: nodes
            .iter()
            .map(Node::to_string)
            .collect::<Vec<_>>()
            .join(" "),
        atoms,
        by_element,
    })
}

fn assign_oxidation(
    elements: &BTreeMap<String, i64>,
    charge: i64,
) -> Result<BTreeMap<String, i64>, QuantitiesError> {
    if elements.len() == 1 && charge == 0 {
        return Ok(elements
            .keys()
            .map(|element| (element.clone(), 0))
            .collect());
    }
    let mut states: BTreeMap<String, i64> = BTreeMap::new();
    for (element, state) in FIXED {
        if elements.contains_key(*element) {
            states.insert((*element).to_string(), *state);
        }
    }
    assign_hydrogen(elements, &mut states);
    assign_oxygen(elements, &mut states);
    assign_halogens(elements, &mut states);
    solve_remaining(elements, charge, &mut states)?;
    Ok(states)
}

fn assign_hydrogen(elements: &BTreeMap<String, i64>, states: &mut BTreeMap<String, i64>) {
    if !elements.contains_key("H") || states.contains_key("H") {
        return;
    }
    let partners: Vec<&String> = elements.keys().filter(|element| *element != "H").collect();
    if partners.is_empty() {
        states.insert("H".to_string(), 0);
    } else if partners
        .iter()
        .any(|partner| NONMETALS.contains(&partner.as_str()))
    {
        states.insert("H".to_string(), 1);
    } else if partners
        .iter()
        .all(|partner| METALS.contains(&partner.as_str()))
    {
        states.insert("H".to_string(), -1);
    }
    // Otherwise hydrogen stays unassigned for charge conservation.
}

/// Oxygen is -2 except where F or peroxide/superoxide chemistry makes
/// it a variable element — then charge conservation decides (H2O2 ->
/// -1, OF2 -> +2, HOF -> 0).
fn assign_oxygen(elements: &BTreeMap<String, i64>, states: &mut BTreeMap<String, i64>) {
    if !elements.contains_key("O") || states.contains_key("O") {
        return;
    }
    if elements.contains_key("F") {
        return;
    }
    if oxygen_variable(elements) {
        return;
    }
    states.insert("O".to_string(), -2);
}

fn oxygen_variable(elements: &BTreeMap<String, i64>) -> bool {
    if elements.get("O").copied().unwrap_or(0) < 2 {
        return false;
    }
    let others: Vec<&String> = elements.keys().filter(|element| *element != "O").collect();
    others.is_empty()
        || others
            .iter()
            .all(|element| ALKALI_LIKE.contains(&element.as_str()))
}

fn assign_halogens(elements: &BTreeMap<String, i64>, states: &mut BTreeMap<String, i64>) {
    if elements.contains_key("O") || elements.contains_key("F") {
        return;
    }
    for element in HALOGENS {
        if elements.contains_key(*element) && !states.contains_key(*element) {
            states.insert((*element).to_string(), -1);
        }
    }
}

fn solve_remaining(
    elements: &BTreeMap<String, i64>,
    charge: i64,
    states: &mut BTreeMap<String, i64>,
) -> Result<(), QuantitiesError> {
    let known: i64 = states
        .iter()
        .map(|(element, state)| state * elements.get(element).copied().unwrap_or(0))
        .sum();
    let remaining = charge - known;
    let unknown: Vec<String> = elements
        .keys()
        .filter(|element| !states.contains_key(*element))
        .cloned()
        .collect();
    if unknown.is_empty() {
        if remaining != 0 {
            return Err(QuantitiesError::new(format!(
                "cannot assign oxidation states: the assigned states sum to {known}, not the overall charge {charge}"
            )));
        }
        return Ok(());
    }
    if unknown.len() == 1 {
        solve_single(&unknown[0], elements, remaining, states)
    } else {
        solve_multiple(&unknown, elements, remaining, states)
    }
}

fn solve_single(
    element: &str,
    elements: &BTreeMap<String, i64>,
    remaining: i64,
    states: &mut BTreeMap<String, i64>,
) -> Result<(), QuantitiesError> {
    let count = elements.get(element).copied().unwrap_or(1);
    if remaining % count != 0 {
        return Err(QuantitiesError::new(format!(
            "cannot assign oxidation states: {element} would need the fractional state {}",
            fraction_text(remaining, count)
        )));
    }
    states.insert(element.to_string(), remaining / count);
    Ok(())
}

fn fraction_text(numerator: i64, denominator: i64) -> String {
    let gcd = gcd_i128(i128::from(numerator), i128::from(denominator));
    let num = i128::from(numerator) / gcd;
    let den = i128::from(denominator) / gcd;
    if den == 1 {
        num.to_string()
    } else {
        format!("{num}/{den}")
    }
}

fn solve_multiple(
    unknown: &[String],
    elements: &BTreeMap<String, i64>,
    remaining: i64,
    states: &mut BTreeMap<String, i64>,
) -> Result<(), QuantitiesError> {
    let mut candidate_lists: Vec<&[i64]> = Vec::new();
    for element in unknown {
        let Some((_, list)) = CANDIDATES.iter().find(|(key, _)| key == element) else {
            return Err(QuantitiesError::new(format!(
                "cannot assign oxidation states: no candidate states for {element}"
            )));
        };
        candidate_lists.push(list);
    }
    let mut combos: Vec<Vec<i64>> = vec![Vec::new()];
    for list in &candidate_lists {
        let mut next = Vec::new();
        for prefix in &combos {
            for &state in *list {
                let mut combo = prefix.clone();
                combo.push(state);
                next.push(combo);
            }
        }
        combos = next;
    }
    let solutions: Vec<Vec<i64>> = combos
        .into_iter()
        .filter(|combo| {
            combo
                .iter()
                .enumerate()
                .map(|(index, state)| state * elements.get(&unknown[index]).copied().unwrap_or(0))
                .sum::<i64>()
                == remaining
        })
        .collect();
    if solutions.is_empty() {
        return Err(QuantitiesError::new(format!(
            "cannot assign oxidation states: no consistent assignment for {}",
            unknown.join(", ")
        )));
    }
    if solutions.len() > 1 {
        return Err(QuantitiesError::new(format!(
            "cannot assign oxidation states: ambiguous assignment for {}",
            unknown.join(", ")
        )));
    }
    for (element, state) in unknown.iter().zip(solutions[0].iter()) {
        states.insert(element.clone(), *state);
    }
    Ok(())
}

fn walk_atoms<'a>(node: &'a Node, atoms: &mut Vec<&'a Atom>) {
    match node {
        Node::Molecule(molecule) => {
            for child in &molecule.nodes {
                walk_atoms(child, atoms);
            }
        }
        Node::Group(group) => {
            for child in &group.nodes {
                walk_atoms(child, atoms);
            }
        }
        Node::Adduct(adduct) => {
            for component in &adduct.components {
                for child in &component.nodes {
                    walk_atoms(child, atoms);
                }
            }
        }
        Node::Atom(atom) => atoms.push(atom),
        _ => {}
    }
}

/// Human line: `H_2SO_4: H +1, O -2, S +6`.
pub fn format_oxidation(result: &OxidationResult) -> String {
    let parts: Vec<String> = result
        .by_element
        .iter()
        .map(|row| {
            let sign = if row.oxidation_state > 0 { "+" } else { "" };
            format!("{} {sign}{}", row.element, row.oxidation_state)
        })
        .collect();
    format!("{}: {}", result.formula, parts.join(", "))
}
