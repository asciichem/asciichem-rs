//! The canonical wire form — the Rust mirror of the shared
//! asciichem-model v1 schemas and the reference `WireAdapter`.
//! (De)serialisation goes through serde's derive (camelCase wire
//! keys, `type` tags, empty collections omitted); this module only
//! routes between the model subset and the wire types, field for
//! field, exactly as the reference adapter does.

use serde::{Deserialize, Serialize};

use crate::model::{self, Node};

// Each wire type carries its `type` discriminator as a real field
// (the Rust mirror of the Ruby wire classes' `wire_type`); a
// single-variant marker enum makes the value constant in both
// directions.

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FormulaTag {
    #[serde(rename = "formula")]
    Formula,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MoleculeTag {
    #[serde(rename = "molecule")]
    Molecule,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum GroupTag {
    #[serde(rename = "group")]
    Group,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AtomTag {
    #[serde(rename = "atom")]
    Atom,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum BondTag {
    #[serde(rename = "bond")]
    Bond,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum IdentifierTag {
    #[serde(rename = "identifier")]
    Identifier,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum NameTag {
    #[serde(rename = "name")]
    Name,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ReactionTag {
    #[serde(rename = "reaction")]
    Reaction,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ReactionCascadeTag {
    #[serde(rename = "reaction-cascade")]
    ReactionCascade,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ElectronConfigurationTag {
    #[serde(rename = "electron-configuration")]
    ElectronConfiguration,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum EmbeddedMathTag {
    #[serde(rename = "embedded-math")]
    EmbeddedMath,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum TextTag {
    #[serde(rename = "text")]
    Text,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MechanismTag {
    #[serde(rename = "mechanism")]
    Mechanism,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CrystalTag {
    #[serde(rename = "crystal")]
    Crystal,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpectrumTag {
    #[serde(rename = "spectrum")]
    Spectrum,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CalculationTag {
    #[serde(rename = "calculation")]
    Calculation,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ZMatrixTag {
    #[serde(rename = "zmatrix")]
    ZMatrix,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PolymerTag {
    #[serde(rename = "polymer")]
    Polymer,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PeptideTag {
    #[serde(rename = "peptide")]
    Peptide,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum NucleicAcidTag {
    #[serde(rename = "nucleic-acid")]
    NucleicAcid,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ElectronTag {
    #[serde(rename = "electron")]
    Electron,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CellTag {
    #[serde(rename = "cell")]
    Cell,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum WireNode {
    Formula(Formula),
    Adduct(Adduct),
    Electron(Electron),
    Cell(Cell),
    Molecule(Molecule),
    Group(Group),
    Atom(Atom),
    Bond(Bond),
    Identifier(Identifier),
    Name(Name),
    Reaction(Reaction),
    ReactionCascade(ReactionCascade),
    ElectronConfiguration(ElectronConfiguration),
    EmbeddedMath(EmbeddedMath),
    Text(Text),
    Mechanism(Mechanism),
    Crystal(Crystal),
    Spectrum(Spectrum),
    Calculation(Calculation),
    ZMatrix(ZMatrix),
    Polymer(Polymer),
    Peptide(Peptide),
    NucleicAcid(NucleicAcid),
}

impl WireNode {
    pub fn type_name(&self) -> &'static str {
        match self {
            WireNode::Formula(_) => "formula",
            WireNode::Adduct(_) => "adduct",
            WireNode::Electron(_) => "electron",
            WireNode::Cell(_) => "cell",
            WireNode::Molecule(_) => "molecule",
            WireNode::Group(_) => "group",
            WireNode::Atom(_) => "atom",
            WireNode::Bond(_) => "bond",
            WireNode::Identifier(_) => "identifier",
            WireNode::Name(_) => "name",
            WireNode::Reaction(_) => "reaction",
            WireNode::ReactionCascade(_) => "reaction-cascade",
            WireNode::ElectronConfiguration(_) => "electron-configuration",
            WireNode::EmbeddedMath(_) => "embedded-math",
            WireNode::Text(_) => "text",
            WireNode::Mechanism(_) => "mechanism",
            WireNode::Crystal(_) => "crystal",
            WireNode::Spectrum(_) => "spectrum",
            WireNode::Calculation(_) => "calculation",
            WireNode::ZMatrix(_) => "zmatrix",
            WireNode::Polymer(_) => "polymer",
            WireNode::Peptide(_) => "peptide",
            WireNode::NucleicAcid(_) => "nucleic-acid",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Formula {
    #[serde(rename = "type")]
    pub tag: FormulaTag,
    pub nodes: Vec<WireNode>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Adduct {
    #[serde(rename = "type")]
    pub tag: AdductTag,
    pub components: Vec<WireNode>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AdductTag {
    #[serde(rename = "adduct")]
    Adduct,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Electron {
    #[serde(rename = "type")]
    pub tag: ElectronTag,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coefficient: Option<String>,
    pub charge: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Cell {
    #[serde(rename = "type")]
    pub tag: CellTag,
    pub left: Vec<Molecule>,
    pub right: Vec<Molecule>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Molecule {
    #[serde(rename = "type")]
    pub tag: MoleculeTag,
    pub nodes: Vec<WireNode>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coefficient: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stereo: Option<String>,
    /// The molecule-level state mark (model v0.7.0): "precipitate"
    /// or "gas".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub state: Option<String>,
    /// The molecule-level phase (model v0.11.0): "aqueous", "liquid",
    /// "solid", or "gas".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub identifiers: Vec<Identifier>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Group {
    #[serde(rename = "type")]
    pub tag: GroupTag,
    pub nodes: Vec<WireNode>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub multiplicity: Option<String>,
    pub bracket: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Atom {
    #[serde(rename = "type")]
    pub tag: AtomTag,
    pub element: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub isotope: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub atomic_number: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub charge: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub subscript: Option<String>,
    #[serde(rename = "oxidationState", skip_serializing_if = "Option::is_none")]
    pub oxidation_state: Option<String>,
    #[serde(rename = "lonePairs", skip_serializing_if = "Option::is_none")]
    pub lone_pairs: Option<u32>,
    #[serde(rename = "radicalElectrons", skip_serializing_if = "Option::is_none")]
    pub radical_electrons: Option<u32>,
    #[serde(rename = "ringClosures", skip_serializing_if = "Option::is_none")]
    pub ring_closures: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub aromatic: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hydrogens: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chirality: Option<String>,
    #[serde(rename = "atomMap", skip_serializing_if = "Option::is_none")]
    pub atom_map: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Bond {
    #[serde(rename = "type")]
    pub tag: BondTag,
    pub kind: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub direction: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Identifier {
    #[serde(rename = "type")]
    pub tag: IdentifierTag,
    pub value: String,
    pub convention: String,
    #[serde(rename = "dictRef", skip_serializing_if = "Option::is_none")]
    pub dict_ref: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Name {
    #[serde(rename = "type")]
    pub tag: NameTag,
    pub content: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub convention: Option<String>,
    #[serde(rename = "dictRef", skip_serializing_if = "Option::is_none")]
    pub dict_ref: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Reaction {
    #[serde(rename = "type")]
    pub tag: ReactionTag,
    pub reactants: Vec<WireNode>,
    pub products: Vec<WireNode>,
    pub arrow: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conditions: Option<Conditions>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Conditions {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub above: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub below: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReactionCascade {
    #[serde(rename = "type")]
    pub tag: ReactionCascadeTag,
    pub steps: Vec<Reaction>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OrbitalOccupancy {
    pub orbital: String,
    pub occupancy: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ElectronConfiguration {
    #[serde(rename = "type")]
    pub tag: ElectronConfigurationTag,
    pub orbitals: Vec<OrbitalOccupancy>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EmbeddedMath {
    #[serde(rename = "type")]
    pub tag: EmbeddedMathTag,
    pub source: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Text {
    #[serde(rename = "type")]
    pub tag: TextTag,
    pub content: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MechanismFlow {
    pub source: String,
    pub target: String,
    /// Atom-map references (#351): the map number when the endpoint
    /// is `:N` (the canonical source/target text stays `:N`).
    #[serde(rename = "sourceAtomMap", skip_serializing_if = "Option::is_none")]
    pub source_map: Option<String>,
    #[serde(rename = "targetAtomMap", skip_serializing_if = "Option::is_none")]
    pub target_map: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MechanismStep {
    pub label: String,
    pub reaction: Reaction,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub flows: Vec<MechanismFlow>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Mechanism {
    #[serde(rename = "type")]
    pub tag: MechanismTag,
    pub steps: Vec<MechanismStep>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectators: Vec<Molecule>,
}

/// The cell parameters carry NUMBERS on the wire (the shared v1
/// crystal schema's `type: number`) — the model keeps the authored
/// strings and the routing casts.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Crystal {
    #[serde(rename = "type")]
    pub tag: CrystalTag,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub a: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub b: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub c: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub alpha: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub beta: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gamma: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spacegroup: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub atoms: Vec<Atom>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpectrumPeak {
    pub position: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub intensity: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub multiplicity: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub assignment: Option<String>,
}

/// The acquisition parameters are the schema's string map; the
/// ordered JSON map (the crate builds `serde_json` with
/// `preserve_order`) keeps the authored order the model's pair list
/// carries.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Spectrum {
    #[serde(rename = "type")]
    pub tag: SpectrumTag,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub technique: Option<String>,
    #[serde(default, skip_serializing_if = "serde_json::Map::is_empty")]
    pub params: serde_json::Map<String, serde_json::Value>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub peaks: Vec<SpectrumPeak>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalculationProperty {
    pub title: String,
    pub value: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub units: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Calculation {
    #[serde(rename = "type")]
    pub tag: CalculationTag,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub basis: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub properties: Vec<CalculationProperty>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ZRow {
    pub atom: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ref1: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub distance: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ref2: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angle: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ref3: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dihedral: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ZMatrix {
    #[serde(rename = "type")]
    pub tag: ZMatrixTag,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub rows: Vec<ZRow>,
}

/// One repeat-unit block of a polymer wire node: the authored
/// optional name and block count, and the repeat-unit fragment nodes.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PolymerBlock {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub count: Option<String>,
    #[serde(default)]
    pub nodes: Vec<WireNode>,
}

/// The v1 polymer wire node: `{type:"polymer", name?, params?,
/// blocks:[{name?, count?, nodes:[...]}]}`. `params` keeps the authored
/// key order (the ordered JSON map); an empty map is omitted per the
/// schema's optional `params`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Polymer {
    #[serde(rename = "type")]
    pub tag: PolymerTag,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "serde_json::Map::is_empty")]
    pub params: serde_json::Map<String, serde_json::Value>,
    #[serde(default)]
    pub blocks: Vec<PolymerBlock>,
}

/// One peptide residue: the three-letter IUPAC code and the optional
/// modification prefix/suffix.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PeptideResidue {
    pub code: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub modification: Option<String>,
}

/// The v1 peptide wire node: `{type:"peptide", name?, direction, N?,
/// C?, residues:[{code, modification?}]}`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Peptide {
    #[serde(rename = "type")]
    pub tag: PeptideTag,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub direction: Option<String>,
    #[serde(rename = "N", default, skip_serializing_if = "Option::is_none")]
    pub n_cap: Option<String>,
    #[serde(rename = "C", default, skip_serializing_if = "Option::is_none")]
    pub c_cap: Option<String>,
    #[serde(default)]
    pub residues: Vec<PeptideResidue>,
}

/// One nucleic-acid base: the one-letter code and the optional
/// modified-nucleoside modifier.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NucleicBase {
    pub code: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub modification: Option<String>,
}

/// The v1 nucleic-acid wire node: `{type:"nucleic-acid", name?, kind,
/// direction, N?, C?, bases:[{code, modification?}]}`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NucleicAcid {
    #[serde(rename = "type")]
    pub tag: NucleicAcidTag,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub direction: Option<String>,
    #[serde(rename = "N", default, skip_serializing_if = "Option::is_none")]
    pub n_cap: Option<String>,
    #[serde(rename = "C", default, skip_serializing_if = "Option::is_none")]
    pub c_cap: Option<String>,
    #[serde(default)]
    pub bases: Vec<NucleicBase>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum WireError {
    Unsupported(String),
    Malformed(String),
}

impl std::fmt::Display for WireError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            WireError::Unsupported(what) => write!(f, "no wire form: {what}"),
            WireError::Malformed(what) => write!(f, "malformed wire node: {what}"),
        }
    }
}

impl std::error::Error for WireError {}

type Result<T> = std::result::Result<T, WireError>;

// -- model -> wire --------------------------------------------------

pub fn formula_to_wire(nodes: &[Node]) -> Result<WireNode> {
    Ok(WireNode::Formula(Formula {
        tag: FormulaTag::Formula,
        nodes: nodes.iter().map(node_to_wire).collect::<Result<Vec<_>>>()?,
    }))
}

fn node_to_wire(node: &Node) -> Result<WireNode> {
    Ok(match node {
        Node::Adduct(adduct) => WireNode::Adduct(Adduct {
            tag: AdductTag::Adduct,
            components: adduct
                .components
                .iter()
                .map(|component| node_to_wire(&Node::Molecule(component.clone())))
                .collect::<Result<Vec<_>>>()?,
        }),
        Node::Electron(electron) => WireNode::Electron(Electron {
            tag: ElectronTag::Electron,
            coefficient: electron.coefficient.clone(),
            charge: electron.charge.clone(),
        }),
        Node::Cell(cell) => WireNode::Cell(Cell {
            tag: CellTag::Cell,
            left: cell.left.species.iter().map(molecule_to_wire).collect(),
            right: cell.right.species.iter().map(molecule_to_wire).collect(),
        }),
        Node::Molecule(mol) => WireNode::Molecule(molecule_to_wire(mol)),
        Node::Group(group) => WireNode::Group(Group {
            tag: GroupTag::Group,
            nodes: group
                .nodes
                .iter()
                .map(node_to_wire)
                .collect::<Result<Vec<_>>>()?,
            multiplicity: group.multiplicity.clone(),
            bracket: group.bracket.clone(),
        }),
        Node::Atom(atom) => WireNode::Atom(atom_to_wire(atom)),
        Node::Bond(bond) => WireNode::Bond(Bond {
            tag: BondTag::Bond,
            kind: bond.kind.clone(),
            direction: bond.direction.clone(),
        }),
        Node::Reaction(reaction) => WireNode::Reaction(reaction_to_wire(reaction)),
        Node::ReactionCascade(cascade) => WireNode::ReactionCascade(ReactionCascade {
            tag: ReactionCascadeTag::ReactionCascade,
            steps: cascade.steps.iter().map(reaction_to_wire).collect(),
        }),
        Node::ElectronConfiguration(ec) => WireNode::ElectronConfiguration(ElectronConfiguration {
            tag: ElectronConfigurationTag::ElectronConfiguration,
            orbitals: ec
                .orbitals
                .iter()
                .map(|(orbital, occupancy)| OrbitalOccupancy {
                    orbital: orbital.clone(),
                    occupancy: occupancy.clone(),
                })
                .collect(),
        }),
        Node::EmbeddedMath(source) => WireNode::EmbeddedMath(EmbeddedMath {
            tag: EmbeddedMathTag::EmbeddedMath,
            source: source.clone(),
        }),
        Node::Text(content) => WireNode::Text(Text {
            tag: TextTag::Text,
            content: content.clone(),
        }),
        Node::Mechanism(mech) => WireNode::Mechanism(mechanism_to_wire(mech)?),
        Node::Crystal(crystal) => WireNode::Crystal(crystal_to_wire(crystal)?),
        Node::Spectrum(spectrum) => WireNode::Spectrum(spectrum_to_wire(spectrum)),
        Node::Calculation(calc) => WireNode::Calculation(calculation_to_wire(calc)),
        Node::ZMatrix(zmatrix) => WireNode::ZMatrix(zmatrix_to_wire(zmatrix)),
        Node::Polymer(polymer) => WireNode::Polymer(polymer_to_wire(polymer)?),
        Node::Peptide(peptide) => WireNode::Peptide(peptide_to_wire(peptide)),
        Node::NucleicAcid(node) => WireNode::NucleicAcid(nucleic_acid_to_wire(node)),
    })
}

fn atom_to_wire(atom: &model::Atom) -> Atom {
    Atom {
        tag: AtomTag::Atom,
        element: atom.element.clone(),
        isotope: atom.isotope.clone(),
        atomic_number: atom.atomic_number.clone(),
        charge: atom.charge.clone(),
        subscript: atom.subscript.clone(),
        oxidation_state: atom.oxidation_state.clone(),
        lone_pairs: atom.lone_pairs,
        radical_electrons: atom.radical_electrons,
        ring_closures: atom.ring_closures.clone(),
        aromatic: atom.aromatic,
        hydrogens: atom.hydrogens,
        chirality: atom.chirality.clone(),
        atom_map: atom.atom_map.clone(),
    }
}

// The cell parameters cast the model's authored strings to the wire's
// numbers (the reference adapter hands them to the `:float` wire
// attributes, which cast the same way); a non-numeric capture is a
// malformed record, not a silent null.
fn crystal_to_wire(crystal: &model::Crystal) -> Result<Crystal> {
    let cell = |value: &Option<String>| -> Result<Option<f64>> {
        match value {
            None => Ok(None),
            Some(text) => text.trim().parse::<f64>().map(Some).map_err(|_| {
                WireError::Malformed(format!("crystal cell param {text:?} is not a number"))
            }),
        }
    };
    Ok(Crystal {
        tag: CrystalTag::Crystal,
        name: crystal.name.clone(),
        a: cell(&crystal.a)?,
        b: cell(&crystal.b)?,
        c: cell(&crystal.c)?,
        alpha: cell(&crystal.alpha)?,
        beta: cell(&crystal.beta)?,
        gamma: cell(&crystal.gamma)?,
        spacegroup: crystal.spacegroup.clone(),
        atoms: crystal.atoms.iter().map(atom_to_wire).collect(),
    })
}

fn spectrum_to_wire(spectrum: &model::Spectrum) -> Spectrum {
    let mut params = serde_json::Map::new();
    for (key, value) in &spectrum.params {
        params.insert(key.clone(), serde_json::Value::String(value.clone()));
    }
    Spectrum {
        tag: SpectrumTag::Spectrum,
        technique: spectrum.technique.clone(),
        params,
        peaks: spectrum
            .peaks
            .iter()
            .map(|peak| SpectrumPeak {
                position: peak.position.clone().unwrap_or_default(),
                intensity: peak.intensity.clone(),
                multiplicity: peak.multiplicity.clone(),
                assignment: peak.assignment.clone(),
            })
            .collect(),
    }
}

fn calculation_to_wire(calc: &model::Calculation) -> Calculation {
    Calculation {
        tag: CalculationTag::Calculation,
        method: calc.method.clone(),
        basis: calc.basis.clone(),
        properties: calc
            .properties
            .iter()
            .map(|property| CalculationProperty {
                title: property.title.clone(),
                value: property.value.clone(),
                units: property.units.clone(),
            })
            .collect(),
    }
}

fn zmatrix_to_wire(zmatrix: &model::ZMatrix) -> ZMatrix {
    ZMatrix {
        tag: ZMatrixTag::ZMatrix,
        rows: zmatrix
            .rows
            .iter()
            .map(|row| ZRow {
                atom: row.atom.clone(),
                ref1: row.ref1.clone(),
                distance: row.distance.clone(),
                ref2: row.ref2.clone(),
                angle: row.angle.clone(),
                ref3: row.ref3.clone(),
                dihedral: row.dihedral.clone(),
            })
            .collect(),
    }
}

fn molecule_to_wire(mol: &model::Molecule) -> Molecule {
    Molecule {
        tag: MoleculeTag::Molecule,
        nodes: mol
            .nodes
            .iter()
            .map(|node| node_to_wire(node).expect("molecule children are wire-expressible"))
            .collect(),
        coefficient: mol.coefficient.clone(),
        stereo: mol.stereo.clone(),
        state: mol.state.clone(),
        phase: mol.phase.clone(),
        identifiers: mol
            .identifiers
            .iter()
            .map(|id| Identifier {
                tag: IdentifierTag::Identifier,
                value: id.value.clone(),
                convention: id.convention.clone(),
                dict_ref: None,
            })
            .collect(),
    }
}

fn reaction_to_wire(reaction: &model::Reaction) -> Reaction {
    fn side_terms(nodes: &[Node]) -> Vec<WireNode> {
        nodes
            .iter()
            .map(|node| node_to_wire(node).expect("reaction terms are wire-expressible"))
            .collect()
    }
    Reaction {
        tag: ReactionTag::Reaction,
        reactants: side_terms(&reaction.reactants),
        products: side_terms(&reaction.products),
        arrow: reaction.arrow.clone(),
        conditions: reaction.conditions.as_ref().map(|conds| Conditions {
            above: conds.above.clone(),
            below: conds.below.clone(),
        }),
    }
}

// A mechanism step's reaction is TEXT in the model but a typed node
// on the wire, so the same grammar parses it here — exactly like the
// reference adapter. A cascade step has no wire form and says so.
fn mechanism_to_wire(mech: &model::Mechanism) -> Result<Mechanism> {
    let mut steps = Vec::new();
    for step in &mech.steps {
        steps.push(MechanismStep {
            label: step.label.clone(),
            reaction: mechanism_reaction_to_wire(&step.reaction)?,
            flows: step
                .flows
                .iter()
                .map(|flow| MechanismFlow {
                    source: flow.source.clone(),
                    target: flow.target.clone(),
                    source_map: flow.source_map.clone(),
                    target_map: flow.target_map.clone(),
                })
                .collect(),
        });
    }
    let mut spectators = Vec::new();
    for text in &mech.spectators {
        spectators.push(mechanism_spectator_to_wire(text)?);
    }
    Ok(Mechanism {
        tag: MechanismTag::Mechanism,
        steps,
        spectators,
    })
}

// A mechanism step's reaction is TEXT in the model but a typed node
// on the wire, so the same grammar parses it here — exactly like the
// reference adapter. A cascade step has no wire form and says so.
fn mechanism_reaction_to_wire(text: &str) -> Result<Reaction> {
    let nodes = crate::parse_nodes(text).map_err(|error| {
        WireError::Unsupported(format!(
            "mechanism step is not a reaction: {text:?} ({error})"
        ))
    })?;
    match nodes.first() {
        Some(Node::Reaction(reaction)) => Ok(reaction_to_wire(reaction)),
        Some(Node::ReactionCascade(_)) => Err(WireError::Unsupported(format!(
            "mechanism step cascades have no wire form: {text:?}"
        ))),
        _ => Err(WireError::Unsupported(format!(
            "mechanism step is not a reaction: {text:?}"
        ))),
    }
}

fn mechanism_spectator_to_wire(text: &str) -> Result<Molecule> {
    let nodes = crate::parse_nodes(text).map_err(|error| {
        WireError::Unsupported(format!(
            "mechanism spectator is not valid AsciiChem: {text:?} ({error})"
        ))
    })?;
    match nodes.first() {
        Some(Node::Molecule(mol)) => Ok(molecule_to_wire(mol)),
        _ => Err(WireError::Unsupported(format!(
            "mechanism spectator is not a molecule: {text:?}"
        ))),
    }
}

// -- wire -> model ----------------------------------------------------

pub fn node_from_wire(wire: &WireNode) -> Result<Node> {
    Ok(match wire {
        // Formula is the wire root type only — the model has no
        // nested-formula node.
        WireNode::Formula(_) => {
            return Err(WireError::Malformed(
                "formula node outside the wire root".into(),
            ))
        }
        WireNode::Adduct(adduct) => Node::Adduct(model::Adduct {
            components: adduct
                .components
                .iter()
                .map(|component| match node_from_wire(component) {
                    Ok(Node::Molecule(mol)) => Ok(mol),
                    Ok(other) => Err(WireError::Malformed(format!(
                        "adduct component is not a molecule: {other:?}"
                    ))),
                    Err(error) => Err(error),
                })
                .collect::<Result<Vec<_>>>()?,
        }),
        WireNode::Electron(electron) => Node::Electron(model::Electron {
            coefficient: electron.coefficient.clone(),
            charge: electron.charge.clone(),
        }),
        WireNode::Cell(cell) => Node::Cell(model::Cell {
            left: model::HalfCell {
                species: cell
                    .left
                    .iter()
                    .map(molecule_from_wire)
                    .collect::<Result<Vec<_>>>()?,
            },
            right: model::HalfCell {
                species: cell
                    .right
                    .iter()
                    .map(molecule_from_wire)
                    .collect::<Result<Vec<_>>>()?,
            },
        }),
        WireNode::Molecule(mol) => Node::Molecule(molecule_from_wire(mol)?),
        WireNode::Group(group) => Node::Group(model::Group {
            nodes: group
                .nodes
                .iter()
                .map(node_from_wire)
                .collect::<Result<Vec<_>>>()?,
            multiplicity: group.multiplicity.clone(),
            bracket: group.bracket.clone(),
        }),
        WireNode::Atom(atom) => Node::Atom(model::Atom {
            element: atom.element.clone(),
            isotope: atom.isotope.clone(),
            atomic_number: atom.atomic_number.clone(),
            subscript: atom.subscript.clone(),
            superscript: None,
            charge: atom.charge.clone(),
            oxidation_state: atom.oxidation_state.clone(),
            lone_pairs: atom.lone_pairs,
            radical_electrons: atom.radical_electrons,
            ring_closures: atom.ring_closures.clone(),
            aromatic: atom.aromatic,
            hydrogens: atom.hydrogens,
            chirality: atom.chirality.clone(),
            atom_map: atom.atom_map.clone(),
            atom_title: None,
            // Coordinates are model-only render data; the wire form
            // carries none.
            x2: None,
            y2: None,
            z2: None,
            x_fract: None,
            y_fract: None,
            z_fract: None,
            // The ligand order is parse-side convention state, not
            // wire state — the decoded atom keeps the identity
            // convention.
            ligand_order: None,
        }),
        WireNode::Bond(bond) => Node::Bond(model::Bond {
            kind: bond.kind.clone(),
            direction: bond.direction.clone(),
        }),
        // Identifiers ride on molecules in both the model and the
        // v1 schema; a standalone identifier node has no model form.
        WireNode::Identifier(_) | WireNode::Name(_) => {
            return Err(WireError::Unsupported(
                "standalone identifier/name nodes (they ride on molecules)".into(),
            ))
        }
        WireNode::Reaction(reaction) => Node::Reaction(reaction_from_wire(reaction)?),
        WireNode::ReactionCascade(cascade) => Node::ReactionCascade(model::ReactionCascade {
            steps: cascade
                .steps
                .iter()
                .map(reaction_from_wire)
                .collect::<Result<Vec<_>>>()?,
        }),
        WireNode::ElectronConfiguration(ec) => {
            Node::ElectronConfiguration(model::ElectronConfiguration {
                orbitals: ec
                    .orbitals
                    .iter()
                    .map(|orb| (orb.orbital.clone(), orb.occupancy.clone()))
                    .collect(),
            })
        }
        WireNode::EmbeddedMath(math) => Node::EmbeddedMath(math.source.clone()),
        WireNode::Text(text) => Node::Text(text.content.clone()),
        WireNode::Mechanism(mech) => Node::Mechanism(mechanism_from_wire(mech)?),
        WireNode::Crystal(crystal) => Node::Crystal(model::Crystal {
            name: crystal.name.clone(),
            // The wire's numbers render back through the plain float
            // text (90 → "90", 5.64 → "5.64").
            a: crystal.a.map(|value| value.to_string()),
            b: crystal.b.map(|value| value.to_string()),
            c: crystal.c.map(|value| value.to_string()),
            alpha: crystal.alpha.map(|value| value.to_string()),
            beta: crystal.beta.map(|value| value.to_string()),
            gamma: crystal.gamma.map(|value| value.to_string()),
            spacegroup: crystal.spacegroup.clone(),
            atoms: crystal
                .atoms
                .iter()
                .map(|atom| model::Atom {
                    element: atom.element.clone(),
                    isotope: atom.isotope.clone(),
                    atomic_number: atom.atomic_number.clone(),
                    subscript: atom.subscript.clone(),
                    superscript: None,
                    charge: atom.charge.clone(),
                    oxidation_state: atom.oxidation_state.clone(),
                    lone_pairs: atom.lone_pairs,
                    radical_electrons: atom.radical_electrons,
                    ring_closures: atom.ring_closures.clone(),
                    aromatic: atom.aromatic,
                    hydrogens: atom.hydrogens,
                    chirality: atom.chirality.clone(),
                    atom_map: atom.atom_map.clone(),
                    atom_title: None,
                    x2: None,
                    y2: None,
                    z2: None,
                    // Fractional coordinates are model-only; the wire
                    // atom carries none.
                    x_fract: None,
                    y_fract: None,
                    z_fract: None,
                    ligand_order: None,
                })
                .collect(),
        }),
        WireNode::Spectrum(spectrum) => Node::Spectrum(model::Spectrum {
            technique: spectrum.technique.clone(),
            params: spectrum
                .params
                .iter()
                .map(|(key, value)| (key.clone(), value.as_str().unwrap_or_default().to_string()))
                .collect(),
            peaks: spectrum
                .peaks
                .iter()
                .map(|peak| model::SpectrumPeak {
                    position: (!peak.position.is_empty()).then(|| peak.position.clone()),
                    intensity: peak.intensity.clone(),
                    multiplicity: peak.multiplicity.clone(),
                    assignment: peak.assignment.clone(),
                })
                .collect(),
        }),
        WireNode::Calculation(calc) => Node::Calculation(model::Calculation {
            method: calc.method.clone(),
            basis: calc.basis.clone(),
            properties: calc
                .properties
                .iter()
                .map(|property| model::CalculationProperty {
                    title: property.title.clone(),
                    value: property.value.clone(),
                    units: property.units.clone(),
                })
                .collect(),
        }),
        WireNode::ZMatrix(zmatrix) => Node::ZMatrix(model::ZMatrix {
            rows: zmatrix
                .rows
                .iter()
                .map(|row| model::ZRow {
                    atom: row.atom.clone(),
                    ref1: row.ref1.clone(),
                    distance: row.distance.clone(),
                    ref2: row.ref2.clone(),
                    angle: row.angle.clone(),
                    ref3: row.ref3.clone(),
                    dihedral: row.dihedral.clone(),
                })
                .collect(),
        }),
        WireNode::Polymer(polymer) => polymer_from_wire(polymer)?,
        WireNode::Peptide(peptide) => Node::Peptide(model::Peptide {
            name: peptide.name.clone(),
            direction: peptide
                .direction
                .clone()
                .unwrap_or_else(|| model::PEPTIDE_DEFAULT_DIRECTION.to_string()),
            n_cap: peptide.n_cap.clone(),
            c_cap: peptide.c_cap.clone(),
            residues: peptide
                .residues
                .iter()
                .map(|residue| model::PeptideResidue {
                    code: residue.code.clone(),
                    modification: residue.modification.clone(),
                })
                .collect(),
        }),
        WireNode::NucleicAcid(node) => Node::NucleicAcid(model::NucleicAcid {
            name: node.name.clone(),
            kind: node.kind.clone().unwrap_or_else(|| "DNA".to_string()),
            direction: node
                .direction
                .clone()
                .unwrap_or_else(|| model::NUCLEIC_DEFAULT_DIRECTION.to_string()),
            n_cap: node.n_cap.clone(),
            c_cap: node.c_cap.clone(),
            bases: node
                .bases
                .iter()
                .map(|base| model::NucleicBase {
                    code: base.code.clone(),
                    modification: base.modification.clone(),
                })
                .collect(),
        }),
    })
}

/// Model → wire: the polymer node with its authored params map and
/// block list (only authored keys ride the wire; the empty map is
/// omitted per the schema's optional `params`).
fn polymer_to_wire(polymer: &model::Polymer) -> Result<Polymer> {
    let mut blocks = Vec::with_capacity(polymer.blocks.len());
    for block in &polymer.blocks {
        blocks.push(PolymerBlock {
            name: block.name.clone(),
            count: block.count.clone(),
            nodes: block
                .nodes
                .iter()
                .map(node_to_wire)
                .collect::<Result<Vec<_>>>()?,
        });
    }
    Ok(Polymer {
        tag: PolymerTag::Polymer,
        name: polymer.name.clone(),
        params: polymer
            .params
            .iter()
            .map(|(key, value)| (key.clone(), serde_json::Value::String(value.clone())))
            .collect(),
        blocks,
    })
}

/// Wire → model: the polymer node; a missing `blocks` list reads as
/// empty, params keep their wire order.
fn polymer_from_wire(polymer: &Polymer) -> Result<Node> {
    let mut blocks = Vec::with_capacity(polymer.blocks.len());
    for block in &polymer.blocks {
        let nodes = block
            .nodes
            .iter()
            .map(node_from_wire)
            .collect::<Result<Vec<_>>>()?;
        blocks.push(model::PolymerBlock {
            name: block.name.clone(),
            count: block.count.clone(),
            nodes,
        });
    }
    Ok(Node::Polymer(model::Polymer {
        name: polymer.name.clone(),
        params: polymer
            .params
            .iter()
            .map(|(key, value)| (key.clone(), json_value_string(value)))
            .collect(),
        blocks,
    }))
}

/// The reference's `value.to_s` on a wire params value: strings pass
/// through, `null` reads as empty.
fn json_value_string(value: &serde_json::Value) -> String {
    match value {
        serde_json::Value::String(text) => text.clone(),
        serde_json::Value::Null => String::new(),
        other => other.to_string(),
    }
}

fn peptide_to_wire(peptide: &model::Peptide) -> Peptide {
    Peptide {
        tag: PeptideTag::Peptide,
        name: peptide.name.clone(),
        direction: Some(peptide.direction.clone()),
        n_cap: peptide.n_cap.clone(),
        c_cap: peptide.c_cap.clone(),
        residues: peptide
            .residues
            .iter()
            .map(|residue| PeptideResidue {
                code: residue.code.clone(),
                modification: residue.modification.clone(),
            })
            .collect(),
    }
}

fn nucleic_acid_to_wire(node: &model::NucleicAcid) -> NucleicAcid {
    NucleicAcid {
        tag: NucleicAcidTag::NucleicAcid,
        name: node.name.clone(),
        kind: Some(node.kind.clone()),
        direction: Some(node.direction.clone()),
        n_cap: node.n_cap.clone(),
        c_cap: node.c_cap.clone(),
        bases: node
            .bases
            .iter()
            .map(|base| NucleicBase {
                code: base.code.clone(),
                modification: base.modification.clone(),
            })
            .collect(),
    }
}

fn molecule_from_wire(mol: &Molecule) -> Result<model::Molecule> {
    Ok(model::Molecule {
        nodes: mol
            .nodes
            .iter()
            .map(node_from_wire)
            .collect::<Result<Vec<_>>>()?,
        coefficient: mol.coefficient.clone(),
        stereo: mol.stereo.clone(),
        state: mol.state.clone(),
        phase: mol.phase.clone(),
        names: vec![],
        identifiers: mol
            .identifiers
            .iter()
            .map(|id| model::Identifier {
                value: id.value.clone(),
                convention: id.convention.clone(),
            })
            .collect(),
        title: None,
        formulas: vec![],
        labels: vec![],
        properties: vec![],
        metadata: vec![],
    })
}

fn reaction_from_wire(reaction: &Reaction) -> Result<model::Reaction> {
    Ok(model::Reaction {
        reactants: reaction
            .reactants
            .iter()
            .map(node_from_wire)
            .collect::<Result<Vec<_>>>()?,
        products: reaction
            .products
            .iter()
            .map(node_from_wire)
            .collect::<Result<Vec<_>>>()?,
        arrow: reaction.arrow.clone(),
        conditions: reaction.conditions.as_ref().map(|conds| model::Conditions {
            above: conds.above.clone(),
            below: conds.below.clone(),
        }),
    })
}

fn mechanism_from_wire(mech: &Mechanism) -> Result<model::Mechanism> {
    Ok(model::Mechanism {
        steps: mech
            .steps
            .iter()
            .map(|step| {
                Ok(model::MechanismStep {
                    label: step.label.clone(),
                    // The model keeps a step's reaction as TEXT; the
                    // wire carries the typed node, so ingestion
                    // renders it back through the canonical form.
                    reaction: Node::Reaction(reaction_from_wire(&step.reaction)?).to_string(),
                    flows: step
                        .flows
                        .iter()
                        .map(|flow| model::Flow {
                            source: flow.source.clone(),
                            target: flow.target.clone(),
                            source_map: flow.source_map.clone(),
                            target_map: flow.target_map.clone(),
                        })
                        .collect(),
                })
            })
            .collect::<Result<Vec<_>>>()?,
        spectators: mech
            .spectators
            .iter()
            .map(|mol| Ok(Node::Molecule(molecule_from_wire(mol)?).to_string()))
            .collect::<Result<Vec<_>>>()?,
    })
}

// -- JSON surface ------------------------------------------------------

pub fn to_model_json(nodes: &[Node]) -> Result<String> {
    let wire = formula_to_wire(nodes)?;
    serde_json::to_string(&wire).map_err(|error| WireError::Malformed(error.to_string()))
}

pub fn from_model_json(json: &str) -> Result<Vec<Node>> {
    let wire: WireNode =
        serde_json::from_str(json).map_err(|error| WireError::Malformed(error.to_string()))?;
    match wire {
        WireNode::Formula(formula) => formula.nodes.iter().map(node_from_wire).collect(),
        _ => Err(WireError::Malformed(
            "wire root must be a formula node".into(),
        )),
    }
}

// -- identity wire: substance-record (TODO.v2 07; the resolver's
//    canonical wire form, field-for-field with the shared v1 schema) --

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ProvenanceTag {
    #[serde(rename = "provenance")]
    Provenance,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SubstanceRecordTag {
    #[serde(rename = "substance-record")]
    SubstanceRecord,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Provenance {
    #[serde(rename = "type")]
    pub tag: ProvenanceTag,
    pub source: String,
    #[serde(rename = "retrievedAt", skip_serializing_if = "Option::is_none")]
    pub retrieved_at: Option<String>,
    #[serde(rename = "sourceVersion", skip_serializing_if = "Option::is_none")]
    pub source_version: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub attribution: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProvenancedIdentifier {
    pub identifier: Identifier,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub provenance: Option<Provenance>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProvenancedProperty {
    pub name: String,
    pub value: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub units: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub provenance: Option<Provenance>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SubstanceRecord {
    #[serde(rename = "type")]
    pub tag: SubstanceRecordTag,
    #[serde(rename = "preferredName", skip_serializing_if = "Option::is_none")]
    pub preferred_name: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub synonyms: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    #[serde(rename = "molecularWeight", skip_serializing_if = "Option::is_none")]
    pub molecular_weight: Option<f64>,
    #[serde(default)]
    pub identifiers: Vec<ProvenancedIdentifier>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub properties: Vec<ProvenancedProperty>,
}
