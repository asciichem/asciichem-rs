//! Semantic model subset (formulas, molecules, reactions, mechanisms)
//! with the canonical text renderer. The renderer mirrors the
//! reference Text formatter rule for rule; round-trip is the
//! contract.

use std::collections::{BTreeMap, HashMap};
use std::fmt;

/// Ruby `String#inspect` shape for message text: the string in double
/// quotes with the control/quote/backslash and `#{`-class escapes. The
/// parser and linter diagnostics quote authored tokens this way (the
/// reference's `#{token.inspect}`).
pub(crate) fn ruby_inspect(text: &str) -> String {
    let mut out = String::with_capacity(text.len() + 2);
    out.push('"');
    let mut chars = text.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '#' if matches!(chars.peek(), Some('{' | '$' | '@')) => out.push_str("\\#"),
            '\n' => out.push_str("\\n"),
            '\t' => out.push_str("\\t"),
            '\r' => out.push_str("\\r"),
            '\u{000C}' => out.push_str("\\f"),
            '\u{000B}' => out.push_str("\\v"),
            '\u{0008}' => out.push_str("\\b"),
            '\u{0007}' => out.push_str("\\a"),
            '\u{001B}' => out.push_str("\\e"),
            ch if ch.is_control() => out.push_str(&format!("\\u{:04X}", ch as u32)),
            ch => out.push(ch),
        }
    }
    out.push('"');
    out
}

/// The reference's `String#to_i` for the model's numeric fields:
/// optional sign, leading digits, 0 when none (`"2"` → 2, `"-2"` →
/// -2, `"2a"` → 2, `"a"` → 0). Single parse for every consumer so a
/// count field never gets re-parsed per caller.
pub(crate) fn leading_integer(value: &str) -> i64 {
    let trimmed = value.trim_start();
    let (sign, start) = match trimmed.as_bytes().first() {
        Some(b'+') => (1i64, 1),
        Some(b'-') => (-1i64, 1),
        _ => (1i64, 0),
    };
    let digits: String = trimmed[start..]
        .chars()
        .take_while(|digit| digit.is_ascii_digit())
        .collect();
    if digits.is_empty() {
        return 0;
    }
    sign * digits.parse::<i64>().unwrap_or(0)
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Atom {
    pub element: String,
    pub isotope: Option<String>,
    /// The stated atomic number (grammar v0.8.0): `"90"` in
    /// `^227_90Th` — mhchem's left-subscript isotope component.
    pub atomic_number: Option<String>,
    pub subscript: Option<String>,
    /// Raw superscript — set only when the superscript is neither a
    /// charge nor an oxidation state (those two carry the info).
    pub superscript: Option<String>,
    pub charge: Option<String>,
    pub oxidation_state: Option<String>,
    pub lone_pairs: Option<u32>,
    pub radical_electrons: Option<u32>,
    pub ring_closures: Option<String>,
    /// Aromatic atom flag, set by SMILES lowercase input (`c1ccccc1`)
    /// or molfile aromatic contexts. Absent means not aromatic.
    pub aromatic: Option<bool>,
    /// Hydrogen count as stated by the source (SMILES bracket atoms
    /// `[CH4]`/`[nH]`). Absent means "per valence rules" — never
    /// invented.
    pub hydrogens: Option<u32>,
    pub chirality: Option<String>,
    /// The `@t("...")` atom title annotation (kept as authored: the
    /// crystal atom-site label where an exchange format carries one).
    pub atom_title: Option<String>,
    /// Authored 2D/3D coordinates (molfile atom block). Model-only
    /// render data — the canonical wire form carries none; structure
    /// writers use them when present and lay out otherwise.
    pub x2: Option<f64>,
    pub y2: Option<f64>,
    pub z2: Option<f64>,
    /// Fractional (crystallographic) coordinates from the `@f(x,y,z)`
    /// atom annotation. Model-only render data — the canonical wire
    /// atom carries none; the crystal's atoms array references them
    /// through the same atom form.
    pub x_fract: Option<f64>,
    pub y_fract: Option<f64>,
    pub z_fract: Option<f64>,
    /// The reaction atom-map number (grammar v0.13.0): the SMILES
    /// bracket atom's `:n` or the canonical text's `@map(n)` — an
    /// atom-map id, never a structure field.
    pub atom_map: Option<String>,
    /// The atom's heavy ligands in the chirality marks' REFERENCE
    /// order — the SMILES semantic order (previous atom, ring digits
    /// in order, branches in order, continuation), as atom indices.
    /// Set by the SMILES parser at marked centres only; every other
    /// path leaves it `None` (the identity convention: the chirality
    /// speaks the model's own creation order). The stereo writers
    /// fold the reordering parity against the bond order from it.
    /// Parse-side convention carrier, not wire state.
    pub ligand_order: Option<Vec<usize>>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Bond {
    pub kind: String,
    pub direction: Option<String>,
}

impl Bond {
    /// The plain-text bond glyph (the reference `Bond#ascii`) — the
    /// HTML renderer's bond output and the text canonical form.
    pub(crate) fn ascii(&self) -> &'static str {
        match self.kind.as_str() {
            "double" => "=",
            "triple" => "#",
            "quadruple" => "##",
            "wedge" => ">-",
            "hash" => "-<",
            "dative" => "~>",
            "wavy" => "~~",
            "aromatic" => ":",
            _ => "-",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Group {
    pub nodes: Vec<Node>,
    pub multiplicity: Option<String>,
    pub bracket: String,
}

impl Group {
    pub fn chars(&self) -> (&'static str, &'static str) {
        match self.bracket.as_str() {
            "square" => ("[", "]"),
            "brace" => ("{", "}"),
            _ => ("(", ")"),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Identifier {
    pub value: String,
    pub convention: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Name {
    pub content: String,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Molecule {
    pub nodes: Vec<Node>,
    pub coefficient: Option<String>,
    pub stereo: Option<String>,
    /// The molecule-level state mark (grammar v0.7.0): the semantic
    /// word — `"precipitate"` (`AgCl v`, typeset ↓) or `"gas"`
    /// (`AgCl ^`, ↑). The renderers map back through
    /// [`Molecule::state_glyph`] so text round-trips to the authored
    /// mark.
    pub state: Option<String>,
    /// The molecule-level phase (grammar v0.11.0): the semantic word —
    /// `"aqueous"` (`NaCl(aq)`), `"liquid"`, `"solid"`, `"gas"`. The
    /// renderers map back through [`Molecule::phase_spelling`] so text
    /// round-trips to the authored form.
    pub phase: Option<String>,
    pub names: Vec<Name>,
    pub identifiers: Vec<Identifier>,
    pub title: Option<String>,
    /// `@formula("...")` concise formulas.
    pub formulas: Vec<String>,
    pub labels: Vec<String>,
    /// `@key("value")` annotations outside the known set.
    pub properties: Vec<(String, String)>,
    /// `@meta("name","content")` pairs.
    pub metadata: Vec<(String, String)>,
}

/// The authored glyph for a semantic state: the round-trip contract
/// renders what the grammar reads, never the typeset arrow.
pub const STATE_GLYPHS: [(&str, &str); 2] = [("precipitate", "v"), ("gas", "^")];

/// The authored spelling for a semantic phase — the tight
/// parenthesised mhchem form the grammar reads.
pub const PHASE_SPELLINGS: [(&str, &str); 4] = [
    ("aqueous", "(aq)"),
    ("liquid", "(l)"),
    ("solid", "(s)"),
    ("gas", "(g)"),
];

impl Molecule {
    pub fn stereo_letter(&self) -> Option<&str> {
        self.stereo.as_deref()
    }

    /// The authored glyph for this molecule's state (`v` / `^`), or
    /// `None` when the molecule carries no state mark.
    pub fn state_glyph(&self) -> Option<&'static str> {
        self.state
            .as_deref()
            .and_then(|word| STATE_GLYPHS.iter().find(|(w, _)| *w == word))
            .map(|(_, glyph)| *glyph)
    }

    /// The authored spelling for this molecule's phase (`(aq)` /
    /// `(l)` / `(s)` / `(g)`), or `None` when the molecule carries no
    /// phase.
    pub fn phase_spelling(&self) -> Option<&'static str> {
        self.phase
            .as_deref()
            .and_then(|word| PHASE_SPELLINGS.iter().find(|(w, _)| *w == word))
            .map(|(_, spelling)| *spelling)
    }

    /// The integer stoichiometric coefficient: the authored leading
    /// number, or 1 when absent or not positive. Single source for
    /// every consumer (reaction stoichiometry, the balance check,
    /// composition) — coefficients are model data, not per-caller
    /// parsing.
    pub fn stoichiometric_coefficient(&self) -> usize {
        match self.coefficient.as_deref().map(leading_integer) {
            Some(count) if count > 0 => count as usize,
            _ => 1,
        }
    }

    /// Element symbol => total atom count, recursing through groups
    /// and nested molecules with subscripts and multiplicities
    /// applied. Pass `with_coefficient: false` for the composition of
    /// a single molecule instance — identifiers describe the
    /// substance, not the stoichiometric multiplier.
    pub fn element_counts(&self, with_coefficient: bool) -> BTreeMap<String, usize> {
        let multiplier = if with_coefficient {
            self.stoichiometric_coefficient()
        } else {
            1
        };
        let mut tally = BTreeMap::new();
        for node in &self.nodes {
            tally_element(node, multiplier, &mut tally);
        }
        tally
    }

    /// Hill-system canonical formula: C first, then H, then others
    /// alphabetically. Single source of truth for "what is the
    /// canonical formula string of this molecule"
    /// (`H_2SO_4` → `"H2O4S"` — no carbon, alpha sort).
    pub fn hill_formula(&self) -> String {
        let counts = self.element_counts(true);
        let mut ordered: Vec<&String> = Vec::with_capacity(counts.len());
        // Hill order: C first, H second, the rest alphabetical (the
        // BTreeMap iteration).
        if let Some((key, _)) = counts.get_key_value("C") {
            ordered.push(key);
        }
        if let Some((key, _)) = counts.get_key_value("H") {
            ordered.push(key);
        }
        ordered.extend(
            counts
                .keys()
                .filter(|element| element.as_str() != "C" && element.as_str() != "H"),
        );
        ordered
            .iter()
            .map(|element| {
                let count = counts[*element];
                if count == 1 {
                    (*element).clone()
                } else {
                    format!("{element}{count}")
                }
            })
            .collect()
    }
}

fn tally_element(node: &Node, multiplier: usize, tally: &mut BTreeMap<String, usize>) {
    match node {
        Node::Atom(atom) => {
            let sub = atom
                .subscript
                .as_deref()
                .map(leading_integer)
                .filter(|&count| count > 0)
                .unwrap_or(1) as usize;
            *tally.entry(atom.element.clone()).or_insert(0) += sub * multiplier;
        }
        Node::Group(group) => {
            let inner = group
                .multiplicity
                .as_deref()
                .map(leading_integer)
                .filter(|&count| count > 0)
                .unwrap_or(1) as usize;
            for child in &group.nodes {
                tally_element(child, multiplier * inner, tally);
            }
        }
        Node::Molecule(molecule) => {
            let inner = molecule.stoichiometric_coefficient();
            for child in &molecule.nodes {
                tally_element(child, multiplier * inner, tally);
            }
        }
        _ => {}
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Conditions {
    pub above: Option<String>,
    pub below: Option<String>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Reaction {
    pub reactants: Vec<Node>,
    pub products: Vec<Node>,
    pub arrow: String,
    pub conditions: Option<Conditions>,
}

impl Reaction {
    fn arrow_ascii(&self) -> &'static str {
        match self.arrow.as_str() {
            "donation" => "<=>+",
            "removal" => "<=>-",
            "reverse" => "<-",
            "equilibrium" => "<=>",
            "resonance" => "<->",
            _ => "->",
        }
    }

    /// Human-readable label for linter diagnostics (cascade steps are
    /// bare `Reaction`s, so they carry the label too).
    pub fn diagnostic_label(&self) -> String {
        "Reaction".to_string()
    }

    /// The arrow's Unicode glyph (the reference `Reaction#arrow_entity`,
    /// the MathML/HTML entity form).
    pub(crate) fn arrow_entity(&self) -> &'static str {
        match self.arrow.as_str() {
            "donation" => "\u{21CC}\u{207A}",
            "removal" => "\u{21CC}\u{207B}",
            "reverse" => "\u{2190}",
            "equilibrium" => "\u{21CC}",
            "resonance" => "\u{2194}",
            _ => "\u{2192}",
        }
    }

    fn render_arrow(&self) -> String {
        let mut out = self.arrow_ascii().to_string();
        if let Some(conds) = &self.conditions {
            if let Some(above) = &conds.above {
                out.push_str(&format!("[{above}]"));
            } else if conds.below.is_some() {
                // Below-only keeps the empty above bracket: a single
                // [below] bracket parses as the above condition (#128).
                out.push_str("[]");
            }
            if let Some(below) = &conds.below {
                out.push_str(&format!("[{below}]"));
            }
        }
        out
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct ReactionCascade {
    pub steps: Vec<Reaction>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ElectronConfiguration {
    pub orbitals: Vec<(String, String)>,
}

/// One electron-flow marker within a step. `source` / `target` always
/// carry the canonical endpoint text (`:N` or the verbatim string);
/// `source_map` / `target_map` carry the atom-map digits when the
/// endpoint is a map reference `:N` (the #348 atom map annotation's
/// number), binding the electron-flow arrow to the mapped atom for
/// reaction-centre validation (#351).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Flow {
    pub source: String,
    pub target: String,
    pub source_map: Option<String>,
    pub target_map: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MechanismStep {
    pub label: String,
    pub reaction: String,
    pub flows: Vec<Flow>,
}

impl MechanismStep {
    fn text(&self) -> String {
        if self.flows.is_empty() {
            return self.reaction.clone();
        }
        let arrows: Vec<String> = self
            .flows
            .iter()
            .map(|f| format!("{} > {}", f.source, f.target))
            .collect();
        format!("{} | flow: {}", self.reaction, arrows.join("; "))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Mechanism {
    pub steps: Vec<MechanismStep>,
    pub spectators: Vec<String>,
}

/// A crystal structure: unit-cell parameters, space group, and the
/// asymmetric-unit atoms with fractional coordinates. The cell
/// parameters carry the authored strings (the reference's model keeps
/// the raw captures too); the wire form casts them to numbers.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Crystal {
    pub name: Option<String>,
    pub a: Option<String>,
    pub b: Option<String>,
    pub c: Option<String>,
    pub alpha: Option<String>,
    pub beta: Option<String>,
    pub gamma: Option<String>,
    pub spacegroup: Option<String>,
    pub atoms: Vec<Atom>,
}

impl Crystal {
    /// The six cell parameters in canonical iteration order, paired
    /// with their text labels — the single source of truth for "which
    /// cell fields are set and in what order" (the reference's
    /// `each_cell_param`); formatters consult this instead of inlining
    /// their own field lists.
    pub fn cell_params(&self) -> Vec<(&'static str, &str)> {
        [
            ("a", &self.a),
            ("b", &self.b),
            ("c", &self.c),
            ("alpha", &self.alpha),
            ("beta", &self.beta),
            ("gamma", &self.gamma),
        ]
        .into_iter()
        .filter_map(|(label, value)| value.as_deref().map(|value| (label, value)))
        .collect()
    }

    /// Per-format label overrides for the angle names: MathML, HTML
    /// and LaTeX spell the Greek letters (the reference's
    /// `CELL_LABELS`); text spells them out. `None` = the plain name.
    pub fn greek_label(label: &str, format: &str) -> String {
        match (label, format) {
            ("alpha", "mathml" | "html") => "α".to_string(),
            ("beta", "mathml" | "html") => "β".to_string(),
            ("gamma", "mathml" | "html") => "γ".to_string(),
            ("alpha", "latex") => "\\alpha".to_string(),
            ("beta", "latex") => "\\beta".to_string(),
            ("gamma", "latex") => "\\gamma".to_string(),
            _ => label.to_string(),
        }
    }

    /// Human-readable label for linter diagnostics ("Crystal(NaCl)";
    /// "unnamed" when no name is authored).
    pub fn diagnostic_label(&self) -> String {
        format!("Crystal({})", self.name.as_deref().unwrap_or("unnamed"))
    }
}

/// One spectrum peak: position plus intensity, splitting pattern, and
/// the structural assignment (the reference's `SpectrumPeak`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct SpectrumPeak {
    pub position: Option<String>,
    pub intensity: Option<String>,
    pub multiplicity: Option<String>,
    pub assignment: Option<String>,
}

/// A spectroscopy record: technique, acquisition parameters (authored
/// order preserved — the wire's map iterates the same way), and peaks.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Spectrum {
    pub technique: Option<String>,
    pub params: Vec<(String, String)>,
    pub peaks: Vec<SpectrumPeak>,
}

impl Spectrum {
    /// Human-readable label for linter diagnostics
    /// ("Spectrum(1H)"; "unknown" when no technique is authored).
    pub fn diagnostic_label(&self) -> String {
        format!(
            "Spectrum({})",
            self.technique.as_deref().unwrap_or("unknown")
        )
    }
}

/// One computed property line of a calculation record.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct CalculationProperty {
    pub title: String,
    pub value: String,
    pub units: Option<String>,
}

/// A computational-chemistry result: method, basis set, properties.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Calculation {
    pub method: Option<String>,
    pub basis: Option<String>,
    pub properties: Vec<CalculationProperty>,
}

impl Calculation {
    /// Human-readable label for linter diagnostics
    /// ("Calculation(B3LYP/6-31G*)").
    pub fn diagnostic_label(&self) -> String {
        format!(
            "Calculation({}/{})",
            self.method.as_deref().unwrap_or_default(),
            self.basis.as_deref().unwrap_or_default()
        )
    }
}

/// One z-matrix row: an atom placed by distance/angle/dihedral to
/// previously defined atoms (the reference's `ZRow`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ZRow {
    pub atom: String,
    pub ref1: Option<String>,
    pub distance: Option<String>,
    pub ref2: Option<String>,
    pub angle: Option<String>,
    pub ref3: Option<String>,
    pub dihedral: Option<String>,
}

/// Internal coordinates: the ordered z-matrix rows.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ZMatrix {
    pub rows: Vec<ZRow>,
}

impl ZMatrix {
    /// Human-readable label for linter diagnostics ("ZMatrix(3 rows)").
    pub fn diagnostic_label(&self) -> String {
        format!("ZMatrix({} rows)", self.rows.len())
    }
}

/// One repeat-unit block of a [`Polymer`] (grammar v0.14.0,
/// asciichem-ruby#353): an optional name, an optional block degree of
/// polymerization (`count`), and the repeat-unit fragment nodes
/// (`block[PS](n=100){CH_2-CH(C_6H_5)}`).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PolymerBlock {
    pub name: Option<String>,
    pub count: Option<String>,
    pub nodes: Vec<Node>,
}

impl PolymerBlock {
    /// Canonical `block[NAME](n=COUNT){BODY}` form — the Text
    /// formatter's `visit_polymer_block`.
    pub fn text(&self) -> String {
        let mut out = String::from("block");
        if let Some(name) = &self.name {
            out.push_str(&format!("[{name}]"));
        }
        if let Some(count) = &self.count {
            out.push_str(&format!("(n={count})"));
        }
        out.push('{');
        out.push_str(&self.nodes_text());
        out.push('}');
        out
    }

    /// The repeat-unit fragment as canonical text: the block's nodes
    /// joined by one space (the reference's Text formula join).
    pub fn nodes_text(&self) -> String {
        self.nodes
            .iter()
            .map(Node::to_string)
            .collect::<Vec<_>>()
            .join(" ")
    }
}

/// Canonical parameter order for the Text formatter and renderers
/// (the reference `Polymer::PARAM_ORDER`) — the single source of truth
/// for the outer parameter set.
pub const POLYMER_PARAM_ORDER: [&str; 7] = [
    "n",
    "head",
    "tail",
    "dispersity",
    "tacticity",
    "type",
    "ratio",
];

/// A polymer: one or more repeat-unit blocks with a degree of
/// polymerization and optional metadata (grammar v0.14.0,
/// asciichem-ruby#353).
///
/// ```text
/// polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}
/// polymer[PS-b-PMMA](n=2){block[PS](n=100){...} . block[PMMA](n=200){...}}
/// ```
///
/// `params` keeps only the authored key/value pairs in authored order;
/// the canonical Text output orders them through
/// [`POLYMER_PARAM_ORDER`]. The repeat-unit fragment of each block is
/// a normal AsciiChem node list. Repeat-unit boundaries are not
/// traversed by the linter (the design's "element/valence checks skip
/// repeat-unit boundaries").
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Polymer {
    pub name: Option<String>,
    pub params: Vec<(String, String)>,
    pub blocks: Vec<PolymerBlock>,
}

impl Polymer {
    /// The authored value of one parameter, if present.
    pub fn param(&self, key: &str) -> Option<&str> {
        self.params
            .iter()
            .find(|(name, _)| name == key)
            .map(|(_, value)| value.as_str())
    }

    /// Authored keys ordered through [`POLYMER_PARAM_ORDER`], then any
    /// extra authored keys in authored order (defensive: never silently
    /// drop).
    pub fn ordered_params(&self) -> Vec<(&str, &str)> {
        let mut ordered: Vec<(&str, &str)> = Vec::with_capacity(self.params.len());
        for key in POLYMER_PARAM_ORDER {
            if let Some((name, value)) = self.params.iter().find(|(name, _)| name == key) {
                ordered.push((name.as_str(), value.as_str()));
            }
        }
        for (name, value) in &self.params {
            if !POLYMER_PARAM_ORDER.contains(&name.as_str()) {
                ordered.push((name.as_str(), value.as_str()));
            }
        }
        ordered
    }

    /// Canonical text form (`polymer[NAME](k=v,...){body}`): a single
    /// plain block renders the repeat unit directly, every other
    /// polymer joins `block[...]` entries with the adduct ` . `
    /// connective.
    pub fn text(&self) -> String {
        let mut out = String::from("polymer");
        if let Some(name) = &self.name {
            out.push_str(&format!("[{name}]"));
        }
        let params: Vec<String> = self
            .ordered_params()
            .into_iter()
            .map(|(key, value)| format!("{key}={value}"))
            .collect();
        if !params.is_empty() {
            out.push_str(&format!("({})", params.join(",")));
        }
        out.push('{');
        out.push_str(&self.body_text());
        out.push('}');
        out
    }

    fn body_text(&self) -> String {
        if self.blocks.len() == 1 && self.blocks[0].name.is_none() && self.blocks[0].count.is_none()
        {
            return self.blocks[0].nodes_text();
        }
        self.blocks
            .iter()
            .map(PolymerBlock::text)
            .collect::<Vec<_>>()
            .join(" . ")
    }

    /// Human-readable label for linter diagnostics ("Polymer(PE)";
    /// "Polymer(unnamed)" when no name is authored).
    pub fn diagnostic_label(&self) -> String {
        format!("Polymer({})", self.name.as_deref().unwrap_or("unnamed"))
    }
}

/// One amino-acid residue of a [`Peptide`]: a three-letter IUPAC code
/// plus an optional modification prefix/suffix (`D`, `Ac`, `NH2`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PeptideResidue {
    pub code: String,
    pub modification: Option<String>,
}

/// Peptide sequence directions — N→C (default) or the reversed C→N
/// spelling.
pub const PEPTIDE_DIRECTIONS: [&str; 2] = ["N->C", "C->N"];
pub const PEPTIDE_DEFAULT_DIRECTION: &str = "N->C";
/// Three-letter IUPAC residue symbols: the 20 standard amino acids
/// plus selenocysteine (Sec) and pyrrolysine (Pyl).
pub const PEPTIDE_RESIDUE_CODES: [&str; 22] = [
    "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile", "Leu", "Lys", "Met",
    "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val", "Sec", "Pyl",
];
/// One-letter residue shorthand accepted by the parser, mapped to the
/// canonical three-letter code: the 20 standard amino acids plus
/// selenocysteine (`U` -> `Sec`) and pyrrolysine (`O` -> `Pyl`)
/// (asciichem-ruby#375).
pub const PEPTIDE_ONE_LETTER_CODES: [(&str, &str); 22] = [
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
    ("U", "Sec"),
    ("O", "Pyl"),
];

/// The canonical three-letter residue code for a one-letter code
/// (`A` -> `Ala`, `U` -> `Sec`, `O` -> `Pyl`), or `None`.
pub fn peptide_code_for_letter(letter: &str) -> Option<&'static str> {
    PEPTIDE_ONE_LETTER_CODES
        .iter()
        .find(|(one, _)| *one == letter)
        .map(|(_, code)| *code)
}

/// The one-letter code for a three-letter residue code (`Ala` -> `A`,
/// `Sec` -> `U`, `Pyl` -> `O`), or `None`.
pub fn peptide_letter_for_code(code: &str) -> Option<&'static str> {
    PEPTIDE_ONE_LETTER_CODES
        .iter()
        .find(|(_, three)| *three == code)
        .map(|(one, _)| *one)
}

/// Modifiers written after the residue (`Ala-NH2`); every other
/// modifier is a prefix (`D-Ala`, `Ac-Ala`, `Boc-Ala`, `Fmoc-Ala`).
pub const PEPTIDE_SUFFIX_MODIFIERS: [&str; 2] = ["NH2", "OH"];
pub const PEPTIDE_PREFIX_MODIFIERS: [&str; 5] = ["D", "L", "Ac", "Boc", "Fmoc"];

/// A peptide sequence in N to C direction (grammar v0.14.0,
/// asciichem-ruby#353).
///
/// `residues` stays in authored order; `direction` says which way the
/// written sequence reads (`C->N` reverses the chemical N→C order the
/// renderers typeset).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Peptide {
    pub name: Option<String>,
    pub direction: String,
    pub n_cap: Option<String>,
    pub c_cap: Option<String>,
    pub residues: Vec<PeptideResidue>,
}

impl Peptide {
    /// Residues in chemical N→C order: the authored list reads in the
    /// declared direction, so `C->N` reverses it.
    pub fn n_to_c_residues(&self) -> Vec<&PeptideResidue> {
        if self.direction == "C->N" {
            self.residues.iter().rev().collect()
        } else {
            self.residues.iter().collect()
        }
    }

    /// Sequence typography tokens in N→C order: the N-terminal cap,
    /// the residue labels, and the C-terminal cap.
    pub fn sequence_tokens(&self) -> Vec<String> {
        let mut tokens = Vec::new();
        if let Some(n_cap) = &self.n_cap {
            tokens.push(n_cap.clone());
        }
        for residue in self.n_to_c_residues() {
            tokens.push(Self::residue_label(residue));
        }
        if let Some(c_cap) = &self.c_cap {
            tokens.push(c_cap.clone());
        }
        tokens
    }

    /// Canonical label of one residue: prefix modifiers render as
    /// `mod-code` (`D-Ala`) and suffix modifiers as `code-mod`
    /// (`Ala-NH2`). Single source of truth for the canonical Text form
    /// and the renderers.
    pub fn residue_label(residue: &PeptideResidue) -> String {
        match residue.modification.as_deref() {
            None | Some("") => residue.code.clone(),
            Some(modification) if PEPTIDE_SUFFIX_MODIFIERS.contains(&modification) => {
                format!("{}-{}", residue.code, modification)
            }
            Some(modification) => format!("{}-{}", modification, residue.code),
        }
    }

    /// Canonical text form
    /// (`peptide[NAME](direction=DIR[,N=..][,C=..]){...}`).
    pub fn text(&self) -> String {
        let mut params = vec![format!("direction={}", self.direction)];
        if let Some(n_cap) = &self.n_cap {
            params.push(format!("N={n_cap}"));
        }
        if let Some(c_cap) = &self.c_cap {
            params.push(format!("C={c_cap}"));
        }
        let residues: Vec<String> = self.residues.iter().map(Self::residue_label).collect();
        let name = self
            .name
            .as_ref()
            .map(|name| format!("[{name}]"))
            .unwrap_or_default();
        format!(
            "peptide{name}({}){{{}}}",
            params.join(","),
            residues.join("-")
        )
    }

    /// Human-readable label for linter diagnostics ("Peptide(glucagon)";
    /// "Peptide(unnamed)" when no name is authored).
    pub fn diagnostic_label(&self) -> String {
        format!("Peptide({})", self.name.as_deref().unwrap_or("unnamed"))
    }
}

/// One base of a [`NucleicAcid`] sequence: a one-letter code (A, C, G,
/// T or U) plus an optional modified-nucleoside modifier (`m6A`,
/// `5mC`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NucleicBase {
    pub code: String,
    pub modification: Option<String>,
}

/// Nucleic-acid alphabet kinds.
pub const NUCLEIC_KINDS: [&str; 2] = ["DNA", "RNA"];
/// Nucleic-acid sequence directions.
pub const NUCLEIC_DIRECTIONS: [&str; 2] = ["5->3", "3->5"];
pub const NUCLEIC_DEFAULT_DIRECTION: &str = "5->3";

/// The accepted base alphabet for a kind (`DNA` → A C G T, `RNA` → A C
/// G U), or `None` for an unknown kind.
pub fn nucleic_bases(kind: &str) -> Option<&'static [&'static str]> {
    match kind {
        "DNA" => Some(&["A", "C", "G", "T"]),
        "RNA" => Some(&["A", "C", "G", "U"]),
        _ => None,
    }
}

/// The base that belongs to the other alphabet — the mixed-alphabet
/// rejection names it (`T` in RNA, `U` in DNA).
pub fn nucleic_other_base(kind: &str) -> Option<&'static str> {
    match kind {
        "DNA" => Some("U"),
        "RNA" => Some("T"),
        _ => None,
    }
}

/// A nucleic-acid sequence (grammar v0.14.0, asciichem-ruby#353):
/// DNA (A C G T) or RNA (A C G U), in 5->3 or 3->5 direction, with
/// optional terminal caps and per-base modifications.
///
/// `bases` stays in authored order; `direction` says which way the
/// written sequence reads (`3->5` reverses the chemical 5'→3' order
/// the renderers typeset). `kind` is the alphabet: explicit in the
/// wire form, inferred from the name/bases by the grammar.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NucleicAcid {
    pub name: Option<String>,
    pub kind: String,
    pub direction: String,
    pub n_cap: Option<String>,
    pub c_cap: Option<String>,
    pub bases: Vec<NucleicBase>,
}

impl NucleicAcid {
    /// Bases in chemical 5'→3' order: the authored list reads in the
    /// declared direction, so `3->5` reverses it.
    pub fn five_to_three_bases(&self) -> Vec<&NucleicBase> {
        if self.direction == "3->5" {
            self.bases.iter().rev().collect()
        } else {
            self.bases.iter().collect()
        }
    }

    /// Sequence typography tokens in 5'→3' order: the 5'-terminal cap,
    /// the base labels, and the 3'-terminal cap.
    pub fn sequence_tokens(&self) -> Vec<String> {
        let mut tokens = Vec::new();
        if let Some(n_cap) = &self.n_cap {
            tokens.push(n_cap.clone());
        }
        for base in self.five_to_three_bases() {
            tokens.push(Self::base_label(base));
        }
        if let Some(c_cap) = &self.c_cap {
            tokens.push(c_cap.clone());
        }
        tokens
    }

    /// Canonical label of one base: `A` or `C(m6A)`.
    pub fn base_label(base: &NucleicBase) -> String {
        match base.modification.as_deref() {
            None | Some("") => base.code.clone(),
            Some(modification) => format!("{}({modification})", base.code),
        }
    }

    /// Whether a base code is accepted by an alphabet kind.
    pub fn base_allowed(kind: &str, code: &str) -> bool {
        nucleic_bases(kind).is_some_and(|bases| bases.contains(&code))
    }

    /// Infers the alphabet kind from the node name, then the bases: a
    /// name containing `RNA` is RNA, one containing `DNA` is DNA;
    /// otherwise `T` alone means DNA, `U` alone means RNA, and an
    /// ambiguous sequence defaults to DNA.
    pub fn infer_kind(name: Option<&str>, codes: &[String]) -> String {
        let upcase_name = name.unwrap_or("").to_uppercase();
        if upcase_name.contains("RNA") {
            return "RNA".to_string();
        }
        if upcase_name.contains("DNA") {
            return "DNA".to_string();
        }
        let has_t = codes.iter().any(|code| code == "T");
        let has_u = codes.iter().any(|code| code == "U");
        if has_t && !has_u {
            return "DNA".to_string();
        }
        if has_u && !has_t {
            return "RNA".to_string();
        }
        "DNA".to_string()
    }

    /// Canonical text form
    /// (`nucleic[NAME](direction=DIR[,N=..][,C=..]){...}`).
    pub fn text(&self) -> String {
        let mut params = vec![format!("direction={}", self.direction)];
        if let Some(n_cap) = &self.n_cap {
            params.push(format!("N={n_cap}"));
        }
        if let Some(c_cap) = &self.c_cap {
            params.push(format!("C={c_cap}"));
        }
        let bases: Vec<String> = self.bases.iter().map(Self::base_label).collect();
        let name = self
            .name
            .as_ref()
            .map(|name| format!("[{name}]"))
            .unwrap_or_default();
        format!("nucleic{name}({}){{{}}}", params.join(","), bases.join("-"))
    }

    /// Human-readable label for linter diagnostics
    /// ("NucleicAcid(DNA)"; "NucleicAcid(unnamed)" when no name is
    /// authored).
    pub fn diagnostic_label(&self) -> String {
        format!("NucleicAcid({})", self.name.as_deref().unwrap_or("unnamed"))
    }
}

/// The adduct: the middle-dot connective between molecules at the
/// formula level (grammar v0.9.0 — `CuSO4 . 5H2O` hydrates). N-ary:
/// the components map one-to-one onto the InChI multi-component
/// layers, and each component's coefficient carries its multiplicity.
#[derive(Debug, Clone, PartialEq)]
pub struct Adduct {
    pub components: Vec<Molecule>,
}

/// The free electron (grammar v0.12.0): a first-class species in
/// half-reactions and electrode notation. `e^-` carries charge "-",
/// `e^+` charge "+"; a leading coefficient counts electrons (`2e^-`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Electron {
    pub coefficient: Option<String>,
    pub charge: String,
}

impl Electron {
    pub fn stoichiometric_coefficient(&self) -> usize {
        match self.coefficient.as_deref().map(leading_integer) {
            Some(count) if count > 0 => count as usize,
            _ => 1,
        }
    }

    pub fn charge_value(&self) -> i64 {
        if self.charge == "+" {
            1
        } else {
            -1
        }
    }
}

/// One half of an electrochemical cell (grammar v0.12.0): the species
/// on one side of the salt bridge, in author order, joined by the
/// phase boundary `|`.
#[derive(Debug, Clone, PartialEq)]
pub struct HalfCell {
    pub species: Vec<Molecule>,
}

/// The electrochemical cell (grammar v0.12.0): two half-cells joined
/// by the salt bridge `||` (`Zn(s) | Zn^2+(aq) || Cu^2+(aq) | Cu(s)`).
#[derive(Debug, Clone, PartialEq)]
pub struct Cell {
    pub left: HalfCell,
    pub right: HalfCell,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Node {
    Atom(Atom),
    Bond(Bond),
    Group(Group),
    Molecule(Molecule),
    Adduct(Adduct),
    Electron(Electron),
    Cell(Cell),
    Reaction(Reaction),
    ReactionCascade(ReactionCascade),
    ElectronConfiguration(ElectronConfiguration),
    Mechanism(Mechanism),
    Crystal(Crystal),
    Spectrum(Spectrum),
    Calculation(Calculation),
    ZMatrix(ZMatrix),
    Polymer(Polymer),
    Peptide(Peptide),
    NucleicAcid(NucleicAcid),
    EmbeddedMath(String),
    Text(String),
}

/// The Ruby class name of a node — the reference's `node.class` in
/// error messages (`AsciiChem::Model::Peptide`).
pub(crate) fn ruby_class_name(node: &Node) -> &'static str {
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

/// Ruby `String#strip`: leading/trailing ASCII whitespace and NUL
/// (unlike Rust `trim`, which also strips Unicode whitespace).
pub(crate) fn ruby_strip(text: &str) -> &str {
    text.trim_matches(|ch: char| ch == '\0' || is_ruby_space(ch))
}

/// Ruby's `\s` / `String#strip` ASCII whitespace set (` \t\n\v\f\r`).
pub(crate) fn is_ruby_space(ch: char) -> bool {
    matches!(ch, ' ' | '\t' | '\n' | '\u{000B}' | '\u{000C}' | '\r')
}

impl Molecule {
    /// Human-readable label for linter diagnostics — the Hill formula
    /// when present, "Molecule" otherwise.
    pub fn diagnostic_label(&self) -> String {
        let formula = self.hill_formula();
        if formula.is_empty() {
            "Molecule".to_string()
        } else {
            formula
        }
    }
}

impl Atom {
    /// Human-readable label for linter diagnostics ("Atom(C)").
    pub fn diagnostic_label(&self) -> String {
        format!("Atom({})", self.element)
    }
}

impl Group {
    /// Human-readable label for linter diagnostics ("Group").
    pub fn diagnostic_label(&self) -> String {
        "Group".to_string()
    }
}

impl Node {
    /// Human-readable label for linter diagnostics — the Rust mirror
    /// of `Model::Node#diagnostic_label` (the default snake-case name
    /// with words separated; `Atom` identifies itself by element,
    /// `Mechanism` by step count).
    pub fn diagnostic_label(&self) -> String {
        match self {
            Node::Atom(atom) => format!("Atom({})", atom.element),
            Node::Bond(_) => "Bond".to_string(),
            Node::Group(_) => "Group".to_string(),
            Node::Molecule(_) => "Molecule".to_string(),
            Node::Adduct(adduct) => {
                format!("Adduct({} components)", adduct.components.len())
            }
            Node::Electron(_) => "Electron".to_string(),
            Node::Cell(_) => "Cell".to_string(),
            Node::Reaction(reaction) => reaction.diagnostic_label(),
            Node::ReactionCascade(_) => "Reaction Cascade".to_string(),
            Node::ElectronConfiguration(_) => "Electron Configuration".to_string(),
            Node::Mechanism(mechanism) => {
                format!("Mechanism({} steps)", mechanism.steps.len())
            }
            Node::Crystal(crystal) => crystal.diagnostic_label(),
            Node::Spectrum(spectrum) => spectrum.diagnostic_label(),
            Node::Calculation(calculation) => calculation.diagnostic_label(),
            Node::ZMatrix(zmatrix) => zmatrix.diagnostic_label(),
            Node::Polymer(polymer) => polymer.diagnostic_label(),
            Node::Peptide(peptide) => peptide.diagnostic_label(),
            Node::NucleicAcid(node) => node.diagnostic_label(),
            Node::EmbeddedMath(_) => "Embedded Math".to_string(),
            Node::Text(_) => "Text".to_string(),
        }
    }
}

fn half_cell_text(half_cell: &HalfCell) -> String {
    half_cell
        .species
        .iter()
        .map(|m| Node::Molecule(m.clone()).to_string())
        .collect::<Vec<_>>()
        .join(" | ")
}

fn render_terms(nodes: &[Node]) -> String {
    nodes
        .iter()
        .map(|n| n.to_string())
        .collect::<Vec<_>>()
        .join(" + ")
}

/// The canonical text form of one atom — the reference Text
/// formatter's `visit_atom` plus its annotation tail. Shared by the
/// Node Display and the crystal body (whose atoms render through the
/// same text rule).
fn atom_text(atom: &Atom) -> String {
    let mut parts: Vec<String> = vec![];
    if let Some(lp) = atom.lone_pairs {
        parts.push(":".repeat(lp as usize));
    }
    if let Some(iso) = &atom.isotope {
        parts.push(format!("^{iso}"));
    }
    if let Some(z) = &atom.atomic_number {
        parts.push(format!("_{z}"));
    }
    parts.push(atom.element.clone());
    if let Some(sub) = &atom.subscript {
        parts.push(format!("_{sub}"));
    }
    if let Some(sup) = &atom.superscript {
        parts.push(format!("^{sup}"));
    }
    if let Some(chg) = &atom.charge {
        parts.push(format!("^{chg}"));
    }
    if let Some(ox) = &atom.oxidation_state {
        parts.push(format!("^({ox})"));
    }
    if let Some(re_) = atom.radical_electrons {
        parts.push(".".repeat(re_ as usize));
    }
    if let Some(rc) = &atom.ring_closures {
        parts.push(rc.clone());
    }
    // Cartesian coordinates (`@(x,y[,z])`): the molfile and XYZ
    // authored positions, rendered like the reference atom
    // annotation. z2 rides the coordinate only when present (a
    // present zero is a real z coordinate).
    if let (Some(x), Some(y)) = (atom.x2, atom.y2) {
        let mut coord = format!("@({},{}", format_coord(x), format_coord(y));
        if let Some(z) = atom.z2 {
            coord.push_str(&format!(",{}", format_coord(z)));
        }
        coord.push(')');
        parts.push(coord);
    }
    if let Some(ch) = &atom.chirality {
        parts.push(format!("@{ch}"));
    }
    if let Some(title) = &atom.atom_title {
        parts.push(format!("@t(\"{title}\")"));
    }
    if let (Some(x), Some(y), Some(z)) = (atom.x_fract, atom.y_fract, atom.z_fract) {
        parts.push(format!(
            "@f({},{},{})",
            format_coord(x),
            format_coord(y),
            format_coord(z)
        ));
    }
    if let Some(map) = &atom.atom_map {
        parts.push(format!("@map({map})"));
    }
    parts.concat()
}

/// Coordinate text: integral values drop the decimal (the reference's
/// `format_coord` — 0.0 renders "0", 0.5 renders "0.5").
fn format_coord(value: f64) -> String {
    if value.fract() == 0.0 {
        format!("{}", value.trunc() as i64)
    } else {
        format!("{value}")
    }
}

/// Float text in the reference's `Float#to_s` shape: integral values
/// keep one decimal (2.0 renders "2.0", 0.5 renders "0.5").
pub(crate) fn format_float(value: f64) -> String {
    if value.fract() == 0.0 {
        format!("{value:.1}")
    } else {
        format!("{value}")
    }
}

fn render_molecule_annotations(mol: &Molecule) -> String {
    let mut parts: Vec<String> = vec![];
    for name in &mol.names {
        parts.push(format!("@name(\"{}\")", name.content));
    }
    for id in &mol.identifiers {
        parts.push(format!("@{}(\"{}\")", id.convention, id.value));
    }
    if let Some(title) = &mol.title {
        parts.push(format!("@title(\"{title}\")"));
    }
    for concise in &mol.formulas {
        parts.push(format!("@formula(\"{concise}\")"));
    }
    for label in &mol.labels {
        parts.push(format!("@label(\"{label}\")"));
    }
    for (title, value) in &mol.properties {
        parts.push(format!("@{title}(\"{value}\")"));
    }
    for (name, content) in &mol.metadata {
        parts.push(format!("@meta(\"{name}\",\"{content}\")"));
    }
    if parts.is_empty() {
        String::new()
    } else {
        format!(" {}", parts.join(" "))
    }
}

/// The molecule body walk: atoms and bonds in node order — every
/// Bond renders in place, a leading or trailing bond (a Molecule
/// holding a lone bond, e.g. `A - C` or `A -`) included — groups
/// walked in place, and aromatic bonds rendered through the Kekulé
/// projection map (keyed by ordered atom-index pair). The projection
/// applies to the chain bond between the atoms on either side.
/// Nested molecules render through their own Display — their
/// projection is computed per molecule.
fn render_molecule_body(nodes: &[Node], kinds: &HashMap<(usize, usize), String>) -> String {
    let mut out = String::new();
    let mut count = 0usize;
    walk_body(nodes, kinds, &mut count, &mut out);
    out
}

fn walk_body(
    nodes: &[Node],
    kinds: &HashMap<(usize, usize), String>,
    count: &mut usize,
    out: &mut String,
) {
    for node in nodes {
        match node {
            Node::Atom(atom) => {
                out.push_str(&atom_text(atom));
                *count += 1;
            }
            Node::Bond(bond) => {
                if let Some(direction) = &bond.direction {
                    out.push_str(if direction == "up" { "/" } else { "\\" });
                } else {
                    let glyph = if *count > 0 {
                        kinds.get(&(*count - 1, *count)).map(|kind| {
                            if kind == "double" {
                                "="
                            } else {
                                "-"
                            }
                        })
                    } else {
                        None
                    }
                    .unwrap_or_else(|| bond.ascii());
                    out.push_str(glyph);
                }
            }
            Node::Group(group) => {
                let (open, close) = group.chars();
                out.push_str(open);
                walk_body(&group.nodes, kinds, count, out);
                out.push_str(close);
                if let Some(multiplicity) = &group.multiplicity {
                    out.push_str(&format!("_{multiplicity}"));
                }
            }
            Node::Molecule(mol) => out.push_str(&Node::Molecule(mol.clone()).to_string()),
            _ => {}
        }
    }
}

impl fmt::Display for Node {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Node::Atom(atom) => write!(f, "{}", atom_text(atom)),
            Node::Bond(bond) => {
                if let Some(direction) = &bond.direction {
                    return write!(f, "{}", if direction == "up" { "/" } else { "\\" });
                }
                write!(f, "{}", bond.ascii())
            }
            Node::Group(group) => {
                let (open, close) = group.chars();
                let body: String = group.nodes.iter().map(|n| n.to_string()).collect();
                let suffix = group
                    .multiplicity
                    .as_ref()
                    .map(|m| format!("_{m}"))
                    .unwrap_or_default();
                write!(f, "{open}{body}{close}{suffix}")
            }
            Node::Molecule(mol) => {
                let mut out = String::new();
                if let Some(letter) = mol.stereo_letter() {
                    out.push_str(&format!("({letter})-"));
                }
                if let Some(coef) = &mol.coefficient {
                    out.push_str(coef);
                }
                // Aromatic bonds render as their Kekulé projection
                // when the ring admits one (crate::kekule); odd rings
                // keep the aromatic glyph (the spec'd text loss).
                let kinds = crate::kekule::bond_kinds(mol);
                out.push_str(&render_molecule_body(&mol.nodes, &kinds));
                if let Some(spelling) = mol.phase_spelling() {
                    out.push_str(spelling);
                }
                if let Some(glyph) = mol.state_glyph() {
                    out.push(' ');
                    out.push_str(glyph);
                }
                out.push_str(&render_molecule_annotations(mol));
                write!(f, "{out}")
            }
            Node::Adduct(adduct) => {
                let parts: Vec<String> = adduct
                    .components
                    .iter()
                    .map(|m| {
                        let mut out = String::new();
                        if let Some(letter) = m.stereo_letter() {
                            out.push_str(&format!("({letter})-"));
                        }
                        if let Some(coef) = &m.coefficient {
                            out.push_str(coef);
                        }
                        let kinds = crate::kekule::bond_kinds(m);
                        out.push_str(&render_molecule_body(&m.nodes, &kinds));
                        if let Some(spelling) = m.phase_spelling() {
                            out.push_str(spelling);
                        }
                        if let Some(glyph) = m.state_glyph() {
                            out.push(' ');
                            out.push_str(glyph);
                        }
                        out.push_str(&render_molecule_annotations(m));
                        out
                    })
                    .collect();
                write!(f, "{}", parts.join(" . "))
            }
            Node::Electron(electron) => {
                write!(
                    f,
                    "{}e^{}",
                    electron.coefficient.as_deref().unwrap_or(""),
                    electron.charge
                )
            }
            Node::Cell(cell) => {
                write!(
                    f,
                    "{} || {}",
                    half_cell_text(&cell.left),
                    half_cell_text(&cell.right)
                )
            }
            Node::Reaction(reaction) => {
                let left = render_terms(&reaction.reactants);
                let right = render_terms(&reaction.products);
                write!(f, "{left} {} {right}", reaction.render_arrow())
            }
            Node::ReactionCascade(cascade) => {
                let mut out = String::new();
                for (i, step) in cascade.steps.iter().enumerate() {
                    if i == 0 {
                        out.push_str(&render_terms(&step.reactants));
                        out.push(' ');
                    } else {
                        out.push(' ');
                    }
                    out.push_str(&step.render_arrow());
                    out.push(' ');
                    out.push_str(&render_terms(&step.products));
                }
                write!(f, "{out}")
            }
            Node::ElectronConfiguration(ec) => {
                let mut parts: Vec<String> = ec
                    .orbitals
                    .iter()
                    .map(|(orb, occ)| format!("{orb}^{occ}"))
                    .collect();
                // Term symbols stay unsupported in the Rust core until
                // they enter the corpus round-trip set.
                let _ = &mut parts;
                write!(f, "{}", parts.join(" "))
            }
            Node::Mechanism(mech) => {
                let mut out = String::from("mechanism");
                if !mech.steps.is_empty() || !mech.spectators.is_empty() {
                    let mut lines: Vec<String> = mech
                        .steps
                        .iter()
                        .map(|s| format!("{}: {}", s.label, s.text()))
                        .collect();
                    for sp in &mech.spectators {
                        lines.push(format!("spectator: {sp}"));
                    }
                    out.push_str(&format!("{{\n  {}\n}}", lines.join("\n  ")));
                }
                write!(f, "{out}")
            }
            Node::Crystal(crystal) => {
                let mut out = String::from("crystal");
                if let Some(name) = &crystal.name {
                    out.push_str(&format!("[{name}]"));
                }
                let mut params: Vec<String> = crystal
                    .cell_params()
                    .into_iter()
                    .map(|(label, value)| format!("{label}={value}"))
                    .collect();
                if let Some(sg) = &crystal.spacegroup {
                    params.push(format!("sg={sg}"));
                }
                if !params.is_empty() {
                    out.push_str(&format!("({})", params.join(",")));
                }
                if !crystal.atoms.is_empty() {
                    let atoms: Vec<String> = crystal.atoms.iter().map(atom_text).collect();
                    out.push_str(&format!("{{{}}}", atoms.join(" ")));
                }
                write!(f, "{out}")
            }
            Node::Spectrum(spectrum) => {
                let mut out = String::from("spectrum");
                if let Some(technique) = &spectrum.technique {
                    out.push_str(&format!("[{technique}]"));
                }
                let params = spectrum
                    .params
                    .iter()
                    .map(|(key, value)| format!("{key}={value}"))
                    .collect::<Vec<_>>()
                    .join(",");
                if !params.is_empty() {
                    out.push_str(&format!("({params})"));
                }
                if !spectrum.peaks.is_empty() {
                    let lines = spectrum
                        .peaks
                        .iter()
                        .map(|peak| {
                            let mut line = format!(
                                "{}: {}",
                                peak.position.as_deref().unwrap_or_default(),
                                peak.intensity.as_deref().unwrap_or_default()
                            );
                            if let Some(multiplicity) = &peak.multiplicity {
                                line.push(' ');
                                line.push_str(multiplicity);
                            }
                            if let Some(assignment) = &peak.assignment {
                                line.push_str(&format!(" \"{assignment}\""));
                            }
                            line
                        })
                        .collect::<Vec<_>>()
                        .join("\n  ");
                    out.push_str(&format!("{{\n  {lines}\n}}"));
                }
                write!(f, "{out}")
            }
            Node::Calculation(calc) => {
                let mut out = String::from("calc");
                let mut params: Vec<String> = Vec::new();
                if let Some(method) = &calc.method {
                    params.push(method.clone());
                }
                if let Some(basis) = &calc.basis {
                    params.push(basis.clone());
                }
                if !params.is_empty() {
                    out.push_str(&format!("({})", params.join("/")));
                }
                if !calc.properties.is_empty() {
                    let lines = calc
                        .properties
                        .iter()
                        .map(|property| {
                            let mut line = format!("{}: {}", property.title, property.value);
                            if let Some(units) = &property.units {
                                line.push(' ');
                                line.push_str(units);
                            }
                            line
                        })
                        .collect::<Vec<_>>()
                        .join("\n  ");
                    out.push_str(&format!("{{\n  {lines}\n}}"));
                }
                write!(f, "{out}")
            }
            Node::ZMatrix(zmatrix) => {
                let mut out = String::from("zmatrix");
                if !zmatrix.rows.is_empty() {
                    let lines = zmatrix
                        .rows
                        .iter()
                        .map(|row| {
                            // The reference's token list: presence of a
                            // ref gates its pair, `compact` drops any
                            // nil tail before the two-space join.
                            let mut tokens: Vec<Option<&str>> = vec![Some(&row.atom)];
                            if let Some(ref1) = &row.ref1 {
                                tokens.push(Some(ref1));
                                tokens.push(row.distance.as_deref());
                            }
                            if let Some(ref2) = &row.ref2 {
                                tokens.push(Some(ref2));
                                tokens.push(row.angle.as_deref());
                            }
                            if let Some(ref3) = &row.ref3 {
                                tokens.push(Some(ref3));
                                tokens.push(row.dihedral.as_deref());
                            }
                            tokens.into_iter().flatten().collect::<Vec<_>>().join("  ")
                        })
                        .collect::<Vec<_>>()
                        .join("\n  ");
                    out.push_str(&format!("{{\n  {lines}\n}}"));
                }
                write!(f, "{out}")
            }
            Node::EmbeddedMath(source) => write!(f, "`{source}`"),
            Node::Polymer(polymer) => write!(f, "{}", polymer.text()),
            Node::Peptide(peptide) => write!(f, "{}", peptide.text()),
            Node::NucleicAcid(node) => write!(f, "{}", node.text()),
            Node::Text(content) => write!(f, "\"{content}\""),
        }
    }
}
