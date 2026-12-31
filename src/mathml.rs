//! Presentation MathML renderer — the Rust counterpart of the
//! reference `Formatter::Mathml`, byte-exact against the corpus L2
//! goldens (2-space indent, XML declaration, `<none/>` compaction).
//! Isotope is a LEFT superscript via `mmultiscripts` so `^14C` keeps
//! the binding on the atom.

use crate::model::{Bond, Node, Reaction};

/// Parses AsciiChem text and renders presentation MathML, byte-exact
/// with the corpus L2 goldens. Constructs outside the model subset
/// raise `ParseError` with an `unsupported` message.
pub fn render(input: &str) -> Result<String, crate::ParseError> {
    let source = input.trim().to_string();
    std::thread::scope(|scope| {
        std::thread::Builder::new()
            .name("asciichem-parse".into())
            .stack_size(crate::PARSE_STACK_BYTES)
            .spawn_scoped(scope, || render_inner(&source))
            .expect("spawn parser thread")
            .join()
            .expect("parser thread panicked")
    })
}

/// Renders presentation MathML for already-built nodes — the
/// grammar-independent seam (`convert --from smiles|molfile`): SMILES
/// and molfile ingestion produce the same model, so the same MathML
/// renderer serves every input grammar.
pub fn render_formula(nodes: &[Node]) -> Result<String, crate::ParseError> {
    let mut math = Element::new("math");
    math.attrs
        .push(("xmlns".to_string(), MATHML_NS.to_string()));
    let mut mrow = Element::new("mrow");
    for node in nodes {
        mrow.children
            .push(render_node(node).map_err(|error| crate::ParseError {
                message: error.to_string(),
            })?);
    }
    math.children.push(Node_::Element(mrow));
    Ok(compact_empty(&math.serialize()))
}

fn render_inner(source: &str) -> Result<String, crate::ParseError> {
    render_formula(&crate::parse_nodes(source)?)
}

enum Node_ {
    Element(Element),
    Text(String),
}

struct Element {
    name: String,
    attrs: Vec<(String, String)>,
    children: Vec<Node_>,
}

impl Element {
    fn new(name: &str) -> Self {
        Element {
            name: name.to_string(),
            attrs: vec![],
            children: vec![],
        }
    }

    fn el(name: &str, child: Node_) -> Element {
        let mut element = Element::new(name);
        element.children.push(child);
        element
    }

    fn text(name: &str, content: impl std::fmt::Display) -> Element {
        Element::el(name, Node_::Text(content.to_string()))
    }

    fn mi(content: impl std::fmt::Display) -> Element {
        let mut element = Element::text("mi", content);
        element
            .attrs
            .push(("mathvariant".to_string(), "normal".to_string()));
        element
    }

    fn serialize(&self) -> String {
        let mut out = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
        write_element(&mut out, self, 0);
        out
    }
}

fn write_element(out: &mut String, element: &Element, depth: usize) {
    out.push_str(&"  ".repeat(depth));
    out.push('<');
    out.push_str(&element.name);
    for (key, value) in &element.attrs {
        out.push_str(&format!(" {key}=\"{value}\""));
    }
    // A lone text child renders inline (`<mi>H</mi>`), matching the
    // reference serializer; element children get indented lines.
    if let [Node_::Text(only)] = &element.children[..] {
        out.push('>');
        out.push_str(&escape_text(only));
        out.push_str("</");
        out.push_str(&element.name);
        out.push_str(">\n");
        return;
    }
    if element.children.is_empty() {
        out.push_str("></");
        out.push_str(&element.name);
        out.push_str(">\n");
        return;
    }
    out.push_str(">\n");
    for child in &element.children {
        match child {
            Node_::Text(text) => {
                out.push_str(&"  ".repeat(depth + 1));
                out.push_str(&escape_text(text));
                out.push('\n');
            }
            Node_::Element(child) => write_element(out, child, depth + 1),
        }
    }
    out.push_str(&"  ".repeat(depth));
    out.push_str("</");
    out.push_str(&element.name);
    out.push_str(">\n");
}

fn escape_text(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

// The reference compacts only these two empty elements back to
// self-closed form; every other empty element stays expanded.
fn compact_empty(xml: &str) -> String {
    xml.replace("<none></none>", "<none/>")
        .replace("<mprescripts></mprescripts>", "<mprescripts/>")
}

type Render<T> = std::result::Result<T, crate::build::BuildError>;

fn render_node(node: &Node) -> Render<Node_> {
    match node {
        Node::Atom(atom) => Ok(Node_::Element(render_atom(atom))),
        Node::Bond(bond) => Ok(Node_::Element(Element::text("mo", bond.entity()))),
        Node::Group(group) => Ok(Node_::Element(render_group(group)?)),
        Node::Molecule(mol) => Ok(Node_::Element(render_molecule(mol)?)),
        Node::Adduct(adduct) => {
            let mut mrow = Element::new("mrow");
            for (index, component) in adduct.components.iter().enumerate() {
                if index > 0 {
                    mrow.children.push(Node_::Element(Element::text("mo", "·")));
                }
                mrow.children
                    .push(render_node(&Node::Molecule(component.clone()))?);
            }
            Ok(Node_::Element(mrow))
        }
        Node::Electron(electron) => {
            let mut mrow = Element::new("mrow");
            if let Some(coef) = &electron.coefficient {
                mrow.children
                    .push(Node_::Element(Element::text("mn", coef)));
            }
            let super_node = charge_row(&electron.charge)
                .unwrap_or_else(|| Element::text("mo", &electron.charge));
            mrow.children
                .push(Node_::Element(wrap("msup", Element::mi("e"), super_node)));
            Ok(Node_::Element(mrow))
        }
        Node::Cell(cell) => {
            let mut mrow = Element::new("mrow");
            mrow.children.push(render_half_cell(&cell.left)?);
            mrow.children
                .push(Node_::Element(Element::text("mo", "||")));
            mrow.children.push(render_half_cell(&cell.right)?);
            Ok(Node_::Element(mrow))
        }
        Node::Reaction(reaction) => Ok(Node_::Element(render_reaction(reaction)?)),
        Node::ReactionCascade(cascade) => Ok(Node_::Element(render_cascade(cascade)?)),
        Node::ElectronConfiguration(ec) => Ok(Node_::Element(render_electron_configuration(ec))),
        Node::Mechanism(mech) => Ok(Node_::Element(render_mechanism(mech))),
        Node::Crystal(crystal) => Ok(Node_::Element(render_crystal(crystal))),
        Node::Polymer(polymer) => Ok(Node_::Element(render_polymer(polymer)?)),
        Node::Peptide(peptide) => Ok(Node_::Element(sequence_construct(
            "peptide",
            peptide.name.as_deref(),
            &peptide.sequence_tokens(),
        ))),
        Node::NucleicAcid(node) => Ok(Node_::Element(sequence_construct(
            "nucleic",
            node.name.as_deref(),
            &node.sequence_tokens(),
        ))),
        Node::Spectrum(_) | Node::Calculation(_) | Node::ZMatrix(_) => {
            Err(crate::build::BuildError::Unsupported(
                // The reference renders these as tabular entries; the
                // Rust core reports rather than inventing the shape.
                match node {
                    Node::Spectrum(_) => "spectrum rendering",
                    Node::Calculation(_) => "calculation rendering",
                    _ => "z-matrix rendering",
                }
                .into(),
            ))
        }
        Node::EmbeddedMath(source) => embedded_math(source),
        Node::Text(content) => Ok(Node_::Element(Element::text("mtext", content))),
    }
}

const MATHML_NS: &str = "http://www.w3.org/1998/Math/MathML";

/// Embedded math: the reference embeds Plurimath-rendered MathML,
/// parsed into its mml DOM and re-serialized — each top-level child
/// of the engine's `<math>` grafted into the formula's mrow with the
/// namespace re-declared. With the `math` feature the same graft runs
/// here (the engine's MathML parses through leptris — every byte of
/// XML parsing rides the leptris engine); without it the construct
/// reports unsupported (the documented math-less posture).
fn embedded_math(source: &str) -> Render<Node_> {
    let engine_mml = match crate::math_plurimath::mathml_for_source(source) {
        Some(Ok(mml)) => mml,
        Some(Err(message)) => {
            return Err(crate::build::BuildError::Unsupported(format!(
                "embedded math rendering: {message}"
            )))
        }
        None => {
            return Err(crate::build::BuildError::Unsupported(
                "embedded math rendering (Plurimath pipeline)".into(),
            ))
        }
    };
    graft_mathml(&engine_mml).map(Node_::Element)
}

/// The engine's MathML grafts the way the reference does: each
/// top-level child of the engine's `<math>` re-serializes into the
/// formula's mrow with the namespace re-declared on it. Conversion is
/// strict — a mixed-content element reports rather than rendering
/// wrong bytes.
fn graft_mathml(engine_mml: &str) -> Render<Element> {
    let doc = leptris::Document::parse(engine_mml.as_bytes()).map_err(|error| {
        crate::build::BuildError::Unsupported(format!("embedded math MathML: {error}"))
    })?;
    let root = doc.root().ok_or_else(|| {
        crate::build::BuildError::Unsupported("embedded math MathML: no root element".into())
    })?;
    let mut mrow = Element::new("mrow");
    for child in root.children() {
        mrow.children
            .push(Node_::Element(convert_element(&child, true)?));
    }
    Ok(mrow)
}

fn convert_element(node: &leptris::Element<'_>, top_level: bool) -> Render<Element> {
    let mut element = Element::new(node.name());
    if top_level {
        element
            .attrs
            .push(("xmlns".to_string(), MATHML_NS.to_string()));
    }
    for (name, value) in node.attributes() {
        if name == "xmlns" {
            continue;
        }
        element.attrs.push((name.to_string(), value.to_string()));
    }
    let children: Vec<leptris::Element<'_>> = node.children().collect();
    if children.is_empty() {
        if let Some(text) = node.text() {
            if !text.is_empty() {
                element.children.push(Node_::Text(text.to_string()));
            }
        }
        return Ok(element);
    }
    // leptris' safe API reports the subtree-concatenated text; an
    // element's own non-whitespace text (mixed content) is exactly a
    // text that is not the concatenation of its children's texts.
    let all: String = node
        .text()
        .unwrap_or("")
        .chars()
        .filter(|c| !c.is_whitespace())
        .collect();
    let nested: String = children
        .iter()
        .filter_map(|child| child.text())
        .flat_map(str::chars)
        .filter(|c| !c.is_whitespace())
        .collect();
    if all != nested {
        return Err(crate::build::BuildError::Unsupported(format!(
            "mixed-content MathML element <{}> cannot be grafted",
            node.name()
        )));
    }
    for child in &children {
        element
            .children
            .push(Node_::Element(convert_element(child, false)?));
    }
    Ok(element)
}

fn render_molecule(mol: &crate::model::Molecule) -> Render<Element> {
    let mut mrow = Element::new("mrow");
    if let Some(letter) = mol.stereo_letter() {
        mrow.children.push(Node_::Element(Element::text(
            "mtext",
            format!("({letter})-"),
        )));
    }
    if let Some(coef) = &mol.coefficient {
        mrow.children
            .push(Node_::Element(Element::text("mn", coef)));
    }
    for node in &mol.nodes {
        mrow.children.push(render_node(node)?);
    }
    // mhchem typesets the phase as upright text, tight after the
    // formula.
    if let Some(phase) = &mol.phase {
        let spelling = crate::model::PHASE_SPELLINGS
            .iter()
            .find(|(w, _)| *w == phase)
            .map(|(_, s)| *s)
            .ok_or_else(|| crate::build::BuildError::Unsupported(format!("phase {phase:?}")))?;
        mrow.children
            .push(Node_::Element(Element::text("mtext", spelling)));
    }
    // The mhchem phase arrow after the formula: precipitate ↓ (the
    // solid falling out), gas ↑.
    if let Some(state) = &mol.state {
        let glyph = if state == "precipitate" { "↓" } else { "↑" };
        mrow.children
            .push(Node_::Element(Element::text("mo", glyph)));
    }
    Ok(mrow)
}

fn render_half_cell(half: &crate::model::HalfCell) -> Render<Node_> {
    let mut mrow = Element::new("mrow");
    for (index, species) in half.species.iter().enumerate() {
        if index > 0 {
            mrow.children.push(Node_::Element(Element::text("mo", "|")));
        }
        mrow.children
            .push(render_node(&Node::Molecule(species.clone()))?);
    }
    Ok(Node_::Element(mrow))
}

fn render_atom(atom: &crate::model::Atom) -> Element {
    let mut base = Element::mi(&atom.element);
    if let Some(isotope) = &atom.isotope {
        let mut multi = Element::new("mmultiscripts");
        multi.children.push(Node_::Element(base));
        multi.children.push(Node_::Element(Element::new("none")));
        multi.children.push(Node_::Element(Element::new("none")));
        multi
            .children
            .push(Node_::Element(Element::new("mprescripts")));
        // The prescript pair is (left-subscript, left-superscript):
        // the atomic number sits under the mass number — none when
        // absent.
        multi
            .children
            .push(Node_::Element(match atom.atomic_number.as_deref() {
                Some(z) => Element::text("mn", z),
                None => Element::new("none"),
            }));
        multi
            .children
            .push(Node_::Element(Element::text("mn", isotope)));
        base = multi;
    }
    if let Some(lp) = atom.lone_pairs {
        let mut mrow = Element::new("mrow");
        mrow.children.push(Node_::Element(Element::text(
            "mtext",
            ":".repeat(lp as usize),
        )));
        mrow.children.push(Node_::Element(base));
        base = mrow;
    }
    let has_sub = atom.subscript.as_deref().is_some_and(|s| !s.is_empty());
    match (has_sub, super_element(atom)) {
        (true, None) => {
            base = wrap(
                "msub",
                base,
                Element::text("mn", atom.subscript.as_deref().unwrap_or_default()),
            );
        }
        (false, Some(super_node)) => {
            base = wrap("msup", base, super_node);
        }
        (true, Some(super_node)) => {
            let mut msubsup = Element::new("msubsup");
            msubsup.children.push(Node_::Element(base));
            msubsup.children.push(Node_::Element(Element::text(
                "mn",
                atom.subscript.as_deref().unwrap_or_default(),
            )));
            msubsup.children.push(Node_::Element(super_node));
            base = msubsup;
        }
        (false, None) => {}
    }
    if let Some(re_) = atom.radical_electrons {
        let mut mrow = Element::new("mrow");
        mrow.children.push(Node_::Element(base));
        mrow.children.push(Node_::Element(Element::text(
            "mtext",
            ".".repeat(re_ as usize),
        )));
        base = mrow;
    }
    if let Some(rc) = &atom.ring_closures {
        let mut mrow = Element::new("mrow");
        mrow.children.push(Node_::Element(base));
        mrow.children.push(Node_::Element(Element::text("mn", rc)));
        base = mrow;
    }
    base
}

fn wrap(name: &str, base: Element, script: Element) -> Element {
    let mut element = Element::new(name);
    element.children.push(Node_::Element(base));
    element.children.push(Node_::Element(script));
    element
}

// The superscript-style marker: charge > oxidation state > raw
// superscript. None when the atom carries neither.
fn super_element(atom: &crate::model::Atom) -> Option<Element> {
    if let Some(charge) = &atom.charge {
        if let Some(row) = charge_row(charge) {
            return Some(row);
        }
    }
    if let Some(ox) = &atom.oxidation_state {
        let mut mrow = Element::new("mrow");
        mrow.children.push(Node_::Element(Element::mi(ox)));
        return Some(mrow);
    }
    atom.superscript
        .as_ref()
        .map(|sup| Element::text("mn", sup))
}

fn charge_row(charge: &str) -> Option<Element> {
    let bytes = charge.as_bytes();
    let (n, sign) = match (bytes.first(), bytes.last()) {
        (Some(first), Some(last)) if (*last == b'+' || *last == b'-') && first.is_ascii_digit() => {
            (charge.split_at(charge.len() - 1).0, *last)
        }
        (Some(first), Some(last))
            if (*first == b'+' || *first == b'-') && last.is_ascii_digit() =>
        {
            (&charge[1..], *first)
        }
        (Some(only), _) if *only == b'+' || *only == b'-' => ("", *only),
        _ => return None,
    };
    let mut mrow = Element::new("mrow");
    if !n.is_empty() {
        mrow.children.push(Node_::Element(Element::text("mn", n)));
    }
    mrow.children
        .push(Node_::Element(Element::text("mo", sign as char)));
    Some(mrow)
}

fn render_group(group: &crate::model::Group) -> Render<Element> {
    let (open, close) = group.chars();
    let mut mrow = Element::new("mrow");
    mrow.children
        .push(Node_::Element(Element::text("mo", open)));
    for node in &group.nodes {
        mrow.children.push(render_node(node)?);
    }
    mrow.children
        .push(Node_::Element(Element::text("mo", close)));
    Ok(match &group.multiplicity {
        None => mrow,
        Some(mult) => wrap("msub", mrow, Element::text("mn", mult)),
    })
}

fn render_reaction(reaction: &Reaction) -> Render<Element> {
    let mut mrow = Element::new("mrow");
    add_terms(&mut mrow, &reaction.reactants)?;
    mrow.children.push(render_arrow(reaction));
    add_terms(&mut mrow, &reaction.products)?;
    Ok(mrow)
}

fn render_cascade(cascade: &crate::model::ReactionCascade) -> Render<Element> {
    let mut mrow = Element::new("mrow");
    let Some(head) = cascade.steps.first() else {
        return Ok(mrow);
    };
    add_terms(&mut mrow, &head.reactants)?;
    for step in &cascade.steps {
        mrow.children.push(render_arrow(step));
        add_terms(&mut mrow, &step.products)?;
    }
    Ok(mrow)
}

fn render_electron_configuration(ec: &crate::model::ElectronConfiguration) -> Element {
    let mut mrow = Element::new("mrow");
    for (index, (orbital, occupancy)) in ec.orbitals.iter().enumerate() {
        if index > 0 {
            // Orbital separators are non-breaking spaces (IUPAC
            // style), matching the reference formatter.
            mrow.children
                .push(Node_::Element(Element::text("mo", "\u{00A0}")));
        }
        let mut msup = Element::new("msup");
        msup.children.push(Node_::Element(Element::mi(orbital)));
        msup.children
            .push(Node_::Element(Element::text("mn", occupancy)));
        mrow.children.push(Node_::Element(msup));
    }
    mrow
}

fn render_mechanism(mech: &crate::model::Mechanism) -> Element {
    let mut mrow = Element::new("mrow");
    mrow.children.push(Node_::Element(Element::mi("mechanism")));
    if mech.steps.is_empty() && mech.spectators.is_empty() {
        return mrow;
    }
    let mut rows: Vec<Vec<Node_>> = mech
        .steps
        .iter()
        .map(|step| {
            vec![
                Node_::Element(Element::mi(&step.label)),
                Node_::Element(Element::text("mtext", &step.reaction)),
            ]
        })
        .collect();
    for spectator in &mech.spectators {
        rows.push(vec![
            Node_::Element(Element::mi("spectator")),
            Node_::Element(Element::text("mtext", spectator)),
        ]);
    }
    mrow.children.push(Node_::Element(simple_table(rows)));
    mrow
}

/// The crystal: `<mrow><mi>crystal</mi>...<mtable>...</mtable></mrow>`
/// — the leading mi identifies the construct, the tables lay out the
/// cell parameters (greek labels per the reference's CELL_LABELS) and
/// the 1-indexed asymmetric-unit atoms (each rendered through the
/// regular atom rule).
fn render_crystal(crystal: &crate::model::Crystal) -> Element {
    let mut mrow = Element::new("mrow");
    mrow.children.push(Node_::Element(Element::mi("crystal")));
    if let Some(name) = &crystal.name {
        mrow.children.push(Node_::Element(named_bracket(name)));
    }
    let cells: Vec<Vec<Node_>> = crystal
        .cell_params()
        .into_iter()
        .map(|(label, value)| {
            vec![
                Node_::Element(Element::mi(crate::model::Crystal::greek_label(
                    label, "mathml",
                ))),
                Node_::Element(Element::text("mn", value)),
            ]
        })
        .collect();
    if !cells.is_empty() {
        mrow.children.push(Node_::Element(simple_table(cells)));
    }
    if !crystal.atoms.is_empty() {
        let rows: Vec<Vec<Node_>> = crystal
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| {
                vec![
                    Node_::Element(Element::text("mn", index + 1)),
                    Node_::Element(render_atom(atom)),
                ]
            })
            .collect();
        mrow.children.push(Node_::Element(simple_table(rows)));
    }
    mrow
}

/// `[content]` as `<mrow><mo>[</mo><mtext>content</mtext><mo>]</mo></mrow>`
/// — the construct-name bracket (e.g. crystal[NaCl]).
fn named_bracket(content: &str) -> Element {
    let mut mrow = Element::new("mrow");
    mrow.children.push(Node_::Element(Element::text("mo", "[")));
    mrow.children
        .push(Node_::Element(Element::text("mtext", content)));
    mrow.children.push(Node_::Element(Element::text("mo", "]")));
    mrow
}

// -- polymers and biologics (grammar v0.14.0, asciichem-ruby#353) --------

/// Polymer repeat units typeset in bracket notation with the degree
/// of polymerization as a subscript (`[ … ]_n`); block copolymers join
/// their blocks with the adduct `·` connective (the reference's
/// `visit_polymer`).
fn render_polymer(polymer: &crate::model::Polymer) -> Render<Element> {
    let mut mrow = Element::new("mrow");
    mrow.children.push(Node_::Element(Element::mi("polymer")));
    if let Some(name) = &polymer.name {
        mrow.children.push(Node_::Element(named_bracket(name)));
    }
    let fallback = polymer.param("n").map(str::to_string);
    for (index, block) in polymer.blocks.iter().enumerate() {
        if index > 0 {
            mrow.children.push(Node_::Element(Element::text("mo", "·")));
        }
        mrow.children.push(Node_::Element(polymer_block_element(
            block,
            fallback.as_deref(),
        )?));
    }
    Ok(mrow)
}

/// The repeat-unit bracket `[ … ]` with the subscript (the block
/// count, else the polymer's n); `unknown` typesets as an identifier,
/// digits as a number.
fn polymer_block_element(
    block: &crate::model::PolymerBlock,
    fallback_subscript: Option<&str>,
) -> Render<Element> {
    let mut bracket = Element::new("mrow");
    bracket
        .children
        .push(Node_::Element(Element::text("mo", "[")));
    for node in &block.nodes {
        bracket.children.push(render_node(node)?);
    }
    bracket
        .children
        .push(Node_::Element(Element::text("mo", "]")));
    let Some(subscript) = block.count.as_deref().or(fallback_subscript) else {
        return Ok(bracket);
    };
    let mut msub = Element::new("msub");
    msub.children.push(Node_::Element(bracket));
    msub.children
        .push(Node_::Element(subscript_element(subscript)));
    Ok(msub)
}

fn subscript_element(value: &str) -> Element {
    let digits = !value.is_empty() && value.bytes().all(|byte| byte.is_ascii_digit());
    if digits {
        Element::text("mn", value)
    } else {
        Element::mi(value)
    }
}

/// `<mrow><mi>kind</mi>[name]<mrow>token-token-…</mrow></mrow>` — the
/// peptide/nucleic-acid sequence row in chemical order.
fn sequence_construct(keyword: &str, name: Option<&str>, tokens: &[String]) -> Element {
    let mut mrow = Element::new("mrow");
    mrow.children.push(Node_::Element(Element::mi(keyword)));
    if let Some(name) = name {
        mrow.children.push(Node_::Element(named_bracket(name)));
    }
    mrow.children.push(Node_::Element(sequence_row(tokens)));
    mrow
}

fn sequence_row(tokens: &[String]) -> Element {
    let mut mrow = Element::new("mrow");
    for (index, token) in tokens.iter().enumerate() {
        if index > 0 {
            mrow.children.push(Node_::Element(Element::text("mo", "-")));
        }
        mrow.children
            .push(Node_::Element(Element::text("mtext", token)));
    }
    mrow
}

fn add_terms(parent: &mut Element, terms: &[Node]) -> Render<()> {
    for (index, term) in terms.iter().enumerate() {
        if index > 0 {
            parent
                .children
                .push(Node_::Element(Element::text("mo", "+")));
        }
        parent.children.push(render_node(term)?);
    }
    Ok(())
}

fn render_arrow(reaction: &Reaction) -> Node_ {
    let op = Element::text("mo", reaction.arrow_entity());
    let Some(conds) = &reaction.conditions else {
        return Node_::Element(op);
    };
    let above = conds.above.as_deref();
    let below = conds.below.as_deref();
    let Some(above_or_below) = above.or(below) else {
        return Node_::Element(op);
    };
    let _ = above_or_below;
    let name = match (above, below) {
        (Some(_), Some(_)) => "munderover",
        (Some(_), None) => "mover",
        _ => "munder",
    };
    let mut element = Element::new(name);
    element.children.push(Node_::Element(op));
    if let Some(above) = above {
        element.children.push(render_condition(above));
    }
    if let Some(below) = below {
        element.children.push(render_condition(below));
    }
    Node_::Element(element)
}

// Conditions are re-parsed as AsciiChem so `_N`/`^N` render as real
// scripts; prose falls back to plain <mtext>.
fn render_condition(text: &str) -> Node_ {
    if text.is_empty() {
        return Node_::Element(Element::text("mtext", ""));
    }
    let rendered = crate::parse_nodes(text).ok().and_then(|nodes| {
        let mut mrow = Element::new("mrow");
        for node in &nodes {
            mrow.children.push(render_node(node).ok()?);
        }
        Some(Node_::Element(mrow))
    });
    rendered.unwrap_or_else(|| Node_::Element(Element::text("mtext", text)))
}

fn simple_table(rows: Vec<Vec<Node_>>) -> Element {
    let mut table = Element::new("mtable");
    for cells in rows {
        let mut tr = Element::new("mtr");
        for cell in cells {
            let mut td = Element::new("mtd");
            td.children.push(cell);
            tr.children.push(Node_::Element(td));
        }
        table.children.push(Node_::Element(tr));
    }
    table
}

impl Bond {
    fn entity(&self) -> &'static str {
        match self.kind.as_str() {
            "double" => "=",
            "triple" => "≡",
            "quadruple" => "≣",
            "wedge" => "↑",
            "hash" => "↓",
            "dative" => "→",
            "wavy" => "∼",
            "aromatic" => ":",
            _ => "-",
        }
    }
}
