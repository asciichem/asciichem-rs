//! Electrons, half-reactions, and electrochemical cells (grammar
//! v0.12.0, asciichem-grammar#20): the Rust mirror of the Ruby
//! reference electrochemistry specs.
use asciichem::cml::{parse_cml, to_cml};
use asciichem::html::render_formula as render_html;
use asciichem::latex::render_formula as render_latex;
use asciichem::linter;
use asciichem::mathml::render_formula as render_mathml;
use asciichem::model::{Cell, Electron, HalfCell, Molecule, Node, Reaction};
use asciichem::parse_nodes;
use asciichem::svg::render_linear_formula as render_svg;
use asciichem::wire::{from_model_json, to_model_json};

fn text(nodes: &[Node]) -> String {
    nodes
        .iter()
        .map(Node::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

fn parse(source: &str) -> Vec<Node> {
    parse_nodes(source).unwrap_or_else(|error| panic!("parse {source:?}: {error}"))
}

fn electron(node: &Node) -> &Electron {
    match node {
        Node::Electron(electron) => electron,
        other => panic!("expected an electron, got {other}"),
    }
}

#[test]
fn electron_round_trips() {
    let nodes = parse("e^-");
    let e = electron(&nodes[0]);
    assert_eq!(e.charge, "-");
    assert!(e.coefficient.is_none());
    assert_eq!(text(&nodes), "e^-");
}

#[test]
fn positive_electron() {
    let nodes = parse("e^+");
    let e = electron(&nodes[0]);
    assert_eq!(e.charge, "+");
    assert_eq!(e.charge_value(), 1);
    assert_eq!(text(&parse("e^+")), "e^+");
}

#[test]
fn electron_coefficient() {
    let nodes = parse("2e^-");
    let e = electron(&nodes[0]);
    assert_eq!(e.coefficient.as_deref(), Some("2"));
    assert_eq!(e.stoichiometric_coefficient(), 2);
    assert_eq!(text(&parse("2e^-")), "2e^-");
}

#[test]
fn bare_e_rejects() {
    assert!(parse_nodes("e").is_err());
}

#[test]
fn systematic_element_name_not_split() {
    assert!(parse_nodes("Uue").is_err());
}

#[test]
fn non_unit_electron_charge_rejects() {
    assert!(parse_nodes("e^2-").is_err());
}

#[test]
fn electron_formatters() {
    let nodes = parse("e^-");
    assert_eq!(
        render_html(&nodes).unwrap(),
        r#"<span class="asciichem">e<sup>-</sup></span>"#
    );
    assert_eq!(render_latex(&nodes).unwrap(), r"\ce{e^{-}}");
    let mathml = render_mathml(&nodes).unwrap();
    assert!(mathml.contains("<msup>"));
    assert!(mathml.contains(r#"<mi mathvariant="normal">e</mi>"#));
    assert!(mathml.contains("<mo>-</mo>"));
    assert!(render_svg(&nodes).contains("<svg"));
}

#[test]
fn electron_wire_round_trip() {
    let nodes = parse("2e^-");
    let json = to_model_json(&nodes).unwrap();
    assert!(json.contains(r#""type":"electron""#));
    assert!(json.contains(r#""coefficient":"2""#));
    assert!(json.contains(r#""charge":"-""#));
    assert_eq!(text(&from_model_json(&json).unwrap()), "2e^-");
}

#[test]
fn electron_cml_round_trip() {
    let nodes = parse("2e^-");
    let xml = to_cml(&nodes).unwrap();
    let back = parse_cml(&xml).unwrap();
    assert!(matches!(back[0], Node::Electron(_)));
    assert_eq!(text(&back), "2e^-");
}

#[test]
fn half_reaction_parses() {
    let nodes = parse("Fe^3+ + e^- -> Fe^2+");
    let Node::Reaction(reaction) = &nodes[0] else {
        panic!("expected a reaction");
    };
    assert!(matches!(reaction.reactants[0], Node::Molecule(_)));
    assert!(matches!(reaction.reactants[1], Node::Electron(_)));
    assert!(matches!(reaction.products[0], Node::Molecule(_)));
    assert_eq!(text(&nodes), "Fe^3+ + e^- -> Fe^2+");
    let _: &Reaction = reaction;
}

#[test]
fn half_reaction_coefficient_electron() {
    let nodes = parse("Cu^2+ + 2e^- -> Cu(s)");
    let Node::Reaction(reaction) = &nodes[0] else {
        panic!("expected a reaction");
    };
    let Node::Electron(e) = &reaction.reactants[1] else {
        panic!("expected an electron term");
    };
    assert_eq!(e.coefficient.as_deref(), Some("2"));
    assert_eq!(text(&nodes), "Cu^2+ + 2e^- -> Cu(s)");
}

#[test]
fn half_reactions_lint_clean() {
    assert!(linter::run(&parse("Fe^3+ + e^- -> Fe^2+")).is_empty());
    assert!(linter::run(&parse("Cu^2+ + 2e^- -> Cu(s)")).is_empty());
}

#[test]
fn unbalanced_half_reaction_charge_flagged() {
    let messages: Vec<String> = linter::run(&parse("Cu^2+ + e^- -> Cu(s)"))
        .into_iter()
        .map(|d| d.message)
        .collect();
    assert!(
        messages
            .iter()
            .any(|m| m.contains("charge is not balanced")),
        "got {messages:?}"
    );
}

#[test]
fn half_reaction_wire_and_cml_round_trip() {
    let nodes = parse("Fe^3+ + e^- -> Fe^2+");
    let json = to_model_json(&nodes).unwrap();
    assert_eq!(
        text(&from_model_json(&json).unwrap()),
        "Fe^3+ + e^- -> Fe^2+"
    );
    let back = parse_cml(&to_cml(&nodes).unwrap()).unwrap();
    assert_eq!(text(&back), "Fe^3+ + e^- -> Fe^2+");
}

const CELL_TEXT: &str = "Zn(s) | Zn^2+(aq) || Cu^2+(aq) | Cu(s)";

#[test]
fn cell_parses() {
    let nodes = parse(CELL_TEXT);
    let Node::Cell(cell) = &nodes[0] else {
        panic!("expected a cell");
    };
    assert!(matches!(cell.left, HalfCell { .. }));
    let left: Vec<String> = cell
        .left
        .species
        .iter()
        .map(|m| Node::Molecule(m.clone()).to_string())
        .collect();
    assert_eq!(left, vec!["Zn(s)", "Zn^2+(aq)"]);
    let right: Vec<String> = cell
        .right
        .species
        .iter()
        .map(|m| Node::Molecule(m.clone()).to_string())
        .collect();
    assert_eq!(right, vec!["Cu^2+(aq)", "Cu(s)"]);
    assert_eq!(text(&nodes), CELL_TEXT);
}

#[test]
fn cell_canonicalises_whitespace() {
    let compact = "Zn(s)|Zn^2+(aq)||Cu^2+(aq)|Cu(s)";
    assert_eq!(text(&parse(compact)), CELL_TEXT);
}

#[test]
fn half_cell_three_species() {
    let source = "A | B | C || D | E";
    let nodes = parse(source);
    let Node::Cell(cell) = &nodes[0] else {
        panic!("expected a cell");
    };
    assert_eq!(cell.left.species.len(), 3);
    assert_eq!(cell.right.species.len(), 2);
    assert_eq!(text(&nodes), source);
}

#[test]
fn cell_requires_salt_bridge() {
    assert!(parse_nodes("Zn(s) | Zn^2+(aq)").is_err());
}

#[test]
fn cell_rejects_bare_and_dangling_bridge() {
    assert!(parse_nodes("||").is_err());
    assert!(parse_nodes("Zn(s) || Cu(s) ||").is_err());
}

#[test]
fn cell_formatters() {
    let nodes = parse(CELL_TEXT);
    let html = render_html(&nodes).unwrap();
    assert!(html.contains("Zn(s) | Zn<sup>2+</sup>(aq) || Cu<sup>2+</sup>(aq) | Cu(s)"));
    let latex = render_latex(&nodes).unwrap();
    assert!(latex.contains('|') && latex.contains("||"));
    let mathml = render_mathml(&nodes).unwrap();
    assert!(mathml.contains("<mo>|</mo>"));
    assert!(mathml.contains("<mo>||</mo>"));
    assert!(render_svg(&nodes).contains("<svg"));
}

#[test]
fn cell_wire_and_cml_round_trip() {
    let nodes = parse(CELL_TEXT);
    let json = to_model_json(&nodes).unwrap();
    assert!(json.contains(r#""type":"cell""#));
    assert_eq!(text(&from_model_json(&json).unwrap()), CELL_TEXT);
    let back = parse_cml(&to_cml(&nodes).unwrap()).unwrap();
    assert!(matches!(back[0], Node::Cell(_)));
    assert_eq!(text(&back), CELL_TEXT);
}

#[test]
fn cell_type_is_exposed() {
    let nodes = parse(CELL_TEXT);
    let Node::Cell(cell) = &nodes[0] else {
        panic!("expected a cell");
    };
    let _: &Cell = cell;
    let species: &Vec<Molecule> = &cell.left.species;
    assert!(!species.is_empty());
}
