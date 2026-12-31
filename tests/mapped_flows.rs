//! Atom-mapped mechanism flows (#351): a flow endpoint `:N` binds the
//! electron-flow arrow to a reaction atom map (`@map(n)`), validated
//! by the `mechanism_flow` linter check against the step reaction's
//! reaction centre.

use asciichem::linter::{self, Severity};
use asciichem::model::{Mechanism, Node};

const CLEAN_INPUT: &str = "mechanism{\n  s1: C@map(1)-Br@map(2) + O@map(3) -> \
                            C@map(1)-O@map(3) + Br@map(2) | flow: :2 > :3\n}";

fn mechanism_of(text: &str) -> Mechanism {
    match asciichem::parse_nodes(text)
        .expect("input parses")
        .into_iter()
        .next()
    {
        Some(Node::Mechanism(mechanism)) => mechanism,
        other => panic!("not a mechanism: {other:?}"),
    }
}

fn messages(text: &str) -> Vec<(Severity, String)> {
    let nodes = asciichem::parse_nodes(text).expect("input parses");
    linter::run(&nodes)
        .into_iter()
        .map(|diagnostic| (diagnostic.severity, diagnostic.message))
        .collect()
}

fn message(text: &str, severity: Severity) -> String {
    let messages = messages(text);
    assert_eq!(messages.len(), 1, "{messages:?}");
    assert_eq!(messages[0].0, severity, "{messages:?}");
    messages[0].1.clone()
}

// -- parsing and canonical text ------------------------------------------

#[test]
fn binds_map_endpoints_to_atom_map_ids_and_round_trips() {
    let mechanism = mechanism_of(CLEAN_INPUT);
    let flow = &mechanism.steps[0].flows[0];
    assert_eq!(flow.source, ":2");
    assert_eq!(flow.target, ":3");
    assert_eq!(flow.source_map.as_deref(), Some("2"));
    assert_eq!(flow.target_map.as_deref(), Some("3"));
    assert_eq!(asciichem::parse_to_text(CLEAN_INPUT).unwrap(), CLEAN_INPUT);
}

#[test]
fn allows_a_plain_endpoint_beside_a_mapped_endpoint() {
    let text = "mechanism{\n  s1: C@map(1)-Br@map(2) -> C@map(1) + Br@map(2) \
                | flow: C-Br > :1\n}";
    let mechanism = mechanism_of(text);
    let flow = &mechanism.steps[0].flows[0];
    assert_eq!(flow.source, "C-Br");
    assert_eq!(flow.source_map, None);
    assert_eq!(flow.target, ":1");
    assert_eq!(flow.target_map.as_deref(), Some("1"));
    assert_eq!(asciichem::parse_to_text(text).unwrap(), text);
}

#[test]
fn keeps_plain_text_flows_unchanged() {
    let text = "mechanism{\n  s1: A-B -> A + B | flow: A-B > A; B > B-C\n}";
    let mechanism = mechanism_of(text);
    let flows = &mechanism.steps[0].flows;
    assert_eq!(
        flows
            .iter()
            .map(|flow| (flow.source.as_str(), flow.target.as_str()))
            .collect::<Vec<_>>(),
        [("A-B", "A"), ("B", "B-C")]
    );
    assert!(flows.iter().all(|flow| flow.source_map.is_none()));
    assert!(flows.iter().all(|flow| flow.target_map.is_none()));
    assert_eq!(asciichem::parse_to_text(text).unwrap(), text);
}

#[test]
fn only_a_bare_colon_digit_endpoint_is_a_map_reference() {
    let text = "mechanism{\n  s1: A-B -> A + B | flow: :1a > x:1; :9 > :12\n}";
    let mechanism = mechanism_of(text);
    let flows = &mechanism.steps[0].flows;
    assert_eq!(
        (flows[0].source.as_str(), flows[0].source_map.as_deref()),
        (":1a", None)
    );
    assert_eq!(
        (flows[0].target.as_str(), flows[0].target_map.as_deref()),
        ("x:1", None)
    );
    assert_eq!(
        (flows[1].source.as_str(), flows[1].source_map.as_deref()),
        (":9", Some("9"))
    );
    assert_eq!(
        (flows[1].target.as_str(), flows[1].target_map.as_deref()),
        (":12", Some("12"))
    );
    assert_eq!(asciichem::parse_to_text(text).unwrap(), text);
}

// -- wire form -----------------------------------------------------------

fn first_flow_json(text: &str) -> serde_json::Value {
    let model = asciichem::parse_nodes(text).unwrap();
    let json = asciichem::wire::to_model_json(&model).unwrap();
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    value["nodes"][0]["steps"][0]["flows"][0].clone()
}

#[test]
fn emits_atom_map_fields_on_the_wire_and_restores_them() {
    let model = asciichem::parse_nodes(CLEAN_INPUT).unwrap();
    let json = asciichem::wire::to_model_json(&model).unwrap();
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(
        value["nodes"][0]["steps"][0]["flows"][0],
        serde_json::json!({
            "source": ":2",
            "target": ":3",
            "sourceAtomMap": "2",
            "targetAtomMap": "3",
        })
    );
    let restored = asciichem::wire::from_model_json(&json).unwrap();
    assert_eq!(restored, model);
    let text = restored
        .iter()
        .map(|node| node.to_string())
        .collect::<Vec<_>>()
        .join(" ");
    assert_eq!(text, CLEAN_INPUT);
}

#[test]
fn omits_atom_map_fields_for_plain_flows() {
    let text = "mechanism{\n  s1: A-B -> A + B | flow: A-B > A\n}";
    assert_eq!(
        first_flow_json(text),
        serde_json::json!({ "source": "A-B", "target": "A" })
    );
}

#[test]
fn mixed_flow_wire_carries_only_the_mapped_endpoint_field() {
    let text = "mechanism{\n  s1: C@map(1)-Br@map(2) -> C@map(1) + Br@map(2) \
                | flow: C-Br > :1\n}";
    assert_eq!(
        first_flow_json(text),
        serde_json::json!({ "source": "C-Br", "target": ":1", "targetAtomMap": "1" })
    );
}

// -- CML round-trip ------------------------------------------------------

#[test]
fn cml_round_trips_a_mapped_mechanism() {
    let nodes = asciichem::parse_nodes(CLEAN_INPUT).unwrap();
    let xml = asciichem::cml::to_cml(&nodes).unwrap();
    let back = asciichem::cml::parse_cml(&xml).unwrap();
    let text = back
        .iter()
        .map(|node| node.to_string())
        .collect::<Vec<_>>()
        .join(" ");
    assert_eq!(text, CLEAN_INPUT);
}

// -- reaction-centre validation ------------------------------------------

#[test]
fn leaves_a_clean_mapped_mechanism_clean() {
    let nodes = asciichem::parse_nodes(CLEAN_INPUT).unwrap();
    assert_eq!(linter::run(&nodes), []);
}

#[test]
fn flags_a_source_atom_that_keeps_its_bonds() {
    let text = CLEAN_INPUT.replace("flow: :2 > :3", "flow: :1 > :3");
    assert_eq!(
        messages(&text),
        [(
            Severity::Error,
            "flow-source-not-broken: step \"s1\" atom map :1 keeps its bonds \
             (bond order 1 -> 1)"
                .to_string()
        )]
    );
}

#[test]
fn flags_a_target_atom_that_gains_no_bond() {
    let text = CLEAN_INPUT.replace("flow: :2 > :3", "flow: :2 > :1");
    assert_eq!(
        messages(&text),
        [(
            Severity::Error,
            "flow-target-not-formed: step \"s1\" atom map :1 gains no bond \
             (bond order 1 -> 1)"
                .to_string()
        )]
    );
}

#[test]
fn flags_a_source_map_absent_from_the_reactants() {
    let text = CLEAN_INPUT.replace("flow: :2 > :3", "flow: :9 > :3");
    assert_eq!(
        messages(&text),
        [(
            Severity::Error,
            "unmapped-flow: step \"s1\" flow source :9 is not in the reactants".to_string()
        )]
    );
}

#[test]
fn flags_a_target_map_absent_from_the_products() {
    let text = CLEAN_INPUT.replace("flow: :2 > :3", "flow: :2 > :9");
    assert_eq!(
        messages(&text),
        [(
            Severity::Error,
            "unmapped-flow: step \"s1\" flow target :9 is not in the products".to_string()
        )]
    );
}

#[test]
fn warns_on_a_plain_text_flow_without_atom_maps() {
    let text = "mechanism{\n  s1: C-Br -> C + Br | flow: C-Br > C\n}";
    assert_eq!(
        message(text, Severity::Warning),
        "unmapped-flow: step \"s1\" flow C-Br > C has no atom map on \
         source \"C-Br\" and target \"C\""
    );
}

#[test]
fn warns_for_plain_endpoint_and_errors_for_mapped_failure_together() {
    let text = CLEAN_INPUT.replace("flow: :2 > :3", "flow: C-Br > :1");
    assert_eq!(
        messages(&text),
        [
            (
                Severity::Error,
                "flow-target-not-formed: step \"s1\" atom map :1 gains no bond \
                 (bond order 1 -> 1)"
                    .to_string()
            ),
            (
                Severity::Warning,
                "unmapped-flow: step \"s1\" flow C-Br > :1 has no atom map on \
                 source \"C-Br\""
                    .to_string()
            ),
        ]
    );
}

#[test]
fn compares_bond_order_sums_across_double_bonds() {
    let text = "mechanism{\n  s1: C@map(1)=O@map(2) -> C@map(1)-O@map(2) | flow: :1 > :2\n}";
    assert_eq!(
        messages(text),
        [(
            Severity::Error,
            "flow-target-not-formed: step \"s1\" atom map :2 gains no bond \
             (bond order 2 -> 1)"
                .to_string()
        )]
    );
}

#[test]
fn a_plain_flow_never_parses_the_step_reaction() {
    // The reaction is prose, not a reaction: with no mapped endpoint
    // the check never parses it and only warns about the missing maps.
    let text = "mechanism{\n  s1: proton transfer | flow: A > B\n}";
    assert_eq!(
        message(text, Severity::Warning),
        "unmapped-flow: step \"s1\" flow A > B has no atom map on \
         source \"A\" and target \"B\""
    );
}

#[test]
fn unparseable_step_reaction_with_mapped_flow_reports_missing_maps() {
    // A mapped flow on a step whose reaction does not parse: both
    // sides are empty, so each mapped endpoint is absent.
    let text = "mechanism{\n  s1: proton transfer | flow: :1 > :2\n}";
    assert_eq!(
        messages(text),
        [
            (
                Severity::Error,
                "unmapped-flow: step \"s1\" flow source :1 is not in the reactants".to_string()
            ),
            (
                Severity::Error,
                "unmapped-flow: step \"s1\" flow target :2 is not in the products".to_string()
            ),
        ]
    );
}

#[test]
fn diagnostics_carry_the_mechanism_node_label() {
    let text = CLEAN_INPUT.replace("flow: :2 > :3", "flow: :1 > :3");
    let nodes = asciichem::parse_nodes(&text).unwrap();
    let diagnostics = linter::run(&nodes);
    assert_eq!(
        diagnostics[0].label.as_deref(),
        Some("Mechanism(1 steps)"),
        "{diagnostics:?}"
    );
}
