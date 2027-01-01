//! Polymers and biologics (grammar v0.14.0, asciichem-ruby#353): the
//! Rust mirror of the Ruby reference polymer, peptide, nucleic-acid,
//! and HELM specs — parsing, validation, canonical text round-trip,
//! wire JSON, renderers, CML, linter diagnostics, identity posture,
//! and the HELM ingest/egress edge.
use asciichem::cml::{parse_cml, to_cml};
use asciichem::helm;
use asciichem::html::render_formula as render_html;
use asciichem::latex::render_formula as render_latex;
use asciichem::linter::{self, Severity};
use asciichem::mathml::render_formula as render_mathml;
use asciichem::model::{Node, NucleicAcid, NucleicBase, Peptide, PeptideResidue, Polymer};
use asciichem::svg::{
    render_formula as render_structural_svg, render_linear_formula as render_svg,
};
use asciichem::wire::{from_model_json, to_model_json};
use asciichem::ParseError;

fn parse(source: &str) -> Vec<Node> {
    asciichem::parse_nodes(source).unwrap_or_else(|error| panic!("parse {source:?}: {error}"))
}

fn text(nodes: &[Node]) -> String {
    nodes
        .iter()
        .map(Node::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

fn parse_error(source: &str) -> String {
    match asciichem::parse_nodes(source) {
        Ok(nodes) => panic!("expected {source:?} to be rejected, got {nodes:?}"),
        Err(ParseError { message }) => message,
    }
}

fn polymer_of(nodes: &[Node]) -> &Polymer {
    match &nodes[0] {
        Node::Polymer(polymer) => polymer,
        other => panic!("expected a polymer, got {other:?}"),
    }
}

fn peptide_of(nodes: &[Node]) -> &Peptide {
    match &nodes[0] {
        Node::Peptide(peptide) => peptide,
        other => panic!("expected a peptide, got {other:?}"),
    }
}

fn nucleic_of(nodes: &[Node]) -> &NucleicAcid {
    match &nodes[0] {
        Node::NucleicAcid(node) => node,
        other => panic!("expected a nucleic acid, got {other:?}"),
    }
}

fn json_of(source: &str) -> serde_json::Value {
    let nodes = parse(source);
    serde_json::from_str(&to_model_json(&nodes).expect("wire emits")).expect("valid JSON")
}

fn errors_of(source: &str) -> Vec<linter::Diagnostic> {
    linter::run(&parse(source))
        .into_iter()
        .filter(|diagnostic| diagnostic.severity == Severity::Error)
        .collect()
}

fn messages_of(source: &str) -> Vec<String> {
    errors_of(source).into_iter().map(|d| d.message).collect()
}

// -- polymer parsing -----------------------------------------------------

#[test]
fn parses_a_single_repeat_unit_polymer_with_params() {
    let nodes = parse("polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}");
    let node = polymer_of(&nodes);
    assert_eq!(node.name.as_deref(), Some("PE"));
    assert_eq!(
        node.params,
        vec![
            ("n".to_string(), "1000".to_string()),
            ("head".to_string(), "H".to_string()),
            ("tail".to_string(), "H".to_string()),
        ]
    );
    let keys: Vec<&str> = node.params.iter().map(|(key, _)| key.as_str()).collect();
    assert_eq!(keys, ["n", "head", "tail"]);
    assert_eq!(node.blocks.len(), 1);
    let block = &node.blocks[0];
    assert!(block.name.is_none());
    assert!(block.count.is_none());
    assert_eq!(block.nodes, parse("CH_2-CH_2"));
}

#[test]
fn parses_a_polymer_without_a_name_or_params() {
    let nodes = parse("polymer{CH_2-CH_2}");
    let node = polymer_of(&nodes);
    assert!(node.name.is_none());
    assert!(node.params.is_empty());
    assert_eq!(node.blocks.len(), 1);
}

#[test]
fn keeps_authored_params_order_and_does_not_synthesize_defaults() {
    let nodes = parse("polymer[PEG](tail=OH,n=45){CH_2-CH_2-O}");
    let node = polymer_of(&nodes);
    let keys: Vec<&str> = node.params.iter().map(|(key, _)| key.as_str()).collect();
    assert_eq!(keys, ["tail", "n"]);
    assert_eq!(
        node.params,
        vec![
            ("tail".to_string(), "OH".to_string()),
            ("n".to_string(), "45".to_string()),
        ]
    );
}

#[test]
fn accepts_every_authorable_parameter_key() {
    let nodes = parse(
        "polymer[P](n=10,head=H,tail=OH,dispersity=1.1,tacticity=atactic,type=block,ratio=1:1){CH_2-CH_2}",
    );
    let node = polymer_of(&nodes);
    assert_eq!(
        node.params,
        vec![
            ("n".to_string(), "10".to_string()),
            ("head".to_string(), "H".to_string()),
            ("tail".to_string(), "OH".to_string()),
            ("dispersity".to_string(), "1.1".to_string()),
            ("tacticity".to_string(), "atactic".to_string()),
            ("type".to_string(), "block".to_string()),
            ("ratio".to_string(), "1:1".to_string()),
        ]
    );
}

#[test]
fn parses_block_copolymers_split_on_the_adduct_connective_at_brace_depth_zero() {
    let src = "polymer[PS-b-PMMA](n=2){block[PS](n=100){CH_2-CH(C_6H_5)} . block[PMMA](n=200){CH_2-C(CH_3)(CO_2CH_3)}}";
    let nodes = parse(src);
    let node = polymer_of(&nodes);
    assert_eq!(node.blocks.len(), 2);
    let names: Vec<Option<&str>> = node.blocks.iter().map(|b| b.name.as_deref()).collect();
    assert_eq!(names, [Some("PS"), Some("PMMA")]);
    let counts: Vec<Option<&str>> = node.blocks.iter().map(|b| b.count.as_deref()).collect();
    assert_eq!(counts, [Some("100"), Some("200")]);
    assert_eq!(node.blocks[0].nodes, parse("CH_2-CH(C_6H_5)"));
}

#[test]
fn parses_a_multiline_block_copolymer_body() {
    let src = "polymer[PS-b-PMMA](n=2){\n  block[PS](n=100){CH_2-CH_2} . block[PMMA](n=200){CH_2-CH_3}\n}";
    let nodes = parse(src);
    let node = polymer_of(&nodes);
    let names: Vec<Option<&str>> = node.blocks.iter().map(|b| b.name.as_deref()).collect();
    assert_eq!(names, [Some("PS"), Some("PMMA")]);
}

#[test]
fn parses_a_block_list_inside_nested_repeat_unit_braces_without_splitting_them() {
    let nodes = parse("polymer[A](n=2){block[A1](n=5){(CH_2)_2} . block[A2](n=6){CH(Cl)}}");
    let node = polymer_of(&nodes);
    let names: Vec<Option<&str>> = node.blocks.iter().map(|b| b.name.as_deref()).collect();
    assert_eq!(names, [Some("A1"), Some("A2")]);
    assert_eq!(node.blocks[0].nodes, parse("(CH_2)_2"));
}

#[test]
fn parses_a_single_named_block_without_splitting() {
    let nodes = parse("polymer[PE](n=3){block[PS](n=100){CH_2-CH_2}}");
    let node = polymer_of(&nodes);
    assert_eq!(node.blocks.len(), 1);
    assert_eq!(node.blocks[0].name.as_deref(), Some("PS"));
    assert_eq!(node.blocks[0].count.as_deref(), Some("100"));
}

#[test]
fn keeps_an_authored_block_count_for_the_linter_to_judge() {
    let nodes = parse("polymer[PE](n=3){block[PS](n=x){CH_2-CH_2}}");
    let node = polymer_of(&nodes);
    assert_eq!(node.blocks[0].count.as_deref(), Some("x"));
}

// -- polymer validation --------------------------------------------------

#[test]
fn rejects_an_unknown_outer_parameter_key() {
    let message = parse_error("polymer[PE](n=10,foo=bar){CH_2-CH_2}");
    assert!(
        message.contains("polymer parameter \"foo\" is not supported"),
        "{message}"
    );
    assert!(message.contains("allowed: n, head, tail, dispersity, tacticity, type, ratio"));
}

#[test]
fn rejects_a_malformed_parameter_missing_equals() {
    let message = parse_error("polymer[PE](n){CH_2-CH_2}");
    assert!(
        message.contains("polymer parameter \"n\" must be written as key=value"),
        "{message}"
    );
}

#[test]
fn rejects_an_empty_parameter_value() {
    let message = parse_error("polymer[PE](head=){CH_2-CH_2}");
    assert!(
        message.contains("polymer parameter \"head\" has an empty value"),
        "{message}"
    );
}

#[test]
fn rejects_a_missing_body() {
    let message = parse_error("polymer[PE](n=10)");
    assert!(message.contains("polymer body is required"), "{message}");
}

#[test]
fn rejects_an_empty_body() {
    let message = parse_error("polymer[PE](n=10){}");
    assert!(message.contains("polymer body is required"), "{message}");
}

#[test]
fn rejects_an_invalid_repeat_unit_fragment() {
    assert!(asciichem::parse_nodes("polymer[PE](n=10){H_(}").is_err());
}

#[test]
fn rejects_a_malformed_block() {
    let message = parse_error("polymer[PE](n=2){blockX{CH_2}}");
    assert!(message.contains("malformed polymer block"), "{message}");
}

#[test]
fn rejects_an_unknown_block_parameter_key() {
    let message = parse_error("polymer[PE](n=2){block[PS](m=1){CH_2}}");
    assert!(
        message.contains("polymer block parameter \"m\" is not supported"),
        "{message}"
    );
    assert!(message.contains("allowed: n"), "{message}");
}

#[test]
fn rejects_an_empty_block_in_the_block_list() {
    let message = parse_error("polymer[PE](n=2){block[PS](n=1){CH_2} .  . block[PT](n=1){CH_3}}");
    assert!(message.contains("empty block"), "{message}");
}

#[test]
fn rejects_a_malformed_block_body() {
    assert!(asciichem::parse_nodes("polymer[PE](n=2){block[PS](n=1){H_(}}").is_err());
}

#[test]
fn rejects_bare_and_incomplete_polymer_literals() {
    assert!(parse_error("polymer").contains("polymer body is required"));
    assert!(parse_error("polymer[PE]").contains("polymer body is required"));
}

// -- polymer canonical text ---------------------------------------------

#[test]
fn polymer_round_trips_canonical_text() {
    for source in [
        "polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}",
        "polymer[PEG](n=45,head=CH_3,tail=OH){CH_2-CH_2-O}",
        "polymer[PVC](n=800){CH_2-CH(Cl)}",
        "polymer[PS-b-PMMA](n=2){block[PS](n=100){CH_2-CH(C_6H_5)} . block[PMMA](n=200){CH_2-C(CH_3)(CO_2CH_3)}}",
        "polymer[PE](n=3){block[PS](n=100){CH_2-CH_2}}",
        "polymer[PE]{CH_2-CH_2}",
        "H_2O polymer[PE](n=10){CH_2-CH_2}",
    ] {
        assert_eq!(text(&parse(source)), source);
    }
}

#[test]
fn polymer_emits_params_in_canonical_order_regardless_of_authored_order() {
    assert_eq!(
        text(&parse("polymer[PEG](tail=OH,n=45,head=CH_3){CH_2-CH_2-O}")),
        "polymer[PEG](n=45,head=CH_3,tail=OH){CH_2-CH_2-O}"
    );
}

#[test]
fn polymer_omits_name_and_params_when_absent() {
    assert_eq!(
        text(&parse("polymer[PE]{CH_2-CH_2}")),
        "polymer[PE]{CH_2-CH_2}"
    );
    assert_eq!(
        text(&parse("polymer(n=5){CH_2-CH_2}")),
        "polymer(n=5){CH_2-CH_2}"
    );
    assert_eq!(text(&parse("polymer{CH_2-CH_2}")), "polymer{CH_2-CH_2}");
}

#[test]
fn polymer_normalises_body_whitespace() {
    assert_eq!(
        text(&parse("polymer[PE](n=10){ CH_2-CH_2 }")),
        "polymer[PE](n=10){CH_2-CH_2}"
    );
}

// -- polymer model and wire contract -------------------------------------

#[test]
fn polymer_labels_diagnostics_with_the_polymer_name() {
    assert_eq!(
        polymer_of(&parse("polymer[PE](n=10){CH_2-CH_2}")).diagnostic_label(),
        "Polymer(PE)"
    );
    assert_eq!(
        polymer_of(&parse("polymer(n=10){CH_2-CH_2}")).diagnostic_label(),
        "Polymer(unnamed)"
    );
}

#[test]
fn polymer_emits_the_v1_wire_shape() {
    let json = json_of("polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}");
    let node = &json["nodes"][0];
    assert_eq!(node["type"], "polymer");
    assert_eq!(node["name"], "PE");
    assert_eq!(node["params"]["n"], "1000");
    assert_eq!(node["params"]["head"], "H");
    assert_eq!(node["params"]["tail"], "H");
    assert_eq!(node["blocks"].as_array().expect("blocks").len(), 1);
    let block = &node["blocks"][0];
    assert!(block.get("name").is_none());
    assert!(block.get("count").is_none());
    assert_eq!(block["nodes"][0]["type"], "molecule");
}

#[test]
fn polymer_omits_params_when_none_are_authored() {
    let json = json_of("polymer{CH_2-CH_2}");
    let node = &json["nodes"][0];
    assert!(node.get("params").is_none());
    assert!(node.get("name").is_none());
}

#[test]
fn polymer_emits_block_names_and_counts() {
    let json = json_of(
        "polymer[PS-b-PMMA](n=2){block[PS](n=100){CH_2-CH_2} . block[PMMA](n=200){CH_2-CH_3}}",
    );
    let blocks = json["nodes"][0]["blocks"].as_array().expect("blocks");
    let pairs: Vec<(String, String)> = blocks
        .iter()
        .map(|block| {
            (
                block["name"].as_str().unwrap_or_default().to_string(),
                block["count"].as_str().unwrap_or_default().to_string(),
            )
        })
        .collect();
    assert_eq!(
        pairs,
        [
            ("PS".to_string(), "100".to_string()),
            ("PMMA".to_string(), "200".to_string()),
        ]
    );
}

#[test]
fn polymer_round_trips_losslessly_through_model_json() {
    for source in [
        "polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}",
        "polymer[PS-b-PMMA](n=2){block[PS](n=100){CH_2-CH(C_6H_5)} . block[PMMA](n=200){CH_2-C(CH_3)(CO_2CH_3)}}",
        "polymer[PE]{CH_2-CH_2}",
        "H_2O polymer[PE](n=10){CH_2-CH_2}",
    ] {
        let nodes = parse(source);
        let json = to_model_json(&nodes).expect("wire emits");
        let restored = from_model_json(&json).expect("wire ingests");
        assert_eq!(text(&restored), source);
        assert_eq!(restored, nodes);
    }
}

#[test]
fn polymer_wire_keeps_authored_param_order() {
    let json = json_of("polymer[PEG](tail=OH,n=45){CH_2-CH_2-O}");
    let params = json["nodes"][0]["params"]
        .as_object()
        .expect("params object");
    let keys: Vec<&str> = params.keys().map(String::as_str).collect();
    assert_eq!(keys, ["tail", "n"]);
}

// -- polymer renderers ---------------------------------------------------

#[test]
fn polymer_renders_mathml_repeat_unit_bracket_notation_with_a_subscript() {
    let xml =
        render_mathml(&parse("polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}")).expect("renders");
    assert!(
        xml.contains(r#"<mi mathvariant="normal">polymer</mi>"#),
        "{xml}"
    );
    assert!(xml.contains("<mtext>PE</mtext>"), "{xml}");
    assert!(xml.contains("<msub>"), "{xml}");
    assert!(xml.contains("<mn>1000</mn>"), "{xml}");
}

#[test]
fn polymer_renders_mathml_blocks_joined_by_the_adduct_connective() {
    let xml = render_mathml(&parse(
        "polymer[PS-b-PMMA](n=2){block[PS](n=100){CH_2-CH_2} . block[PMMA](n=200){CH_2-CH_3}}",
    ))
    .expect("renders");
    assert!(xml.contains("·"), "{xml}");
    assert!(xml.contains("<mn>100</mn>"), "{xml}");
    assert!(xml.contains("<mn>200</mn>"), "{xml}");
}

#[test]
fn polymer_typesets_unknown_n_as_an_identifier_subscript() {
    let xml = render_mathml(&parse("polymer[PE](n=unknown){CH_2-CH_2}")).expect("renders");
    assert!(xml.contains("<msub>"), "{xml}");
    assert!(
        xml.contains(r#"<mi mathvariant="normal">unknown</mi>"#),
        "{xml}"
    );
}

#[test]
fn polymer_renders_html_bracket_notation_with_a_subscript() {
    let html =
        render_html(&parse("polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}")).expect("renders");
    assert!(html.contains(r#"class="asciichem-polymer""#), "{html}");
    assert!(
        html.contains("[CH<sub>2</sub>-CH<sub>2</sub>]<sub>1000</sub>"),
        "{html}"
    );
}

#[test]
fn polymer_renders_html_blocks_joined_by_the_middot_connective() {
    let html = render_html(&parse(
        "polymer[P](n=2){block[A](n=10){CH_2} . block[B](n=20){CH_3}}",
    ))
    .expect("renders");
    assert!(html.contains("&middot;"), "{html}");
    assert!(html.contains("<sub>10</sub>"), "{html}");
    assert!(html.contains("<sub>20</sub>"), "{html}");
}

#[test]
fn polymer_renders_latex_bracket_notation_with_a_subscript() {
    let tex =
        render_latex(&parse("polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}")).expect("renders");
    assert!(tex.contains("\\text{polymer}"), "{tex}");
    assert!(tex.contains("[PE]"), "{tex}");
    assert!(tex.contains("[CH2-CH2]_{1000}"), "{tex}");
}

#[test]
fn polymer_renders_latex_blocks_with_the_cdot_connective() {
    let tex = render_latex(&parse(
        "polymer[P](n=2){block[A](n=10){CH_2} . block[B](n=20){CH_3}}",
    ))
    .expect("renders");
    assert!(tex.contains("\\cdot "), "{tex}");
    assert!(tex.contains("_{10}"), "{tex}");
    assert!(tex.contains("_{20}"), "{tex}");
}

#[test]
fn polymer_renders_linear_svg_repeat_unit_glyph_text() {
    let svg = render_svg(&parse("polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}"));
    assert!(svg.contains("<svg"), "{svg}");
    assert!(svg.contains("[CH_2-CH_2]_1000"), "{svg}");
}

#[test]
fn polymer_renders_structural_svg_via_the_linear_fallback() {
    let svg = render_structural_svg(&parse("polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}"));
    assert!(svg.contains("<svg"), "{svg}");
    assert!(svg.contains("[CH_2-CH_2]_1000"), "{svg}");
}

#[test]
fn polymer_renders_jats_without_raising() {
    assert!(asciichem::jats::render_formula(&parse(
        "polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}"
    ))
    .is_ok());
}

#[test]
fn polymer_output_is_deterministic_across_runs() {
    let src =
        "polymer[PS-b-PMMA](n=2){block[PS](n=100){CH_2-CH_2} . block[PMMA](n=200){CH_2-CH_3}}";
    let nodes = parse(src);
    for render in [
        render_mathml as fn(&[Node]) -> Result<String, ParseError>,
        render_html,
        render_latex,
    ] {
        assert_eq!(render(&nodes).unwrap(), render(&nodes).unwrap());
    }
    assert_eq!(render_svg(&nodes), render_svg(&nodes));
    assert_eq!(to_cml(&nodes).unwrap(), to_cml(&nodes).unwrap());
    assert_eq!(
        to_model_json(&nodes).unwrap(),
        to_model_json(&nodes).unwrap()
    );
}

// -- polymer CML ---------------------------------------------------------

#[test]
fn polymer_round_trips_through_cml() {
    for source in [
        "polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}",
        "polymer[PVC](n=800){CH_2-CH(Cl)}",
        "polymer[PS-b-PMMA](n=2){block[PS](n=100){CH_2-CH(C_6H_5)} . block[PMMA](n=200){CH_2-C(CH_3)(CO_2CH_3)}}",
        "polymer[PE]{CH_2-CH_2}",
        "H_2O polymer[PE](n=10){CH_2-CH_2}",
    ] {
        let nodes = parse(source);
        let xml = to_cml(&nodes).expect("emits CML");
        let back = parse_cml(&xml).expect("reads CML back");
        assert_eq!(text(&back), source);
    }
}

#[test]
fn polymer_rides_the_aci_polymer_channel() {
    let xml = to_cml(&parse("polymer[PE](n=10){CH_2-CH_2}")).expect("emits CML");
    assert!(xml.contains("<aci:polymer"), "{xml}");
    assert!(
        xml.contains(r#"xmlns:aci="https://asciichem.org/cml-ext""#),
        "{xml}"
    );
}

// -- polymer linter ------------------------------------------------------

#[test]
fn polymer_passes_with_a_positive_integer_n() {
    assert!(errors_of("polymer[PE](n=1000){CH_2-CH_2}").is_empty());
}

#[test]
fn polymer_passes_with_n_unknown() {
    assert!(errors_of("polymer[PE](n=unknown){CH_2-CH_2}").is_empty());
}

#[test]
fn polymer_reports_a_missing_n() {
    assert_eq!(
        messages_of("polymer[PE]{CH_2-CH_2}"),
        ["polymer PE needs a degree of polymerization (n=positive integer or unknown)"]
    );
}

#[test]
fn polymer_reports_zero_as_an_invalid_degree_of_polymerization() {
    assert_eq!(
        messages_of("polymer[PE](n=0){CH_2-CH_2}"),
        [r#"polymer PE has invalid degree of polymerization "0" (n=positive integer or unknown)"#]
    );
}

#[test]
fn polymer_reports_a_leading_zero_degree_of_polymerization() {
    assert_eq!(
        messages_of("polymer[PE](n=007){CH_2-CH_2}"),
        [
            r#"polymer PE has invalid degree of polymerization "007" (n=positive integer or unknown)"#
        ]
    );
}

#[test]
fn polymer_reports_a_non_numeric_degree_of_polymerization() {
    assert_eq!(
        messages_of("polymer[PE](n=many){CH_2-CH_2}"),
        [
            r#"polymer PE has invalid degree of polymerization "many" (n=positive integer or unknown)"#
        ]
    );
}

#[test]
fn polymer_reports_an_invalid_block_count() {
    assert_eq!(
        messages_of("polymer[PE](n=2){block[PS](n=x){CH_2-CH_2}}"),
        [r#"polymer PE has invalid block count "x" (positive integer or unknown)"#]
    );
}

#[test]
fn polymer_accepts_unknown_block_count_and_plain_uncounted_block() {
    assert!(errors_of("polymer[PE](n=2){block[PS](n=unknown){CH_2-CH_2}}").is_empty());
    assert!(errors_of("polymer[PE](n=2){block[PS]{CH_2-CH_2}}").is_empty());
}

#[test]
fn polymer_names_an_unnamed_polymer_in_the_diagnostic() {
    let diagnostics = errors_of("polymer{CH_2-CH_2}");
    assert_eq!(diagnostics[0].label.as_deref(), Some("Polymer(unnamed)"));
}

#[test]
fn polymer_does_not_run_element_or_valence_checks_inside_repeat_units() {
    // `Xx` inside a repeat unit is not walked: repeat-unit boundaries
    // are not traversed.
    assert!(linter::run(&parse("polymer[PE](n=10){Xx-Xx}")).is_empty());
}

// -- polymer identity ----------------------------------------------------

#[test]
fn polymer_rejects_inchi_derivation_by_name() {
    let nodes = parse("polymer[PE](n=unknown){CH_2-CH_2}");
    assert_eq!(
        asciichem::identity::not_inchi_able_kind(&nodes[0]),
        Some("polymer")
    );
    let error = asciichem::identity::reject_not_inchi_able(&nodes[0]).expect_err("rejects");
    assert_eq!(error.message(), "not InChI-able: polymer");
}

#[test]
fn polymer_identity_cli_prints_the_sequence_identity() {
    let cli = run_cli(&["identity", "-i", "polymer[PE](n=10){CH_2-CH_2}"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout,
        "sequence-sha256: 61d136f2323796a6ce9e88803f48b2a42ad792f8e429feac91a7027300f885c6\n"
    );
    assert_eq!(cli.stderr, "");
}

#[test]
fn identity_cli_prints_sequence_identity_for_all_three_kinds() {
    for (source, digest, helm) in [
        (
            "polymer[PE](n=10){CH_2-CH_2}",
            "61d136f2323796a6ce9e88803f48b2a42ad792f8e429feac91a7027300f885c6",
            None,
        ),
        (
            "peptide(direction=N->C){Ala-Gly}",
            "52fd2646260d209599bc94ac74603595599a3ce08b3a925f7a3efc190a3ea7ed",
            Some("PEPTIDE1{A.G}$$$$V2.0"),
        ),
        (
            "nucleic[DNA](direction=5->3){A-G-C-T}",
            "8a92727d75b48ddb09eafc7a7e8e0834f7c175367c80a5cf9ac5a95d7ef43c08",
            Some("DNA1{d(A)P.d(G)P.d(C)P.d(T)P}$$$$V2.0"),
        ),
    ] {
        let cli = run_cli(&["identity", "-i", source]);
        assert_eq!(cli.code, 0, "{source}: {}", cli.stderr);
        let mut expected = format!("sequence-sha256: {digest}\n");
        if let Some(helm) = helm {
            expected.push_str(&format!("helm: {helm}\n"));
        }
        assert_eq!(cli.stdout, expected, "{source}");
        assert_eq!(cli.stderr, "", "{source}");
    }
}

// -- peptide parsing -----------------------------------------------------

#[test]
fn parses_a_peptide_sequence_with_name_direction_and_caps() {
    let nodes = parse("peptide[glucagon](direction=N->C,N=H,C=OH){His-Ser-Gln-Gly}");
    let node = peptide_of(&nodes);
    assert_eq!(node.name.as_deref(), Some("glucagon"));
    assert_eq!(node.direction, "N->C");
    assert_eq!(node.n_cap.as_deref(), Some("H"));
    assert_eq!(node.c_cap.as_deref(), Some("OH"));
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["His", "Ser", "Gln", "Gly"]);
    assert!(node.residues.iter().all(|r| r.modification.is_none()));
}

#[test]
fn peptide_defaults_direction_to_n_to_c() {
    let nodes = parse("peptide{His-Ser}");
    let node = peptide_of(&nodes);
    assert_eq!(node.direction, "N->C");
    assert!(node.name.is_none());
    assert!(node.n_cap.is_none());
    assert!(node.c_cap.is_none());
}

#[test]
fn peptide_accepts_direction_c_to_n_and_keeps_residue_order_authored() {
    let nodes = parse("peptide(direction=C->N){Ala-Gly}");
    let node = peptide_of(&nodes);
    assert_eq!(node.direction, "C->N");
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Gly"]);
    let n_to_c: Vec<&str> = node
        .n_to_c_residues()
        .iter()
        .map(|r| r.code.as_str())
        .collect();
    assert_eq!(n_to_c, ["Gly", "Ala"]);
}

#[test]
fn peptide_parses_d_residues_as_prefix_modifications() {
    let nodes = parse("peptide[d-Ala-d-Ala](direction=N->C){D-Ala-D-Ala}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Ala"]);
    let mods: Vec<Option<&str>> = node
        .residues
        .iter()
        .map(|r| r.modification.as_deref())
        .collect();
    assert_eq!(mods, [Some("D"), Some("D")]);
    assert_eq!(
        node.residues[0],
        PeptideResidue {
            code: "Ala".to_string(),
            modification: Some("D".to_string()),
        }
    );
}

#[test]
fn peptide_parses_n_terminal_acetylation_and_c_terminal_amidation() {
    let nodes = parse("peptide(direction=N->C){Ac-Ala-Gly-Ala-NH2}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Gly", "Ala"]);
    let mods: Vec<Option<&str>> = node
        .residues
        .iter()
        .map(|r| r.modification.as_deref())
        .collect();
    assert_eq!(mods, [Some("Ac"), None, Some("NH2")]);
}

#[test]
fn peptide_parses_every_supported_prefix_and_suffix_modification() {
    let nodes =
        parse("peptide(direction=N->C){D-Ala-L-Ala-Ac-Ala-Boc-Ala-Fmoc-Ala-Ala-OH-Ala-NH2}");
    let node = peptide_of(&nodes);
    let mods: Vec<&str> = node
        .residues
        .iter()
        .map(|r| r.modification.as_deref().unwrap_or_default())
        .collect();
    assert_eq!(mods, ["D", "L", "Ac", "Boc", "Fmoc", "OH", "NH2"]);
    assert!(node.residues.iter().all(|r| r.code == "Ala"));
}

#[test]
fn peptide_accepts_the_twenty_standard_residues_plus_sec_and_pyl() {
    let codes = [
        "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile", "Leu", "Lys", "Met",
        "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val", "Sec", "Pyl",
    ];
    let source = format!("peptide(direction=N->C){{{}}}", codes.join("-"));
    let nodes = parse(&source);
    let node = peptide_of(&nodes);
    let parsed: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(parsed, codes);
}

#[test]
fn peptide_normalises_whitespace_around_separators() {
    let nodes = parse("peptide(direction=N->C){ His - Ser - Gln }");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["His", "Ser", "Gln"]);
}

#[test]
fn peptide_accepts_one_letter_residue_codes_and_maps_them_to_three_letter_codes() {
    let nodes = parse("peptide(direction=N->C){H-S-Q-G}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["His", "Ser", "Gln", "Gly"]);
    assert!(node.residues.iter().all(|r| r.modification.is_none()));
}

#[test]
fn peptide_maps_all_22_one_letter_codes_including_sec_and_pyl() {
    let nodes = parse("peptide{A-R-N-D-C-Q-E-G-H-I-L-K-M-F-P-S-T-W-Y-V-U-O}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(
        codes,
        [
            "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile", "Leu", "Lys",
            "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val", "Sec", "Pyl"
        ]
    );
}

#[test]
fn peptide_supports_prefix_and_suffix_modifiers_on_one_letter_residues() {
    let nodes = parse("peptide(direction=N->C){D-Ala-Ac-G-S-NH2-A-U}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Gly", "Ser", "Ala", "Sec"]);
    let mods: Vec<Option<&str>> = node
        .residues
        .iter()
        .map(|r| r.modification.as_deref())
        .collect();
    assert_eq!(mods, [Some("D"), Some("Ac"), Some("NH2"), None, None]);
}

#[test]
fn peptide_resolves_d_l_as_residues_before_one_letter_tokens_and_modifiers_before_three_letter_tokens(
) {
    // D-Ala is the D modification (three-letter residue follows).
    let nodes = parse("peptide(direction=N->C){D-Ala-G}");
    let node = peptide_of(&nodes);
    let pairs: Vec<(&str, Option<&str>)> = node
        .residues
        .iter()
        .map(|r| (r.code.as_str(), r.modification.as_deref()))
        .collect();
    assert_eq!(pairs, [("Ala", Some("D")), ("Gly", None)]);

    // D-A-G is Asp-Ala-Gly (one-letter tokens follow).
    let nodes = parse("peptide(direction=N->C){D-A-G}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Asp", "Ala", "Gly"]);

    let nodes = parse("peptide(direction=N->C){A-D}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Asp"]);

    let nodes = parse("peptide(direction=N->C){L}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Leu"]);
}

#[test]
fn peptide_canonicalises_one_letter_input_to_three_letter_text() {
    assert_eq!(
        text(&parse("peptide{A-G}")),
        "peptide(direction=N->C){Ala-Gly}"
    );
}

// -- peptide validation --------------------------------------------------

#[test]
fn peptide_rejects_an_unknown_residue_token_naming_the_token() {
    let message = parse_error("peptide(direction=N->C){His-Xyz-Gln}");
    assert!(
        message.contains("unknown peptide residue \"Xyz\""),
        "{message}"
    );
    assert!(
        message.contains("a one-letter code such as A, G, S"),
        "{message}"
    );
}

#[test]
fn peptide_rejects_an_unknown_one_letter_residue() {
    let message = parse_error("peptide(direction=N->C){A-B-G}");
    assert!(
        message.contains("unknown peptide residue \"B\""),
        "{message}"
    );
}

#[test]
fn peptide_rejects_lowercase_residue_codes() {
    let message = parse_error("peptide(direction=N->C){his}");
    assert!(
        message.contains("unknown peptide residue \"his\""),
        "{message}"
    );
}

#[test]
fn peptide_rejects_an_unknown_direction() {
    let message = parse_error("peptide(direction=5->3){Ala}");
    assert!(
        message.contains("peptide direction \"5->3\" is not supported"),
        "{message}"
    );
    assert!(message.contains("allowed: N->C, C->N"), "{message}");
}

#[test]
fn peptide_rejects_an_unknown_parameter_key() {
    let message = parse_error("peptide(direction=N->C,foo=bar){Ala}");
    assert!(
        message.contains("peptide parameter \"foo\" is not supported"),
        "{message}"
    );
    assert!(message.contains("allowed: direction, N, C"), "{message}");
}

#[test]
fn peptide_rejects_a_missing_body() {
    let message = parse_error("peptide(direction=N->C)");
    assert!(message.contains("peptide body is required"), "{message}");
}

#[test]
fn peptide_rejects_an_empty_body() {
    let message = parse_error("peptide(direction=N->C){}");
    assert!(message.contains("peptide body is required"), "{message}");
}

#[test]
fn peptide_rejects_empty_residue_tokens() {
    assert!(parse_error("peptide(direction=N->C){Ala--Gly}").contains("empty residue token"));
    assert!(parse_error("peptide(direction=N->C){Ala-}").contains("empty residue token"));
}

#[test]
fn peptide_rejects_a_suffix_modifier_with_no_preceding_residue() {
    let message = parse_error("peptide(direction=N->C){NH2-Ala}");
    assert!(
        message.contains("suffix modifier \"NH2\" has no preceding residue"),
        "{message}"
    );
}

#[test]
fn peptide_rejects_a_prefix_modifier_with_no_residue() {
    let message = parse_error("peptide(direction=N->C){Ala-Ac}");
    assert!(
        message.contains("modifier \"Ac\" has no residue"),
        "{message}"
    );
}

#[test]
fn peptide_resolves_a_trailing_d_as_the_aspartate_residue_not_a_modifier() {
    let nodes = parse("peptide(direction=N->C){Ala-D}");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Asp"]);
    assert!(node.residues.iter().all(|r| r.modification.is_none()));
}

#[test]
fn peptide_rejects_stacking_two_prefix_modifiers_on_one_residue() {
    let message = parse_error("peptide(direction=N->C){D-Ac-Ala}");
    assert!(
        message.contains("modifier \"D\" has no residue before \"Ac\""),
        "{message}"
    );
}

#[test]
fn peptide_rejects_combining_a_prefix_and_a_suffix_on_one_residue() {
    let message = parse_error("peptide(direction=N->C){D-Ala-NH2}");
    assert!(
        message.contains("already carries modification \"D\"") && message.contains("\"NH2\""),
        "{message}"
    );
}

// -- peptide canonical text ---------------------------------------------

#[test]
fn peptide_round_trips_canonical_text() {
    for source in [
        "peptide[glucagon](direction=N->C){His-Ser-Gln-Gly}",
        "peptide[d-Ala-d-Ala](direction=N->C,N=H,C=OH){D-Ala-D-Ala}",
        "peptide(direction=N->C){Ac-Ala-Gly-Ala-NH2}",
        "peptide(direction=C->N){Ala-Gly}",
        "peptide[P](direction=N->C,N=Ac,C=NH2){L-Ala-Boc-Gly-Ala-OH}",
    ] {
        assert_eq!(text(&parse(source)), source);
    }
}

#[test]
fn peptide_normalises_authored_parameter_order_to_direction_n_c() {
    assert_eq!(
        text(&parse("peptide(C=OH,N=H,direction=N->C){Ala}")),
        "peptide(direction=N->C,N=H,C=OH){Ala}"
    );
}

#[test]
fn peptide_normalises_whitespace_in_the_sequence() {
    assert_eq!(
        text(&parse("peptide(direction=N->C){ His - Ser }")),
        "peptide(direction=N->C){His-Ser}"
    );
}

// -- peptide model, wire, renderers, CML ---------------------------------

#[test]
fn peptide_labels_diagnostics_by_name() {
    let nodes = parse("peptide[glucagon](direction=N->C){His-Ser}");
    assert_eq!(peptide_of(&nodes).diagnostic_label(), "Peptide(glucagon)");
    assert_eq!(
        peptide_of(&parse("peptide{Ala}")).diagnostic_label(),
        "Peptide(unnamed)"
    );
}

#[test]
fn peptide_emits_the_v1_wire_shape() {
    let json = json_of("peptide[glucagon](direction=N->C,N=H,C=OH){D-Ala-Gly-NH2}");
    let node = &json["nodes"][0];
    assert_eq!(node["type"], "peptide");
    assert_eq!(node["name"], "glucagon");
    assert_eq!(node["direction"], "N->C");
    assert_eq!(node["N"], "H");
    assert_eq!(node["C"], "OH");
    assert_eq!(
        node["residues"],
        serde_json::json!([
            {"code": "Ala", "modification": "D"},
            {"code": "Gly", "modification": "NH2"}
        ])
    );
}

#[test]
fn peptide_omits_absent_optional_fields() {
    let json = json_of("peptide{His-Ser}");
    let node = json["nodes"][0].as_object().expect("node object");
    let mut keys: Vec<&str> = node.keys().map(String::as_str).collect();
    keys.sort_unstable();
    assert_eq!(keys, ["direction", "residues", "type"]);
    assert_eq!(
        json["nodes"][0]["residues"],
        serde_json::json!([{"code": "His"}, {"code": "Ser"}])
    );
}

#[test]
fn peptide_round_trips_losslessly_through_model_json() {
    for source in [
        "peptide[glucagon](direction=N->C){His-Ser-Gln-Gly}",
        "peptide[d-Ala-d-Ala](direction=N->C,N=H,C=OH){D-Ala-D-Ala}",
        "peptide(direction=C->N){Ac-Ala-Gly-NH2}",
    ] {
        let nodes = parse(source);
        let json = to_model_json(&nodes).expect("wire emits");
        let restored = from_model_json(&json).expect("wire ingests");
        assert_eq!(text(&restored), source);
        assert_eq!(restored, nodes);
    }
}

#[test]
fn peptide_renders_mathml_sequence_typography_with_caps_and_modifications() {
    let xml = render_mathml(&parse(
        "peptide[glucagon](direction=N->C,N=H,C=OH){D-Ala-Gly-NH2}",
    ))
    .expect("renders");
    assert!(
        xml.contains(r#"<mi mathvariant="normal">peptide</mi>"#),
        "{xml}"
    );
    assert!(xml.contains("<mtext>glucagon</mtext>"), "{xml}");
    assert!(xml.contains("<mtext>H</mtext>"), "{xml}");
    assert!(xml.contains("<mtext>D-Ala</mtext>"), "{xml}");
    assert!(xml.contains("<mtext>Gly-NH2</mtext>"), "{xml}");
    assert!(xml.contains("<mtext>OH</mtext>"), "{xml}");
}

#[test]
fn peptide_typesets_residues_in_n_to_c_order_even_when_spelled_c_to_n() {
    let xml = render_mathml(&parse("peptide(direction=C->N){Ala-Gly}")).expect("renders");
    let gly = xml.find("Gly").expect("Gly present");
    let ala = xml.find("Ala").expect("Ala present");
    assert!(gly < ala, "{xml}");
}

#[test]
fn peptide_renders_html_sequence_typography_with_caps() {
    let html = render_html(&parse(
        "peptide[glucagon](direction=N->C,N=H,C=OH){D-Ala-Gly-NH2}",
    ))
    .expect("renders");
    assert!(html.contains(r#"class="asciichem-peptide""#), "{html}");
    assert!(html.contains("H-D-Ala-Gly-NH2-OH"), "{html}");
}

#[test]
fn peptide_renders_latex_sequence_typography_with_caps() {
    let tex = render_latex(&parse(
        "peptide[glucagon](direction=N->C,N=H,C=OH){D-Ala-Gly-NH2}",
    ))
    .expect("renders");
    assert!(tex.contains("\\text{peptide}"), "{tex}");
    assert!(tex.contains("[glucagon]"), "{tex}");
    assert!(tex.contains("H-D-Ala-Gly-NH2-OH"), "{tex}");
}

#[test]
fn peptide_renders_linear_svg_sequence_letter_rows() {
    let svg = render_svg(&parse(
        "peptide[glucagon](direction=N->C,N=H,C=OH){D-Ala-Gly-NH2}",
    ));
    assert!(svg.contains("<svg"), "{svg}");
    assert!(svg.contains("H-D-Ala-Gly-NH2-OH"), "{svg}");
}

#[test]
fn peptide_renders_structural_svg_via_the_linear_fallback() {
    let svg = render_structural_svg(&parse(
        "peptide[glucagon](direction=N->C,N=H,C=OH){D-Ala-Gly-NH2}",
    ));
    assert!(svg.contains("<svg"), "{svg}");
    assert!(svg.contains("H-D-Ala-Gly-NH2-OH"), "{svg}");
}

#[test]
fn peptide_renders_jats_without_raising() {
    assert!(asciichem::jats::render_formula(&parse(
        "peptide[glucagon](direction=N->C,N=H,C=OH){D-Ala-Gly-NH2}"
    ))
    .is_ok());
}

#[test]
fn peptide_round_trips_through_cml() {
    for source in [
        "peptide[glucagon](direction=N->C){His-Ser-Gln-Gly}",
        "peptide[d-Ala-d-Ala](direction=N->C,N=H,C=OH){D-Ala-D-Ala}",
        "peptide(direction=C->N){Ac-Ala-Gly-NH2}",
    ] {
        let nodes = parse(source);
        let xml = to_cml(&nodes).expect("emits CML");
        let back = parse_cml(&xml).expect("reads CML back");
        assert_eq!(text(&back), source);
    }
}

#[test]
fn peptide_rides_the_aci_peptide_channel() {
    let xml = to_cml(&parse("peptide(direction=N->C){Ala}")).expect("emits CML");
    assert!(xml.contains("<aci:peptide"), "{xml}");
}

// -- peptide linter ------------------------------------------------------

#[test]
fn peptide_passes_the_linter_when_well_formed() {
    assert!(errors_of("peptide(direction=N->C){D-Ala-Gly-NH2}").is_empty());
}

#[test]
fn peptide_reports_an_unknown_residue_code_on_a_directly_constructed_model() {
    let node = Node::Peptide(Peptide {
        name: Some("bad".to_string()),
        direction: "N->C".to_string(),
        n_cap: None,
        c_cap: None,
        residues: vec![PeptideResidue {
            code: "Xyz".to_string(),
            modification: None,
        }],
    });
    let diagnostics = linter::run(&[node]);
    let message = diagnostics
        .iter()
        .find(|d| d.severity == Severity::Error)
        .map(|d| d.message.clone())
        .unwrap_or_default();
    assert!(
        message.contains("peptide bad has unknown residue code \"Xyz\""),
        "{message}"
    );
    assert!(message.contains("allowed: Ala, Arg, Asn"));
}

#[test]
fn peptide_does_not_crash_other_checks() {
    let _ = linter::run(&parse("peptide(direction=N->C){Ala-Gly}"));
}

#[test]
fn peptide_rejects_inchi_derivation_by_name() {
    let nodes = parse("peptide(direction=N->C){Ala-Gly}");
    assert_eq!(
        asciichem::identity::not_inchi_able_kind(&nodes[0]),
        Some("peptide")
    );
    let error = asciichem::identity::reject_not_inchi_able(&nodes[0]).expect_err("rejects");
    assert_eq!(error.message(), "not InChI-able: peptide");
}

// -- nucleic-acid parsing ------------------------------------------------

#[test]
fn parses_a_dna_sequence_with_name_direction_and_caps() {
    let nodes = parse("nucleic[DNA](direction=5->3){A-G-C-T}");
    let node = nucleic_of(&nodes);
    assert_eq!(node.name.as_deref(), Some("DNA"));
    assert_eq!(node.kind, "DNA");
    assert_eq!(node.direction, "5->3");
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "G", "C", "T"]);
    assert!(node.bases.iter().all(|b| b.modification.is_none()));
}

#[test]
fn nucleic_defaults_direction_to_5_to_3() {
    let nodes = parse("nucleic{A-G-C-T}");
    let node = nucleic_of(&nodes);
    assert_eq!(node.direction, "5->3");
    assert!(node.name.is_none());
    assert!(node.n_cap.is_none());
    assert!(node.c_cap.is_none());
    assert_eq!(node.kind, "DNA");
}

#[test]
fn parses_an_rna_sequence_with_caps() {
    let nodes = parse("nucleic[RNA](direction=5->3,N=OH,C=OH){A-U-G-C}");
    let node = nucleic_of(&nodes);
    assert_eq!(node.kind, "RNA");
    assert_eq!(node.n_cap.as_deref(), Some("OH"));
    assert_eq!(node.c_cap.as_deref(), Some("OH"));
}

#[test]
fn parses_base_modifications_and_keeps_the_authored_modifier() {
    let nodes = parse("nucleic[siRNA](direction=5->3){A-U-G-C(m6A)-A}");
    let node = nucleic_of(&nodes);
    assert_eq!(node.kind, "RNA");
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "U", "G", "C", "A"]);
    assert_eq!(node.bases[3].modification.as_deref(), Some("m6A"));
    assert_eq!(
        node.bases[3],
        NucleicBase {
            code: "C".to_string(),
            modification: Some("m6A".to_string()),
        }
    );
}

#[test]
fn nucleic_trims_whitespace_inside_a_modification() {
    let nodes = parse("nucleic(direction=5->3){A-C( m6A )-G}");
    let node = nucleic_of(&nodes);
    assert_eq!(node.bases[1].modification.as_deref(), Some("m6A"));
}

#[test]
fn nucleic_accepts_direction_3_to_5_and_keeps_base_order_authored() {
    let nodes = parse("nucleic(direction=3->5){A-U-G}");
    let node = nucleic_of(&nodes);
    assert_eq!(node.direction, "3->5");
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "U", "G"]);
    let five_to_three: Vec<&str> = node
        .five_to_three_bases()
        .iter()
        .map(|b| b.code.as_str())
        .collect();
    assert_eq!(five_to_three, ["G", "U", "A"]);
}

#[test]
fn nucleic_normalises_whitespace_around_separators() {
    let nodes = parse("nucleic(direction=5->3){ A - G - C - T }");
    let node = nucleic_of(&nodes);
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "G", "C", "T"]);
}

// -- nucleic-acid kind inference ----------------------------------------

#[test]
fn nucleic_infers_rna_from_a_name_containing_rna() {
    assert_eq!(
        nucleic_of(&parse("nucleic[siRNA](direction=5->3){A-U-G}")).kind,
        "RNA"
    );
    assert_eq!(nucleic_of(&parse("nucleic[mRNA]{A-G-C}")).kind, "RNA");
    assert_eq!(nucleic_of(&parse("nucleic[rna]{A-G-C}")).kind, "RNA");
}

#[test]
fn nucleic_infers_dna_from_a_name_containing_dna() {
    assert_eq!(
        nucleic_of(&parse("nucleic[DNA](direction=5->3){A-G-C}")).kind,
        "DNA"
    );
    assert_eq!(
        nucleic_of(&parse("nucleic[antisense-DNA]{A-G-C}")).kind,
        "DNA"
    );
    assert_eq!(nucleic_of(&parse("nucleic[dna]{A-G-C}")).kind, "DNA");
}

#[test]
fn nucleic_infers_dna_from_a_t_base_and_rna_from_a_u_base() {
    assert_eq!(nucleic_of(&parse("nucleic{A-G-C-T}")).kind, "DNA");
    assert_eq!(nucleic_of(&parse("nucleic{A-G-C-U}")).kind, "RNA");
}

#[test]
fn nucleic_defaults_to_dna_when_the_bases_are_ambiguous() {
    assert_eq!(nucleic_of(&parse("nucleic{A-G-C}")).kind, "DNA");
}

#[test]
fn nucleic_lets_the_name_override_base_inference() {
    assert_eq!(nucleic_of(&parse("nucleic[RNA]{A-G-C}")).kind, "RNA");
    assert_eq!(nucleic_of(&parse("nucleic[DNA]{A-G-C}")).kind, "DNA");
}

// -- nucleic-acid validation ---------------------------------------------

#[test]
fn nucleic_rejects_t_in_an_rna_sequence_as_a_mixed_alphabet() {
    let message = parse_error("nucleic[RNA](direction=5->3){A-U-G-T}");
    assert!(message.contains("mixed alphabets"), "{message}");
    assert!(message.contains("RNA accepts A, C, G, U"), "{message}");
    assert!(
        message.contains("nucleic[RNA] does not accept base T"),
        "{message}"
    );
}

#[test]
fn nucleic_rejects_u_in_a_dna_sequence_as_a_mixed_alphabet() {
    let message = parse_error("nucleic[DNA](direction=5->3){A-G-C-U}");
    assert!(message.contains("mixed alphabets"), "{message}");
    assert!(message.contains("DNA accepts A, C, G, T"), "{message}");
    assert!(
        message.contains("nucleic[DNA] does not accept base U"),
        "{message}"
    );
}

#[test]
fn nucleic_rejects_mixed_t_and_u_in_an_unnamed_sequence() {
    let message = parse_error("nucleic{A-G-C-T-U}");
    assert!(message.contains("mixed alphabets"), "{message}");
}

#[test]
fn nucleic_rejects_an_unknown_base_token() {
    let message = parse_error("nucleic(direction=5->3){A-X-G}");
    assert!(
        message.contains("invalid nucleic acid base token \"X\""),
        "{message}"
    );
}

#[test]
fn nucleic_rejects_lowercase_bases() {
    let message = parse_error("nucleic(direction=5->3){a-g-c-t}");
    assert!(
        message.contains("invalid nucleic acid base token \"a\""),
        "{message}"
    );
}

#[test]
fn nucleic_rejects_an_empty_modification() {
    let message = parse_error("nucleic(direction=5->3){A-C()-G}");
    assert!(
        message.contains("invalid nucleic acid base token \"C()\""),
        "{message}"
    );
}

#[test]
fn nucleic_rejects_an_unknown_direction() {
    let message = parse_error("nucleic(direction=N->C){A-G-C-T}");
    assert!(
        message.contains("nucleic direction \"N->C\" is not supported"),
        "{message}"
    );
    assert!(message.contains("allowed: 5->3, 3->5"), "{message}");
}

#[test]
fn nucleic_rejects_an_unknown_parameter_key() {
    let message = parse_error("nucleic(direction=5->3,foo=bar){A-G-C-T}");
    assert!(
        message.contains("nucleic parameter \"foo\" is not supported"),
        "{message}"
    );
    assert!(message.contains("allowed: direction, N, C"), "{message}");
}

#[test]
fn nucleic_rejects_a_missing_body() {
    let message = parse_error("nucleic[DNA](direction=5->3)");
    assert!(message.contains("nucleic body is required"), "{message}");
}

#[test]
fn nucleic_rejects_an_empty_body() {
    let message = parse_error("nucleic[DNA](direction=5->3){}");
    assert!(message.contains("nucleic body is required"), "{message}");
}

#[test]
fn nucleic_rejects_empty_base_tokens() {
    assert!(parse_error("nucleic(direction=5->3){A--G}").contains("empty base token"));
    assert!(parse_error("nucleic(direction=5->3){A-G-}").contains("empty base token"));
}

// -- nucleic-acid canonical text ----------------------------------------

#[test]
fn nucleic_round_trips_canonical_text() {
    for source in [
        "nucleic[DNA](direction=5->3){A-G-C-T}",
        "nucleic[RNA](direction=5->3,N=OH,C=OH){A-U-G-C}",
        "nucleic[siRNA](direction=5->3){A-U-G-C(m6A)-A}",
        "nucleic(direction=3->5){A-U-G}",
    ] {
        assert_eq!(text(&parse(source)), source);
    }
}

#[test]
fn nucleic_always_emits_the_direction_parameter() {
    assert_eq!(
        text(&parse("nucleic{A-G-C-T}")),
        "nucleic(direction=5->3){A-G-C-T}"
    );
}

#[test]
fn nucleic_normalises_authored_parameter_order_to_direction_n_c() {
    assert_eq!(
        text(&parse("nucleic(C=OH,N=OH,direction=5->3){A-U}")),
        "nucleic(direction=5->3,N=OH,C=OH){A-U}"
    );
}

#[test]
fn nucleic_normalises_whitespace_in_the_sequence_and_modification() {
    assert_eq!(
        text(&parse("nucleic(direction=5->3){ A - C( m6A ) }")),
        "nucleic(direction=5->3){A-C(m6A)}"
    );
}

// -- nucleic-acid model, wire, renderers, CML ---------------------------

#[test]
fn nucleic_labels_diagnostics_by_name() {
    assert_eq!(
        nucleic_of(&parse("nucleic[DNA](direction=5->3){A-G-C-T}")).diagnostic_label(),
        "NucleicAcid(DNA)"
    );
    assert_eq!(
        nucleic_of(&parse("nucleic{A-G}")).diagnostic_label(),
        "NucleicAcid(unnamed)"
    );
}

#[test]
fn nucleic_emits_the_v1_wire_shape() {
    let json = json_of("nucleic[siRNA](direction=3->5,N=OH,C=OH){A-U-G-C(m6A)}");
    let node = &json["nodes"][0];
    assert_eq!(node["type"], "nucleic-acid");
    assert_eq!(node["name"], "siRNA");
    assert_eq!(node["kind"], "RNA");
    assert_eq!(node["direction"], "3->5");
    assert_eq!(node["N"], "OH");
    assert_eq!(node["C"], "OH");
    assert_eq!(
        node["bases"],
        serde_json::json!([
            {"code": "A"},
            {"code": "U"},
            {"code": "G"},
            {"code": "C", "modification": "m6A"}
        ])
    );
}

#[test]
fn nucleic_omits_absent_optional_fields() {
    let json = json_of("nucleic{A-G-C-T}");
    let node = json["nodes"][0].as_object().expect("node object");
    let mut keys: Vec<&str> = node.keys().map(String::as_str).collect();
    keys.sort_unstable();
    assert_eq!(keys, ["bases", "direction", "kind", "type"]);
    assert_eq!(json["nodes"][0]["kind"], "DNA");
}

#[test]
fn nucleic_round_trips_losslessly_through_model_json() {
    for source in [
        "nucleic[DNA](direction=5->3){A-G-C-T}",
        "nucleic[RNA](direction=5->3,N=OH,C=OH){A-U-G-C}",
        "nucleic[siRNA](direction=3->5){A-U-G-C(m6A)-A}",
    ] {
        let nodes = parse(source);
        let json = to_model_json(&nodes).expect("wire emits");
        let restored = from_model_json(&json).expect("wire ingests");
        assert_eq!(text(&restored), source);
        assert_eq!(restored, nodes);
    }
}

#[test]
fn nucleic_renders_mathml_sequence_typography_with_caps_and_modifications() {
    let xml = render_mathml(&parse(
        "nucleic[siRNA](direction=5->3,N=OH,C=OH){A-U-G-C(m6A)}",
    ))
    .expect("renders");
    assert!(
        xml.contains(r#"<mi mathvariant="normal">nucleic</mi>"#),
        "{xml}"
    );
    assert!(xml.contains("<mtext>siRNA</mtext>"), "{xml}");
    assert!(xml.contains("<mtext>OH</mtext>"), "{xml}");
    assert!(xml.contains("<mtext>A</mtext>"), "{xml}");
    assert!(xml.contains("<mtext>C(m6A)</mtext>"), "{xml}");
}

#[test]
fn nucleic_typesets_bases_in_five_to_three_order_even_when_spelled_three_to_five() {
    let xml = render_mathml(&parse("nucleic(direction=3->5){A-U-G}")).expect("renders");
    let g = xml.find("<mtext>G</mtext>").expect("G present");
    let a = xml.find("<mtext>A</mtext>").expect("A present");
    assert!(g < a, "{xml}");
}

#[test]
fn nucleic_renders_html_sequence_typography_with_caps() {
    let html = render_html(&parse(
        "nucleic[siRNA](direction=5->3,N=OH,C=OH){A-U-G-C(m6A)}",
    ))
    .expect("renders");
    assert!(html.contains(r#"class="asciichem-nucleic-acid""#), "{html}");
    assert!(html.contains("OH-A-U-G-C(m6A)-OH"), "{html}");
}

#[test]
fn nucleic_renders_latex_sequence_typography_with_caps() {
    let tex = render_latex(&parse(
        "nucleic[siRNA](direction=5->3,N=OH,C=OH){A-U-G-C(m6A)}",
    ))
    .expect("renders");
    assert!(tex.contains("\\text{nucleic}"), "{tex}");
    assert!(tex.contains("[siRNA]"), "{tex}");
    assert!(tex.contains("OH-A-U-G-\\text{C(m6A)}-OH"), "{tex}");
}

#[test]
fn nucleic_renders_linear_svg_sequence_letter_rows() {
    let svg = render_svg(&parse(
        "nucleic[siRNA](direction=5->3,N=OH,C=OH){A-U-G-C(m6A)}",
    ));
    assert!(svg.contains("<svg"), "{svg}");
    assert!(svg.contains("OH-A-U-G-C(m6A)-OH"), "{svg}");
}

#[test]
fn nucleic_renders_structural_svg_via_the_linear_fallback() {
    let svg = render_structural_svg(&parse(
        "nucleic[siRNA](direction=5->3,N=OH,C=OH){A-U-G-C(m6A)}",
    ));
    assert!(svg.contains("<svg"), "{svg}");
    assert!(svg.contains("OH-A-U-G-C(m6A)-OH"), "{svg}");
}

#[test]
fn nucleic_renders_jats_without_raising() {
    assert!(asciichem::jats::render_formula(&parse(
        "nucleic[siRNA](direction=5->3,N=OH,C=OH){A-U-G-C(m6A)}"
    ))
    .is_ok());
}

#[test]
fn nucleic_round_trips_through_cml() {
    for source in [
        "nucleic[DNA](direction=5->3){A-G-C-T}",
        "nucleic[RNA](direction=5->3,N=OH,C=OH){A-U-G-C}",
        "nucleic[siRNA](direction=3->5){A-U-G-C(m6A)-A}",
    ] {
        let nodes = parse(source);
        let xml = to_cml(&nodes).expect("emits CML");
        let back = parse_cml(&xml).expect("reads CML back");
        assert_eq!(text(&back), source);
    }
}

#[test]
fn nucleic_rides_the_aci_nucleic_acid_channel() {
    let xml = to_cml(&parse("nucleic[DNA](direction=5->3){A-G-C-T}")).expect("emits CML");
    assert!(xml.contains("<aci:nucleic-acid"), "{xml}");
}

// -- nucleic-acid linter -------------------------------------------------

#[test]
fn nucleic_passes_the_linter_when_well_formed() {
    assert!(errors_of("nucleic[DNA](direction=5->3){A-G-C-T}").is_empty());
}

#[test]
fn nucleic_reports_a_base_not_allowed_by_the_kind_on_a_directly_constructed_model() {
    let node = Node::NucleicAcid(NucleicAcid {
        name: Some("bad".to_string()),
        kind: "RNA".to_string(),
        direction: "5->3".to_string(),
        n_cap: None,
        c_cap: None,
        bases: vec![NucleicBase {
            code: "T".to_string(),
            modification: None,
        }],
    });
    let diagnostics = linter::run(&[node]);
    let message = diagnostics
        .iter()
        .find(|d| d.severity == Severity::Error)
        .map(|d| d.message.clone())
        .unwrap_or_default();
    assert!(
        message.contains(
            "nucleic-acid bad does not accept base T (mixed alphabets: RNA accepts A, C, G, U)"
        ),
        "{message}"
    );
}

#[test]
fn nucleic_reports_an_unknown_kind_and_invalid_base_on_a_directly_constructed_model() {
    let node = Node::NucleicAcid(NucleicAcid {
        name: Some("odd".to_string()),
        kind: "PNA".to_string(),
        direction: "5->3".to_string(),
        n_cap: None,
        c_cap: None,
        bases: vec![NucleicBase {
            code: "A".to_string(),
            modification: None,
        }],
    });
    let diagnostics = linter::run(&[node]);
    let message = diagnostics
        .iter()
        .find(|d| d.severity == Severity::Error)
        .map(|d| d.message.clone())
        .unwrap_or_default();
    assert!(
        message.contains("nucleic-acid odd has unknown kind \"PNA\" (allowed: DNA, RNA)"),
        "{message}"
    );
}

#[test]
fn nucleic_does_not_crash_other_checks() {
    let _ = linter::run(&parse("nucleic[DNA](direction=5->3){A-G-C-T}"));
}

#[test]
fn nucleic_rejects_inchi_derivation_by_name() {
    let nodes = parse("nucleic[DNA](direction=5->3){A-G-C-T}");
    assert_eq!(
        asciichem::identity::not_inchi_able_kind(&nodes[0]),
        Some("nucleic-acid")
    );
    let error = asciichem::identity::reject_not_inchi_able(&nodes[0]).expect_err("rejects");
    assert_eq!(error.message(), "not InChI-able: nucleic-acid");
}

// -- HELM ingest ---------------------------------------------------------

#[test]
fn helm_parses_three_letter_peptide_monomers_into_a_peptide_node() {
    let nodes = helm::parse_helm("PEPTIDE1{His.Ser.Gln}$$$$V2.0").expect("parses");
    let node = peptide_of(&nodes);
    assert!(node.name.is_none());
    assert_eq!(node.direction, "N->C");
    assert!(node.n_cap.is_none());
    assert!(node.c_cap.is_none());
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["His", "Ser", "Gln"]);
    assert!(node.residues.iter().all(|r| r.modification.is_none()));
    assert_eq!(text(&nodes), "peptide(direction=N->C){His-Ser-Gln}");
}

#[test]
fn helm_maps_the_twenty_standard_one_letter_codes_to_three_letter_codes() {
    let source = "PEPTIDE1{A.R.N.D.C.Q.E.G.H.I.L.K.M.F.P.S.T.W.Y.V}$$$$V2.0";
    let nodes = helm::parse_helm(source).expect("parses");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(
        codes,
        [
            "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile", "Leu", "Lys",
            "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val",
        ]
    );
}

#[test]
fn helm_maps_dx_d_residues_to_the_d_modification() {
    let nodes = helm::parse_helm("PEPTIDE1{[dA].G.[dS]}$$$$V2.0").expect("parses");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Gly", "Ser"]);
    let mods: Vec<Option<&str>> = node
        .residues
        .iter()
        .map(|r| r.modification.as_deref())
        .collect();
    assert_eq!(mods, [Some("D"), None, Some("D")]);
}

#[test]
fn helm_maps_the_one_letter_codes_u_and_o_to_sec_and_pyl() {
    let nodes = helm::parse_helm("PEPTIDE1{U.O}$$$$V2.0").expect("parses");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Sec", "Pyl"]);
}

#[test]
fn helm_parses_bracketed_prefix_and_suffix_residue_modifications() {
    let nodes = helm::parse_helm("PEPTIDE1{[Ac-Ala].G.[Ser-NH2]}$$$$V2.0").expect("parses");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Gly", "Ser"]);
    let mods: Vec<Option<&str>> = node
        .residues
        .iter()
        .map(|r| r.modification.as_deref())
        .collect();
    assert_eq!(mods, [Some("Ac"), None, Some("NH2")]);
}

#[test]
fn helm_parses_generic_terminal_caps_and_the_ac_am_aliases() {
    let nodes = helm::parse_helm("PEPTIDE1{[N=Ac].A.G.[C=NH2]}$$$$V2.0").expect("parses");
    let node = peptide_of(&nodes);
    assert_eq!(node.n_cap.as_deref(), Some("Ac"));
    assert_eq!(node.c_cap.as_deref(), Some("NH2"));

    let nodes = helm::parse_helm("PEPTIDE1{[ac].A.G.[am]}$$$$V2.0").expect("parses");
    let node = peptide_of(&nodes);
    assert_eq!(node.n_cap.as_deref(), Some("Ac"));
    assert_eq!(node.c_cap.as_deref(), Some("NH2"));
    assert_eq!(text(&nodes), "peptide(direction=N->C,N=Ac,C=NH2){Ala-Gly}");
}

#[test]
fn helm_parses_a_bracketed_modification_with_a_terminal_cap() {
    let nodes = helm::parse_helm("PEPTIDE1{[N=Boc].[D-Ala].G.[C=OH]}$$$$V2.0").expect("parses");
    let node = peptide_of(&nodes);
    assert_eq!(node.n_cap.as_deref(), Some("Boc"));
    assert_eq!(node.c_cap.as_deref(), Some("OH"));
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Ala", "Gly"]);
    let mods: Vec<Option<&str>> = node
        .residues
        .iter()
        .map(|r| r.modification.as_deref())
        .collect();
    assert_eq!(mods, [Some("D"), None]);
}

#[test]
fn helm_parses_modified_bases_inside_the_sugar_parentheses() {
    let nodes = helm::parse_helm("RNA1{R(A)P.R(U(m))P.R(C(m6A))P}$$$$V2.0").expect("parses");
    let node = nucleic_of(&nodes);
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "U", "C"]);
    let mods: Vec<Option<&str>> = node
        .bases
        .iter()
        .map(|b| b.modification.as_deref())
        .collect();
    assert_eq!(mods, [None, Some("m"), Some("m6A")]);
}

#[test]
fn helm_parses_bare_modified_base_letters() {
    let nodes = helm::parse_helm("DNA1{A.C(m5C)}$$$$V2.0").expect("parses");
    let node = nucleic_of(&nodes);
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "C"]);
    let mods: Vec<Option<&str>> = node
        .bases
        .iter()
        .map(|b| b.modification.as_deref())
        .collect();
    assert_eq!(mods, [None, Some("m5C")]);
}

#[test]
fn helm_parses_nucleic_acid_terminal_caps() {
    let nodes = helm::parse_helm("DNA1{[N=OH].d(A)P.d(T)P.[C=OH]}$$$$V2.0").expect("parses");
    let node = nucleic_of(&nodes);
    assert_eq!(node.n_cap.as_deref(), Some("OH"));
    assert_eq!(node.c_cap.as_deref(), Some("OH"));
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "T"]);
}

#[test]
fn helm_rejects_a_base_modification_containing_whitespace() {
    let message = helm_parse_error("RNA1{R(A(m 6))P}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 5:"),
        "{message}"
    );
    assert!(
        message.contains("base modification \"m 6\" must not contain whitespace"),
        "{message}"
    );
}

#[test]
fn helm_accepts_a_trailing_newline_after_the_version_header() {
    let nodes = helm::parse_helm("PEPTIDE1{H.S}$$$$V2.0\n").expect("parses");
    let node = peptide_of(&nodes);
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["His", "Ser"]);
}

#[test]
fn helm_parses_a_dna_polymer_with_d_b_p_monomers() {
    let nodes = helm::parse_helm("DNA1{d(A)P.d(G)P.d(C)P.d(T)P}$$$$V2.0").expect("parses");
    let node = nucleic_of(&nodes);
    assert_eq!(node.kind, "DNA");
    assert_eq!(node.direction, "5->3");
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "G", "C", "T"]);
    assert!(node.bases.iter().all(|b| b.modification.is_none()));
}

#[test]
fn helm_parses_a_dna_polymer_with_bare_base_letters() {
    let nodes = helm::parse_helm("DNA1{A.G.C.T}$$$$V2.0").expect("parses");
    let node = nucleic_of(&nodes);
    assert_eq!(node.kind, "DNA");
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "G", "C", "T"]);
}

#[test]
fn helm_parses_an_rna_polymer_with_r_b_p_monomers() {
    let nodes = helm::parse_helm("RNA1{R(A)P.R(U)P}$$$$V2.0").expect("parses");
    let node = nucleic_of(&nodes);
    assert_eq!(node.kind, "RNA");
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "U"]);
}

#[test]
fn helm_parses_an_rna_polymer_with_bare_base_letters() {
    let nodes = helm::parse_helm("RNA1{A.U.G.C}$$$$V2.0").expect("parses");
    let node = nucleic_of(&nodes);
    assert_eq!(node.kind, "RNA");
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "U", "G", "C"]);
}

#[test]
fn helm_accepts_monomers_without_the_optional_p() {
    let nodes = helm::parse_helm("DNA1{d(A).d(T)}$$$$V2.0").expect("parses");
    let node = nucleic_of(&nodes);
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["A", "T"]);
}

// -- HELM write ----------------------------------------------------------

#[test]
fn helm_emits_canonical_one_letter_helm_for_a_peptide_formula() {
    let nodes = parse("peptide(direction=N->C){His-Ser-Gln}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "PEPTIDE1{H.S.Q}$$$$V2.0"
    );
}

#[test]
fn helm_emits_canonical_helm_for_a_bare_peptide_node() {
    let nodes = parse("peptide{Ala-Gly}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "PEPTIDE1{A.G}$$$$V2.0"
    );
}

#[test]
fn helm_emits_canonical_dna_helm_with_d_b_p_monomers() {
    let nodes = parse("nucleic[DNA](direction=5->3){A-G-C-T}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "DNA1{d(A)P.d(G)P.d(C)P.d(T)P}$$$$V2.0"
    );
}

#[test]
fn helm_emits_canonical_rna_helm_with_r_b_p_monomers() {
    let nodes = parse("nucleic[RNA](direction=5->3){A-U-G}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "RNA1{R(A)P.R(U)P.R(G)P}$$$$V2.0"
    );
}

#[test]
fn helm_emits_sec_and_pyl_as_one_letter_monomers() {
    let nodes = parse("peptide{Sec-Pyl}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "PEPTIDE1{U.O}$$$$V2.0"
    );
}

#[test]
fn helm_round_trips_writes_back_through_parse() {
    for source in [
        "PEPTIDE1{H.S.Q}$$$$V2.0",
        "PEPTIDE1{[N=Ac].[dA].G.[Ser-NH2].[C=OH]}$$$$V2.0",
        "DNA1{[N=OH].d(A)P.d(G)P.d(C(m5C))P.[C=OH]}$$$$V2.0",
        "RNA1{R(A)P.R(U(m))P.R(G)P}$$$$V2.0",
    ] {
        let nodes = helm::parse_helm(source).expect("parses");
        assert_eq!(helm::write_helm(&nodes).expect("writes"), source);
    }
}

#[test]
fn helm_emits_a_reversed_peptide_direction_in_chemical_n_to_c_order() {
    let nodes = parse("peptide(direction=C->N){Ala-Gly}");
    let written = helm::write_helm(&nodes).expect("writes");
    assert_eq!(written, "PEPTIDE1{G.A}$$$$V2.0");
    let back = helm::parse_helm(&written).expect("parses");
    let node = peptide_of(&back);
    assert_eq!(node.direction, "N->C");
    let codes: Vec<&str> = node.residues.iter().map(|r| r.code.as_str()).collect();
    assert_eq!(codes, ["Gly", "Ala"]);
}

#[test]
fn helm_emits_peptide_terminal_caps_as_bracket_tokens() {
    let nodes = parse("peptide(direction=N->C,N=Ac){Ala}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "PEPTIDE1{[N=Ac].A}$$$$V2.0"
    );
    let nodes = parse("peptide(direction=N->C,N=H,C=OH){Ala}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "PEPTIDE1{[N=H].A.[C=OH]}$$$$V2.0"
    );
}

#[test]
fn helm_emits_peptide_modifications_in_their_bracketed_forms() {
    let nodes = parse("peptide(direction=N->C){D-Ala}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "PEPTIDE1{[dA]}$$$$V2.0"
    );
    let nodes = parse("peptide(direction=N->C){Ac-Ala-Gly-Ala-NH2}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "PEPTIDE1{[Ac-Ala].G.[Ala-NH2]}$$$$V2.0"
    );
}

#[test]
fn helm_emits_a_reversed_nucleic_acid_direction_in_chemical_five_to_three_order() {
    let nodes = parse("nucleic[DNA](direction=3->5){A-G-C-T}");
    let written = helm::write_helm(&nodes).expect("writes");
    assert_eq!(written, "DNA1{d(T)P.d(C)P.d(G)P.d(A)P}$$$$V2.0");
    let back = helm::parse_helm(&written).expect("parses");
    let node = nucleic_of(&back);
    assert_eq!(node.direction, "5->3");
    let codes: Vec<&str> = node.bases.iter().map(|b| b.code.as_str()).collect();
    assert_eq!(codes, ["T", "C", "G", "A"]);
}

#[test]
fn helm_emits_nucleic_acid_terminal_caps_as_bracket_tokens() {
    let nodes = parse("nucleic[DNA](direction=5->3,N=OH){A-G}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "DNA1{[N=OH].d(A)P.d(G)P}$$$$V2.0"
    );
}

#[test]
fn helm_emits_nucleic_acid_modifications_inside_the_sugar_parentheses() {
    let nodes = parse("nucleic[RNA](direction=5->3){A-U(m)}");
    assert_eq!(
        helm::write_helm(&nodes).expect("writes"),
        "RNA1{R(A)P.R(U(m))P}$$$$V2.0"
    );
}

#[test]
fn helm_rejected_modification_cases_round_trip_through_write_and_parse() {
    let source = "peptide(direction=N->C,N=Boc,C=NH2){Ac-Ala-Gly-Ser-OH}";
    let helm = helm::write_helm(&parse(source)).expect("writes");
    assert_eq!(
        helm,
        "PEPTIDE1{[N=Boc].[Ac-Ala].G.[Ser-OH].[C=NH2]}$$$$V2.0"
    );
    let back = helm::parse_helm(&helm).expect("parses");
    assert_eq!(text(&back), source);
}

#[test]
fn helm_writer_rejects_caps_with_invalid_characters() {
    let node = Node::Peptide(Peptide {
        name: None,
        direction: "N->C".to_string(),
        n_cap: Some("A c".to_string()),
        c_cap: None,
        residues: vec![PeptideResidue {
            code: "Ala".to_string(),
            modification: None,
        }],
    });
    let error = helm::write_helm(&[node]).expect_err("rejects");
    assert!(
        error
            .message
            .contains("HELM output cannot express terminal cap \"A c\""),
        "{}",
        error.message
    );
}

#[test]
fn helm_writer_rejects_invalid_nucleic_acid_modification_characters() {
    let node = Node::NucleicAcid(NucleicAcid {
        name: None,
        kind: "DNA".to_string(),
        direction: "5->3".to_string(),
        n_cap: None,
        c_cap: None,
        bases: vec![NucleicBase {
            code: "C".to_string(),
            modification: Some("m(5)".to_string()),
        }],
    });
    let error = helm::write_helm(&[node]).expect_err("rejects");
    assert!(
        error
            .message
            .contains("HELM output cannot express nucleic-acid modification \"m(5)\""),
        "{}",
        error.message
    );
}

#[test]
fn helm_writer_rejects_an_unknown_peptide_modification() {
    let node = Node::Peptide(Peptide {
        name: None,
        direction: "N->C".to_string(),
        n_cap: None,
        c_cap: None,
        residues: vec![PeptideResidue {
            code: "Ala".to_string(),
            modification: Some("Xyz".to_string()),
        }],
    });
    let error = helm::write_helm(&[node]).expect_err("rejects");
    assert!(
        error
            .message
            .contains("HELM output cannot express peptide modification \"Xyz\" on Ala"),
        "{}",
        error.message
    );
}

#[test]
fn helm_rejects_a_base_outside_the_kinds_alphabet() {
    let node = Node::NucleicAcid(NucleicAcid {
        name: None,
        kind: "DNA".to_string(),
        direction: "5->3".to_string(),
        n_cap: None,
        c_cap: None,
        bases: vec![NucleicBase {
            code: "U".to_string(),
            modification: None,
        }],
    });
    let error = helm::write_helm(&[node]).expect_err("rejects");
    assert!(
        error
            .message
            .contains("cannot express base \"U\" in a DNA sequence"),
        "{}",
        error.message
    );
}

#[test]
fn helm_rejects_an_empty_sequence() {
    let node = Node::Peptide(Peptide {
        name: None,
        direction: "N->C".to_string(),
        n_cap: None,
        c_cap: None,
        residues: vec![],
    });
    let error = helm::write_helm(&[node]).expect_err("rejects");
    assert!(
        error.message.contains("at least one peptide residue"),
        "{}",
        error.message
    );
}

#[test]
fn helm_rejects_a_formula_with_more_than_one_node() {
    let nodes = parse("peptide{Ala} peptide{Gly}");
    let error = helm::write_helm(&nodes).expect_err("rejects");
    assert!(
        error
            .message
            .contains("exactly one peptide or nucleic-acid node, got 2"),
        "{}",
        error.message
    );
}

#[test]
fn helm_rejects_a_non_biologic_node() {
    let nodes = parse("H_2O");
    let error = helm::write_helm(&nodes).expect_err("rejects");
    assert!(
        error
            .message
            .contains("supports a peptide or nucleic-acid node"),
        "{}",
        error.message
    );
    assert!(
        error.message.contains("AsciiChem::Model::Molecule"),
        "{}",
        error.message
    );
}

// -- HELM positioned rejections ------------------------------------------

fn helm_parse_error(source: &str) -> String {
    match helm::parse_helm(source) {
        Ok(_) => panic!("expected {source:?} to be rejected"),
        Err(error) => error.message,
    }
}

#[test]
fn helm_rejects_a_missing_header_terminator() {
    let message = helm_parse_error("PEPTIDE1{H.S}");
    assert!(
        message.starts_with("HELM parse error at offset 13:"),
        "{message}"
    );
    assert!(
        message.contains("missing the $$$$ version terminator"),
        "{message}"
    );
}

#[test]
fn helm_rejects_an_unsupported_version() {
    let message = helm_parse_error("PEPTIDE1{H.S}$$$$V2.1");
    assert!(
        message.starts_with("HELM parse error at offset 17:"),
        "{message}"
    );
    assert!(
        message.contains("unsupported HELM version \"V2.1\""),
        "{message}"
    );
}

#[test]
fn helm_rejects_multiple_polymer_sections() {
    let message = helm_parse_error("PEPTIDE1{H}|PEPTIDE2{S}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 11:"),
        "{message}"
    );
    assert!(
        message.contains("only a single HELM polymer section is supported"),
        "{message}"
    );
}

#[test]
fn helm_rejects_an_unsupported_polymer_chemistry() {
    let message = helm_parse_error("CHEM1{C}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 0:"),
        "{message}"
    );
    assert!(
        message.contains("unsupported HELM polymer \"CHEM1\""),
        "{message}"
    );
}

#[test]
fn helm_rejects_another_peptide_section_number() {
    let message = helm_parse_error("PEPTIDE2{H.S}$$$$V2.0");
    assert!(
        message.contains("unsupported HELM polymer \"PEPTIDE2\""),
        "{message}"
    );
}

#[test]
fn helm_rejects_an_unknown_peptide_monomer_with_its_offset() {
    let message = helm_parse_error("PEPTIDE1{H.X}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 11:"),
        "{message}"
    );
    assert!(
        message.contains("unknown HELM peptide monomer \"X\""),
        "{message}"
    );
}

#[test]
fn helm_rejects_an_unknown_d_residue() {
    let message = helm_parse_error("PEPTIDE1{[dB]}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 9:"),
        "{message}"
    );
    assert!(message.contains("unknown D-residue \"[dB]\""), "{message}");
}

#[test]
fn helm_rejects_unsupported_monomer_brackets() {
    let message = helm_parse_error("PEPTIDE1{[Xyz].A}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 9:"),
        "{message}"
    );
    assert!(
        message.contains("unsupported HELM peptide monomer \"[Xyz]\""),
        "{message}"
    );
}

#[test]
fn helm_rejects_an_unsupported_bracketed_modification() {
    let message = helm_parse_error("PEPTIDE1{[Ac-Xyz]}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 9:"),
        "{message}"
    );
    assert!(
        message.contains("unsupported HELM peptide monomer"),
        "{message}"
    );
}

#[test]
fn helm_rejects_terminal_caps_in_the_wrong_position() {
    let message = helm_parse_error("PEPTIDE1{A.[N=Ac].G}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 11:"),
        "{message}"
    );
    assert!(message.contains("must be the first monomer"), "{message}");
    let message = helm_parse_error("PEPTIDE1{[C=OH].A}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 9:"),
        "{message}"
    );
    assert!(message.contains("must be the last monomer"), "{message}");
}

#[test]
fn helm_rejects_a_cap_only_polymer_section() {
    let message = helm_parse_error("PEPTIDE1{[N=Ac]}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 9:"),
        "{message}"
    );
    assert!(message.contains("contains no residues"), "{message}");
}

#[test]
fn helm_rejects_a_cap_only_nucleic_section() {
    let message = helm_parse_error("DNA1{[C=OH]}$$$$V2.0");
    assert!(message.contains("contains no monomers"), "{message}");
}

#[test]
fn helm_rejects_a_wrong_sugar_prefix_in_a_nucleic_polymer() {
    let message = helm_parse_error("RNA1{d(A)}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 5:"),
        "{message}"
    );
    assert!(message.contains("uses the wrong sugar"), "{message}");
}

#[test]
fn helm_rejects_a_dna_monomer_with_u_as_a_mixed_alphabet() {
    let message = helm_parse_error("DNA1{d(A)P.d(U)P}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 11:"),
        "{message}"
    );
    assert!(message.contains("mixed alphabets"), "{message}");
    assert!(message.contains("DNA accepts A, C, G, T"), "{message}");
}

#[test]
fn helm_rejects_an_rna_monomer_with_t_as_a_mixed_alphabet() {
    let message = helm_parse_error("RNA1{R(T)}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 5:"),
        "{message}"
    );
    assert!(message.contains("mixed alphabets"), "{message}");
    assert!(message.contains("RNA accepts A, C, G, U"), "{message}");
}

#[test]
fn helm_rejects_an_unsupported_nucleic_monomer() {
    let message = helm_parse_error("DNA1{x(A)}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 5:"),
        "{message}"
    );
    assert!(
        message.contains("unsupported HELM DNA1 monomer \"x(A)\""),
        "{message}"
    );
}

#[test]
fn helm_rejects_an_empty_monomer_list() {
    let message = helm_parse_error("PEPTIDE1{}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 9:"),
        "{message}"
    );
    assert!(message.contains("contains no monomers"), "{message}");
}

#[test]
fn helm_rejects_an_empty_monomer_token() {
    let message = helm_parse_error("PEPTIDE1{H..S}$$$$V2.0");
    assert!(
        message.starts_with("HELM parse error at offset 11:"),
        "{message}"
    );
    assert!(message.contains("empty HELM peptide monomer"), "{message}");
}

#[test]
fn helm_rejects_whitespace_inside_a_monomer_list() {
    let message = helm_parse_error("PEPTIDE1{H. S}$$$$V2.0");
    assert!(message.contains("whitespace is not allowed"), "{message}");
}

#[test]
fn helm_rejects_a_missing_closing_brace() {
    let message = helm_parse_error("PEPTIDE1{H.S$$$$V2.0");
    assert!(message.contains("missing '}'"), "{message}");
}

#[test]
fn helm_rejects_trailing_content_after_the_polymer_body() {
    let message = helm_parse_error("PEPTIDE1{H}G$$$$V2.0");
    assert!(
        message.contains("unexpected content after the HELM polymer body"),
        "{message}"
    );
}

// -- CLI -----------------------------------------------------------------

struct CapturedCli {
    code: i32,
    stdout: String,
    stderr: String,
}

fn run_cli(argv: &[&str]) -> CapturedCli {
    struct NoNetwork;

    impl asciichem::resolver::Fetch for NoNetwork {
        fn get(
            &self,
            url: &str,
            _headers: &[(&str, &str)],
        ) -> Result<Option<String>, asciichem::resolver::ResolverError> {
            Err(asciichem::resolver::ResolverError::Source(format!(
                "network must not be touched: {url}"
            )))
        }
    }

    let fetch = NoNetwork;
    let cache = asciichem::resolver::Cache::at_dir(
        std::env::temp_dir().join(format!("asciichem-polymer-test-{}", std::process::id())),
    );
    let registry = asciichem::resolver::Registry::shipped();
    let deps = asciichem::cli::Deps {
        fetch: &fetch,
        cache: &cache,
        registry: &registry,
    };
    let mut out = Vec::<u8>::new();
    let mut err = Vec::<u8>::new();
    let arguments = std::iter::once("asciichem").chain(argv.iter().copied());
    let code = asciichem::cli::run(arguments, &deps, &mut out, &mut err);
    CapturedCli {
        code,
        stdout: String::from_utf8_lossy(&out).into_owned(),
        stderr: String::from_utf8_lossy(&err).into_owned(),
    }
}

#[test]
fn cli_ingests_helm_with_from_helm() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "PEPTIDE1{His.Ser.Gln}$$$$V2.0",
        "--from",
        "helm",
        "-t",
        "text",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.trim(), "peptide(direction=N->C){His-Ser-Gln}");
}

#[test]
fn cli_ingests_nucleic_helm_with_from_helm() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "DNA1{d(A)P.d(G)P}$$$$V2.0",
        "--from",
        "helm",
        "-t",
        "text",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.trim(), "nucleic(direction=5->3){A-G}");
}

#[test]
fn cli_emits_helm_with_t_helm() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "peptide(direction=N->C){His-Ser}",
        "-t",
        "helm",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.trim(), "PEPTIDE1{H.S}$$$$V2.0");
}

#[test]
fn cli_emits_nucleic_helm_with_t_helm() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "nucleic[DNA](direction=5->3){A-G-C-T}",
        "-t",
        "helm",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.trim(), "DNA1{d(A)P.d(G)P.d(C)P.d(T)P}$$$$V2.0");
}

#[test]
fn cli_exits_1_on_malformed_helm_with_from_helm() {
    let cli = run_cli(&["convert", "-i", "PEPTIDE1{X}$$$$V2.0", "--from", "helm"]);
    assert_eq!(cli.code, 1);
    assert!(
        cli.stderr
            .starts_with("Parse error: HELM parse error at offset "),
        "{}",
        cli.stderr
    );
}

#[test]
fn cli_exits_2_on_unsupported_helm_egress_with_t_helm() {
    let cli = run_cli(&["convert", "-i", "H_2O", "-t", "helm"]);
    assert_eq!(cli.code, 2);
    assert!(
        cli.stderr
            .starts_with("Format error: HELM output supports a peptide or nucleic-acid node"),
        "{}",
        cli.stderr
    );
}

#[test]
fn cli_emits_reversed_peptide_helm_with_t_helm() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "peptide(direction=C->N){Ala-Gly}",
        "-t",
        "helm",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.trim(), "PEPTIDE1{G.A}$$$$V2.0");
}

#[test]
fn cli_round_trips_helm_through_the_cli() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "PEPTIDE1{His.Ser.Gln}$$$$V2.0",
        "--from",
        "helm",
        "-t",
        "helm",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.trim(), "PEPTIDE1{H.S.Q}$$$$V2.0");
}

#[test]
fn cli_converts_polymer_constructs_to_each_renderer() {
    for format in [
        "mathml",
        "text",
        "html",
        "latex",
        "svg",
        "model-json",
        "cml",
    ] {
        let cli = run_cli(&[
            "convert",
            "-i",
            "peptide[glucagon](direction=N->C){His-Ser-Gln-Gly}",
            "-t",
            format,
        ]);
        assert_eq!(cli.code, 0, "{format}: {}", cli.stderr);
        assert!(!cli.stdout.trim().is_empty(), "{format}: empty output");
    }
}
