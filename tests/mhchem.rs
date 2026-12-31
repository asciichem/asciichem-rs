//! mhchem import (asciichem::mhchem): the Rust mirror of the Ruby
//! reference specs for \ce{...} / \pu{...} translation, round-trip,
//! and positioned rejections, plus the CLI contract shapes.
use asciichem::mhchem::{parse_mhchem, translate_mhchem};
use asciichem::model::Node;

fn text(nodes: &[Node]) -> String {
    nodes
        .iter()
        .map(Node::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

fn parsed_text(source: &str) -> String {
    text(&parse_mhchem(source).unwrap())
}

// -- formulas ------------------------------------------------------------

#[test]
fn imports_mhchem_formulas() {
    let table = [
        ("\\ce{H2O}", "H_2O"),
        ("\\ce{Ca^{2+}}", "Ca^2+"),
        ("\\ce{SO4^2-}", "SO_4^2-"),
        ("\\ce{^{14}C}", "^14C"),
        ("\\ce{^14C}", "^14C"),
        ("\\ce{^{14}_{6}C}", "^14_6C"),
        ("\\ce{2 H2O}", "2H_2O"),
        ("\\ce{H2O(l)}", "H_2O(l)"),
        ("\\ce{NaCl(aq)}", "NaCl(aq)"),
        ("\\ce{AgCl(s)}", "AgCl(s)"),
        ("\\ce{CO2(g)}", "CO_2(g)"),
        ("\\ce{H2O (l)}", "H_2O(l)"),
        ("\\ce{H2O\\text{(l)}}", "H_2O(l)"),
        ("\\ce{Ca(OH)2}", "Ca(OH)_2"),
        ("\\ce{(NH4)2SO4}", "(NH_4)_2SO_4"),
        ("\\ce{Na+}", "Na^+"),
        ("\\ce{Cl-}", "Cl^-"),
        ("\\ce{Fe3+}", "Fe^3+"),
        ("\\ce{Na+(aq)}", "Na^+(aq)"),
        ("\\ce{SO4^2-(aq)}", "SO_4^2-(aq)"),
        ("\\ce{CuSO4.5H2O}", "CuSO_4 . 5H_2O"),
        ("\\ce{CuSO4 . 5H2O}", "CuSO_4 . 5H_2O"),
        ("\\ce{CuSO4\\cdot 5H2O}", "CuSO_4 . 5H_2O"),
        ("\\ce{A-B}", "A-B"),
        ("\\ce{A=B}", "A=B"),
        ("\\ce{A#B}", "A#B"),
        ("\\ce{A\\bond{-}B}", "A-B"),
        ("\\ce{A\\bond{=}B}", "A=B"),
        ("\\ce{A\\bond{#}B}", "A#B"),
        ("\\ce{A\\bond{->}B}", "A~>B"),
        ("\\ce{A\\bond{>}B}", "A>-B"),
        ("\\ce{A\\bond{<}B}", "A-<B"),
        ("\\ce{A\\bond{~}B}", "A~~B"),
        ("\\ce{[Fe(CN)6]}", "[Fe(CN)_6]"),
    ];
    for (source, expected) in table {
        assert_eq!(parsed_text(source), expected, "{source}");
    }
}

#[test]
fn imports_mhchem_reactions() {
    let table = [
        ("\\ce{2H2 + O2 -> 2H2O}", "2H_2 + O_2 -> 2H_2O"),
        ("\\ce{A <- B}", "A <- B"),
        ("\\ce{A <=> B}", "A <=> B"),
        ("\\ce{A <-> B}", "A <-> B"),
        ("\\ce{A <=>> B}", "A <=> B"),
        ("\\ce{A <<=> B}", "A <=> B"),
        ("\\ce{A ->[heat] B}", "A ->[heat] B"),
        ("\\ce{A ->[][water] B}", "A ->[][water] B"),
        ("\\ce{A ->[cat: Pd][water] B}", "A ->[cat: Pd][water] B"),
        ("\\ce{A ->[][] B}", "A -> B"),
        ("\\ce{A -> B -> C}", "A -> B -> C"),
        (
            "\\ce{MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O}",
            "MnO_4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H_2O",
        ),
        (
            "\\ce{Fe^{3+} + 3OH^- -> Fe(OH)3(s)}",
            "Fe^3+ + 3OH^- -> Fe(OH)_3(s)",
        ),
    ];
    for (source, expected) in table {
        assert_eq!(parsed_text(source), expected, "{source}");
    }
}

// -- \pu and math --------------------------------------------------------

#[test]
fn imports_pu_as_embedded_math_with_content_verbatim() {
    let nodes = parse_mhchem("\\pu{123 kJ mol-1}").unwrap();
    match &nodes[0] {
        Node::EmbeddedMath(source) => assert_eq!(source, "123 kJ mol-1"),
        other => panic!("expected embedded math, got {other}"),
    }
    assert_eq!(text(&nodes), "`123 kJ mol-1`");
}

#[test]
fn imports_dollar_math_inside_ce_the_same_way() {
    assert_eq!(parsed_text("\\ce{$123 kJ mol-1$}"), "`123 kJ mol-1`");
}

#[test]
fn imports_a_sequence_of_macros_into_one_formula() {
    assert_eq!(
        parsed_text("\\ce{H2O} \\pu{18 g mol-1}"),
        "H_2O `18 g mol-1`"
    );
}

// -- LaTeX round trip ----------------------------------------------------

#[test]
fn round_trips_through_latex_and_reimport() {
    let sources = [
        "\\ce{H2O}",
        "\\ce{Ca^{2+}}",
        "\\ce{SO4^2-}",
        "\\ce{^{14}C}",
        "\\ce{2 H2O}",
        "\\ce{H2O(l)}",
        "\\ce{Ca(OH)2}",
        "\\ce{CuSO4.5H2O}",
        "\\ce{A-B}",
        "\\ce{A~>B}",
        "\\ce{A>-B}",
        "\\ce{A-<B}",
        "\\ce{A~~B}",
        "\\ce{A\\equiv{}B}",
        "\\ce{2H2 + O2 -> 2H2O}",
        "\\ce{A ->[cat: Pd][water] B}",
        "\\ce{Fe^{3+} + 3OH^- -> Fe(OH)3(s)}",
    ];
    for source in sources {
        let model = parse_mhchem(source).unwrap();
        let latex = asciichem::latex::render_formula(&model).unwrap();
        assert!(latex.starts_with("\\ce{"), "{source}: {latex}");
        let reimported = parse_mhchem(&latex).unwrap();
        assert_eq!(text(&reimported), text(&model), "{source}");
    }
}

// -- rejections ----------------------------------------------------------

#[test]
fn rejects_with_positioned_errors() {
    let table = [
        ("", "mhchem: input is empty at character 1"),
        ("H2O", "expected \\ce{...} or \\pu{...} at character 1"),
        (
            "\\bond{-}",
            "expected \\ce{...} or \\pu{...} at character 1",
        ),
        ("\\ce{H2O", "unterminated macro group at character 1"),
        ("\\ce{}", "expected a chemical formula at character 5"),
        (
            "\\ce{\\frac{A}{B}}",
            "unsupported command \\frac at character 5",
        ),
        ("\\ce{H2O2%}", "unsupported construct \"%\" at character 9"),
        (
            "\\ce{[Fe(CN)6]^4-}",
            "charge on a group is unsupported at character 14",
        ),
        ("\\ce{A ->}", "missing product after arrow at character 9"),
        (
            "\\ce{A ->[unterminated B}",
            "unterminated arrow conditions at character 9",
        ),
        (
            "\\ce{A ->[\\frac{x}{y}] B}",
            "command in arrow conditions is unsupported at character 10",
        ),
        (
            "\\ce{\\bond{xyz}}",
            "unsupported \\bond{xyz} at character 5",
        ),
        ("\\ce{H_{x}}", "unsupported subscript \"x\" at character 6"),
        ("\\ce{A^2}", "unsupported superscript \"2\" at character 6"),
        (
            "\\ce{^14}",
            "isotope prefix without a following element at character 5",
        ),
        (
            "\\ce{H2O} extra",
            "expected \\ce{...} or \\pu{...} at character 10",
        ),
        ("\\pu{}", "empty \\pu{} at character 1"),
    ];
    for (source, fragment) in table {
        let error = parse_mhchem(source).unwrap_err();
        assert!(
            error.message.contains(fragment),
            "{source:?}: {:?} missing {fragment:?}",
            error.message
        );
    }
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
        std::env::temp_dir().join(format!("asciichem-mhchem-test-{}", std::process::id())),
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
fn cli_converts_mhchem_to_asciichem_text_with_from_mhchem() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "\\ce{2H2 + O2 -> 2H2O}",
        "--from",
        "mhchem",
        "-t",
        "text",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.trim(), "2H_2 + O_2 -> 2H_2O");
}

#[test]
fn cli_renders_mhchem_to_latex_with_t_latex() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "\\ce{Ca^{2+}}",
        "--from",
        "mhchem",
        "-t",
        "latex",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.trim(), "\\ce{Ca^{2+}}");
}

#[test]
fn cli_exits_1_with_positioned_mhchem_error() {
    let cli = run_cli(&["convert", "-i", "\\ce{\\frac{A}{B}}", "--from", "mhchem"]);
    assert_eq!(cli.code, 1);
    assert!(
        cli.stderr.starts_with("Parse error: mhchem: "),
        "{}",
        cli.stderr
    );
}

#[test]
fn translate_mhchem_returns_canonical_text() {
    assert_eq!(translate_mhchem("\\ce{H2O}").unwrap(), "H_2O");
}
