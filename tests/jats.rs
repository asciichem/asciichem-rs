//! JATS-compatible inline output (asciichem-ruby#350): the reference
//! `Formatter::Jats` contract — `<alternatives>` with the MathML
//! rendering and an `<inline-graphic>` SVG data URI (omitted for
//! embedded-math-only nodes), `<disp-formula>` for reactions, and
//! escaped text for text-only nodes. Every output parses as XML
//! through the leptris engine.

use asciichem::jats::render_formula;
use asciichem::math_plurimath::math_available;
use asciichem::model::Node;

fn nodes(source: &str) -> Vec<Node> {
    asciichem::parse_nodes(source).unwrap()
}

fn render(source: &str) -> String {
    asciichem::jats::render(source).unwrap()
}

fn parse_xml(xml: &str) -> leptris::Document {
    leptris::Document::parse(xml.as_bytes()).expect("well-formed XML")
}

/// Strict RFC 4648 base64 decode (the test's independent check of the
/// data-URI payload).
fn base64_decode(encoded: &str) -> Vec<u8> {
    fn value(byte: u8) -> u32 {
        match byte {
            b'A'..=b'Z' => (byte - b'A') as u32,
            b'a'..=b'z' => (byte - b'a') as u32 + 26,
            b'0'..=b'9' => (byte - b'0') as u32 + 52,
            b'+' => 62,
            b'/' => 63,
            other => panic!("not a base64 character: {:?}", other as char),
        }
    }
    assert!(
        encoded.as_bytes().as_chunks::<4>().1.is_empty(),
        "padding-aligned base64"
    );
    let bytes = encoded.as_bytes();
    let mut out = Vec::new();
    for chunk in bytes.chunks(4) {
        let padding = chunk.iter().rev().take_while(|&&b| b == b'=').count();
        let mut triple = 0u32;
        for (index, &byte) in chunk.iter().enumerate() {
            let sextet = if byte == b'=' { 0 } else { value(byte) };
            triple |= sextet << (18 - 6 * index);
        }
        out.push(((triple >> 16) & 0xff) as u8);
        if padding < 2 {
            out.push(((triple >> 8) & 0xff) as u8);
        }
        if padding < 1 {
            out.push((triple & 0xff) as u8);
        }
    }
    out
}

fn inline_graphic_payload(xml: &str) -> String {
    let prefix = "data:image/svg+xml;base64,";
    let start = xml.find(prefix).expect("data URI prefix") + prefix.len();
    let rest = &xml[start..];
    let end = rest
        .find(|c: char| !(c.is_ascii_alphanumeric() || c == '+' || c == '/' || c == '='))
        .expect("data URI terminator");
    rest[..end].to_string()
}

#[test]
fn wraps_a_formula_in_alternatives_with_mathml_and_an_inline_graphic() {
    let xml = render("H_2O");
    assert!(!xml.contains("<?xml"), "{xml}");
    assert!(
        xml.starts_with(r#"<alternatives xmlns:xlink="http://www.w3.org/1999/xlink">"#),
        "{xml}"
    );
    assert!(
        xml.contains(r#"<math xmlns="http://www.w3.org/1998/Math/MathML">"#),
        "{xml}"
    );
    assert!(
        xml.contains(r#"<inline-graphic xlink:href="data:image/svg+xml;base64,"#),
        "{xml}"
    );
    assert!(xml.ends_with("</alternatives>"), "{xml}");
    parse_xml(&xml);
}

#[test]
fn embeds_the_svg_rendering_in_the_inline_graphic_data_uri() {
    let source = "H-O-H";
    let formula = nodes(source);
    let xml = render_formula(&formula).expect("jats");
    let encoded = inline_graphic_payload(&xml);
    let decoded = base64_decode(&encoded);
    let svg = asciichem::svg::render_linear_formula(&formula);
    assert_eq!(
        String::from_utf8(decoded).expect("utf-8 svg"),
        svg,
        "the data URI carries the linear SVG rendering"
    );
}

#[test]
fn embeds_the_exact_mathml_rendering() {
    let source = "H_2O";
    let formula = nodes(source);
    let xml = render_formula(&formula).expect("jats");
    let start = xml.find("<math").expect("math start");
    let end = xml.find("</math>").expect("math end") + "</math>".len();
    let math = &xml[start..end];
    let expected = asciichem::mathml::render_formula(&formula).expect("mathml");
    let expected = expected
        .trim_start_matches("<?xml")
        .split_once("?>")
        .map(|(_, rest)| rest)
        .unwrap_or(&expected)
        .trim();
    assert_eq!(math, expected);
}

#[test]
fn renders_embedded_math_without_an_inline_graphic() {
    let source = "`K_c = 1`";
    if !math_available() {
        // The documented math-less posture: the MathML formatter's
        // embedded-math error propagates unchanged.
        let error = render_formula(&nodes(source)).unwrap_err();
        assert!(error.to_string().contains("embedded math"), "{error}");
        return;
    }
    let xml = render(source);
    assert!(xml.starts_with("<alternatives>"), "{xml}");
    assert!(xml.contains("<math"), "{xml}");
    assert!(!xml.contains("inline-graphic"), "{xml}");
    assert!(!xml.contains("xmlns:xlink"), "{xml}");
    parse_xml(&xml);
}

#[test]
fn renders_mixed_embedded_math_and_structure_with_a_numbered_inline_graphic() {
    let source = "`K_c = 1` H_2O";
    if !math_available() {
        let error = render_formula(&nodes(source)).unwrap_err();
        assert!(error.to_string().contains("embedded math"), "{error}");
        return;
    }
    let xml = render(source);
    assert!(xml.contains("<math"), "{xml}");
    assert!(xml.contains("<inline-graphic"), "{xml}");
    parse_xml(&xml);
}

#[test]
fn wraps_reactions_in_disp_formula() {
    let xml = render("H_2 + O_2 -> H_2O");
    assert!(xml.starts_with("<disp-formula>"), "{xml}");
    assert!(
        xml.contains(r#"<alternatives xmlns:xlink="http://www.w3.org/1999/xlink">"#),
        "{xml}"
    );
    assert!(
        xml.contains(r#"<inline-graphic xlink:href="data:image/svg+xml;base64,"#),
        "{xml}"
    );
    assert!(xml.ends_with("</alternatives></disp-formula>"), "{xml}");
    parse_xml(&xml);
}

#[test]
fn wraps_reaction_cascades_in_disp_formula() {
    let xml = render("A -> B -> C");
    assert!(xml.starts_with("<disp-formula>"), "{xml}");
    parse_xml(&xml);
}

#[test]
fn renders_text_nodes_as_escaped_text_inside_alternatives() {
    let xml = render(r#""hello <world> & friends""#);
    assert_eq!(
        xml,
        "<alternatives>hello &lt;world&gt; &amp; friends</alternatives>"
    );
    let document = parse_xml(&xml);
    assert_eq!(
        document.root().expect("root").text(),
        Some("hello <world> & friends")
    );
}

#[test]
fn is_deterministic() {
    assert_eq!(render("H_2O"), render("H_2O"));
}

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
        std::env::temp_dir().join(format!("asciichem-jats-test-{}", std::process::id())),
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
fn cli_emits_jats_with_convert_t_jats() {
    let cli = run_cli(&["convert", "-i", "H_2O", "-t", "jats"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli.stdout.contains("<alternatives"), "{}", cli.stdout);
    assert!(cli.stdout.contains("<inline-graphic"), "{}", cli.stdout);
    assert!(!cli.stdout.contains("<?xml"), "{}", cli.stdout);
}

#[test]
fn cli_emits_disp_formula_for_reactions() {
    let cli = run_cli(&["convert", "-i", "H_2 + O_2 -> H_2O", "-t", "jats"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli.stdout.contains("<disp-formula>"), "{}", cli.stdout);
    assert!(cli.stdout.contains("<inline-graphic"), "{}", cli.stdout);
}
