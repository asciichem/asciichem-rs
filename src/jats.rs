//! JATS-compatible inline output (asciichem-ruby#350). The whole
//! rendering is one well-formed XML element serialized through
//! leptris (the XML layer):
//!
//! ```text
//! <alternatives xmlns:xlink="http://www.w3.org/1999/xlink">
//!   <math xmlns="http://www.w3.org/1998/Math/MathML">...</math>
//!   <inline-graphic xlink:href="data:image/svg+xml;base64,..."/>
//! </alternatives>
//! ```
//!
//! - `<math>` is the existing MathML rendering (identical to
//!   `mathml::render_formula`; embedded math arrives through
//!   Plurimath), parsed and adopted into the output document through
//!   the leptris engine.
//! - `<inline-graphic>` carries the deterministic linear SVG rendering
//!   (identical to `svg::render_linear_formula`) as a base64 data URI
//!   for structures; embedded-math-only nodes omit the graphic (and
//!   the `xmlns:xlink` declaration).
//! - A reaction (or cascade) is block-level: the output root is
//!   `<disp-formula>` wrapping the `<alternatives>`.
//! - Plain text (a Text node, or a formula of Text nodes only)
//!   renders as escaped text inside `<alternatives>`.
//!
//! Every byte of XML — element construction, text escaping, adopted
//! MathML subtrees, and serialization — comes from the linked leptris
//! engine; the base64 payload is the std-only strict RFC 4648 encoder
//! below (padded, no line breaks).

use crate::model::Node;

/// The xlink namespace declared on `<alternatives>` when an
/// `<inline-graphic>` rides inside it.
const XLINK_NS: &str = "http://www.w3.org/1999/xlink";
/// The data-URI prefix of the inline-graphic payload.
const SVG_DATA_URI: &str = "data:image/svg+xml;base64,";

/// Renders already-built nodes as the JATS-compatible fragment — the
/// grammar-independent seam (`convert -t jats`, any `--from` grammar).
/// Embedded math renders through the same math engine as the MathML
/// formatter, so its errors propagate unchanged (the math-less posture
/// reports unsupported for embedded math; plain structures and text
/// never need the engine). Every other failure is a leptris engine
/// error.
pub fn render_formula(nodes: &[Node]) -> Result<String, crate::ParseError> {
    let document = leptris::Document::new().map_err(engine_error)?;
    if block_reaction(nodes) {
        let root = document
            .create_element("disp-formula")
            .map_err(engine_error)?;
        let root_element = element_of(&root)?;
        let alternatives = build_alternatives(&document, nodes)?;
        root_element.add_child(alternatives).map_err(engine_error)?;
        document.set_root(root).map_err(engine_error)?;
        serialize(&document)
    } else if text_only(nodes) {
        build_text_alternatives(&document, nodes)
    } else {
        let alternatives = build_alternatives(&document, nodes)?;
        document.set_root(alternatives).map_err(engine_error)?;
        serialize(&document)
    }
}

/// Parses AsciiChem text and renders the JATS-compatible fragment —
/// the convenience seam mirroring the reference `parse(...).to_jats`.
pub fn render(input: &str) -> Result<String, crate::ParseError> {
    render_formula(&crate::parse_nodes(input)?)
}

/// A reaction or reaction cascade is block-level: a bare Reaction /
/// ReactionCascade node, or a formula whose single node is one (the
/// reference `block_reaction?`).
fn block_reaction(nodes: &[Node]) -> bool {
    nodes.len() == 1 && matches!(nodes[0], Node::Reaction(_) | Node::ReactionCascade(_))
}

/// A Text node, or a formula of Text nodes only, renders as escaped
/// text inside `<alternatives>` — no math, no graphic.
fn text_only(nodes: &[Node]) -> bool {
    !nodes.is_empty() && nodes.iter().all(|node| matches!(node, Node::Text(_)))
}

/// Whether the node carries an `<inline-graphic>`: embedded-math-only
/// (and/or text) formulas omit it; every other formula — and every
/// non-formula node except bare EmbeddedMath — carries one.
fn graphic(nodes: &[Node]) -> bool {
    !nodes
        .iter()
        .all(|node| matches!(node, Node::EmbeddedMath(_) | Node::Text(_)))
}

/// The concatenated text of a text-only node list (the reference
/// joins the Text contents with no separator).
fn text_content(nodes: &[Node]) -> String {
    let mut text = String::new();
    for node in nodes {
        if let Node::Text(content) = node {
            text.push_str(content);
        }
    }
    text
}

fn build_text_alternatives(
    document: &leptris::Document,
    nodes: &[Node],
) -> Result<String, crate::ParseError> {
    let root = document
        .create_element("alternatives")
        .map_err(engine_error)?;
    let root_element = element_of(&root)?;
    let text_node = document
        .create_text(&text_content(nodes))
        .map_err(engine_error)?;
    root_element.add_child(text_node).map_err(engine_error)?;
    document.set_root(root).map_err(engine_error)?;
    serialize(document)
}

/// Builds the (detached) `<alternatives>` element: `xmlns:xlink` when
/// a graphic rides inside, then the MathML subtree and — where the
/// node is not embedded-math-only — the inline-graphic.
fn build_alternatives<'doc>(
    document: &'doc leptris::Document,
    nodes: &[Node],
) -> Result<leptris::Node<'doc>, crate::ParseError> {
    let alternatives = document
        .create_element("alternatives")
        .map_err(engine_error)?;
    let element = element_of(&alternatives)?;
    if graphic(nodes) {
        element
            .set_attribute("xmlns:xlink", XLINK_NS)
            .map_err(engine_error)?;
    }
    add_math_and_graphic(document, &element, nodes)?;
    Ok(alternatives)
}

fn add_math_and_graphic(
    document: &leptris::Document,
    parent: &leptris::Element<'_>,
    nodes: &[Node],
) -> Result<(), crate::ParseError> {
    // The MathML rendering is parsed into its own document, then its
    // root is adopted (deep-copied into the output document's pool) by
    // the engine — the same cross-document splice the reference makes.
    let mathml = crate::mathml::render_formula(nodes)?;
    let math_document = leptris::Document::parse(mathml.as_bytes()).map_err(engine_error)?;
    let math_root = math_document.root().ok_or_else(|| crate::ParseError {
        message: "JATS: the MathML rendering has no root element".to_string(),
    })?;
    parent
        .add_child(math_root.as_node())
        .map_err(engine_error)?;
    if !graphic(nodes) {
        return Ok(());
    }
    let graphic_element = document
        .create_element("inline-graphic")
        .map_err(engine_error)?;
    let element = element_of(&graphic_element)?;
    let svg = crate::svg::render_linear_formula(nodes);
    let href = format!("{SVG_DATA_URI}{}", base64_encode(svg.as_bytes()));
    element
        .set_attribute("xlink:href", &href)
        .map_err(engine_error)?;
    parent.add_child(graphic_element).map_err(engine_error)?;
    Ok(())
}

fn element_of<'doc>(
    node: &leptris::Node<'doc>,
) -> Result<leptris::Element<'doc>, crate::ParseError> {
    node.element().ok_or_else(|| crate::ParseError {
        message: "JATS: the created XML node is not an element".to_string(),
    })
}

/// Serializes compactly with no XML declaration — the reference
/// `doc.to_xml(no_decl: true)` shape (indent 0, XML method forced).
fn serialize(document: &leptris::Document) -> Result<String, crate::ParseError> {
    let options = leptris::SerializeOptions {
        indent: 0,
        xml_declaration: false,
        expand_empty: false,
        html_method: leptris::HtmlMethod::Xml,
        indent_html: false,
    };
    leptris::serialize_with(document, &options).map_err(engine_error)
}

fn engine_error(error: leptris::Error) -> crate::ParseError {
    crate::ParseError {
        message: format!("leptris engine error: {error}"),
    }
}

/// The RFC 4648 base64 alphabet (`+` and `/`, padded with `=`).
const BASE64_ALPHABET: &[u8; 64] =
    b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

/// Strict RFC 4648 base64: standard alphabet, `=` padding, no line
/// breaks — the `Base64.strict_encode64` contract the reference's
/// data URI uses. Std-only: the crate carries no base64 dependency.
pub(crate) fn base64_encode(input: &[u8]) -> String {
    let mut out = String::with_capacity(input.len().div_ceil(3) * 4);
    for chunk in input.chunks(3) {
        let b0 = chunk[0] as u32;
        let b1 = if chunk.len() > 1 { chunk[1] as u32 } else { 0 };
        let b2 = if chunk.len() > 2 { chunk[2] as u32 } else { 0 };
        let triple = (b0 << 16) | (b1 << 8) | b2;
        out.push(BASE64_ALPHABET[((triple >> 18) & 0x3f) as usize] as char);
        out.push(BASE64_ALPHABET[((triple >> 12) & 0x3f) as usize] as char);
        if chunk.len() > 1 {
            out.push(BASE64_ALPHABET[((triple >> 6) & 0x3f) as usize] as char);
        } else {
            out.push('=');
        }
        if chunk.len() > 2 {
            out.push(BASE64_ALPHABET[(triple & 0x3f) as usize] as char);
        } else {
            out.push('=');
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base64_encodes_rfc_4648_vectors() {
        assert_eq!(base64_encode(b""), "");
        assert_eq!(base64_encode(b"f"), "Zg==");
        assert_eq!(base64_encode(b"fo"), "Zm8=");
        assert_eq!(base64_encode(b"foo"), "Zm9v");
        assert_eq!(base64_encode(b"foob"), "Zm9vYg==");
        assert_eq!(base64_encode(b"fooba"), "Zm9vYmE=");
        assert_eq!(base64_encode(b"foobar"), "Zm9vYmFy");
    }

    #[test]
    fn base64_uses_the_standard_alphabet_for_all_byte_values() {
        let bytes: Vec<u8> = (0u8..=255).collect();
        let encoded = base64_encode(&bytes);
        assert_eq!(encoded.len(), 344);
        assert_eq!(&encoded[..4], "AAEC");
        assert_eq!(&encoded[encoded.len() - 4..], "/w==");
        assert!(!encoded.contains('\n'));
        assert!(!encoded.contains('-'));
        assert!(!encoded.contains('_'));
    }

    #[test]
    fn base64_encodes_utf8_bytes() {
        // The SVG payload carries the Unicode arrow glyphs as UTF-8.
        assert_eq!(base64_encode("→".as_bytes()), "4oaS");
    }

    #[test]
    fn classification_matches_the_reference() {
        let nodes = |source: &str| crate::parse_nodes(source).unwrap();
        assert!(super::text_only(&nodes("\"a\"")));
        assert!(!super::text_only(&nodes("H_2O")));
        assert!(super::block_reaction(&nodes("A -> B")));
        assert!(super::block_reaction(&nodes("A -> B -> C")));
        assert!(!super::block_reaction(&nodes("H_2O")));
        assert!(super::graphic(&nodes("H_2O")));
        assert!(super::graphic(&nodes("\"a\" H_2O")));
    }
}
