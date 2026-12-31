//! OMML (Office Math Markup Language) output for embedded math
//! (asciichem-ruby#350). OMML is math: every byte comes from the
//! Plurimath family's OMML writer — this module only selects the
//! embedded-math nodes and joins their documents. Non-math nodes return
//! an error message (the CLI maps it to the Format-error exit 2 path).
use crate::math_plurimath::omml_for_source;
use crate::model::Node;

fn escape_xml(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn embedded_math_omml(source: &str) -> Result<String, String> {
    match omml_for_source(source) {
        Some(Ok(omml)) => Ok(omml),
        Some(Err(message)) => Err(format!("embedded math rendering: {message}")),
        // Math-less posture: the same degradation contract as the other
        // math formats (the source renders as plain text; corpus
        // referenceRender rows skip).
        None => Ok(format!(
            "<m:oMath><m:r><m:t>{}</m:t></m:r></m:oMath>",
            escape_xml(source)
        )),
    }
}

/// Renders the OMML documents for the embedded-math nodes of a
/// document (one per node, joined by newlines). Non-math nodes return
/// the FormatError message.
pub fn render_formula(nodes: &[Node]) -> Result<String, String> {
    let message = "omml output needs embedded math (backtick-delimited AsciiMath)";
    let mut parts: Vec<String> = Vec::new();
    for node in nodes {
        match node {
            Node::EmbeddedMath(source) => parts.push(embedded_math_omml(source)?),
            _ => return Err(message.to_string()),
        }
    }
    Ok(parts.join("\n"))
}
