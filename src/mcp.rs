//! The `asciichem mcp` subcommand: a stdio Model Context Protocol
//! server over newline-delimited JSON-RPC 2.0 (MCP stdio transport).
//!
//! It exposes the offline CLI surface — parse, render/convert, lint,
//! identity, validate, roundtrip, balance, mass, oxidation, version —
//! as MCP tools, plus the syntax cheat sheet and the wire reference as
//! resources. No network, no new dependencies, and the render dispatch
//! is the CLI's own [`crate::cli::render`] so the tool outputs stay
//! byte-identical with `asciichem convert`.
//!
//! Protocol: one JSON object per line on stdin; each request gets one
//! response line on stdout. Notifications (no `id`) are accepted
//! silently. stdout carries protocol messages only; diagnostics go to
//! stderr.

use std::io::{BufRead, Write};

use serde_json::{json, Value};

use crate::linter;
use crate::model::Node;
use crate::{identifiers, identity};

/// Protocol revisions this server speaks; `initialize` echoes the
/// client's revision when it is one of these, otherwise answers the
/// latest.
const SUPPORTED_PROTOCOL_VERSIONS: [&str; 3] = ["2024-11-05", "2025-03-26", "2025-06-18"];
const LATEST_PROTOCOL_VERSION: &str = "2025-06-18";

const CHEATSHEET_URI: &str = "asciichem://syntax/cheatsheet";
const WIRE_URI: &str = "asciichem://model/wire";

const CHEATSHEET: &str = include_str!("../docs/mcp-cheatsheet.md");
const WIRE_REFERENCE: &str = include_str!("../docs/mcp-model-wire.md");

const FROM_GRAMMARS: [&str; 11] = [
    "asciichem",
    "smiles",
    "reaction-smiles",
    "smarts",
    "molfile",
    "cif",
    "jcamp",
    "jdx",
    "mhchem",
    "helm",
    "inchi",
];
const FORMATS: [&str; 17] = [
    "mathml",
    "text",
    "html",
    "latex",
    "svg",
    "structural-svg",
    "model-json",
    "cml",
    "smiles",
    "reaction-smiles",
    "cif",
    "sdf",
    "xyz",
    "molfile",
    "omml",
    "jats",
    "helm",
];
const KNOWN_CONVENTIONS: [&str; 4] = ["cas", "inchi", "inchikey", "smiles"];

/// Runs the server until stdin reaches EOF. Protocol responses are
/// written to `out` one line per request; `err` receives only
/// transport-level diagnostics.
pub fn serve(input: &mut dyn BufRead, out: &mut dyn Write, err: &mut dyn Write) {
    let mut line = String::new();
    loop {
        line.clear();
        match input.read_line(&mut line) {
            Ok(0) => break,
            Ok(_) => {}
            Err(error) => {
                let _ = writeln!(err, "mcp: read error: {error}");
                break;
            }
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let Some(response) = handle_line(trimmed) else {
            continue;
        };
        if writeln!(out, "{response}").is_err() || out.flush().is_err() {
            break;
        }
    }
}

/// A tool failure: either a bad call (JSON-RPC -32602) or a
/// tool-level failure reported to the model as `isError: true`.
enum ToolError {
    Params(String),
    Tool(String),
}

impl ToolError {
    /// `(is_bad_params, message)`: bad params are JSON-RPC -32602;
    /// everything else is a tool-level `isError` result.
    fn into_parts(self) -> (bool, String) {
        match self {
            ToolError::Params(message) => (true, message),
            ToolError::Tool(message) => (false, message),
        }
    }
}

fn handle_line(line: &str) -> Option<String> {
    let request: Value = match serde_json::from_str(line) {
        Ok(value) => value,
        Err(_) => return Some(error_response(Value::Null, -32700, "Parse error")),
    };
    let Some(object) = request.as_object() else {
        return Some(error_response(Value::Null, -32600, "Invalid Request"));
    };
    let id = object.get("id").cloned();
    let Some(method) = object.get("method").and_then(Value::as_str) else {
        return Some(error_response(
            id.unwrap_or(Value::Null),
            -32600,
            "Invalid Request",
        ));
    };
    let params = object.get("params").cloned().unwrap_or(Value::Null);
    // A notification carries no id and gets no response.
    let id = id?;
    let outcome: Result<Value, (i64, String)> = match method {
        "initialize" => Ok(initialize_result(&params)),
        "ping" => Ok(json!({})),
        "tools/list" => Ok(json!({ "tools": tools_list() })),
        "tools/call" => call_tool(&params),
        "resources/list" => Ok(json!({ "resources": resources_list() })),
        "resources/read" => read_resource(&params),
        other => Err((-32601, format!("Method not found: {other}"))),
    };
    Some(match outcome {
        Ok(result) => result_response(id, result),
        Err((code, message)) => error_response(id, code, &message),
    })
}

fn result_response(id: Value, result: Value) -> String {
    json!({ "jsonrpc": "2.0", "id": id, "result": result }).to_string()
}

fn error_response(id: Value, code: i64, message: &str) -> String {
    json!({
        "jsonrpc": "2.0",
        "id": id,
        "error": { "code": code, "message": message }
    })
    .to_string()
}

fn initialize_result(params: &Value) -> Value {
    let requested = params.get("protocolVersion").and_then(Value::as_str);
    let version = match requested {
        Some(version) if SUPPORTED_PROTOCOL_VERSIONS.contains(&version) => version,
        _ => LATEST_PROTOCOL_VERSION,
    };
    json!({
        "protocolVersion": version,
        "capabilities": {
            "tools": { "listChanged": false },
            "resources": { "subscribe": false, "listChanged": false }
        },
        "serverInfo": { "name": "asciichem", "version": env!("CARGO_PKG_VERSION") }
    })
}

// -- tool descriptors ---------------------------------------------------

fn from_schema() -> Value {
    json!({
        "type": "string",
        "enum": FROM_GRAMMARS,
        "default": "asciichem",
        "description": "Input grammar of 'input' (default asciichem); multi-record SDF/XYZ remain CLI-only."
    })
}

fn tools_list() -> Value {
    json!([
        {
            "name": "parse",
            "description": "Parse any supported input grammar (AsciiChem, SMILES, reaction SMILES, SMARTS, molfile, CIF, JCAMP-DX, mhchem, HELM, or InChI) into the semantic model; returns the canonical AsciiChem text and the asciichem-model v1 wire JSON.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Source text." },
                    "from": from_schema()
                },
                "required": ["input"],
                "additionalProperties": false
            }
        },
        {
            "name": "render",
            "description": "Render any supported input grammar into an output format: mathml, text, html, latex, svg, structural-svg, model-json, cml, smiles, reaction-smiles, cif, sdf, xyz, molfile, omml, jats, helm.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Source text." },
                    "format": { "type": "string", "enum": FORMATS, "description": "Output format." },
                    "from": from_schema()
                },
                "required": ["input", "format"],
                "additionalProperties": false
            }
        },
        {
            "name": "convert",
            "description": "Alias of render (the CLI's convert command): source text + output format to rendered output.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Source text." },
                    "format": { "type": "string", "enum": FORMATS, "description": "Output format." },
                    "from": from_schema()
                },
                "required": ["input", "format"],
                "additionalProperties": false
            }
        },
        {
            "name": "lint",
            "description": "Run the AsciiChem linter (balance, charge, valence, isotopes, elements, rings, identifiers, identity cross-check). Returns JSON {clean, findings:[{severity,message,node,details}]}; clean is true when no finding has error severity.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Source text." },
                    "from": from_schema()
                },
                "required": ["input"],
                "additionalProperties": false
            }
        },
        {
            "name": "identity",
            "description": "Derive the InChI and InChIKey of a single molecule offline (chemomer engine built in). Returns JSON {inchi, inchikey}.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Source text with exactly one molecule." },
                    "from": from_schema()
                },
                "required": ["input"],
                "additionalProperties": false
            }
        },
        {
            "name": "validate",
            "description": "Offline identifier validation: check a CAS number, InChI, InChIKey or SMILES string. Returns JSON {valid, message}.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "convention": { "type": "string", "enum": KNOWN_CONVENTIONS },
                    "value": { "type": "string", "description": "The identifier string to validate." }
                },
                "required": ["convention", "value"],
                "additionalProperties": false
            }
        },
        {
            "name": "roundtrip",
            "description": "Parse the source and re-emit canonical text; reports whether the canonical text equals the input. Returns JSON {ok, text}.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Canonical AsciiChem text." }
                },
                "required": ["input"],
                "additionalProperties": false
            }
        },
        {
            "name": "balance",
            "description": "Balance a reaction (smallest positive integer coefficients). Returns JSON {balanced, reactants, products} matching the CLI's balance --json.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Reaction source text." },
                    "from": from_schema()
                },
                "required": ["input"],
                "additionalProperties": false
            }
        },
        {
            "name": "mass",
            "description": "Return molar mass, exact monoisotopic mass, and an element composition table. Returns JSON {formula, molar_mass, exact_mass, composition} matching the CLI's mass --json.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Formula source text." },
                    "from": from_schema()
                },
                "required": ["input"],
                "additionalProperties": false
            }
        },
        {
            "name": "oxidation",
            "description": "Assign oxidation states from standard rules and charge conservation. Returns JSON {formula, atoms, by_element} matching the CLI's oxidation --json.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "input": { "type": "string", "description": "Formula source text." },
                    "from": from_schema()
                },
                "required": ["input"],
                "additionalProperties": false
            }
        },
        {
            "name": "version",
            "description": "The asciichem CLI version string.",
            "inputSchema": {
                "type": "object",
                "properties": {},
                "additionalProperties": false
            }
        }
    ])
}

fn resources_list() -> Value {
    json!([
        {
            "uri": CHEATSHEET_URI,
            "name": "AsciiChem syntax cheat sheet",
            "description": "Every AsciiChem construct on one page: atoms, isotopes, bonds, reactions, states, phases, electron configuration, crystals, spectra, calculations, z-matrices, mechanisms, annotations, embedded math.",
            "mimeType": "text/markdown"
        },
        {
            "uri": WIRE_URI,
            "name": "asciichem-model v1 wire reference",
            "description": "The canonical wire JSON envelope and every node kind with its fields.",
            "mimeType": "text/markdown"
        }
    ])
}

fn read_resource(params: &Value) -> Result<Value, (i64, String)> {
    let uri = params
        .get("uri")
        .and_then(Value::as_str)
        .ok_or((-32602, "resources/read requires a string 'uri'".to_string()))?;
    let (mime, text) = match uri {
        CHEATSHEET_URI => ("text/markdown", CHEATSHEET),
        WIRE_URI => ("text/markdown", WIRE_REFERENCE),
        other => return Err((-32602, format!("Unknown resource: {other}"))),
    };
    Ok(json!({
        "contents": [{ "uri": uri, "mimeType": mime, "text": text }]
    }))
}

// -- tools/call ---------------------------------------------------------

fn call_tool(params: &Value) -> Result<Value, (i64, String)> {
    let Some(name) = params.get("name").and_then(Value::as_str) else {
        return Err((-32602, "tools/call requires a string 'name'".to_string()));
    };
    let arguments = match params.get("arguments") {
        None | Some(Value::Null) => json!({}),
        Some(value) if value.is_object() => value.clone(),
        Some(_) => return Err((-32602, "'arguments' must be an object".to_string())),
    };
    let outcome: Result<String, ToolError> = match name {
        "parse" => tool_parse(&arguments),
        "render" | "convert" => tool_render(&arguments),
        "lint" => tool_lint(&arguments),
        "identity" => tool_identity(&arguments),
        "validate" => tool_validate(&arguments),
        "roundtrip" => tool_roundtrip(&arguments),
        "balance" => tool_balance(&arguments),
        "mass" => tool_mass(&arguments),
        "oxidation" => tool_oxidation(&arguments),
        "version" => Ok(format!("asciichem {}", env!("CARGO_PKG_VERSION"))),
        other => return Err((-32602, format!("Unknown tool: {other}"))),
    };
    Ok(match outcome {
        Ok(text) => json!({
            "content": [{ "type": "text", "text": text }]
        }),
        Err(error) => {
            let (is_params, message) = error.into_parts();
            if is_params {
                return Err((-32602, message));
            }
            json!({
                "content": [{ "type": "text", "text": message }],
                "isError": true
            })
        }
    })
}

fn required_str(arguments: &Value, key: &str) -> Result<String, ToolError> {
    arguments
        .get(key)
        .and_then(Value::as_str)
        .map(str::to_string)
        .ok_or_else(|| ToolError::Params(format!("missing required string argument '{key}'")))
}

fn from_argument(arguments: &Value) -> Result<String, ToolError> {
    match arguments.get("from").and_then(Value::as_str) {
        None => Ok("asciichem".to_string()),
        Some(from) if FROM_GRAMMARS.contains(&from) => Ok(from.to_string()),
        Some(other) => Err(ToolError::Params(format!(
            "unknown 'from' grammar: {other} (expected one of {})",
            FROM_GRAMMARS.join(", ")
        ))),
    }
}

/// The MCP input is always source text — unlike the CLI's molfile
/// input, a path-looking string is never read from disk.
fn ingest(source: &str, from: &str) -> Result<Vec<Node>, String> {
    let mut documents = crate::cli::ingest_text(source, from).map_err(|error| error.to_string())?;
    if documents.len() > 1 {
        return Err("multi-record inputs (SDF, XYZ) are only supported by the CLI".to_string());
    }
    Ok(documents.pop().unwrap_or_default())
}

fn render(nodes: &[Node], format: &str) -> Result<String, ToolError> {
    crate::cli::render(nodes, format).map_err(|failure| ToolError::Tool(failure.line))
}

fn tool_parse(arguments: &Value) -> Result<String, ToolError> {
    let input = required_str(arguments, "input")?;
    let from = from_argument(arguments)?;
    let nodes = ingest(&input, &from).map_err(ToolError::Tool)?;
    let text = render(&nodes, "text")?;
    let model = render(&nodes, "model-json")?;
    let model: Value = serde_json::from_str(&model)
        .map_err(|error| ToolError::Tool(format!("model JSON: {error}")))?;
    Ok(json!({ "text": text, "model": model }).to_string())
}

fn tool_render(arguments: &Value) -> Result<String, ToolError> {
    let input = required_str(arguments, "input")?;
    let format = required_str(arguments, "format")?;
    if !FORMATS.contains(&format.as_str()) {
        return Err(ToolError::Params(format!(
            "unknown format: {format} (expected one of {})",
            FORMATS.join(", ")
        )));
    }
    let from = from_argument(arguments)?;
    let nodes = ingest(&input, &from).map_err(ToolError::Tool)?;
    render(&nodes, &format)
}

fn tool_lint(arguments: &Value) -> Result<String, ToolError> {
    let input = required_str(arguments, "input")?;
    let from = from_argument(arguments)?;
    let nodes = ingest(&input, &from).map_err(ToolError::Tool)?;
    let diagnostics = linter::run(&nodes);
    let clean = !diagnostics
        .iter()
        .any(|diagnostic| diagnostic.severity == linter::Severity::Error);
    let findings: Vec<Value> = diagnostics
        .iter()
        .map(|diagnostic| {
            json!({
                "severity": diagnostic.severity.as_str(),
                "message": diagnostic.message,
                "node": diagnostic.label,
                "details": diagnostic.details,
            })
        })
        .collect();
    Ok(json!({ "clean": clean, "findings": findings }).to_string())
}

fn tool_identity(arguments: &Value) -> Result<String, ToolError> {
    let input = required_str(arguments, "input")?;
    let from = from_argument(arguments)?;
    let nodes = ingest(&input, &from).map_err(ToolError::Tool)?;
    if let Some(kind) = nodes.iter().find_map(identity::not_inchi_able_kind) {
        return Err(ToolError::Tool(format!("not InChI-able: {kind}")));
    }
    let molecules = molecules_in(&nodes);
    if molecules.len() != 1 {
        return Err(ToolError::Tool(format!(
            "identity derivation needs exactly one molecule, got {}",
            molecules.len()
        )));
    }
    let derived = identity::derive(molecules[0])
        .map_err(|error| ToolError::Tool(error.message().to_string()))?;
    Ok(json!({ "inchi": derived.inchi, "inchikey": derived.inchikey }).to_string())
}

fn tool_validate(arguments: &Value) -> Result<String, ToolError> {
    let convention = required_str(arguments, "convention")?;
    let value = required_str(arguments, "value")?;
    if !KNOWN_CONVENTIONS.contains(&convention.as_str()) {
        return Err(ToolError::Params(format!(
            "unknown convention: {convention} (expected one of {})",
            KNOWN_CONVENTIONS.join(", ")
        )));
    }
    let message = identifiers::diagnostic(&convention, &value);
    Ok(json!({
        "valid": message.is_none(),
        "message": message.unwrap_or_else(|| "ok".to_string())
    })
    .to_string())
}

fn tool_roundtrip(arguments: &Value) -> Result<String, ToolError> {
    let input = required_str(arguments, "input")?;
    let text = crate::parse_to_text(&input).map_err(|error| ToolError::Tool(error.to_string()))?;
    Ok(json!({ "ok": text == input, "text": text }).to_string())
}

fn quantity_nodes(arguments: &Value) -> Result<Vec<Node>, ToolError> {
    let input = required_str(arguments, "input")?;
    let from = from_argument(arguments)?;
    ingest(&input, &from).map_err(ToolError::Tool)
}

fn tool_balance(arguments: &Value) -> Result<String, ToolError> {
    let nodes = quantity_nodes(arguments)?;
    crate::cli::balance_payload(&nodes)
        .map(|payload| payload.to_string())
        .map_err(|failure| ToolError::Tool(failure.line))
}

fn tool_mass(arguments: &Value) -> Result<String, ToolError> {
    let nodes = quantity_nodes(arguments)?;
    crate::cli::mass_payload(&nodes)
        .map(|payload| payload.to_string())
        .map_err(|failure| ToolError::Tool(failure.line))
}

fn tool_oxidation(arguments: &Value) -> Result<String, ToolError> {
    let nodes = quantity_nodes(arguments)?;
    crate::cli::oxidation_payload(&nodes)
        .map(|payload| payload.to_string())
        .map_err(|failure| ToolError::Tool(failure.line))
}

/// Molecules anywhere at the top level: direct formula nodes plus
/// reaction terms — the same walk the CLI's identity command uses.
fn molecules_in(nodes: &[Node]) -> Vec<&crate::model::Molecule> {
    let mut molecules = Vec::new();
    for node in nodes {
        match node {
            Node::Reaction(reaction) => {
                collect_molecules(reaction.reactants.iter(), &mut molecules);
                collect_molecules(reaction.products.iter(), &mut molecules);
            }
            Node::ReactionCascade(cascade) => {
                for step in &cascade.steps {
                    collect_molecules(step.reactants.iter(), &mut molecules);
                    collect_molecules(step.products.iter(), &mut molecules);
                }
            }
            Node::Molecule(molecule) => molecules.push(molecule),
            _ => {}
        }
    }
    molecules
}

fn collect_molecules<'a>(
    nodes: impl Iterator<Item = &'a Node>,
    molecules: &mut Vec<&'a crate::model::Molecule>,
) {
    for node in nodes {
        if let Node::Molecule(molecule) = node {
            molecules.push(molecule);
        }
    }
}
