//! The `asciichem mcp` stdio Model Context Protocol server: handshake,
//! tools/list, every tool, resources, and the JSON-RPC error paths —
//! driven through the built binary over piped stdin/stdout.

use std::io::Write;
use std::process::{Command, Stdio};

use serde_json::{json, Value};

/// Runs `asciichem mcp` with one JSON request per line and returns the
/// parsed response lines (one per request that expects a reply).
fn run_requests(requests: &[String]) -> Vec<Value> {
    let mut child = Command::new(env!("CARGO_BIN_EXE_asciichem"))
        .arg("mcp")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn asciichem mcp");
    {
        let stdin = child.stdin.as_mut().expect("piped stdin");
        for request in requests {
            writeln!(stdin, "{request}").expect("write request");
        }
    }
    let output = child.wait_with_output().expect("wait for asciichem mcp");
    assert!(
        output.status.success(),
        "asciichem mcp exited with {:?}\nstderr: {}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout)
        .expect("UTF-8 stdout")
        .lines()
        .map(|line| serde_json::from_str(line).expect("response line is JSON"))
        .collect()
}

fn mcp(requests: &[Value]) -> Vec<Value> {
    let lines: Vec<String> = requests.iter().map(Value::to_string).collect();
    run_requests(&lines)
}

fn tool_call(name: &str, arguments: Value) -> Value {
    json!({
        "jsonrpc": "2.0",
        "id": 1,
        "method": "tools/call",
        "params": { "name": name, "arguments": arguments }
    })
}

/// The text content of a successful tools/call response.
fn tool_text(response: &Value) -> &str {
    assert!(
        response.get("error").is_none(),
        "unexpected JSON-RPC error: {response}"
    );
    assert_ne!(
        response["result"]["isError"], true,
        "unexpected tool error: {response}"
    );
    response["result"]["content"][0]["text"]
        .as_str()
        .expect("text content")
}

#[test]
fn initialize_negotiates_a_supported_protocol_version() {
    let responses = mcp(&[
        json!({
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "protocolVersion": "2025-03-26",
                "capabilities": {},
                "clientInfo": { "name": "test", "version": "1" }
            }
        }),
        json!({ "jsonrpc": "2.0", "method": "notifications/initialized" }),
        json!({ "jsonrpc": "2.0", "id": 2, "method": "ping" }),
    ]);
    assert_eq!(responses.len(), 2, "the notification gets no response");
    let init = &responses[0];
    assert_eq!(init["id"], 1);
    assert_eq!(init["result"]["protocolVersion"], "2025-03-26");
    assert_eq!(init["result"]["serverInfo"]["name"], "asciichem");
    assert_eq!(
        init["result"]["serverInfo"]["version"],
        env!("CARGO_PKG_VERSION")
    );
    assert!(init["result"]["capabilities"]["tools"].is_object());
    assert!(init["result"]["capabilities"]["resources"].is_object());
    assert_eq!(responses[1]["result"], json!({}));
}

#[test]
fn initialize_falls_back_to_the_latest_protocol_version() {
    let responses = mcp(&[json!({
        "jsonrpc": "2.0",
        "id": 1,
        "method": "initialize",
        "params": { "protocolVersion": "1999-01-01" }
    })]);
    assert_eq!(responses[0]["result"]["protocolVersion"], "2025-06-18");
}

#[test]
fn tools_list_exposes_the_full_tool_table() {
    let responses = mcp(&[json!({ "jsonrpc": "2.0", "id": 1, "method": "tools/list" })]);
    let tools = responses[0]["result"]["tools"]
        .as_array()
        .expect("tools array");
    let names: Vec<&str> = tools
        .iter()
        .map(|tool| tool["name"].as_str().expect("tool name"))
        .collect();
    for expected in [
        "parse",
        "render",
        "convert",
        "lint",
        "identity",
        "validate",
        "roundtrip",
        "balance",
        "mass",
        "oxidation",
        "version",
    ] {
        assert!(names.contains(&expected), "missing tool {expected}");
    }
    for tool in tools {
        let description = tool["description"].as_str().unwrap_or_default();
        assert!(!description.is_empty(), "tool without description: {tool}");
        assert_eq!(tool["inputSchema"]["type"], "object");
    }
}

#[test]
fn parse_returns_canonical_text_and_the_formula_wire() {
    let responses = mcp(&[tool_call("parse", json!({ "input": "H_2O" }))]);
    let payload: Value = serde_json::from_str(tool_text(&responses[0])).expect("payload JSON");
    assert_eq!(payload["text"], "H_2O");
    assert_eq!(payload["model"]["type"], "formula");
}

#[test]
fn render_and_convert_cover_the_format_table() {
    let cases = [
        ("H_2O", "text", "H_2O"),
        ("H_2O", "mathml", "<math"),
        ("H_2O", "svg", "<svg"),
        ("H-O-H", "structural-svg", "<svg"),
        ("H_2O", "html", "<sub>2</sub>"),
        ("H_2O", "latex", "\\ce{H2O}"),
        ("H-O-H", "cml", "<cml"),
        ("H_2O", "model-json", "\"type\":\"formula\""),
        ("H-O-H", "smiles", "[H]O[H]"),
        ("H-O-H", "molfile", "V2000"),
    ];
    let mut requests = Vec::new();
    for (input, format, _) in cases {
        requests.push(tool_call(
            "render",
            json!({ "input": input, "format": format }),
        ));
    }
    let responses = mcp(&requests);
    for ((input, format, needle), response) in cases.into_iter().zip(&responses) {
        let text = tool_text(response);
        assert!(
            text.contains(needle),
            "render {input:?} -> {format}: expected {needle:?} in {text:?}"
        );
    }
    // `convert` is the CLI-named alias of `render`.
    let responses = mcp(&[tool_call(
        "convert",
        json!({ "input": "H_2O", "format": "text" }),
    )]);
    assert_eq!(tool_text(&responses[0]), "H_2O");
}

#[test]
fn render_accepts_the_from_grammars() {
    let responses = mcp(&[
        tool_call(
            "render",
            json!({ "input": "CCO", "from": "smiles", "format": "text" }),
        ),
        tool_call(
            "render",
            json!({ "input": "CH_3-CH_2-OH", "from": "asciichem", "format": "text" }),
        ),
    ]);
    assert_eq!(tool_text(&responses[0]), "C-C-O");
    assert_eq!(tool_text(&responses[1]), "CH_3-CH_2-OH");
}

#[test]
fn render_and_parse_accept_the_extended_grammars() {
    let responses = mcp(&[
        tool_call("parse", json!({ "input": "\\ce{H2O}", "from": "mhchem" })),
        tool_call(
            "render",
            json!({ "input": "PEPTIDE1{A}$$$$V2.0", "from": "helm", "format": "text" }),
        ),
        tool_call(
            "parse",
            json!({ "input": "InChI=1S/H2O/h1H2", "from": "inchi" }),
        ),
    ]);
    let mhchem: Value = serde_json::from_str(tool_text(&responses[0])).expect("parse payload");
    assert_eq!(mhchem["text"], "H_2O");
    assert_eq!(tool_text(&responses[1]), "peptide(direction=N->C){Ala}");
    let inchi: Value = serde_json::from_str(tool_text(&responses[2])).expect("parse payload");
    assert!(
        inchi["model"].to_string().contains("\"element\":\"O\""),
        "inchi model: {}",
        inchi["model"]
    );
}

#[test]
fn render_covers_the_extended_format_table() {
    let cases = [
        ("H-O-H", "sdf", "V2000"),
        ("H-O-H", "xyz", "H"),
        (
            "peptide(direction=N->C){Ala-Gly}",
            "helm",
            "PEPTIDE1{A.G}$$$$V2.0",
        ),
        ("H_2O", "jats", "alternatives"),
        ("`K_c = 1`", "omml", "<m:oMath"),
    ];
    let mut requests = Vec::new();
    for (input, format, _) in cases {
        requests.push(tool_call(
            "render",
            json!({ "input": input, "format": format }),
        ));
    }
    let responses = mcp(&requests);
    for ((input, format, needle), response) in cases.into_iter().zip(&responses) {
        let text = tool_text(response);
        assert!(
            text.contains(needle),
            "render {input:?} -> {format}: expected {needle:?} in {text:?}"
        );
    }
}

#[test]
fn quantity_tools_return_the_cli_json_payloads() {
    let responses = mcp(&[
        tool_call("balance", json!({ "input": "H_2 + O_2 -> H_2O" })),
        tool_call("mass", json!({ "input": "H_2O" })),
        tool_call("oxidation", json!({ "input": "H_2SO_4" })),
        tool_call("balance", json!({ "input": "H_2O" })),
    ]);
    let balance: Value = serde_json::from_str(tool_text(&responses[0])).expect("balance payload");
    assert_eq!(balance["balanced"], "2H_2 + O_2 -> 2H_2O");
    assert_eq!(
        balance["reactants"],
        json!([
            { "formula": "H_2", "coefficient": 2 },
            { "formula": "O_2", "coefficient": 1 }
        ])
    );
    let mass: Value = serde_json::from_str(tool_text(&responses[1])).expect("mass payload");
    assert_eq!(mass["formula"], "H_2O");
    assert_eq!(mass["molar_mass"], 18.015);
    let oxidation: Value =
        serde_json::from_str(tool_text(&responses[2])).expect("oxidation payload");
    assert_eq!(oxidation["formula"], "H_2SO_4");
    let by_element = oxidation["by_element"].as_array().unwrap();
    assert!(by_element
        .iter()
        .any(|row| row["element"] == "S" && row["oxidation_state"] == 6));
    assert_eq!(responses[3]["result"]["isError"], true);
}

#[test]
fn lint_returns_the_findings_payload() {
    let responses = mcp(&[tool_call("lint", json!({ "input": "H_2O" }))]);
    let payload: Value = serde_json::from_str(tool_text(&responses[0])).expect("lint payload");
    assert_eq!(payload["clean"], true);
    assert_eq!(payload["findings"], json!([]));
}

#[test]
fn identity_derives_inchi_and_inchikey_offline() {
    // Identity needs an explicit-bond structure (H-O-H), not a formula.
    let responses = mcp(&[tool_call("identity", json!({ "input": "H-O-H" }))]);
    let payload: Value = serde_json::from_str(tool_text(&responses[0])).expect("identity payload");
    assert_eq!(payload["inchi"], "InChI=1S/H2O/h1H2");
    assert_eq!(payload["inchikey"], "XLYOFNOQVPJJNP-UHFFFAOYSA-N");
}

#[test]
fn validate_checks_cas_numbers() {
    let responses = mcp(&[
        tool_call(
            "validate",
            json!({ "convention": "cas", "value": "50-78-2" }),
        ),
        tool_call(
            "validate",
            json!({ "convention": "cas", "value": "50-78-3" }),
        ),
    ]);
    let good: Value = serde_json::from_str(tool_text(&responses[0])).expect("validate payload");
    assert_eq!(good["valid"], true);
    let bad: Value = serde_json::from_str(tool_text(&responses[1])).expect("validate payload");
    assert_eq!(bad["valid"], false);
    assert_ne!(bad["message"], "ok");
}

#[test]
fn roundtrip_reports_canonical_text() {
    let responses = mcp(&[
        tool_call("roundtrip", json!({ "input": "H_2O" })),
        tool_call("roundtrip", json!({ "input": "Ca^+2" })),
    ]);
    let ok: Value = serde_json::from_str(tool_text(&responses[0])).expect("roundtrip payload");
    assert_eq!(ok["ok"], true);
    assert_eq!(ok["text"], "H_2O");
    let canonicalised: Value =
        serde_json::from_str(tool_text(&responses[1])).expect("roundtrip payload");
    assert_eq!(canonicalised["ok"], false);
    assert_eq!(canonicalised["text"], "Ca^2+");
}

#[test]
fn version_reports_the_crate_version() {
    let responses = mcp(&[tool_call("version", json!({}))]);
    assert_eq!(
        tool_text(&responses[0]),
        format!("asciichem {}", env!("CARGO_PKG_VERSION"))
    );
}

#[test]
fn parse_error_is_a_tool_error_and_the_server_keeps_serving() {
    let responses = mcp(&[
        tool_call("render", json!({ "input": "Ca(OH_2", "format": "text" })),
        tool_call("identity", json!({ "input": "H_2O" })),
        json!({ "jsonrpc": "2.0", "id": 3, "method": "ping" }),
    ]);
    let failure = &responses[0]["result"];
    assert_eq!(failure["isError"], true);
    assert!(!failure["content"][0]["text"]
        .as_str()
        .unwrap_or_default()
        .is_empty());
    // The identity tool also fails on a formula without bonds — as a
    // tool error, not a crash; then ping still answers.
    assert_eq!(responses[1]["result"]["isError"], true);
    assert_eq!(responses[2]["result"], json!({}));
}

#[test]
fn bad_params_and_unknown_tools_are_jsonrpc_errors() {
    let responses = mcp(&[
        tool_call("frobnicate", json!({})),
        tool_call("render", json!({ "input": "H_2O", "format": "nope" })),
        tool_call("render", json!({ "format": "text" })),
        tool_call(
            "render",
            json!({ "input": "H_2O", "format": "text", "from": "nope" }),
        ),
        json!({ "jsonrpc": "2.0", "id": 5, "method": "does/not/exist" }),
    ]);
    for response in &responses[..4] {
        assert_eq!(response["error"]["code"], -32602, "response: {response}");
    }
    assert_eq!(responses[4]["error"]["code"], -32601);
}

#[test]
fn malformed_json_is_a_parse_error() {
    let responses = run_requests(&[
        "{not json".to_string(),
        json!({ "jsonrpc": "2.0", "id": 2, "method": "ping" }).to_string(),
    ]);
    assert_eq!(responses[0]["error"]["code"], -32700);
    assert!(responses[0]["id"].is_null());
    assert_eq!(responses[1]["result"], json!({}));
}

#[test]
fn resources_list_and_read_return_the_cheatsheet_and_wire_reference() {
    let responses = mcp(&[
        json!({ "jsonrpc": "2.0", "id": 1, "method": "resources/list" }),
        json!({
            "jsonrpc": "2.0",
            "id": 2,
            "method": "resources/read",
            "params": { "uri": "asciichem://syntax/cheatsheet" }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 3,
            "method": "resources/read",
            "params": { "uri": "asciichem://model/wire" }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 4,
            "method": "resources/read",
            "params": { "uri": "asciichem://nope" }
        }),
    ]);
    let resources = responses[0]["result"]["resources"]
        .as_array()
        .expect("resources array");
    let uris: Vec<&str> = resources
        .iter()
        .map(|resource| resource["uri"].as_str().expect("uri"))
        .collect();
    assert!(uris.contains(&"asciichem://syntax/cheatsheet"));
    assert!(uris.contains(&"asciichem://model/wire"));
    let cheatsheet = responses[1]["result"]["contents"][0]["text"]
        .as_str()
        .expect("cheatsheet text");
    assert!(cheatsheet.contains("AsciiChem"));
    let wire = responses[2]["result"]["contents"][0]["text"]
        .as_str()
        .expect("wire text");
    assert!(wire.contains("\"type\": \"formula\""));
    assert_eq!(responses[3]["error"]["code"], -32602);
}

#[test]
fn cli_tree_lists_the_mcp_subcommand() {
    let output = Command::new(env!("CARGO_BIN_EXE_asciichem"))
        .arg("tree")
        .output()
        .expect("run asciichem tree");
    let stdout = String::from_utf8(output.stdout).expect("UTF-8 stdout");
    assert!(stdout.contains("mcp"), "tree output: {stdout}");
}
