//! InChI string input grammar (`convert --from inchi`): standard InChI
//! strings decode through chemomer's reverse layer into the model, and
//! malformed InChI strings are clean parse errors.

use std::process::Command;

fn run_cli(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_asciichem"))
        .args(args)
        .output()
        .expect("run asciichem")
}

#[test]
fn cli_converts_inchi_strings_to_model_and_smiles() {
    let output = run_cli(&[
        "convert",
        "-i",
        "InChI=1S/H2O/h1H2",
        "--from",
        "inchi",
        "-t",
        "model-json",
    ]);
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8(output.stdout).expect("UTF-8 stdout");
    let payload: serde_json::Value = serde_json::from_str(stdout.trim()).expect("model JSON");
    assert!(
        payload.to_string().contains("\"element\":\"O\""),
        "model JSON: {payload}"
    );

    let smiles = run_cli(&[
        "convert",
        "-i",
        "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
        "--from",
        "inchi",
        "-t",
        "smiles",
    ]);
    assert!(
        smiles.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&smiles.stderr)
    );
    let smiles_text = String::from_utf8(smiles.stdout).expect("UTF-8 stdout");
    assert!(!smiles_text.trim().is_empty());
}

#[test]
fn cli_rejects_invalid_inchi_with_a_parse_error() {
    let output = run_cli(&[
        "convert",
        "-i",
        "not-an-inchi",
        "--from",
        "inchi",
        "-t",
        "text",
    ]);
    assert_eq!(output.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.starts_with("Parse error: invalid InChI: "),
        "stderr: {stderr}"
    );
}
