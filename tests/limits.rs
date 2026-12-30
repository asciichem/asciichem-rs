//! Resource limits for untrusted input (issue #144): input size and
//! bracket nesting depth, enforced before the parser runs.

use asciichem::molfile::parse_molfile;
use asciichem::smiles::parse_smiles;
use asciichem::{
    nesting_depth, parse_nodes, parse_to_text, ParseError, MAX_INPUT_BYTES, MAX_NESTING_DEPTH,
};

#[test]
fn limit_constants_match_the_ecosystem_contract() {
    assert_eq!(MAX_INPUT_BYTES, 1_048_576);
    assert_eq!(MAX_NESTING_DEPTH, 32);
}

#[test]
fn nesting_depth_counts_brackets_outside_quotes_and_math() {
    assert_eq!(nesting_depth("Ca(OH)_2"), 1);
    assert_eq!(nesting_depth("(NH_4)_2SO_4"), 1);
    assert_eq!(nesting_depth("crystal(a=1){C@f(0,0,0)}"), 2);
    assert_eq!(nesting_depth("H_2O"), 0);
    assert_eq!(nesting_depth("\"((((\""), 0);
    assert_eq!(nesting_depth("`((((`"), 0);
}

#[test]
fn deep_input_is_a_limit_error() {
    let depth = MAX_NESTING_DEPTH + 1;
    let source = format!("{}x{}", "(".repeat(depth), ")".repeat(depth));
    let error: ParseError = parse_nodes(&source).unwrap_err();
    assert!(error.is_limit(), "{error}");
    assert!(error.message.contains("nesting depth"), "{error}");
    assert!(parse_to_text(&source).unwrap_err().is_limit());
}

#[test]
fn depth_at_the_limit_is_not_a_limit_error() {
    let depth = MAX_NESTING_DEPTH;
    let source = format!("{}x{}", "(".repeat(depth), ")".repeat(depth));
    match parse_nodes(&source) {
        Ok(_) => {}
        Err(error) => assert!(!error.is_limit(), "{error}"),
    }
}

#[test]
fn oversized_input_is_a_limit_error() {
    let source = format!("H_2O{}", " ".repeat(MAX_INPUT_BYTES));
    let error = parse_nodes(&source).unwrap_err();
    assert!(error.is_limit(), "{error}");
    assert!(error.message.contains("input limit exceeded"), "{error}");
    assert!(error.message.contains("bytes exceeds"), "{error}");
    assert!(parse_to_text(&source).unwrap_err().is_limit());
}

#[test]
fn size_at_the_limit_is_not_a_limit_error() {
    let source = " ".repeat(MAX_INPUT_BYTES);
    match parse_nodes(&source) {
        Ok(_) => {}
        Err(error) => assert!(!error.is_limit(), "{error}"),
    }
}

#[test]
fn smiles_and_molfile_reject_oversized_input() {
    let source = "C".repeat(MAX_INPUT_BYTES + 1);
    assert!(parse_smiles(&source).unwrap_err().is_limit());
    assert!(parse_molfile(&source).unwrap_err().is_limit());
}
