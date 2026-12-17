//! Unit coverage for the plurimath math engine (asciichem::math_plurimath)
//! — the optional math extra. When the `math` feature is on (the
//! plurimath-posture CI job builds it), embedded math renders
//! byte-identically with the reference through the engine; without it the
//! renderers report the math-less posture — a posture, never a failure.

use asciichem::math_plurimath::{latex_for_source, math_available, mathml_for_source};

#[test]
fn detects_the_engine_posture() {
    assert_eq!(math_available(), cfg!(feature = "math"));
}

#[cfg(not(feature = "math"))]
#[test]
fn math_less_posture_yields_no_engine_output() {
    assert!(mathml_for_source("K_c = 1").is_none());
    assert!(latex_for_source("K_c = 1").is_none());
}

#[cfg(feature = "math")]
#[test]
fn engine_renders_asciimath_to_mathml_and_latex() {
    let mathml = mathml_for_source("K_c = 1")
        .expect("engine present")
        .expect("renders");
    assert!(mathml.contains("display=\"block\""), "{mathml}");
    assert!(mathml.contains("<msub>"), "{mathml}");
    let latex = latex_for_source("K_c = 1")
        .expect("engine present")
        .expect("renders");
    assert_eq!(latex, "K_{c} = 1");
}
