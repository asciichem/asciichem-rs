//! The plurimath math engine — the OPTIONAL math extra for
//! asciichem-rs. The `plurimath` crate (the Plurimath family's Rust
//! engine, the same engine the Python and TypeScript packages
//! wrap; its `facade` feature is the parse/writer surface) renders
//! AsciiMath to MathML and LaTeX; embedded math
//! (`K_c = 1` between backticks) renders through it byte-identically
//! with the reference. AsciiMath is never reimplemented here.
//!
//! The engine stays OPTIONAL — behind the `math` cargo feature, never
//! a default dependency, so the default posture stays math-less
//! (embedded math reports unsupported; the corpus's referenceRender
//! rows skip — the documented degradation, not a silent drop).
//! Enabling the feature flips the posture:
//!
//! ```sh
//! cargo build --features math
//! ```
//!
//! CI mirrors the two-posture shape: the default job runs the
//! math-less posture; the `plurimath-posture` job builds and tests
//! with `--features math` and the referenceRender rows go live.

/// Whether the math engine is compiled in (the `math` cargo feature).
pub fn math_available() -> bool {
    cfg!(feature = "math")
}

/// The engine's MathML for an AsciiMath source: `None` in the
/// math-less posture; `Some(Err)` on an engine refusal.
pub fn mathml_for_source(source: &str) -> Option<Result<String, String>> {
    #[cfg(not(feature = "math"))]
    {
        let _ = source;
        None
    }
    #[cfg(feature = "math")]
    {
        let model = match plurimath::parse(source, "asciimath") {
            Ok(model) => model,
            Err(error) => return Some(Err(error_message(&error))),
        };
        Some(plurimath::writer::write(
            &model,
            "mathml",
            &serde_json::json!({ "displayStyle": true }),
        ))
    }
}

/// The engine's LaTeX for an AsciiMath source: `None` in the
/// math-less posture; `Some(Err)` on an engine refusal.
pub fn latex_for_source(source: &str) -> Option<Result<String, String>> {
    #[cfg(not(feature = "math"))]
    {
        let _ = source;
        None
    }
    #[cfg(feature = "math")]
    {
        let model = match plurimath::parse(source, "asciimath") {
            Ok(model) => model,
            Err(error) => return Some(Err(error_message(&error))),
        };
        Some(plurimath::writer::write(
            &model,
            "latex",
            &serde_json::json!({}),
        ))
    }
}

/// The engine's OMML for an AsciiMath source: `None` in the math-less
/// posture; `Some(Err)` on an engine refusal.
pub fn omml_for_source(source: &str) -> Option<Result<String, String>> {
    #[cfg(not(feature = "math"))]
    {
        let _ = source;
        None
    }
    #[cfg(feature = "math")]
    {
        let model = match plurimath::parse(source, "asciimath") {
            Ok(model) => model,
            Err(error) => return Some(Err(error_message(&error))),
        };
        Some(plurimath::writer::write(
            &model,
            "omml",
            &serde_json::json!({}),
        ))
    }
}

#[cfg(feature = "math")]
fn error_message(error: &serde_json::Value) -> String {
    error
        .get("message")
        .and_then(|value| value.as_str())
        .map(str::to_string)
        .unwrap_or_else(|| error.to_string())
}
