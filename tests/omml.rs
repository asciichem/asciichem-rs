//! OMML output for embedded math (asciichem-ruby#350): Plurimath's
//! OMML writer when the `math` feature is on, the documented math-less
//! degradation otherwise, and the Format-error path for non-math nodes.
use asciichem::math_plurimath::math_available;
use asciichem::model::Node;
use asciichem::omml::render_formula;

fn nodes(source: &str) -> Vec<Node> {
    asciichem::parse_nodes(source).unwrap()
}

#[test]
fn renders_embedded_math_through_plurimath_when_enabled() {
    let omml = render_formula(&nodes("`K_c = 1`")).unwrap();
    if math_available() {
        assert!(omml.starts_with("<m:oMathPara "), "{omml}");
        assert!(omml.contains("<m:oMath>"));
        assert!(omml.contains("<m:sSub>"));
        assert!(omml.contains("<m:t>K</m:t>"));
        assert!(omml.contains("<m:t>c</m:t>"));
        assert!(omml.contains("</m:oMath>\n</m:oMathPara>"));
    } else {
        assert_eq!(omml, "<m:oMath><m:r><m:t>K_c = 1</m:t></m:r></m:oMath>");
    }
}

#[test]
fn renders_each_embedded_math_node_as_its_own_document() {
    let omml = render_formula(&nodes("`a = b` `c = d`")).unwrap();
    assert!(omml.matches("<m:oMath").count() >= 2);
}

#[test]
fn rejects_non_math_nodes_with_a_format_error_message() {
    let error = render_formula(&nodes("H_2O")).unwrap_err();
    assert!(error.contains("omml output needs embedded math"), "{error}");
    let error = render_formula(&nodes("H_2O `K_c = 1`")).unwrap_err();
    assert!(error.contains("omml output needs embedded math"), "{error}");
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
        std::env::temp_dir().join(format!("asciichem-omml-test-{}", std::process::id())),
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
fn cli_emits_omml_with_t_omml() {
    let cli = run_cli(&["convert", "-i", "`K_c = 1`", "-t", "omml"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli.stdout.contains("<m:oMath"));
}

#[test]
fn cli_exits_2_with_format_error_for_non_math_input() {
    let cli = run_cli(&["convert", "-i", "H_2O", "-t", "omml"]);
    assert_eq!(cli.code, 2);
    assert!(
        cli.stderr
            .starts_with("Format error: omml output needs embedded math"),
        "{}",
        cli.stderr
    );
}
