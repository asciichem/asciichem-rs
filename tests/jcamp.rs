//! JCAMP-DX import and spectrum stick-plot SVG (asciichem::jcamp,
//! asciichem::spectrum_plot): the Rust mirror of the Ruby reference
//! specs, plus the CLI contract shapes.
use asciichem::jcamp::parse_jcamp;
use asciichem::model::Node;

const IR: &str = "##TITLE=Ethanol IR
##JCAMP-DX=4.24
##DATA TYPE=INFRARED SPECTRUM
##XUNITS=1/CM
##YUNITS=TRANSMITTANCE
##FIRSTX=400
##LASTX=4000
##NPOINTS=3
##PEAK TABLE=(XY..XY)
400, 10 $$ trailing comment
1000, 55.5
4000, 100
##END=
";

fn text(nodes: &[Node]) -> String {
    nodes
        .iter()
        .map(Node::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

// -- parse ---------------------------------------------------------------

#[test]
fn imports_an_ir_peak_table_to_spectrum_text() {
    let nodes = parse_jcamp(IR).unwrap();
    assert_eq!(
        text(&nodes),
        "spectrum[ir](title=Ethanol IR,xunits=1/CM,yunits=TRANSMITTANCE){\n  \
         400: 10\n  1000: 55.5\n  4000: 100\n}"
    );
}

#[test]
fn applies_xfactor_and_yfactor_and_skips_ignored_records() {
    let jdx = "##TITLE=Ethanol 1H NMR
##JCAMP-DX=4.24
$$ vendor comment
##DATA TYPE=NMR SPECTRUM
##ORIGIN=Test Lab
##OWNER=Public Domain
##CAS REGISTRY NO=64-17-5
##XUNITS=PPM
##YUNITS=ARBITRARY UNITS
##XFACTOR=1
##YFACTOR=2
##$CUSTOM=ignored
##XYPOINTS=(XY..XY)
1.2, 1.5
7.2, 2.5
##END=
";
    let nodes = parse_jcamp(jdx).unwrap();
    assert_eq!(
        text(&nodes),
        "spectrum[nmr](title=Ethanol 1H NMR,xunits=PPM,yunits=ARBITRARY UNITS){\n  \
         1.2: 3\n  7.2: 5\n}"
    );
}

#[test]
fn imports_affn_xydata_x_plus_plus_y_y_with_firstx_lastx_step() {
    let jdx = "##TITLE=Methane MS
##JCAMP-DX=4.24
##DATA TYPE=MASS SPECTRUM
##XUNITS=M/Z
##YUNITS=RELATIVE INTENSITY
##FIRSTX=15
##LASTX=19
##NPOINTS=5
##XFACTOR=1
##YFACTOR=1
##XYDATA=(X++(Y..Y))
15 10 20 30 40
19 50
##END=
";
    let nodes = parse_jcamp(jdx).unwrap();
    assert_eq!(
        text(&nodes),
        "spectrum[ms](title=Methane MS,xunits=M/Z,yunits=RELATIVE INTENSITY){\n  \
         15: 10\n  16: 20\n  17: 30\n  18: 40\n  19: 50\n}"
    );
}

#[test]
fn imports_xydata_in_inline_pairs_form() {
    let jdx = "##DATA TYPE=RAMAN SPECTRUM
##XYDATA=(XY..XY)
100, 1 200, 2
##END=
";
    let nodes = parse_jcamp(jdx).unwrap();
    assert_eq!(text(&nodes), "spectrum[raman]{\n  100: 1\n  200: 2\n}");
}

#[test]
fn rejects_a_malformed_record() {
    let error = parse_jcamp("##DATA TYPE=INFRARED SPECTRUM\n##TITLE\n##END=\n").unwrap_err();
    assert!(
        error
            .message
            .contains("malformed JCAMP-DX record at line 2"),
        "{error}"
    );
}

#[test]
fn rejects_an_unsupported_record() {
    let error = parse_jcamp("##DATA TYPE=INFRARED SPECTRUM\n##FOO=bar\n##END=\n").unwrap_err();
    assert!(
        error
            .message
            .contains("unsupported JCAMP-DX record ##FOO (line 2)"),
        "{error}"
    );
}

#[test]
fn rejects_an_unsupported_data_type() {
    let error = parse_jcamp("##DATA TYPE=X-RAY SPECTRUM\n##END=\n").unwrap_err();
    assert!(
        error
            .message
            .contains("unsupported JCAMP-DX DATA TYPE \"X-RAY SPECTRUM\" (line 1)"),
        "{error}"
    );
}

#[test]
fn rejects_an_unsupported_data_form() {
    let jdx = "##DATA TYPE=INFRARED SPECTRUM
##XYDATA=(X++(Y..Y), DIF)
15 10
##END=
";
    let error = parse_jcamp(jdx).unwrap_err();
    assert!(
        error
            .message
            .contains("unsupported JCAMP-DX data form \"(X++(Y..Y), DIF)\" (line 2)"),
        "{error}"
    );
}

#[test]
fn rejects_an_invalid_number_with_its_line() {
    let jdx = "##DATA TYPE=INFRARED SPECTRUM
##PEAK TABLE=(XY..XY)
400, abc
##END=
";
    let error = parse_jcamp(jdx).unwrap_err();
    assert!(
        error.message.contains("invalid number \"abc\" (line 3)"),
        "{error}"
    );
}

#[test]
fn rejects_pair_data_with_an_odd_value_count() {
    let jdx = "##DATA TYPE=INFRARED SPECTRUM
##PEAK TABLE=(XY..XY)
400, 10, 500
##END=
";
    let error = parse_jcamp(jdx).unwrap_err();
    assert!(
        error.message.contains("even number of values (line 3)"),
        "{error}"
    );
}

#[test]
fn rejects_xpp_data_without_npoints() {
    let jdx = "##DATA TYPE=INFRARED SPECTRUM
##XYDATA=(X++(Y..Y))
15 10
##END=
";
    let error = parse_jcamp(jdx).unwrap_err();
    assert!(error.message.contains("needs ##NPOINTS="), "{error}");
}

#[test]
fn rejects_xpp_data_whose_point_count_differs_from_npoints() {
    let jdx = "##DATA TYPE=MASS SPECTRUM
##FIRSTX=15
##LASTX=16
##NPOINTS=3
##XYDATA=(X++(Y..Y))
15 10 20
##END=
";
    let error = parse_jcamp(jdx).unwrap_err();
    assert!(
        error
            .message
            .contains("##NPOINTS=3 but data holds 2 points"),
        "{error}"
    );
}

#[test]
fn rejects_missing_data_type() {
    let error = parse_jcamp("##END=\n").unwrap_err();
    assert!(error.message.contains("missing ##DATA TYPE="), "{error}");
}

#[test]
fn rejects_missing_data_records() {
    let error = parse_jcamp("##DATA TYPE=INFRARED SPECTRUM\n##END=\n").unwrap_err();
    assert!(error.message.contains("has no data record"), "{error}");
}

#[test]
fn rejects_a_truncated_file_without_end() {
    let error = parse_jcamp("##DATA TYPE=INFRARED SPECTRUM\n").unwrap_err();
    assert!(
        error
            .message
            .contains("missing ##END= record (truncated file)"),
        "{error}"
    );
}

#[test]
fn rejects_duplicate_data_records() {
    let jdx = "##DATA TYPE=INFRARED SPECTRUM
##PEAK TABLE=(XY..XY)
400, 10
##XYDATA=(XY..XY)
500, 20
##END=
";
    let error = parse_jcamp(jdx).unwrap_err();
    assert!(
        error.message.contains("duplicate JCAMP-DX data record"),
        "{error}"
    );
}

// -- spectrum stick-plot SVG ---------------------------------------------

const PLOT_SOURCE: &str =
    "spectrum[ir](title=Water,xunits=1/CM){\n  400: 10\n  1000: 55.5\n  4000: 100\n}";

#[test]
fn draws_a_deterministic_480x320_plot_with_title_desc_and_axes() {
    let plot = asciichem::svg::render_linear(PLOT_SOURCE).unwrap();
    assert!(plot.starts_with("<?xml"));
    assert!(plot.contains("width=\"480\" height=\"320\" viewBox=\"0 0 480 320\""));
    assert!(plot.contains("role=\"img\" aria-label=\"spectrum[ir] — Water stick plot\""));
    assert!(plot.contains("<title>spectrum[ir] — Water stick plot</title>"));
    assert!(plot.contains(
        "<desc>spectrum[ir] — Water stick plot with 3 peaks; x: position (1/CM), y: intensity</desc>"
    ));
    assert!(plot.contains(">position (1/CM)</text>"));
    assert!(plot.contains(">intensity</text>"));
    for tick in ["400", "1300", "2200", "3100", "4000"] {
        assert!(plot.contains(&format!(">{tick}</text>")), "{tick}");
    }
    assert!(plot.contains(">33.333333</text>"));
    assert!(plot.contains(">66.666667</text>"));
}

#[test]
fn draws_one_stick_per_peak_proportional_to_intensity() {
    let plot = asciichem::svg::render_linear(PLOT_SOURCE).unwrap();
    let sticks: Vec<&str> = plot
        .lines()
        .filter(|line| line.contains("stroke-width=\"1.5\""))
        .collect();
    assert_eq!(sticks.len(), 3);
    assert!(sticks[0].contains("<line x1=\"56\" y1=\"276\" x2=\"56\" y2=\"252\""));
    assert!(sticks[1].contains("<line x1=\"123.3\" y1=\"276\" x2=\"123.3\" y2=\"142.8\""));
    assert!(sticks[2].contains("<line x1=\"460\" y1=\"276\" x2=\"460\" y2=\"36\""));
}

#[test]
fn gives_a_peak_without_numeric_intensity_the_default_stick_height() {
    let svg = asciichem::svg::render_linear("spectrum[ir]{400: broad}").unwrap();
    assert!(svg
        .contains("<desc>spectrum[ir] stick plot with 1 peaks; x: position, y: intensity</desc>"));
    let sticks: Vec<&str> = svg
        .lines()
        .filter(|line| line.contains("stroke-width=\"1.5\""))
        .collect();
    assert_eq!(
        sticks,
        vec![
            "  <line x1=\"258\" y1=\"276\" x2=\"258\" y2=\"36\" stroke=\"currentColor\" stroke-width=\"1.5\"/>"
        ]
    );
}

#[test]
fn escapes_title_text_and_attribute_values() {
    let svg = asciichem::svg::render_linear("spectrum[ir](title=A & B){400: 10}").unwrap();
    assert!(svg.contains("aria-label=\"spectrum[ir] — A &amp; B stick plot\""));
    assert!(svg.contains("<title>spectrum[ir] — A &amp; B stick plot</title>"));
}

#[test]
fn renders_an_empty_spectrum_with_default_0_1_axes() {
    let svg = asciichem::svg::render_linear("spectrum[nmr]").unwrap();
    assert!(svg
        .contains("<desc>spectrum[nmr] stick plot with 0 peaks; x: position, y: intensity</desc>"));
    let sticks: Vec<&str> = svg
        .lines()
        .filter(|line| line.contains("stroke-width=\"1.5\""))
        .collect();
    assert!(sticks.is_empty());
}

// -- CLI -----------------------------------------------------------------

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
        std::env::temp_dir().join(format!("asciichem-jcamp-test-{}", std::process::id())),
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
fn cli_converts_jcamp_input_to_spectrum_text_with_from_jcamp() {
    let cli = run_cli(&["convert", "-i", IR, "--from", "jcamp", "-t", "text"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout.trim(),
        "spectrum[ir](title=Ethanol IR,xunits=1/CM,yunits=TRANSMITTANCE){\n  \
         400: 10\n  1000: 55.5\n  4000: 100\n}"
    );
}

#[test]
fn cli_accepts_the_jdx_alias() {
    let cli = run_cli(&["convert", "-i", IR, "--from", "jdx", "-t", "text"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli.stdout.contains("spectrum[ir]"));
}

#[test]
fn cli_renders_a_spectrum_as_a_stick_plot_with_t_svg() {
    let cli = run_cli(&["convert", "-i", IR, "--from", "jcamp", "-t", "svg"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli.stdout.contains("width=\"480\" height=\"320\""));
    assert!(cli
        .stdout
        .contains("<title>spectrum[ir] — Ethanol IR stick plot</title>"));
    let sticks = cli
        .stdout
        .lines()
        .filter(|line| line.contains("stroke-width=\"1.5\""))
        .count();
    assert_eq!(sticks, 3);
}

#[test]
fn cli_exits_1_with_a_positioned_jcamp_parse_error() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "##DATA TYPE=INFRARED SPECTRUM\n",
        "--from",
        "jcamp",
    ]);
    assert_eq!(cli.code, 1);
    assert!(cli.stderr.starts_with("Parse error: "), "{}", cli.stderr);
}
