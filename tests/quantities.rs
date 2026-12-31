//! Quantitative tools (asciichem::quantities) and the CLI subcommands:
//! the Rust mirror of the Ruby reference specs for balancing, mass,
//! and oxidation states.
use asciichem::model::Node;
use asciichem::quantities;

fn nodes(source: &str) -> Vec<Node> {
    asciichem::parse_nodes(source).expect("parse")
}

fn text(nodes: &[Node]) -> String {
    nodes
        .iter()
        .map(Node::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

// -- balance -------------------------------------------------------------

#[test]
fn balances_propane_combustion() {
    let balanced = quantities::balance(&nodes("C_3H_8 + O_2 -> CO_2 + H_2O")).unwrap();
    assert_eq!(text(&balanced), "C_3H_8 + 5O_2 -> 3CO_2 + 4H_2O");
}

#[test]
fn balances_a_redox_reaction_with_charges() {
    let balanced =
        quantities::balance(&nodes("MnO_4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H_2O")).unwrap();
    assert_eq!(
        text(&balanced),
        "MnO_4^- + 5Fe^2+ + 8H^+ -> Mn^2+ + 5Fe^3+ + 4H_2O"
    );
}

#[test]
fn reduces_the_coefficients_to_the_smallest_integers() {
    let balanced = quantities::balance(&nodes("H_2 + O_2 -> H_2O")).unwrap();
    assert_eq!(text(&balanced), "2H_2 + O_2 -> 2H_2O");
}

#[test]
fn keeps_an_already_balanced_reaction_unchanged() {
    let balanced = quantities::balance(&nodes("2H_2 + O_2 -> 2H_2O")).unwrap();
    assert_eq!(text(&balanced), "2H_2 + O_2 -> 2H_2O");
}

#[test]
fn balances_a_reaction_with_group_multiplicities() {
    let balanced = quantities::balance(&nodes("Ca(OH)_2 + HCl -> CaCl_2 + H_2O")).unwrap();
    assert_eq!(text(&balanced), "Ca(OH)_2 + 2HCl -> CaCl_2 + 2H_2O");
}

#[test]
fn balance_raises_without_a_reaction() {
    let error = quantities::balance(&nodes("H_2O")).unwrap_err();
    assert!(error.message.contains("not a reaction"), "{error}");
}

#[test]
fn balance_raises_when_no_conservation_solution_exists() {
    let error = quantities::balance(&nodes("H_2 -> O_2")).unwrap_err();
    assert!(error.message.contains("no combination"), "{error}");
}

#[test]
fn balance_raises_for_an_underdetermined_reaction() {
    let error = quantities::balance(&nodes("H_2 + O_2 -> H_2O + H_2O_2")).unwrap_err();
    assert!(error.message.contains("underdetermined"), "{error}");
}

#[test]
fn balance_raises_for_a_variable_subscript() {
    let error = quantities::balance(&nodes("H_{x} -> H_2")).unwrap_err();
    assert!(error.message.contains("variable-subscript"), "{error}");
}

// -- mass ----------------------------------------------------------------

#[test]
fn computes_molar_and_exact_mass_of_water() {
    let result = quantities::mass(&nodes("H_2O")).unwrap();
    assert_eq!(result.formula, "H_2O");
    assert_eq!(result.molar_mass, Some(18.015));
    assert_eq!(result.exact_mass, Some(18.010565));
    let rows: Vec<(&str, i64, Option<f64>)> = result
        .composition
        .iter()
        .map(|row| (row.element.as_str(), row.count, row.mass_fraction))
        .collect();
    assert_eq!(
        rows,
        vec![("H", 2, Some(0.111907)), ("O", 1, Some(0.888093)),]
    );
}

#[test]
fn uses_the_nuclide_mass_for_a_labelled_isotope() {
    let result = quantities::mass(&nodes("^14CH_4")).unwrap();
    assert_eq!(result.exact_mass, Some(18.034542));
    assert_eq!(result.molar_mass, Some(16.043));
}

#[test]
fn includes_hydrate_adduct_components_with_their_coefficients() {
    let result = quantities::mass(&nodes("CuSO_4 . 5H_2O")).unwrap();
    assert_eq!(result.molar_mass, Some(249.677));
    assert_eq!(result.exact_mass, Some(248.934151));
    let rows: Vec<(&str, i64)> = result
        .composition
        .iter()
        .map(|row| (row.element.as_str(), row.count))
        .collect();
    assert_eq!(rows, vec![("Cu", 1), ("H", 10), ("O", 9), ("S", 1)]);
}

#[test]
fn returns_none_masses_for_an_element_without_data() {
    let result = quantities::mass(&nodes("Xx_2")).unwrap();
    assert_eq!(result.molar_mass, None);
    assert_eq!(result.exact_mass, None);
    assert_eq!(result.composition.len(), 1);
    assert_eq!(result.composition[0].element, "Xx");
    assert_eq!(result.composition[0].count, 2);
    assert_eq!(result.composition[0].mass_fraction, None);
}

#[test]
fn mass_raises_for_a_reaction() {
    let error = quantities::mass(&nodes("H_2 + O_2 -> H_2O")).unwrap_err();
    assert!(error.message.contains("not a reaction"), "{error}");
}

#[test]
fn formats_the_human_mass_line() {
    let result = quantities::mass(&nodes("H_2O")).unwrap();
    assert_eq!(
        quantities::format_mass(&result),
        "H_2O: 18.015 g/mol (exact 18.0106)"
    );
}

// -- oxidation -----------------------------------------------------------

#[test]
fn assigns_oxidation_states_table() {
    let table = [
        ("H_2O", "H_2O: H +1, O -2"),
        ("CO_2", "CO_2: C +4, O -2"),
        ("CH_4", "CH_4: C -4, H +1"),
        ("NaCl", "NaCl: Cl -1, Na +1"),
        ("H_2SO_4", "H_2SO_4: H +1, O -2, S +6"),
        ("NH_3", "NH_3: H +1, N -3"),
        ("SO_2", "SO_2: O -2, S +4"),
        ("H_2O_2", "H_2O_2: H +1, O -1"),
        ("OF_2", "OF_2: F -1, O +2"),
        ("NaH", "NaH: H -1, Na +1"),
        ("HOCl", "HOCl: Cl +1, H +1, O -2"),
        ("O_2", "O_2: O 0"),
        ("Na_2O_2", "Na_2O_2: Na +1, O -1"),
        ("CuSO_4", "CuSO_4: Cu +2, O -2, S +6"),
        ("MnO_4^-", "MnO_4^-: Mn +7, O -2"),
        ("Cr_2O_7^2-", "Cr_2O_7^2-: Cr +6, O -2"),
        ("Fe_2O_3", "Fe_2O_3: Fe +3, O -2"),
        ("HOF", "HOF: F -1, H +1, O 0"),
        ("FeSO_4", "FeSO_4: Fe +2, O -2, S +6"),
        ("ClO_4^-", "ClO_4^-: Cl +7, O -2"),
        ("Fe_2(SO_4)_3", "Fe_2(SO_4)_3: Fe +3, O -2, S +6"),
    ];
    for (formula, expected) in table {
        let result = quantities::oxidation(&nodes(formula)).unwrap();
        assert_eq!(quantities::format_oxidation(&result), expected, "{formula}");
    }
}

#[test]
fn reports_the_atom_list_and_per_element_summary() {
    let result = quantities::oxidation(&nodes("H_2O")).unwrap();
    let atoms: Vec<(usize, &str, i64)> = result
        .atoms
        .iter()
        .map(|atom| (atom.index, atom.element.as_str(), atom.oxidation_state))
        .collect();
    assert_eq!(atoms, vec![(0, "H", 1), (1, "O", -2)]);
    let by_element: Vec<(&str, i64)> = result
        .by_element
        .iter()
        .map(|row| (row.element.as_str(), row.oxidation_state))
        .collect();
    assert_eq!(by_element, vec![("H", 1), ("O", -2)]);
}

#[test]
fn rejects_a_fractional_oxidation_state_explicitly() {
    let error = quantities::oxidation(&nodes("S_4O_6^2-")).unwrap_err();
    assert!(error.message.contains("fractional state 5/2"), "{error}");
}

#[test]
fn rejects_an_ambiguous_assignment_explicitly() {
    let error = quantities::oxidation(&nodes("SOCl_2")).unwrap_err();
    assert!(error.message.contains("ambiguous assignment"), "{error}");
}

#[test]
fn oxidation_raises_for_a_reaction() {
    let error = quantities::oxidation(&nodes("H_2 + O_2 -> H_2O")).unwrap_err();
    assert!(error.message.contains("not a reaction"), "{error}");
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
        std::env::temp_dir().join(format!("asciichem-quantities-test-{}", std::process::id())),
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
fn cli_balance_prints_the_balanced_reaction() {
    let cli = run_cli(&["balance", "-i", "C_3H_8 + O_2 -> CO_2 + H_2O"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, "C_3H_8 + 5O_2 -> 3CO_2 + 4H_2O\n");
}

#[test]
fn cli_balance_json_carries_the_coefficients() {
    let cli = run_cli(&["balance", "-i", "H_2 + O_2 -> H_2O", "--json"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    let payload: serde_json::Value = serde_json::from_str(&cli.stdout).unwrap();
    assert_eq!(payload["balanced"], "2H_2 + O_2 -> 2H_2O");
    assert_eq!(
        payload["reactants"],
        serde_json::json!([
            {"formula": "H_2", "coefficient": 2},
            {"formula": "O_2", "coefficient": 1}
        ])
    );
    assert_eq!(
        payload["products"],
        serde_json::json!([{"formula": "H_2O", "coefficient": 2}])
    );
}

#[test]
fn cli_mass_prints_the_line_and_json() {
    let cli = run_cli(&["mass", "-i", "H_2O"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, "H_2O: 18.015 g/mol (exact 18.0106)\n");
    let cli = run_cli(&["mass", "-i", "H_2O", "--json"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    let payload: serde_json::Value = serde_json::from_str(&cli.stdout).unwrap();
    assert_eq!(payload["formula"], "H_2O");
    assert_eq!(payload["molar_mass"], 18.015);
    assert_eq!(payload["exact_mass"], 18.010565);
    assert_eq!(
        payload["composition"],
        serde_json::json!([
            {"element": "H", "count": 2, "mass_fraction": 0.111907},
            {"element": "O", "count": 1, "mass_fraction": 0.888093}
        ])
    );
}

#[test]
fn cli_oxidation_prints_the_line_and_json() {
    let cli = run_cli(&["oxidation", "-i", "H_2SO_4"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, "H_2SO_4: H +1, O -2, S +6\n");
    let cli = run_cli(&["oxidation", "-i", "H_2SO_4", "--json"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    let payload: serde_json::Value = serde_json::from_str(&cli.stdout).unwrap();
    assert_eq!(payload["formula"], "H_2SO_4");
    assert_eq!(
        payload["atoms"][0],
        serde_json::json!({"index": 0, "element": "H", "oxidation_state": 1})
    );
    let by_element = payload["by_element"].as_array().unwrap();
    assert!(by_element
        .iter()
        .any(|row| row["element"] == "S" && row["oxidation_state"] == 6));
}

#[test]
fn cli_exits_1_when_a_reaction_cannot_be_balanced() {
    let cli = run_cli(&["balance", "-i", "H_2 -> O_2"]);
    assert_eq!(cli.code, 1);
    assert!(
        cli.stderr.starts_with("Quantities error: "),
        "{}",
        cli.stderr
    );
}

#[test]
fn cli_exits_1_when_no_source_is_given() {
    let cli = run_cli(&["mass"]);
    assert_eq!(cli.code, 1);
    assert_eq!(
        cli.stderr,
        "Quantities error: provide -i INPUT or -f FILE\n"
    );
}
