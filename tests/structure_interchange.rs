//! Structure-interchange breadth (asciichem-ruby#348): reaction atom
//! maps, reaction SMILES, SMARTS, multi-record SDF, XYZ coordinates,
//! and the CLI `--from`/`-t` surface.

use asciichem::model::{Atom, Conditions, Node, Reaction};
use asciichem::smiles::{
    parse_reaction_smiles, parse_smarts, parse_smiles, write_reaction_smiles,
    write_reaction_smiles_for_nodes, write_smiles,
};
use asciichem::{sdf, wire, xyz};

fn render(nodes: &[Node]) -> String {
    nodes
        .iter()
        .map(Node::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

fn molecule(smiles: &str) -> Node {
    let mut nodes = parse_smiles(smiles).expect("SMILES parses");
    assert_eq!(nodes.len(), 1, "expected one molecule component");
    nodes.remove(0)
}

fn molecule_of(nodes: &[Node]) -> &asciichem::model::Molecule {
    match &nodes[0] {
        Node::Molecule(molecule) => molecule,
        other => panic!("expected a molecule, got {other:?}"),
    }
}

fn first_atom_map(text: &str) -> Option<String> {
    let nodes = asciichem::parse_nodes(text).expect("text parses");
    atoms_of(&nodes)[0].atom_map.clone()
}

/// The atoms of a molecule in node order (bond tokens between them are
/// skipped).
fn atoms_of(nodes: &[Node]) -> Vec<&Atom> {
    molecule_of(nodes)
        .nodes
        .iter()
        .filter_map(|node| match node {
            Node::Atom(atom) => Some(atom),
            _ => None,
        })
        .collect()
}

// -- atom maps -----------------------------------------------------------

#[test]
fn parses_and_renders_atom_maps() {
    assert_eq!(first_atom_map("C@map(1)").as_deref(), Some("1"));
    assert_eq!(asciichem::parse_to_text("C@map(1)").unwrap(), "C@map(1)");
    assert_eq!(first_atom_map("^14C@map(7)").as_deref(), Some("7"));
    assert_eq!(
        asciichem::parse_to_text("^14C@map(7)").unwrap(),
        "^14C@map(7)"
    );
    assert_eq!(first_atom_map("Fe^3+@map(12)").as_deref(), Some("12"));
    assert_eq!(
        asciichem::parse_to_text("Fe^3+@map(12)").unwrap(),
        "Fe^3+@map(12)"
    );

    let nodes = asciichem::parse_nodes("C@map(1)-O").unwrap();
    assert_eq!(render(&nodes), "C@map(1)-O");
    assert_eq!(atoms_of(&nodes)[0].atom_map.as_deref(), Some("1"));
    assert_eq!(atoms_of(&nodes)[1].atom_map, None);
}

#[test]
fn rejects_empty_and_non_numeric_atom_maps() {
    for input in ["C@map()", "C@map(x)", "C@map(1x)"] {
        let error = asciichem::parse_nodes(input).expect_err(input);
        assert!(!error.message.is_empty(), "{input}");
    }
}

#[test]
fn atom_map_round_trips_through_the_wire_form() {
    let model = asciichem::parse_nodes("C@map(1)-O").unwrap();
    let json = wire::to_model_json(&model).unwrap();
    let value: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(value["nodes"][0]["nodes"][0]["atomMap"], "1");
    let restored = wire::from_model_json(&json).unwrap();
    assert_eq!(restored, model);
    assert_eq!(render(&restored), "C@map(1)-O");

    // An atom without a map omits the field entirely.
    let plain = asciichem::parse_nodes("C-O").unwrap();
    let json = wire::to_model_json(&plain).unwrap();
    assert!(!json.contains("atomMap"), "{json}");
}

#[test]
fn atom_map_round_trips_through_cml() {
    let nodes = asciichem::parse_nodes("C@map(1)-O").unwrap();
    let xml = asciichem::cml::to_cml(&nodes).unwrap();
    assert!(xml.contains("aci:atomMap=\"1\""), "{xml}");
    let back = asciichem::cml::parse_cml(&xml).unwrap();
    assert_eq!(render(&back), "C@map(1)-O");

    for input in ["C@map(1)", "Fe^3+@map(12)"] {
        let nodes = asciichem::parse_nodes(input).unwrap();
        let xml = asciichem::cml::to_cml(&nodes).unwrap();
        assert!(xml.contains("aci:atomMap="), "{input}: {xml}");
        let back = asciichem::cml::parse_cml(&xml).unwrap();
        assert_eq!(render(&back), input);
    }
}

#[test]
fn smiles_bracket_atom_maps_parse_and_write() {
    for source in ["[C:1]O", "[13CH4:9]", "[CH3:1][OH:2]"] {
        let nodes = parse_smiles(source).unwrap();
        assert_eq!(write_smiles(&nodes).unwrap(), source, "{source}");
    }

    let nodes = parse_smiles("[C:1]O").unwrap();
    assert_eq!(atoms_of(&nodes)[0].atom_map.as_deref(), Some("1"));
    assert_eq!(render(&nodes), "C@map(1)-O");

    // The canonical text re-writes through the SMILES writer, and a map
    // forces the bracket token on an otherwise bare organic atom.
    let from_text = asciichem::parse_nodes("C@map(1)-O").unwrap();
    assert_eq!(write_smiles(&from_text).unwrap(), "[C:1]O");
    let mapped = asciichem::parse_nodes("C@map(1)-C").unwrap();
    assert_eq!(write_smiles(&mapped).unwrap(), "[C:1]C");

    let isotope = parse_smiles("[13CH4:9]").unwrap();
    let atom = atoms_of(&isotope)[0];
    assert_eq!(atom.isotope.as_deref(), Some("13"));
    assert_eq!(atom.atom_map.as_deref(), Some("9"));
    assert_eq!(render(&isotope), "^13C@map(9)");
}

#[test]
fn smiles_rejects_a_colon_without_a_map_number() {
    for source in ["[C:]", "[C:x]"] {
        let error = parse_smiles(source).expect_err(source);
        assert!(error.message.contains("atom-map number"), "{error}");
    }
}

// -- reaction SMILES -----------------------------------------------------

#[test]
fn parses_reaction_smiles_into_a_forward_reaction() {
    let reaction = parse_reaction_smiles("CCO>O>C=O").unwrap();
    assert_eq!(reaction.arrow, "forward");
    assert_eq!(render(&reaction.reactants), "C-C-O");
    assert_eq!(render(&reaction.products), "C=O");
    assert_eq!(
        reaction
            .conditions
            .as_ref()
            .and_then(|conditions| conditions.above.as_deref()),
        Some("O")
    );
    assert_eq!(
        Node::Reaction(reaction.clone()).to_string(),
        "C-C-O ->[O] C=O"
    );

    // An empty agents section leaves no conditions.
    let empty_agents = parse_reaction_smiles("CCO>>C=O").unwrap();
    assert!(empty_agents.conditions.is_none());
    assert_eq!(empty_agents.reactants.len(), 1);
    assert_eq!(empty_agents.products.len(), 1);
    assert_eq!(Node::Reaction(empty_agents).to_string(), "C-C-O -> C=O");

    // Dot-disconnected components stay separate species.
    let multi = parse_reaction_smiles("CCO.O>>C=O").unwrap();
    assert_eq!(multi.reactants.len(), 2);
    assert_eq!(multi.products.len(), 1);

    // Atom maps cross the reaction intact.
    let mapped = parse_reaction_smiles("[CH3:1][OH:2]>>[CH3:1]O").unwrap();
    assert_eq!(
        atoms_of(&mapped.reactants)
            .iter()
            .map(|atom| atom.atom_map.clone())
            .collect::<Vec<_>>(),
        vec![Some("1".to_string()), Some("2".to_string())]
    );
    assert_eq!(atoms_of(&mapped.products)[0].atom_map.as_deref(), Some("1"));
    assert_eq!(
        Node::Reaction(mapped).to_string(),
        "C@map(1)-O@map(2) -> C@map(1)-O"
    );
}

#[test]
fn reaction_smiles_agents_map_to_the_above_condition() {
    let reaction = parse_reaction_smiles("CCO>O.O>C=O").unwrap();
    assert_eq!(
        reaction
            .conditions
            .as_ref()
            .and_then(|conditions| conditions.above.as_deref()),
        Some("O . O")
    );
    assert_eq!(Node::Reaction(reaction).to_string(), "C-C-O ->[O . O] C=O");

    let two = parse_reaction_smiles("CC(=O)O.OCC>N>CC(=O)OCC").unwrap();
    assert_eq!(
        Node::Reaction(two).to_string(),
        "C-C(=O)-O + O-C-C ->[N] C-C(=O)-O-C-C"
    );
}

#[test]
fn writes_reaction_smiles_round_trip() {
    for source in [
        "CCO>>C=O",
        "CCO>O>C=O",
        "[CH3:1][OH:2]>>[CH3:1]O",
        "CCO>O.O>C=O",
        "CC(=O)O.OCC>N>CC(=O)OCC",
    ] {
        let reaction = parse_reaction_smiles(source).unwrap();
        assert_eq!(
            write_reaction_smiles(&reaction).unwrap(),
            source,
            "{source}"
        );
    }

    // The above condition is read back as the agents.
    let nodes = asciichem::parse_nodes("C-C-O ->[O] C=O").unwrap();
    assert_eq!(
        write_reaction_smiles_for_nodes(&nodes).unwrap(),
        "CCO>O>C=O"
    );
    // A formula wrapper holding exactly one reaction is accepted.
    let wrapped = vec![nodes[0].clone()];
    assert_eq!(
        write_reaction_smiles_for_nodes(&wrapped).unwrap(),
        "CCO>O>C=O"
    );
}

#[test]
fn rejects_malformed_reaction_smiles() {
    for source in ["CCO>C=O", "CCO>O>C=O>C"] {
        let error = parse_reaction_smiles(source).expect_err(source);
        assert!(error.message.contains("two '>'"), "{source}: {error}");
    }
    for source in [">O>C=O", "CCO>O>", ">>"] {
        let error = parse_reaction_smiles(source).expect_err(source);
        assert!(
            error.message.contains("at least one reactant"),
            "{source}: {error}"
        );
    }
}

#[test]
fn reaction_smiles_writer_rejects_model_forms_without_a_smiles() {
    let error = write_reaction_smiles_for_nodes(&asciichem::parse_nodes("C-C-O <=> C=O").unwrap())
        .unwrap_err();
    assert!(error.message.contains("equilibrium arrows"), "{error}");
    let error =
        write_reaction_smiles_for_nodes(&asciichem::parse_nodes("C-C-O ->[][heat] C=O").unwrap())
            .unwrap_err();
    assert!(error.message.contains("below the arrow"), "{error}");
    let error =
        write_reaction_smiles_for_nodes(&asciichem::parse_nodes("2H_2 + O_2 -> 2H_2O").unwrap())
            .unwrap_err();
    assert!(
        error.message.contains("stoichiometric coefficient"),
        "{error}"
    );
    let error = write_reaction_smiles_for_nodes(&asciichem::parse_nodes("Cu(s) -> Cu^2+").unwrap())
        .unwrap_err();
    assert!(error.message.contains("phase, or state mark"), "{error}");

    // Non-molecule terms.
    let reaction = Reaction {
        reactants: vec![Node::Atom(Atom {
            element: "C".into(),
            ..Atom::default()
        })],
        products: vec![molecule("C=O")],
        arrow: "forward".into(),
        conditions: None,
    };
    let error = write_reaction_smiles(&reaction).unwrap_err();
    assert!(error.message.contains("molecules only"), "{error}");

    // Non-molecule agent conditions.
    let reaction = Reaction {
        reactants: vec![molecule("CCO")],
        products: vec![molecule("C=O")],
        arrow: "forward".into(),
        conditions: Some(Conditions {
            above: Some("heat".into()),
            below: None,
        }),
    };
    let error = write_reaction_smiles(&reaction).unwrap_err();
    assert!(error.message.contains("agent condition"), "{error}");

    let reaction = Reaction {
        reactants: vec![molecule("CCO")],
        products: vec![molecule("C=O")],
        arrow: "forward".into(),
        conditions: Some(Conditions {
            above: Some("H_2O -> H_2O".into()),
            below: None,
        }),
    };
    let error = write_reaction_smiles(&reaction).unwrap_err();
    assert!(error.message.contains("agent condition"), "{error}");

    // Only a single reaction node has a reaction SMILES form.
    let error =
        write_reaction_smiles_for_nodes(&asciichem::parse_nodes("CCO").unwrap()).unwrap_err();
    assert!(error.message.contains("no reaction SMILES form"), "{error}");
    let error = write_reaction_smiles_for_nodes(&[]).unwrap_err();
    assert!(
        error.message.contains("formula is not a single reaction"),
        "{error}"
    );
}

// -- SMARTS --------------------------------------------------------------

#[test]
fn smarts_accepts_the_smiles_compatible_subset() {
    for source in ["CC(=O)O", "c1ccccc1", "[C:1]O", "[NH4+]"] {
        let smarts = parse_smarts(source).unwrap();
        let smiles = parse_smiles(source).unwrap();
        assert_eq!(smarts, smiles, "{source}");
        assert_eq!(render(&smarts), render(&smiles), "{source}");
    }
    assert_eq!(render(&parse_smarts("CC(=O)O").unwrap()), "C-C(=O)-O");
    assert_eq!(render(&parse_smarts("[C:1]O").unwrap()), "C@map(1)-O");
}

#[test]
fn smarts_rejects_query_features_explicitly() {
    for query in [
        "*CC",
        "[#6]C",
        "[NX3]",
        "[!C]",
        "[C,N]",
        "[C&N]",
        "CC~C",
        "[$(C)]",
        "[R]",
        "[h]",
        "[C;R]",
        "[O-;X1]",
        "[C:1]~[O]",
        "[*]",
        "[Cx]",
    ] {
        let error = parse_smarts(query).expect_err(query);
        assert!(
            error.message.contains("SMARTS"),
            "{query}: {}",
            error.message
        );
    }
}

// -- SDF -----------------------------------------------------------------

#[test]
fn writes_sdf_records_with_delimiters() {
    let ethanol = parse_smiles("CCO").unwrap();
    let benzene = parse_smiles("c1ccccc1").unwrap();
    let sdf = sdf::write_sdf(&[ethanol.clone(), benzene]).unwrap();
    assert_eq!(sdf.lines().filter(|line| *line == "$$$$").count(), 2);
    assert!(sdf.starts_with("\n  AsciiChem\n"), "{sdf:?}");
    assert!(sdf.ends_with("M  END\n$$$$\n"), "{sdf:?}");
    assert!(sdf.contains("V2000"));

    // A single molecule and a single-molecule document write the same
    // record bytes.
    let single = sdf::write_sdf_molecule(molecule_of(&ethanol)).unwrap();
    assert_eq!(single, sdf::write_sdf_document(&ethanol).unwrap());
    assert_eq!(single.lines().filter(|line| *line == "$$$$").count(), 1);
    assert_eq!(sdf::write_sdf(&[ethanol]).unwrap(), single);
}

#[test]
fn sdf_round_trips_records() {
    let ethanol = parse_smiles("CCO").unwrap();
    let benzene = parse_smiles("c1ccccc1").unwrap();
    let sdf = sdf::write_sdf(&[ethanol, benzene]).unwrap();
    let records = sdf::parse_sdf(&sdf).unwrap();
    assert_eq!(records.len(), 2);
    for record in &records {
        assert_eq!(record.len(), 1);
        assert!(matches!(record[0], Node::Molecule(_)));
    }
    let elements = |nodes: &[Node]| -> Vec<String> {
        atoms_of(nodes)
            .iter()
            .map(|atom| atom.element.clone())
            .collect()
    };
    assert_eq!(elements(&records[0]), vec!["C", "C", "O"]);
    assert_eq!(elements(&records[1]), vec!["C"; 6]);
    assert_eq!(sdf::write_sdf(&records).unwrap(), sdf);
}

#[test]
fn sdf_parses_a_final_record_without_a_delimiter_and_skips_blanks() {
    let record = "ethanol\n  AsciiChem\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\n  2  3  1  0  0  0  0  0  0  0  0\nM  END\n";
    let source = format!("{record}$$$$\n\n$$$$\n");
    let records = sdf::parse_sdf(&source).unwrap();
    assert_eq!(records.len(), 1);
    assert_eq!(render(&records[0]), "C@(0,0,0)-C@(1.5,0,0)-O@(2,1,0)");
}

#[test]
fn sdf_rejects_malformed_records_and_inputs_without_an_sdf_form() {
    assert!(sdf::parse_sdf("not a molfile\n").is_err());

    let error = sdf::write_sdf(&[]).unwrap_err();
    assert!(error.message.contains("at least one"), "{error}");

    let reaction = asciichem::parse_nodes("H_2O -> H_2O").unwrap();
    let error = sdf::write_sdf(&[reaction]).unwrap_err();
    assert!(error.message.contains("molecules only"), "{error}");

    let atom_only = vec![Node::Atom(Atom {
        element: "C".into(),
        ..Atom::default()
    })];
    let error = sdf::write_sdf(&[atom_only]).unwrap_err();
    assert!(error.message.contains("molecules only"), "{error}");

    let two_molecules = parse_smiles("CCO.O").unwrap();
    let error = sdf::write_sdf(&[two_molecules]).unwrap_err();
    assert!(error.message.contains("one molecule"), "{error}");
}

#[test]
fn sdf_preserves_authored_coordinates() {
    let record = "ethanol\n  AsciiChem\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\n  2  3  1  0  0  0  0  0  0  0  0\nM  END\n$$$$\n";
    let records = sdf::parse_sdf(record).unwrap();
    assert_eq!(records.len(), 1);
    assert_eq!(render(&records[0]), "C@(0,0,0)-C@(1.5,0,0)-O@(2,1,0)");
    let written = sdf::write_sdf(&records).unwrap();
    let again = sdf::parse_sdf(&written).unwrap();
    assert_eq!(render(&again[0]), render(&records[0]));
}

// -- XYZ -----------------------------------------------------------------

const WATER: &str = "3\nwater\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n";
const CANONICAL_WATER: &str = "3\n\nO 0.000000 0.000000 0.117300\nH 0.000000 0.757200 -0.469200\nH 0.000000 -0.757200 -0.469200\n";

#[test]
fn xyz_parses_atoms_with_coordinates_and_no_bonds() {
    let records = xyz::parse_xyz(WATER).unwrap();
    assert_eq!(records.len(), 1);
    let nodes = &records[0];
    assert_eq!(nodes.len(), 1);
    assert!(matches!(nodes[0], Node::Molecule(_)));
    let atoms = atoms_of(nodes);
    assert_eq!(
        atoms
            .iter()
            .map(|atom| atom.element.as_str())
            .collect::<Vec<_>>(),
        vec!["O", "H", "H"]
    );
    let coords = atoms
        .iter()
        .map(|atom| (atom.x2.unwrap(), atom.y2.unwrap(), atom.z2.unwrap()))
        .collect::<Vec<_>>();
    assert_eq!(
        coords,
        vec![
            (0.0, 0.0, 0.1173),
            (0.0, 0.7572, -0.4692),
            (0.0, -0.7572, -0.4692)
        ]
    );
    assert_eq!(
        render(nodes),
        "O@(0,0,0.1173)H@(0,0.7572,-0.4692)H@(0,-0.7572,-0.4692)"
    );
}

#[test]
fn xyz_parses_concatenated_records_and_writes_canonically() {
    let source = format!("{WATER}1\nmethane\nC 0.0 0.0 0.0\n");
    let records = xyz::parse_xyz(&source).unwrap();
    assert_eq!(records.len(), 2);
    assert_eq!(render(&records[1]), "C@(0,0,0)");

    assert_eq!(
        xyz::write_xyz(&records[..1], None).unwrap(),
        CANONICAL_WATER
    );
    assert_eq!(
        xyz::write_xyz(&records, None).unwrap(),
        "3\n\nO 0.000000 0.000000 0.117300\nH 0.000000 0.757200 -0.469200\nH 0.000000 -0.757200 -0.469200\n1\n\nC 0.000000 0.000000 0.000000\n"
    );

    // Canonical XYZ bytes are a fixed point.
    let reparsed = xyz::parse_xyz(CANONICAL_WATER).unwrap();
    assert_eq!(xyz::write_xyz(&reparsed, None).unwrap(), CANONICAL_WATER);

    let commented = xyz::write_xyz(&xyz::parse_xyz(WATER).unwrap(), Some("water")).unwrap();
    assert_eq!(commented.lines().nth(1), Some("water"));

    let nodes = &xyz::parse_xyz(WATER).unwrap()[0];
    assert_eq!(
        xyz::write_xyz_molecule(molecule_of(nodes), None).unwrap(),
        CANONICAL_WATER
    );
    assert_eq!(
        xyz::write_xyz_document(nodes, None).unwrap(),
        CANONICAL_WATER
    );
}

#[test]
fn xyz_writes_the_origin_for_atoms_without_coordinates() {
    let ethanol = parse_smiles("CCO").unwrap();
    let out = xyz::write_xyz(&[ethanol], None).unwrap();
    assert_eq!(out.lines().next(), Some("3"));
    assert_eq!(out.lines().nth(1), Some(""));
    assert!(out.contains("C 0.000000 0.000000 0.000000\n"), "{out}");
    assert!(out.contains("O 0.000000 0.000000 0.000000\n"), "{out}");
}

#[test]
fn xyz_rejects_malformed_records() {
    let error = xyz::parse_xyz("x\ncomment\n").unwrap_err();
    assert!(error.message.contains("atom count"), "{error}");

    let error = xyz::parse_xyz("2\ncomment\nH 0 0 0\n").unwrap_err();
    assert!(error.message.contains("expected 2 atom lines"), "{error}");

    let error = xyz::parse_xyz("1\ncomment\nC 0.0 0.0\n").unwrap_err();
    assert!(
        error.message.contains("expected 'Element x y z'"),
        "{error}"
    );

    let error = xyz::parse_xyz("1\ncomment\nC a b c\n").unwrap_err();
    assert!(error.message.contains("not a number"), "{error}");

    let error = xyz::parse_xyz("1\ncomment\n9 0 0 0\n").unwrap_err();
    assert!(error.message.contains("invalid element"), "{error}");

    let error = xyz::parse_xyz("1\n").unwrap_err();
    assert!(error.message.contains("comment line"), "{error}");

    let error = xyz::write_xyz(&[], None).unwrap_err();
    assert!(error.message.contains("at least one"), "{error}");

    let reaction = asciichem::parse_nodes("H_2O -> H_2O").unwrap();
    let error = xyz::write_xyz(&[reaction], None).unwrap_err();
    assert!(error.message.contains("single molecule"), "{error}");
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
    let cache = asciichem::resolver::Cache::at_dir(std::env::temp_dir().join(format!(
        "asciichem-structure-interchange-test-{}",
        std::process::id()
    )));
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
fn cli_detects_reaction_smiles_from_the_smiles_grammar() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "[CH3:1]O>>[CH3:1]C=O",
        "--from",
        "smiles",
        "-t",
        "reaction-smiles",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, "[CH3:1]O>>[CH3:1]C=O\n");
}

#[test]
fn cli_ingests_reaction_smiles_explicitly_and_renders_text() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "CCO>O>C=O",
        "--from",
        "reaction-smiles",
        "-t",
        "text",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, "C-C-O ->[O] C=O\n");

    let cli = run_cli(&[
        "convert",
        "-i",
        "CCO>O>C=O",
        "--from",
        "reaction-smiles",
        "-t",
        "reaction-smiles",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, "CCO>O>C=O\n");

    let cli = run_cli(&[
        "convert",
        "-i",
        "CCO",
        "--from",
        "smiles",
        "-t",
        "reaction-smiles",
    ]);
    assert_eq!(cli.code, 1);
    assert!(
        cli.stderr.contains("no reaction SMILES form"),
        "{}",
        cli.stderr
    );
}

#[test]
fn cli_accepts_smarts_subset_and_rejects_query_features() {
    let cli = run_cli(&[
        "convert", "-i", "CC(=O)O", "--from", "smarts", "-t", "smiles",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, "CC(=O)O\n");

    let cli = run_cli(&["convert", "-i", "*CC", "--from", "smarts", "-t", "text"]);
    assert_eq!(cli.code, 1);
    assert!(cli.stderr.starts_with("Parse error: "), "{}", cli.stderr);
    assert!(cli.stderr.contains("SMARTS"), "{}", cli.stderr);
}

#[test]
fn cli_ingests_multi_record_sdf_and_emits_one_output_per_record() {
    let sdf_text = sdf::write_sdf(&[
        parse_smiles("CCO").unwrap(),
        parse_smiles("c1ccccc1").unwrap(),
    ])
    .unwrap();

    let cli = run_cli(&["convert", "-i", &sdf_text, "--from", "sdf", "-t", "smiles"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout.lines().collect::<Vec<_>>(),
        vec!["CCO", "c1ccccc1"]
    );

    // Authored coordinates ride each record's canonical text.
    let cli = run_cli(&["convert", "-i", &sdf_text, "--from", "sdf", "-t", "text"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    let lines: Vec<&str> = cli.stdout.lines().collect();
    assert_eq!(lines.len(), 2, "{}", cli.stdout);
    assert!(lines[0].contains('@'), "{}", cli.stdout);
    assert!(lines[1].starts_with("C1@("), "{}", cli.stdout);

    let cli = run_cli(&["convert", "-i", &sdf_text, "--from", "sdf", "-t", "sdf"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, sdf_text);
}

#[test]
fn cli_ingests_xyz_and_reemits_canonical_xyz() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "1\nmethane\nC 1.0 2.0 3.0\n",
        "--from",
        "xyz",
        "-t",
        "xyz",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout, "1\n\nC 1.000000 2.000000 3.000000\n");

    let cli = run_cli(&["convert", "-i", WATER, "--from", "xyz", "-t", "text"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout,
        "O@(0,0,0.1173)H@(0,0.7572,-0.4692)H@(0,-0.7572,-0.4692)\n"
    );
}

#[test]
fn cli_emits_sdf_and_xyz_from_structure_grammars() {
    let cli = run_cli(&["convert", "-i", "CCO", "--from", "smiles", "-t", "sdf"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli.stdout.contains("M  END\n$$$$\n"), "{}", cli.stdout);

    let cli = run_cli(&["convert", "-i", "CCO", "--from", "smiles", "-t", "xyz"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(cli.stdout.lines().next(), Some("3"));
}

#[test]
fn cli_tree_keeps_the_pinned_convert_description() {
    let cli = run_cli(&["tree"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(
        cli.stdout.contains(
            "convert (Convert INPUT to FORMAT (mathml|text|html|latex|svg|structural-svg|model-json|cml|smiles|molfile))"
        ),
        "{}",
        cli.stdout
    );
}
