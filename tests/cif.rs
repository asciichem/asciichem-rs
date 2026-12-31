//! CIF import/export (asciichem::cif): the Rust mirror of the Ruby
//! reference specs for the crystal model, plus the CLI contract shapes.
use asciichem::cif::{parse_cif, write_cif};
use asciichem::model::{Atom, Crystal, Node};

const NACL_CIF: &str = "# sodium chloride (rock salt)
data_NaCl
_cell_length_a 5.640(2)
_cell_length_b 5.640(2)
_cell_length_c 5.640(2)
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0.0000 0.0000 0.0000
Cl1 Cl 0.5000 0.5000 0.5000
";

fn text(nodes: &[Node]) -> String {
    nodes
        .iter()
        .map(Node::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

fn crystal(node: &Node) -> &Crystal {
    match node {
        Node::Crystal(crystal) => crystal,
        other => panic!("expected a crystal, got {other}"),
    }
}

// -- parse ---------------------------------------------------------------

#[test]
fn imports_a_nacl_cif_to_crystal_text() {
    let nodes = parse_cif(NACL_CIF).unwrap();
    assert_eq!(
        text(&nodes),
        "crystal[NaCl](a=5.64,b=5.64,c=5.64,alpha=90,beta=90,gamma=90,\
         sg=F m -3 m){Na@t(\"Na1\")@f(0,0,0) Cl@t(\"Cl1\")@f(0.5,0.5,0.5)}"
    );
}

#[test]
fn reads_a_cod_style_cif_with_extra_tags_and_skipped_loops() {
    let cif = "data_Al2O3
_audit_creation_method 'from COD 1011012'
_cell_length_a 4.759
_cell_length_b 4.759
_cell_length_c 12.993
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
_space_group_name_H-M_alt 'R -3 c H'
_space_group_IT_number 167
_publ_section_title
;
Corundum
#
;
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
'-y, x-y, z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
Al1 Al 0.00000 0.00000 0.35216 1.0 0.0052
O1 O 0.30624 0.00000 0.25000 1.0 0.0061
";
    let nodes = parse_cif(cif).unwrap();
    let al2o3 = crystal(&nodes[0]);
    assert_eq!(al2o3.name.as_deref(), Some("Al2O3"));
    assert_eq!(al2o3.a.as_deref(), Some("4.759"));
    assert_eq!(al2o3.gamma.as_deref(), Some("120"));
    assert_eq!(al2o3.spacegroup.as_deref(), Some("R -3 c H"));
    let elements: Vec<&str> = al2o3
        .atoms
        .iter()
        .map(|atom| atom.element.as_str())
        .collect();
    assert_eq!(elements, vec!["Al", "O"]);
    assert_eq!(al2o3.atoms[0].x_fract, Some(0.0));
    assert_eq!(al2o3.atoms[0].z_fract, Some(0.35216));
    assert_eq!(al2o3.atoms[0].atom_title.as_deref(), Some("Al1"));
    assert!(text(&nodes).contains("crystal[Al2O3](a=4.759,b=4.759,c=12.993,"));
}

#[test]
fn falls_back_to_the_it_number_when_no_hm_name_is_present() {
    let cif = "data_x
_cell_length_a 4
_space_group_IT_number 225
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Cu1 0 0 0
";
    let nodes = parse_cif(cif).unwrap();
    let x = crystal(&nodes[0]);
    assert_eq!(x.spacegroup.as_deref(), Some("225"));
    assert_eq!(x.atoms[0].element, "Cu");
    assert_eq!(x.atoms[0].atom_title.as_deref(), Some("Cu1"));
}

#[test]
fn derives_the_element_from_the_label_when_type_symbol_is_absent() {
    let cif = "data_x
_cell_length_a 5
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
OW1 0.25 0.25 0.25
";
    let nodes = parse_cif(cif).unwrap();
    assert_eq!(crystal(&nodes[0]).atoms[0].element, "O");
}

#[test]
fn imports_multiple_data_blocks_as_multiple_crystal_nodes() {
    let nodes = parse_cif("data_A\n_cell_length_a 3\ndata_B\n_cell_length_a 4\n").unwrap();
    let names: Vec<Option<&str>> = nodes
        .iter()
        .map(|node| crystal(node).name.as_deref())
        .collect();
    let lengths: Vec<Option<&str>> = nodes
        .iter()
        .map(|node| crystal(node).a.as_deref())
        .collect();
    assert_eq!(names, vec![Some("A"), Some("B")]);
    assert_eq!(lengths, vec![Some("3"), Some("4")]);
}

#[test]
fn accepts_an_empty_atom_site_loop_and_just_the_cell() {
    let cif = "data_empty\n_cell_length_a 5\nloop_\n_atom_site_label\n\
               _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n";
    let nodes = parse_cif(cif).unwrap();
    let crystal = crystal(&nodes[0]);
    assert!(crystal.atoms.is_empty());
    assert_eq!(crystal.a.as_deref(), Some("5"));
}

#[test]
fn rejects_input_without_a_data_block() {
    let error = parse_cif("_cell_length_a 5\n").unwrap_err();
    assert!(error.message.contains("outside a data_ block"), "{error}");
    let error = parse_cif("").unwrap_err();
    assert!(error.message.contains("no data_ block"), "{error}");
}

#[test]
fn rejects_an_atom_site_loop_without_fractional_coordinates() {
    let cif = "data_x
_cell_length_a 5
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_Cartn_x
_atom_site_Cartn_y
_atom_site_Cartn_z
Na1 Na 0 0 0
";
    let error = parse_cif(cif).unwrap_err();
    assert!(error.message.contains("_atom_site_fract_x"), "{error}");
}

#[test]
fn rejects_an_invalid_number_with_its_line() {
    let error = parse_cif("data_x\n_cell_length_a 5.6.4\n").unwrap_err();
    assert!(
        error.message.contains("invalid number \"5.6.4\" (line 2)"),
        "{error}"
    );
}

#[test]
fn rejects_a_loop_whose_values_do_not_fill_the_rows() {
    let cif = "data_x
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 0 0
";
    let error = parse_cif(cif).unwrap_err();
    assert!(error.message.contains("do not divide 3 values"), "{error}");
}

#[test]
fn rejects_an_unterminated_quoted_value() {
    let error = parse_cif("data_x\n_cell_length_a '5.64\n").unwrap_err();
    assert!(
        error
            .message
            .contains("unterminated quoted value at line 2"),
        "{error}"
    );
}

#[test]
fn rejects_an_unterminated_text_field() {
    let error = parse_cif("data_x\n_publ_section_title\n;\nopen text\n").unwrap_err();
    assert!(
        error
            .message
            .contains("unterminated text field starting at line 3"),
        "{error}"
    );
}

#[test]
fn rejects_a_symbol_that_cannot_yield_an_element() {
    let cif = "data_x
_cell_length_a 5
loop_
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
12 0 0 0
";
    let error = parse_cif(cif).unwrap_err();
    assert!(
        error
            .message
            .contains("cannot derive an element symbol from \"12\""),
        "{error}"
    );
}

#[test]
fn rejects_save_frames_clearly() {
    let error = parse_cif("data_x\nsave_frame1\n").unwrap_err();
    assert!(
        error
            .message
            .contains("unsupported CIF construct \"save_frame1\""),
        "{error}"
    );
}

// -- write ---------------------------------------------------------------

#[test]
fn writes_minimal_deterministic_cif_that_reimports_to_the_same_model() {
    let nodes = asciichem::parse_nodes(
        "crystal[NaCl](a=5.64,b=5.64,c=5.64,alpha=90,beta=90,gamma=90,\
         sg=Fm-3m){Na@t(\"Na1\")@f(0,0,0) Cl@t(\"Cl1\")@f(0.5,0.5,0.5)}",
    )
    .unwrap();
    let cif = write_cif(&nodes).unwrap();
    assert_eq!(
        cif,
        "data_NaCl\n\
         _cell_length_a 5.64\n_cell_length_b 5.64\n_cell_length_c 5.64\n\
         _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
         _symmetry_space_group_name_H-M Fm-3m\n\
         loop_\n_atom_site_label\n_atom_site_type_symbol\n\
         _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
         Na1 Na 0 0 0\nCl1 Cl 0.5 0.5 0.5\n"
    );
    let reimported = parse_cif(&cif).unwrap();
    assert_eq!(text(&reimported), text(&nodes));
    assert_eq!(crystal(&reimported[0]), crystal(&nodes[0]));
}

#[test]
fn generates_labels_for_atoms_without_a_title_and_quotes_spaced_sg() {
    let nodes =
        asciichem::parse_nodes("crystal[X](a=3,sg=P 21/c){Na@f(0,0,0) O@f(0.25,0.25,0.25)}")
            .unwrap();
    let cif = write_cif(&nodes).unwrap();
    assert!(cif.contains("_symmetry_space_group_name_H-M 'P 21/c'"));
    assert!(cif.contains("Na1 Na 0 0 0"));
    assert!(cif.contains("O2 O 0.25 0.25 0.25"));
    let reimported = parse_cif(&cif).unwrap();
    let r = crystal(&reimported[0]);
    let titles: Vec<Option<&str>> = r.atoms.iter().map(|a| a.atom_title.as_deref()).collect();
    assert_eq!(titles, vec![Some("Na1"), Some("O2")]);
    assert_eq!(r.a.as_deref(), Some("3"));
    assert_eq!(r.spacegroup.as_deref(), Some("P 21/c"));
    assert_eq!(r.atoms[0].x_fract, Some(0.0));
    assert_eq!(r.atoms[1].x_fract, Some(0.25));
}

#[test]
fn writes_one_block_per_crystal_in_a_formula() {
    let nodes = parse_cif("data_A\n_cell_length_a 3\ndata_B\n_cell_length_a 4\n").unwrap();
    assert_eq!(
        write_cif(&nodes).unwrap(),
        "data_A\n_cell_length_a 3\n\ndata_B\n_cell_length_a 4\n"
    );
}

#[test]
fn rejects_a_formula_without_crystals() {
    let nodes = asciichem::parse_nodes("H_2O").unwrap();
    let error = write_cif(&nodes).unwrap_err();
    assert!(
        error.message.contains("CIF output needs a crystal"),
        "{error}"
    );
}

#[test]
fn rejects_atoms_without_fractional_coordinates() {
    let crystal = Crystal {
        name: Some("X".to_string()),
        a: Some("3".to_string()),
        atoms: vec![Atom {
            element: "Na".to_string(),
            ..Atom::default()
        }],
        ..Crystal::default()
    };
    let error = write_cif(&[Node::Crystal(crystal)]).unwrap_err();
    assert!(
        error.message.contains("fractional coordinates on atom Na"),
        "{error}"
    );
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
        std::env::temp_dir().join(format!("asciichem-cif-test-{}", std::process::id())),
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
fn cli_converts_cif_input_to_asciichem_text_with_from_cif() {
    let cli = run_cli(&["convert", "-i", NACL_CIF, "--from", "cif", "-t", "text"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout.trim(),
        "crystal[NaCl](a=5.64,b=5.64,c=5.64,alpha=90,beta=90,gamma=90,\
         sg=F m -3 m){Na@t(\"Na1\")@f(0,0,0) Cl@t(\"Cl1\")@f(0.5,0.5,0.5)}"
    );
}

#[test]
fn cli_converts_a_crystal_to_cif_with_t_cif() {
    let cli = run_cli(&[
        "convert",
        "-i",
        "crystal[NaCl](a=5.64,sg=Fm-3m){Na@f(0,0,0)}",
        "-t",
        "cif",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli.stdout.contains("data_NaCl\n_cell_length_a 5.64\n"));
    assert!(cli
        .stdout
        .contains("_symmetry_space_group_name_H-M Fm-3m\n"));
    assert!(cli.stdout.contains("Na1 Na 0 0 0"));
}

#[test]
fn cli_exits_1_with_a_parse_error_for_malformed_cif() {
    let cli = run_cli(&["convert", "-i", "not a cif", "--from", "cif"]);
    assert_eq!(cli.code, 1);
    assert!(cli.stderr.starts_with("Parse error: "), "{}", cli.stderr);
}
