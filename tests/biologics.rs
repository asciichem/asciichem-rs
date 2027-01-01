//! Biologic identity and opt-in structure expansion
//! (asciichem-ruby#373): the Rust mirror of `AsciiChem::BiologicExpansion`
//! and the biologic path of `AsciiChem::Inchi.identity_for` +
//! `identity --expand`.
use asciichem::biologic_expansion;
use asciichem::identity;
use asciichem::model::{
    Node, NucleicAcid, NucleicBase, Peptide, PeptideResidue, Polymer, PolymerBlock,
};
use asciichem::smiles;
use sha2::{Digest, Sha256};

fn parse(source: &str) -> Vec<Node> {
    asciichem::parse_nodes(source).unwrap_or_else(|error| panic!("parse {source:?}: {error}"))
}

fn node(source: &str) -> Node {
    parse(source).into_iter().next().expect("one node")
}

fn expand_smiles(source: &str) -> String {
    let molecule = biologic_expansion::expand(&node(source))
        .unwrap_or_else(|error| panic!("expand {source:?}: {error}"));
    smiles::write_smiles(&[Node::Molecule(molecule)]).expect("SMILES writes")
}

fn expand_error(source: &str) -> String {
    match biologic_expansion::expand(&node(source)) {
        Ok(molecule) => panic!("expected {source:?} to fail expansion, got {molecule:?}"),
        Err(error) => error.message,
    }
}

fn sha256_hex(text: &str) -> String {
    let digest = Sha256::digest(text.as_bytes());
    digest.iter().map(|byte| format!("{byte:02x}")).collect()
}

// -- peptide expansion ---------------------------------------------------

#[test]
fn peptide_expands_to_a_stereochemical_smiles_chain() {
    assert_eq!(expand_smiles("peptide{Ala-Gly}"), "N[C@@H](C)C(=O)NCC(=O)O");
    assert_eq!(
        expand_smiles("peptide{D-Ala-Gly}"),
        "N[C@H](C)C(=O)NCC(=O)O"
    );
}

#[test]
fn peptide_expansion_applies_acyl_caps_and_terminal_amide() {
    assert_eq!(
        expand_smiles("peptide(N=Ac,C=NH2){Ala-Gly}"),
        "N(C(=O)C)[C@@H](C)C(=O)NCC(=O)N"
    );
    assert_eq!(expand_smiles("peptide{Ac-Ala}"), "N(C(=O)C)[C@@H](C)C(=O)O");
    assert_eq!(
        expand_smiles("peptide(N=Boc){Ala-Gly}"),
        "N(C(=O)OC(C)(C)C)[C@@H](C)C(=O)NCC(=O)O"
    );
    assert_eq!(expand_smiles("peptide{Ala-NH2}"), "N[C@@H](C)C(=O)N");
    assert_eq!(expand_smiles("peptide{Ala-OH}"), "N[C@@H](C)C(=O)O");
}

#[test]
fn peptide_expansion_handles_pro_sec_and_pyl() {
    let molecule = biologic_expansion::expand(&node("peptide{Sec-Pyl}")).expect("expands");
    assert_eq!(
        biologic_expansion::atom_count(&Node::Molecule(molecule)),
        24
    );
    assert_eq!(
        expand_smiles("peptide{Pro-Ala}"),
        "N1CCC[C@H]1C(=O)N[C@@H](C)C(=O)O"
    );
    assert_eq!(
        expand_smiles("peptide{D-Pro-Ala}"),
        "N1CCC[C@@H]1C(=O)N[C@@H](C)C(=O)O"
    );
}

#[test]
fn peptide_expansion_expands_fmoc() {
    assert_eq!(
        expand_smiles("peptide{Fmoc-Ala}"),
        "N([C@@H](C)C(=O)O)C(=O)OCc1c2ccccc2c3ccccc13"
    );
}

#[test]
fn peptide_expansion_rejects_unsupported_caps_and_conflicting_acyl_groups() {
    assert!(
        expand_error("peptide(N=CH3){Ala}").contains("unsupported N-terminal cap \"CH3\""),
        "{}",
        expand_error("peptide(N=CH3){Ala}")
    );
    assert!(
        expand_error("peptide(C=CH3){Ala}").contains("unsupported C-terminal cap \"CH3\""),
        "{}",
        expand_error("peptide(C=CH3){Ala}")
    );
    let message = expand_error("peptide(N=Ac){Ac-Ala}");
    assert!(
        message.contains("two N-terminal acyl groups (Ac and Ac)"),
        "{message}"
    );
}

#[test]
fn peptide_expansion_rejects_an_atom_cap_overflow() {
    let residues = vec![
        PeptideResidue {
            code: "Ala".to_string(),
            modification: None,
        };
        300
    ];
    let node = Node::Peptide(Peptide {
        name: None,
        direction: "N->C".to_string(),
        n_cap: None,
        c_cap: None,
        residues,
    });
    let error = biologic_expansion::expand(&node).expect_err("rejects");
    assert!(
        error.message.contains("exceed the atom cap"),
        "{}",
        error.message
    );
}

#[test]
fn peptide_expansion_rejects_suffix_modifiers_on_non_terminal_residues() {
    let message = expand_error("peptide{Ala-NH2-Gly}");
    assert!(
        message.contains("suffix modifier \"NH2\" on a non-terminal residue"),
        "{message}"
    );
}

#[test]
fn peptide_expansion_rejects_internal_proline_n_acylation() {
    let message = expand_error("peptide{Ala-Ac-Pro}");
    assert!(
        message.contains("N-acylation of internal proline is not supported"),
        "{message}"
    );
}

#[test]
fn peptide_expansion_rejects_an_unknown_residue_and_modification() {
    let unknown_residue = Node::Peptide(Peptide {
        name: None,
        direction: "N->C".to_string(),
        n_cap: None,
        c_cap: None,
        residues: vec![PeptideResidue {
            code: "Xyz".to_string(),
            modification: None,
        }],
    });
    let error = biologic_expansion::expand(&unknown_residue).expect_err("rejects");
    assert!(
        error.message.contains("unknown residue \"Xyz\""),
        "{}",
        error.message
    );
    let bad_modification = Node::Peptide(Peptide {
        name: None,
        direction: "N->C".to_string(),
        n_cap: None,
        c_cap: None,
        residues: vec![PeptideResidue {
            code: "Ala".to_string(),
            modification: Some("Xyz".to_string()),
        }],
    });
    let error = biologic_expansion::expand(&bad_modification).expect_err("rejects");
    assert!(
        error.message.contains("unsupported modification \"Xyz\""),
        "{}",
        error.message
    );
    let empty = Node::Peptide(Peptide {
        name: None,
        direction: "N->C".to_string(),
        n_cap: None,
        c_cap: None,
        residues: vec![],
    });
    let error = biologic_expansion::expand(&empty).expect_err("rejects");
    assert!(
        error.message.contains("sequence is empty"),
        "{}",
        error.message
    );
}

// -- nucleic-acid expansion ----------------------------------------------

#[test]
fn nucleic_acid_expands_dna_and_rna_to_phosphodiester_molecules() {
    let dna = biologic_expansion::expand(&node("nucleic[DNA]{A-G}")).expect("expands");
    let drew = smiles::write_smiles(&[Node::Molecule(dna)]).expect("SMILES writes");
    assert!(drew.contains("P(O)(=O)"), "{drew}");

    let rna = biologic_expansion::expand(&node("nucleic[RNA]{A-U}")).expect("expands");
    let rrna = smiles::write_smiles(&[Node::Molecule(rna)]).expect("SMILES writes");
    assert!(rrna.contains("P(O)(=O)"), "{rrna}");
    assert_ne!(drew, rrna);
}

#[test]
fn nucleic_acid_expansion_rejects_modified_bases_and_unsupported_caps() {
    assert!(
        expand_error("nucleic[RNA]{A-U(m)}").contains("modified base U(m) is not supported"),
        "{}",
        expand_error("nucleic[RNA]{A-U(m)}")
    );
    assert!(
        expand_error("nucleic[DNA](N=H){A-G}").contains("unsupported N-terminal cap \"H\""),
        "{}",
        expand_error("nucleic[DNA](N=H){A-G}")
    );
    assert!(
        expand_error("nucleic[DNA](C=NH2){A-G}").contains("unsupported C-terminal cap \"NH2\""),
        "{}",
        expand_error("nucleic[DNA](C=NH2){A-G}")
    );
}

#[test]
fn nucleic_acid_expansion_rejects_an_atom_cap_overflow_before_building_the_chain() {
    let bases = vec![
        NucleicBase {
            code: "A".to_string(),
            modification: None,
        };
        30
    ];
    let node = Node::NucleicAcid(NucleicAcid {
        name: None,
        kind: "DNA".to_string(),
        direction: "5->3".to_string(),
        n_cap: None,
        c_cap: None,
        bases,
    });
    let error = biologic_expansion::expand(&node).expect_err("rejects");
    assert!(
        error.message.contains("30 bases exceed the atom cap (256)"),
        "{}",
        error.message
    );
}

#[test]
fn nucleic_acid_expansion_rejects_empty_sequence_and_bad_base_or_kind() {
    let empty = Node::NucleicAcid(NucleicAcid {
        name: None,
        kind: "DNA".to_string(),
        direction: "5->3".to_string(),
        n_cap: None,
        c_cap: None,
        bases: vec![],
    });
    let error = biologic_expansion::expand(&empty).expect_err("rejects");
    assert!(
        error.message.contains("sequence is empty"),
        "{}",
        error.message
    );

    let bad_kind = Node::NucleicAcid(NucleicAcid {
        name: None,
        kind: "XNA".to_string(),
        direction: "5->3".to_string(),
        n_cap: None,
        c_cap: None,
        bases: vec![NucleicBase {
            code: "A".to_string(),
            modification: None,
        }],
    });
    let error = biologic_expansion::expand(&bad_kind).expect_err("rejects");
    assert!(
        error.message.contains("unknown kind \"XNA\""),
        "{}",
        error.message
    );

    let bad_base = Node::NucleicAcid(NucleicAcid {
        name: None,
        kind: "DNA".to_string(),
        direction: "5->3".to_string(),
        n_cap: None,
        c_cap: None,
        bases: vec![NucleicBase {
            code: "U".to_string(),
            modification: None,
        }],
    });
    let error = biologic_expansion::expand(&bad_base).expect_err("rejects");
    assert!(
        error.message.contains("base \"U\" is not allowed in DNA"),
        "{}",
        error.message
    );
}

// -- polymer expansion ---------------------------------------------------

#[test]
fn polymer_expands_a_fixed_n_single_block_between_head_and_tail_caps() {
    assert_eq!(
        expand_smiles("polymer[PE](n=2,head=H,tail=H){CH_2-CH_2}"),
        "CCCC"
    );
    assert_eq!(
        expand_smiles("polymer[PVC](n=2){CH_2-CH(Cl)}"),
        "CC(Cl)CCCl"
    );
    assert_eq!(
        expand_smiles("polymer[PE](n=2,head=CH_3,tail=OH){CH_2-CH_2}"),
        "CCCCCO"
    );
}

#[test]
fn polymer_expansion_rejects_unknown_degrees_and_block_polymers() {
    assert!(
        expand_error("polymer[PE](n=unknown){CH_2-CH_2}")
            .contains("degree of polymerization n=\"unknown\" is not a fixed positive integer"),
        "{}",
        expand_error("polymer[PE](n=unknown){CH_2-CH_2}")
    );
    assert!(
        expand_error("polymer[PE](n=0){CH_2-CH_2}").contains("degree of polymerization"),
        "{}",
        expand_error("polymer[PE](n=0){CH_2-CH_2}")
    );
    let block = "polymer[PS-b-PMMA](n=2){block[PS](n=1){CH_2-CH_2} . block[PMMA](n=1){CH_2-CH_2}}";
    assert!(
        expand_error(block).contains("only a single plain repeat-unit block is expandable"),
        "{}",
        expand_error(block)
    );
}

#[test]
fn polymer_expansion_rejects_formula_compressed_and_annotated_atoms() {
    assert!(
        expand_error("polymer[PS](n=2){CH_2-CH(C_6H_5)}").contains("formula-compressed atom C_6"),
        "{}",
        expand_error("polymer[PS](n=2){CH_2-CH(C_6H_5)}")
    );
    let message = expand_error("polymer[CP](n=2){C1-C-C1}");
    assert!(message.contains("annotated atom C"), "{message}");
}

#[test]
fn polymer_expansion_rejects_n_beyond_the_atom_cap() {
    assert!(
        expand_error("polymer[PE](n=1000){CH_2-CH_2}").contains("exceeds the atom cap"),
        "{}",
        expand_error("polymer[PE](n=1000){CH_2-CH_2}")
    );
}

#[test]
fn polymer_expansion_rejects_a_body_whose_expanded_structure_exceeds_the_atom_cap() {
    let message = expand_error("polymer[PE](n=200){CH_2-CH_2}");
    assert!(
        message.contains("expanded structure has at least 400 atoms, exceeding the atom cap (256)"),
        "{message}"
    );
}

#[test]
fn polymer_expansion_rejects_unsupported_bond_kinds() {
    // A dative bond (`~>`) has no SMILES single-bond symbol.
    let block = PolymerBlock {
        name: None,
        count: None,
        nodes: parse("C~>C"),
    };
    let node = Node::Polymer(Polymer {
        name: None,
        params: vec![("n".to_string(), "2".to_string())],
        blocks: vec![block],
    });
    let error = biologic_expansion::expand(&node).expect_err("rejects");
    assert!(
        error.message.contains("unsupported bond kind \"dative\""),
        "{}",
        error.message
    );
}

#[test]
fn expansion_rejects_a_non_biologic_node() {
    let error = biologic_expansion::expand(&node("H_2O")).expect_err("rejects");
    assert_eq!(error.message, "cannot expand AsciiChem::Model::Molecule");
}

// -- biologic identity ---------------------------------------------------

#[test]
fn peptide_biologic_identity_is_the_sequence_digest_and_helm() {
    let peptide = node("peptide(direction=N->C){Ala-Gly}");
    let derived = identity::biologic_identity(&peptide, false).expect("identity");
    assert_eq!(
        derived.sequence_sha256.as_deref(),
        Some("52fd2646260d209599bc94ac74603595599a3ce08b3a925f7a3efc190a3ea7ed")
    );
    assert_eq!(derived.helm.as_deref(), Some("PEPTIDE1{A.G}$$$$V2.0"));
    assert_eq!(derived.inchi, None);
    assert_eq!(derived.inchikey, None);
}

#[test]
fn nucleic_acid_biologic_identity_is_the_sequence_digest_and_helm() {
    let nucleic = node("nucleic[DNA](direction=5->3){A-G-C-T}");
    let derived = identity::biologic_identity(&nucleic, false).expect("identity");
    assert_eq!(
        derived.sequence_sha256.as_deref(),
        Some("8a92727d75b48ddb09eafc7a7e8e0834f7c175367c80a5cf9ac5a95d7ef43c08")
    );
    assert_eq!(
        derived.helm.as_deref(),
        Some("DNA1{d(A)P.d(G)P.d(C)P.d(T)P}$$$$V2.0")
    );
    assert_eq!(derived.inchi, None);
}

#[test]
fn polymer_biologic_identity_is_the_sequence_digest_without_helm() {
    let polymer = node("polymer[PE](n=unknown){CH_2-CH_2}");
    let derived = identity::biologic_identity(&polymer, false).expect("identity");
    assert_eq!(
        derived.sequence_sha256.as_deref(),
        Some(sha256_hex("polymer[PE](n=unknown){CH_2-CH_2}").as_str())
    );
    assert_eq!(derived.helm, None);
    assert_eq!(derived.inchi, None);
}

#[test]
fn biologic_identity_rejects_a_non_biologic_node() {
    let error = identity::biologic_identity(&node("H_2O"), false).expect_err("rejects");
    assert!(
        error
            .message()
            .contains("not a biologic node: AsciiChem::Model::Molecule"),
        "{}",
        error.message()
    );
}

#[test]
fn peptide_identity_expands_and_derives_inchi() {
    let peptide = node("peptide(direction=N->C){Ala-Gly}");
    let derived = identity::biologic_identity(&peptide, true).expect("identity");
    assert_eq!(
        derived.inchi.as_deref(),
        Some("InChI=1S/C5H10N2O3/c1-3(6)5(10)7-2-4(8)9/h3H,2,6H2,1H3,(H,7,10)(H,8,9)/t3-/m0/s1")
    );
    assert_eq!(
        derived.inchikey.as_deref(),
        Some("CXISPYVYMQWFLE-VKHMYHEASA-N")
    );
    assert_eq!(derived.helm.as_deref(), Some("PEPTIDE1{A.G}$$$$V2.0"));
    assert_eq!(
        derived.sequence_sha256.as_deref(),
        Some("52fd2646260d209599bc94ac74603595599a3ce08b3a925f7a3efc190a3ea7ed")
    );
}

#[test]
fn polymer_identity_expands_and_derives_inchi() {
    let polymer = node("polymer[PE](n=2,head=H,tail=H){CH_2-CH_2}");
    let derived = identity::biologic_identity(&polymer, true).expect("identity");
    assert_eq!(
        derived.inchi.as_deref(),
        Some("InChI=1S/C4H10/c1-3-4-2/h3-4H2,1-2H3")
    );
    assert_eq!(
        derived.inchikey.as_deref(),
        Some("IJDNQMDRQITEOD-UHFFFAOYSA-N")
    );
    assert!(derived.sequence_sha256.is_some());
    assert_eq!(derived.helm, None);
}

#[test]
fn nucleic_acid_identity_expands_and_derives_inchi() {
    let nucleic = node("nucleic[DNA]{A-G}");
    let derived = identity::biologic_identity(&nucleic, true).expect("identity");
    // The in-process chemomer engine's standard InChI for the expanded
    // dinucleotide (the same string its own SMILES read derives; the
    // prose ring-amino tautomers stay fixed-H in this engine).
    assert_eq!(
        derived.inchi.as_deref(),
        Some(
            "InChI=1S/C20H25N10O9P/c21-16-14-17(24-5-23-16)29(6-25-14)13-2-9(10(3-31)37-13)\
             39-40(34,35)36-4-11-8(32)1-12(38-11)30-7-26-15-18(30)27-20(22)28-19(15)33\
             /h5-13,28,31-32H,1-4,21-22H2,(H,34,35)\
             /t8-,9-,10+,11+,12+,13+/m0/s1"
        )
    );
    assert_eq!(
        derived.inchikey.as_deref(),
        Some("GIPOVCNLIZDYKJ-LSUSWQKBSA-N")
    );
}

#[test]
fn biologic_identity_propagates_expansion_rejections() {
    let polymer = node("polymer[PE](n=unknown){CH_2-CH_2}");
    let error = identity::biologic_identity(&polymer, true).expect_err("rejects");
    assert!(
        error
            .message()
            .contains("cannot expand polymer: degree of polymerization"),
        "{}",
        error.message()
    );

    let modified = node("nucleic[RNA]{A-U(m)}");
    let error = identity::biologic_identity(&modified, true).expect_err("rejects");
    assert!(
        error.message().contains("modified base"),
        "{}",
        error.message()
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
        std::env::temp_dir().join(format!("asciichem-biologics-test-{}", std::process::id())),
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
fn cli_identity_prints_sequence_identity_for_peptide() {
    let cli = run_cli(&["identity", "-i", "peptide(direction=N->C){Ala-Gly}"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout,
        "sequence-sha256: 52fd2646260d209599bc94ac74603595599a3ce08b3a925f7a3efc190a3ea7ed\n\
         helm: PEPTIDE1{A.G}$$$$V2.0\n"
    );
}

#[test]
fn cli_identity_expands_a_peptide_with_flag() {
    let cli = run_cli(&[
        "identity",
        "-i",
        "peptide(direction=N->C){Ala-Gly}",
        "--expand",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout,
        "sequence-sha256: 52fd2646260d209599bc94ac74603595599a3ce08b3a925f7a3efc190a3ea7ed\n\
         helm: PEPTIDE1{A.G}$$$$V2.0\n\
         InChI=1S/C5H10N2O3/c1-3(6)5(10)7-2-4(8)9/h3H,2,6H2,1H3,(H,7,10)(H,8,9)/t3-/m0/s1\n\
         CXISPYVYMQWFLE-VKHMYHEASA-N\n"
    );
}

#[test]
fn cli_identity_expands_a_polymer_with_flag() {
    let cli = run_cli(&[
        "identity",
        "-i",
        "polymer[PE](n=2,head=H,tail=H){CH_2-CH_2}",
        "--expand",
    ]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli
        .stdout
        .contains("InChI=1S/C4H10/c1-3-4-2/h3-4H2,1-2H3\n"));
    assert!(cli.stdout.contains("IJDNQMDRQITEOD-UHFFFAOYSA-N\n"));
    assert!(cli.stdout.starts_with("sequence-sha256: "));
    assert!(!cli.stdout.contains("helm: "));
}

#[test]
fn cli_identity_expands_a_nucleic_acid_with_flag() {
    let cli = run_cli(&["identity", "-i", "nucleic[DNA]{A-G}", "--expand"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert!(cli.stdout.contains("InChI=1S/C20H25N10O9P/"));
    assert!(cli.stdout.contains("GIPOVCNLIZDYKJ-LSUSWQKBSA-N\n"));
    assert!(cli.stdout.contains("helm: DNA1{d(A)P.d(G)P}$$$$V2.0\n"));
}

#[test]
fn cli_identity_exits_5_when_expand_cannot_expand() {
    let cli = run_cli(&[
        "identity",
        "-i",
        "polymer[PE](n=unknown){CH_2-CH_2}",
        "--expand",
    ]);
    assert_eq!(cli.code, 5);
    assert!(
        cli.stderr
            .contains("Identity error: cannot expand polymer: degree of polymerization"),
        "{}",
        cli.stderr
    );
    assert_eq!(cli.stdout, "");
}

#[test]
fn cli_molecule_identity_output_is_unchanged() {
    let cli = run_cli(&["identity", "-i", "H-O-H"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout,
        "InChI=1S/H2O/h1H2\nXLYOFNOQVPJJNP-UHFFFAOYSA-N\n"
    );
    let cli = run_cli(&["identity", "-i", "H-O-H", "--expand"]);
    assert_eq!(cli.code, 0, "{}", cli.stderr);
    assert_eq!(
        cli.stdout,
        "InChI=1S/H2O/h1H2\nXLYOFNOQVPJJNP-UHFFFAOYSA-N\n"
    );
}
