//! The enantiomer-pair oracle gate (asciichem-rs#82): every synthesized
//! wedge drawing, re-read as a V2000 molfile with real drawn
//! coordinates through the chemomer engine, must derive the same
//! identity as its source SMILES. The drawing is the contract — if the
//! synthesis polarity were flipped, the engine would derive the OTHER
//! enantiomer and this gate goes red (the same catch that fitted
//! chemomer's phase-2 polarity: mark 1 → dash, mark 2 → up). Runs
//! unconditionally — the engine is a built-in dependency here.

use asciichem::model::{self, Node};
use asciichem::svg;

fn molecule_from_smiles(smiles: &str) -> model::Molecule {
    let nodes = asciichem::smiles::parse_smiles(smiles).expect("SMILES parses");
    match nodes.first() {
        Some(Node::Molecule(mol)) => mol.clone(),
        other => panic!("not a molecule: {other:?}"),
    }
}

// The drawing, spelled as the V2000 molfile the engine reads: the
// writer's own bytes — the stereo construction (chemomer#159's
// writer-class fix) is the synthesized drawing this gate exists to
// catch. If the construction polarity were flipped, the engine would
// derive the OTHER enantiomer and this gate goes red.
fn drawn_molfile(smiles: &str) -> String {
    let molecule = molecule_from_smiles(smiles);
    asciichem::molfile::write_molfile(&molecule, "").expect("writes")
}

const SEEDS: &[&str] = &[
    // The issue's enantiomer pair.
    "C[C@H](O)N",
    "C[C@@H](O)N",
    // The corpus's own l-alanine spelling and its mirror.
    "N[C@@H](C)C(=O)O",
    "N[C@H](C)C(=O)O",
    // Four drawn ligands, no stated hydrogen — the completion-free path.
    "F[C@](Cl)(Br)I",
    "F[C@@](Cl)(Br)I",
];

#[test]
fn synthesized_drawings_read_as_their_source_identities() {
    let mut ran = 0usize;
    for smiles in SEEDS {
        let source = asciichem::identity::derive_from_smiles(smiles).expect("source identity");
        let drawn = asciichem::identity::derive_from_molfile(&drawn_molfile(smiles))
            .unwrap_or_else(|error| panic!("{smiles}: the drawn molfile derives: {error}"));
        assert_eq!(
            source.inchi, drawn.inchi,
            "{smiles}: the drawing reads as a different configuration"
        );
        ran += 1;
    }
    assert!(ran >= 6, "the seed battery shrank: {ran}");

    // The pairs really are enantiomers through the engine (a polarity
    // fit is meaningless if the sources collapse to one identity).
    let l = asciichem::identity::derive_from_smiles("C[C@H](O)N").expect("identity");
    let d = asciichem::identity::derive_from_smiles("C[C@@H](O)N").expect("identity");
    assert_ne!(l.inchi, d.inchi, "the enantiomer pair collapsed");

    // The drawings distinguish the pair byte-wise (the mirror test).
    let render =
        |smiles: &str| svg::render_formula(&asciichem::parse_nodes(smiles).expect("parses"));
    assert_ne!(
        render("@smiles(\"C[C@H](O)N\")"),
        render("@smiles(\"C[C@@H](O)N\")"),
        "the enantiomers render identically"
    );
}
