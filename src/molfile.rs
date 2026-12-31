//! Molfile (CTfile V2000) ingestion and emission — the Rust mirror of
//! AsciiChem::Molfile (TODO.v2 09). Molfile is the highest-fidelity
//! structure path: atom coordinates are preserved on the model
//! (x2/y2/z2), charges via the `M  CHG` property block (plus the
//! legacy pre-CHG charge column), isotopes via the `M  ISO` block
//! (the mass-difference field is deferred to it — mapping it
//! unambiguously requires isotope tables), bond type 4 is aromatic
//! and marks its atoms, and bond stereo codes 1/6 become wedge/hash.
//!
//! Tetrahedral chirality crosses as a WEDGE/HASH on the stereocentre's
//! first claimable plain single bond, oriented centre → neighbour. In
//! layout mode the claim is geometry-aware (the same fitted
//! `synthesize_stereo_wedges` core the SVG renderer uses — a wedge
//! that contradicts the drawn geometry reads as the mirror enantiomer,
//! #86) and the laid coordinates emit in the molfile's y-rising
//! convention so the drawing the file describes is the drawing the
//! renderer draws. The unlaid path (all-zero coordinates) keeps the
//! blind template: TH1 → up, TH2 → down, no geometry to contradict —
//! the oracle ignores the V2000 atom-parity field for 2D input, so
//! the parity field alone never carries stereo. Directional bonds
//! (`/`, `\`, E/Z) have no V2000 field: the model's bond direction is
//! documented as a molfile loss rather than silently invented from
//! geometry.

use std::collections::BTreeMap;
use std::collections::HashMap;

use crate::layout;
use crate::model::{Atom, Molecule};
use crate::structure::{build_graph_strict, linearize, Edge};
use crate::ParseError;

type Result<T> = std::result::Result<T, ParseError>;

/// V2000 bond type per model bond kind (`wedge`/`hash` ride the
/// single-bond type with a stereo code).
fn bond_type(kind: &str) -> Option<i64> {
    match kind {
        "single" | "wedge" | "hash" => Some(1),
        "double" => Some(2),
        "triple" => Some(3),
        "aromatic" => Some(4),
        _ => None,
    }
}

/// The stereo construction's positions (the chemomer synthesis's
/// oracle-anchored convention, chemomer#159): the string-order axis,
/// then each marked centre's heavy ligands in a trigonal triangle
/// (90°/210°/330° in bond order). A ligand another centre's triangle
/// placed — or a marked centre itself (ring-adjacent centres bond
/// each other) — is never moved; that centre's wedge code
/// compensates the deviation instead.
fn synthesize_stereo_positions(
    atoms: &[Atom],
    edges: &[Edge],
    base_atoms: usize,
) -> Vec<(f64, f64)> {
    let scale = 60.0;
    let mut positions: Vec<(f64, f64)> = (0..atoms.len())
        .map(|index| (index as f64 * scale, 0.0))
        .collect();
    let chiral: Vec<usize> = (0..base_atoms)
        .filter(|&index| matches!(atoms[index].chirality.as_deref(), Some("TH1" | "TH2")))
        .collect();
    let angles = [90.0f64, 210.0, 330.0];
    let mut placed = std::collections::BTreeSet::new();
    for &center in &chiral {
        let neighbors: Vec<usize> = edges
            .iter()
            .filter_map(|edge| {
                if edge.from == center {
                    Some(edge.to)
                } else if edge.to == center {
                    Some(edge.from)
                } else {
                    None
                }
            })
            .collect();
        if neighbors.len() < 2 {
            continue;
        }
        for (slot, &neighbor) in neighbors.iter().take(3).enumerate() {
            if chiral.contains(&neighbor) || placed.contains(&neighbor) {
                continue;
            }
            let radians = angles[slot].to_radians();
            positions[neighbor] = (
                positions[center].0 + scale * radians.cos(),
                scale * radians.sin(),
            );
            placed.insert(neighbor);
        }
    }
    positions
}

/// The permutation parity between the centre's semantic ligand order
/// (Atom::ligand_order) and the bond order the construction realizes;
/// 0 when the model carries no semantic order (every non-SMILES path
/// — the identity convention) or the two orders agree.
fn order_delta_for(atom: &Atom, neighbors: &[usize]) -> u32 {
    let Some(semantic) = &atom.ligand_order else {
        return 0;
    };
    let mut positions: Vec<usize> = Vec::new();
    for ligand in neighbors {
        let Some(position) = semantic.iter().position(|candidate| candidate == ligand) else {
            return 0;
        };
        positions.push(position);
    }
    if positions.len() != neighbors.len()
        || positions
            .iter()
            .collect::<std::collections::BTreeSet<_>>()
            .len()
            != neighbors.len()
    {
        return 0;
    }
    let mut inversions = 0usize;
    for i in 0..positions.len() {
        for later in (i + 1)..positions.len() {
            if positions[i] > positions[later] {
                inversions += 1;
            }
        }
    }
    (inversions % 2) as u32
}

/// The construction's wedge claims: one per chiral atom on its first
/// bond to a LATER atom, oriented centre-first, TH1 up / TH2 down —
/// flipped when the drawn triangle deviates from the canonical one
/// (both deviation evaluations read the same provisional code, so
/// the difference is purely geometric).
fn construction_wedges(
    atoms: &[Atom],
    edges: &mut [Edge],
    positions: &[(f64, f64)],
    base_atoms: usize,
) -> HashMap<usize, (usize, usize, i64)> {
    let mut wedges = HashMap::new();
    let chiral: Vec<usize> = (0..base_atoms)
        .filter(|&index| matches!(atoms[index].chirality.as_deref(), Some("TH1" | "TH2")))
        .collect();
    for &center in &chiral {
        let neighbors: Vec<usize> = edges
            .iter()
            .filter_map(|edge| {
                if edge.from == center {
                    Some(edge.to)
                } else if edge.to == center {
                    Some(edge.from)
                } else {
                    None
                }
            })
            .collect();
        // The drawable-tetrahedron rule (the laid contract): a centre
        // whose ligand set cannot complete a tetrahedron is not
        // drawable — the laid path declines rather than wedging
        // against a drawing it cannot reason about.
        let stated_h = matches!(atoms[center].hydrogens, Some(count) if count > 0);
        let mut distinct = neighbors.clone();
        distinct.sort_unstable();
        distinct.dedup();
        if distinct.len() != neighbors.len() || neighbors.len() + usize::from(stated_h) != 4 {
            continue;
        }
        let bonds: Vec<(usize, usize)> = edges
            .iter()
            .enumerate()
            .filter_map(|(index, edge)| {
                if edge.from == center {
                    Some((index, edge.to))
                } else if edge.to == center {
                    Some((index, edge.from))
                } else {
                    None
                }
            })
            .collect();
        let Some((wedge_index, _)) = bonds
            .iter()
            .copied()
            .find(|&(_, neighbor)| neighbor > center)
        else {
            continue;
        };
        // The wedge bond reads centre-first (the perception reads the
        // code's first atom as the centre) — before the parity
        // evaluations, which assume it.
        if edges[wedge_index].from != center {
            let other = edges[wedge_index].from;
            edges[wedge_index].from = center;
            edges[wedge_index].to = other;
        }
        let fitted: i64 = if atoms[center].chirality.as_deref() == Some("TH1") {
            1
        } else {
            6
        };
        let flip = if stated_h {
            let scale = 60.0;
            let angles = [90.0f64, 210.0, 330.0];
            let mut scratch = positions.to_vec();
            let cx = positions[center].0;
            for (slot, &neighbor) in neighbors.iter().take(3).enumerate() {
                let radians = angles[slot].to_radians();
                scratch[neighbor] = (cx + scale * radians.cos(), scale * radians.sin());
            }
            let canonical = construction_atom_parity(&scratch, edges, wedge_index, &neighbors, 1);
            let actual = construction_atom_parity(positions, edges, wedge_index, &neighbors, 1);
            // The marks are defined over the SMILES semantic ligand order
            // (Atom::ligand_order, set by the SMILES parser at marked
            // centres); the recipe's slots and the perception's
            // composition run in bond order. The reordering's parity
            // flips the hand the mark asks for exactly when a ring bond
            // closed late — fold it into the code with the geometric
            // deviation (the chemomer#159 ring-closure class).
            let deviates = canonical.zip(actual).is_some_and(|(a, b)| a != b);
            let order_delta = order_delta_for(&atoms[center], &neighbors);
            deviates ^ (order_delta == 1)
        } else {
            // Four heavy ligands: the tetrahedron closes on the FOURTH
            // REAL LIGAND, not on a phantom hydrogen — the H-closing
            // lift describes a different tetrahedron and never detects
            // the hand this class draws (the bromochlorofluoromethane
            // golden class). The realized bit is the reference-ordered
            // triple product over the drawn coordinates; the SMILES
            // mark demands TH1 ⇔ positive.
            let required_positive = fitted == 1;
            let realized = construction_four_ligand_parity(
                positions,
                &edges[wedge_index],
                fitted,
                &atoms[center],
                &neighbors,
            );
            realized.is_some_and(|realized_positive| realized_positive != required_positive)
        };
        let stereo = if flip {
            if fitted == 1 {
                6
            } else {
                1
            }
        } else {
            fitted
        };
        wedges.insert(wedge_index, (center, edges[wedge_index].to, stereo));
    }
    wedges
}

/// The 3D parity lift (the chemomer canonical/stereo atom_parity): the
/// heavy ligands lift to normalized 3D — the wedge bond's target
/// carries z = ± its drawn length — the implicit hydrogen closes the
/// tetrahedron at −(sum), and the bit is the triple product's sign
/// (negative = odd), inverted once because the H was appended last.
/// None for degenerate geometry.
fn construction_atom_parity(
    positions: &[(f64, f64)],
    edges: &[Edge],
    wedge_index: usize,
    ligands: &[usize],
    code: u32,
) -> Option<u32> {
    let wedge = &edges[wedge_index];
    let (cx, cy) = positions[wedge.from];
    let sign = if code == 1 { -1.0 } else { 1.0 };
    let mut coord = [[0.0f64; 3]; 3];
    for (slot, &atom) in ligands.iter().take(3).enumerate() {
        let (x, y) = positions[atom];
        let (dx, dy) = (x - cx, y - cy);
        let len = (dx * dx + dy * dy).sqrt();
        if len < 1e-9 {
            return None;
        }
        let z = if atom == wedge.to { sign * len } else { 0.0 };
        coord[slot] = [dx / len, dy / len, z / len];
    }
    let hydrogen = [
        -(coord[0][0] + coord[1][0] + coord[2][0]),
        -(coord[0][1] + coord[1][1] + coord[2][1]),
        -(coord[0][2] + coord[1][2] + coord[2][2]),
    ];
    let v1 = [
        coord[1][0] - coord[0][0],
        coord[1][1] - coord[0][1],
        coord[1][2] - coord[0][2],
    ];
    let v2 = [
        coord[2][0] - coord[0][0],
        coord[2][1] - coord[0][1],
        coord[2][2] - coord[0][2],
    ];
    let v3 = [
        hydrogen[0] - coord[0][0],
        hydrogen[1] - coord[0][1],
        hydrogen[2] - coord[0][2],
    ];
    let cross = [
        v1[1] * v2[2] - v1[2] * v2[1],
        v1[2] * v2[0] - v1[0] * v2[2],
        v1[0] * v2[1] - v1[1] * v2[0],
    ];
    let triple = cross[0] * v3[0] + cross[1] * v3[1] + cross[2] * v3[2];
    if triple.abs() < 1e-12 {
        return None;
    }
    Some(u32::from(triple < 0.0) ^ 1)
}

/// The four-heavy-ligand lift: the reference-ordered triple product
/// over the drawn coordinates. The wedge target lifts by the drawn
/// code's sign (1 = −z, 6 = +z, the construction's own convention);
/// the other three stay in-plane. `true` when the realized bit is
/// positive — TH1's requirement over the SMILES reference order
/// (Atom::ligand_order, bond order as the fallback). None for
/// degenerate geometry or an order that misses the drawn ligands.
fn construction_four_ligand_parity(
    positions: &[(f64, f64)],
    wedge: &Edge,
    code: i64,
    atom: &Atom,
    neighbors: &[usize],
) -> Option<bool> {
    let order: Vec<usize> = atom
        .ligand_order
        .clone()
        .unwrap_or_else(|| neighbors.to_vec());
    if order.len() != 4 || order.iter().any(|index| !neighbors.contains(index)) {
        return None;
    }
    let (cx, cy) = positions[wedge.from];
    let mut coords = [[0.0f64; 3]; 4];
    for (slot, &atom_index) in order.iter().enumerate() {
        let (x, y) = positions[atom_index];
        let (dx, dy) = (x - cx, y - cy);
        let len = (dx * dx + dy * dy).sqrt();
        if len < 1e-9 {
            return None;
        }
        let z = if atom_index == wedge.to {
            if code == 1 {
                -len
            } else {
                len
            }
        } else {
            0.0
        };
        coords[slot] = [dx / len, dy / len, z / len];
    }
    let sub = |a: &[f64; 3], b: &[f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let v1 = sub(&coords[1], &coords[0]);
    let v2 = sub(&coords[2], &coords[0]);
    let v3 = sub(&coords[3], &coords[0]);
    let cross = [
        v1[1] * v2[2] - v1[2] * v2[1],
        v1[2] * v2[0] - v1[0] * v2[2],
        v1[0] * v2[1] - v1[1] * v2[0],
    ];
    let triple = cross[0] * v3[0] + cross[1] * v3[1] + cross[2] * v3[2];
    if triple.abs() < 1e-12 {
        return None;
    }
    Some(triple > 0.0)
}

/// Directional bonds draw the E/Z layer: a direction rides a single
/// bond adjacent to a double bond, and the substituent's SIDE of that
/// double bond is the drawn information. The layout's arbitrary
/// placement carries no side semantics (the layered layout draws
/// chains collinear), so each directional substituent is placed
/// perpendicular to the double-bond axis, anchored at its bond
/// partner, with the side read against the STRING-ORDERED axis (a→b)
/// — the chemomer lift's invariant, so `C/C=C/C` draws trans and
/// `C/C=C\C` cis regardless of which end the axis runs from. The
/// oracle reads the corpus-exact /b signs off these drawings.
fn lay_out_ez(edges: &[Edge], coords: &mut [(f64, f64)]) {
    for edge in edges.iter().filter(|edge| edge.direction.is_some()) {
        let direction = edge.direction.as_deref().unwrap_or_default();
        let Some((axis, p_index, u_index)) = double_bond_axis(edges, edge) else {
            continue;
        };
        let q_index = if axis.from == p_index {
            axis.to
        } else {
            axis.from
        };
        let (a_index, b_index) = (p_index.min(q_index), p_index.max(q_index));
        let (ax, ay) = coords[a_index];
        let (bx, by) = coords[b_index];
        let (px, py) = coords[p_index];
        let dx = bx - ax;
        let dy = by - ay;
        let length = (dx * dx + dy * dy).sqrt();
        if length < 1e-9 {
            continue;
        }
        let (nx, ny) = (-dy / length, dx / length);
        let side: f64 = (if direction == "up" { 1.0 } else { -1.0 })
            * if u_index > a_index { 1.0 } else { -1.0 };
        coords[u_index] = (px + nx * length * side, py + ny * length * side);
    }
}

/// The double-bond axis a directional bond borders: which end of the
/// single bond touches a kind-2 bond's atom, with that endpoint, the
/// substituent (the other end), and the double-bond edge.
fn double_bond_axis<'a>(edges: &'a [Edge], single: &Edge) -> Option<(&'a Edge, usize, usize)> {
    for (atom, other) in [(single.from, single.to), (single.to, single.from)] {
        let axis = edges.iter().find(|candidate| {
            candidate.kind == "double"
                && ((candidate.from == atom && candidate.to != other)
                    || (candidate.to == atom && candidate.from != other))
        });
        if let Some(axis) = axis {
            let substituent = if single.from == atom {
                single.to
            } else {
                single.from
            };
            return Some((axis, atom, substituent));
        }
    }
    None
}

/// V2000 bond stereo code per model bond kind (0 = not stereo).
fn bond_stereo(kind: &str) -> i64 {
    match kind {
        "wedge" => 1,
        "hash" => 6,
        _ => 0,
    }
}

/// MDL atom parity → model chirality: 1 odd (TH1), 2 even (TH2),
/// 0/3 not stereo (or either). The parity is relative to the
/// neighbour order in the bond block, which the linearizer preserves —
/// the same ordering the SMILES TH1/TH2 convention uses.
fn chirality_from_parity(parity: i64) -> Option<String> {
    match parity {
        1 => Some("TH1".to_string()),
        2 => Some("TH2".to_string()),
        _ => None,
    }
}

/// MDL H-count code → model hydrogens: 0 default, 1 H0, 2 H1, 3 H2...
fn hydrogens_from_hcount(code: i64) -> Option<u32> {
    u32::try_from(code - 1).ok()
}

// -- fixed-format field readers (Ruby's `String#[start, len]` + lenient
// `to_i`/`to_f` coercion; molfile fields are ASCII fixed columns) ------

fn slice(line: &str, start: usize, len: usize) -> String {
    let bytes = line.as_bytes();
    if start >= bytes.len() {
        return String::new();
    }
    let end = (start + len).min(bytes.len());
    String::from_utf8_lossy(&bytes[start..end]).to_string()
}

fn field(lines: &[String], line_index: usize, start: usize, len: usize) -> String {
    lines
        .get(line_index)
        .map(|line| slice(line, start, len).trim().to_string())
        .unwrap_or_default()
}

/// Ruby's lenient `String#to_i`: leading whitespace, optional sign,
/// leading digit run; otherwise 0.
fn lenient_to_i(text: &str) -> i64 {
    let trimmed = text.trim_start();
    let mut chars = trimmed.chars();
    let mut sign = 1i64;
    if let Some(first) = chars.next() {
        match first {
            '-' => sign = -1,
            '+' => {}
            digit if digit.is_ascii_digit() => {
                let mut value = digit.to_digit(10).expect("digit") as i64;
                for next in chars {
                    match next.to_digit(10) {
                        Some(digit) => value = value * 10 + digit as i64,
                        None => break,
                    }
                }
                return sign * value;
            }
            _ => return 0,
        }
    }
    let mut value = 0i64;
    let mut digits = false;
    for next in chars {
        match next.to_digit(10) {
            Some(digit) => {
                digits = true;
                value = value * 10 + digit as i64;
            }
            None => break,
        }
    }
    if digits {
        sign * value
    } else {
        0
    }
}

/// Ruby's lenient `String#to_f`: leading whitespace, optional sign,
/// digits with an optional fraction and exponent; otherwise 0.
fn lenient_to_f(text: &str) -> f64 {
    let trimmed = text.trim_start();
    let bytes = trimmed.as_bytes();
    let mut end = 0usize;
    if end < bytes.len() && (bytes[end] == b'-' || bytes[end] == b'+') {
        end += 1;
    }
    let digits_start = end;
    while end < bytes.len() && bytes[end].is_ascii_digit() {
        end += 1;
    }
    let int_digits = end > digits_start;
    if end < bytes.len() && bytes[end] == b'.' {
        end += 1;
        while end < bytes.len() && bytes[end].is_ascii_digit() {
            end += 1;
        }
    }
    if !int_digits {
        // No digits at all ("abc", "+", ".") → 0, like to_f.
        return 0.0;
    }
    let mut number_end = end;
    if end < bytes.len() && (bytes[end] == b'e' || bytes[end] == b'E') {
        let mut exp_end = end + 1;
        if exp_end < bytes.len() && (bytes[exp_end] == b'-' || bytes[exp_end] == b'+') {
            exp_end += 1;
        }
        let exp_digits = exp_end;
        while exp_end < bytes.len() && bytes[exp_end].is_ascii_digit() {
            exp_end += 1;
        }
        if exp_end > exp_digits {
            number_end = exp_end;
        }
    }
    trimmed[..number_end].parse().unwrap_or(0.0)
}

/// Ruby `text.lines.map(&:chomp)` — \n-terminated segments with the
/// trailing newline (and carriage return) removed; a trailing newline
/// does not add a final empty line.
fn chomp_lines(text: &str) -> Vec<String> {
    text.split_inclusive('\n')
        .map(|line| line.trim_end_matches(['\n', '\r']).to_string())
        .collect()
}

// -- parser --------------------------------------------------------------

/// Parses a V2000 molfile into a `Node::Molecule` (fixed-format
/// blocks: header (3 lines), counts line, atom block, bond block,
/// property block).
pub fn parse_molfile(text: &str) -> Result<Molecule> {
    crate::check_limits(text, false)?;
    let lines = chomp_lines(text);
    if lines.len() < 5 {
        return Err(ParseError {
            message: "molfile too short".into(),
        });
    }

    let atom_field = field(&lines, 3, 0, 3);
    let bond_field = field(&lines, 3, 3, 3);
    let parse_count = |text: &str| -> Option<usize> {
        (!text.is_empty() && text.bytes().all(|byte| byte.is_ascii_digit()))
            .then(|| text.parse().expect("digits"))
    };
    let (Some(atom_count), Some(bond_count)) = (parse_count(&atom_field), parse_count(&bond_field))
    else {
        return Err(ParseError {
            message: format!("malformed counts line: {:?}", lines[3]),
        });
    };

    let mut atoms = parse_atom_block(&lines, atom_count)?;
    let mut bonds = parse_bond_block(&lines, atom_count, bond_count)?;

    // A wedge/hash bond on an atom whose parity field already carries
    // chirality is that chirality's wedge (our writer emits exactly
    // that pair), not an independent bond kind — fold it back to its
    // plain single bond.
    let chiral: Vec<usize> = atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| atom.chirality.is_some())
        .map(|(index, _)| index)
        .collect();
    for bond in &mut bonds {
        if matches!(bond.kind.as_str(), "wedge" | "hash")
            && (chiral.contains(&bond.from) || chiral.contains(&bond.to))
        {
            bond.kind = "single".to_string();
        }
    }

    apply_legacy_charge(&lines, atom_count, &mut atoms);
    let (charges, isotopes) = parse_properties(&lines);
    for (index, value) in charges {
        if let Some(atom) = atoms.get_mut(index) {
            atom.charge = Some(signed_charge(value));
        }
    }
    for (index, mass) in isotopes {
        if let Some(atom) = atoms.get_mut(index) {
            atom.isotope = Some(mass.to_string());
        }
    }

    // V2000 carries aromaticity on bonds (type 4); the model carries
    // it on atoms and bonds, so atoms touching an aromatic bond are
    // marked aromatic.
    for bond in &bonds {
        if bond.kind == "aromatic" {
            if let Some(atom) = atoms.get_mut(bond.from) {
                atom.aromatic = Some(true);
            }
            if let Some(atom) = atoms.get_mut(bond.to) {
                atom.aromatic = Some(true);
            }
        }
    }

    let mut adjacency: Vec<BTreeMap<usize, String>> = vec![BTreeMap::new(); atoms.len()];
    for bond in &bonds {
        adjacency[bond.from].insert(bond.to, bond.kind.clone());
        adjacency[bond.to].insert(bond.from, bond.kind.clone());
    }
    let mut edges = Vec::new();
    for (index, neighbours) in adjacency.iter().enumerate() {
        for (to, kind) in neighbours {
            if *to > index {
                edges.push(Edge {
                    from: index,
                    to: *to,
                    kind: kind.clone(),
                    direction: None,
                    shape: None,
                });
            }
        }
    }

    let nodes = linearize(atoms, &edges)?;
    Ok(Molecule {
        nodes,
        ..Molecule::default()
    })
}

struct RawBond {
    from: usize,
    to: usize,
    kind: String,
}

fn parse_atom_block(lines: &[String], count: usize) -> Result<Vec<Atom>> {
    (1..=count)
        .map(|index| {
            let line = lines.get(3 + index).ok_or_else(|| ParseError {
                message: format!("truncated atom block (expected {count} atoms)"),
            })?;
            let element = slice(line, 31, 3).trim().to_string();
            if element.is_empty() {
                return Err(ParseError {
                    message: format!("atom {index} has no element symbol"),
                });
            }
            Ok(Atom {
                element,
                x2: Some(lenient_to_f(&slice(line, 0, 10))),
                y2: Some(lenient_to_f(&slice(line, 10, 10))),
                z2: Some(lenient_to_f(&slice(line, 20, 10))),
                // The mass-difference field encodes isotopes relative
                // to the rounded average mass; mapping it unambiguously
                // requires isotope tables, so v1 defers isotopes to the
                // explicit `M  ISO` block.
                chirality: chirality_from_parity(lenient_to_i(&slice(line, 39, 3))),
                hydrogens: hydrogens_from_hcount(lenient_to_i(&slice(line, 42, 3))),
                ..Atom::default()
            })
        })
        .collect()
}

fn parse_bond_block(lines: &[String], atom_count: usize, count: usize) -> Result<Vec<RawBond>> {
    (1..=count)
        .map(|index| {
            let line = lines
                .get(3 + atom_count + index)
                .ok_or_else(|| ParseError {
                    message: format!("truncated bond block (expected {count} bonds)"),
                })?;
            let from = lenient_to_i(&slice(line, 0, 3)) - 1;
            let to = lenient_to_i(&slice(line, 3, 3)) - 1;
            let bond_type = lenient_to_i(&slice(line, 6, 3));
            let stereo = lenient_to_i(&slice(line, 9, 3));
            if from < 0 || to < 0 || from >= atom_count as i64 || to >= atom_count as i64 {
                return Err(ParseError {
                    message: format!("bond {index} has out-of-range atom indexes"),
                });
            }
            let kind = match stereo {
                1 => "wedge".to_string(),
                6 => "hash".to_string(),
                _ => match bond_type {
                    1 => "single".to_string(),
                    2 => "double".to_string(),
                    3 => "triple".to_string(),
                    4 => "aromatic".to_string(),
                    other => {
                        return Err(ParseError {
                            message: format!("unsupported molfile bond type {other}"),
                        })
                    }
                },
            };
            Ok(RawBond {
                from: from as usize,
                to: to as usize,
                kind,
            })
        })
        .collect()
}

/// Pre-CHG charge column (0-based 36, 3): nonzero values 1..4 mean
/// +1..+4, 5..7 mean -1..-3.
fn apply_legacy_charge(lines: &[String], atom_count: usize, atoms: &mut [Atom]) {
    for index in 1..=atom_count {
        let code = lenient_to_i(&field(lines, 3 + index, 36, 3));
        if code == 0 {
            continue;
        }
        let charge = if code <= 4 { code } else { 4 - code };
        if let Some(atom) = atoms.get_mut(index - 1) {
            atom.charge = Some(signed_charge(charge));
        }
    }
}

/// The signed integer charge → the model's number-then-sign form
/// ("2+", "-").
fn signed_charge(value: i64) -> String {
    let sign = if value < 0 { "-" } else { "+" };
    match value.abs() {
        1 => sign.to_string(),
        magnitude => format!("{magnitude}{sign}"),
    }
}

fn parse_properties(lines: &[String]) -> (HashMap<usize, i64>, HashMap<usize, i64>) {
    let mut charges = HashMap::new();
    let mut isotopes = HashMap::new();
    for line in lines {
        if line.starts_with("M  CHG") || line.starts_with("M  ISO") {
            let is_charge = line.starts_with("M  CHG");
            // "M  CHGnnn8_ppp_vvv..." — first token is the pair count;
            // the pairs follow.
            let tail = slice(line, 6, line.len());
            let parts: Vec<&str> = tail.split_whitespace().collect();
            for pair in parts[1..].chunks(2) {
                if pair.len() != 2 {
                    continue;
                }
                let (Some(index), value) =
                    (lenient_to_i(pair[0]).checked_sub(1), lenient_to_i(pair[1]))
                else {
                    continue;
                };
                if index < 0 {
                    continue;
                }
                if is_charge {
                    charges.insert(index as usize, value);
                } else {
                    isotopes.insert(index as usize, value);
                }
            }
        }
    }
    (charges, isotopes)
}

// -- writer --------------------------------------------------------------

const CHIRALITY_PARITY: [(&str, i64); 2] = [("TH1", 1), ("TH2", 2)];

/// Emits a V2000 molfile. Authored x2/y2 coordinates are used when
/// present; otherwise a deterministic 2D layout is computed (the
/// layout walks atoms in the same order as the structure graph, so
/// positions map by index). Charges and isotopes are emitted as
/// `M  CHG` / `M  ISO` property lines.
pub fn write_molfile(molecule: &Molecule, name: &str) -> Result<String> {
    write_molfile_with(molecule, name, true)
}

/// Emits a V2000 molfile with all coordinates at the origin — the
/// Ruby identity seam's `layout: false` call. Geometry must never
/// invent stereochemistry a downstream perceiver (InChI) would read:
/// the coordinates field is deliberately empty, stereo crossing only
/// through the wedge/hash codes.
pub fn write_molfile_unlaid(molecule: &Molecule, name: &str) -> Result<String> {
    write_molfile_with(molecule, name, false)
}

fn write_molfile_with(molecule: &Molecule, name: &str, layout: bool) -> Result<String> {
    let (mut atoms, mut edges) = build_graph_strict(molecule)?;
    let base_edges = edges.len();
    if edges.is_empty() && atoms.len() > 1 {
        return Err(ParseError {
            message: "molecule has no bonds — a formula is not a structure".into(),
        });
    }

    // Aromatic carriers lose their bracket H in the identity pipe: the
    // V2000 H-count column is oracle-ignored (the release engine never
    // reads it) and the valence derivation does not hand aromatic atoms
    // their H (Hückel perception reads aromatic N as pyridine-type by
    // default), so a pyrrole's [nH] reads one hydrogen short — the
    // Ruby transport loss (asciichem-ruby#181). The explicit H atom is
    // the transport that survives, the same posture as [2H].
    // Non-aromatic carriers are untouched: their H derive by valence
    // everywhere, and the recorded corpus molfiles pin their bytes.
    let base_atoms = atoms.len();
    let mut h_carriers: Vec<(usize, usize, usize)> = Vec::new();
    let mut extra_atoms = Vec::new();
    let mut extra_edges = Vec::new();
    for (index, atom) in atoms.iter().enumerate() {
        let Some(count) = atom.hydrogens.filter(|_| atom.aromatic == Some(true)) else {
            continue;
        };
        for nth in 0..count {
            let target = base_atoms + extra_atoms.len();
            h_carriers.push((target, index, nth as usize));
            extra_atoms.push(Atom {
                element: "H".into(),
                ..Atom::default()
            });
            extra_edges.push(Edge {
                shape: None,
                from: index,
                to: target,
                kind: "single".into(),
                direction: None,
            });
        }
    }
    atoms.extend(extra_atoms);
    edges.extend(extra_edges);

    // Layout fallback for atoms without authored coordinates. Only
    // trusted when the layout walk saw the same atoms the graph walk
    // did; otherwise unbonded coordinates stay at the origin.
    let layout_positions = layout.then(|| layout::layout_molecule(molecule).1);
    let layout_aligned = layout_positions
        .as_ref()
        .is_some_and(|positions| positions.len() == base_atoms);

    // First pass: every atom's coordinates. Model atoms take the
    // authored/layout position; materialized H atoms sit offset from
    // their carrier (stacked when several) — no layout position exists
    // for them.
    let mut coords: Vec<(f64, f64)> = Vec::with_capacity(atoms.len());
    for (index, atom) in atoms.iter().enumerate() {
        if let Some(&(target, carrier, nth)) = h_carriers
            .iter()
            .find(|&&(candidate, _, _)| candidate == index)
        {
            let _ = target;
            let placed = layout_positions
                .as_ref()
                .filter(|_| layout_aligned)
                .and_then(|positions| positions.get(carrier));
            let x = if layout {
                atoms[carrier].x2.or(placed.map(|p| p.x)).unwrap_or(0.0)
            } else {
                0.0
            };
            let y = if layout {
                atoms[carrier].y2.or(placed.map(|p| p.y)).unwrap_or(0.0)
            } else {
                0.0
            };
            coords.push((x + 0.75, y + 0.75 * nth as f64));
            continue;
        }
        let placed = layout_positions
            .as_ref()
            .filter(|_| layout_aligned)
            .and_then(|positions| positions.get(index));
        let x = if layout {
            atom.x2.or(placed.map(|p| p.x)).unwrap_or(0.0)
        } else {
            0.0
        };
        let y = if layout {
            atom.y2.or(placed.map(|p| p.y)).unwrap_or(0.0)
        } else {
            0.0
        };
        coords.push((x, y));
    }
    lay_out_ez(&edges, &mut coords);

    // The drawing convention (see the wedge claim below): a pure-laid
    // drawing is computed in SVG orientation and emitted y-rising; an
    // all-authored drawing keeps its coordinates verbatim; mixed and
    // unlaid drawings emit verbatim and claim wedges blind.
    let pure_laid = layout
        && layout_aligned
        && atoms[..base_atoms]
            .iter()
            .all(|atom| atom.x2.is_none() && atom.y2.is_none());
    let all_authored = layout
        && layout_aligned
        && atoms[..base_atoms]
            .iter()
            .all(|atom| atom.x2.is_some() && atom.y2.is_some());

    // The stereo construction (chemomer#159's writer-class fix): a
    // chiral drawing in layout mode claims its wedges through the
    // construction — the fitted hands (TH1 up, TH2 down) over the
    // drawn geometry, flipped when the drawn triangle deviates from
    // the canonical one (the deviation evaluation is geometry-exact,
    // so authored drawings claim correctly too — the fitted-target
    // approximation the mirrored variant carried mis-handed the
    // anchored tranche). A pure-laid drawing also REPLACES its
    // coordinates with the chemomer synthesis's oracle-anchored
    // geometry (the string-order axis, each marked centre's heavy
    // ligands in a trigonal triangle) — the flat wedge rule on an
    // arbitrary layout drew the enantiomer on the whole
    // PubChem-anchored stereo tranche. The coordinates emit verbatim
    // (already in the molfile convention — no y flip), which is what
    // keeps write∘parse∘write a byte fixed point: the re-parsed
    // drawing re-claims through the same construction over the same
    // geometry.
    let chiral = atoms[..base_atoms]
        .iter()
        .any(|atom| matches!(atom.chirality.as_deref(), Some("TH1" | "TH2")));
    let construction = layout && layout_aligned && chiral;
    let construction_positions = if construction && pure_laid {
        let positions = synthesize_stereo_positions(&atoms, &edges, base_atoms);
        coords[..base_atoms].copy_from_slice(&positions[..base_atoms]);
        Some(positions)
    } else if construction {
        Some(coords.clone())
    } else {
        None
    };

    let mut out = String::new();
    out.push_str(name);
    out.push('\n');
    out.push_str("  AsciiChem\n");
    out.push('\n');
    out.push_str(&format!(
        "{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000",
        atoms.len(),
        edges.len()
    ));
    out.push('\n');

    for (index, atom) in atoms.iter().enumerate() {
        let (x, y) = coords[index];
        // Pure-laid drawings speak SVG orientation (y falls); the
        // molfile drawing convention is y rising. Emitting the layout's
        // y verbatim would describe the MIRROR drawing — for a chiral
        // molecule the engine would read the opposite enantiomer of
        // whatever the wedge claims. Authored drawings keep their
        // coordinates verbatim (the re-emission contract, and the
        // claims already ran through the mirrored variant). The flip
        // is laid-mode only, and -0.0 normalizes to 0.
        let y = if pure_laid && construction_positions.is_none() {
            let flipped = -y;
            if flipped == 0.0 {
                0.0
            } else {
                flipped
            }
        } else {
            y
        };
        let z = atom.z2.unwrap_or(0.0);
        let parity = CHIRALITY_PARITY
            .iter()
            .find(|(chirality, _)| Some(&chirality.to_string()) == atom.chirality.as_ref())
            .map_or(0, |(_, parity)| *parity);
        let hcount = atom.hydrogens.map_or(0, |count| count + 1);
        out.push_str(&format!(
            "{:>10.4}{:>10.4}{:>10.4} {:<3} 0  0{:>3}{:>3}  0  0  0  0  0  0  0  0",
            x, y, z, atom.element, parity, hcount
        ));
        out.push('\n');
    }

    // One wedge per chiral atom, on its first claimable plain single
    // bond, oriented centre → neighbour. The claim is GEOMETRY-AWARE
    // in layout mode — svg::synthesize_stereo_wedges, the same fitted
    // core the structural SVG renderer uses, over the exact
    // coordinates this file draws — because a wedge that contradicts
    // the drawn geometry makes the engine read the mirror enantiomer
    // (#86). The drawing convention decides the variant: a pure-laid
    // drawing is computed in SVG orientation (y falls) and EMITTED in
    // the molfile's y-rising convention; an all-authored drawing keeps
    // its coordinates verbatim and claims through the mirrored
    // variant, which is what keeps write∘parse∘write a byte fixed
    // point. A mixed or unlaid drawing keeps the zero-coordinate
    // template (TH1 rises, TH2 falls): no coherent geometry exists to
    // reason against, and the unlaid path is the Ruby identity seam's
    // corpus-gated contract.
    let mut wedges: HashMap<usize, (usize, usize, i64)> = HashMap::new();
    if let Some(positions) = construction_positions {
        wedges = construction_wedges(&atoms, &mut edges, &positions, base_atoms);
    } else if pure_laid || all_authored {
        let graph_view = layout::LayoutGraph {
            atoms: atoms[..base_atoms].to_vec(),
            bonds: edges[..base_edges]
                .iter()
                .map(|edge| layout::LayoutBond {
                    from: edge.from,
                    to: edge.to,
                    bond: crate::model::Bond {
                        kind: edge.kind.clone(),
                        direction: edge.direction.clone(),
                    },
                })
                .collect(),
            ring_bonds: Vec::new(),
        };
        let points: Vec<layout::Point> = coords[..base_atoms]
            .iter()
            .map(|&(x, y)| layout::Point { x, y })
            .collect();
        let claims = if pure_laid {
            crate::svg::synthesize_stereo_wedges(&graph_view, &points)
        } else {
            crate::svg::synthesize_stereo_wedges_mirrored(&graph_view, &points)
        };
        for (edge_index, claim) in claims {
            wedges.insert(
                edge_index,
                (claim.center, claim.neighbor, if claim.hash { 6 } else { 1 }),
            );
        }
    } else {
        for (index, atom) in atoms.iter().enumerate() {
            let Some(stereo) = (match atom.chirality.as_deref() {
                Some("TH1") => Some(1),
                Some("TH2") => Some(6),
                _ => None,
            }) else {
                continue;
            };
            let Some((edge_index, other)) =
                edges.iter().enumerate().find_map(|(edge_index, edge)| {
                    if edge.from == index {
                        Some((edge_index, edge.to))
                    } else if edge.to == index {
                        Some((edge_index, edge.from))
                    } else {
                        None
                    }
                })
            else {
                continue;
            };
            wedges.insert(edge_index, (index, other, stereo));
        }
    }

    for (edge_index, edge) in edges.iter().enumerate() {
        let bond_type = bond_type(&edge.kind).ok_or_else(|| ParseError {
            message: format!("{} bonds have no molfile V2000 type", edge.kind),
        })?;
        let stereo = bond_stereo(&edge.kind);
        let (from, to, stereo) = match wedges.get(&edge_index) {
            Some(&(from, to, stereo)) => (from, to, stereo),
            None => (edge.from, edge.to, stereo),
        };
        out.push_str(&format!(
            "{:>3}{:>3}{:>3}{:>3}  0  0  0  0  0  0  0",
            from + 1,
            to + 1,
            bond_type,
            stereo
        ));
        out.push('\n');
    }

    let charge_pairs: Vec<(usize, i64)> = atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| atom.charge.is_some())
        .map(|(index, atom)| {
            (
                index + 1,
                charge_value(atom.charge.as_deref().unwrap_or("")),
            )
        })
        .collect();
    let isotope_pairs: Vec<(usize, i64)> = atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| atom.isotope.is_some())
        .map(|(index, atom)| {
            (
                index + 1,
                lenient_to_i(atom.isotope.as_deref().unwrap_or("")),
            )
        })
        .collect();
    if let Some(line) = property_line("M  CHG", &charge_pairs) {
        out.push_str(&line);
        out.push('\n');
    }
    if let Some(line) = property_line("M  ISO", &isotope_pairs) {
        out.push_str(&line);
        out.push('\n');
    }
    out.push_str("M  END\n");
    Ok(out)
}

/// The model's number-then-sign charge ("2+") → signed integer.
fn charge_value(charge: &str) -> i64 {
    let count: i64 = charge
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect::<String>()
        .parse()
        .unwrap_or(1);
    if charge.ends_with('-') {
        -count
    } else {
        count
    }
}

fn property_line(prefix: &str, pairs: &[(usize, i64)]) -> Option<String> {
    if pairs.is_empty() {
        return None;
    }
    let mut line = format!("{prefix}{:>3}", pairs.len());
    for (index, value) in pairs {
        line.push_str(&format!("{index:>4}{value:>4}"));
    }
    Some(line)
}
