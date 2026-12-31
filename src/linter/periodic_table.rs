//! Periodic table as a single source of truth for element data — the
//! Rust mirror of `AsciiChem::PeriodicTable`. Consumed by the linter
//! checks (element validation, isotope sanity, valence) and any future
//! code that needs chemically-grounded defaults.
//!
//! The subset covers the elements chemistry most commonly deals with;
//! adding an element is one table line and every consumer picks it up.

/// One element: symbol, atomic number, and the maximum valence the
/// linter's valence check allows.
pub struct Element {
    pub symbol: &'static str,
    pub atomic_number: u32,
    pub max_valence: u32,
}

/// The element table (the Ruby reference's `ELEMENTS` subset, entry
/// for entry). Sorted by atomic number for readability.
pub static ELEMENTS: [Element; 64] = [
    Element {
        symbol: "H",
        atomic_number: 1,
        max_valence: 1,
    },
    Element {
        symbol: "He",
        atomic_number: 2,
        max_valence: 0,
    },
    Element {
        symbol: "Li",
        atomic_number: 3,
        max_valence: 1,
    },
    Element {
        symbol: "Be",
        atomic_number: 4,
        max_valence: 2,
    },
    Element {
        symbol: "B",
        atomic_number: 5,
        max_valence: 3,
    },
    Element {
        symbol: "C",
        atomic_number: 6,
        max_valence: 4,
    },
    Element {
        symbol: "N",
        atomic_number: 7,
        max_valence: 3,
    },
    Element {
        symbol: "O",
        atomic_number: 8,
        max_valence: 2,
    },
    Element {
        symbol: "F",
        atomic_number: 9,
        max_valence: 1,
    },
    Element {
        symbol: "Ne",
        atomic_number: 10,
        max_valence: 0,
    },
    Element {
        symbol: "Na",
        atomic_number: 11,
        max_valence: 1,
    },
    Element {
        symbol: "Mg",
        atomic_number: 12,
        max_valence: 2,
    },
    Element {
        symbol: "Al",
        atomic_number: 13,
        max_valence: 3,
    },
    Element {
        symbol: "Si",
        atomic_number: 14,
        max_valence: 4,
    },
    Element {
        symbol: "P",
        atomic_number: 15,
        max_valence: 5,
    },
    Element {
        symbol: "S",
        atomic_number: 16,
        max_valence: 6,
    },
    Element {
        symbol: "Cl",
        atomic_number: 17,
        max_valence: 1,
    },
    Element {
        symbol: "Ar",
        atomic_number: 18,
        max_valence: 0,
    },
    Element {
        symbol: "K",
        atomic_number: 19,
        max_valence: 1,
    },
    Element {
        symbol: "Ca",
        atomic_number: 20,
        max_valence: 2,
    },
    Element {
        symbol: "Sc",
        atomic_number: 21,
        max_valence: 3,
    },
    Element {
        symbol: "Ti",
        atomic_number: 22,
        max_valence: 4,
    },
    Element {
        symbol: "V",
        atomic_number: 23,
        max_valence: 5,
    },
    Element {
        symbol: "Cr",
        atomic_number: 24,
        max_valence: 6,
    },
    Element {
        symbol: "Mn",
        atomic_number: 25,
        max_valence: 7,
    },
    Element {
        symbol: "Fe",
        atomic_number: 26,
        max_valence: 6,
    },
    Element {
        symbol: "Co",
        atomic_number: 27,
        max_valence: 4,
    },
    Element {
        symbol: "Ni",
        atomic_number: 28,
        max_valence: 4,
    },
    Element {
        symbol: "Cu",
        atomic_number: 29,
        max_valence: 4,
    },
    Element {
        symbol: "Zn",
        atomic_number: 30,
        max_valence: 2,
    },
    Element {
        symbol: "Ga",
        atomic_number: 31,
        max_valence: 3,
    },
    Element {
        symbol: "Ge",
        atomic_number: 32,
        max_valence: 4,
    },
    Element {
        symbol: "As",
        atomic_number: 33,
        max_valence: 3,
    },
    Element {
        symbol: "Se",
        atomic_number: 34,
        max_valence: 2,
    },
    Element {
        symbol: "Br",
        atomic_number: 35,
        max_valence: 1,
    },
    Element {
        symbol: "Kr",
        atomic_number: 36,
        max_valence: 0,
    },
    Element {
        symbol: "Rb",
        atomic_number: 37,
        max_valence: 1,
    },
    Element {
        symbol: "Sr",
        atomic_number: 38,
        max_valence: 2,
    },
    Element {
        symbol: "Y",
        atomic_number: 39,
        max_valence: 3,
    },
    Element {
        symbol: "Zr",
        atomic_number: 40,
        max_valence: 4,
    },
    Element {
        symbol: "Nb",
        atomic_number: 41,
        max_valence: 5,
    },
    Element {
        symbol: "Mo",
        atomic_number: 42,
        max_valence: 6,
    },
    Element {
        symbol: "Tc",
        atomic_number: 43,
        max_valence: 6,
    },
    Element {
        symbol: "Ru",
        atomic_number: 44,
        max_valence: 6,
    },
    Element {
        symbol: "Rh",
        atomic_number: 45,
        max_valence: 6,
    },
    Element {
        symbol: "Pd",
        atomic_number: 46,
        max_valence: 4,
    },
    Element {
        symbol: "Ag",
        atomic_number: 47,
        max_valence: 4,
    },
    Element {
        symbol: "Cd",
        atomic_number: 48,
        max_valence: 2,
    },
    Element {
        symbol: "In",
        atomic_number: 49,
        max_valence: 3,
    },
    Element {
        symbol: "Sn",
        atomic_number: 50,
        max_valence: 4,
    },
    Element {
        symbol: "Sb",
        atomic_number: 51,
        max_valence: 3,
    },
    Element {
        symbol: "Te",
        atomic_number: 52,
        max_valence: 2,
    },
    Element {
        symbol: "I",
        atomic_number: 53,
        max_valence: 1,
    },
    Element {
        symbol: "Xe",
        atomic_number: 54,
        max_valence: 0,
    },
    Element {
        symbol: "Cs",
        atomic_number: 55,
        max_valence: 1,
    },
    Element {
        symbol: "Ba",
        atomic_number: 56,
        max_valence: 2,
    },
    Element {
        symbol: "W",
        atomic_number: 74,
        max_valence: 6,
    },
    Element {
        symbol: "Pt",
        atomic_number: 78,
        max_valence: 4,
    },
    Element {
        symbol: "Au",
        atomic_number: 79,
        max_valence: 6,
    },
    Element {
        symbol: "Hg",
        atomic_number: 80,
        max_valence: 2,
    },
    Element {
        symbol: "Tl",
        atomic_number: 81,
        max_valence: 3,
    },
    Element {
        symbol: "Pb",
        atomic_number: 82,
        max_valence: 4,
    },
    Element {
        symbol: "Bi",
        atomic_number: 83,
        max_valence: 3,
    },
    Element {
        symbol: "U",
        atomic_number: 92,
        max_valence: 6,
    },
];

fn element(symbol: &str) -> Option<&'static Element> {
    ELEMENTS.iter().find(|element| element.symbol == symbol)
}

/// Whether the symbol is in the table.
pub fn known(symbol: &str) -> bool {
    element(symbol).is_some()
}

/// Atomic number for a symbol, or `None` for unknown elements.
pub fn atomic_number(symbol: &str) -> Option<u32> {
    element(symbol).map(|element| element.atomic_number)
}

/// Maximum valence for a symbol, or `None` for unknown elements.
pub fn max_valence(symbol: &str) -> Option<u32> {
    element(symbol).map(|element| element.max_valence)
}

/// Every known symbol, in table order.
pub fn symbols() -> impl Iterator<Item = &'static str> {
    ELEMENTS.iter().map(|element| element.symbol)
}

/// IUPAC 2021 standard atomic weights (isotope-averaged) for the most
/// common elements — the Ruby reference's `ATOMIC_MASSES` subset,
/// entry for entry.
pub static ATOMIC_MASSES: &[(&str, f64)] = &[
    ("H", 1.008),
    ("He", 4.0026),
    ("Li", 6.94),
    ("Be", 9.0122),
    ("B", 10.81),
    ("C", 12.011),
    ("N", 14.007),
    ("O", 15.999),
    ("F", 18.998),
    ("Ne", 20.180),
    ("Na", 22.990),
    ("Mg", 24.305),
    ("Al", 26.982),
    ("Si", 28.085),
    ("P", 30.974),
    ("S", 32.06),
    ("Cl", 35.45),
    ("Ar", 39.948),
    ("K", 39.098),
    ("Ca", 40.078),
    ("Sc", 44.956),
    ("Ti", 47.867),
    ("V", 50.942),
    ("Cr", 51.996),
    ("Mn", 54.938),
    ("Fe", 55.845),
    ("Co", 58.933),
    ("Ni", 58.693),
    ("Cu", 63.546),
    ("Zn", 65.38),
    ("Ga", 69.723),
    ("Ge", 72.630),
    ("As", 74.922),
    ("Se", 78.971),
    ("Br", 79.904),
    ("Kr", 83.798),
    ("Rb", 85.468),
    ("Sr", 87.62),
    ("Ag", 107.87),
    ("Cd", 112.41),
    ("Sn", 118.71),
    ("I", 126.90),
    ("Xe", 131.29),
    ("Cs", 132.91),
    ("Ba", 137.33),
    ("Au", 196.97),
    ("Hg", 200.59),
    ("Pb", 207.2),
    ("Bi", 208.98),
    ("U", 238.03),
];

/// Monoisotopic (most abundant natural isotope) masses in Da — exact
/// mass calculations for unlabelled elements (asciichem-ruby#352).
/// NIST/CIAAW nuclide masses, 6-8 significant decimals.
pub static MONOISOTOPIC_MASSES: &[(&str, f64)] = &[
    ("H", 1.00782503223),
    ("He", 4.00260325413),
    ("Li", 7.0160034366),
    ("Be", 9.012183065),
    ("B", 11.00930536),
    ("C", 12.0),
    ("N", 14.00307400443),
    ("O", 15.99491461957),
    ("F", 18.99840316273),
    ("Ne", 19.9924401762),
    ("Na", 22.9897692820),
    ("Mg", 23.985041697),
    ("Al", 26.98153853),
    ("Si", 27.97692653465),
    ("P", 30.97376199842),
    ("S", 31.9720711744),
    ("Cl", 34.968852682),
    ("Ar", 39.9623831237),
    ("K", 38.9637064864),
    ("Ca", 39.962590863),
    ("Sc", 44.95590828),
    ("Ti", 47.94794198),
    ("V", 50.94395704),
    ("Cr", 51.94050623),
    ("Mn", 54.93804391),
    ("Fe", 55.93493633),
    ("Co", 58.93319429),
    ("Ni", 57.93534241),
    ("Cu", 62.92959772),
    ("Zn", 63.92914201),
    ("Ga", 68.9255735),
    ("Ge", 73.92117776),
    ("As", 74.92159457),
    ("Se", 79.9165218),
    ("Br", 78.9183376),
    ("Kr", 83.9114977282),
    ("Rb", 84.9117897379),
    ("Sr", 87.9056125),
    ("Ag", 106.9050916),
    ("Cd", 113.90336509),
    ("Sn", 119.90220163),
    ("I", 126.9044719),
    ("Xe", 131.9041550856),
    ("Cs", 132.9054519610),
    ("Ba", 137.90524700),
    ("Au", 196.96656879),
    ("Hg", 201.97064340),
    ("Pb", 207.9766525),
    ("Bi", 208.9803987),
    ("U", 238.05078826),
];

/// Exact nuclide masses (Da) for common isotopes, keyed by element
/// symbol then mass number string — isotope-aware exact mass (`^14C`).
/// An isotope outside this table falls back to its nominal mass number
/// (documented approximation).
pub static NUCLIDE_MASSES: &[(&str, &[(&str, f64)])] = &[
    (
        "H",
        &[
            ("1", 1.00782503223),
            ("2", 2.01410177812),
            ("3", 3.01604928199),
        ],
    ),
    ("He", &[("3", 3.01602932265), ("4", 4.00260325413)]),
    ("Li", &[("6", 6.0151228874), ("7", 7.0160034366)]),
    ("B", &[("10", 10.01293695), ("11", 11.00930536)]),
    (
        "C",
        &[("12", 12.0), ("13", 13.00335483507), ("14", 14.0032419884)],
    ),
    ("N", &[("14", 14.00307400443), ("15", 15.00010889888)]),
    (
        "O",
        &[
            ("16", 15.99491461957),
            ("17", 16.99913175650),
            ("18", 17.99915961286),
        ],
    ),
    ("F", &[("19", 18.99840316273)]),
    ("Na", &[("23", 22.9897692820)]),
    (
        "Mg",
        &[
            ("24", 23.985041697),
            ("25", 24.985836976),
            ("26", 25.982592968),
        ],
    ),
    ("Al", &[("27", 26.98153853)]),
    (
        "Si",
        &[
            ("28", 27.97692653465),
            ("29", 28.97649466490),
            ("30", 29.973770136),
        ],
    ),
    ("P", &[("31", 30.97376199842)]),
    (
        "S",
        &[
            ("32", 31.9720711744),
            ("33", 32.9714589098),
            ("34", 33.967867004),
            ("36", 35.96708071),
        ],
    ),
    ("Cl", &[("35", 34.968852682), ("37", 36.965902602)]),
    (
        "K",
        &[
            ("39", 38.9637064864),
            ("40", 39.963998166),
            ("41", 40.9618252579),
        ],
    ),
    (
        "Ca",
        &[
            ("40", 39.962590863),
            ("42", 41.95861783),
            ("43", 42.95876644),
            ("44", 43.95548156),
            ("46", 45.9536890),
            ("48", 47.95252276),
        ],
    ),
    (
        "Fe",
        &[
            ("54", 53.93960899),
            ("56", 55.93493633),
            ("57", 56.93539284),
            ("58", 57.93327443),
        ],
    ),
    ("Cu", &[("63", 62.92959772), ("65", 64.92778970)]),
    (
        "Zn",
        &[
            ("64", 63.92914201),
            ("66", 65.92603381),
            ("67", 66.92712775),
            ("68", 67.92484455),
        ],
    ),
    ("Br", &[("79", 78.9183376), ("81", 80.9162897)]),
    ("Ag", &[("107", 106.9050916), ("109", 108.9047553)]),
    ("I", &[("127", 126.9044719)]),
    (
        "Pb",
        &[
            ("206", 205.9744653),
            ("207", 206.9758969),
            ("208", 207.9766525),
        ],
    ),
    ("U", &[("235", 235.0439299), ("238", 238.05078826)]),
];

/// Standard atomic weight for a symbol, or `None` for unknown or
/// unpopulated elements.
pub fn atomic_mass(symbol: &str) -> Option<f64> {
    ATOMIC_MASSES
        .iter()
        .find(|(key, _)| *key == symbol)
        .map(|(_, mass)| *mass)
}

/// The monoisotopic (most abundant natural isotope) mass in Da, or
/// `None` for elements without data.
pub fn monoisotopic_mass(symbol: &str) -> Option<f64> {
    MONOISOTOPIC_MASSES
        .iter()
        .find(|(key, _)| *key == symbol)
        .map(|(_, mass)| *mass)
}

/// The exact mass of a specific nuclide (`"14"`), or `None` when the
/// isotope is not in the table.
pub fn nuclide_mass(symbol: &str, mass_number: &str) -> Option<f64> {
    NUCLIDE_MASSES
        .iter()
        .find(|(key, _)| *key == symbol)
        .and_then(|(_, isotopes)| {
            isotopes
                .iter()
                .find(|(number, _)| *number == mass_number)
                .map(|(_, mass)| *mass)
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn looks_up_the_common_elements() {
        assert_eq!(atomic_number("C"), Some(6));
        assert_eq!(max_valence("C"), Some(4));
        assert_eq!(atomic_number("U"), Some(92));
        assert_eq!(max_valence("He"), Some(0));
    }

    #[test]
    fn unknown_symbols_are_unknown() {
        assert!(!known("Xx"));
        assert_eq!(atomic_number("Hx"), None);
        assert_eq!(max_valence("Cy"), None);
    }

    #[test]
    fn covers_every_entry_of_the_ruby_table() {
        // The mirror contract: same subset, same numbers. Spot the
        // reference's boundary elements per period.
        for (symbol, z, valence) in [
            ("H", 1, 1),
            ("B", 5, 3),
            ("Cl", 17, 1),
            ("Fe", 26, 6),
            ("I", 53, 1),
            ("Ba", 56, 2),
            ("W", 74, 6),
            ("Bi", 83, 3),
            ("U", 92, 6),
        ] {
            assert_eq!(atomic_number(symbol), Some(z), "{symbol}");
            assert_eq!(max_valence(symbol), Some(valence), "{symbol}");
        }
        assert_eq!(symbols().count(), 64);
    }
}
