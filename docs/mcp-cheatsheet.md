# AsciiChem syntax cheat sheet

AsciiChem is an ASCII-only, model-based, round-trippable chemistry notation.
Every construct parses into a semantic model; `parse` returns the canonical text
and the wire JSON.

## Atoms and formulae

| Construct | Syntax | Example |
|---|---|---|
| Element | capital + optional lowercase | `H`, `He`, `Fe` |
| Subscript multiplicity | `_N` after the atom | `H_2`, `H_2O` |
| Multi-char subscript | `_{...}` | `H_{2a}` |
| Stoichiometric coefficient | leading digits | `2H_2O` |
| Prefix isotope | `^N` before the atom | `^14C`, `^238U` |
| Atomic-number isotope prefix | `^{N}_{Z}` | `^{227}_{90}Th` |
| Charge | suffix `^N±` | `Ca^2+`, `Cl^-`, `SO_4^2-` |
| Oxidation state | `^(Roman)` | `Fe^(II)`, `Mn^(VII)` |
| Lone pair prefix | `:` / `::` | `:O`, `::O` |
| Radical electrons | suffix `.` | `Cl.`, `O=O..` |

The headline semantic fix: `^14C` binds the isotope to the atom
(`Atom(element: "C", isotope: "14")`), never to a phantom carrier.

## Groups

`(...)`, `[...]`, `{...}` with optional multiplicity — `Ca(OH)_2`,
`(NH_4)_2SO_4`, `[Fe(CN)_6]`. The bracket kind is preserved through round-trip.

## Bonds (8 kinds)

| Kind | Syntax | Example |
|---|---|---|
| Single | `-` | `H-O-H` |
| Double | `=` | `H_2C=CH_2` |
| Triple | `#` | `HC#CH` |
| Quadruple | `##` | `Re##Re` |
| Wedge | `>-` | `C>-H` |
| Hash | `-<` | `C-<H` |
| Dative | `~>` | `NH_3~>BF_3` |
| Wavy | `~~` | `A~~B` |
| Aromatic | `:` | `c1ccccc1` (SMILES) |
| E/Z direction | `/` and `\` | `F/C=C/F` |

## Stereochemistry

`(R)-`, `(S)-`, `(E)-`, `(Z)-`, `(alpha)-`, `(beta)-` prefixes on a molecule —
`(R)-CH_3`, `(S)-CH(OH)COOH`, `(E)-CH=CH`.

## Reactions

| Arrow | Syntax |
|---|---|
| Forward | `->` |
| Reverse | `<-` |
| Equilibrium | `<=>` |
| Resonance | `<->` |
| Donation / removal | `<=>+` / `<=>-` |

Conditions sit in brackets right after the arrow — first `[...]` above
(catalyst), second `[...]` below (temperature/pressure):
`N_2 + 3H_2 <=>[Fe][400C] 2NH_3`. Chains (`A -> B -> C`) form a cascade.

State marks after a molecule: `v` (precipitate), `^` (gas).
Phases: `(aq)`, `(l)`, `(s)`, `(g)`.

## Electron configuration

Orbital^occupancy pairs: `1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10`.

## Embedded math

Backtick-delimited runs (rendered through the Plurimath family):
`` `K_c = [P]/[R]` ``, `` `rate = k[A]^2[B]` ``.

## Annotations and identity

`@key("value")` suffixes chain on a molecule:

- `@name("Water")`
- `@cas("74-82-8")`, `@inchi(...)`, `@inchikey(...)`, `@smiles(...)`,
  `@iupac(...)`, `@cid(...)`
- `@cite("pubchem")` — the resolver source to cite from
- any other key is a property: `@mw("18.015")`

Standalone structure reference: `@smiles("CCO")` (ingest edge).
Adduct: `A·B` (middle dot) or `A.B`.

## Beyond formulas

- **Crystal** — `crystal[NaCl](a=5.64,b=5.64,c=5.64,alpha=90,beta=90,gamma=90,sg=Fm-3m){ Na@f(0,0,0) Cl@f(0.5,0.5,0.5) }`
- **Spectrum** — `spectrum[nmr](type=1H,solvent=CDCl3){ 1.2: 3H s "CH3" 7.2: 5H m "ArH" }`
- **Calculation** — `calculation(title=...){ key=value ... }`
- **Z-matrix** — `zmatrix{ ... }`
- **Mechanism** — `mechanism{ step1: OH^- + CH_3-Br -> CH_3-OH + Br^- | flow: OH^- > C; C-Br > Br^- }`
- **Polymer** — `polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}`; blocks `block[PS](n=100){...}` joined by ` . `
- **Peptide** — `peptide[glucagon](direction=N->C,N=H,C=OH){His-Ser-Gln-Gly}`
- **Nucleic acid** — `nucleic[DNA](direction=5->3){A-G-C-T}` (RNA accepts `A C G U`)

## Canonicalisation

`Ca^+2` normalises to `Ca^2+` (IUPAC number-then-sign); everything else keeps
its authored spelling. Input formats for `from`: `asciichem`, `smiles`,
`molfile`. Output formats for `render`/`convert`: `mathml`, `text`, `html`,
`latex`, `svg`, `structural-svg`, `model-json`, `cml`, `smiles`, `molfile`.
