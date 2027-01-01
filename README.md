# asciichem-rs

[![OpenSSF Scorecard](https://api.scorecard.dev/projects/github.com/asciichem/asciichem-rs/badge)](https://scorecard.dev/viewer/?uri=github.com/asciichem/asciichem-rs)

Rust implementation of **AsciiChem** — the ASCII syntax for chemistry
(atoms with isotopes and charges, bonds, reactions, electron
configurations) parsed into a semantic model.

Fourth implementation in the ecosystem, under the single-contract
rule: it parses the same syntax defined by
[asciichem-grammar](https://github.com/asciichem/asciichem-grammar), builds
the same model shape, and must pass the same shared conformance
corpus ([asciichem-tests](https://github.com/asciichem/asciichem-tests))
that [asciichem-ruby](https://github.com/asciichem/asciichem-ruby)
(the reference),
[asciichem-ts](https://github.com/asciichem/asciichem-ts), and
[asciichem-py](https://github.com/asciichem/asciichem-py) pass.

## Status

**Parse contract at 100%; L0 wire round-trip at 100%; L1 text
round-trip at 100%; L2 MathML goldens and SVG at 100%; SMILES +
perception + molfile interchange at 100%** — the crate
consumes the compiled PARG artifact of
the AsciiChem grammar (`artifacts/asciichem.json`, checksummed and
verified by `parsanol`) and runs it on parsanol's portable engine; the
shared corpus's acceptance/rejection contract passes in CI, every
round-trip fixture survives the canonical wire JSON (field-for-field
with the shared asciichem-model v1 schemas), renders back through the
canonical text form byte-identically (`parse_to_text(s) == s`), and
every corpus MathML golden renders byte-exactly (`mathml::render`),
and the SVG renderers (`svg::render` structural with linear fallback,
`svg::render_linear`) are byte-exact with the TypeScript
implementation's renderers over a committed reference snapshot.
The SMILES reader/writer (`smiles::parse_smiles`/`smiles::write_smiles`)
passes the corpus's SMILES family (parse/reject, exact round trip,
canonical aromatic form, the atom-map rows) and the perception family
(implicit hydrogens + Hückel aromatic rings, declines included)
identically to the TypeScript and Python implementations. The
structure-interchange family (`smiles::parse_reaction_smiles`/
`write_reaction_smiles`, `smiles::parse_smarts`, `sdf::parse_sdf`/
`write_sdf`, `xyz::parse_xyz`/`write_xyz`) passes the corpus's
reaction-SMILES, SMARTS, multi-record SDF, and XYZ records. The molfile V2000
reader/writer (`molfile::parse_molfile`/`molfile::write_molfile`)
passes the corpus's molfile family — parse/reject, atom/bond counts,
graph-stable round trips, and the stereo-code gate (codes 1/6 →
wedge/hash; chirality crosses as a wedge on the stereocentre's first
bond) — with deterministic re-emission (the written form is a byte
fixed point). The CML round-trip (`cml::to_cml`/`cml::parse_cml`)
passes the corpus's cml family through the three-way contract
(parse → CML → parse → canonical text) with the aci: extension
channels — atom attributes (oxidation state, Lewis markers, ring
closures), top-level elements (electron configuration, embedded math,
quoted text), and molecule groups — with every byte of XML parsing
and serialization performed by the linked
[leptris](https://github.com/leptris/leptris) engine. Deeply nested
input runs on a dedicated large-stack thread.

Embedded math (`` `K_c = 1` ``) renders through the optional `math`
cargo feature — the Plurimath family's Rust engine (the `plurimath`
crate), the same engine the Python and TypeScript
packages wrap. With the feature on, the math renderers embed the
engine's MathML byte-identically with the reference (MathML grafted
through leptris, HTML verbatim, LaTeX braced subscripts) and the
corpus's `referenceRender` rows go live (the `plurimath-posture` CI
job runs them); the default build keeps the math-less posture, where
embedded math reports unsupported and the rows skip.

`-t omml` (and `omml::render_formula`) emits Office Math Markup for
embedded-math nodes through Plurimath's OMML writer (issue
[asciichem-ruby#350](https://github.com/asciichem/asciichem-ruby/issues/350));
non-math nodes return the `Format error: ` exit-2 family. In the
math-less posture the embedded-math source degrades into a plain
`<m:oMath><m:r><m:t>…` run.

`-t jats` (and `jats::render_formula`) emits the JATS-compatible
inline fragment (issue
[asciichem-ruby#350](https://github.com/asciichem/asciichem-ruby/issues/350)):
one well-formed XML element with no XML declaration — `<alternatives>`
carrying the MathML rendering and an `<inline-graphic>`
`data:image/svg+xml;base64,` URI of the linear SVG rendering (both
omitted for embedded-math-only nodes), `<disp-formula>` wrapping
reactions and cascades, and escaped text inside `<alternatives>` for
text-only nodes. Element construction, MathML adoption, escaping, and
serialization all run through the linked leptris engine; the base64
payload is a std-only strict RFC 4648 encoder. Embedded math rides
the same math engine as the MathML formatter, whose error propagates
unchanged in the math-less posture.

The semantic model subset (atoms, bonds, groups, molecules with
annotations, reactions with conditions, cascades, quoted text,
embedded math, mechanisms) mirrors the reference implementation's
TransformRules; constructs outside the subset report `not yet
supported` instead of guessing. The 2D layout is the deterministic
chemistry-shaped placer (rings as regular polygons, fused rings
anchored on shared atoms, chains as 120-degree zigzags) shared with
the TypeScript implementation.

Identity is derived IN-PROCESS through the
[chemomer](https://github.com/chemomer/chemomer) crate — the native
Rust InChI engine, byte-exact against the IUPAC oracle, consumed here
as a version-pinned dependency with no FFI seam (the Ruby gem reaches
the same engine through its C ABI, TS/PY through wasm/PyO3).
`identity::derive` pipes the model through a V2000 molfile to the
engine; `identity::derive_from_molfile` is the raw seam (molfile in →
InChI, AuxInfo, InChIKey out). CI gates the oracle corpus's full
recorded identity family (chemomer/inchi-tests, pinned tag) byte-exact
through the dependency.

## Conformance levels

Mapped onto the ecosystem's formal levels — see
[the levels document](https://www.asciichem.org/guides/conformance-levels/):

| Level | Claim |
|---|---|
| L0 notation | **yes** — the parse contract at 100% against the PARG artifact; canonical text round-trip |
| L1 semantics | **yes** — wire round-trip at 100%, field-for-field with the asciichem-model v1 schemas; the model subset mirrors the reference TransformRules — out-of-subset constructs report `not yet supported`, never guessed |
| L2 render | **yes** — MathML goldens at 100%; SVG byte-exact with the TypeScript implementation |
| L3 stereo | **yes** — tetrahedral chirality (`@`/`@@` → TH1/TH2), directional bonds (`/`/`\`), wedge/hash depiction; Hückel aromaticity + implicit-hydrogen perception with the declines; parity-correct canonical SMILES; the molfile stereo-code gate (V2000 codes 1/6 → wedge/hash, chirality crossing as a wedge) |
| L4 identity | **partial** — InChI/AuxInfo/InChIKey derived in-process through the chemomer dependency, byte-exact against the recorded oracle identity family; identifier cross-validation and citation-grade resolution are not yet ported |

## Pandoc filter

`integrations/pandoc/asciichem.lua` is a Pandoc Lua filter that renders
fenced `asciichem` code blocks through the `asciichem` CLI — SVG for
HTML-family output, mhchem `\ce{...}` for LaTeX-family output, with a
per-block `mode=` attribute (`svg`, `structural-svg`, `mathml`, `html`,
`latex`, `text`). See `integrations/pandoc/README.md`; `test.sh` is the
integration test (skips without pandoc).

## MCP server

`asciichem mcp` runs a stdio Model Context Protocol server (JSON-RPC 2.0,
newline-delimited) exposing the offline CLI surface as tools and resources —
so agent clients (Claude Desktop, Claude Code, Cursor, ...) can parse, render,
lint, identify, validate and round-trip chemistry directly:

```json
{ "mcpServers": { "asciichem": { "command": "asciichem", "args": ["mcp"] } } }
```

Tools: `parse`, `render`, `convert` (alias), `lint`, `identity`, `validate`,
`roundtrip`, `balance`, `mass`, `oxidation`, `version`. Input grammars cover
the single-document CLI set (`asciichem`, `smiles`, `reaction-smiles`,
`smarts`, `molfile`, `cif`, `jcamp`/`jdx`, `mhchem`, `helm`, `inchi`); output
formats cover the full CLI render table (`mathml`, `text`, `html`, `latex`,
`svg`, `structural-svg`, `model-json`, `cml`, `smiles`, `reaction-smiles`,
`cif`, `sdf`, `xyz`, `molfile`, `omml`, `jats`, `helm`). Multi-record
`SDF`/`XYZ` input remains CLI-only. Resources:
`asciichem://syntax/cheatsheet` and `asciichem://model/wire`. Everything is
offline (no network); a bad source is returned as a tool error
(`isError: true`) and the server keeps serving.

## Resource limits

Untrusted input is capped before the parser runs (issue #144):

| limit | value | constant |
|---|---|---|
| input size | 1 MiB | `MAX_INPUT_BYTES` |
| bracket nesting depth | 32 | `MAX_NESTING_DEPTH` |
| resolver response size | 1 MiB | `MAX_RESPONSE_BYTES` |
| resolver redirects | 3 | `MAX_REDIRECTS` |

A violation is a `ParseError` with `is_limit()` true and the message
`input limit exceeded: ...`. The nesting scan skips quoted text and backtick
math; SMILES and molfile inputs are size-capped only.

The resolver transport (`resolver::adapter::NetFetch`, ureq with rustls) is
HTTPS-only, follows at most `MAX_REDIRECTS` redirect hops, uses 5 s connect /
10 s read timeouts, and refuses any response body over `MAX_RESPONSE_BYTES`
through ureq's body limit. The on-disk resolution cache applies the same
ceiling: an oversized entry reads as a miss and an oversized substance is not
written.

## Resolver and citation

The resolver (`resolver::Registry`) turns identifiers into substance records
across six shipped sources, each stamped with per-identifier provenance and
its required attribution: PubChem (default), OPSIN (IUPAC name derivation),
CAS Common Chemistry (CC BY-NC 4.0, default-on per the maintainer decision of
2026-11-11), Wikidata (CC0 1.0), ChEBI (CC BY 4.0), and ChEMBL (CC BY-SA
3.0). `Registry::resolve` stops at the first answering source in the pinned
precedence (pubchem, opsin, common_chemistry, wikidata, chebi, chembl, then
registered extension sources) and falls through a source-level failure;
`Registry::resolve_all` fans out with per-source failure isolation;
`Registry::resolve_checked` cross-checks InChIKeys. Callers that must stay
NC/SA-free limit sources explicitly (`sources`).

Keyed lookups: `wikidata` (name/cas/inchi/inchikey/smiles), `chebi`
(name/cas/inchi/inchikey/smiles), `chembl` (name/inchi/inchikey/smiles).

The citation layer (`citation`) emits one dataset-type bibitem per
(substance, source): `citation::to_xml` (Relaton XML, built and serialized
through leptris) plus the format writers `citation::to_bibtex`,
`citation::to_csl_json`, and `citation::to_ris`; `citation::write(substance,
format)` dispatches `relaton` (default), `bibtex`, `csl`, and `ris`. The CLI
exposes them via `asciichem cite --format|-t relaton|bibtex|csl|ris` and the
new sources via `asciichem resolve --source chebi` (etc.).

## Quantitative tools

Three calculations on the semantic model (issue
[asciichem-ruby#352](https://github.com/asciichem/asciichem-ruby/issues/352)):
`quantities::balance`, `quantities::mass`, and `quantities::oxidation` — each
takes the parsed document (`&[Node]`); failures are `QuantitiesError`.

```rust
let nodes = asciichem::parse_nodes("C_3H_8 + O_2 -> CO_2 + H_2O")?;
let balanced = asciichem::quantities::balance(&nodes)?;
let result = asciichem::quantities::mass(&nodes)?;
let states = asciichem::quantities::oxidation(&nodes)?;
```

```sh
asciichem balance -i "C_3H_8 + O_2 -> CO_2 + H_2O" [--json]
asciichem mass -i "H_2O" [--json]
asciichem oxidation -i "H_2SO_4" [--json]
```

- **balance** solves the smallest positive integer stoichiometric coefficients
  over element and charge conservation by exact rational Gaussian elimination
  (`i128` rationals). Redox reactions balance through charge conservation. No
  solution, an underdetermined system, or a non-positive coefficient returns an
  error with the reason.
- **mass** returns the molar mass from standard atomic weights (Hill-order
  composition rows with mass fractions) and the exact (monoisotopic) mass —
  isotope-aware via the nuclide tables (`ATOMIC_MASSES`,
  `MONOISOTOPIC_MASSES`, `NUCLIDE_MASSES` in `linter::periodic_table`).
  Adducts, ions and hydrates are included; an element without data yields
  `None` masses. Rounding: molar mass 4 decimals, exact mass and mass fractions
  6 decimals.
- **oxidation** assigns states from standard rules (F, alkali and
  alkaline-earth metals, Zn/Ag/Sc/Al, H, O, halogens) and charge conservation;
  a single unassigned element is solved exactly, several are searched over
  bounded candidate states. A fractional state (`S_4O_6^2-`) or an ambiguous
  assignment (`SOCl_2`) errors explicitly instead of guessing.

The CLI `--json` payload keys match the Ruby reference (`mass_fraction`,
`oxidation_state`, `by_element`, ...).

## CIF interchange

CIF (IUCr Crystallographic Information File) import and export for the
`crystal[...]` model (issue
[asciichem-ruby#346](https://github.com/asciichem/asciichem-ruby/issues/346)):

```rust
let nodes = asciichem::cif::parse_cif(source)?; // one Node::Crystal per data_ block
let text = asciichem::cif::write_cif(&nodes)?;  // minimal deterministic CIF
```

```sh
asciichem convert -f nacl.cif --from cif -t text
asciichem convert -i "crystal[NaCl](a=5.64,sg=Fm-3m){Na@f(0,0,0)}" -t cif
```

- **Import** reads `data_<name>` blocks, cell tags (`_cell_length_a/b/c`,
  `_cell_angle_alpha/beta/gamma`, with standard uncertainties like `5.640(2)`
  dropped), the space group (`_symmetry_space_group_name_H-M`, then
  `_space_group_name_H-M_alt`, `_space_group_IT_number`,
  `_symmetry_Int_Tables_number`), and `_atom_site_*` loops
  (`_atom_site_label`, `_atom_site_type_symbol`, `_atom_site_fract_x/_y/_z`,
  optional `_atom_site_occupancy`) into `@f(x,y,z)` atoms, keeping the label
  as `@t("Na1")` (the model's `atom_title`, now parsed and rendered by the
  Rust core too). `#` comments, quoted values and `;` text fields are
  handled; non-atom-site loops are skipped; multiple `data_` blocks become
  multiple `Node::Crystal`s. Malformed input returns a `ParseError` with the
  line number.
- **Export** writes cell tags, the space group (quoted when needed), and an
  atom-site loop with fractional coordinates; `crystal → CIF → parse_cif`
  reproduces the same model.

## JCAMP-DX and spectrum plots

JCAMP-DX import and the spectrum stick-plot SVG formatter (issue
[asciichem-ruby#347](https://github.com/asciichem/asciichem-ruby/issues/347)):

```rust
let nodes = asciichem::jcamp::parse_jcamp(source)?; // one Node::Spectrum
let svg = asciichem::svg::render_linear_formula(&nodes); // stick plot
```

```sh
asciichem convert -f ethanol.jdx --from jcamp -t text
asciichem convert -f ethanol.jdx --from jcamp -t svg
```

- **Import** (`--from jcamp`, alias `--from jdx`): LDRs up to `##END=`
  (`TITLE`, `JCAMP-DX`, `DATA TYPE` mapped to `ir`/`nmr`/`ms`/`raman`/
  `uv-vis`/`fluorescence`, `XUNITS`/`YUNITS` as `xunits`/`yunits` params,
  `FIRSTX`/`LASTX`/`NPOINTS`/`XFACTOR`/`YFACTOR`/`FIRSTY`), known metadata
  records and `##$…` comments skipped, `$$` comments stripped. Data forms:
  `PEAK TABLE=(XY..XY)`, `XYPOINTS=(XY..XY)`, `XYDATA=(XY..XY)` and AFFN
  `XYDATA=(X++(Y..Y))` (FIRSTX/LASTX step, NPOINTS validated). Packed
  encodings reject as unsupported; malformed/truncated input returns a
  positioned `ParseError`.
- **Stick-plot SVG**: the linear SVG renderer (`-t svg`) dispatches on node
  type — a Spectrum renders as a 480×320 plot with axes, ticks and unit
  labels, one stick per peak proportional to intensity, a type/title label,
  and accessible `<title>`/`<desc>`/`aria-label`. Missing or non-numeric
  intensity draws at the default intensity 1 (full height when no numeric
  intensities exist). Deterministic numeric formatting.

## mhchem import

Import of LaTeX `mhchem` notation (`\ce{...}` / `\pu{...}`) into the
semantic model (issue
[asciichem-ruby#345](https://github.com/asciichem/asciichem-ruby/issues/345)):

```rust
let nodes = asciichem::mhchem::parse_mhchem("\\ce{2H2 + O2 -> 2H2O}")?;
asciichem::mhchem::translate_mhchem("\\ce{H2O}")?; // "H_2O"
```

```sh
asciichem convert -i '\ce{2H2 + O2 -> 2H2O}' --from mhchem -t text
```

The importer translates the supported subset into canonical AsciiChem text
and parses that with the one parser. Supported: digit subscripts, `_`/`^`
groups (`Ca^{2+}`, `SO4^{2-}`), isotope prefixes (`^{14}C`, `^14C`;
left subscripts `^{14}_{6}C` → `^14_6C`), charges (`Na+`, `Fe3+`),
coefficients, groups (`Ca(OH)2` → `Ca(OH)_2`), states `(s)/(l)/(g)/(aq)`
and `\text{(l)}`, arrows `->`, `<-`, `<=>`, `<->` (shifted `<=>>`/`<<=>` →
`<=>`), conditions, cascades, bonds `-`, `=`, `#`, `\bond{...}` and
`\equiv{}`, adducts `.`/`\cdot`, and `\pu{...}`/`$...$` math (embedded-math
node, content verbatim). Unsupported constructs return a positioned
`ParseError` (`mhchem: <reason> at character N`). `\ce{...}` imports
round-trip through `latex::render_formula` and re-import (documented
limits: below-only arrow conditions flatten in the LaTeX output; `\pu`
math is not re-imported through Plurimath LaTeX).

## Electrochemistry: electrons, half-reactions, and cells

Grammar v0.12.0 (asciichem-grammar#20) adds the free electron, the
half-reaction, and electrochemical cell notation:

```rust
let nodes = asciichem::parse_nodes("e^-")?;                 // Node::Electron
let nodes = asciichem::parse_nodes("Fe^3+ + e^- -> Fe^2+")?; // half-reaction
let nodes = asciichem::parse_nodes("Zn(s) | Zn^2+(aq) || Cu^2+(aq) | Cu(s)")?; // Node::Cell
```

- **Free electron** (`model::Electron`): `e^-` (charge `-`) or `e^+`
  (charge `+`), optionally coefficiented (`2e^-`). The charge superscript is
  required, so a trailing lowercase `e` (the systematic element name
  `Uue`) cannot split into an atom plus a bare electron. Electrons carry no
  atoms: they count in the linter's charge balance only.
- **Half-reactions**: reaction terms accept electrons, so
  `Fe^3+ + e^- -> Fe^2+` and `Cu^2+ + 2e^- -> Cu(s)` are ordinary
  `Reaction`s; the charge-balance linter passes them clean.
- **Cells** (`model::Cell` / `model::HalfCell`): two half-cells joined by
  the salt bridge `||`, each half-cell a `|`-separated species list:
  `Zn(s) | Zn^2+(aq) || Cu^2+(aq) | Cu(s)`. Whitespace around the separators
  is optional and canonicalised to one space.
- **Formats**: Text/HTML/LaTeX/MathML/SVG render both constructs; the wire
  form gains `electron` (`charge`, optional `coefficient`) and `cell`
  (`left`/`right` molecule arrays); CML carries top-level electrons/cells
  through the `aci:` text channel and reaction electrons as atom-less
  molecules titled `electron`.

## Structure interchange

Reaction atom maps, reaction SMILES, SMARTS, multi-record SDF, and XYZ
coordinate records (issue
[asciichem-ruby#348](https://github.com/asciichem/asciichem-ruby/issues/348));
grammar v0.13.0 adds the `@map(n)` atom annotation:

```rust
// Reaction atom maps: SMILES bracket `:n` ↔ Atom::atom_map ↔ `@map(n)`
let mapped = asciichem::smiles::parse_smiles("[C:1]O")?;
// atom.atom_map == Some("1"); canonical text "C@map(1)-O"
let nodes = asciichem::parse_nodes("C@map(1)")?; // wire atomMap, CML aci:atomMap

// Reaction SMILES: reactants>agents>products (agents ride the above condition)
let reaction = asciichem::smiles::parse_reaction_smiles("[CH3:1][OH:2]>>[CH3:1]O")?;
let written = asciichem::smiles::write_reaction_smiles(&reaction)?; // "[CH3:1][OH:2]>>[CH3:1]O"
let text = asciichem::model::Node::Reaction(reaction).to_string();  // "C@map(1)-O@map(2) -> C@map(1)-O"

// SMARTS: the SMILES-compatible subset parses; query features reject with "SMARTS"
let _ = asciichem::smiles::parse_smarts("CC(=O)O")?;
let error = asciichem::smiles::parse_smarts("*CC").unwrap_err();

// Multi-record SDF ($$$$-delimited molblocks) and XYZ coordinate records
let records = asciichem::sdf::parse_sdf(sdf_text)?;   // Vec<Vec<Node>>, one per record
let sdf = asciichem::sdf::write_sdf(&records)?;        // molblocks each ended by $$$$
let coords = asciichem::xyz::parse_xyz(xyz_text)?;     // atoms carry x2/y2/z2
let xyz = asciichem::xyz::write_xyz(&coords, None)?;   // canonical XYZ records
```

```sh
asciichem convert -i "CCO>O>C=O" --from reaction-smiles -t text
asciichem convert -i "[CH3:1]O>>[CH3:1]C=O" --from smiles -t reaction-smiles
asciichem convert -i "CC(=O)O" --from smarts -t smiles
asciichem convert -i "*CC" --from smarts -t text    # rejects: SMARTS query feature
asciichem convert -f records.sdf --from sdf -t smiles
asciichem convert -f methane.xyz --from xyz -t xyz
asciichem convert -i "CCO" --from smiles -t sdf
```

- **Atom maps**: `@map(n)` parses onto `Atom::atom_map` and renders right
  after the fractional-coordinate annotation; it crosses the wire form as
  `atomMap` and CML as `aci:atomMap`, and round-trips through SMILES
  bracket atoms (`[C:1]` writes back as `[C:1]`).
- **Reaction SMILES** (`smiles::parse_reaction_smiles` /
  `write_reaction_smiles`): `reactants>agents>products` parses into a
  forward `Reaction`; the agents section maps to the above-arrow condition
  text as the canonical AsciiChem spelling of the agent molecules joined
  by ` . `. The writer emits reaction SMILES for forward reactions with
  molecule-only terms and raises for non-forward arrows, below-arrow
  conditions, stoichiometric coefficients, phase or state marks, and
  non-molecule agent conditions.
- **SMARTS** (`smiles::parse_smarts`): accepts the SMILES-compatible
  subset; query features (wildcards `*`, `[#6]`, `[NX3]`, `!`, `&`, `|`,
  `,`, `;`, `$`, `~` bonds, unknown element symbols, lowercase query
  letters) reject with an explicit `ParseError` whose message contains
  `SMARTS` — never parsed silently as SMILES.
- **SDF** (`sdf::parse_sdf` / `write_sdf`): `$$$$`-delimited V2000 molfile
  records parse into one formula document per record (`Vec<Vec<Node>>`,
  each holding one `Node::Molecule`); the writer accepts a list of formula
  documents and emits each molblock followed by the `$$$$` delimiter line.
- **XYZ** (`xyz::parse_xyz` / `write_xyz`): a record is an atom-count
  line, a comment line, and one `Element x y z` line per atom; atoms carry
  x2/y2/z2 coordinates and no bonds. The writer emits
  `Element %.6f %.6f %.6f`, a blank comment line unless a comment is
  given, and the origin for atoms without coordinates.
- **CLI**: `--from smiles` auto-detects reaction SMILES (`>`), explicit
  `--from reaction-smiles|smarts|sdf|xyz` selects the grammar, and
  `-t reaction-smiles|sdf|xyz` emits them. Multi-record input (SDF, XYZ)
  emits each record's rendered output in sequence.

## Atom-mapped mechanisms

Mechanism electron-flow markers bind to reaction atoms through the
`@map(n)` atom maps (asciichem-ruby#351):

```rust
let src = "mechanism{\n  s1: C@map(1)-Br@map(2) + O@map(3) -> \
           C@map(1)-O@map(3) + Br@map(2) | flow: :2 > :3\n}";
let nodes = asciichem::parse_nodes(src)?;
let flow = match &nodes[0] {
    asciichem::model::Node::Mechanism(mechanism) => &mechanism.steps[0].flows[0],
    _ => unreachable!(),
};
// flow.source == ":2", flow.target == ":3"
// flow.source_map == Some("2"), flow.target_map == Some("3")
let text = asciichem::parse_to_text(src)?; // round-trips the :N endpoints
let diagnostics = asciichem::linter::run(&nodes); // [] (clean reaction centre)
```

- **Mapped flow endpoints** — any flow endpoint may be `:N` (an atom
  map id) instead of plain text; mixed flows such as `C-Br > :1` are
  allowed. The wire form carries `sourceAtomMap` / `targetAtomMap`
  beside the canonical `source` / `target` endpoint text, and CML
  round-trips through the mechanism text carrier.
- **Reaction-centre validation** (`mechanism_flow` in the built-in
  linter registry) parses each step's reaction and compares the
  mapped atoms' bond-order sums across the reactants and products:
  `flow-source-not-broken` (source atom keeps its bonds),
  `flow-target-not-formed` (target atom gains no bond), and
  `unmapped-flow` (a mapped atom absent from its expected side is an
  error; a plain-text endpoint with no map is a warning).

## Polymers and biologics

Grammar v0.14.0 (asciichem-grammar#24) adds polymer, peptide, and
nucleic-acid nodes (asciichem-model#34; asciichem-ruby#353), plus the
HELM ingest/egress edge:

```rust
let nodes = asciichem::parse_nodes("polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}")?; // Node::Polymer
let nodes = asciichem::parse_nodes(
    "peptide[d-Ala-d-Ala](direction=N->C,N=H,C=OH){D-Ala-D-Ala}",
)?; // Node::Peptide
let nodes = asciichem::parse_nodes("nucleic[siRNA](direction=5->3){A-U-G-C(m6A)-A}")?; // Node::NucleicAcid

let nodes = asciichem::helm::parse_helm("PEPTIDE1{His.Ser.Gln}$$$$V2.0")?;
asciichem::helm::write_helm(&nodes)?; // "PEPTIDE1{H.S.Q}$$$$V2.0"
```

```sh
asciichem convert -i "polymer[PE](n=1000,head=H,tail=H){CH_2-CH_2}" -t mathml
asciichem convert -i "PEPTIDE1{His.Ser.Gln}$$$$V2.0" --from helm -t text
asciichem convert -i "peptide(direction=N->C){His-Ser}" -t helm
```

- **Polymer** (`model::Polymer`) — `polymer[Name](params){repeat-unit}`.
  Parameters are `key=value` pairs over `n` (degree of
  polymerization: positive integer or `unknown`), `head` / `tail`
  end groups, `dispersity`, `tacticity`, `type`, and `ratio`; an
  unknown key is a `ParseError`. Block copolymers list
  `block[Name](n=Count){repeat-unit}` blocks joined by the adduct
  ` . ` connective at brace depth 0. The repeat-unit fragment is an
  ordinary AsciiChem molecule. Repeat-unit boundaries are not
  traversed: element and valence checks skip them.
- **Peptide** (`model::Peptide`) — `peptide[Name](direction=N->C,N=<cap>,C=<cap>){residues}`
  with `direction` `N->C` (default) or `C->N`. Residues are the 20
  standard three-letter IUPAC codes plus `Sec` and `Pyl`, or their
  one-letter codes (`A`–`V`, `U` for Sec, `O` for Pyl), separated by
  `-`; modifications are prefix (`D-`, `L-`, `Ac-`, `Boc-`, `Fmoc-`)
  or suffix (`-NH2`, `-OH`) and ride `modification`. `D` and `L`
  before a three-letter residue are prefix modifiers; before a
  one-letter token (or at the end) they are the Asp/Leu residue codes
  (`D-A-G` is Asp-Ala-Gly). One-letter input canonicalises to
  three-letter text. The model keeps the authored residue order;
  renderers typeset N→C order (a `C->N` spelling reverses it) with
  terminal caps.
- **Nucleic acid** (`model::NucleicAcid`) —
  `nucleic[Name](direction=5->3,N=<cap>,C=<cap>){bases}` with
  `direction` `5->3` (default) or `3->5`. DNA accepts `A C G T`,
  RNA accepts `A C G U`; `T` in RNA or `U` in DNA is a mixed-alphabet
  `ParseError`. `kind` is inferred from the name (`siRNA`, `DNA`)
  else from the bases (`T` → DNA, `U` → RNA, default DNA). Base
  modifications are parenthesised (`C(m6A)`).
- **Canonical text** — each node round-trips through its text form:
  polymer params emit in canonical order `n, head, tail, dispersity,
  tacticity, type, ratio` (only authored keys, no synthesized
  defaults); the `direction` parameter is always emitted for peptides
  and nucleic acids.
- **Wire and renderers** — the v1 wire forms (`polymer`, `peptide`,
  `nucleic-acid`) round-trip losslessly through `wire::to_model_json`
  / `wire::from_model_json`; MathML/HTML/LaTeX render repeat-unit
  bracket notation `[ … ]_n` and sequence typography, SVG renders
  linear repeat-unit / sequence rows (the 2D structural SVG falls
  back to it), and JATS follows. CML carries all three through the
  `aci:` top-level text channel (`aci:polymer`, `aci:peptide`,
  `aci:nucleic-acid`).
- **Linter** — `polymer_count` requires an outer `n` that is a
  positive integer or `unknown` and validates block `count`s (zero,
  leading zeros and non-numeric values are errors);
  `biologic_sequence` reports unknown residue codes and bases outside
  a node's alphabet for directly constructed models.
- **Identity posture** — a polymer, peptide, or nucleic acid carries a
  sequence-level identity instead of an InChI: `identity::biologic_identity`
  (CLI `identity`) returns `sequence_sha256` (the SHA-256 of the
  canonical text) and, for peptides and nucleic acids, `helm`. With
  `expand = true` (CLI `--expand`), `biologic_expansion::expand`
  expands a fixed-`n` single-block polymer (structural repeat units;
  formula-compressed groups such as `C_6H_5` and annotated atoms such
  as ring closures are rejected), a peptide, or an unmodified
  nucleic-acid sequence to a discrete molecule within the 256-atom cap
  and derives InChI/InChIKey through the engine. `not InChI-able:
  <kind>` remains the engine-level rejection
  (`identity::reject_not_inchi_able`) for a biologic node passed
  directly to an InChI engine.
- **HELM edge** — `helm::parse_helm` / `helm::write_helm` (CLI
  `--from helm`, `-t helm`) support one `PEPTIDE1{...}`, `DNA1{...}`,
  or `RNA1{...}` section followed by `$$$$V2.0`: three-letter or
  one-letter natural residues, `[dX]` D-residues and bracketed residue
  modifications (`[Ac-Ala]`, `[Ser-NH2]`), base modifications inside
  the sugar parentheses (`R(U(m))P`), and terminal caps `[N=...]` /
  `[C=...]` (ingest aliases `[ac]`/`[Ac]` and `[am]`/`[NH2]`).
  Reversed directions are emitted in chemical order (N→C / 5'→3');
  other chemistries and malformed HELM raise positioned errors
  (`ParseError` on ingest, `FormatError` on egress).

## InChI input

Standard InChI strings are an input grammar (`--from inchi`) through
chemomer's reverse decode (`chemomer::structure_from_inchi` →
`chemomer::write_smiles` → the existing SMILES → model path):

```sh
asciichem convert -i "InChI=1S/H2O/h1H2" --from inchi -t text
asciichem convert -i "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3" --from inchi -t smiles
```

Every output format works from the decoded model; malformed InChI
strings return a clean `Parse error: invalid InChI: ...` (exit 1). The
MCP server exposes `inchi` in the `from` enum.

## Development

```sh
cargo test
```

The embedded-math posture is the optional `math` feature:

```sh
cargo test --features math
```

The CML round-trip links [libleptris](https://github.com/leptris/leptris)
(the XML engine; the same build leptris-rs's CI runs). Build it once
and point the crate at it:

```sh
cmake -B /path/to/leptris/build-shared -S /path/to/leptris \
  -DCMAKE_BUILD_TYPE=Release \
  -DLEPTRIS_BUILD_SHARED=ON -DLEPTRIS_BUILD_STATIC=OFF \
  -DBUILD_TESTING=OFF -DLEPTRIS_BUILD_CLI=OFF \
  -DLEPTRIS_BUILD_BENCHMARKS=OFF -DLEPTRIS_ENABLE_UTF8PROC=ON
cmake --build /path/to/leptris/build-shared -j
LEPTRIS_LIB_PATH=/path/to/leptris/build-shared/src \
LD_LIBRARY_PATH=/path/to/leptris/build-shared/src \
  cargo test
```

The identity oracle gate needs the chemomer corpus (skipped when
absent): clone [chemomer/inchi-tests](https://github.com/chemomer/inchi-tests)
at the pin as a sibling (`../inchi-tests`) or point `CHEMOMER_CORPUS`
at its `corpus/fixtures`, and run it in release profile — canonical
ranking is debug-bound:

```sh
CHEMOMER_CORPUS=../inchi-tests/corpus/fixtures cargo test --release --test identity_corpus
```

## Release integrity

Each GitHub Release carries:

- **SBOM (CycloneDX 1.5):** `asciichem-<version>.cdx.json` — the locked
  dependency graph of the released crate (all features), and
- **build-provenance attestation:** a SLSA v1 provenance statement over
  the packaged `asciichem-<version>.crate` and the SBOM, signed through
  GitHub's artifact attestations by the release workflow.

Verify a downloaded artifact with the GitHub CLI:

```sh
gh attestation verify asciichem-<version>.crate \
  --repo asciichem/asciichem-rs \
  --signer-workflow asciichem/asciichem-rs/.github/workflows/release.yml
```

The attested `.crate` and SBOM are attached to the GitHub Release;
crates.io receives the same tagged source through trusted publishing in
the same workflow run (`.github/workflows/release.yml`).
