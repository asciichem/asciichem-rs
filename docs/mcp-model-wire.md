# asciichem-model v1 wire reference

`parse` returns the canonical text and the canonical wire JSON (`model`); the
`render` / `convert` tool with `format: "model-json"` returns the same JSON as
text. The document root is a `formula` node:

```json
{ "type": "formula", "nodes": [ /* top-level nodes */ ] }
```

Every node is an object with a `type` discriminator. Optional fields are
omitted when absent. Full JSON Schemas live in
`asciichem/asciichem-model/schemas/v1/`.

## Node types and fields

| type | fields |
|---|---|
| `formula` | `nodes`: array of nodes |
| `adduct` | `components`: array of nodes |
| `molecule` | `nodes`: array; optional `coefficient`, `stereo`, `state` (`precipitate`\|`gas`), `phase` (`aqueous`\|`liquid`\|`solid`\|`gas`), `identifiers` |
| `group` | `nodes`: array; `bracket` (`paren`\|`square`\|`brace`); optional `multiplicity` |
| `atom` | `element`; optional `isotope`, `atomic_number`, `charge`, `subscript`, `oxidationState`, `lonePairs`, `radicalElectrons`, `ringClosures`, `aromatic`, `hydrogens`, `chirality` |
| `bond` | `kind`; optional `direction` |
| `identifier` | `value`, `convention`; optional `dictRef` |
| `name` | `content`; optional `convention`, `dictRef` |
| `reaction` | `reactants`: molecule array; `products`: molecule array; `arrow`; optional `conditions` |
| `reaction-cascade` | `steps`: reaction array |
| `electron-configuration` | `orbitals`: array of `{orbital, occupancy}` |
| `embedded-math` | `source` (the math string) |
| `text` | `content` (verbatim quoted run) |
| `mechanism` | `steps`: array of `{label, reaction, flows}`; optional `spectators` (molecule array) |
| `crystal` | optional `name`, `a`, `b`, `c`, `alpha`, `beta`, `gamma` (numbers), `spacegroup`; `atoms`: atom array |
| `spectrum` | optional `technique`, `params` (string map); `peaks`: array of `{position, intensity, multiplicity, assignment}` |
| `calculation` | optional `method`, `basis`; `properties`: array of `{title, value, units}` |
| `zmatrix` | `rows`: array of `{atom, ref1, distance, ref2, angle, ref3, dihedral}` |
| `polymer` | optional `name`, `params` (string map: `n`, `head`, `tail`, `dispersity`, `tacticity`, `type`, `ratio`); `blocks`: array of `{name?, count?, nodes}` |
| `peptide` | optional `name`, `direction` (`N->C`\|`C->N`), `N`, `C`; `residues`: array of `{code, modification?}` |
| `nucleic-acid` | optional `name`, `kind` (`DNA`\|`RNA`), `direction` (`5->3`\|`3->5`), `N`, `C`; `bases`: array of `{code, modification?}` |

`mechanism` step flows carry `source` / `target` endpoint text (verbatim
markers, or `:N` for an atom-map reference) plus the optional
`sourceAtomMap` / `targetAtomMap` digit strings when the endpoint is
`:N`; reaction `conditions` is `{above, below}`.
