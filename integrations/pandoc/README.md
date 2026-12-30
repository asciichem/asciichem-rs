# Pandoc filter for AsciiChem

Renders fenced `asciichem` code blocks in Pandoc Markdown through the
`asciichem` CLI — live chemistry in HTML/EPUB output, and mhchem `\ce{...}`
in LaTeX/Beamer output.

## Use

```sh
asciichem convert -i H_2O -t svg > /dev/null   # the CLI must be on PATH
pandoc example.md --lua-filter=integrations/pandoc/asciichem.lua -o example.html
```

The default mode depends on the writer: `svg` for HTML-family writers,
`latex` for LaTeX-family writers. Override per block with a fenced attribute:

````markdown
```{ .asciichem mode=structural-svg }
CH_3-CH_2-OH
```
````

| attribute | mode |
|---|---|
| `mode=svg` (default for HTML) | typographic linear SVG |
| `mode=structural-svg` | 2D skeletal diagram SVG |
| `mode=mathml` | MathML (embedded math through Plurimath) |
| `mode=html` | inline HTML (sub/sup tags) |
| `mode=latex` (default for LaTeX) | mhchem `\ce{...}` |
| `mode=text` | canonical AsciiChem text as a code block |

LaTeX output needs `\usepackage{mhchem}` (or `\ce` from the `chemformula`
setup) in the document preamble.

The CLI binary defaults to `asciichem` on `PATH`; set `ASCIICHEM_BIN` to
point at another build. A malformed block is left as source and a warning is
written to stderr.

This filter is a rendering adapter only — it never parses documents or
chemistry itself (Pandoc owns the document model, the CLI owns the chemistry;
document markup handling belongs to Ceradoc).

## Test

```sh
./test.sh   # skips when pandoc or asciichem is missing
```
