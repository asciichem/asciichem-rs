# Security Policy

## Supported Versions

The latest released version of the `asciichem` crate receives security
fixes.

| Version | Supported |
| ------- | --------- |
| Latest release (`1.2.x`) | :white_check_mark: |
| Older releases | :x: |

## Reporting a Vulnerability

**Do not** open a public issue, pull request, or discussion for a
suspected vulnerability.

Report privately through GitHub's private vulnerability reporting:

- Open the repository's **Security → Advisories → Report a
  vulnerability** form:
  <https://github.com/asciichem/asciichem-rs/security/advisories/new>,
  or use the "Report a vulnerability" button under the repository's
  **Security** tab.

Please include:

- a description of the issue and its impact,
- steps to reproduce (the AsciiChem input and the command or API call),
- the affected `asciichem` version and platform,
- any suggested fix or mitigation.

We acknowledge reports within 72 hours and aim to ship a fix within 30
days for critical issues. Coordinated disclosure is supported; public
disclosure happens after a fix is released, on a timeline agreed with
the reporter. We credit reporters in the published advisory unless you
prefer to remain anonymous.

## Scope

In scope — vulnerabilities in this repository:

- the parser and grammar execution, the semantic model, and the
  renderers (MathML, Text, HTML, LaTeX, SVG, CML),
- the SMILES/molfile readers and writers, identity derivation through
  the `chemomer` dependency, and the `asciichem` CLI,
- panics, aborts, unbounded resource consumption, or memory-safety
  issues triggered by malformed input,
- the CI and release workflows in `.github/workflows/`.

Out of scope:

- vulnerabilities in upstream dependencies — report those to the
  upstream project; we track RustSec advisories through the scheduled
  `cargo audit` workflow,
- "the parser is slow" or unsupported syntax — performance bugs and
  feature requests belong in the issue tracker,
- behavior that matches the reference implementation and the published
  conformance corpus.
