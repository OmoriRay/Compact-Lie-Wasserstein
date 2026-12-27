# Compact-Lie-Wasserstein v1.1.1

**Sharp Wasserstein bounds from character moments on compact connected semisimple Lie groups**

omoriray | 2026-12-27

[Public preprint](paper/main.pdf) | [Submission PDF](paper/tlms-submission.pdf)

December 27, 2026 (v1.1.1)

## Results

- Theorem A gives sharp worst-case orbital Wasserstein bounds at every
  order under dimension-weighted character moment constraints. Above
  spectral dimension two, one smooth law forces the full displacement
  tail in every coupling. The transition is uniform near the critical order.
- The same rates hold on the connected group under Fourier operator
  bounds. On finite extensions, unequal component weights can cost an
  additional order eta^(1/p), including a constant at infinity.
- Theorem B gives the sharp sample size at exponent one for all compact
  connected semisimple groups. The product argument uses the
  Gram-Schmidt walk.
- Theorem C classifies joint characters by the dimension of the effective
  quotient and the maximum real differential rank. The finite-field
  results are upper bounds, including the exceptional G2 trace and
  moving genus-two Jacobians.

Both manuscripts have identical text. omoriray is the sole responsible
author. OpenAI and Gemini assisted with mathematical research, drafting,
internal adversarial auditing, and computational verification (Section 1.2).

## Verification

Run from the repository root with Python 3.11+ and Node.js 22+.

```sh
python -B scripts/verify_certificates.py
node .github/check.mjs
```

The second command includes the first. No third-party Python or Node
packages are needed. Exact rational and integer tests cover exponents,
root identities, quotas and transfers. Other checks include transition
sums, Weyl mass slopes, induced matrices, joint character minors and
finite-field traces. Floating tests use explicit
tolerances in the program. The tests are deterministic finite examples.
The mathematical proofs cover the full character spectrum.

## Typesetting

Use native Tectonic (tested with 0.17.0).

```sh
tectonic --keep-logs --outdir paper paper/main.tex
tectonic --keep-logs --outdir paper paper/tlms-submission.tex
node .github/check.mjs
```

On Windows, if Fontconfig needs a configuration file, temporarily point
FONTCONFIG_FILE at a local XML file containing
`<fontconfig><dir>C:/Windows/Fonts</dir><cachedir>paper/fontconfig-cache</cachedir></fontconfig>`.
Create the cache directory before building from the repository root.
Remove the temporary file and cache after the builds.
The checker scans the release text and available build logs. It excludes
binary PDFs and private research directories. The CI job checks source
consistency and certificates. PDF compilation is a separate release step.
