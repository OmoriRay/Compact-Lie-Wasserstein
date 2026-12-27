# Compact-Lie-Wasserstein v2.0.0

**Sharp Wasserstein bounds from character moments on compact connected semisimple Lie groups**

omoriray | 2026-12-28

[Public preprint](paper/main.pdf) | [Submission PDF](paper/tlms-submission.pdf)

December 28, 2026 (v2.0.0)

## Results

- **Theorem A** gives sharp worst-case orbital Wasserstein bounds under
  dimension-weighted character moment constraints. The estimates are
  uniform near the critical order in all three regimes of the spectral
  dimension $s$. For $s>2$, one smooth law forces the full displacement
  tail in every coupling.
- On the connected group, dyadic Fourier energy bounds suffice for the
  same rates without centrality. On finite extensions the worst cost
  for prescribed admissible component weights is comparable to the larger
  of the connected rate and $\Delta^{1/p}$, where $\Delta$ is the total
  variation distance from uniform weights. At infinity any nonzero
  imbalance incurs a cost bounded away from zero.
- **Theorem B** gives the sharp equal-weight sample size at normalized
  character tolerance $\eta$. For every integer $N\ge C_K/\eta$, one
  sample forces the full lower tail in every coupling, simultaneously
  from scale $\eta^{2/D}$ to $\eta^{1/D}$ in group dimension $D$.
  Section 6 proves the Gram-Schmidt walk estimate used to round the
  samples on products.
- **Theorem C** classifies joint character images by the dimension of
  the effective quotient and the maximum real differential rank.
  Section 8 also gives a local sufficient condition for smooth maps.
- Section 9 gives finite-field upper bounds for hyper-Kloosterman sums
  and moving hyperelliptic Jacobians. Joint observations at the same
  parameter may include partial Frobenius coefficients for distinct
  polynomials with shared roots or repeated genera.

Both manuscripts have identical text. omoriray is the sole responsible
author. Section 1.2 describes how OpenAI and Gemini assisted with
mathematical research, drafting, proof review, and computational checks.

## Verification

Run from the repository root with Python 3.11+ and Node.js 22+.

```sh
python -B scripts/verify_certificates.py
node .github/check.mjs
```

The second command includes the first. No third-party Python or Node
packages are needed. Exact tests cover exponents, critical sums, moving
cell counts, quotas, transfers, walk branches, and coefficient minors
through genus eight. Other checks include 115 transition comparisons,
Weyl mass slopes, induced matrices, and finite-field traces. The program
specifies tolerances for floating-point tests. These deterministic
examples supplement the proofs for the full character spectrum.

## Typesetting

Use native Tectonic (tested with 0.17.0).

```sh
tectonic --untrusted --keep-logs --outdir paper paper/main.tex
tectonic --untrusted --keep-logs --outdir paper paper/tlms-submission.tex
node .github/check.mjs
```

With all TeX resources cached, add `-C` to each Tectonic command.
On Windows, if Fontconfig needs a configuration file, temporarily point
`FONTCONFIG_FILE` at a local XML file containing
`<fontconfig><dir>C:/Windows/Fonts</dir><cachedir>fontconfig-cache</cachedir></fontconfig>`.
Create `fontconfig-cache` in the repository root before building there.

The checker scans the release text and available build logs. It excludes
binary PDFs and private research directories. The CI job checks source
consistency and certificates. PDF compilation is a separate release step.
